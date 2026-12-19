#!/bin/bash
# Build, test and export the cgm-pbmc analysis image v2 with Podman.
# Run from this folder:   bash build.sh 2>&1 | tee logs_run.txt
#
# Needs: podman; internet access to docker.io, github.com, media/raw.githubusercontent.com,
#        conda.anaconda.org, cran.r-project.org, omnipathdb.org; about 16 GB of free disk.
# Every download happens HERE, during the build. The finished image needs no network.
set -euo pipefail
cd "$(dirname "$0")"
# Every CRAN tarball must have its sha256 before anything is built.
if grep -q '^PIN_ME' pins/cran.sha256; then
  echo "pins/cran.sha256 has tarballs without a sha256 (PIN_ME). Run: bash update_pins.sh   Stop."; exit 1
fi

# Where things go (all optional; defaults = Podman's usual places):
#   PODMAN_ROOT=/tmp/podman-store   put the whole Podman image storage there for this build
#   TMPDIR=/some/disk/folder        package cache and Podman temp files (default ./build_tmp in this folder;
#                                   needs ~20 GB; must be on disk, not tmpfs). Not deleted automatically.
#   OUT=/tmp/cgm_dist               where the exported archive is written (default ./dist)
# Example for a small main disk:
#   PODMAN_ROOT=/tmp/podman-store NEED_GB=12 bash build.sh
if [ -n "${PODMAN_ROOT:-}" ]; then
  mkdir -p "$PODMAN_ROOT"
  podman() { command podman --root "$PODMAN_ROOT" "$@"; }
  echo "Podman storage for this build: $PODMAN_ROOT"
fi

TAG=${TAG:-$(date +%Y%m%d)}
IMG=localhost/cgm-pbmc:${TAG}
OUT=${OUT:-dist}
mkdir -p "$OUT" logs

# 0. Free space (Podman storage and output folder).
NEED_GB=${NEED_GB:-16}
STORE=$(podman info --format '{{.Store.GraphRoot}}')
for d in "$STORE" "$OUT"; do
  FREE_GB=$(df -BG --output=avail "$d" | tail -1 | tr -dc '0-9')
  echo "free space at $d: ${FREE_GB} GB"
  if [ "$FREE_GB" -lt "$NEED_GB" ]; then
    echo "Need about ${NEED_GB} GB free at $d. Stop. (Override: NEED_GB=12 bash build.sh)"; exit 1
  fi
done
# Podman's temp area (TMPDIR, default /var/tmp) holds the package cache
# (--mount=type=cache, ~4-5 GB) AND, while each step is committed, a full copy of
# that step's layer; the environment layer is several GB. First v2 build
# (2026-11-19) ran out of space in /var/tmp with 16 GB free. Want >= 20 GB.
# Default: ./build_tmp inside this recipe folder, so nothing is left elsewhere.
TMPD=${TMPDIR:-$PWD/build_tmp}; mkdir -p "$TMPD"; TMPD=$(cd "$TMPD" && pwd); export TMPDIR="$TMPD"
NEED_TMP_GB=${NEED_TMP_GB:-20}
FREE_TMP=$(df -BG --output=avail "$TMPD" | tail -1 | tr -dc '0-9')
echo "free space at $TMPD (package cache + layer commits): ${FREE_TMP} GB (want >= ${NEED_TMP_GB})"
if [ "$FREE_TMP" -lt "$NEED_TMP_GB" ]; then
  echo "Not enough temp space at $TMPD. Point TMPDIR to another disk folder:  TMPDIR=/path bash build.sh"; exit 1
fi
podman system df | tee "logs/podman_df_before_${TAG}.txt"

# 1. Lock file: the image installs exactly the committed pixi.lock (pixi install --locked); it is never re-solved here
#    (after a change to pixi.toml, run relock.sh).
[ -f pixi.lock ] || { echo "pixi.lock is missing. Stop."; exit 1; }

# 2. Build the image.
echo "== building ${IMG}"
podman build --platform linux/amd64 -t "${IMG}" . 2>&1 | tee "logs/build_${TAG}.log"

# 3. Smoke test with no network, as a non-root user (as in the TRE).
echo "== smoke test"
podman run --rm --network none --user 1000:1000 "${IMG}" bash /opt/cgm/smoke_test.sh 2>&1 | tee "logs/smoke_${TAG}.log"

# 4. Record what was built.
podman image inspect "${IMG}" --format 'image_id={{.Id}} size_bytes={{.Size}}' | tee "logs/image_${TAG}.txt"
podman run --rm "${IMG}" cat /opt/cgm/package_list.txt      > "logs/packages_${TAG}.txt"
podman run --rm "${IMG}" cat /opt/cgm/package_list_herv.txt > "logs/packages_herv_${TAG}.txt"
podman run --rm "${IMG}" cat /opt/cgm/package_list_gwas.txt > "logs/packages_gwas_${TAG}.txt"
podman run --rm "${IMG}" cat /opt/cgm/resources/MANIFEST.json > "logs/resources_${TAG}.json"

# 5. Export as a docker-archive (loadable with 'docker load' and 'podman load').
ARCHIVE="${OUT}/cgm-pbmc_${TAG}.tar.gz"
echo "== exporting ${ARCHIVE} (takes a few minutes, no output meanwhile)"
if command -v pigz >/dev/null; then ZIP="pigz -9"; else ZIP="gzip -9"; fi
podman save --format docker-archive "${IMG}" | ${ZIP} > "${ARCHIVE}"
( cd "$OUT" && sha256sum "$(basename "$ARCHIVE")" > "$(basename "$ARCHIVE").sha256" )
ls -lh "${ARCHIVE}"; cat "${ARCHIVE}.sha256"

# 6. Free disk: remove dangling build layers (keep ${IMG}).
podman image prune -f
podman system df | tee "logs/podman_df_after_${TAG}.txt"
# 7. Report the temp folder (package cache + leftovers); it is not deleted automatically.
echo "temp folder: $TMPD ($(du -sh "$TMPD" 2>/dev/null | cut -f1)); keep it for a faster rebuild or delete it by hand"
echo "DONE. ${ARCHIVE} and its .sha256 are ready."
