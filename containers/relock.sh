#!/bin/bash
# The one way to update pixi.lock after pixi.toml changed. build.sh never re-solves the lock.
# Runs "pixi lock" in the official pixi image, with the pixi version of the Containerfile, on this folder,
# then prints which package files changed. Needs podman (or ENGINE=docker) and internet.
#   bash relock.sh      then review the summary and commit pixi.toml and pixi.lock together.
set -euo pipefail
cd "$(dirname "$0")"
ENGINE=${ENGINE:-podman}
PIXI_VERSION=$(sed -n 's/^ARG PIXI_VERSION=v\{0,1\}//p' Containerfile)
[ -n "$PIXI_VERSION" ] || { echo "ARG PIXI_VERSION not found in Containerfile. Stop."; exit 1; }

tmp=$(mktemp -d); trap 'rm -rf "$tmp"' EXIT
pkgs() { grep -oE 'https://conda\.anaconda\.org/[^ ]+\.(conda|tar\.bz2)' "$1" | sed 's#.*/##' | sort -u; }
pkgs pixi.lock > "$tmp/before"
"$ENGINE" run --rm -v "$PWD:/work:Z" -w /work "ghcr.io/prefix-dev/pixi:${PIXI_VERSION}" pixi lock
pkgs pixi.lock > "$tmp/after"

echo "== removed from the lock"; comm -23 "$tmp/before" "$tmp/after"
echo "== added to the lock";     comm -13 "$tmp/before" "$tmp/after"
echo "== $(comm -23 "$tmp/before" "$tmp/after" | wc -l) removed, $(comm -13 "$tmp/before" "$tmp/after" | wc -l) added"
