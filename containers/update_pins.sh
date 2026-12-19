#!/bin/bash
# Fill in the sha256 of every CRAN tarball listed in pins/cran.sha256 as "PIN_ME  <file>.tar.gz".
# Run on the build machine (needs internet):   bash update_pins.sh
# Lines that already have a sha256 are copied unchanged. Review the diff, then commit pins/cran.sha256.
set -euo pipefail
cd "$(dirname "$0")"
PINS=pins/cran.sha256
tmp=$(mktemp -d); trap 'rm -rf "$tmp"' EXIT

while read -r hash file; do
  if [ "$hash" = PIN_ME ]; then
    # Same sources as the Containerfile: current CRAN release, else the CRAN archive.
    curl -fsSL -o "$tmp/$file" "https://cran.r-project.org/src/contrib/$file" \
      || curl -fsSL -o "$tmp/$file" "https://cran.r-project.org/src/contrib/Archive/${file%%_*}/$file"
    hash=$(sha256sum "$tmp/$file" | cut -d' ' -f1)
    echo "pinned $file $hash" >&2
  fi
  printf '%s  %s\n' "$hash" "$file"
done < "$PINS" > "$tmp/pins"

cat "$tmp/pins" > "$PINS"   # cat keeps the file's owner and mode
