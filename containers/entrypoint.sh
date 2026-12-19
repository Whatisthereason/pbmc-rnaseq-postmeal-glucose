#!/bin/bash
# Activate the main pixi environment (Python 3.12 + R 4.4), then run the given
# command (default: bash). For the HERV tools use the wrapper:  herv telescope ...
set -e
mkdir -p "$HOME" "$MPLCONFIGDIR" "$NUMBA_CACHE_DIR" 2>/dev/null || true
# shellcheck disable=SC1091
source /opt/cgm/activate.sh
exec "$@"
