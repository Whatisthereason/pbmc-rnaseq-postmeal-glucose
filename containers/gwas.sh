#!/bin/bash
# Run a command in the GWAS environment (regenie). Usage:  gwas regenie --step 1 ...
set -e
# shellcheck disable=SC1091
source /opt/cgm/activate_gwas.sh
exec "$@"
