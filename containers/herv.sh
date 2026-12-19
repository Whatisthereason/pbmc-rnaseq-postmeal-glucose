#!/bin/bash
# Run a command in the HERV environment (Python 3.10, Telescope 1.0.3, bowtie2,
# samtools, bedtools, featureCounts, umi_tools).
# Usage:  herv telescope assign <collated.bam> /opt/cgm/resources/herv/transcripts.gtf
#         herv featureCounts ...
set -e
# shellcheck disable=SC1091
source /opt/cgm/activate_herv.sh
exec "$@"
