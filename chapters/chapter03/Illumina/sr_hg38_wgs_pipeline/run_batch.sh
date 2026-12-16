#!/usr/bin/env bash

set -euo pipefail

PROJECT="/mnt/nobackup/hbrown/projects/short_read/code/sr_hg38_wgs"

cd "$PROJECT"

# Load the D/nobackup paths used by the pipeline
source .env_paths.sh

# Require one config file
if [[ $# -ne 1 ]]; then
    echo "Usage:"
    echo "  ./run_batch.sh configs/config.NAME.yaml"
    echo
    echo "Optional overrides:"
    echo "  CORES=60 MEM_MB=160000 IO_HEAVY=4 ./run_batch.sh configs/config.NAME.yaml"
    exit 1
fi

CONFIG="$1"

# Make sure the requested config actually exists
if [[ ! -f "$CONFIG" ]]; then
    echo "ERROR: Config file does not exist:"
    echo "  $CONFIG"
    exit 2
fi

# Default resource limits
CORES="${CORES:-60}"
MEM_MB="${MEM_MB:-160000}"
IO_HEAVY="${IO_HEAVY:-4}"

mkdir -p LOGS/RUN

STAMP="$(date +%Y%m%d_%H%M%S)"
NAME="$(basename "$CONFIG" .yaml)"
LOG="LOGS/RUN/${NAME}_${STAMP}.log"

echo "=================================================="
echo "Short-read hg38 WGS pipeline"
echo "=================================================="
echo "Started:       $(date)"
echo "Config:        $CONFIG"
echo "Cores:         $CORES"
echo "Memory limit:  ${MEM_MB} MB"
echo "I/O jobs:      $IO_HEAVY"
echo "Nice value:    5"
echo "Log:           $LOG"
echo "=================================================="
echo

nice -n 5 snakemake \
    --configfile "$CONFIG" \
    --use-conda \
    --conda-prefix "$SNAKEMAKE_CONDA_PREFIX" \
    --cores "$CORES" \
    --resources mem_mb="$MEM_MB" io_heavy="$IO_HEAVY" \
    --rerun-incomplete \
    --latency-wait 60 \
    --printshellcmds \
    --show-failed-logs \
    2>&1 | tee "$LOG"

STATUS=${PIPESTATUS[0]}

echo
echo "=================================================="
echo "Finished: $(date)"
echo "Snakemake exit status: $STATUS"
echo "Log: $LOG"
echo "=================================================="

exit "$STATUS"
