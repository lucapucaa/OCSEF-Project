#!/bin/bash
set -e
set -o pipefail

RAW_PDB="$1"
RAW_XTC="$2"
RUN_ID="${3:-replica_1}"
USE_CHAIN_B="${4:-false}"
PARTNER_CHAIN="${5:-B}"

INPUT_DIR="../input"
DATA_DIR="../data"
GETCONTACTS_DIR="/home/lchill/work/getcontacts"

PDB_CANDIDATE="${INPUT_DIR}/${RAW_PDB}"
if [ -f "${DATA_DIR}/${RAW_XTC}" ]; then
    TRAJ_CANDIDATE="${DATA_DIR}/${RAW_XTC}"
elif [ -f "${INPUT_DIR}/${RAW_XTC}" ]; then
    TRAJ_CANDIDATE="${INPUT_DIR}/${RAW_XTC}"
else
    echo "❌ Error: Trajectory '${RAW_XTC}' not found in ${DATA_DIR} or ${INPUT_DIR}"
    exit 1
fi

if [ ! -f "$PDB_CANDIDATE" ]; then
    echo "❌ Error: Topology PDB '${PDB_CANDIDATE}' not found"
    exit 1
fi

mkdir -p "$DATA_DIR"
PDB_PATH="$(realpath "$PDB_CANDIDATE")"
TRAJ_PATH="$(realpath "$TRAJ_CANDIDATE")"
OUTPUT_TSV="$(realpath "$DATA_DIR")/${RUN_ID}_contacts.tsv"


SELECTION="protein and chainID A"
case "$USE_CHAIN_B" in
    true|TRUE|1|yes|YES)
        SELECTION2="protein and chainID ${PARTNER_CHAIN}"
        ;;
    false|FALSE|0|no|NO)
        SELECTION2="protein and chainID A"
        ;;
    *)
        echo "❌ Error: USE_CHAIN_B must be true or false (received '${USE_CHAIN_B}')."
        exit 1
        ;;
esac

echo "=== Phase 3: GetContacts (${RUN_ID}) | ${SELECTION} vs ${SELECTION2} ==="

python "${GETCONTACTS_DIR}/get_dynamic_contacts.py" \
    --topology "$PDB_PATH" \
    --trajectory "$TRAJ_PATH" \
    --output "$OUTPUT_TSV" \
    --cores "${SLURM_CPUS_PER_TASK:-4}" \
    --sele "$SELECTION" \
    --sele2 "$SELECTION2" \
    --itypes all

deactivate 2>/dev/null || true
echo "✅ Saved: ${OUTPUT_TSV}"