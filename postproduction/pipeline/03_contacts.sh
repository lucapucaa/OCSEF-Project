#!/bin/bash
set -e
set -o pipefail

RAW_PDB="$1"
RAW_XTC="$2"
RUN_ID="${3:-replica_1}"
USE_CHAIN_B="${4:-false}"
PARTNER_CHAIN="${5:-B}"

PDB_PATH="$(realpath "../input/${RAW_PDB}")"
TRAJ_PATH="$(realpath "../data/${RAW_XTC}")"
OUTPUT_TSV="$(realpath "../data")/${RUN_ID}_contacts.tsv"
GETCONTACTS_DIR="/home/lchill/work/getcontacts" # Change path to your local GetContacts installation

# Load cluster environment
module load Python/3.9.5-GCCcore-10.3.0 2>/dev/null || true
source ~/dyrk1a_venv/bin/activate # Change path to your local virtual environment with GetContacts dependencies

SELECTION="protein and chainID A"
if [[ "$USE_CHAIN_B" == "true" ]]; then
    SELECTION2="protein and chainID ${PARTNER_CHAIN}"
else
    SELECTION2="protein and chainID A"
fi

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