#!/bin/bash
set -e
set -o pipefail

module load Gromacs 2>/dev/null || true

RAW_TPR="$1"
RAW_XTC="$2"
RUN_ID="${3:-replica_1}"
USE_CHAIN_B="${4:-false}"
PARTNER_CHAIN="${5:-B}"

INPUT_DIR="../input"
DATA_DIR="../data"
mkdir -p "$DATA_DIR"

TPR_PATH="${INPUT_DIR}/${RAW_TPR}"
XTC_PATH="${DATA_DIR}/${RAW_XTC}"
[ ! -f "$XTC_PATH" ] && XTC_PATH="${INPUT_DIR}/${RAW_XTC}"

TEMP_NOJUMP="${DATA_DIR}/${RUN_ID}_temp_nojump.xtc"
CLEAN_XTC="${DATA_DIR}/${RUN_ID}_final.xtc"
CLEAN_PDB="${INPUT_DIR}/${RUN_ID}_final.pdb"

echo "=== Phase 1: Trajectory Cleaning (${RUN_ID}) ==="

# 1. Remove PBC jumps across the full system, centered on Protein
printf "Protein\nSystem\n" | gmx trjconv \
    -s "$TPR_PATH" -f "$XTC_PATH" -o "$TEMP_NOJUMP" \
    -pbc nojump -center

# 2. Cluster whole Protein (Chain A in apo; Chain A+B in complex) & write clean trajectory
printf "Protein\nProtein\nProtein\n" | gmx trjconv \
    -s "$TPR_PATH" -f "$TEMP_NOJUMP" -o "$CLEAN_XTC" \
    -pbc cluster -center

# 3. Dump frame 0 as a hydrogen-matched reference PDB (from TEMP_NOJUMP so atom count matches TPR)
printf "Protein\nProtein\nProtein\n" | gmx trjconv \
    -s "$TPR_PATH" -f "$TEMP_NOJUMP" -o "$CLEAN_PDB" \
    -pbc cluster -center -dump 0

# 4. Restore Chain IDs (A / PARTNER_CHAIN) if CHARMM-GUI .tpr stripped them
awk -v partner="$PARTNER_CHAIN" -v use_b="$USE_CHAIN_B" '
    /^ATOM  / {
        if (substr($0, 22, 1) == " ") {
            res = int(substr($0, 23, 4))
            if ((tolower(use_b) == "true" || use_b == "1") && prev > 0 && res < prev) ch = partner
            else if (ch == "") ch = "A"
            $0 = substr($0, 1, 21) ch substr($0, 23)
            prev = res
        }
    }
    { print }
' "$CLEAN_PDB" > "${CLEAN_PDB}.tmp" && mv "${CLEAN_PDB}.tmp" "$CLEAN_PDB"

rm -f "$TEMP_NOJUMP"
echo "✅ Saved: ${CLEAN_XTC} and ${CLEAN_PDB}"