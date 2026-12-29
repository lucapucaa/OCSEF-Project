#!/bin/bash
set -e

# ==============================================================================
# ENVIRONMENT RESOLUTION
# ==============================================================================
module load Gromacs

# ==============================================================================
# PHASE 1: TRAJECTORY CLEANING (TPR MODE)
# ==============================================================================

RAW_TPR="$1"            # e.g., "topol.tpr" (or "md.tpr")
RAW_XTC="$2"            # e.g., "rep_1.xtc"
LIGAND_NAME="${3:-ATP}"  # Default ligand residue name is ATP
RUN_ID="${4:-replica_1}" # Default run ID is replica_1
USE_CHAIN_B="${5:-false}"
PARTNER_CHAIN="${6:-B}"

INPUT_DIR="../input"
DATA_DIR="../data"

mkdir -p "$DATA_DIR"

TPR_PATH="${INPUT_DIR}/${RAW_TPR}"
XTC_PATH="${DATA_DIR}/${RAW_XTC}"

if [ ! -f "$XTC_PATH" ] && [ -f "${INPUT_DIR}/${RAW_XTC}" ]; then
    XTC_PATH="${INPUT_DIR}/${RAW_XTC}"
fi

# Sanity Checks
if [ ! -f "$TPR_PATH" ]; then
    echo "❌ Error: Input TPR topology not found at ${TPR_PATH}"
    exit 1
fi

if [ ! -f "$XTC_PATH" ]; then
    echo "❌ Error: Input XTC trajectory not found at ${XTC_PATH}"
    exit 1
fi

# 🎯 RACE CONDITION FIX: Unique Temporary Files 
NDX_TEMP="${DATA_DIR}/${RUN_ID}_temp_clean.ndx"
TEMP_NOJUMP="${DATA_DIR}/${RUN_ID}_temp_nojump.xtc"
CLEAN_XTC="${DATA_DIR}/${RUN_ID}_final.xtc"

echo "=================================================="
echo "🧹 Phase 1: Trajectory Boundary Cleaning (TPR Mode)"
echo " TPR Topology : ${TPR_PATH}"
echo " Input Traj   : ${XTC_PATH}"
echo " Run ID       : ${RUN_ID}"
echo " Output Traj  : ${CLEAN_XTC}"
echo "=================================================="

case "$USE_CHAIN_B" in
    true|TRUE|1|yes|YES)
        CENTER_GROUP="Chain_A"
        OUTPUT_GROUP="Protein_Complex"
        echo " Partner      : chain ${PARTNER_CHAIN}"
        echo -e "chain A\nname 17 Chain_A\nchain ${PARTNER_CHAIN}\nname 18 Chain_B\nChain_A | Chain_B\nname 19 Protein_Complex\nq" \
            | gmx make_ndx -f "$TPR_PATH" -o "$NDX_TEMP"
        ;;
    false|FALSE|0|no|NO)
        CENTER_GROUP="Chain_A"
        OUTPUT_GROUP="Protein_Ligand"
        echo " Ligand Name  : ${LIGAND_NAME}"
        echo -e "chain A\nname 17 Chain_A\nr ${LIGAND_NAME}\nname 18 Ligand\nChain_A | Ligand\nname 19 Protein_Ligand\nq" \
            | gmx make_ndx -f "$TPR_PATH" -o "$NDX_TEMP"
        ;;
    *)
        echo "❌ Error: USE_CHAIN_B must be true or false (received '${USE_CHAIN_B}')."
        exit 1
        ;;
esac

# 2. Step 1: Remove coordinate jumps across periodic boundaries across the FULL system
echo -e "${CENTER_GROUP}\nSystem" | gmx trjconv \
    -s "$TPR_PATH" \
    -f "$XTC_PATH" \
    -n "$NDX_TEMP" \
    -o "$TEMP_NOJUMP" \
    -pbc nojump \
    -center

# 3. Step 2: Cluster the partner around chain A and output only the selected complex
echo -e "${CENTER_GROUP}\n${CENTER_GROUP}\n${OUTPUT_GROUP}" | gmx trjconv \
    -s "$TPR_PATH" \
    -f "$TEMP_NOJUMP" \
    -n "$NDX_TEMP" \
    -o "$CLEAN_XTC" \
    -pbc cluster \
    -center

# Housekeeping
rm -f "$NDX_TEMP" "$TEMP_NOJUMP"

echo "=================================================="
echo "✅ Phase 1 Complete!"
echo " Saved filtered trajectory to: ${CLEAN_XTC}"
echo "=================================================="
