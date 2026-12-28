#!/bin/bash
#!/bin/bash
#SBATCH --job-name=stitch_usp30_apo
#SBATCH --partition=cpu        # Change to your cluster's CPU/short partition name
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=logs/stitch_%j.out
#SBATCH --error=logs/stitch_%j.err
set -e
set -o pipefail

module load Gromacs

GMX="gmx"
PROD_STEP="gromacs/step5"
CNT_MAX=10

OUT_DIR="analysis"
mkdir -p "${OUT_DIR}"

RAW_XTC="${OUT_DIR}/step5_raw_combined.xtc"
CLEAN_XTC="${OUT_DIR}/step5_combined_centered.xtc"
TPR="${PROD_STEP}_1.tpr"

# Build the list of trajectory files in order (step5_1.xtc ... step5_10.xtc)
XTC_LIST=()
for ((CNT=1; CNT<=CNT_MAX; CNT++)); do
    XTC_LIST+=("${PROD_STEP}_${CNT}.xtc")
done

echo "=== 1. Concatenating ${CNT_MAX} trajectory chunks ==="
$GMX trjcat -f "${XTC_LIST[@]}" -o "${RAW_XTC}"

echo "=== 2. Removing PBC jumps and making molecules whole ==="
# Piping "Protein" (or "SOLU") automatically selects that group for output
echo "SOLU" | $GMX trjconv -s "${TPR}" -f "${RAW_XTC}" -o "${OUT_DIR}/tmp_whole.xtc" -pbc whole

echo "=== 3. Centering complex in box ==="
# First "SOLU" = group to center on, second "SOLU" = group to write out
printf "SOLU\nSOLU\n" | $GMX trjconv -s "${TPR}" -f "${OUT_DIR}/tmp_whole.xtc" -o "${OUT_DIR}/tmp_center.xtc" -center -pbc mol -ur compact

echo "=== 4. Aligning (rot+trans fit) to remove drifting ==="
# First "Backbone" = group to fit on, second "SOLU" = group to write out
printf "Backbone\nSOLU\n" | $GMX trjconv -s "${TPR}" -f "${OUT_DIR}/tmp_center.xtc" -o "${CLEAN_XTC}" -fit rot+trans

# Optional: clean up intermediate files to save disk space
rm -f "${OUT_DIR}/tmp_whole.xtc" "${OUT_DIR}/tmp_center.xtc"

echo "=== Done! ==="
echo "Combined raw trajectory:      ${RAW_XTC}"
echo "Centered & aligned for BaNDyT: ${CLEAN_XTC}"
