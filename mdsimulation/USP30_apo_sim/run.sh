#!/bin/bash
#SBATCH --job-name=usp30_apo           # Job name
#SBATCH --partition=gpu-a100          # Targets the active A100 nodes
#SBATCH --gres=gpu:1                  # Allocates 1 GPU per replica
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=20G
#SBATCH --time=7-00:00:00             # Max limit for A100 partition
#SBATCH --output=logs/slurm_%j.out    # Overall SLURM stdout log
#SBATCH --error=logs/slurm_%j.err     # Overall SLURM stderr log
set -e
set -o pipefail                       # Ensures pipeline fails if gmx fails before tee

module load Gromacs

GMX="gmx"
INIT="gromacs/step3_input"
MINI="gromacs/step4.0_minimization"
NVT="gromacs/step4.1_nvt"
NPT="gromacs/step4.2_npt"
PROD_MDP="gromacs/step5_production"
PROD_STEP="gromacs/step5"

LOG_DIR="logs"
mkdir -p "${LOG_DIR}"

CNT_MAX=10

echo "=== 1. Energy Minimization ==="
$GMX grompp -f ${MINI}.mdp -o ${MINI}.tpr -c ${INIT}.gro -r ${INIT}.gro -p topol.top -n index.ndx -maxwarn 1 \
    2>&1 | tee "${LOG_DIR}/step4.0_minimization_grompp.log"
$GMX mdrun -v -deffnm ${MINI} -g "${LOG_DIR}/step4.0_minimization.log" \
    2>&1 | tee "${LOG_DIR}/step4.0_minimization_stdout.log"

echo "=== 2. NVT Equilibration ==="
$GMX grompp -f ${NVT}.mdp -o ${NVT}.tpr -c ${MINI}.gro -r ${INIT}.gro -p topol.top -n index.ndx -maxwarn 1 \
    2>&1 | tee "${LOG_DIR}/step4.1_nvt_grompp.log"
$GMX mdrun -v -deffnm ${NVT} -g "${LOG_DIR}/step4.1_nvt.log" \
    2>&1 | tee "${LOG_DIR}/step4.1_nvt_stdout.log"

echo "=== 3. NPT Equilibration ==="
$GMX grompp -f ${NPT}.mdp -o ${NPT}.tpr -c ${NVT}.gro -t ${NVT}.cpt -r ${INIT}.gro -p topol.top -n index.ndx -maxwarn 1 \
    2>&1 | tee "${LOG_DIR}/step4.2_npt_grompp.log"
$GMX mdrun -v -deffnm ${NPT} -g "${LOG_DIR}/step4.2_npt.log" \
    2>&1 | tee "${LOG_DIR}/step4.2_npt_stdout.log"

echo "=== 4. Production MD ==="
for ((CNT=1; CNT<=CNT_MAX; CNT++)); do
    echo "--- Running production chunk ${CNT}/${CNT_MAX} ---"
    if [ "$CNT" -eq 1 ]; then
        $GMX grompp -f ${PROD_MDP}.mdp -o ${PROD_STEP}_${CNT}.tpr -c ${NPT}.gro -t ${NPT}.cpt -p topol.top -n index.ndx -maxwarn 1 \
            2>&1 | tee "${LOG_DIR}/step5_${CNT}_grompp.log"
    else
        PREV=$((CNT - 1))
        $GMX grompp -f ${PROD_MDP}.mdp -o ${PROD_STEP}_${CNT}.tpr -c ${PROD_STEP}_${PREV}.gro -t ${PROD_STEP}_${PREV}.cpt -p topol.top -n index.ndx -maxwarn 1 \
            2>&1 | tee "${LOG_DIR}/step5_${CNT}_grompp.log"
    fi
    $GMX mdrun -v -deffnm ${PROD_STEP}_${CNT} -g "${LOG_DIR}/step5_${CNT}.log" \
        2>&1 | tee "${LOG_DIR}/step5_${CNT}_stdout.log"
done

echo "=== Done! ==="
