#!/bin/bash
set -e

GMX="gmx"
INIT="gromacs/step3_input"
MINI="gromacs/step4.0_minimization"
NVT="gromacs/step4.1_nvt"
NPT="gromacs/step4.2_npt"
PROD_MDP="gromacs/step5_production"
PROD_STEP="gromacs/step5"

CNT_MAX=10

echo "=== 1. Energy Minimization ==="
$GMX grompp -f ${MINI}.mdp -o ${MINI}.tpr -c ${INIT}.gro -r ${INIT}.gro -p topol.top -n index.ndx -maxwarn 1
$GMX mdrun -v -deffnm ${MINI}

echo "=== 2. NVT Equilibration ==="
$GMX grompp -f ${NVT}.mdp -o ${NVT}.tpr -c ${MINI}.gro -r ${INIT}.gro -p topol.top -n index.ndx -maxwarn 1
$GMX mdrun -v -deffnm ${NVT}

echo "=== 3. NPT Equilibration ==="
$GMX grompp -f ${NPT}.mdp -o ${NPT}.tpr -c ${NVT}.gro -t ${NVT}.cpt -r ${INIT}.gro -p topol.top -n index.ndx -maxwarn 1
$GMX mdrun -v -deffnm ${NPT}

echo "=== 4. Production MD ==="
for ((CNT=1; CNT<=CNT_MAX; CNT++)); do
    echo "--- Running production chunk ${CNT}/${CNT_MAX} ---"
    if [ "$CNT" -eq 1 ]; then
        $GMX grompp -f ${PROD_MDP}.mdp -o ${PROD_STEP}_${CNT}.tpr -c ${NPT}.gro -t ${NPT}.cpt -p topol.top -n index.ndx -maxwarn 1
    else
        PREV=$((CNT - 1))
        $GMX grompp -f ${PROD_MDP}.mdp -o ${PROD_STEP}_${CNT}.tpr -c ${PROD_STEP}_${PREV}.gro -t ${PROD_STEP}_${PREV}.cpt -p topol.top -n index.ndx -maxwarn 1
    fi
    $GMX mdrun -v -deffnm ${PROD_STEP}_${CNT}
done

echo "=== Done! ==="
