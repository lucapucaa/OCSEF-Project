#!/bin/bash
set -e
set -o pipefail

module load Gromacs 2>/dev/null || true

DATA_DIR="../data"
INPUT_DIR="../input"
OUTPUT_DIR="../results/figures"

PDB_PATH="${INPUT_DIR}/$1"
TRAJ_PATH="${DATA_DIR}/$2"
USE_CHAIN_B="${3:-false}"
PARTNER_CHAIN="${4:-B}"
RUN_ID="${5:-replica_1}"
NDX_TEMP="${DATA_DIR}/${RUN_ID}_temp_quality.ndx"

mkdir -p "$OUTPUT_DIR"

echo "=== Phase 2: Quality Metrics (${RUN_ID}) ==="

# 1. Build Complex index group (Chain A + optional Chain B)
if [[ "$USE_CHAIN_B" == "true" ]]; then
    printf "chain A\nchain %s\nq\n" "$PARTNER_CHAIN" | gmx make_ndx -f "$PDB_PATH" -o "$NDX_TEMP" > /dev/null 2>&1
    TOTAL=$(grep -c '^\[' "$NDX_TEMP")
    IDX_A=$((TOTAL - 2))
    IDX_B=$((TOTAL - 1))
    printf "name %d Chain_A\nname %d Chain_B\n%d | %d\nname %d Complex\nq\n" \
        "$IDX_A" "$IDX_B" "$IDX_A" "$IDX_B" "$TOTAL" \
        | gmx make_ndx -f "$PDB_PATH" -n "$NDX_TEMP" -o "$NDX_TEMP" > /dev/null 2>&1
else
    printf "chain A\nq\n" | gmx make_ndx -f "$PDB_PATH" -o "$NDX_TEMP" > /dev/null 2>&1
    TOTAL=$(grep -c '^\[' "$NDX_TEMP")
    printf "name %d Complex\nq\n" "$((TOTAL - 1))" \
        | gmx make_ndx -f "$PDB_PATH" -n "$NDX_TEMP" -o "$NDX_TEMP" > /dev/null 2>&1
fi

# 2. GROMACS metrics
echo -e "C-alpha\nC-alpha" | gmx rms -s "$PDB_PATH" -f "$TRAJ_PATH" -n "$NDX_TEMP" -o "${DATA_DIR}/${RUN_ID}_rmsd.xvg"
echo -e "C-alpha" | gmx rmsf -s "$PDB_PATH" -f "$TRAJ_PATH" -n "$NDX_TEMP" -o "${DATA_DIR}/${RUN_ID}_rmsf_per_res.xvg" -res
echo -e "Complex" | gmx gyrate -s "$PDB_PATH" -f "$TRAJ_PATH" -n "$NDX_TEMP" -o "${DATA_DIR}/${RUN_ID}_gyrate.xvg"

# 3. Plotting (Å)
python - <<EOF
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import mdtraj as md
from matplotlib.colors import ListedColormap

def save_line(x, y, title, xlabel, ylabel, out_path, color="#D81B60", avg=False):
    plt.figure(figsize=(8, 4))
    if avg:
        plt.plot(x, y, color=color, alpha=0.35, linewidth=1.0, label="Raw Trajectory")
        plt.plot(x, np.convolve(y, np.ones(10)/10, mode='same'), color="#880E4F", linewidth=2.0, label="Running Average")
        plt.legend(loc="upper left", frameon=True)
    else:
        plt.plot(x, y, color=color, linewidth=1.5)
    plt.title(title, fontsize=12, fontweight="bold")
    plt.xlabel(xlabel)
    plt.ylabel(ylabel)
    plt.grid(True, linestyle=":", alpha=0.6)
    plt.xlim(x[0], x[-1])
    plt.tight_layout()
    plt.savefig(out_path, dpi=300)
    plt.close()

# RMSD
d = np.loadtxt("${DATA_DIR}/${RUN_ID}_rmsd.xvg", comments=["@", "#"])
t = d[:, 0] / 1000.0 if d[:, 0].max() > 1000 else d[:, 0]
save_line(t, d[:, 1] * 10.0, "RMSD: Trajectory Stability", "Time (ns)", "RMSD (Å)", "${OUTPUT_DIR}/${RUN_ID}_rmsd.png", avg=True)

# RMSF
d = np.loadtxt("${DATA_DIR}/${RUN_ID}_rmsf_per_res.xvg", comments=["@", "#"])
save_line(d[:, 0], d[:, 1] * 10.0, "Per-Residue Structural Fluctuation (RMSF)", "Residue Number", "RMSF (Å)", "${OUTPUT_DIR}/${RUN_ID}_rmsf.png")

# Radius of Gyration
d = np.loadtxt("${DATA_DIR}/${RUN_ID}_gyrate.xvg", comments=["@", "#"])
t = d[:, 0] / 1000.0 if d[:, 0].max() > 1000 else d[:, 0]
save_line(t, d[:, 1] * 10.0, "Radius of Gyration", "Time (ns)", "Rg (Å)", "${OUTPUT_DIR}/${RUN_ID}_radius_of_gyration.png", color="black")

# DSSP Secondary Structure Timeline
traj = md.load("${TRAJ_PATH}", top="${PDB_PATH}", stride=10)
dssp = md.compute_dssp(traj, simplified=True)
num_dssp = np.where(dssp == 'H', 1, np.where(dssp == 'E', 2, 0))
t_axis = traj.time / 1000.0 if traj.time.max() > 1000 else traj.time
res = [r.resSeq for r in traj.topology.residues if r.is_protein]

plt.figure(figsize=(10, 5))
plt.imshow(num_dssp[:, :len(res)].T, aspect='auto', origin='lower',
           cmap=ListedColormap(['#e0e0e0', '#d62728', '#1f77b4']),
           extent=[t_axis[0], t_axis[-1], res[0], res[-1]])
plt.title("Secondary Structure Timeline (DSSP)", fontsize=12, fontweight="bold")
plt.xlabel("Time (ns)")
plt.ylabel("Residue ID")
cbar = plt.colorbar(ticks=[0.33, 1.0, 1.66])
cbar.set_ticklabels(['Loop / Coil', 'Alpha-Helix', 'Beta-Sheet'])
plt.tight_layout()
plt.savefig("${OUTPUT_DIR}/${RUN_ID}_secondary_structure_timeline.png", dpi=300)
plt.close()
EOF

rm -f "$NDX_TEMP"
echo "✅ Phase 2 Complete: ${OUTPUT_DIR}/${RUN_ID}_*.png"