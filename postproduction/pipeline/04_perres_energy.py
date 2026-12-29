from energyextract import Simul
import MDAnalysis as mda
import numpy as np
import argparse
import os

parser = argparse.ArgumentParser(description="Extraction of Interaction Energy Streamlined for BaNDyT")
parser.add_argument("--pdb", required=True, help="Filename of system PDB topology (in ../input/)")
parser.add_argument("--xtc", required=True, help="Filename of trajectory XTC (in ../data/)")
parser.add_argument("--run_id", required=True, help="Prefix name for the run")
parser.add_argument("--top", required=True, help="Filename of topology file (in ../input/)")
args = parser.parse_args()

input_dir = "../input"
data_dir = "../data"

pdb_path = os.path.join(input_dir, args.pdb)
top_path = os.path.join(input_dir, args.top)
xtc_path = os.path.join(data_dir, args.xtc)
out_csv = os.path.join(data_dir, f"{args.run_id}_interaction_energies.csv")

system = Simul(pdb_file=pdb_path, xtc_file=xtc_path, verbose=True)
system.IncludeTopology(path_top=top_path, include_dir=input_dir)
system.get_exclusions()

lj, col = system.get_Energy_perres(start=0, stop=-1, selection="protein")

u = mda.Universe(pdb_path)
header_line = ",".join(f"{res.resname}{res.resnum}" for res in u.select_atoms("protein").residues)

np.savetxt(out_csv, lj + col, delimiter=",", header=header_line, comments="")
print(f"✅ Saved: {out_csv}")