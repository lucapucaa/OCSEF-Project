import os
import sys
import argparse
import pandas as pd


def generate_pymol_network(run_id, pdb_filename, threshold):
    data_dir = "../data"
    input_dir = "../input"
    output_dir = "../results/figures"

    os.makedirs(output_dir, exist_ok=True)

    edge_list_csv = os.path.join(data_dir, f"{run_id}_edge_list.csv")
    pdb_path = os.path.join(input_dir, pdb_filename)
    pdb_abs_path = os.path.abspath(pdb_path)
    pml_output = os.path.join(output_dir, f"{run_id}_network_3d.pml")

    if not os.path.exists(edge_list_csv):
        print(f"❌ Error: Edge list file '{edge_list_csv}' not found!")
        sys.exit(1)

    if not os.path.exists(pdb_path):
        print(f"❌ Error: PDB file '{pdb_path}' not found!")
        sys.exit(1)

    print("=== Generating 3D PyMOL Network Visualization Script ===")
    print(f"System ID: {run_id}")
    print(f"PDB Source: {pdb_abs_path}")
    print(f"Correlation Threshold: >= {threshold}")

    df = pd.read_csv(edge_list_csv)
    df_filtered = df[df["Weight"].abs() >= threshold].copy()
    print(f"Found {len(df_filtered)} strong functional pathways above threshold.")

    if len(df_filtered) == 0:
        print("❌ Error: No edges found above the specified threshold!")
        print("Please lower the --threshold parameter and run again.")
        sys.exit(1)

    # Calculate Node Strength (Weighted Degree) based on filtered network
    node_strengths = {}
    for _, row in df_filtered.iterrows():
        src, tgt, w = row["Source"], row["Target"], abs(row["Weight"])
        node_strengths[src] = node_strengths.get(src, 0.0) + w
        node_strengths[tgt] = node_strengths.get(tgt, 0.0) + w

    max_strength = max(node_strengths.values()) if node_strengths else 1.0

    pml_lines = [
        "# ==========================================================================",
        f"# PyMOL 3D Network Visualization Script for {run_id}",
        "# Generated automatically by 07_pymol_network.py",
        "# ==========================================================================",
        "reinitialize",
        "bg_color white",
        "",
        "# Load and style the protein structure",
        f"load {pdb_abs_path}, system",
        "show cartoon, system",
        "color grey90, system",
        "set cartoon_transparency, 0.0",
        "hide lines, system",
        "hide nonbonded, system",
        "",
        "# ==========================================================================",
        "# 🔴 RENDER NODES (Sleek Micro-Beads scaled by Weighted Degree)",
        "# ==========================================================================",
    ]

    def parse_node(node_str):
        parts = str(node_str).split(":")
        if len(parts) == 3:
            return parts[0], parts[1], parts[2]
        elif len(parts) == 2:
            return "A", parts[0], parts[1]
        else:
            return "A", "UNK", str(node_str)

    rendered_nodes = set()
    for node, strength in node_strengths.items():
        chain, resname, resnum = parse_node(node)
        node_alias = f"node_{chain}_{resname}_{resnum}"
        if node_alias in rendered_nodes:
            continue

        # Sleek sphere scale (0.25 to 0.75) prevents massive sphere collisions
        sphere_scale = 0.25 + (strength / max_strength) * 0.50
        sel_expr = f"system and chain {chain} and resi {resnum} and name CA"

        pml_lines.append(f"select {node_alias}, {sel_expr}")
        pml_lines.append(f"show spheres, {node_alias}")
        pml_lines.append(f"set sphere_scale, {sphere_scale:.3f}, {node_alias}")
        pml_lines.append(f"color red, {node_alias}")
        rendered_nodes.add(node_alias)

    pml_lines.extend([
        "",
        "# ==========================================================================",
        "# 🔴 RENDER EDGES (Ultra-Thin Wireframe Cylinders)",
        "# ==========================================================================",
    ])

    seen_edges = set()
    for _, row in df_filtered.iterrows():
        src, tgt, w = row["Source"], row["Target"], abs(row["Weight"])

        src_chain, src_resname, src_resnum = parse_node(src)
        tgt_chain, tgt_resname, tgt_resnum = parse_node(tgt)

        edge_alias = f"edge_{src_chain}{src_resnum}_{tgt_chain}{tgt_resnum}"
        if edge_alias in seen_edges:
            continue
        seen_edges.add(edge_alias)

        # Super-thin wireframe scaling (0.01 to 0.04)
        if 1.0 - threshold > 0:
            norm_w = max(0.0, min(1.0, (w - threshold) / (1.0 - threshold)))
        else:
            norm_w = 1.0
        cylinder_radius = 0.01 + norm_w * 0.03

        src_sel = f"(system and chain {src_chain} and resi {src_resnum} and name CA)"
        tgt_sel = f"(system and chain {tgt_chain} and resi {tgt_resnum} and name CA)"

        pml_lines.append(f"distance {edge_alias}, {src_sel}, {tgt_sel}")
        pml_lines.append(f"set dash_gap, 0, {edge_alias}")
        pml_lines.append(f"set dash_radius, {cylinder_radius:.3f}, {edge_alias}")
        pml_lines.append(f"color red, {edge_alias}")

    pml_lines.extend([
        "",
        "# Clean up layout and display settings",
        "hide labels, edge_*",
        "set dash_round_ends, 1",
        "deselect",
        "reset",
        "zoom system",
        "",
        "python",
        "print('\\n🎉 3D Allosteric Coupling Network Loaded Successfully!\\n')",
        "python end",
    ])

    with open(pml_output, "w") as f:
        f.write("\n".join(pml_lines))

    print(f"🎉 SUCCESS: PyMOL Network script saved to: {pml_output}")
    print("To open this in PyMOL, run:")
    print(f"  pymol {pml_output}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="3D Kinase Allosteric Network Mapper for PyMOL")
    parser.add_argument("--run_id", required=True, help="Prefix name of the system tracking folder")
    parser.add_argument("--pdb", required=True, help="Filename of the PDB topology inside ../input")
    parser.add_argument("--threshold", type=float, default=0.78, help="Absolute correlation threshold to display as 3D cylinders")

    args = parser.parse_args()
    generate_pymol_network(args.run_id, args.pdb, args.threshold)