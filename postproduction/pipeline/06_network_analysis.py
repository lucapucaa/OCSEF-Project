import os
import re
import argparse
import pandas as pd
import numpy as np
import networkx as nx
import MDAnalysis as mda
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D


def analyze_network_topology(
    run_id,
    pdb_file,
    mutations_csv="../data/usp30_mutations_list.csv",
    target_chain="A",
    strong_thresh=0.70,
):
    data_dir = "../data"
    output_dir = "../results/figures"
    os.makedirs(output_dir, exist_ok=True)

    edge_list_csv = os.path.join(data_dir, f"{run_id}_edge_list.csv")
    metrics_csv = os.path.join(data_dir, f"{run_id}_centrality_metrics.csv")

    # 1. Load USP30 functional/mutation residue numbers
    mutation_resnums = set()
    if mutations_csv and os.path.exists(mutations_csv):
        df_mut = pd.read_csv(mutations_csv, sep=None, engine='python')
        if "Residue_Number" in df_mut.columns:
            mutation_resnums = {str(int(x)) for x in df_mut["Residue_Number"].dropna()}
        else:
            mask = df_mut.apply(lambda col: col.astype(str).str.lower().str.contains('missense', na=False)).any(axis=1)
            df_filt = df_mut[mask] if mask.any() else df_mut
            for val in df_filt.values.ravel():
                for m in re.findall(r'\d+', str(val)):
                    if 2 <= len(m) and int(m) < 2000:
                        mutation_resnums.add(m)
        print(f"Loaded {len(mutation_resnums)} target residues for Chain {target_chain} from {mutations_csv}")
    else:
        print(f"⚠️ Mutation CSV not found at '{mutations_csv}'. Proceeding without highlights.")

    # 2. Build directed graph & translator from PDB
    u = mda.Universe(pdb_file)
    solvent = {"SOL", "WAT", "HOH", "TIP3", "CL", "NA", "MG", "POT", "SOD", "CLA"}
    node_translator = {}
    G = nx.DiGraph()

    for res in u.residues:
        if res.resname not in solvent:
            raw_chain = getattr(res.atoms[0], "chainID", "") or getattr(res, "segid", "") or "A"
            chain = raw_chain.strip()[:1] or "A"
            node_name = f"{chain}:{res.resname}:{res.resnum}"
            G.add_node(node_name)
            # setdefault keeps Chain A if Chain B (Ub) shares a residue number (e.g., 72, 75, 76)
            node_translator.setdefault(str(res.resnum), node_name)
            node_translator.setdefault(f"{res.resname}{res.resnum}", node_name)
            node_translator[f"{chain}:{res.resname}{res.resnum}"] = node_name

    df_edges = pd.read_csv(edge_list_csv)
    for _, row in df_edges.iterrows():
        src = node_translator.get(str(row["Source"]), str(row["Source"]))
        tgt = node_translator.get(str(row["Target"]), str(row["Target"]))
        if src in G and tgt in G:
            G.add_edge(src, tgt, weight=float(row["Weight"]))

    # 3. Centrality metrics
    w_deg = dict(G.degree(weight='weight'))
    btw = nx.betweenness_centrality(G, weight='weight')
    pd.DataFrame({"Weighted_Degree": pd.Series(w_deg), "Betweenness": pd.Series(btw)}) \
        .sort_values("Weighted_Degree", ascending=False).to_csv(metrics_csv)

    # 4. Layout (keep only connected nodes)
    G_layout = nx.Graph()
    for u_n, v_n, d in G.edges(data=True):
        G_layout.add_edge(u_n, v_n, weight=d.get("weight", 0.0))
    G_layout = G_layout.subgraph([n for n, deg in G_layout.degree() if deg >= 1]).copy()

    hub_thr = np.percentile(list(w_deg.values()), 90) if w_deg else 0.0
    btw_thr = np.percentile(list(btw.values()), 90) if btw else 0.0
    pos = nx.spring_layout(G_layout, k=1.2, scale=2.5, iterations=200, seed=42, weight='weight')

    def is_target_residue(node):
        parts = node.split(":")
        return len(parts) == 3 and parts[0] == target_chain and parts[2] in mutation_resnums

    # Dynamic-radius overlap relaxation
    nodes = list(G_layout.nodes())
    def node_radius(n):
        is_hub = w_deg.get(n, 0) >= hub_thr
        is_mut = is_target_residue(n)
        return 0.40 if (is_mut and is_hub) else (0.25 if is_hub else 0.05)

    radii = {n: node_radius(n) for n in nodes}
    for _ in range(150):
        moved = False
        for i, n1 in enumerate(nodes):
            for n2 in nodes[i + 1:]:
                dx, dy = pos[n1][0] - pos[n2][0], pos[n1][1] - pos[n2][1]
                dist = np.hypot(dx, dy)
                min_dist = radii[n1] + radii[n2] + 0.06
                if dist < min_dist:
                    moved = True
                    if dist == 0:
                        dx, dy = np.random.rand(), np.random.rand()
                        dist = np.hypot(dx, dy)
                    push = (min_dist - dist) * 0.18
                    pos[n1] += np.array([dx / dist, dy / dist]) * push
                    pos[n2] -= np.array([dx / dist, dy / dist]) * push
        if not moved:
            break

    # 5. Node/edge styling
    node_colors, node_sizes, node_edge_colors, node_lw = [], [], [], []
    red_mut_nodes, clean_labels = set(), {}

    for n in nodes:
        parts = n.split(":")
        is_mut = is_target_residue(n)
        is_hub = w_deg.get(n, 0) >= hub_thr
        is_btw = btw.get(n, 0) >= btw_thr

        node_edge_colors.append("#263238" if is_btw else "#CFD8DC")
        node_lw.append(1.5 if is_btw else 0.4)

        if is_mut and is_hub:
            node_colors.append("#D32F2F"); node_sizes.append(850); red_mut_nodes.add(n)
            clean_labels[n] = f"{parts[1]}-{parts[2]}" if len(parts) == 3 else n
        elif is_mut:
            node_colors.append("#FF9800"); node_sizes.append(60)
        elif is_hub:
            node_colors.append("#1565C0"); node_sizes.append(600)
        else:
            node_colors.append("#90A4AE"); node_sizes.append(45)

    bg_edges, strong_edges, highways = [], [], []
    for u_n, v_n, d in G.edges(data=True):
        if u_n in G_layout and v_n in G_layout:
            if d.get("weight", 0.0) >= strong_thresh:
                (highways if (u_n in red_mut_nodes or v_n in red_mut_nodes) else strong_edges).append((u_n, v_n))
            else:
                bg_edges.append((u_n, v_n))

    legend = [
        Line2D([0], [0], marker='o', color='w', label='Critical Hub + Key USP30 Residue (Red)', markerfacecolor='#D32F2F', markersize=10),
        Line2D([0], [0], marker='o', color='w', label='Critical Hub (Blue)', markerfacecolor='#1565C0', markersize=8),
        Line2D([0], [0], marker='o', color='w', label='Key USP30 Residue (Orange)', markerfacecolor='#FF9800', markersize=5),
        Line2D([0], [0], marker='o', color='w', label='Allosteric Bridge (Charcoal Border)', markerfacecolor='none', markeredgecolor='#263238', markeredgewidth=1.5, markersize=8),
        Line2D([0], [0], lw=1.8, color='#E91E63', label='Allosteric Communication Highway'),
        Line2D([0], [0], lw=1.0, color='#37474F', label='Functional Pathway'),
    ]

    def draw_base():
        nx.draw_networkx_edges(G_layout, pos, edgelist=bg_edges, width=0.6, edge_color="#90A4AE", alpha=0.75, arrows=True, arrowstyle="->", arrowsize=4, node_size=node_sizes)
        nx.draw_networkx_edges(G_layout, pos, edgelist=strong_edges, width=0.6, edge_color="#37474F", alpha=0.75, arrows=True, arrowstyle="->", arrowsize=6, node_size=node_sizes)
        nx.draw_networkx_edges(G_layout, pos, edgelist=highways, width=1.5, edge_color="#E91E63", alpha=0.95, arrows=True, arrowstyle="->", arrowsize=10, node_size=node_sizes)
        nx.draw_networkx_nodes(G_layout, pos, node_size=node_sizes, node_color=node_colors, edgecolors=node_edge_colors, linewidths=node_lw)
        plt.legend(handles=legend, loc='upper left', fontsize=20, labelspacing=0.35, handletextpad=0.5, handlelength=1.2, borderpad=0.5, frameon=True, facecolor='white', edgecolor='#CFD8DC')

    # Save unlabeled & labeled plots
    for suffix, show_labels in [("publication", False), ("labeled", True)]:
        plt.figure(figsize=(16, 16))
        draw_base()
        if show_labels:
            for n, label in clean_labels.items():
                x, y = pos[n]
                mag = np.hypot(x, y)
                dx, dy = (x / mag, y / mag) if mag > 0 else (1.0, 1.0)
                plt.text(x + dx * 0.22, y + dy * 0.22, label, fontsize=16, fontweight="bold",
                         color="#D32F2F", ha='center', va='center',
                         bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#D32F2F", alpha=0.95, lw=1.6))
        plt.axis("off")
        plt.tight_layout()
        plt.savefig(os.path.join(output_dir, f"{run_id}_network_topology_{suffix}.png"), dpi=300)
        plt.close()

    print(f"✅ Saved network topology plots to {output_dir}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--run_id", required=True)
    parser.add_argument("--pdb", required=True)
    parser.add_argument("--mutations", default="../data/usp30_mutations_list.csv")
    parser.add_argument("--target_chain", default="A")
    args = parser.parse_args()
    analyze_network_topology(args.run_id, args.pdb, args.mutations, args.target_chain)