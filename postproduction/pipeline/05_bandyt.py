import os
import sys
import pickle
import argparse
import pandas as pd
import networkx as nx

# Change BaNDyT path to your local installation
def run_bandyt_analysis(run_id, restarts, stride=100, var_thresh=0.2, bandyt_path="/home/lchill/work/dyrk1a-project/Simulation_data/bandyt/bandyt/"):
    data_dir = "../data"
    output_dir = "../results/figures"
    os.makedirs(data_dir, exist_ok=True)
    os.makedirs(output_dir, exist_ok=True)

    # Inject BaNDyT path
    bandyt_path = os.path.abspath(bandyt_path.rstrip('/'))
    for p in (bandyt_path, os.path.dirname(bandyt_path)):
        if p not in sys.path:
            sys.path.insert(0, p)

    import bandyt
    if hasattr(bandyt, 'bandyt'):
        bandyt = bandyt.bandyt

    input_csv = os.path.join(data_dir, f"{run_id}_interaction_energies.csv")
    temp_csv = os.path.join(data_dir, f"temp_downsampled_{run_id}.csv")
    pickle_out = os.path.join(data_dir, f"{run_id}.pickle")
    props_out = os.path.join(data_dir, f"{run_id}-properties")
    edge_csv = os.path.join(data_dir, f"{run_id}_edge_list.csv")
    model_pkl = os.path.join(data_dir, f"{run_id}_model.pkl")

    # 1. Downsample and drop static residues
    df = pd.read_csv(input_csv).iloc[::stride].copy()
    if 'Frame' in df.columns:
        df = df.drop(columns=['Frame'])
    df = df.loc[:, df.var(numeric_only=True) > var_thresh]
    print(f"=== BaNDyT ({run_id}): {df.shape[0]} frames x {df.shape[1]} active residues ===")
    df.to_csv(temp_csv, index=False)

    # 2. Discretize & run Bayesian structure search
    dt = bandyt.read_input_file(temp_csv)
    ofunc = getattr(bandyt, 'cmu', None)
    srch = bandyt.search(dt, ofunc=ofunc) if ofunc else bandyt.search(dt)
    srch.restarts(nrestarts=restarts)

    # 3. Export DOT / PDF inside data_dir
    orig_cwd = os.getcwd()
    try:
        os.chdir(os.path.abspath(data_dir))
        srch.dot(path=run_id)
    finally:
        os.chdir(orig_cwd)

    dot_file = next((p for p in [os.path.join(data_dir, f"{run_id}.dot"),
                                 os.path.join(data_dir, run_id)] if os.path.exists(p)), None)
    if dot_file:
        try:
            import pydot
            (graph,) = pydot.graph_from_dot_file(dot_file)
            graph.write_pdf(os.path.join(output_dir, f"{run_id}_bayesian_network.pdf"))
        except Exception as e:
            print(f"⚠️ PDF rendering skipped: {e}")

    # 4. Convert to igraph & export properties
    bandyt.convert_bn_to_igraph(srch, fout=pickle_out, format="pickle")
    bandyt.getGraphProp(pickle_out, props_out)
    if os.path.exists(temp_csv):
        os.remove(temp_csv)

    # 5. Flatten edge list & save NetworkX DiGraph
    with open(pickle_out, "rb") as f:
        g = pickle.load(f)

    v_attrs = g.vs.attribute_names()
    e_attrs = g.es.attribute_names()
    name_attr = "name" if "name" in v_attrs else ("label" if "label" in v_attrs else None)
    w_attr = next((a for a in ("weight", "influence", "probability", "score") if a in e_attrs), None)

    edges_df = pd.DataFrame([
        {
            "Source": g.vs[e.source][name_attr] if name_attr else str(e.source),
            "Target": g.vs[e.target][name_attr] if name_attr else str(e.target),
            "Weight": e[w_attr] if w_attr else 1.0,
        }
        for e in g.es
    ])
    edges_df = edges_df[edges_df["Source"] != edges_df["Target"]].copy()
    edges_df.to_csv(edge_csv, index=False)

    G_nx = nx.from_pandas_edgelist(edges_df, "Source", "Target", edge_attr="Weight", create_using=nx.DiGraph())
    with open(model_pkl, "wb") as f:
        pickle.dump(G_nx, f)

    print(f"✅ Saved {len(edges_df)} edges to {edge_csv}")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Streamlined BaNDyT Structure Learning")
    parser.add_argument("--run_id", required=True)
    parser.add_argument("--restarts", type=int, default=50)
    parser.add_argument("--stride", type=int, default=100)
    args = parser.parse_args()
    run_bandyt_analysis(args.run_id, args.restarts, stride=args.stride)