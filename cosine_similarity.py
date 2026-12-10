#!/usr/bin/env python3
"""Cosine similarity between proteins using ESM-2 (650M) embeddings.

Input CSV format:
    Protein_ID, Sequence_Length, ESM2_0, ESM2_1, ..., ESM2_1279
Each row is one protein; the ESM2_* columns are the mean-pooled
per-residue embeddings from esm2_t33_650M_UR50D (1280 dimensions).

Outputs (written to --outdir):
    cosine_similarity_all.csv      full N x N similarity matrix
    nearest_neighbours_all.csv     top-k most similar proteins for each protein
    cosine_heatmap_all.png         clustered heatmap, no labels (optional)
"""
import argparse
import os

import numpy as np
import pandas as pd
from sklearn.metrics.pairwise import cosine_similarity
from sklearn.preprocessing import StandardScaler


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("embeddings", help="CSV file of ESM-2 embeddings")
    p.add_argument("--id-col", default="Protein_ID", help="ID column name")
    p.add_argument("--outdir", default="results", help="output folder")
    p.add_argument("--top-k", type=int, default=10, help="neighbours per protein")
    p.add_argument("--no-scale", action="store_true",
                   help="skip StandardScaler (raw cosine; values are usually all high)")
    p.add_argument("--heatmap", action="store_true",
                   help="also draw a clustered heatmap (slow for thousands of proteins)")
    args = p.parse_args()

    os.makedirs(args.outdir, exist_ok=True)

    df = pd.read_csv(args.embeddings, index_col=args.id_col)
    X = df.filter(regex=r"^ESM2_\d+$").values
    print(f"Loaded {X.shape[0]} proteins x {X.shape[1]} dimensions")
    if np.isnan(X).any():
        raise SystemExit("NaN values found in embeddings; fix the input file.")

    if not args.no_scale:
        X = StandardScaler().fit_transform(X)

    sim = pd.DataFrame(cosine_similarity(X), index=df.index, columns=df.index).round(4)
    sim.to_csv(os.path.join(args.outdir, "cosine_similarity_all.csv"))

    vals = sim.values[np.triu_indices_from(sim.values, k=1)]
    print(f"pairs: {len(vals)}  mean: {vals.mean():.3f}  median: {np.median(vals):.3f}")
    print("percentiles 50/90/99:", np.percentile(vals, [50, 90, 99]).round(3))

    rows = []
    for pid in sim.index:
        top = sim.loc[pid].drop(pid).nlargest(args.top_k)
        for rank, (nid, v) in enumerate(top.items(), 1):
            rows.append([pid, rank, nid, v])
    pd.DataFrame(rows, columns=["Protein_ID", "Rank", "Neighbour_ID", "Cosine"]).to_csv(
        os.path.join(args.outdir, "nearest_neighbours_all.csv"), index=False)

    if args.heatmap:
        import matplotlib
        matplotlib.use("Agg")
        import seaborn as sns
        g = sns.clustermap(sim, cmap="viridis", xticklabels=False,
                           yticklabels=False, figsize=(10, 10), method="average")
        g.savefig(os.path.join(args.outdir, "cosine_heatmap_all.png"), dpi=300)

    print(f"Done. Results in {args.outdir}/")


if __name__ == "__main__":
    main()
