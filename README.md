# Cosine similarity of proteins from ESM-2 (650M) embeddings

Computes pairwise cosine similarity between proteins using mean-pooled
embeddings from ESM-2 `esm2_t33_650M_UR50D` (1280 dimensions), and lists the
most similar proteins for each one.

## Input

A CSV with one row per protein:

| Protein_ID | Sequence_Length | ESM2_0 | ... | ESM2_1279 |
|---|---|---|---|---|

Embeddings are the per-residue last-layer vectors of ESM-2 averaged over all
residues (special start/end tokens removed). Sequences longer than 1022
residues must be truncated or windowed before embedding; state which you used.

## Usage

```bash
pip install -r requirements.txt
python3 cosine_similarity.py ESM2_embeddings.csv --outdir results
python3 cosine_similarity.py ESM2_embeddings.csv --heatmap   # optional clustered heatmap
```

## Method

1. Select the `ESM2_*` columns (`Sequence_Length` is excluded).
2. Standardize each dimension (mean 0, unit variance) with `StandardScaler`.
   ESM-2 embeddings share a large common component, so without this almost
   every pair looks highly similar. Use `--no-scale` to skip.
3. Compute cosine similarity, `(A . B) / (|A| |B|)`, for all protein pairs.
4. Report the similarity distribution and the top-k neighbours per protein.

## Outputs

- `cosine_similarity_all.csv`: full N x N matrix
- `nearest_neighbours_all.csv`: top-k most similar proteins per protein
- `cosine_heatmap_all.png`: clustered heatmap (with `--heatmap`)

## Notes

- Interpret scores relative to the printed median and 99th percentile; there is
  no universal cutoff for "similar".
- Similarity reflects sequence-derived relatedness only. It does not show
  interaction, expression or shared function.
- Large output files are git-ignored; deposit them on Zenodo/Figshare if needed.

## License

Add a license of your choice (e.g. MIT).
