"""Phase 0: list category levels of selected obs columns + X storage info (no expression values read)."""
import fsspec, h5py
URL = "https://zenodo.org/records/22668580/files/pseudobulk_se.h5ad?download=1"
out = []
with fsspec.open(URL, "rb", block_size=4*2**20) as fh, h5py.File(fh, "r") as f:
    X = f["X"]; out.append(f"X dtype={X.dtype} chunks={X.chunks} compression={X.compression}")
    out.append(f"uns X_name={f['uns/X_name'][()]}")
    out.append(f"var index head={[v.decode() if isinstance(v,bytes) else v for v in f['var/_index'][:5]]}")
    for c in ["assay", "alive", "empty_droplet", "high_mitochondrion", "scDblFinder.class", "atlas_id", "inferred_distribution"]:
        g = f["obs"][c]
        if isinstance(g, h5py.Group) and "categories" in g:
            cats = [x.decode() if isinstance(x, bytes) else x for x in g["categories"][:]]
            out.append(f"{c} ({len(cats)}): {cats[:40]}")
        else:
            out.append(f"{c}: dtype={g.dtype}")
    for c in ["tissue", "disease", "cell_type_unified_ensemble", "dataset_id", "donor_id", "sample_id"]:
        g = f["obs"][c]; n = len(g["categories"]) if isinstance(g, h5py.Group) else "?"
        out.append(f"{c}: n_levels={n}")
open("results/phase0_cellnexus_categories.txt", "w").write("\n".join(map(str, out)))
print("\n".join(map(str, out))[:4000])
