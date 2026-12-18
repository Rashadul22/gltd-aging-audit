"""Phase 0: read ONLY the structure of the cellNexus pseudobulk h5ad over HTTP range requests.
No expression values, no age statistics. Writes results/phase0_cellnexus_schema.txt"""
import sys, fsspec, h5py
URL = "https://zenodo.org/records/22668580/files/pseudobulk_se.h5ad?download=1"
out = []
with fsspec.open(URL, "rb", block_size=4*2**20) as fh, h5py.File(fh, "r") as f:
    out.append(f"top keys: {list(f.keys())}")
    for grp in ["obs", "var"]:
        g = f[grp]
        cols = [k for k in g.keys() if k != "__categories"]
        out.append(f"{grp} n={g.attrs.get('_index') and len(g[g.attrs['_index']]) if '_index' in g.attrs else '?'} cols={cols}")
    for grp in ["X", "layers", "obsm", "uns"]:
        if grp in f:
            g = f[grp]
            out.append(f"{grp}: " + (str(dict(g.attrs)) if isinstance(g, h5py.Group) and not len(g.keys()) else str(list(g.keys()) if isinstance(g, h5py.Group) else g.shape)))
            if grp == "X" and isinstance(g, h5py.Group):
                out.append(f"X attrs {dict(g.attrs)}")
open("results/phase0_cellnexus_schema.txt", "w").write("\n".join(map(str, out)))
print("\n".join(map(str, out))[:3000])
