"""Phase 3 step 11: donor units (protocol_v1 section 2) from the local cellNexus pseudobulk h5ad.

Builds ALL adult, normal, 10x (3'/5') donor units (all labels; needed for markers and ambient checks), applies
unit QC, and selects primary strata. Reads counts (X) but computes NO age statistic.
Outputs data/derived/sc/: units.parquet, counts.npy (float32 units x genes), genes.parquet,
units_noUnknown.npz (S6), strata.parquet.
"""
import re, time, sys
from pathlib import Path
import numpy as np, pandas as pd, h5py, scipy.sparse as sp

ROOT = Path(__file__).resolve().parents[1]
DER = ROOT / "data/derived"; OUT = DER / "sc"; OUT.mkdir(parents=True, exist_ok=True)
H5 = ROOT / "data/raw/zenodo/pseudobulk_se.h5ad"
ASSAY = {"EFO:0009899": ("10x3", "v2"), "EFO:0009922": ("10x3", "v3"),
         "EFO:0011025": ("10x5", "v1"), "EFO:0009900": ("10x5", "v2")}
NONSPEC = {"Unknown", "other", "immune", "progenitor", "t", "b", "cytotoxic"}
BRAIN = re.compile(r"cortex|gyrus|brodmann|brain|cerebell|hippocamp|caudate nucleus|putamen|thalam|amygdala",
                   re.I)
MIN_CELLS, MIN_COUNTS = 20, 10_000


def log(m):
    print(f"[{time.strftime('%H:%M:%S')}] {m}", flush=True)


def age_from_stage(s):
    m = re.match(r"^(\d+)-year-old", s) if isinstance(s, str) else None
    return float(m.group(1)) if m else np.nan


def main():
    obs = pd.read_parquet(DER / "cellnexus_pseudobulk_obs.parquet")
    obs["row"] = np.arange(len(obs))
    parts = obs["pb_row"].str.rsplit("___", n=1, expand=True)
    obs["sample_id"] = parts[0]
    obs["label"] = parts[1].str.replace(r"\.\d+$", "", regex=True)
    cen = pd.read_parquet(DER / "census_sample_level.2.3.0.parquet")
    m = obs.merge(cen[["sample_id", "dataset_id", "donor_id", "sex", "assay_ontology_term_id", "disease",
                       "tissue", "development_stage"]], on="sample_id", how="left", validate="m:1")
    assert len(m) == len(obs) and m["dataset_id"].notna().all()
    m = m.sort_values("row").reset_index(drop=True)
    pa = m["assay_ontology_term_id"].map(ASSAY)
    m["platform"] = pa.map(lambda x: x[0] if isinstance(x, tuple) else None)
    m["version"] = pa.map(lambda x: x[1] if isinstance(x, tuple) else None)
    m["age"] = m["age_days"].astype(float) / 365.25
    st = m["development_stage"].map(age_from_stage)
    flow = [("all rows", len(m))]
    keep = m["platform"].notna(); flow.append(("10x 3'/5'", int(keep.sum())))
    keep &= m["disease"] == "normal"; flow.append(("normal", int(keep.sum())))
    keep &= m["age"].notna() & (m["age"] >= 18); flow.append(("adult age_days", int(keep.sum())))
    keep &= ~((st - m["age"]).abs() > 2); flow.append(("stage-age agreement", int(keep.sum())))
    keep &= m["scDblFinder.class"].astype(str) != "doublet"; flow.append(("not doublet", int(keep.sum())))
    a = m[keep].copy()
    a["unit"] = (a["dataset_id"] + "|" + a["donor_id"].astype(str) + "|" + a["platform"] + "|" + a["version"]
                 + "|" + a["tissue"] + "|" + a["label"])
    codes, uniq = pd.factorize(a["unit"])
    a["u"] = codes
    log(f"rows kept {len(a)}; units {len(uniq)}")

    # accumulate counts per unit (and per unit without scDblFinder 'Unknown' rows, for S6)
    with h5py.File(H5, "r") as f:
        X = f["X"]; n_rows, G = X.shape
        genes = [g.decode() if isinstance(g, bytes) else g for g in f["var/_index"][:]]
        acc = np.zeros((len(uniq), G), np.float32)  # counts < 2^24 per cell of matrix: exact
        unk_units = np.unique(a.loc[a["scDblFinder.class"].astype(str) == "Unknown", "u"])
        acc_nu = np.zeros((len(unk_units), G), np.float32)
        pos_nu = {u: i for i, u in enumerate(unk_units)}
        rows = a["row"].values; us = a["u"].values; isunk = (a["scDblFinder.class"].astype(str) == "Unknown").values
        step = X.chunks[0] if X.chunks else 4000
        for s in range(0, n_rows, step):
            e = min(s + step, n_rows)
            sel = (rows >= s) & (rows < e)
            if not sel.any():
                continue
            block = X[s:e, :]
            r = rows[sel] - s; u = us[sel]
            M = sp.csr_matrix((np.ones(len(r)), (u, r)), shape=(len(uniq), e - s))
            acc += (M @ block).astype(np.float32)
            ok = sel.copy(); ok[sel] = ~isunk[sel]
            ok_u = us[ok]; ok_r = rows[ok] - s
            nu_mask = np.isin(ok_u, unk_units)
            if nu_mask.any():
                M2 = sp.csr_matrix((np.ones(nu_mask.sum()), ([pos_nu[x] for x in ok_u[nu_mask]], ok_r[nu_mask])),
                                   shape=(len(unk_units), e - s))
                acc_nu += (M2 @ block).astype(np.float32)
            if (s // step) % 10 == 0:
                log(f"  rows {e}/{n_rows}")
    # integer check (raw counts)
    frac_nonint = float(np.mean(np.abs(acc[:200] - np.round(acc[:200])) > 1e-6))
    log(f"non-integer fraction in first 200 units: {frac_nonint:.4f}")

    U = a.groupby("u").agg(unit=("unit", "first"), dataset_id=("dataset_id", "first"),
                           donor_id=("donor_id", "first"), platform=("platform", "first"),
                           version=("version", "first"), tissue=("tissue", "first"), label=("label", "first"),
                           sex=("sex", "first"), age=("age", "first"), cells=(".aggregated_cells", "sum"),
                           n_samples=("sample_id", "nunique")).reset_index()
    U["total_counts"] = acc.sum(1)
    U["brain"] = U["tissue"].str.contains(BRAIN) & ~U["tissue"].str.contains("kidney", case=False)
    U["qc_pass"] = (U["cells"] >= MIN_CELLS) & (U["total_counts"] >= MIN_COUNTS)
    U["specific"] = ~U["label"].isin(NONSPEC) & ~(U["brain"] & (U["label"] == "muscle"))
    np.save(OUT / "counts.npy", acc.astype(np.float32))
    np.savez_compressed(OUT / "units_noUnknown.npz", u=unk_units, counts=acc_nu.astype(np.float32))
    pd.DataFrame({"gene_id": [g.split(".")[0] for g in genes]}).to_parquet(OUT / "genes.parquet")

    # primary strata (section 2.5 and 2.8)
    P = U[U.qc_pass & U.specific].copy()
    P["stratum"] = P["tissue"] + " | " + P["label"] + " | " + P["platform"]
    # donor present in >1 dataset within a stratum: keep the unit with more cells
    P = P.sort_values("cells", ascending=False)
    P["dup"] = P.duplicated(["stratum", "donor_id"])
    P = P[~P["dup"]]
    rows = []
    for s, d in P.groupby("stratum"):
        nsex = d["sex"].value_counts()
        mixed = (nsex.get("female", 0) >= 5) and (nsex.get("male", 0) >= 5)
        single = d["sex"].nunique() == 1
        ok = (len(d) >= 25) and (d.age.max() - d.age.min() >= 30) and (d.age.std() >= 8) and (mixed or single)
        rows.append({"stratum": s, "tissue": d.tissue.iloc[0], "label": d.label.iloc[0],
                     "platform": d.platform.iloc[0], "n_units": len(d), "n_datasets": d.dataset_id.nunique(),
                     "age_min": d.age.min(), "age_max": d.age.max(), "age_sd": d.age.std(),
                     "sex_mixed": mixed, "primary": ok, "brain": bool(d.brain.iloc[0])})
    S = pd.DataFrame(rows)
    U = U.merge(P[["u", "stratum"]], on="u", how="left")
    U.to_parquet(OUT / "units.parquet"); S.to_parquet(OUT / "strata.parquet")
    pd.DataFrame(flow, columns=["step", "rows"]).to_csv(ROOT / "results/p3_11_inclusion_flow.csv", index=False)
    log(f"units {len(U)}; qc+specific {len(P)}; primary strata {int(S.primary.sum())} "
        f"(10x3 {int((S.primary & (S.platform=='10x3')).sum())}, 10x5 {int((S.primary & (S.platform=='10x5')).sum())})")


if __name__ == "__main__":
    main()
