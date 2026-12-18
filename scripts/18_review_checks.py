"""POST HOC (amendment A5): checks prompted by external review (Gemini, 2026-12-18). Reads existing results only
(plus script 17 output). Writes results/posthoc_a5/review_checks.csv (id, value, description) for the ledger."""
import json
from pathlib import Path
import duckdb, numpy as np, pandas as pd

ROOT = Path(__file__).resolve().parent.parent; R = ROOT / "results"; OUT = R / "posthoc_a5"; OUT.mkdir(exist_ok=True)
C = []
add = lambda i, v, d: C.append({"id": i, "value": v, "description": d})
P = pd.read_csv(R / "p3_sc_primary_strata.csv")

# 1. bootstrap attenuation: mean of bootstrap rho vs observed, all primary strata
B = np.load(R / "p3_sc/boots.npz"); idx = json.load(open(R / "p3_sc/boots_index.json")); pos = {k: i for i, k in enumerate(idx)}
ratio, basic_excl = [], 0
for s in P.stratum:
    k = [k for k in idx if k.startswith(s + " #primary") and k.endswith("::N0")][0]
    b = B[f"b{pos[k]}"]; obs = float(P.loc[P.stratum == s, "N0_rho"].iloc[0])
    if abs(obs) > 0.05:
        ratio.append(np.nanmean(b) / obs)
    lo, hi = 2 * obs - np.nanquantile(b, 0.975), 2 * obs - np.nanquantile(b, 0.025)  # basic (reflected) interval
    basic_excl += int(lo > 0 or hi < 0)
add("rv_boot_shrink_median", round(float(np.median(ratio)), 2), "median ratio bootstrap-mean rho / observed rho (|rho|>0.05)")
add("rv_boot_shrink_n", len(ratio), "strata in shrinkage ratio")
add("rv_basic_excl0", basic_excl, "strata whose basic (reflected) bootstrap interval excludes 0")
nb = P[P.tissue != "blood"]
add("rv_nb_n", len(nb), "non-blood primary strata"); add("rv_nb_units_min", int(nb.n_units.min()), "non-blood min donors")
add("rv_nb_units_max", int(nb.n_units.max()), "non-blood max donors")
add("rv_nb_ciwidth_median", round(float((nb.N0_hi - nb.N0_lo).median()), 2), "non-blood median bootstrap interval width")
# 2. single-cell CDKN2A positive control
add("rv_sc_cdkn2a_pos", int((P.CDKN2A_lo > 0).sum()), "single-cell strata with CDKN2A age beta CI > 0")
add("rv_sc_cdkn2a_neg", int((P.CDKN2A_hi < 0).sum()), "single-cell strata with CDKN2A age beta CI < 0")
add("rv_sc_cdkn2a_n", int(P.CDKN2A_beta.notna().sum()), "single-cell strata with CDKN2A estimated")
# 3. REVERSE strata mechanism (symmetry)
for s in P[P.N0_class == "REVERSE"].itertuples():
    k = s.label.replace(" ", "")
    add(f"rv_rev_{k}_mature", round(s.M3_mature, 3), f"{s.stratum}: mature-length coefficient")
    add(f"rv_rev_{k}_mature_lo", round(s.M3_mature_lo, 3), f"{s.stratum}: mature lo")
    add(f"rv_rev_{k}_intron", round(s.M3_intron, 4), f"{s.stratum}: intron coefficient")
# 4. alternative length metric: gene span
add("rv_span_corr", round(float(np.corrcoef(P.N0_rho, P.S8_rho_span)[0, 1]), 3), "corr of rho(intron) and rho(span) across strata")
add("rv_span_sign", int((np.sign(P.N0_rho) == np.sign(P.S8_rho_span)).sum()), "strata with same sign intron vs span")
# 5. per-dataset blood concordance (S2 rows)
S = pd.read_parquet(R / "p3_sc/results.parquet"); s2 = S[S.name.str.contains("#S2") & (S.tissue == "blood")].copy()
s2["plat"] = s2.name.str.extract(r"\| (10x\d) #")[0]; s2["ds"] = s2.name.str.split("#S2 ").str[1]
for (pl, ds), d in s2.groupby(["plat", "ds"]):
    d = d[d.N0_rho.notna()]
    if len(d):
        add(f"rv_ds_{pl}_{ds[:8]}_pos", f"{int((d.N0_rho > 0).sum())}/{len(d)}", f"blood {pl} dataset {ds[:8]}: strata with rho>0")
        add(f"rv_ds_{pl}_{ds[:8]}_units", int(d.n_units.median()), f"blood {pl} dataset {ds[:8]}: median donor units")
# 6. suspension type by tissue (cells in contributing datasets)
U = pd.read_parquet(ROOT / "data/derived/sc/units.parquet"); ds = set(U[U.stratum.isin(P.stratum)].dataset_id)
st = duckdb.sql("select dataset_id, suspension_type, count(*) n from "
                f"'{(ROOT / 'data/raw/cellnexus/census_cell_metadata.2.3.0.parquet').as_posix()}' group by 1,2").df()
st = st[st.dataset_id.isin(ds)]
m = U[U.stratum.isin(P.stratum)][["tissue", "dataset_id"]].drop_duplicates().merge(st, on="dataset_id")
t = m.groupby(["tissue", "suspension_type"]).n.sum().unstack(fill_value=0)
for tis, r in t.iterrows():
    add(f"rv_nuc_{tis.replace(' ', '')}", round(float(r.get("nucleus", 0) / r.sum()), 2), f"{tis}: share of cells from nucleus suspensions")
t.to_csv(OUT / "suspension_by_tissue.csv")
# 7. GTEx: same 17 body tissues across steps; marker-free W3; min q
H = pd.read_csv(R / "posthoc/p4_gtex_perm.csv"); PH = R / "posthoc"
fn = lambda nm, s, t: PH / f"null_{nm}_{s}_{t.replace(' ', '_').replace('/', '_')}.npy"
body17 = H[(~H.brain) & H.W4_rho.notna()].tissue; brain = H[H.brain].tissue; ob = H.set_index("tissue")
for s in ("W1", "W3", "W4"):
    for nm in ("A", "B"):
        o = ob.loc[brain, f"{s}_rho"].median() - ob.loc[body17, f"{s}_rho"].median()
        nd = np.median(np.vstack([np.load(fn(nm, s, x)) for x in brain]), 0) - np.median(np.vstack([np.load(fn(nm, s, x)) for x in body17]), 0)
        add(f"rv_b17_{s}_{nm}_diff", round(float(o), 3), f"brain-body (same 17 body tissues) {s} null {nm}")
        add(f"rv_b17_{s}_{nm}_p", round(float((1 + (np.abs(nd) >= abs(o)).sum()) / (len(nd) + 1)), 4), f"permutation P same-17 {s} null {nm}")
    add(f"rv_minq_{s}", round(float(H[[f"{s}_qA", f"{s}_qB"]].max(axis=1).min()), 3), f"smallest per-tissue q (max of A,B) at {s}")
W = pd.read_csv(R / "posthoc_a5/p5_w3_nomarker.csv").merge(H[["tissue", "W3_rho"]], on="tissue").dropna(subset=["W3m_rho"])
add("rv_w3m_maxdiff", round(float((W.W3m_rho - W.W3_rho).abs().max()), 3), "max |W3 marker-free - W3| per tissue")
G = pd.read_parquet(R / "p3_gtex/results.parquet")
for s in ("W2", "W5"):
    add(f"rv_{s}_brain_med", round(float(G[G.brain][f"{s}_rho"].median()), 3), f"brain median rho {s}")
    add(f"rv_{s}_body_med", round(float(G[~G.brain][f"{s}_rho"].median()), 3), f"body median rho {s}")
pd.DataFrame(C).to_csv(OUT / "review_checks.csv", index=False)
print(pd.DataFrame(C).to_string(index=False))
