"""Additional file 1 (supplementary tables) from stored results. No new statistics.
S1 single-cell datasets; S2 primary strata with all statistics; S3 GTEx tissues and waterfall; S4 composition
markers per GTEx tissue; S5 gene-feature coefficients of the four classified strata.
Output: paper/supplement/additional_file_1.xlsx
"""
import importlib.util, sys
from pathlib import Path
import duckdb, numpy as np, pandas as pd

HERE = Path(__file__).resolve().parent; ROOT = HERE.parent
sys.path.insert(0, str(HERE))
spec = importlib.util.spec_from_file_location("w14", HERE / "14_gtex_waterfall.py")
w = importlib.util.module_from_spec(spec); spec.loader.exec_module(w)
OUT = ROOT / "paper/supplement"; OUT.mkdir(parents=True, exist_ok=True)

P = pd.read_csv(ROOT / "results/p3_sc_primary_strata.csv")
J = pd.read_csv(ROOT / "results/posthoc_a6/sc_joint_perm.csv")[["stratum", "p_joint", "q_joint"]]
U = pd.read_parquet(ROOT / "data/derived/sc/units.parquet"); U = U[U.stratum.isin(P.stratum)]
st = duckdb.sql("select dataset_id, suspension_type, count(*) n from "
                f"'{(ROOT / 'data/raw/cellnexus/census_cell_metadata.2.3.0.parquet').as_posix()}' group by 1,2").df()
nuc = st.pivot_table(index="dataset_id", columns="suspension_type", values="n", fill_value=0)
nuc = (nuc.get("nucleus", 0) / nuc.sum(1)).rename("nucleus_share")

S1 = (U.groupby("dataset_id").agg(platform=("platform", lambda s: ", ".join(sorted(set(s)))),
                                  tissues=("tissue", lambda s: ", ".join(sorted(set(s)))),
                                  donors=("donor_id", "nunique"), strata=("stratum", "nunique"),
                                  age_min=("age", "min"), age_median=("age", "median"), age_max=("age", "max"))
      .join(nuc).reset_index().sort_values(["platform", "donors"], ascending=[True, False]))
S1[["age_min", "age_median", "age_max"]] = S1[["age_min", "age_median", "age_max"]].round(0)
S1["nucleus_share"] = S1.nucleus_share.round(2)

keep = ["stratum", "tissue", "label", "platform", "n_units", "n_genes", "n_datasets", "age_min", "age_max",
        "N0_rho", "N0_lo", "N0_hi", "N0_p", "N0_q", "N0_class"]
S2 = P[[c for c in keep if c in P.columns]].merge(J, on="stratum").round(4)
S2 = S2.rename(columns={"p_joint": "p_joint_10000_posthoc", "q_joint": "q_joint_posthoc"})

G = pd.read_parquet(ROOT / "results/p3_gtex/results.parquet")
H4 = pd.read_csv(ROOT / "results/posthoc/p4_gtex_perm.csv")
W5 = pd.read_csv(ROOT / "results/posthoc_a6/p6_w5_perm.csv")[["tissue", "W5_pA", "W5_pB", "W5_q_A", "W5_q_B"]]
gcols = ["tissue", "brain", "n"] + [f"W{i}_{k}" for i in range(1, 6) for k in ("rho", "lo", "hi")]
S3 = (G[[c for c in gcols if c in G.columns]]
      .merge(H4[["tissue"] + [c for c in H4.columns if c[:2] in ("W1", "W3", "W4") and ("_p" in c or "_q" in c)]],
             on="tissue", how="left").merge(W5, on="tissue", how="left").round(4))

w.init(False, 0)
gen = w.G_["genes"]; rows = []
for t in w.tissue_list(w.G_["sa"]):
    smts = w.G_["sa"].loc[w.G_["sa"].SMTSD == t, "SMTS"].iloc[0]
    if t.startswith("Brain"):
        mk = w.BRAIN_MARKERS; src = "canonical brain markers"
    elif smts in w.TISSUE_MAP:
        ids = w.sc_markers(w.TISSUE_MAP[smts], set(gen.gene_id))
        sym = gen.set_index("gene_id").symbol
        mk = {k: [sym[g] for g in v if g in sym.index] for k, v in ids.items()}; src = "cellNexus " + smts
    else:
        mk = {}; src = "none"
    for k, v in mk.items():
        rows.append({"tissue": t, "source": src, "cell_type_score": k, "n_markers": len(v), "markers": " ".join(v)})
S4 = pd.DataFrame(rows)
S4n = S4.groupby("tissue").size().rename("scores_listed")

cls = P[P.N0_class.isin(["DECLINE", "REVERSE"])]
fe = ["intron", "mature", "utr3", "gc", "expr", "ntx", "det"]
S5 = []
for _, r in cls.iterrows():
    for f in fe:
        c = f"M3_{f}"
        if c in P.columns:
            S5.append({"stratum": r.stratum, "class": r.N0_class, "feature": f, "coef": r[c],
                       "lo": r.get(c + "_lo"), "hi": r.get(c + "_hi")})
S5 = pd.DataFrame(S5).round(4)

notes = pd.DataFrame({"sheet": ["S1", "S2", "S3", "S4", "S5"], "content": [
    "cellNexus datasets contributing to the 66 primary strata; nucleus_share from census_cell_metadata 2.3.0 suspension_type.",
    "Primary strata: rho (N0), 95% donor-bootstrap interval, permutation P (1,000, pre-registered), BH q, class; "
    "joint donor-age permutation P (10,000) and q (post hoc, amendment A6).",
    "GTEx v10 tissues: rho per waterfall step W1-W5 with bootstrap interval; permutation P and q under nulls A and B "
    "(post hoc, amendments A4 and A6).",
    "Composition marker genes per GTEx tissue (W4, W5). Scores with fewer than 3 expressed markers were not used.",
    "Standardised gene-feature coefficients (age coefficient regressed on seven features) for the four classified strata; "
    "REVERSE strata post hoc (amendment A5)."]})
with pd.ExcelWriter(OUT / "additional_file_1.xlsx") as xw:
    notes.to_excel(xw, sheet_name="README", index=False)
    S1.to_excel(xw, sheet_name="S1_datasets", index=False); S2.to_excel(xw, sheet_name="S2_strata", index=False)
    S3.to_excel(xw, sheet_name="S3_gtex", index=False); S4.to_excel(xw, sheet_name="S4_markers", index=False)
    S5.to_excel(xw, sheet_name="S5_features", index=False)
print(f"S1 {len(S1)} datasets; S2 {len(S2)} strata; S3 {len(S3)} tissues; S4 {S4.tissue.nunique()} tissues with markers; "
      f"S5 {S5.stratum.nunique()} strata; features present {sorted(S5.feature.unique())}")
# suspension constancy within datasets (for the text)
rec = nuc.reindex(S1.dataset_id).dropna()
pd.DataFrame([{"id": "a6_susp_recorded", "value": len(rec), "description": "datasets with recorded suspension type"},
              {"id": "a6_susp_single", "value": int(((rec == 0) | (rec == 1)).sum()), "description": "of these, single suspension type"},
              {"id": "a6_n_datasets", "value": len(S1), "description": "datasets contributing to primary strata"}]
             ).to_csv(ROOT / "results/posthoc_a6/a6_checks.csv", index=False)
