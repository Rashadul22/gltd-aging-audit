"""Claims ledger: every number used in the paper, read from result files. Output docs/claims_ledger.md + .csv."""
from pathlib import Path
import numpy as np, pandas as pd

ROOT = Path(__file__).resolve().parent.parent; R = ROOT / "results"
C = []


def add(cid, value, desc, src, label="pre-registered"):
    C.append({"id": cid, "value": value, "description": desc, "source": src, "label": label})


# inclusion
fl = pd.read_csv(R / "p3_11_inclusion_flow.csv")
for _, r in fl.iterrows():
    add(f"flow_{_}", int(r.rows), f"inclusion flow: {r.step}", "p3_11_inclusion_flow.csv")
# single cell
P = pd.read_csv(R / "p3_sc_primary_strata.csv"); src = "p3_sc_primary_strata.csv"
add("sc_n_strata", len(P), "primary strata analysed", src)
for k in ("DECLINE", "REVERSE", "INCONCLUSIVE", "ABSENT"):
    add(f"sc_n_{k}", int((P.N0_class == k).sum()), f"strata classed {k} (N0)", src)
add("sc_ci_excl0", int(((P.N0_lo > 0) | (P.N0_hi < 0)).sum()), "strata with bootstrap CI excluding 0", src)
add("sc_perm_p05", int((P.N0_p < 0.05).sum()), "strata with permutation p < 0.05", src)
add("sc_q05", int((P.N0_q < 0.05).sum()), "strata with BH q < 0.05", src)
add("sc_median_rho", round(P.N0_rho.median(), 3), "median rho across strata", src)
add("sc_share_pos", round((P.N0_rho > 0).mean(), 2), "share of strata with rho > 0", src)
add("sc_nc_max", round(P.NC_rho.abs().max(), 2), "max |rho| under one fixed age permutation", src)
add("sc_nc_median", round(P.NC_rho.abs().median(), 3), "median |rho| under one fixed age permutation", src)
add("sc_nc_false", int(P.NC_class.isin(["DECLINE", "REVERSE"]).sum()), "null-calibration strata classed DECLINE/REVERSE", src)
add("sc_p2_pass", int((P.P2_min_t > 4).sum()), "strata passing signed sex check", src)
add("sc_p2_n", int(P.P2_min_t.notna().sum()), "strata with sex check", src)
for _, r in P[P.N0_class.isin(["DECLINE", "REVERSE"]) | P.label.isin(["neuron", "glial"])].iterrows():
    k = r.stratum.replace(" | ", "_").replace(" ", "")
    for f in ("N0_rho", "N0_lo", "N0_hi", "N0_p", "n_units"):
        add(f"sc_{k}_{f}", round(float(r[f]), 3), f"{r.stratum}: {f}", src)
T = pd.read_csv(R / "p3_sc_tissue_medians.csv")
for _, r in T.iterrows():
    k = f"{r.tissue}_{r.platform}".replace(" ", "")
    for f in ("median_rho", "lo", "hi"):
        add(f"tm_{k}_{f}", round(float(r[f]), 3), f"tissue median rho {r.tissue} {r.platform}: {f}", "p3_sc_tissue_medians.csv")
# platform
M = pd.read_csv(R / "p3_module1_platform.csv"); src = "p3_module1_platform.csv"
add("m1_n_labels", len(M), "blood labels on both platforms", src)
add("m1_delta_pos", int((M.delta > 0).sum()), "labels with rho_10x5 > rho_10x3", src)
add("m1_delta_ci", int(((M.lo > 0) | (M.hi < 0)).sum()), "labels with delta CI excluding 0", src)
add("m1_delta_min", round(M.delta.min(), 2), "min delta", src); add("m1_delta_max", round(M.delta.max(), 2), "max delta", src)
# GTEx
G = pd.read_parquet(R / "p3_gtex/results.parquet"); src = "p3_gtex/results.parquet"
b, o = G[G.brain], G[~G.brain]
add("gt_n_tissues", len(G), "GTEx tissues analysed", src); add("gt_n_brain", len(b), "brain tissues", src)
add("gt_brain_W1_neg", int((b.W1_rho < 0).sum()), "brain tissues W1 rho < 0", src)
add("gt_brain_W1_cineg", int((b.W1_hi < 0).sum()), "brain tissues W1 CI < 0 (bootstrap)", src)
add("gt_brain_W3_cineg", int((b.W3_hi < 0).sum()), "brain tissues W3 CI < 0 (bootstrap)", src)
add("gt_brain_W4_cineg", int((b.W4_hi < 0).sum()), "brain tissues W4 CI < 0 (bootstrap)", src)
add("gt_n_min", int(G.n.min()), "smallest donors per GTEx tissue", src); add("gt_n_max", int(G.n.max()), "largest donors per GTEx tissue", src)
add("gt_n_samples", int(G.n.sum()), "GTEx samples analysed (one per donor per tissue)", src)
add("gt_body_W1_neg", int((o.W1_rho < 0).sum()), "body tissues W1 rho < 0", src)
add("gt_body_W1_cipos", int((o.W1_lo > 0).sum()), "body tissues W1 CI > 0", src)
for st in ("W1", "W3", "W4"):
    add(f"gt_brain_{st}_median", round(b[f"{st}_rho"].median(), 3), f"brain median rho {st}", src)
    add(f"gt_body_{st}_median", round(o[f"{st}_rho"].median(), 3), f"body median rho {st}", src)
add("gt_body_W4_n", int(o.W4_rho.notna().sum()), "body tissues with composition scores", src)
for t in ("SMRIN", "SM3PBMN", "SMTSISCH"):
    add(f"p3_{t}_median", round(G[f"P3_{t}_rhoL"].median(), 2), f"median rho of {t} coefficient with length", src)
    add(f"p3_{t}_share", round((((G[f"P3_{t}_L_lo"] > 0) | (G[f"P3_{t}_L_hi"] < 0))).mean(), 2), f"share tissues {t} CI excl 0", src)
add("cdkn2a_pos", int((G.CDKN2A_lo > 0).sum()), "tissues CDKN2A age beta CI > 0", src)
add("cdkn2a_n", int(G.CDKN2A_beta.notna().sum()), "tissues with CDKN2A", src)
# post hoc
H = pd.read_csv(R / "posthoc/p4_gtex_perm.csv"); src = "posthoc/p4_gtex_perm.csv"; ph = "POST HOC (A4)"
for st in ("W1", "W3", "W4"):
    add(f"ph_{st}_nullsd", round(H[f"{st}_nullA_sd"].median(), 3), f"median null SD of rho {st}", src, ph)
    add(f"ph_{st}_sig", int(H[f"{st}_GLTD_posthoc"].fillna(False).astype(bool).sum()), f"tissues significant under both nulls {st}", src, ph)
for line in (R / "posthoc/p4_gtex_perm_summary.md").read_text(encoding="utf-8").splitlines():
    if "brain-body median diff" in line:
        st, nm = line.split()[1], line.split()[3].rstrip(":")
        d = float(line.split("diff ")[1].split(",")[0]); p = float(line.split("p = ")[1].split(",")[0])
        add(f"ph_{st}_{nm}_diff", round(d, 3), f"brain-body median diff {st} null {nm}", "posthoc/p4_gtex_perm_summary.md", ph)
        add(f"ph_{st}_{nm}_p", p, f"permutation p brain-body {st} null {nm}", "posthoc/p4_gtex_perm_summary.md", ph)
rv = R / "posthoc_a5/review_checks.csv"
if rv.exists():
    for _, r in pd.read_csv(rv).iterrows():
        add(r["id"], r["value"], r["description"], "posthoc_a5/review_checks.csv", "POST HOC (A5)")
a6 = R / "posthoc_a6"
if (a6 / "sc_joint_perm.csv").exists():
    J = pd.read_csv(a6 / "sc_joint_perm.csv"); src = "posthoc_a6/sc_joint_perm.csv"; lab = "POST HOC (A6)"
    add("a6_joint_q05", int((J.q_joint < 0.05).sum()), "strata q<0.05, joint 10,000 permutations", src, lab)
    add("a6_joint_p05", int((J.p_joint < 0.05).sum()), "strata p<0.05, joint 10,000 permutations", src, lab)
    for _, r in J[J.q_joint < 0.05].iterrows():
        add("a6_p_" + r.stratum.split("|")[1].strip().replace(" ", ""), f"{r.p_joint:.4f}", r.stratum + " joint p", src, lab)
        add("a6_q_" + r.stratum.split("|")[1].strip().replace(" ", ""), f"{r.q_joint:.4f}", r.stratum + " joint q", src, lab)
    nx = J[J.q_joint >= 0.05].sort_values("q_joint").iloc[0]
    add("a6_next_q", f"{nx.q_joint:.3f}", "smallest q among other strata: " + nx.stratum, src, lab)
    add("a6_next_p", f"{nx.p_joint:.4f}", "its joint p", src, lab)
    S = pd.read_csv(a6 / "sc_joint_summary.csv")
    for i, r in S.iterrows():
        add(f"a6_sum{i}_obs", f"{r.obs:.3f}", r.test, "posthoc_a6/sc_joint_summary.csv", lab)
        add(f"a6_sum{i}_p", f"{r.p:.4f}", r.test + " P", "posthoc_a6/sc_joint_summary.csv", lab)
if (a6 / "p6_w5_summary.txt").exists():
    import re
    for i, n in enumerate(re.findall(r"-?\d+\.\d+", open(a6 / "p6_w5_summary.txt").read())):
        add(f"a6_w5_{i}", n, "W5 permutation summary value", "posthoc_a6/p6_w5_summary.txt", "POST HOC (A6)")
if (a6 / "a6_checks.csv").exists():
    for _, r in pd.read_csv(a6 / "a6_checks.csv").iterrows():
        add(r["id"], r["value"], r["description"], "posthoc_a6/a6_checks.csv", "POST HOC (A6)")
_G = pd.read_parquet(R / "p3_gtex/results.parquet"); _b17 = _G[~_G.brain & _G.W4_rho.notna()]
for _st in ("W1", "W2", "W3", "W4", "W5"):
    add(f"gt_body17_{_st}_median", f"{_b17[_st + '_rho'].median():.3f}", f"median rho, 17 body tissues with composition scores, {_st}",
        "p3_gtex/results.parquet", "pre-registered output, fixed-set summary post hoc (A5)")
L = pd.DataFrame(C); L.to_csv(ROOT / "docs/claims_ledger.csv", index=False)
(ROOT / "docs/claims_ledger.md").write_text("# Claims ledger (generated by scripts/20_claims_ledger.py; do not edit)\n\n"
                                         + L.to_markdown(index=False), encoding="utf-8")
print(len(L), "claims")
