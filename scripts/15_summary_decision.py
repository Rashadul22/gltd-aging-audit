"""Phase 3/4 step 15: classes, BH-FDR, module calls and the protocol_v1 section 10 decision matrix.
Usage: 15_summary_decision.py [--dry-run]. Writes <out>/p3_summary.md and CSV tables.
"""
import argparse, json, sys
from pathlib import Path
import numpy as np, pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import gltd_lib as gl

ROOT = Path(__file__).resolve().parents[1]
NORMS = ["N0", "N1", "N2", "N3", "N4"]


def load_boots(d):
    names = json.load(open(d / "boots_index.json"))
    z = np.load(d / "boots.npz")
    return {n: z[f"b{i}"] for i, n in enumerate(names)}


def ci_of(x):
    return gl.ci(x)


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--dry-run", action="store_true"); a = ap.parse_args()
    out = ROOT / ("results/dryrun" if a.dry_run else "results")
    md = [f"# Phase 3 summary ({'DRY RUN - permuted ages, not a result' if a.dry_run else 'REAL RUN'})", ""]

    # ---------------------------------------------------------------- single cell
    R = pd.read_parquet(out / "p3_sc/results.parquet")
    Bs = load_boots(out / "p3_sc")
    err = R[R.get("error", pd.Series(index=R.index, dtype=object)).notna()] if "error" in R else R.iloc[:0]
    md += [f"Specs: {len(R)}; errors: {len(err)}", ""]
    P = R[(R.kind == "primary") & R.N0_rho.notna()].copy()
    for nm in NORMS:
        P[f"{nm}_q"] = gl.bh(P[f"{nm}_p"].values)
        P[f"{nm}_class"] = [gl.classify(r, lo, hi, q) for r, lo, hi, q in
                            zip(P[f"{nm}_rho"], P[f"{nm}_lo"], P[f"{nm}_hi"], P[f"{nm}_q"])]
    P["NC_q"] = gl.bh(P["NC_p"].values)
    P["NC_class"] = [gl.classify(r, lo, hi, q) for r, lo, hi, q in zip(P.NC_rho, P.NC_lo, P.NC_hi, P.NC_q)]

    # Amendment A2: rho is invariant to per-unit size factors (N1-N3 only add a per-unit offset), so closure is
    # judged by (a) N4 module removal changing the class, or (b) the long-gene quintile mean not being < 0
    # (CI) under >= 2 of N1-N3, i.e. the "decline" is a short-gene rise rather than a long-gene fall.
    P["closure_N4"] = P.N0_class.isin(["DECLINE", "REVERSE"]) & (P.N4_class != P.N0_class)
    P["short_rise"] = (P.N0_class == "DECLINE") & (sum((P[f"{n}_long_hi"] >= 0).astype(int)
                                                       for n in ["N1", "N2", "N3"]) >= 2)
    P["closure_sensitive"] = P.closure_N4 | P.short_rise

    def mech(row):
        i_neg = row.M3_intron_hi < 0
        m_neg = (row.M3_mature_hi < 0) or (row.M3_utr3_hi < 0)
        i_null = row.M3_intron_lo <= 0 <= row.M3_intron_hi
        mu_ok = not m_neg
        if i_neg and mu_ok:
            return "INTRON-DRIVEN"
        if m_neg and i_null:
            return "MATURE/3UTR-DRIVEN"
        if i_neg and m_neg:
            return "MIXED"
        return "UNRESOLVED"
    P["mechanism"] = P.apply(mech, axis=1)
    P["robust"] = P.LO_sign_kept
    # S2 random effects across datasets (Fisher z, DerSimonian-Laird)
    s2 = R[R.kind == "S2"]
    re_rows = []
    for st, g in s2.groupby("stratum"):
        z = np.arctanh(g.N0_rho.values)
        se = (np.arctanh(np.clip(g.N0_hi.values, -0.999, 0.999)) - np.arctanh(np.clip(g.N0_lo.values, -0.999, 0.999))) / 3.92
        w = 1 / se ** 2; zf = np.sum(w * z) / w.sum(); Q = np.sum(w * (z - zf) ** 2)
        tau2 = max(0, (Q - (len(z) - 1)) / (w.sum() - (w ** 2).sum() / w.sum()))
        wr = 1 / (se ** 2 + tau2); zr = np.sum(wr * z) / wr.sum(); ser = 1 / np.sqrt(wr.sum())
        re_rows.append({"stratum": st, "S2_k": len(z), "S2_re_rho": np.tanh(zr),
                        "S2_lo": np.tanh(zr - 1.96 * ser), "S2_hi": np.tanh(zr + 1.96 * ser), "S2_tau2": tau2})
    if re_rows:
        P = P.merge(pd.DataFrame(re_rows), on="stratum", how="left")
    P.to_csv(out / "p3_sc_primary_strata.csv", index=False)

    tab = P.groupby(["tissue", "platform"]).N0_class.value_counts().unstack(fill_value=0)
    md += ["## Primary strata classes (N0)", tab.to_markdown(), "",
           f"Null calibration (one fixed age permutation): DECLINE+REVERSE share = "
           f"{(P.NC_class.isin(['DECLINE','REVERSE'])).mean():.3f} (must be <= 0.10)", "",
           "## Closure (Module 2)", P.groupby("N0_class").closure_sensitive.agg(["sum", "size"]).to_markdown(), "",
           "## Mechanism (Module 3) among DECLINE strata",
           P[P.N0_class == "DECLINE"].mechanism.value_counts().to_markdown(), "",
           f"P2 sex check (signed t > 4, amendment A2): {(P.P2_min_t > 4).sum()} / {P.P2_min_t.notna().sum()}", ""]

    # tissue medians with joint (b-aligned) bootstrap
    trows = []
    for (t, pl), g in P.groupby(["tissue", "platform"]):
        arr = np.vstack([Bs[f"{n} #primary::N0"] for n in g.stratum])
        med = np.median(g.N0_rho); lo, hi = ci_of(np.median(arr, axis=0))
        trows.append({"tissue": t, "platform": pl, "n_strata": len(g), "median_rho": med, "lo": lo, "hi": hi})
    T = pd.DataFrame(trows); T.to_csv(out / "p3_sc_tissue_medians.csv", index=False)
    md += ["## Tissue median rho (joint donor bootstrap)", T.to_markdown(index=False), ""]

    # Module 1 platform contrast (blood)
    prow = []
    bl = P[P.tissue == "blood"]
    for lab, g in bl.groupby("label"):
        if set(g.platform) >= {"10x3", "10x5"}:
            s3, s5 = g[g.platform == "10x3"].stratum.iloc[0], g[g.platform == "10x5"].stratum.iloc[0]
            dlt = Bs[f"{s5} #primary::N0"] - Bs[f"{s3} #primary::N0"]
            r3, r5 = g[g.platform == "10x3"].N0_rho.iloc[0], g[g.platform == "10x5"].N0_rho.iloc[0]
            row = {"label": lab, "rho_10x3": r3, "rho_10x5": r5, "delta": r5 - r3}
            row["lo"], row["hi"] = ci_of(dlt)
            for kind in ("S3", "S4"):
                k3 = R[(R.kind == kind) & (R.stratum == s3)]; k5 = R[(R.kind == kind) & (R.stratum == s5)]
                if len(k3) and len(k5):
                    row[f"{kind}_delta"] = k5.N0_rho.iloc[0] - k3.N0_rho.iloc[0]
                    row[f"{kind}_lo"], row[f"{kind}_hi"] = ci_of(Bs[f"{s5} #{kind}::N0"] - Bs[f"{s3} #{kind}::N0"])
            prow.append(row)
    PC = pd.DataFrame(prow); PC.to_csv(out / "p3_module1_platform.csv", index=False)
    if len(PC):
        excl = ((PC.lo > 0) | (PC.hi < 0))
        same_dir = excl & (np.sign(PC.delta) == np.sign(PC.delta[excl].median() if excl.any() else 0))
        surv = same_dir & ((PC.get("S3_lo", np.nan) > 0) | (PC.get("S3_hi", np.nan) < 0)) & \
            ((PC.get("S4_lo", np.nan) > 0) | (PC.get("S4_hi", np.nan) < 0))
        platform_effect = (same_dir.mean() >= 0.5) and (surv.sum() >= same_dir.sum() * 0.5)
        md += ["## Module 1 platform-and-cohort contrast (blood)", PC.round(3).to_markdown(index=False), "",
               f"Platform effect called: {platform_effect}", ""]
    else:
        platform_effect = False

    # brain neuron vs glial (same donors -> b-aligned difference)
    br = []
    for t, g in P[P.label.isin(["neuron", "glial"])].groupby(["tissue", "platform"]):
        if set(g.label) >= {"neuron", "glial"}:
            sn, sg = g[g.label == "neuron"].stratum.iloc[0], g[g.label == "glial"].stratum.iloc[0]
            dl = Bs[f"{sn} #primary::N0"] - Bs[f"{sg} #primary::N0"]
            lo, hi = ci_of(dl)
            br.append({"tissue": t[0], "neuron": g[g.label == "neuron"].N0_rho.iloc[0],
                       "glial": g[g.label == "glial"].N0_rho.iloc[0], "diff_lo": lo, "diff_hi": hi})
    md += ["## Neuron vs glial", pd.DataFrame(br).round(3).to_markdown(index=False) if br else "none", ""]

    # ---------------------------------------------------------------- GTEx
    Gt = pd.read_parquet(out / "p3_gtex/results.parquet")
    Bg = load_boots(out / "p3_gtex")
    Gt = Gt[Gt.get("W1_rho").notna()] if "W1_rho" in Gt else Gt
    fr = []
    for _, r in Gt.iterrows():
        row = {"tissue": r.tissue, "brain": r.brain, "n": r.n, "W1": r.W1_rho}
        b1 = Bg.get(f"{r.tissue}::W1")
        for st in ["W2", "W3", "W4", "W5"]:
            k = f"{r.tissue}::{st}"
            if k in Bg:
                row[st] = r[f"{st}_rho"]
                row[f"frac_{st}"] = 1 - r[f"{st}_rho"] / r.W1_rho
                row[f"frac_{st}_lo"], row[f"frac_{st}_hi"] = ci_of(1 - Bg[k] / b1)
        for tgt in ["SMRIN", "SMTSISCH", "SM3PBMN"]:
            row[f"P3_{tgt}_L_excl0"] = (r[f"P3_{tgt}_L_lo"] > 0) or (r[f"P3_{tgt}_L_hi"] < 0)
            row[f"P3_{tgt}_U_excl0"] = (r[f"P3_{tgt}_U_lo"] > 0) or (r[f"P3_{tgt}_U_hi"] < 0)
        fr.append(row)
    GF = pd.DataFrame(fr); GF.to_csv(out / "p3_gtex_waterfall.csv", index=False)
    body = GF[~GF.brain.astype(bool)]
    p1 = (body.W1 < 0).mean()
    p3 = np.mean([(GF[f"P3_{t}_L_excl0"] | GF[f"P3_{t}_U_excl0"]).mean() >= 0.5 for t in ["SMRIN", "SMTSISCH", "SM3PBMN"]])
    p3_pass = p3 > 0
    # brain vs body contrast (joint donor bootstrap)
    def med_boot(tissues, st):
        arr = np.vstack([Bg[f"{t}::{st}"] for t in tissues if f"{t}::{st}" in Bg])
        return np.nanmedian(arr, axis=0)
    bt, ot = GF[GF.brain.astype(bool)].tissue, body.tissue
    cont = {}
    for st in ["W1", "W4"]:
        try:
            dlt = med_boot(bt, st) - med_boot(ot, st)
            cont[st] = tuple(round(float(x), 3) for x in (np.nanmedian(GF[GF.brain.astype(bool)][st]) - np.nanmedian(body[st]), *ci_of(dlt)))
        except (ValueError, KeyError):
            cont[st] = (np.nan, np.nan, np.nan)
    md += ["## GTEx waterfall", GF.round(3).to_markdown(index=False), "",
           f"P1: body tissues with W1 rho < 0: {p1:.2f} (Stoeger 2022 expects majority)",
           f"P3 degradation detector passed: {p3_pass}",
           f"Brain - body median rho: W1 {cont['W1']}, W4 {cont['W4']}", ""]

    # ---------------------------------------------------------------- decision matrix (section 10)
    dec = []
    for (t, pl), g in P.groupby(["tissue", "platform"]):
        n = len(g)
        dl = g[g.N0_class == "DECLINE"]
        A = (len(dl) / n >= 0.5) and (dl.robust & ~dl.closure_sensitive & (dl.mechanism == "INTRON-DRIVEN")).mean() >= 0.5
        C_ = len(dl) > 0 and dl.closure_sensitive.mean() >= 0.5
        Bsc = len(dl) > 0 and (dl.mechanism == "MATURE/3UTR-DRIVEN").mean() >= 0.5
        cls = "A" if A else "C" if C_ else "B" if Bsc else ("null" if (g.N0_class.isin(["ABSENT", "INCONCLUSIVE"])).all() else "mixed")
        dec.append({"tissue": t, "platform": pl, "n_strata": n, "DECLINE": len(dl),
                    "REVERSE": int((g.N0_class == "REVERSE").sum()), "ABSENT": int((g.N0_class == "ABSENT").sum()),
                    "path": cls})
    D = pd.DataFrame(dec); D.to_csv(out / "p3_decision_by_group.csv", index=False)
    gtex_B = p3_pass and (GF.get("frac_W3", pd.Series(dtype=float)).median() >= 0.5) and \
        (GF.get("frac_W3_lo", pd.Series(dtype=float)).median() > 0.25)
    md += ["## Decision matrix (protocol section 10)", D.to_markdown(index=False), "",
           f"GTEx Path B criterion (W2-W3 explain >= 50%, CI lower > 0.25, P3 passed): {bool(gtex_B)}",
           f"Platform effect (Module 1): {platform_effect}",
           f"Overall: Path D if groups differ -> paths present: {sorted(set(D.path))}", ""]
    (out / "p3_summary.md").write_text("\n".join(md), encoding="utf-8")
    print("\n".join(md[:40]))


if __name__ == "__main__":
    main()
