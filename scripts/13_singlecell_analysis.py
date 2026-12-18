"""Phase 3 step 13: single-cell Modules 1-3 and 5 (protocol_v1 sections 3-6, 8, 9).

--dry-run permutes donor ages within dataset (seed 20261218) BEFORE anything else and writes to results/dryrun/.
Real run (no flag) only after scripts are hashed in logs/hashes.txt.
Per analysis spec it writes one result row and the bootstrap rho arrays (aligned by shared donor draws).
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import argparse, json, sys, time, traceback
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor, as_completed
import numpy as np, pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
import gltd_lib as gl

ROOT = Path(__file__).resolve().parents[1]
SC = ROOT / "data/derived/sc"
G_ = {}  # per-process globals


def log(m):
    print(f"[{time.strftime('%H:%M:%S')}] {m}", flush=True)


def init(dry, B, P):
    U = pd.read_parquet(SC / "units.parquet")
    if dry:  # donor-level permutation of age within dataset
        rng = np.random.default_rng([gl.SEED, 7])
        da = U.groupby(["dataset_id", "donor_id"])["age"].first().reset_index()
        da["age"] = da.groupby("dataset_id")["age"].transform(lambda s: s.values[rng.permutation(len(s))])
        U = U.drop(columns="age").merge(da, on=["dataset_id", "donor_id"], how="left")
    G_["U"] = U.set_index("u", drop=False)
    G_["C"] = np.load(SC / "counts.npy", mmap_mode="r")
    nz = np.load(SC / "units_noUnknown.npz"); G_["NU"] = dict(zip(nz["u"], nz["counts"]))
    genes = pd.read_parquet(SC / "genes.parquet")
    F = pd.read_parquet(ROOT / "data/derived/gene_features.parquet")
    G_["F"] = genes.join(F, on="gene_id")
    base = U[U.qc_pass & U.specific]
    G_["DD"] = {d: sorted(g.donor_id.astype(str).unique()) for d, g in base.groupby("dataset_id")}
    G_["B"], G_["P"] = B, P


# ------------------------------------------------------------------ building blocks
def gene_mask(F, C, lib, lnc=False):
    types = {"protein_coding", "lncRNA"} if lnc else {"protein_coding"}
    cpm = C / lib[:, None] * 1e6
    m = (F.gtype.isin(types) & (F.canon_n_exons > 1) & ~F.chr.isin(["chrY", "chrM"]) & (F.symbol != "XIST")
         & F.intron_union.gt(0)).values
    return m & ((cpm >= 1).mean(0) >= 0.5)


def nuisance(d, lib):
    df = pd.DataFrame({"loglib": np.log10(lib)})
    cat = []
    if d.sex.nunique() > 1:
        df["sex"] = d.sex.values; cat.append("sex")
    if d.version.nunique() > 1:
        df["version"] = d.version.values; cat.append("version")
    if d.dataset_id.nunique() > 1:
        df["dataset"] = d.dataset_id.values; cat.append("dataset")
    return gl.design(df, ["loglib"], cat)


def perm_groups(d):
    g = d.dataset_id.astype(str)
    if d.sex.nunique() > 1:
        g = g + "|" + d.sex.astype(str)
    return g.values


def fit(Y, age, Z, W, Aperm, rL, extra_cols=None):
    """Returns dict with obs/boot/perm rho and betas. W includes row 0 = ones."""
    R = gl.residual_weights(age, Z, W)
    Bt = R @ Y
    rho = gl.spearman_rows(Bt, rL)
    out = {"beta": Bt[0], "boot_betas": Bt[1:], "rho": rho[0], "rho_boot": rho[1:]}
    if Aperm is not None:
        Rp = gl.residual_perm(Aperm, Z)
        out["rho_perm"] = gl.spearman_rows(Rp @ Y, rL)
    return out


def summarize(prefix, r, L):
    lo, hi = gl.ci(r["rho_boot"])
    res = {f"{prefix}rho": r["rho"], f"{prefix}lo": lo, f"{prefix}hi": hi}
    if "rho_perm" in r:
        res[f"{prefix}p"] = gl.perm_p(r["rho"], r["rho_perm"])
    xc = L - L.mean()
    slope = (r["beta"] - r["beta"].mean()) @ xc / (xc @ xc)
    sb = gl.ols_slope_rows(r["boot_betas"], L)
    res[f"{prefix}slope"] = slope
    res[f"{prefix}slope_lo"], res[f"{prefix}slope_hi"] = gl.ci(sb)
    q = np.quantile(L, [0.2, 0.8])
    sh, lg = L <= q[0], L >= q[1]
    res[f"{prefix}short_mean"], res[f"{prefix}long_mean"] = r["beta"][sh].mean(), r["beta"][lg].mean()
    res[f"{prefix}short_lo"], res[f"{prefix}short_hi"] = gl.ci(r["boot_betas"][:, sh].mean(1))
    res[f"{prefix}long_lo"], res[f"{prefix}long_hi"] = gl.ci(r["boot_betas"][:, lg].mean(1))
    return res


def core(d, C, B, P, seed_key, lnc=False, gmask_extra=None, norms=("N0",), extra=False):
    """One analysis on units d (DataFrame) with counts C (n x G). Returns (result dict, boot arrays)."""
    F = G_["F"]
    lib = C.sum(1).astype(float)
    gm = gene_mask(F, C, lib, lnc)
    if gmask_extra is not None:
        gm &= gmask_extra
    res = {"n_units": len(d), "n_genes": int(gm.sum()), "n_datasets": d.dataset_id.nunique(),
           "age_min": d.age.min(), "age_max": d.age.max()}
    if gm.sum() < 3000 or len(d) < 10:
        res["skip"] = "too few genes/units"; return res, {}
    Fg = F[gm].reset_index(drop=True)
    L = np.log10(Fg.intron_union.values.astype(float)); rL = stats.rankdata(L)
    age = d.age.values / 10.0
    W = np.vstack([np.ones(len(d)), gl.bootstrap_weights(d, G_["DD"], B)])
    Aperm = gl.permuted_ages(age, perm_groups(d), P, seed_key) if P else None
    mm = gl.module_mask(Fg.symbol.values)
    variants = gl.expression_variants(C.astype(float), np.where(gm)[0], gl.module_mask(F.symbol.values))
    boots = {}
    for nm in norms:
        Y, libn = variants[nm]
        keep = ~mm if nm == "N4" else np.ones(len(Fg), bool)
        Ln, rLn = L[keep], stats.rankdata(L[keep])
        Z = nuisance(d, libn)
        r = fit(Y[:, keep], age, Z, W, Aperm, rLn)
        res.update(summarize(f"{nm}_", r, Ln)); boots[nm] = r["rho_boot"]
        if nm == "N0" and extra:
            res.update(extras(d, C, lib, Fg, L, r, age, Z, W, gm, seed_key))
    return res, boots


def extras(d, C, lib, Fg, L, r, age, Z, W, gm, seed_key):
    out = {}
    beta, Bb = r["beta"], r["boot_betas"]
    # S8 span metric
    span = np.log10(Fg.span.values.astype(float))
    out["S8_rho_span"] = stats.spearmanr(beta, span)[0]
    out["S8_lo"], out["S8_hi"] = gl.ci(gl.spearman_rows(Bb, stats.rankdata(span)))
    # Module 3: mechanism regression (genes with all features)
    logcpm_mean = np.log2(C[:, gm] / lib[:, None] * 1e6 + 1).mean(0)
    det = (C[:, gm] > 0).mean(0)
    feat = pd.DataFrame({"intron": L, "mature": np.log10(Fg.canon_mature.values.astype(float)),
                         "utr3": np.log10(Fg.canon_3utr.values.astype(float)), "gc": Fg.canon_gc.values,
                         "expr": logcpm_mean, "ntx": np.log2(Fg.n_tx.values.astype(float)), "det": det})
    ok = np.isfinite(feat.values).all(1)
    sd = feat[ok].std()
    const = list(sd.index[~(sd > 1e-9)])  # e.g. detection rate = 1 for every gene (amendment A3)
    out["M3_dropped_constant"] = ",".join(const)
    feat = feat.drop(columns=const)
    Fz = (feat[ok] - feat[ok].mean()) / feat[ok].std()
    X = np.column_stack([np.ones(ok.sum()), Fz.values]); Xp = np.linalg.pinv(X)
    coef_obs = Xp @ beta[ok]; coef_b = (Xp @ Bb[:, ok].T).T
    out["M3_n_genes"] = int(ok.sum())
    for j, nm in enumerate(feat.columns, start=1):
        out[f"M3_{nm}"] = coef_obs[j]
        out[f"M3_{nm}_lo"], out[f"M3_{nm}_hi"] = gl.ci(coef_b[:, j])
    # matched pairs: top intron/bottom mature tertile vs bottom intron/top mature tertile,
    # matched on expression decile x GC tertile
    f2 = feat[ok].copy(); f2["i"] = np.where(ok)[0]
    f2["it"] = pd.qcut(f2.intron, 3, labels=False); f2["mt"] = pd.qcut(f2.mature, 3, labels=False)
    f2["cell"] = pd.qcut(f2.expr, 10, labels=False).astype(str) + "_" + pd.qcut(f2.gc, 3, labels=False).astype(str)
    A = f2[(f2.it == 2) & (f2.mt == 0)]; Bg = f2[(f2.it == 0) & (f2.mt == 2)]
    ia, ib = [], []
    rng = np.random.default_rng([gl.SEED, seed_key, 3])
    for c in sorted(set(A.cell) & set(Bg.cell)):
        a_, b_ = A[A.cell == c].i.values, Bg[Bg.cell == c].i.values
        k = min(len(a_), len(b_))
        ia += list(rng.choice(a_, k, replace=False)); ib += list(rng.choice(b_, k, replace=False))
    out["M3_pairs"] = len(ia)
    if ia:
        out["M3_pair_diff"] = beta[ia].mean() - beta[ib].mean()
        out["M3_pair_lo"], out["M3_pair_hi"] = gl.ci(Bb[:, ia].mean(1) - Bb[:, ib].mean(1))
    # robustness leave-outs (point estimates)
    rl = []
    for ch in sorted(Fg.chr.unique()):
        m = (Fg.chr != ch).values
        rl.append(("chr:" + ch, stats.spearmanr(beta[m], L[m])[0]))
    for fam, pat in gl.FAMILIES.items():
        m = ~Fg.symbol.fillna("").str.match(pat).values
        rl.append(("fam:" + fam, stats.spearmanr(beta[m], L[m])[0]))
    vals = np.array([v for _, v in rl])
    out["LO_min"], out["LO_max"] = np.nanmin(vals), np.nanmax(vals)
    out["LO_sign_kept"] = bool(np.all(np.sign(vals) == np.sign(r["rho"])))
    # null calibration: one fixed permutation of age through the classifier (N0)
    a_nc = gl.permuted_ages(age, perm_groups(d), 1, 99)[0]
    Rn = gl.residual_weights(a_nc, Z, W)
    Y0 = np.log2((C[:, gm] + 1) / (lib[:, None] + 2) * 1e6)
    rn = gl.spearman_rows(Rn @ Y0, stats.rankdata(L))
    Ap = gl.permuted_ages(a_nc, perm_groups(d), G_["P"], seed_key + 500000)
    rp = gl.spearman_rows(gl.residual_perm(Ap, Z) @ Y0, stats.rankdata(L))
    out["NC_rho"] = rn[0]; out["NC_lo"], out["NC_hi"] = gl.ci(rn[1:]); out["NC_p"] = gl.perm_p(rn[0], rp)
    # P2 sex genes and CDKN2A (unfiltered N0 expression)
    F = G_["F"]; Yall = np.log2((C + 1) / (lib[:, None] + 2) * 1e6)
    if d.sex.nunique() > 1:
        sexcol = (d.sex.values == "male").astype(float)
        Xs = np.column_stack([np.ones(len(d)), age, np.log10(lib), sexcol])
        tmin = np.inf
        for gsym in ["RPS4Y1", "DDX3Y", "UTY", "KDM5D", "XIST"]:
            idx = np.where(F.symbol.values == gsym)[0]
            if len(idx) == 0:
                continue
            y = Yall[:, idx[0]]
            bcoef, res_, *_ = np.linalg.lstsq(Xs, y, rcond=None)
            dfree = len(y) - Xs.shape[1]
            s2 = np.sum((y - Xs @ bcoef) ** 2) / dfree
            se = np.sqrt(s2 * np.linalg.inv(Xs.T @ Xs)[3, 3])
            t = bcoef[3] / se if se > 0 else np.nan
            t = -t if gsym == "XIST" else t  # expected sign: Y genes up in males, XIST up in females
            out[f"P2_t_{gsym}"] = t; tmin = min(tmin, t)
        out["P2_min_t"] = tmin  # signed: must be > 4 (amendment A2)
    ic = np.where(Fg.symbol.values == "CDKN2A")[0]
    if len(ic):
        out["CDKN2A_beta"] = beta[ic[0]]; out["CDKN2A_lo"], out["CDKN2A_hi"] = gl.ci(Bb[:, ic[0]])
    return out


# ------------------------------------------------------------------ specs
def run_spec(spec):
    try:
        U, B, P = G_["U"], G_["B"], G_["P"]
        d = U.loc[spec["units"]].reset_index(drop=True)
        C = np.asarray(G_["C"][spec["units"]], dtype=np.float64)
        if spec.get("noUnknown"):
            for i, u in enumerate(spec["units"]):
                if u in G_["NU"]:
                    C[i] = G_["NU"][u]
            keep = C.sum(1) >= 10_000
            d, C = d[keep].reset_index(drop=True), C[keep]
        if spec.get("thin_to"):
            rng = np.random.default_rng([gl.SEED, spec["key"], 4])
            tot = C.sum(1); p = np.minimum(1.0, spec["thin_to"] / tot)
            C = rng.binomial(C.astype(np.int64), p[:, None]).astype(float)
        gx = None
        if spec.get("ambient_drop") is not None:
            gx = ~spec["ambient_drop"]
        res, boots = core(d, C, B, P, spec["key"], lnc=spec.get("lnc", False), gmask_extra=gx,
                          norms=spec.get("norms", ("N0",)), extra=spec.get("extra", False))
        res.update({k: v for k, v in spec.items() if k in ("name", "kind", "stratum", "tissue", "label",
                                                           "platform", "variant", "dataset")})
        return res, boots
    except Exception:
        return {"name": spec["name"], "error": traceback.format_exc()[-800:]}, {}


def ambient_mask(U, units, C):
    """S7: genes whose mean CPM in any other label of same tissue & dataset is >= 4x the stratum's mean CPM."""
    d = U.loc[units]
    cpm = lambda M: (M / M.sum(1, keepdims=True) * 1e6).mean(0)
    own = cpm(np.asarray(C[units], float))
    drop = np.zeros(C.shape[1], bool)
    for (t, ds), _ in d.groupby(["tissue", "dataset_id"]):
        lab = d.label.iloc[0]
        o = U[(U.tissue == t) & (U.dataset_id == ds) & (U.label != lab) & U.qc_pass]
        for _, g in o.groupby("label"):
            if len(g) >= 3:
                drop |= cpm(np.asarray(C[g.u.values], float)) >= 4 * own
    return drop


def build_specs(U, S, C):
    specs, key = [], 0
    P_ = U[U.stratum.notna()]
    prim = S[S.primary]
    for _, s in prim.iterrows():
        u = P_[P_.stratum == s.stratum].u.values
        base = dict(stratum=s.stratum, tissue=s.tissue, label=s.label, platform=s.platform)
        key += 1
        specs.append(dict(base, name=s.stratum + " #primary", kind="primary", units=u, key=key,
                          norms=("N0", "N1", "N2", "N3", "N4"), extra=True))
        d = P_[P_.stratum == s.stratum]
        u50 = d[d.cells >= 50].u.values
        if len(u50) >= 25:
            key += 1; specs.append(dict(base, name=s.stratum + " #S1", kind="S1", units=u50, key=key))
        for ds, g in d.groupby("dataset_id"):
            if d.dataset_id.nunique() >= 2 and len(g) >= 10:
                key += 1; specs.append(dict(base, name=f"{s.stratum} #S2 {ds}", kind="S2", dataset=ds,
                                            units=g.u.values, key=key))
        if any(x in G_["NU"] for x in u):
            key += 1; specs.append(dict(base, name=s.stratum + " #S6", kind="S6", units=u, key=key, noUnknown=True))
        key += 1; specs.append(dict(base, name=s.stratum + " #S7", kind="S7", units=u, key=key,
                                    ambient_drop=ambient_mask(U.set_index("u", drop=False), u, C)))
        key += 1; specs.append(dict(base, name=s.stratum + " #S9", kind="S9", units=u, key=key, lnc=True))
        for v, g in d.groupby("version"):
            if d.version.nunique() > 1 and len(g) >= 15:
                key += 1; specs.append(dict(base, name=f"{s.stratum} #S5 {v}", kind="S5", variant=v,
                                            units=g.u.values, key=key))
    # Module 1 blood pairs: S3 common age window, S4 depth thinning
    bl = prim[prim.tissue == "blood"]
    for lab, g in bl.groupby("label"):
        if set(g.platform) >= {"10x3", "10x5"}:
            d3 = P_[P_.stratum == g[g.platform == "10x3"].stratum.iloc[0]]
            d5 = P_[P_.stratum == g[g.platform == "10x5"].stratum.iloc[0]]
            lo, hi = max(d3.age.min(), d5.age.min()), min(d3.age.max(), d5.age.max())
            T = np.percentile(np.r_[d3.total_counts.values, d5.total_counts.values], 10)
            for plat, d in (("10x3", d3), ("10x5", d5)):
                base = dict(stratum=d.stratum.iloc[0], tissue="blood", label=lab, platform=plat)
                w = d[(d.age >= lo) & (d.age <= hi)].u.values
                if len(w) >= 25:
                    key += 1; specs.append(dict(base, name=f"{d.stratum.iloc[0]} #S3", kind="S3", units=w, key=key))
                key += 1; specs.append(dict(base, name=f"{d.stratum.iloc[0]} #S4", kind="S4", units=d.u.values,
                                            key=key, thin_to=T))
    return specs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dry-run", action="store_true"); ap.add_argument("--B", type=int, default=1000)
    ap.add_argument("--P", type=int, default=1000); ap.add_argument("--workers", type=int, default=20)
    ap.add_argument("--limit", type=int, default=0, help="debug: first N primary strata only")
    a = ap.parse_args()
    outdir = ROOT / ("results/dryrun" if a.dry_run else "results") / "p3_sc"
    outdir.mkdir(parents=True, exist_ok=True)
    init(a.dry_run, a.B, a.P)
    S = pd.read_parquet(SC / "strata.parquet")
    if a.limit:
        S = S[S.primary].sort_values("n_units").iloc[np.linspace(0, S.primary.sum() - 1, a.limit).astype(int)]
    specs = build_specs(G_["U"].reset_index(drop=True), S, G_["C"])
    log(f"{'DRY RUN' if a.dry_run else 'REAL RUN'}: {len(specs)} specs, B={a.B}, P={a.P}")
    rows, boots = [], {}
    with ProcessPoolExecutor(a.workers, initializer=init, initargs=(a.dry_run, a.B, a.P)) as ex:
        futs = {ex.submit(run_spec, s): s["name"] for s in specs}
        for i, f in enumerate(as_completed(futs), 1):
            r, b = f.result(); rows.append(r)
            for nm, arr in b.items():
                boots[f"{r['name']}::{nm}"] = arr
            if "error" in r:
                log(f"ERROR {r['name']}: {r['error'][-300:]}")
            if i % 25 == 0:
                log(f"  {i}/{len(specs)} done")
    pd.DataFrame(rows).to_parquet(outdir / "results.parquet")
    names = list(boots)
    np.savez_compressed(outdir / "boots.npz", **{f"b{i}": boots[k] for i, k in enumerate(names)})
    json.dump(names, open(outdir / "boots_index.json", "w"))
    log(f"DONE {outdir}")


if __name__ == "__main__":
    main()
