"""POST HOC (amendment A4): donor-age permutation null for the GTEx waterfall statistic at W1, W3, W4.

Reuses the frozen script 14 for data loading, markers and designs (imported, not modified). Statistic identical:
Spearman(beta_g, log10 intron length). Null A: global donor age permutation; Null B: within DTHHRDY category.
Output: results/posthoc/p4_gtex_perm.csv, results/posthoc/p4_gtex_perm_summary.md
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import importlib.util, sys, time, traceback
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor, as_completed
import numpy as np, pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parent; ROOT = HERE.parent
sys.path.insert(0, str(HERE))
import gltd_lib as gl
spec = importlib.util.spec_from_file_location("w14", HERE / "14_gtex_waterfall.py")
w = importlib.util.module_from_spec(spec); spec.loader.exec_module(w)
P = 1000
OUT = ROOT / "results/posthoc"; OUT.mkdir(parents=True, exist_ok=True)
S = {}


def init():
    w.init(False, 0)
    subj = pd.read_csv(w.RAW / "GTEx_Analysis_v10_Annotations_SubjectPhenotypesDS.txt", sep="\t")
    subj = subj.dropna(subset=["AGE"]).reset_index(drop=True)
    ages = subj.AGE.map(w.MID).values.astype(float)
    hardy = subj.DTHHRDY.fillna(-1).astype(int).values
    A = np.empty((P, len(subj))); Bm = np.empty((P, len(subj)))
    rng_a = np.random.default_rng([gl.SEED, 4040]); rng_b = np.random.default_rng([gl.SEED, 4041])
    for p in range(P):
        A[p] = ages[rng_a.permutation(len(ages))]
        b = ages.copy()
        for h in np.unique(hardy):
            m = np.where(hardy == h)[0]; b[m] = ages[m][rng_b.permutation(len(m))]
        Bm[p] = b
    S.update(pos={s: i for i, s in enumerate(subj.SUBJID)}, A=A, B=Bm)


def run(tname):
    try:
        return _run(tname)
    except Exception:
        return {"tissue": tname, "error": traceback.format_exc()[-600:]}


def _run(tname):
    sa, gen = w.G_["sa"], w.G_["genes"]
    d = sa[(sa.SMTSD == tname)].dropna(subset=["SMRIN", "SMTSISCH", "SMCENTER", "batch_year", "AGE"]).copy()
    d = d.drop_duplicates("SUBJID").reset_index(drop=True)
    C = np.asarray(w.G_["M"][d.col.values], float); lib = C.sum(1)
    gm = (((C / lib[:, None] * 1e6) >= 1).mean(0) >= 0.5) & gen.intron_union.gt(0).values
    Fg = gen[gm].reset_index(drop=True)
    L = np.log10(Fg.intron_union.values.astype(float))
    Y0 = gl.log2cpm(C[:, gm], lib)
    age = d.AGE.map(w.MID).values.astype(float)
    d["dth"] = d.DTHHRDY.fillna(-1).astype(int).astype(str)
    idx = d.SUBJID.map(S["pos"]).values
    res = {"tissue": tname, "brain": tname.startswith("Brain"), "n": len(d)}
    # composition scores exactly as script 14
    zs = (Y0 - Y0.mean(0)) / Y0.std(0).clip(min=1e-9); sym = Fg.symbol.values
    if res["brain"]:
        mk = w.BRAIN_MARKERS
    else:
        smts = d.SMTS.iloc[0]
        mk = w.sc_markers(w.TISSUE_MAP[smts], set(Fg.gene_id)) if smts in w.TISSUE_MAP else {}
        mk = {k: [s for s in sym[np.isin(Fg.gene_id.values, v)]] for k, v in mk.items()}
    scores, markers = {}, set()
    for k, gk in mk.items():
        ii = np.where(np.isin(sym, gk))[0]
        if len(ii) >= 3:
            scores[f"comp_{k}"] = zs[:, ii].mean(1); markers |= set(sym[ii])
    for k, v in scores.items():
        d[k] = v
    sex_cat = ["SEX"] if d.SEX.nunique() > 1 else []
    steps = {"W1": ([], []), "W3": (["SMRIN", "SMTSISCH", "batch_year"], ["dth", "SMCENTER"] + sex_cat),
             "W4": (["SMRIN", "SMTSISCH", "batch_year"] + list(scores), ["dth", "SMCENTER"] + sex_cat)}
    nomk = ~np.isin(sym, list(markers))
    for st, (cont, cat) in steps.items():
        if st == "W4" and not scores:
            continue
        dd = d.copy()
        for c in cont:
            dd[c] = dd[c].fillna(dd[c].median())
        Z = gl.design(dd, cont, cat)
        g = nomk if st == "W4" else np.ones(len(Fg), bool)
        Y, rL = Y0[:, g], stats.rankdata(L[g])
        obs = gl.spearman_rows(gl.residual_weights(age, Z, np.ones((1, len(d)))) @ Y, rL)[0]
        res[f"{st}_rho"] = obs
        for nm in ("A", "B"):
            nul = gl.spearman_rows(gl.residual_perm(S[nm][:, idx], Z) @ Y, rL)
            res[f"{st}_p{nm}"] = gl.perm_p(obs, nul)
            res[f"{st}_null{nm}_sd"] = float(np.std(nul))
            np.save(OUT / f"null_{nm}_{st}_{tname.replace(' ', '_').replace('/', '_')}.npy", nul.astype(np.float32))
    return res


def main():
    t0 = time.time()
    init()
    T = w.tissue_list(w.G_["sa"])
    rows = []
    with ProcessPoolExecutor(10, initializer=init) as ex:
        for f in as_completed([ex.submit(run, t) for t in T]):
            r = f.result(); rows.append(r)
            print(f"[{time.strftime('%H:%M:%S')}] {r['tissue']}: {'ERROR ' + r['error'] if 'error' in r else 'ok'}", flush=True)
    R = pd.DataFrame(rows)
    for st in ("W1", "W3", "W4"):
        for nm in ("A", "B"):
            if f"{st}_p{nm}" in R:
                R[f"{st}_q{nm}"] = gl.bh(R[f"{st}_p{nm}"].values)
        if f"{st}_qA" in R:
            R[f"{st}_GLTD_posthoc"] = (R[f"{st}_rho"] < 0) & (R[f"{st}_qA"] < 0.05) & (R[f"{st}_qB"] < 0.05)
    R.to_csv(OUT / "p4_gtex_perm.csv", index=False)
    # brain - body median contrast under the shared permutations
    md = ["# POST HOC (amendment A4): GTEx donor-age permutation null", ""]
    for st in ("W1", "W3", "W4"):
        sub = R[R[f"{st}_rho"].notna()] if f"{st}_rho" in R else R.iloc[:0]
        if not len(sub):
            continue
        for nm in ("A", "B"):
            nb = [np.load(OUT / f"null_{nm}_{st}_{t.replace(' ', '_').replace('/', '_')}.npy") for t in sub[sub.brain].tissue]
            no = [np.load(OUT / f"null_{nm}_{st}_{t.replace(' ', '_').replace('/', '_')}.npy") for t in sub[~sub.brain].tissue]
            nd = np.median(np.vstack(nb), 0) - np.median(np.vstack(no), 0)
            od = sub[sub.brain][f"{st}_rho"].median() - sub[~sub.brain][f"{st}_rho"].median()
            md.append(f"- {st} null {nm}: brain-body median diff {od:.3f}, permutation p = {gl.perm_p(od, nd):.4f}, "
                      f"null SD {nd.std():.3f}")
        g = sub
        md.append(f"- {st}: brain tissues with posthoc GLTD (rho<0, q<0.05 under A and B): "
                  f"{int(g[g.brain][f'{st}_GLTD_posthoc'].sum())}/{int(g.brain.sum())}; body: "
                  f"{int(g[~g.brain][f'{st}_GLTD_posthoc'].sum())}/{int((~g.brain).sum())}; "
                  f"median null SD of rho (A) {g[f'{st}_nullA_sd'].median():.3f}")
    cols = ["tissue", "n"] + [c for c in R.columns if c.startswith(("W1_", "W3_", "W4_")) and ("rho" in c or "_q" in c)]
    md += ["", R[R.brain][cols].round(3).to_markdown(index=False), "",
           R[~R.brain & (R.W1_qA < 0.05)][cols].round(3).to_markdown(index=False) if "W1_qA" in R else "",
           "", f"Runtime {time.time() - t0:.0f} s"]
    (OUT / "p4_gtex_perm_summary.md").write_text("\n".join(md), encoding="utf-8")
    print("\n".join(md[:12]))


if __name__ == "__main__":
    main()
