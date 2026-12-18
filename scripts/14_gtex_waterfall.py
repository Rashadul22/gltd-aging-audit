"""Phase 3 step 14: GTEx v10 waterfall (protocol_v1 section 7) + GTEx controls P1, P3, CDKN2A (section 8).

--dry-run permutes AGE among donors (all tissues of a donor keep one permuted age) and writes to results/dryrun/.
Same sample set in every step of a tissue: samples missing SMRIN, SMTSISCH, SMCENTER or SMGEBTCHD are dropped;
DTHHRDY missing is its own level. Bootstrap draws are over GTEx donors and shared by all tissues (b-aligned).
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import argparse, gzip, json, re, sys, time, traceback
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor, as_completed
import numpy as np, pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
import gltd_lib as gl

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data/raw/gtex"; DER = ROOT / "data/derived"
MID = {"20-29": 2.5, "30-39": 3.5, "40-49": 4.5, "50-59": 5.5, "60-69": 6.5, "70-79": 7.5}  # decades
BRAIN_MARKERS = {
    "neuron": ["SNAP25", "SYT1", "RBFOX3", "GAD1", "SLC17A7"], "astrocyte": ["GFAP", "AQP4", "SLC1A2", "ALDH1L1"],
    "oligodendrocyte": ["MBP", "MOBP", "PLP1", "MOG"], "microglia": ["CX3CR1", "P2RY12", "CSF1R", "C1QB"],
    "opc": ["PDGFRA", "VCAN", "OLIG1"], "endothelial": ["CLDN5", "FLT1", "VWF"]}
# GTEx SMTS -> regex on cellNexus tissue names (pre-specified before unblinding)
TISSUE_MAP = {
    "Lung": r"^lung$|lung parenchyma", "Blood": r"^blood$", "Kidney": r"kidney", "Liver": r"liver",
    "Breast": r"^breast$", "Heart": r"heart|ventricle|atri", "Skin": r"skin", "Colon": r"colon",
    "Esophagus": r"esophag", "Stomach": r"stomach", "Small Intestine": r"ileum|jejun|small intestine",
    "Adipose Tissue": r"adipose", "Muscle": r"skeletal muscle|muscle tissue", "Pancreas": r"pancrea",
    "Spleen": r"spleen", "Thyroid": r"thyroid", "Prostate": r"prostate", "Testis": r"testis",
    "Adrenal Gland": r"adrenal", "Ovary": r"ovary", "Uterus": r"uterus|endometri", "Vagina": r"vagina",
    "Blood Vessel": r"artery|aorta|vessel", "Nerve": r"nerve", "Pituitary": r"pituitar",
    "Salivary Gland": r"salivary", "Bladder": r"bladder", "Cervix Uteri": r"cervix", "Fallopian Tube": r"fallopian"}
NONSPEC = {"Unknown", "other", "immune", "progenitor", "t", "b", "cytotoxic"}
G_ = {}


def log(m):
    print(f"[{time.strftime('%H:%M:%S')}] {m}", flush=True)


def load_matrix(F):
    cache_m, cache_g, cache_s = DER / "gtex_v10_counts.npy", DER / "gtex_v10_genes.parquet", DER / "gtex_v10_samples.json"
    if cache_m.exists():
        return np.load(cache_m, mmap_mode="r"), pd.read_parquet(cache_g), json.load(open(cache_s))
    keep_ids = set(F.index[F.gtype.eq("protein_coding") & (F.canon_n_exons > 1) & ~F.chr.isin(["chrY", "chrM"])])
    rows, ids = [], []
    for ch in pd.read_csv(RAW / "GTEx_Analysis_v10_RNASeQCv2.4.2_gene_reads.gct.gz", sep="\t", skiprows=2,
                          chunksize=2000):
        gid = ch["Name"].str.split(".").str[0]
        m = gid.isin(keep_ids).values
        if m.any():
            rows.append(ch.loc[m].iloc[:, 2:].to_numpy(np.float32)); ids += list(gid[m])
            samples = list(ch.columns[2:])
    M = np.vstack(rows).T.copy()  # samples x genes
    np.save(cache_m, M); pd.DataFrame({"gene_id": ids}).to_parquet(cache_g); json.dump(samples, open(cache_s, "w"))
    return np.load(cache_m, mmap_mode="r"), pd.DataFrame({"gene_id": ids}), samples


def sc_markers(tissue_regex, gene_ids):
    """Top-50 markers per specific label from cellNexus units of the matched tissue (protocol 7)."""
    U = pd.read_parquet(DER / "sc/units.parquet")
    U = U[U.qc_pass & ~U.label.isin(NONSPEC) & U.tissue.str.contains(tissue_regex, case=False, regex=True)]
    if U.label.nunique() < 2:
        return {}
    C = np.load(DER / "sc/counts.npy", mmap_mode="r")
    sg = pd.read_parquet(DER / "sc/genes.parquet").gene_id.values
    means = {}
    for lab, g in U.groupby("label"):
        if len(g) >= 5:
            X = np.asarray(C[g.u.values], float)
            means[lab] = (X / X.sum(1, keepdims=True) * 1e6).mean(0)
    if len(means) < 2:
        return {}
    Mn = pd.DataFrame(means, index=sg)
    Mn = Mn[Mn.index.isin(set(gene_ids))]
    out = {}
    for lab in Mn.columns:
        other = Mn.drop(columns=lab).max(1)
        spec = Mn[lab] / other.clip(lower=1e-3)
        cand = spec[Mn[lab] >= 10].sort_values(ascending=False)
        out[lab] = list(cand.index[:50])
    return out


def init(dry, B):
    F = pd.read_parquet(DER / "gene_features.parquet")
    M, genes, samples = load_matrix(F)
    subj = pd.read_csv(RAW / "GTEx_Analysis_v10_Annotations_SubjectPhenotypesDS.txt", sep="\t")
    if dry:
        rng = np.random.default_rng([gl.SEED, 8])
        subj["AGE"] = subj["AGE"].values[rng.permutation(len(subj))]
    sa = pd.read_csv(RAW / "GTEx_Analysis_v10_Annotations_SampleAttributesDS.txt", sep="\t", low_memory=False)
    sa = sa[sa.SMAFRZE == "RNASEQ"]
    sa["SUBJID"] = sa.SAMPID.str.split("-").str[:2].str.join("-")
    sa = sa.merge(subj, on="SUBJID", how="left")
    pos = {s: i for i, s in enumerate(samples)}
    sa = sa[sa.SAMPID.isin(pos)].copy(); sa["col"] = sa.SAMPID.map(pos)
    sa["batch_year"] = pd.to_datetime(sa.SMGEBTCHD, errors="coerce")
    sa["batch_year"] = sa.batch_year.dt.year + (sa.batch_year.dt.dayofyear - 1) / 365.25
    G_.update(M=M, genes=genes.join(F, on="gene_id"), sa=sa, B=B,
              DD={"GTEx": sorted(subj.SUBJID.astype(str))})


def tissue_list(sa):
    t = sa.groupby("SMTSD").SUBJID.nunique()
    return [x for x in t[t >= 100].index if not x.startswith("Cells -")]


def run_tissue(tname):
    try:
        return _run(tname)
    except Exception:
        return {"tissue": tname, "error": traceback.format_exc()[-800:]}, {}


def _run(tname):
    sa, gen, B = G_["sa"], G_["genes"], G_["B"]
    d = sa[(sa.SMTSD == tname)].dropna(subset=["SMRIN", "SMTSISCH", "SMCENTER", "batch_year", "AGE"]).copy()
    d = d.drop_duplicates("SUBJID").reset_index(drop=True)
    C = np.asarray(G_["M"][d.col.values], float)
    lib = C.sum(1)
    cpm_ok = ((C / lib[:, None] * 1e6) >= 1).mean(0) >= 0.5
    gm = cpm_ok & gen.intron_union.gt(0).values
    Fg = gen[gm].reset_index(drop=True)
    L = np.log10(Fg.intron_union.values.astype(float)); rL = stats.rankdata(L)
    Y0 = gl.log2cpm(C[:, gm], lib)
    Y1 = gl.log2cpm(C[:, gm], lib * gl.tmm_factors(C))
    age = d.AGE.map(MID).values.astype(float)
    d["dth"] = d.DTHHRDY.fillna(-1).astype(int).astype(str)
    units = pd.DataFrame({"dataset_id": "GTEx", "donor_id": d.SUBJID.astype(str)})
    W = np.vstack([np.ones(len(d)), gl.bootstrap_weights(units, G_["DD"], B)])
    res = {"tissue": tname, "n": len(d), "n_genes": int(gm.sum()), "brain": tname.startswith("Brain")}
    boots = {}
    # composition scores
    zs = (Y0 - Y0.mean(0)) / Y0.std(0).clip(min=1e-9)
    sym = Fg.symbol.values
    if res["brain"]:
        mk = BRAIN_MARKERS
    else:
        smts = d.SMTS.iloc[0]
        mk = sc_markers(TISSUE_MAP[smts], set(Fg.gene_id)) if smts in TISSUE_MAP else {}
        mk = {k: [s for s in sym[np.isin(Fg.gene_id.values, v)]] for k, v in mk.items()}
    scores, markers = {}, set()
    for k, genes_k in mk.items():
        idx = np.where(np.isin(sym, genes_k))[0]
        if len(idx) >= 3:
            scores[f"comp_{k}"] = zs[:, idx].mean(1); markers |= set(sym[idx])
    for k, v in scores.items():
        d[k] = v
    res["n_comp_scores"] = len(scores)
    sex_cat = ["SEX"] if d.SEX.nunique() > 1 else []
    steps = {
        "W1": ([], []),
        "W2": (["SMRIN", "SMTSISCH"], []),
        "W3": (["SMRIN", "SMTSISCH", "batch_year"], ["dth", "SMCENTER"] + sex_cat),
        "W4": (["SMRIN", "SMTSISCH", "batch_year"] + list(scores), ["dth", "SMCENTER"] + sex_cat),
        "W5": (["SMRIN", "SMTSISCH", "batch_year", "SMNTRNRT", "SM3PBMN"] + list(scores),
               ["dth", "SMCENTER"] + sex_cat),
    }
    nomk = ~np.isin(sym, list(markers))
    for st, (cont, cat) in steps.items():
        if st in ("W4", "W5") and not scores:
            continue
        dd = d.copy()
        for c in cont:
            dd[c] = dd[c].fillna(dd[c].median())
        Z = gl.design(dd, cont, cat)
        R = gl.residual_weights(age, Z, W)
        gsel = nomk if st in ("W4", "W5") else np.ones(len(Fg), bool)
        for nm, Y in (("", Y0), ("TMM_", Y1)):
            Bt = R @ Y[:, gsel]
            rho = gl.spearman_rows(Bt, stats.rankdata(L[gsel]))
            res[f"{nm}{st}_rho"] = rho[0]; res[f"{nm}{st}_lo"], res[f"{nm}{st}_hi"] = gl.ci(rho[1:])
            boots[f"{nm}{st}"] = rho[1:]
        if st == "W3":
            ic = np.where(sym == "CDKN2A")[0]
            if len(ic):
                Bt = R @ Y0[:, ic[0]]
                res["CDKN2A_beta"] = Bt[0]; res["CDKN2A_lo"], res["CDKN2A_hi"] = gl.ci(Bt[1:])
            Z3, dd3 = Z, dd
    # W1 ordinal sensitivity: linear contrast of bracket means
    br = d.AGE.values; levels = sorted(set(br)); mids = np.array([MID[l] for l in levels])
    c = mids - mids.mean()
    H = np.stack([(br == l).astype(float) for l in levels])  # K x n
    lin = []
    for b in range(W.shape[0]):
        wb = W[b]; cnt = H @ wb
        mu = (H * wb) @ Y0 / np.where(cnt > 0, cnt, np.nan)[:, None]
        ok = np.isfinite(mu[:, 0])
        cc = c[ok] - c[ok].mean()
        lin.append(cc @ mu[ok] / (cc @ cc))
    rho = gl.spearman_rows(np.array(lin), rL)
    res["W1ord_rho"] = rho[0]; res["W1ord_lo"], res["W1ord_hi"] = gl.ci(rho[1:])
    # P3 degradation detector: target replaces age, W3 covariates minus target, no age
    utr = np.log10(Fg.canon_3utr.values.astype(float)); okU = np.isfinite(utr)
    for tgt in ["SMRIN", "SMTSISCH", "SM3PBMN"]:
        dd = d.copy()
        cont = [x for x in ["SMRIN", "SMTSISCH", "batch_year"] if x != tgt]
        for cc_ in cont:
            dd[cc_] = dd[cc_].fillna(dd[cc_].median())
        x = dd[tgt].astype(float); x = x.fillna(x.median()).values
        Z = gl.design(dd, cont, ["dth", "SMCENTER"] + sex_cat)
        R = gl.residual_weights(x, Z, W)
        Bt = R @ Y0
        rl = gl.spearman_rows(Bt, rL); ru = gl.spearman_rows(Bt[:, okU], stats.rankdata(utr[okU]))
        res[f"P3_{tgt}_rhoL"] = rl[0]; res[f"P3_{tgt}_L_lo"], res[f"P3_{tgt}_L_hi"] = gl.ci(rl[1:])
        res[f"P3_{tgt}_rhoU"] = ru[0]; res[f"P3_{tgt}_U_lo"], res[f"P3_{tgt}_U_hi"] = gl.ci(ru[1:])
    # brain: does the neuron score itself align with gene length? (W3 covariates + age)
    if res["brain"] and "comp_neuron" in d:
        dd = d.copy()
        Z = np.column_stack([gl.design(dd, ["SMRIN", "SMTSISCH", "batch_year"], ["dth", "SMCENTER"] + sex_cat), age])
        R = gl.residual_weights(d.comp_neuron.values, Z, W)
        rr = gl.spearman_rows(R @ Y0[:, nomk], stats.rankdata(L[nomk]))
        res["neuron_score_rhoL"] = rr[0]; res["neuron_score_lo"], res["neuron_score_hi"] = gl.ci(rr[1:])
    return res, boots


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dry-run", action="store_true"); ap.add_argument("--B", type=int, default=1000)
    ap.add_argument("--workers", type=int, default=12); ap.add_argument("--limit", type=int, default=0)
    a = ap.parse_args()
    outdir = ROOT / ("results/dryrun" if a.dry_run else "results") / "p3_gtex"
    outdir.mkdir(parents=True, exist_ok=True)
    init(a.dry_run, a.B)
    T = tissue_list(G_["sa"])
    if a.limit:
        T = T[: a.limit]
    log(f"{'DRY RUN' if a.dry_run else 'REAL RUN'}: {len(T)} tissues, B={a.B}")
    rows, boots = [], {}
    with ProcessPoolExecutor(a.workers, initializer=init, initargs=(a.dry_run, a.B)) as ex:
        futs = {ex.submit(run_tissue, t): t for t in T}
        for f in as_completed(futs):
            r, b = f.result(); rows.append(r)
            for k, v in b.items():
                boots[f"{r['tissue']}::{k}"] = v
            log(f"  {r['tissue']}: {'ERROR ' + r['error'][-300:] if 'error' in r else 'ok'}")
    pd.DataFrame(rows).to_parquet(outdir / "results.parquet")
    names = list(boots)
    np.savez_compressed(outdir / "boots.npz", **{f"b{i}": boots[k] for i, k in enumerate(names)})
    json.dump(names, open(outdir / "boots_index.json", "w"))
    log(f"DONE {outdir}")


if __name__ == "__main__":
    main()
