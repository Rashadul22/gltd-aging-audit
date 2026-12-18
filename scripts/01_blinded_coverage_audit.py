"""Phase 1 - BLINDED donor-coverage, quality, annotation and power audit.

BLINDING: this script never reads an expression matrix (h5ad X, GTEx GCT values) and never computes any
association between age and expression or gene length. It reads metadata, age distributions, gene annotation
and computes analytic (synthetic) power only.

Run from the project folder:  .venv/Scripts/python.exe -I scripts/01_blinded_coverage_audit.py
Outputs: results/blinded_coverage_report.md, results/phase1_*.csv, logs/01_blinded_coverage_audit_<ts>.log
"""
import gzip, hashlib, json, os, re, shutil, sys, time, urllib.request
from pathlib import Path

import numpy as np
import pandas as pd
import duckdb, fsspec, h5py, psutil
import anndata as ad
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
RAW, DER, RES, LOG = ROOT / "data/raw", ROOT / "data/derived", ROOT / "results", ROOT / "logs"
for d in (RAW / "cellnexus", RAW / "gtex", RAW / "annotation", DER, RES, LOG):
    d.mkdir(parents=True, exist_ok=True)

PB_URL = "https://zenodo.org/records/22668580/files/pseudobulk_se.h5ad?download=1"
NECTAR = "https://object-store.rc.nectar.org.au/v1/AUTH_06d6e008e3e642da99d806ba3ea629c5/cellNexus-metadata/"
META_VERSION = "2.3.0"  # checked by join coverage below; change only with a logged reason
GTEX = "https://storage.googleapis.com/adult-gtex/annotations/v10/metadata-files/"
GTF_URL = ("https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/"
           "gencode.v44.basic.annotation.gtf.gz")

ADULT_DAYS = 18 * 365.25
ASSAY_GROUPS = {  # matched on ontology ID, not label text
    "EFO:0009899": "10x3_v2", "EFO:0009922": "10x3_v3",
    "EFO:0011025": "10x5_v1", "EFO:0009900": "10x5_v2", "EFO:0008931": "SmartSeq2",
}
PLATFORM = {"10x3_v2": "10x3", "10x3_v3": "10x3", "10x5_v1": "10x5", "10x5_v2": "10x5", "SmartSeq2": "SS2"}
DONOR_THRESHOLDS = (15, 25)
MIN_AGE_SPAN_Y = 30
ALPHA, POWERS = 0.05, (0.8, 0.9)

TS = time.strftime("%Y%m%d_%H%M%S")
LOGF = open(LOG / f"01_blinded_coverage_audit_{TS}.log", "w", encoding="utf-8")


def log(msg):
    line = f"[{time.strftime('%H:%M:%S')}] {msg}"
    print(line); LOGF.write(line + "\n"); LOGF.flush()


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(2**20), b""):
            h.update(b)
    return h.hexdigest()


def fetch(url, dest):
    """Download a small public file once; record its hash."""
    if not dest.exists():
        log(f"download {url}")
        tmp = dest.with_suffix(dest.suffix + ".part")
        import subprocess  # curl: resumable, retried
        subprocess.run(["curl", "-sSL", "--retry", "8", "--retry-all-errors", "-C", "-", "-o", str(tmp), url],
                       check=True)
        tmp.rename(dest)
    log(f"input {dest.name} sha256={sha256(dest)[:16]} bytes={dest.stat().st_size}")
    return dest


# ---------------------------------------------------------------- A. resources
def resources():
    vm = psutil.virtual_memory(); du = shutil.disk_usage(ROOT)
    est = {  # bytes to be stored if Phase 3 runs (from Phase 0 listings)
        "cellNexus pseudobulk h5ad (optional local copy)": 11.09e9,
        "GTEx v10 gene reads gct.gz": 0.942e9, "GTEx v10 gene TPM gct.gz (optional)": 2.257e9,
        "GENCODE v44 basic GTF": 0.030e9, "GRCh38 primary assembly FASTA (GC%)": 0.95e9,
        "derived parquet (pseudobulk subset, est.)": 4e9,
    }
    rows = [{"item": k, "GB": round(v / 1e9, 2)} for k, v in est.items()]
    rows.append({"item": "TOTAL planned", "GB": round(sum(est.values()) / 1e9, 2)})
    rows.append({"item": "disk free now", "GB": round(du.free / 1e9, 1)})
    rows.append({"item": "RAM total / available", "GB": f"{vm.total/1e9:.1f} / {vm.available/1e9:.1f}"})
    # Peak RAM plan: one stratum at a time, <= 500 pseudobulks x 15,404 genes x 8 B = 62 MB per block.
    rows.append({"item": "peak RAM per stratum block (500 x 15404 float64)", "GB": round(500 * 15404 * 8 / 1e9, 3)})
    df = pd.DataFrame(rows); df.to_csv(RES / "phase1_resources.csv", index=False)
    return df


# ---------------------------------------------------------------- B. cellNexus metadata (no X)
def load_pb_obs():
    cache = DER / "cellnexus_pseudobulk_obs.parquet"
    if cache.exists():
        return pd.read_parquet(cache), pd.read_parquet(DER / "cellnexus_pseudobulk_var.parquet")
    # Resumable: one column per HTTP session, retried, each cached (post-launch fix 2026-12-18 after a dropped
    # Zenodo connection; engineering only, no change to any rule).
    log("reading pseudobulk obs/var over HTTP range, column by column (X is NOT read)")
    coldir = DER / "pb_obs_cols"; coldir.mkdir(exist_ok=True)
    # Only the columns needed: row id (= sample_id___cell_type), cell counts, age, QC flags. dataset, donor,
    # disease, tissue, sex, assay come from census_sample_metadata via sample_id (remote string reads are slow).
    cols = ["_index", ".aggregated_cells", "age_days", "alive", "empty_droplet", "high_mitochondrion",
            "scDblFinder.class"]

    def read_col(c):
        p = coldir / f"{re.sub(r'[^A-Za-z0-9_]', '_', c)}.parquet"
        if p.exists():
            return pd.read_parquet(p)["v"]
        for attempt in range(8):
            try:
                with fsspec.open(PB_URL, "rb", block_size=2**20) as fh, h5py.File(fh, "r") as f:
                    s = pd.Series(ad.io.read_elem(f["obs"][c]))
                break
            except Exception as e:
                log(f"  retry {attempt+1} {c}: {type(e).__name__}"); time.sleep(10 * (attempt + 1))
        else:
            raise RuntimeError(f"failed reading obs/{c}")
        if s.dtype == object:
            s = s.map(lambda v: v.decode() if isinstance(v, bytes) else v).astype(str)
        pd.DataFrame({"v": s}).to_parquet(p)
        log(f"  obs/{c} n={len(s)}")
        return s

    from concurrent.futures import ThreadPoolExecutor
    with ThreadPoolExecutor(max_workers=len(cols)) as ex:
        vals = dict(zip(cols, ex.map(read_col, cols)))
    obs = pd.DataFrame({c: vals[c].values for c in cols}).rename(columns={"_index": "pb_row"})
    parts = obs["pb_row"].str.rsplit("___", n=1, expand=True)  # sample_id may itself contain "___"
    obs["sample_id"], obs["cell_type_unified_ensemble"] = parts[0], parts[1]
    with fsspec.open(PB_URL, "rb", block_size=2**20) as fh, h5py.File(fh, "r") as f:
        var = pd.DataFrame({"gene_id": [v.decode() if isinstance(v, bytes) else v for v in f["var/_index"][:]]})
    obs.to_parquet(cache); var.to_parquet(DER / "cellnexus_pseudobulk_var.parquet")
    return obs, var


def load_sample_meta():
    # The *_sample_metadata files are 50k-cell subsets (Phase 1 finding), so the full cell-level Census table
    # (44M cells, 434 MB) is collapsed to one row per sample_id; inconsistencies within a sample are counted.
    c = fetch(NECTAR + f"census_cell_metadata.{META_VERSION}.parquet",
              RAW / "cellnexus" / f"census_cell_metadata.{META_VERSION}.parquet")
    cache = DER / f"census_sample_level.{META_VERSION}.parquet"
    if not cache.exists():
        con = duckdb.connect()
        con.execute(f"""COPY (SELECT sample_id,
              any_value(dataset_id) dataset_id, any_value(donor_id) donor_id, any_value(sex) sex,
              any_value(assay) assay, any_value(assay_ontology_term_id) assay_ontology_term_id,
              any_value(disease) disease, any_value(disease_ontology_term_id) disease_ontology_term_id,
              any_value(tissue) tissue, any_value(tissue_type) tissue_type,
              any_value(development_stage) development_stage,
              bool_and(CAST(is_primary_data AS BOOLEAN)) is_primary_data,
              any_value(suspension_type) suspension_type, any_value(title) title, count(*) n_cells_census,
              count(DISTINCT donor_id) nd_donor, count(DISTINCT assay) nd_assay, count(DISTINCT disease) nd_disease,
              count(DISTINCT tissue) nd_tissue, count(DISTINCT development_stage) nd_stage, count(DISTINCT sex) nd_sex,
              count(DISTINCT dataset_id) nd_dataset
            FROM read_parquet('{c.as_posix()}') GROUP BY sample_id) TO '{cache.as_posix()}' (FORMAT parquet)""")
    cen = pd.read_parquet(cache)
    return cen, None


def age_from_stage(s):
    """Parse 'NN-year-old ...' -> years; decades like 'sixth decade' -> midpoint; else NaN."""
    if not isinstance(s, str):
        return np.nan
    m = re.match(r"^(\d+)-year-old", s)
    if m:
        return float(m.group(1))
    dec = {"third": 25, "fourth": 35, "fifth": 45, "sixth": 55, "seventh": 65, "eighth": 75, "ninth": 85}
    for k, v in dec.items():
        if s.startswith(k + " decade"):
            return float(v)
    if "80 year-old and over" in s:
        return 85.0
    return np.nan


def single_cell_audit(obs, cen, nex):
    out = {}
    out["pb_rows"] = len(obs)
    # QC flag composition of pseudobulk rows (pseudobulk is said to use QC-passed cells only: verify)
    flags = {c: obs[c].astype(str).value_counts(dropna=False).to_dict()
             for c in ["alive", "empty_droplet", "high_mitochondrion", "scDblFinder.class"] if c in obs}
    out["qc_flags"] = flags
    # join sample-level census metadata (sex, assay ontology id, development_stage, is_primary_data)
    keep = ["sample_id", "dataset_id", "donor_id", "disease", "tissue", "sex", "assay_ontology_term_id",
            "development_stage", "is_primary_data", "disease_ontology_term_id", "suspension_type"]
    keep = [k for k in keep if k in cen.columns]
    cen1 = cen[keep].drop_duplicates("sample_id")
    m = obs.merge(cen1, on="sample_id", how="left", indicator=True)
    out["join_sample_id_match_rate"] = round((m["_merge"] == "both").mean(), 4)
    nd = [c for c in cen.columns if c.startswith("nd_")]
    out["samples_with_inconsistent_fields"] = {c: int((cen[c] > 1).sum()) for c in nd}
    # development_stage parsing vs age_days
    m["age_y"] = m["age_days"].astype(float) / 365.25
    m["age_stage_y"] = m["development_stage"].map(age_from_stage)
    dev = pd.DataFrame({
        "n_rows": [len(m)],
        "age_days_missing": [m["age_days"].isna().sum()],
        "stage_unparsed": [m["age_stage_y"].isna().sum()],
        "abs_diff_gt_2y": [((m["age_y"] - m["age_stage_y"]).abs() > 2).sum()],
    })
    dev.to_csv(RES / "phase1_age_parsing_check.csv", index=False)
    stage_unparsed = (m.loc[m["age_stage_y"].isna(), "development_stage"].value_counts().head(30)
                      .rename_axis("development_stage").reset_index(name="n_rows"))
    stage_unparsed.to_csv(RES / "phase1_age_stage_unparsed_top30.csv", index=False)
    # inclusion
    m["assay_group"] = m["assay_ontology_term_id"].map(ASSAY_GROUPS)
    m["platform"] = m["assay_group"].map(PLATFORM)
    steps = [("all pseudobulk rows", np.ones(len(m), bool))]
    cond = np.ones(len(m), bool)
    for name, c in [
        ("assay in 10x3 v2/v3, 10x5 v1/v2, Smart-seq2", m["assay_group"].notna()),
        ("disease == normal", m["disease"].astype(str) == "normal"),
        ("age >= 18 y (age_days)", m["age_days"].astype(float) >= ADULT_DAYS),
        ("is_primary_data", m["is_primary_data"].astype(str).str.lower() == "true"),
        ("QC: alive, not empty, not high mito, singlet",
         (m["alive"].astype(str) == "True") & (m["empty_droplet"].astype(str) == "False")
         & (m["high_mitochondrion"].astype(str) == "False")
         & (~m["scDblFinder.class"].astype(str).isin(["doublet"]))),
    ]:
        cond = cond & np.asarray(c)
        steps.append((name, cond.copy()))
    flow = pd.DataFrame([{"step": s, "pb_rows": int(c.sum()),
                          "donors": m.loc[c, ["dataset_id", "donor_id"]].drop_duplicates().shape[0]}
                         for s, c in steps])
    flow.to_csv(RES / "phase1_inclusion_flow.csv", index=False)
    a = m[cond].copy()
    # donor key: donor_id is only unique within a dataset; cross-dataset duplicates flagged separately
    a["donor_key"] = a["dataset_id"].astype(str) + "|" + a["donor_id"].astype(str)
    dup = (a.groupby("donor_id")["dataset_id"].nunique().loc[lambda s: s > 1])
    out["donor_ids_in_multiple_datasets"] = int(len(dup))
    # multiplicity: rows per donor x dataset x assay x tissue x cell type (to aggregate into one pseudobulk)
    key = ["dataset_id", "donor_key", "assay_group", "tissue", "cell_type_unified_ensemble"]
    g = a.groupby(key, observed=True).agg(n_rows=("pb_row", "size"), n_samples=("sample_id", "nunique"),
                                         cells=(".aggregated_cells", "sum"), age_y=("age_y", "first"),
                                         age_nuniq=("age_y", "nunique"), sex=("sex", "first"))
    g = g.reset_index()
    out["donor_units"] = len(g)
    out["donor_units_multi_sample"] = int((g["n_samples"] > 1).sum())
    out["donor_units_age_inconsistent"] = int((g["age_nuniq"] > 1).sum())
    g.drop(columns="age_nuniq").to_parquet(DER / "phase1_donor_units.parquet")
    return a, g, flow, out


def strata_table(g):
    def summ(d):
        ages = d.groupby("donor_key")["age_y"].first()
        sex = d.groupby("donor_key")["sex"].first().astype(str)
        return pd.Series({
            "n_donors": ages.size, "n_datasets": d["dataset_id"].nunique(),
            "age_min": ages.min(), "age_q1": ages.quantile(.25), "age_median": ages.median(),
            "age_q3": ages.quantile(.75), "age_max": ages.max(), "age_span": ages.max() - ages.min(),
            "age_sd": ages.std(), "n_female": (sex == "female").sum(), "n_male": (sex == "male").sum(),
            "median_cells_per_donor_pb": d.groupby("donor_key")["cells"].sum().median(),
            "frac_donor_pb_ge20_cells": (d.groupby("donor_key")["cells"].sum() >= 20).mean(),
            "frac_donor_pb_ge50_cells": (d.groupby("donor_key")["cells"].sum() >= 50).mean(),
            "max_donor_share_largest_dataset": d.groupby("dataset_id")["donor_key"].nunique().max() / ages.size,
        })
    s = g.groupby(["tissue", "cell_type_unified_ensemble", "assay_group"], observed=True).apply(summ).reset_index()
    s["platform"] = s["assay_group"].map(PLATFORM)
    s = power_columns(s)
    s.sort_values("n_donors", ascending=False).to_csv(RES / "phase1_strata_assay_version.csv", index=False)
    # platform level (v2+v3 pooled; versions kept as a covariate later)
    gp = g.assign(platform=g["assay_group"].map(PLATFORM))
    p = gp.groupby(["tissue", "cell_type_unified_ensemble", "platform"], observed=True).apply(summ).reset_index()
    p = power_columns(p)
    p.sort_values("n_donors", ascending=False).to_csv(RES / "phase1_strata_platform.csv", index=False)
    # cross-platform overlap
    rows = []
    for thr in DONOR_THRESHOLDS:
        ok = p[(p["n_donors"] >= thr) & (p["age_span"] >= MIN_AGE_SPAN_Y)]
        piv = ok.groupby(["tissue", "cell_type_unified_ensemble"])["platform"].apply(lambda x: ",".join(sorted(x)))
        for (t, ct), plats in piv.items():
            rows.append({"min_donors": thr, "tissue": t, "cell_type": ct, "platforms": plats,
                         "n_platforms": plats.count(",") + 1})
    ov = pd.DataFrame(rows)
    ov.to_csv(RES / "phase1_platform_overlap.csv", index=False)
    return s, p, ov


def power_columns(df):
    """Analytic, blinded: minimum detectable donor-level correlation between age and a pre-specified donor
    summary (e.g. long-minus-short log-expression score) by Fisher z, two-sided. Also expressed as a slope in
    SD units of the score per decade of age, given the stratum's own age SD (metadata only)."""
    n = df["n_donors"].astype(float)
    za = stats.norm.ppf(1 - ALPHA / 2)
    for pw in POWERS:
        zb = stats.norm.ppf(pw)
        r = np.tanh((za + zb) / np.sqrt(np.clip(n - 3, 1, None)))
        r[n < 6] = np.nan
        df[f"mde_r_power{int(pw*100)}"] = r.round(3)
        df[f"mde_sd_per_decade_power{int(pw*100)}"] = (r / (df["age_sd"] / 10)).round(3)
    return df


# ---------------------------------------------------------------- C. gene annotation
def gene_annotation(var):
    gtf = fetch(GTF_URL, RAW / "annotation" / "gencode.v44.basic.annotation.gtf.gz")
    rec = []
    with gzip.open(gtf, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if f[2] not in ("gene", "transcript", "exon", "UTR", "CDS"):
                continue
            at = f[8]
            gid = re.search(r'gene_id "([^"]+)"', at).group(1).split(".")[0]
            tid = re.search(r'transcript_id "([^"]+)"', at)
            rec.append((f[2], gid, tid.group(1) if tid else None, f[0], int(f[3]), int(f[4]), f[6],
                        'tag "Ensembl_canonical"' in at,
                        re.search(r'gene_type "([^"]+)"', at).group(1)))
    df = pd.DataFrame(rec, columns=["feat", "gene", "tx", "chr", "start", "end", "strand", "canonical", "gtype"])
    genes = df[df.feat == "gene"].drop_duplicates("gene").set_index("gene")
    genes["span"] = genes["end"] - genes["start"] + 1
    ex = df[df.feat == "exon"].sort_values(["gene", "start"])

    def union_len(d):
        tot, cs, ce = 0, None, None
        for s, e in zip(d["start"].values, d["end"].values):
            if cs is None or s > ce + 1:
                if cs is not None:
                    tot += ce - cs + 1
                cs, ce = s, e
            else:
                ce = max(ce, e)
        return tot + (ce - cs + 1 if cs is not None else 0)

    genes["exon_union"] = ex.groupby("gene")[["start", "end"]].apply(union_len)
    genes["intron_union"] = genes["span"] - genes["exon_union"]
    genes["n_tx"] = df[df.feat == "transcript"].groupby("gene")["tx"].nunique()
    can = df[df.canonical]
    genes["canon_mature"] = can[can.feat == "exon"].assign(L=lambda d: d.end - d.start + 1).groupby("gene")["L"].sum()
    genes["canon_n_exons"] = can[can.feat == "exon"].groupby("gene").size()
    # 3'UTR of canonical transcript: UTR segments downstream of the last CDS base (GENCODE UTR features
    # overlap the stop codon, so the stop codon cannot be the anchor - fixed 2026-12-18 before any outcome)
    utr = can[can.feat == "UTR"].merge(can[can.feat == "CDS"].groupby("tx")[["start", "end"]]
                                       .agg({"start": "min", "end": "max"}).rename(columns={"start": "ss", "end": "se"}),
                                       left_on="tx", right_index=True, how="inner")
    three = utr[((utr.strand == "+") & (utr.start > utr.se)) | ((utr.strand == "-") & (utr.end < utr.ss))]
    genes["canon_3utr"] = three.assign(L=lambda d: d.end - d.start + 1).groupby("gene")["L"].sum()
    genes["canon_intron"] = genes["span"] - genes["canon_mature"]  # approx (canonical span ~ gene span)
    genes = genes[["chr", "gtype", "span", "exon_union", "intron_union", "n_tx", "canon_mature",
                   "canon_n_exons", "canon_3utr", "canon_intron"]]
    genes.to_parquet(DER / "gene_length_metrics_gencode_v44.parquet")
    # alignment with cellNexus genes
    ids = var["gene_id"].str.split(".").str[0]
    inn = genes.reindex(ids)
    cov = {
        "cellnexus_genes": len(ids), "found_in_gencode_v44_basic": int(inn["span"].notna().sum()),
        "protein_coding": int((inn["gtype"] == "protein_coding").sum()),
        "multi_exon (separable intron vs exon)": int((inn["canon_n_exons"] > 1).sum()),
        "with_canonical_3utr": int(inn["canon_3utr"].notna().sum()),
    }
    L = np.log10(inn[["span", "intron_union", "exon_union", "canon_mature", "canon_3utr", "n_tx"]]
                 .where(lambda d: d > 0))
    corr = L.corr(method="spearman").round(3)
    corr.to_csv(RES / "phase1_length_metric_spearman_cellnexus_genes.csv")
    return cov, corr


# ---------------------------------------------------------------- D. GTEx v10 metadata (no expression)
def gtex_audit():
    subj = pd.read_csv(fetch(GTEX + "GTEx_Analysis_v10_Annotations_SubjectPhenotypesDS.txt",
                             RAW / "gtex" / "GTEx_Analysis_v10_Annotations_SubjectPhenotypesDS.txt"), sep="\t")
    samp = pd.read_csv(fetch(GTEX + "GTEx_Analysis_v10_Annotations_SampleAttributesDS.txt",
                             RAW / "gtex" / "GTEx_Analysis_v10_Annotations_SampleAttributesDS.txt"),
                       sep="\t", low_memory=False)
    samp["SUBJID"] = samp["SAMPID"].str.split("-").str[:2].str.join("-")
    rs = samp[samp["SMAFRZE"] == "RNASEQ"].merge(subj, on="SUBJID", how="left")
    tis = rs.groupby("SMTSD").agg(n_samples=("SAMPID", "size"), n_donors=("SUBJID", "nunique"),
                                  rin_missing=("SMRIN", lambda x: x.isna().mean()),
                                  rin_median=("SMRIN", "median"),
                                  isch_missing=("SMTSISCH", lambda x: x.isna().mean()),
                                  isch_median_min=("SMTSISCH", "median"),
                                  dthhrdy_missing=("DTHHRDY", lambda x: x.isna().mean()),
                                  n_centers=("SMCENTER", "nunique"), n_ge_batches=("SMGEBTCH", "nunique"),
                                  frac_with_3pbias_metric=("SM3PBMN", lambda x: x.notna().mean()),
                                  frac_with_intronic_rate=("SMNTRNRT", lambda x: x.notna().mean()))
    age_cols = rs.groupby(["SMTSD", "AGE"])["SUBJID"].nunique().unstack(fill_value=0)
    tis = tis.join(age_cols).sort_values("n_donors", ascending=False)
    tis.to_csv(RES / "phase1_gtex_v10_tissues.csv")
    # donor-level: AGE x DTHHRDY collinearity (metadata only)
    ct = pd.crosstab(subj["AGE"], subj["DTHHRDY"].fillna(-1).astype(int))
    chi2 = stats.chi2_contingency(ct)[0]
    cramer_v = float(np.sqrt(chi2 / (ct.values.sum() * (min(ct.shape) - 1))))
    ct.to_csv(RES / "phase1_gtex_age_by_hardy.csv")
    tpd = rs.groupby("SUBJID")["SMTSD"].nunique()
    info = {"donors": int(subj.shape[0]), "rnaseq_samples": int(rs.shape[0]), "tissues": int(rs["SMTSD"].nunique()),
            "AGE_levels": subj["AGE"].value_counts().sort_index().to_dict(),
            "DTHHRDY_levels_incl_missing(-1)": subj["DTHHRDY"].fillna(-1).astype(int).value_counts().sort_index().to_dict(),
            "cramers_V_AGE_x_DTHHRDY": round(cramer_v, 3),
            "tissues_per_donor_median": float(tpd.median()), "tissues_per_donor_max": int(tpd.max())}
    return tis, info


# ---------------------------------------------------------------- E. report
def main():
    t0 = time.time()
    log(f"python {sys.version.split()[0]}; script sha256={sha256(Path(__file__))[:16]}")
    res = resources()
    obs, var = load_pb_obs(); log(f"pseudobulk obs rows={len(obs)} genes={len(var)}")
    cen, nex = load_sample_meta(); log(f"census sample meta rows={len(cen)}")
    a, g, flow, sc = single_cell_audit(obs, cen, nex); log(f"donor units={len(g)}")
    s, p, ov = strata_table(g)
    cov, corr = gene_annotation(var); log(f"gene coverage {cov}")
    tis, gx = gtex_audit(); log(f"gtex {gx['donors']} donors, {gx['tissues']} tissues")

    def top(df, n=25, by="n_donors"):
        d = df.sort_values(by, ascending=False) if by in df else df
        return d.head(n).to_markdown(index=False)

    plat_sum = p.groupby("platform").agg(strata=("n_donors", "size"),
                                         strata_ge15=("n_donors", lambda x: (x >= 15).sum()),
                                         strata_ge25=("n_donors", lambda x: (x >= 25).sum()),
                                         donors_median=("n_donors", "median")).reset_index()
    ov_sum = (ov.groupby(["min_donors", "n_platforms"]).size().rename("n_tissue_celltype").reset_index()
              if len(ov) else pd.DataFrame())
    md = [
        "# Phase 1 blinded coverage report", "",
        f"Generated {time.strftime('%Y-%m-%d %H:%M')} by scripts/01_blinded_coverage_audit.py. "
        "BLINDED: no expression values read, no age-expression or age-length statistic computed.", "",
        "## Resources", res.to_markdown(index=False), "",
        "## Single-cell (cellNexus pseudobulk + Census sample metadata)",
        f"- sample_id join match rate: {sc['join_sample_id_match_rate']}",
        f"- QC flag composition of pseudobulk rows: `{json.dumps(sc['qc_flags'])}`",
        f"- samples with >1 distinct value inside (Census cell table): `{json.dumps(sc['samples_with_inconsistent_fields'])}`",
        f"- donor_id values reused across datasets: {sc['donor_ids_in_multiple_datasets']} "
        "(donor key = dataset_id|donor_id)",
        f"- donor units (dataset x donor x assay x tissue x cell type): {sc['donor_units']}; "
        f"with >1 sample to aggregate: {sc['donor_units_multi_sample']}; inconsistent age within unit: "
        f"{sc['donor_units_age_inconsistent']}", "",
        "### Inclusion flow", flow.to_markdown(index=False), "",
        "### Age parsing check", pd.read_csv(RES / "phase1_age_parsing_check.csv").to_markdown(index=False), "",
        "### Strata per platform", plat_sum.to_markdown(index=False), "",
        "### Cross-platform overlap (age span >= 30 y)",
        ov_sum.to_markdown(index=False) if len(ov_sum) else "none", "",
        "### Largest strata (platform level)", top(p), "",
        "MDE columns: minimum detectable donor-level |r| between age and a pre-specified donor score "
        "(alpha 0.05 two-sided; no multiplicity correction), and the same as SD of score per decade.", "",
        "## Gene annotation (GENCODE v44 basic)", f"`{json.dumps(cov)}`", "",
        "Spearman correlation among log10 length metrics (annotation only):", corr.to_markdown(), "",
        "## GTEx v10 open-access metadata", f"`{json.dumps(gx)}`", "",
        top(tis.reset_index(), 60), "",
        f"Runtime {time.time()-t0:.0f} s. Full tables: results/phase1_*.csv.",
    ]
    (RES / "blinded_coverage_report.md").write_text("\n".join(md), encoding="utf-8")
    log("DONE results/blinded_coverage_report.md")


if __name__ == "__main__":
    main()
