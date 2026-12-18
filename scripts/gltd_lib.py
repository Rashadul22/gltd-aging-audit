"""Shared statistics for protocol_v1 (single-cell and GTEx modules).

Core identity (Frisch-Waugh-Lovell): with nuisance design Z and weights w (bootstrap multiplicities),
the age coefficient of every gene is beta_g = sum_i w_i r_i y_ig / sum_i w_i r_i^2, where r = residual of age on Z
(weighted LS). So B bootstrap or permutation replicates for all genes are one (B x n) @ (n x G) product.
"""
import zlib
import numpy as np
import pandas as pd
from scipy import stats

SEED = 20261218


# ------------------------------------------------------------------ normalizations (size factors fixed
# from the original stratum, like the gene filter; per-sample factors do not depend on resampling)
def log2cpm(counts, lib, prior=1.0):
    return np.log2((counts + prior) / (lib[:, None] + 2 * prior) * 1e6)


def tmm_factors(counts, logratio_trim=0.3, sum_trim=0.05):
    """edgeR TMM (calcNormFactors default). counts: n x G. Returns factors with geometric mean 1."""
    lib = counts.sum(1)
    uq = np.quantile(counts / lib[:, None], 0.75, axis=1)
    ref = int(np.argmin(np.abs(uq - uq.mean())))
    r, nr = counts[ref], lib[ref]
    f = np.ones(len(counts))
    for i in range(len(counts)):
        y, n = counts[i], lib[i]
        ok = (y > 0) & (r > 0)
        if i == ref or ok.sum() < 10:
            continue
        yi, ri = y[ok], r[ok]
        M = np.log2((yi / n) / (ri / nr))
        A = 0.5 * np.log2((yi / n) * (ri / nr))
        v = (n - yi) / n / yi + (nr - ri) / nr / ri
        m = len(M)
        lo, hi = np.floor(m * logratio_trim) + 1, m + 1 - np.floor(m * logratio_trim)
        loA, hiA = np.floor(m * sum_trim) + 1, m + 1 - np.floor(m * sum_trim)
        rM, rA = stats.rankdata(M), stats.rankdata(A)
        keep = (rM >= lo) & (rM <= hi) & (rA >= loA) & (rA <= hiA)
        f[i] = 2 ** (np.sum(M[keep] / v[keep]) / np.sum(1 / v[keep]))
    return f / np.exp(np.mean(np.log(f)))


def mor_factors(counts):
    """DESeq2 median-of-ratios size factors (genes with all counts > 0)."""
    pos = (counts > 0).all(0)
    lg = np.log(counts[:, pos])
    ref = lg.mean(0)
    return np.exp(np.median(lg - ref, axis=1))


def invariant_factors(counts, lib, k=500):
    """Size factors from the k genes with lowest CV of CPM across units (selected without age)."""
    cpm = counts / lib[:, None] * 1e6
    mu = cpm.mean(0)
    cv = np.where(mu > 0, cpm.std(0) / np.where(mu > 0, mu, 1), np.inf)
    cv[(counts > 0).mean(0) < 1] = np.inf  # require detection in every unit
    sel = np.argsort(cv)[:k]
    return mor_factors(counts[:, sel]), sel


def expression_variants(counts, genes_keep, module_mask):
    """Return dict norm -> (logY n x G_keep, lib_for_nuisance)."""
    lib = counts.sum(1).astype(float)
    sub = counts[:, genes_keep]
    out = {"N0": (log2cpm(sub, lib), lib)}
    f_tmm = tmm_factors(counts)
    out["N1"] = (log2cpm(sub, lib * f_tmm), lib)
    s_mor = mor_factors(counts)
    out["N2"] = (log2cpm(sub, s_mor * np.median(lib)), lib)
    s_inv, _ = invariant_factors(counts, lib)
    out["N3"] = (log2cpm(sub, s_inv * np.median(lib)), lib)
    keep4 = ~module_mask
    lib4 = counts[:, keep4].sum(1).astype(float)
    out["N4"] = (log2cpm(sub, lib4), lib4)  # module genes are dropped from G later by the caller
    return out


# ------------------------------------------------------------------ fast age coefficients
def residual_weights(age, Z, W):
    """age: n; Z: n x k nuisance; W: B x n nonnegative weights (bootstrap multiplicities or 1s).
    Returns R (B x n) with rows w * r / sum(w r^2), so beta = R @ Y."""
    B, n = W.shape
    R = np.zeros((B, n))
    for b in range(B):
        w = W[b]
        sw = np.sqrt(w)
        gam, *_ = np.linalg.lstsq(Z * sw[:, None], age * sw, rcond=None)
        r = age - Z @ gam
        den = np.sum(w * r * r)
        R[b] = w * r / den if den > 1e-12 else np.nan
    return R


def residual_perm(ages_perm, Z):
    """ages_perm: P x n permuted ages, unit weights. Returns P x n."""
    rank = np.linalg.matrix_rank(Z)
    U, s, _ = np.linalg.svd(Z, full_matrices=False)
    Q = U[:, : rank]
    Rr = ages_perm - (ages_perm @ Q) @ Q.T
    return Rr / np.sum(Rr * Rr, axis=1, keepdims=True)


def spearman_rows(Bmat, ranks_L):
    """Spearman rho between each row of Bmat (R x G) and a fixed ranked vector."""
    rb = stats.rankdata(Bmat, axis=1)
    rb = rb - rb.mean(1, keepdims=True)
    rl = ranks_L - ranks_L.mean()
    return (rb @ rl) / np.sqrt((rb * rb).sum(1) * (rl @ rl))


def ols_slope_rows(Bmat, x):
    xc = x - x.mean()
    return (Bmat - Bmat.mean(1, keepdims=True)) @ xc / (xc @ xc)


# ------------------------------------------------------------------ resampling plans
def dataset_draw(dataset_id, donors_sorted, b):
    """Shared donor draw: same (dataset, b) gives the same donors in every stratum and module."""
    rng = np.random.default_rng([SEED, zlib.crc32(str(dataset_id).encode()), b])
    idx = rng.integers(0, len(donors_sorted), len(donors_sorted))
    return pd.Series(np.asarray(donors_sorted)[idx]).value_counts()


def bootstrap_weights(units, dataset_donors, B):
    """units: DataFrame with dataset_id, donor_id (one row per unit in this analysis).
    dataset_donors: dict dataset -> sorted list of ALL donors of that dataset (in the whole cohort).
    Returns B x n multiplicity matrix."""
    W = np.zeros((B, len(units)))
    ds, dn = units["dataset_id"].values, units["donor_id"].values
    for b in range(B):
        for d in np.unique(ds):
            cnt = dataset_draw(d, dataset_donors[d], b)
            m = ds == d
            W[b, m] = cnt.reindex(dn[m]).fillna(0).values
    return W


def permuted_ages(age, groups, P, seed_key):
    rng = np.random.default_rng([SEED, seed_key, 1])
    out = np.empty((P, len(age)))
    g = pd.Series(groups).astype(str).values
    for p in range(P):
        a = age.copy()
        for k in np.unique(g):
            m = np.where(g == k)[0]
            a[m] = a[m][rng.permutation(len(m))]
        out[p] = a
    return out


def perm_p(obs, null):
    null = null[np.isfinite(null)]
    return (1 + np.sum(np.abs(null) >= abs(obs))) / (1 + len(null))


def ci(x, lo=2.5, hi=97.5):
    x = np.asarray(x)[np.isfinite(x)]
    return (np.percentile(x, lo), np.percentile(x, hi)) if len(x) else (np.nan, np.nan)


def classify(rho, lo, hi, q):
    if lo > -0.05 and hi < 0.05:
        return "ABSENT"
    if rho < 0 and hi < 0 and q < 0.05:
        return "DECLINE"
    if rho > 0 and lo > 0 and q < 0.05:
        return "REVERSE"
    return "INCONCLUSIVE"


def bh(p):
    p = np.asarray(p, float)
    q = np.full_like(p, np.nan)
    ok = np.isfinite(p)
    if ok.sum():
        from statsmodels.stats.multitest import multipletests
        q[ok] = multipletests(p[ok], method="fdr_bh")[1]
    return q


def design(df, cols_cont, cols_cat):
    """Nuisance design: intercept + continuous + one-hot categorical (drop first)."""
    parts = [np.ones((len(df), 1))]
    for c in cols_cont:
        parts.append(df[[c]].astype(float).values)
    for c in cols_cat:
        d = pd.get_dummies(df[c].astype(str), drop_first=True, dtype=float)
        if d.shape[1]:
            parts.append(d.values)
    return np.hstack(parts)


# ------------------------------------------------------------------ gene families / modules
IEG = {"FOS", "FOSB", "JUN", "JUNB", "JUND", "EGR1", "EGR2", "EGR3", "IER2", "IER3", "ATF3", "NR4A1", "NR4A2",
       "NR4A3", "DUSP1", "KLF2", "KLF4", "KLF6", "ZFP36", "HSPA1A", "HSPA1B", "DNAJB1"}


def module_mask(symbols):
    s = pd.Series(symbols).fillna("")
    m = (s.str.match(r"^(RPS|RPL)\d") | s.str.startswith("MT-") | s.str.startswith("HLA-") | s.isin(IEG)
         | s.str.match(r"^(CCL|CXCL)\d") | s.str.match(r"^IL\d") | s.isin({"S100A8", "S100A9"}))
    return m.values


FAMILIES = {
    "ribosomal": r"^(RPS|RPL)\d", "olfactory": r"^OR\d", "collagen": r"^COL\d", "HLA": r"^HLA-",
    "histone": r"^(H1-|H2A|H2B|H3|H4)", "synaptic": r"^(SYN|SYT|GRI|GRM|CACN)",
}
