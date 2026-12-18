"""POST HOC (amendment A6, after second external review): joint donor-level age permutation for single-cell strata.

One donor-to-age map per permutation (ages permuted among donors within dataset x sex), shared by every stratum of
that dataset, so cell types that share donors share the null. P = 10,000. Statistic unchanged (N0 rho, frozen
script 13 building blocks). Outputs per-stratum P (finer resolution, BH), and joint nulls for: blood 10x5 - 10x3
median rho over the 17 paired labels, and tissue x platform medians.
Output: results/posthoc_a6/sc_joint_perm.csv, sc_joint_summary.csv
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "4"); os.environ.setdefault("MKL_NUM_THREADS", "4")
import importlib.util, sys, time
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parent; ROOT = HERE.parent
sys.path.insert(0, str(HERE))
import gltd_lib as gl
spec = importlib.util.spec_from_file_location("s13", HERE / "13_singlecell_analysis.py")
s13 = importlib.util.module_from_spec(spec); spec.loader.exec_module(s13)
P = int(sys.argv[1]) if len(sys.argv) > 1 else 10000
CH = 1000
OUT = ROOT / "results/posthoc_a6"; OUT.mkdir(parents=True, exist_ok=True)


def main():
    t0 = time.time()
    s13.init(False, 0, 0)
    U = s13.G_["U"]; C = s13.G_["C"]
    S = pd.read_parquet(s13.SC / "strata.parquet"); prim = S[S.primary]
    PR = pd.read_csv(ROOT / "results/p3_sc_primary_strata.csv")
    prim = prim[prim.stratum.isin(PR.stratum)]
    Up = U[U.stratum.isin(prim.stratum)].reset_index(drop=True)
    # donor-level table: one age and sex per (dataset, donor)
    D = Up.groupby(["dataset_id", "donor_id"]).agg(age=("age", "first"), sex=("sex", "first")).reset_index()
    D["key"] = D.dataset_id.astype(str) + "|" + D.donor_id.astype(str)
    grp = (D.dataset_id.astype(str) + "|" + D.sex.astype(str)).values
    rng = np.random.default_rng([gl.SEED, 6060])
    A = np.empty((P, len(D)), np.float32)
    for p in range(P):
        a = D.age.values.copy()
        for g in np.unique(grp):
            m = np.where(grp == g)[0]; a[m] = a[m][rng.permutation(len(m))]
        A[p] = a / 10.0
    pos = dict(zip(D.key, range(len(D))))
    rows, nulls = [], {}
    for s in prim.stratum:
        d = Up[Up.stratum == s].reset_index(drop=True)
        Cs = np.asarray(C[d.u.values], dtype=np.float64)
        F = s13.G_["F"]; lib = Cs.sum(1)
        gm = s13.gene_mask(F, Cs, lib)
        L = np.log10(F[gm].intron_union.values.astype(float)); rL = stats.rankdata(L)
        Y = gl.log2cpm(Cs[:, gm], lib)
        Z = s13.nuisance(d, lib)
        age = d.age.values / 10.0
        obs = gl.spearman_rows(gl.residual_weights(age, Z, np.ones((1, len(d)))) @ Y, rL)[0]
        idx = np.array([pos[f"{x}|{y}"] for x, y in zip(d.dataset_id.astype(str), d.donor_id.astype(str))])
        nul = np.concatenate([gl.spearman_rows(gl.residual_perm(A[i:i + CH][:, idx].astype(float), Z) @ Y, rL)
                              for i in range(0, P, CH)])
        nulls[s] = nul.astype(np.float32)
        rows.append({"stratum": s, "rho": obs, "rho_frozen": float(PR.loc[PR.stratum == s, "N0_rho"].iloc[0]),
                     "p_joint": gl.perm_p(obs, nul), "null_sd": float(nul.std())})
        print(f"[{time.strftime('%H:%M:%S')}] {s}: rho {obs:.3f} p {rows[-1]['p_joint']:.4f}", flush=True)
    R = pd.DataFrame(rows).merge(PR[["stratum", "tissue", "label", "platform", "N0_class"]], on="stratum")
    R["q_joint"] = gl.bh(R.p_joint.values)
    R.to_csv(OUT / "sc_joint_perm.csv", index=False)
    np.savez_compressed(OUT / "sc_joint_nulls.npz", **{f"s{i}": nulls[s] for i, s in enumerate(R.stratum)})
    summ = []
    # blood 10x5 - 10x3 over paired labels
    bl = R[R.tissue == "blood"]; lab = sorted(set(bl[bl.platform == "10x3"].label) & set(bl[bl.platform == "10x5"].label))
    s3 = [bl[(bl.label == l) & (bl.platform == "10x3")].stratum.iloc[0] for l in lab]
    s5 = [bl[(bl.label == l) & (bl.platform == "10x5")].stratum.iloc[0] for l in lab]
    ob = R.set_index("stratum").rho
    o = np.median(ob[s5]) - np.median(ob[s3])
    nd = np.median(np.vstack([nulls[x] for x in s5]), 0) - np.median(np.vstack([nulls[x] for x in s3]), 0)
    summ.append({"test": "blood 10x5 - 10x3 median rho (paired labels)", "n": len(lab), "obs": o, "p": gl.perm_p(o, nd)})
    for (t, pl), g in R.groupby(["tissue", "platform"]):
        o = g.rho.median(); nd = np.median(np.vstack([nulls[x] for x in g.stratum]), 0)
        summ.append({"test": f"median rho {t} {pl}", "n": len(g), "obs": o, "p": gl.perm_p(o, nd)})
    pd.DataFrame(summ).to_csv(OUT / "sc_joint_summary.csv", index=False)
    print(pd.DataFrame(summ).round(4).to_string(index=False))
    print("max |rho - frozen|", float((R.rho - R.rho_frozen).abs().max()), "| q<0.05:", int((R.q_joint < 0.05).sum()),
          "| p<0.05:", int((R.p_joint < 0.05).sum()), f"| runtime {time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
