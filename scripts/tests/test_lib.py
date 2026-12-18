"""Synthetic checks of gltd_lib (no real data)."""
import sys; from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import numpy as np, pandas as pd, statsmodels.api as sm
import gltd_lib as gl
rng = np.random.default_rng(1)
n, G = 60, 300
age = rng.uniform(2, 8, n); sex = rng.integers(0, 2, n); ds = rng.integers(0, 3, n)
df = pd.DataFrame({"loglib": rng.normal(4, .2, n), "sex": sex.astype(str), "ds": ds.astype(str)})
Z = gl.design(df, ["loglib"], ["sex", "ds"])
Y = rng.normal(size=(n, G)); Y[:, 0] += 0.5 * age
# 1. FWL beta equals OLS age coefficient
R = gl.residual_weights(age, Z, np.ones((1, n))); b = (R @ Y)[0]
ols = sm.OLS(Y[:, 0], np.column_stack([age, Z])).fit().params[0]
print("1 FWL vs OLS", round(b[0], 6), round(ols, 6))
# 2. weights = duplication
w = rng.integers(0, 3, n).astype(float); idx = np.repeat(np.arange(n), w.astype(int))
bw = (gl.residual_weights(age, Z, w[None]) @ Y)[0, 0]
bd = sm.OLS(Y[idx, 0], np.column_stack([age, Z])[idx]).fit().params[0]
print("2 weights vs duplication", round(bw, 6), round(bd, 6))
# 3. permutation residuals give same beta as OLS for a permuted age
ap = gl.permuted_ages(age, ds, 3, 5)
bp = (gl.residual_perm(ap, Z) @ Y)[1, 0]
print("3 perm FWL vs OLS", round(bp, 6), round(sm.OLS(Y[:, 0], np.column_stack([ap[1], Z])).fit().params[0], 6))
# 4. spearman rows
L = rng.normal(size=G); from scipy import stats
print("4 spearman", round(gl.spearman_rows(Y[:2], stats.rankdata(L))[1], 6), round(stats.spearmanr(Y[1], L)[0], 6))
# 5. null calibration of permutation p on pure noise (rho of beta with L)
ps = []
for k in range(200):
    Yk = rng.normal(size=(n, G)); a2 = rng.uniform(2, 8, n)
    rL = stats.rankdata(L)
    obs = gl.spearman_rows(gl.residual_weights(a2, Z, np.ones((1, n))) @ Yk, rL)[0]
    nul = gl.spearman_rows(gl.residual_perm(gl.permuted_ages(a2, ds, 200, k), Z) @ Yk, rL)
    ps.append(gl.perm_p(obs, nul))
print("5 null p<0.05 share", np.mean(np.array(ps) < 0.05))
# 6. TMM on equal composition ~1; MoR scaling
C = rng.poisson(50, (5, 1000)).astype(float); C[1] *= 2
print("6 TMM", np.round(gl.tmm_factors(C), 3), "MoR", np.round(gl.mor_factors(C), 3))
# 7. bootstrap weights shared draws
u = pd.DataFrame({"dataset_id": ["A"] * 4 + ["B"] * 3, "donor_id": list("abcdxyz")})
W1 = gl.bootstrap_weights(u, {"A": list("abcd"), "B": list("xyz")}, 3)
W2 = gl.bootstrap_weights(u.iloc[[0, 1, 4]], {"A": list("abcd"), "B": list("xyz")}, 3)
print("7 shared draws consistent", np.allclose(W1[:, [0, 1, 4]], W2), "row sums", W1.sum(1))
