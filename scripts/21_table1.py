"""Table 1 (data and strata) written as a whole tabular into paper/tables/tab_data.tex from result files."""
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
P = pd.read_csv(ROOT / "results/p3_sc_primary_strata.csv")
G = pd.read_parquet(ROOT / "results/p3_gtex/results.parquet")
NUC = pd.read_csv(ROOT / "results/posthoc_a5/suspension_by_tissue.csv", index_col=0)
NUC = (100 * NUC.get("nucleus", 0) / NUC.sum(axis=1)).round().astype(int)
PLAT = {"10x3": r"10x 3$'$", "10x5": r"10x 5$'$"}
rows = []
for (t, pl), d in P.groupby(["tissue", "platform"]):
    cls = d.N0_class.value_counts()
    rows.append((t[0].upper() + t[1:], PLAT[pl], len(d), f"{int(d.n_units.min())}--{int(d.n_units.max())}",
                 f"{int(d.age_min.min())}--{int(d.age_max.max())}", (str(int(NUC[t])) if t in NUC.index else "n/a"), int(cls.get("DECLINE", 0)), int(cls.get("REVERSE", 0)),
                 int(cls.get("INCONCLUSIVE", 0))))
rows.sort(key=lambda r: (-r[2], r[0]))
L = [r"\begin{tabularx}{\textwidth}{@{}>{\raggedright\arraybackslash}X l r r r r r r r@{}}", r"\toprule",
     r"Tissue & Platform & Strata & Donors & Age (y) & Nuclei (\%) & Decl. & Rev. & Inconcl. \\", r"\midrule",
     r"\multicolumn{9}{@{}l}{\textit{Single-cell pseudobulk (cellNexus)}} \\"]
for r in rows:
    L.append(" & ".join(str(x) for x in r) + r" \\")
L.append(r"\midrule")
L.append(r"\multicolumn{9}{@{}l}{\textit{Bulk RNA-seq (GTEx v10)}} \\")
for nm, d in (("Brain regions", G[G.brain]), ("Body tissues", G[~G.brain])):
    L.append(f"{nm} & bulk & {len(d)} & {int(d.n.min())}--{int(d.n.max())} & 20--79 & -- & -- & -- & -- " + r"\\")
L += [r"\bottomrule", r"\end{tabularx}"]
out = ROOT / "paper/tables/tab_data.tex"
out.write_text("\n".join(L) + "\n", encoding="ascii")
print(out, len(rows), "single-cell rows")
