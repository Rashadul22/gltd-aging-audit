"""Study design and cohort figure (paper Fig. 1), Nature-style: pictorial pipeline (a) + real cohort/inference
panels (b-e). Drawn at the sn-jnl text width (131 mm). v2, 2026-12-18 (v1 archived in figures/_old_20261218)."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyArrowPatch, Rectangle, Ellipse, FancyBboxPatch

ROOT = Path(__file__).resolve().parents[2]
plt.rcParams.update({"font.family": "Arial", "font.size": 6, "axes.linewidth": 0.5, "xtick.major.width": 0.5,
                     "ytick.major.width": 0.5, "xtick.major.size": 2, "ytick.major.size": 2,
                     "axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42})
MM = 1 / 25.4
W, H = 131, 97
TOPF = 0.465                     # fraction of height for panel a
HA = H * TOPF                    # panel a height in mm
BLUE, VERM, GREEN, OCHRE, INK, GREY, LG = "#3B6FB6", "#D1603D", "#3A9E7E", "#C99A2E", "#2B2B2B", "#8C8C8C", "#D9D9D9"
rng = np.random.default_rng(7)

S2 = pd.read_excel(ROOT / "paper/supplement/additional_file_1.xlsx", "S2_strata")
S3 = pd.read_excel(ROOT / "paper/supplement/additional_file_1.xlsx", "S3_gtex")
JP = pd.read_csv(ROOT / "results/posthoc_a6/sc_joint_perm.csv")
NULLS = np.load(ROOT / "results/posthoc_a6/sc_joint_nulls.npz")

fig = plt.figure(figsize=(W * MM, H * MM))
A = fig.add_axes([0, 1 - TOPF, 1, TOPF]); A.set_xlim(0, W); A.set_ylim(0, HA); A.axis("off")


def letter(ax, x, y, s, data=False):
    ax.text(x, y, s, fontsize=8, fontweight="bold", ha="left", va="top", color=INK,
            transform=ax.transData if data else ax.transAxes)


def arrow(x0, y0, x1, y1):
    A.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>", mutation_scale=5, lw=0.6, color=GREY))


def person(x, y, s, c):
    A.add_patch(Circle((x, y + 2.3 * s), 0.75 * s, fc=c, ec="none"))
    A.add_patch(FancyBboxPatch((x - 0.95 * s, y), 1.9 * s, 1.35 * s,
                               boxstyle=f"round,pad=0,rounding_size={0.7 * s}", fc=c, ec="none"))


def mini(x0, y0, w, h):
    """Axes placed in panel-a millimetre coordinates."""
    ax = fig.add_axes([x0 / W, (1 - TOPF) + y0 / H, w / W, h / H])
    ax.set_xticks([]); ax.set_yticks([])
    return ax


# ---------------- a: timeline strip ----------------
letter(A, 1, HA - 0.5, "a", data=True)
ty = HA - 3.2
steps = [(16, "Coverage audit\n(no expression read)"), (46, "Protocol frozen\n(SHA-256 hashed)"),
         (76, "Main analysis\nrun once"), (106, "Post hoc checks\n(A4-A6, labelled)")]
A.plot([16, 76], [ty, ty], color=INK, lw=0.6)
A.plot([76, 106], [ty, ty], color=INK, lw=0.6, ls=(0, (2, 1.5)))
for i, (x, s) in enumerate(steps):
    A.add_patch(Circle((x, ty), 0.9, fc=INK if i < 3 else "white", ec=INK, lw=0.6, zorder=3))
    A.text(x, ty - 1.6, s, fontsize=5.6, ha="center", va="top", color=INK, linespacing=1.15)

# ---------------- a: pictorial pipeline ----------------
y1, y2 = 27.5, 12.5   # single-cell lane, bulk lane (centre lines)
shades = ["#D9D9D9", "#BDBDBD", "#9E9E9E", "#7A7A7A", "#555555"]
for yl in (y1, y2):
    for i, cc in enumerate(shades):
        person(4 + i * 3.3, yl - 2.6, 1.15, cc)
A.annotate("", xy=(18.5, y2 - 4.4), xytext=(2.5, y2 - 4.4),
           arrowprops=dict(arrowstyle="-|>", lw=0.5, color=GREY, mutation_scale=4))
A.text(10.5, y2 - 5.2, "donor age", fontsize=5.3, ha="center", va="top", color=GREY)
A.text(1, y1 + 4.0, "Single-cell (cellNexus): 31 datasets", fontsize=6, ha="left", color=INK, fontweight="bold")
A.text(1, y2 + 4.0, "Bulk: GTEx v10", fontsize=6, ha="left", color=INK, fontweight="bold")
arrow(20, y1, 24.5, y1); arrow(20, y2, 24.5, y2)
ctype = [BLUE, GREEN, OCHRE, "#A35C9E"]
for k in range(26):
    A.add_patch(Circle((29.5 + rng.normal(0, 2.2), y1 + rng.normal(0, 1.5)), 0.7, fc=ctype[k % 4], ec="white",
                       lw=0.3))
A.text(29.5, y1 - 4.6, "cells grouped\nby cell type", fontsize=5.3, ha="center", va="top", color=GREY)
A.add_patch(Ellipse((29.5, y2), 8, 5, fc="#E9D3D8", ec="#B98A95", lw=0.5))
for k in range(9):
    A.add_patch(Circle((27 + rng.uniform(0, 5), y2 - 1.5 + rng.uniform(0, 3)), 0.35, fc="#B98A95", ec="none"))
A.text(29.5, y2 - 3.6, "one sample per\ndonor and tissue", fontsize=5.3, ha="center", va="top", color=GREY)
arrow(35.5, y1, 41.5, 22); arrow(35.5, y2, 41.5, 17)
mx, my, nc, nr, cs = 44, 10.5, 7, 9, 1.45
vals = rng.normal(0, 1, (nr, nc))
for r in range(nr):
    for cc in range(nc):
        v = np.clip((vals[r, cc] + 2.5) / 5, 0, 1)
        A.add_patch(Rectangle((mx + cc * cs, my + r * cs), cs, cs, fc=plt.cm.Blues(0.15 + 0.6 * v), ec="white",
                              lw=0.3))
for cc in range(nc):
    A.add_patch(Rectangle((mx + cc * cs, my + nr * cs + 0.4), cs, 0.9, fc=plt.cm.Greys(0.15 + 0.11 * cc),
                          ec="white", lw=0.3))
A.text(mx + nc * cs / 2, my + nr * cs + 1.8, "donors", fontsize=5.3, ha="center", va="bottom", color=GREY)
A.text(mx - 0.8, my + nr * cs / 2, "genes", fontsize=5.3, ha="right", va="center", rotation=90, color=GREY)
A.text(mx + nc * cs / 2, my - 1.0, "summed counts\n(pseudobulk)", fontsize=5.3, ha="center", va="top", color=GREY)
arrow(56.5, 17, 61.5, 17)

m1 = mini(65, 10, 21, 14)
ag = rng.uniform(20, 90, 40); ex = 6 - 0.025 * ag + rng.normal(0, 0.35, 40)
m1.scatter(ag, ex, s=3, color=GREY, lw=0); m1.plot([20, 90], [5.5, 3.75], color=INK, lw=0.8)
m1.set_xlabel("donor age", fontsize=5.3, labelpad=1); m1.set_ylabel("expression", fontsize=5.3, labelpad=1)
m1.set_title("one gene", fontsize=5.3, pad=2, color=GREY)
m1.text(2, 2, "", transform=m1.transAxes, fontsize=5.3, ha="right", va="top", color=GREY)
m1.text(0.05, 0.08, "slope = \u03b2", transform=m1.transAxes, fontsize=5.6, color=INK)
arrow(88.5, 17, 93.5, 17)

m2 = mini(98, 10, 24, 14)
L = rng.uniform(2.5, 5.5, 260); B = -0.25 * (L - 4) + rng.normal(0, 0.45, 260)
m2.scatter(L, B, s=1.6, color=BLUE, lw=0, alpha=0.55)
m2.plot([2.5, 5.5], [0.375, -0.375], color=INK, lw=0.8)
m2.axhline(0, color=GREY, lw=0.4, ls=(0, (2, 1.5)))
m2.set_xlabel("intron length (log10)", fontsize=5.3, labelpad=1)
m2.set_ylabel("\u03b2, all genes", fontsize=5.3, labelpad=1)
m2.set_title(r"Spearman $\rho$; $\rho$ < 0: long genes fall", fontsize=5.3, pad=2, color=INK)

# ---------------- b-e: real data ----------------
gs = fig.add_gridspec(1, 4, left=0.095, right=0.90, bottom=0.09, top=0.445, wspace=0.62,
                      width_ratios=[1.05, 1.15, 1.05, 1.0])
b = fig.add_subplot(gs[0])
S2["grp"] = np.where(S2.tissue == "blood", 1, 0)
for p, cc, off in [("10x3", OCHRE, -0.12), ("10x5", BLUE, 0.12)]:
    s = S2[S2.platform == p]
    b.scatter(s.grp + off + rng.uniform(-0.08, 0.08, len(s)), s.n_units, s=6, color=cc, lw=0.3, ec="white",
              zorder=3)
b.set_yscale("log"); b.set_ylim(18, 1500); b.set_xlim(-0.5, 1.5)
b.set_xticks([0, 1])
b.set_xticklabels([f"Other\ntissues ({(S2.grp == 0).sum()})", f"Blood\n({(S2.grp == 1).sum()})"])
b.set_yticks([25, 100, 1000]); b.set_yticklabels(["25", "100", "1,000"]); b.minorticks_off()
b.set_ylabel("Donors per stratum")
b.text(0.03, 1.0, "10x 3'", color=OCHRE, transform=b.transAxes, fontsize=5.6, va="top", fontweight="bold")
b.text(0.03, 0.91, "10x 5'", color=BLUE, transform=b.transAxes, fontsize=5.6, va="top", fontweight="bold")
b.set_title("66 single-cell strata", fontsize=6, pad=4)
letter(b, -0.55, 1.16, "b")

c = fig.add_subplot(gs[1])
G = S3.sort_values("n", ascending=False).reset_index(drop=True)
isb = G.brain.astype(bool).values
c.bar(np.arange(len(G)), G.n, width=0.8, color=np.where(isb, BLUE, LG), lw=0)
c.set_xlim(-1, len(G)); c.set_xticks([]); c.set_ylabel("Donors per tissue"); c.set_xlabel("Tissues, sorted")
c.text(0.98, 0.99, f"brain regions ({isb.sum()})", color=BLUE, transform=c.transAxes, ha="right", va="top",
       fontsize=5.6, fontweight="bold")
c.text(0.98, 0.90, f"body tissues ({(~isb).sum()})", color=GREY, transform=c.transAxes, ha="right", va="top",
       fontsize=5.6, fontweight="bold")
c.set_title("47 GTEx tissues", fontsize=6, pad=4)
letter(c, -0.42, 1.16, "c")

d = fig.add_subplot(gs[2])
key = "blood | cd8 naive | 10x3"
i = int(JP.index[JP.stratum == key][0])
nul, obs = NULLS[f"s{i}"], float(JP.rho[i])
d.hist(nul, bins=45, color=LG, lw=0)
row = S2[S2.stratum == key].iloc[0]
top = d.get_ylim()[1]; yb = top * 1.08
d.axvline(obs, color=VERM, lw=0.9, ymax=1 / 1.2)
d.plot([row.N0_lo, row.N0_hi], [yb, yb], color=VERM, lw=1.0, solid_capstyle="butt")
d.scatter(obs, yb, s=7, color=VERM, zorder=3)
d.set_ylim(0, top * 1.2)
d.text(row.N0_hi + 0.02, yb, "observed\n(95% CI)", color=VERM, fontsize=5.3, ha="left", va="center")
d.text(0.98, 0.55, "null: age\npermuted within\ndataset and sex", color=GREY, fontsize=5.3, ha="right", va="top",
       transform=d.transAxes)
d.set_xlabel(r"$\rho$"); d.set_ylabel("Permutations"); d.set_yticks([])
d.set_title("CD8 naive T, blood, 10x 3'", fontsize=6, pad=4)
letter(d, -0.25, 1.16, "d")

e = fig.add_subplot(gs[3])
e.axvspan(-0.05, 0.05, color="#F3F3F3", lw=0)
exs = [("Decline", -0.22, -0.32, -0.12, VERM), ("Reverse", 0.22, 0.12, 0.32, BLUE),
       ("Absent", 0.005, -0.035, 0.04, GREEN), ("Inconclusive", -0.06, -0.19, 0.08, GREY)]
for k, (lab, m, lo, hi, col) in enumerate(exs):
    yy = 3 - k
    e.plot([lo, hi], [yy, yy], color=col, lw=1.0); e.scatter(m, yy, s=7, color=col, zorder=3)
    e.text(0.37, yy, lab, color=col, fontsize=5.6, va="center", ha="left", fontweight="bold", clip_on=False)
e.axvline(0, color=INK, lw=0.4)
e.set_xlim(-0.36, 0.36); e.set_ylim(-0.7, 3.7); e.set_yticks([]); e.spines["left"].set_visible(False)
e.set_xticks([-0.3, 0, 0.3]); e.set_xticklabels(["\u22120.3", "0", "0.3"])
e.set_xlabel(r"$\rho$ and 95% interval")
e.set_title("Pre-registered classes", fontsize=6, pad=4)
letter(e, -0.08, 1.16, "e")

out = ROOT / "figures/fig0_design"
fig.savefig(f"{out}.pdf"); fig.savefig(f"{out}.png", dpi=300)
print("saved", out)
