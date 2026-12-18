"""Study design schematic (paper Fig. 1). Drawn at the sn-jnl text width (131 mm). No data plotted."""
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Ellipse

ROOT = Path(__file__).resolve().parents[2]
plt.rcParams.update({"font.family": "Arial", "font.size": 6, "pdf.fonttype": 42})
MM = 1 / 25.4
W, H = 131, 87
BLUE, VERM, GREEN, INK, GREY = "#3B6FB6", "#D1603D", "#3A9E7E", "#2B2B2B", "#8C8C8C"
TINT = {"blue": "#E8EFF8", "grey": "#F2F2F2", "green": "#E7F3EE", "verm": "#FAEBE5"}

fig = plt.figure(figsize=(W * MM, H * MM))
ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, W); ax.set_ylim(0, H); ax.axis("off")


def box(x, y, w, h, title, lines, fc="grey", ec=GREY, tsize=6.5):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=1.2", fc=TINT[fc], ec=ec, lw=0.6))
    ax.text(x + 1.8, y + h - 1.9, title, ha="left", va="top", fontsize=tsize, fontweight="bold", color=INK)
    if lines:
        ax.text(x + 1.8, y + h - 5.4, "\n".join(lines), ha="left", va="top", fontsize=6, color=INK, linespacing=1.35)


def arrow(x0, y0, x1, y1, c=GREY):
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>", mutation_scale=6, lw=0.7, color=c,
                                 shrinkA=0, shrinkB=0))


def letter(x, y, s):
    ax.text(x, y, s, fontsize=8, fontweight="bold", ha="left", va="top", color=INK)


# a: timeline ---------------------------------------------------------------------------------------------------
letter(0.5, H - 0.5, "a")
steps = [("Blinded coverage audit", "metadata only, no expression"), ("Protocol frozen", "SHA-256 hashes"),
         ("Single run", "real donor ages"), ("Post hoc checks", "amendments A4\u2013A6, labelled")]
x, wbox, gap, yt = 5, 28.5, 3.5, H - 13
for i, (t, s) in enumerate(steps):
    fc, ec = ("verm", VERM) if i == 3 else ("grey", GREY)
    ax.add_patch(FancyBboxPatch((x, yt), wbox, 10, boxstyle="round,pad=0,rounding_size=1.2", fc=TINT[fc], ec=ec, lw=0.6))
    ax.text(x + wbox / 2, yt + 6.6, t, ha="center", va="center", fontsize=6.5, fontweight="bold", color=INK)
    ax.text(x + wbox / 2, yt + 3.0, s, ha="center", va="center", fontsize=6, color=INK)
    if i < 3:
        arrow(x + wbox + 0.4, yt + 5, x + wbox + gap - 0.4, yt + 5)
    x += wbox + gap

# b: data -------------------------------------------------------------------------------------------------------
yb = 21
letter(0.5, H - 16.5, "b")
ax.text(5, H - 17.5, "Data", fontsize=7, fontweight="bold", va="top", color=INK)
box(5, yb + 22, 38, 23, "Single-cell pseudobulk", ["cellNexus, 10x 3\u2032 and 10x 5\u2032", "adult, normal tissue",
    "one unit per donor, dataset,", "tissue and cell type", "66 strata with \u2265 25 donors"], fc="blue", ec=BLUE)
box(5, yb + 4, 38, 15, "Bulk RNA-seq", ["GTEx v10, 47 tissues", "83 to 756 donors per tissue",
    "one sample per donor and tissue"], fc="grey", ec=GREY)

# c: statistic --------------------------------------------------------------------------------------------------
letter(46, H - 16.5, "c")
ax.text(50.5, H - 17.5, "Statistic per stratum or tissue", fontsize=7, fontweight="bold", va="top", color=INK)
box(50.5, yb + 29, 38, 16, "Per-gene model", ["log2 CPM ~ age + sex + library", "size + chemistry + dataset",
    "\u2192 age coefficient \u03b2 per gene"], fc="grey")
arrow(25 + 18, yb + 33.5, 50.3, yb + 37)
arrow(43.2, yb + 11.5, 50.3, yb + 33)
# schematic scatter (no data)
sx, sy, sw, sh = 55, yb + 2.5, 29, 21
ax.plot([sx, sx + sw], [sy, sy], color=INK, lw=0.6); ax.plot([sx, sx], [sy, sy + sh], color=INK, lw=0.6)
ax.add_patch(Ellipse((sx + sw / 2, sy + sh / 2), sw * 0.95, sh * 0.32, angle=-24, fc=TINT["blue"], ec=BLUE, lw=0.5))
ax.plot([sx + 2.5, sx + sw - 2.5], [sy + sh * 0.78, sy + sh * 0.22], color=BLUE, lw=0.9)
ax.text(sx + sw / 2, sy - 1.6, "log10 intron length", ha="center", va="top", fontsize=6, color=INK)
ax.text(sx - 1.6, sy + sh / 2, "age coefficient \u03b2", ha="right", va="center", rotation=90, fontsize=6, color=INK)
ax.text(sx + sw, sy + sh, "\u03c1 < 0: long genes\nfall with age", ha="right", va="top", fontsize=6, color=BLUE)
ax.text(sx + sw / 2, sy + sh + 3.2, "\u03c1 = Spearman correlation across genes", ha="center", va="center", fontsize=6,
        color=INK)
arrow(69.5, yb + 28.8, 69.5, sy + sh + 5.0)

# d: inference --------------------------------------------------------------------------------------------------
letter(91.5, H - 16.5, "d")
ax.text(96, H - 17.5, "Inference (donor is the unit)", fontsize=7, fontweight="bold", va="top", color=INK)
box(96, yb + 33, 32, 12, "Donor-cluster bootstrap", ["95% interval for \u03c1"], fc="grey")
box(96, yb + 19, 32, 12, "Donor-age permutation", ["P value; BH false discovery"], fc="green", ec=GREEN)
box(96, yb - 2.5, 32, 19.5, "Pre-registered classes", ["Decline: \u03c1 < 0, interval < 0,", "    and q < 0.05",
    "Reverse: the mirror", "Absent: interval in \u00b10.05", "Inconclusive: otherwise"], fc="grey", tsize=6.5)
arrow(88.9, yb + 37, 95.8, yb + 39)
arrow(88.9, yb + 34, 95.8, yb + 25)
arrow(112, yb + 18.8, 112, yb + 17.2)

# e: controls ---------------------------------------------------------------------------------------------------
letter(0.5, 18.5, "e")
ax.text(5, 17.5, "Controls and explanations tested", fontsize=7, fontweight="bold", va="top", color=INK)
ctrl = [("Chemistry", ["10x 3\u2032 vs 10x 5\u2032", "age window, thinning"]),
        ("Normalisation", ["five schemes (N0\u2013N4)", "closure test"]),
        ("Mechanism", ["intron vs mature vs", "3\u2032 UTR length"]),
        ("Bulk covariates", ["quality, death type,", "composition (W1\u2013W5)"]),
        ("Positive controls", ["sex genes, CDKN2A,", "degradation detector"])]
x, wc, gc = 5, 23.2, 2.0
for t, l in ctrl:
    box(x, 1, wc, 12.5, t, l, fc="grey")
    x += wc + gc

for ext in ("pdf", "png"):
    fig.savefig(ROOT / f"figures/fig0_design.{ext}", dpi=600 if ext == "png" else None)
print("saved", W, "x", H, "mm")
