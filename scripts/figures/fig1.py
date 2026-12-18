"""FINAL Figure 1 (design A chosen by user 2026-12-18) (GTEx brain vs body, W1/W3/W4, against the post hoc permutation null). 180 mm wide."""
from pathlib import Path
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[2]; PH = ROOT / "results/posthoc"; OUT = ROOT / "figures"; OUT.mkdir(exist_ok=True)
BLUE, VERM, INK, GREY, LG = "#3B6FB6", "#D1603D", "#2B2B2B", "#8C8C8C", "#D9D9D9"
plt.rcParams.update({"font.family": "Arial", "font.size": 6, "axes.linewidth": 0.5, "xtick.major.width": 0.5,
                     "ytick.major.width": 0.5, "xtick.major.size": 2, "ytick.major.size": 2, "axes.spines.top": False,
                     "axes.spines.right": False, "pdf.fonttype": 42, "legend.frameon": False})
MM = 1 / 25.4
W = 131  # sn-jnl sn-nature text width (mm), measured from the compiled log
H = pd.read_csv(PH / "p4_gtex_perm.csv")
STEPS = [("W1", "Age only"), ("W3", "+ quality and death type"), ("W4", "+ cell composition")]


def fn(nm, st, t):
    return PH / f"null_{nm}_{st}_{t.replace(' ', '_').replace('/', '_')}.npy"


def null_q(st, t):
    f = fn("A", st, t)
    return np.quantile(np.load(f), [0.025, 0.975]) if f.exists() else (np.nan, np.nan)


def contrast(st):
    sub = H[H[f"{st}_rho"].notna()]
    nb = np.vstack([np.load(fn("A", st, t)) for t in sub[sub.brain].tissue])
    no = np.vstack([np.load(fn("A", st, t)) for t in sub[~sub.brain].tissue])
    obs = sub[sub.brain][f"{st}_rho"].median() - sub[~sub.brain][f"{st}_rho"].median()
    return obs, np.median(nb, 0) - np.median(no, 0)


A6 = ROOT / "results/posthoc_a6"
B17 = set(H[~H.brain & H.W4_rho.notna()].tissue)  # body tissues with composition scores
W5 = pd.read_csv(A6 / "p6_w5_perm.csv").set_index("tissue").W5_rho


def contrast17(st):
    """Brain minus the fixed 17 body tissues; null A. W5 nulls from amendment A6."""
    d = PH if st != "W5" else A6
    f = lambda t: d / f"null_A_{st}_{t.replace(' ', '_').replace('/', '_')}.npy"
    br, bo = list(H[H.brain].tissue), sorted(B17)
    val = (lambda t: H.set_index("tissue").loc[t, f"{st}_rho"]) if st != "W5" else (lambda t: W5[t])
    obs = np.median([val(t) for t in br]) - np.median([val(t) for t in bo])
    nd = np.median(np.vstack([np.load(f(t)) for t in br]), 0) - np.median(np.vstack([np.load(f(t)) for t in bo]), 0)
    return obs, nd


def short(t):
    return (t.replace("Brain - ", "").replace(" (basal ganglia)", "").replace("Anterior cingulate cortex (BA24)", "ACC (BA24)")
            .replace("Spinal cord (cervical c-1)", "Spinal cord").replace("Frontal Cortex (BA9)", "Frontal cortex BA9")
            .replace("Cerebellar Hemisphere", "Cerebellar hemisphere").replace("Esophagus - Gastroesophageal Junction", "Oesophagus - GE junction")
            .replace("Esophagus", "Oesophagus").replace("Skin - Not Sun Exposed (Suprapubic)", "Skin - not sun exposed")
            .replace("Skin - Sun Exposed (Lower leg)", "Skin - sun exposed").replace("Small Intestine - Terminal Ileum", "Small intestine - ileum")
            .replace("Adipose - Visceral (Omentum)", "Adipose - visceral"))


def sample_a():
    order = pd.concat([H[H.brain].sort_values("W1_rho"), H[~H.brain].sort_values("W1_rho")])
    y = np.arange(len(order))[::-1].astype(float); y[:13] += 1.2  # gap between brain and body
    fig = plt.figure(figsize=(W * MM, 150 * MM))
    gs = fig.add_gridspec(1, 4, width_ratios=[1, 1, 1, 1.15], wspace=0.45, left=0.2, right=0.99, top=0.93, bottom=0.07)
    for j, (st, lab) in enumerate(STEPS):
        ax = fig.add_subplot(gs[0, j])
        for yi, (_, r) in zip(y, order.iterrows()):
            lo, hi = null_q(st, r.tissue)
            if np.isfinite(lo):
                ax.plot([lo, hi], [yi, yi], color=LG, lw=2.2, solid_capstyle="butt", zorder=1)
            v = r[f"{st}_rho"]
            if np.isfinite(v):
                c = BLUE if r.brain else GREY
                ax.scatter(v, yi, s=9, color=c if r[f"{st}_pA"] < 0.05 else "white", edgecolor=c, lw=0.6, zorder=3)
        ax.axvline(0, color=INK, lw=0.4)
        ax.set_xlim(-0.5, 0.5); ax.set_ylim(-1, y.max() + 1); ax.set_xticks([-0.4, 0, 0.4])
        ax.set_title(lab, fontsize=6, loc="left")
        if j == 1:
            ax.set_xlabel("ρ (age effect vs intron length)")
        if j == 0:
            ax.set_yticks(y); ax.set_yticklabels([short(t) for t in order.tissue], fontsize=5.5)
            for tl, b in zip(ax.get_yticklabels(), order.brain):
                tl.set_color(BLUE if b else INK)
        else:
            ax.set_yticks([]); ax.spines["left"].set_visible(False)
        ax.text(-0.02 if j else -0.5, 1.06, "abc"[j], transform=ax.transAxes, fontsize=8, fontweight="bold", va="bottom")
    ax = fig.add_subplot(gs[0, 3])
    S4 = [("W1", "Age only"), ("W3", "+ quality"), ("W4", "+ composition"), ("W5", "+ read metrics")]
    for k, (st, lab) in enumerate(S4):
        obs, nd = contrast17(st); yy = 3 - k
        ax.plot(np.quantile(nd, [0.025, 0.975]), [yy, yy], color=LG, lw=5, solid_capstyle="butt")
        ax.scatter(obs, yy, s=18, color=VERM, zorder=3)
        p = (1 + (np.abs(nd) >= abs(obs)).sum()) / (len(nd) + 1)
        ax.text(-0.34, yy + 0.3, f"{obs:.2f}, P = {p:.3f}".replace("-", "\u2212"), ha="left", fontsize=5.5)
    ax.axvline(0, color=INK, lw=0.4); ax.set_yticks([3, 2, 1, 0]); ax.set_yticklabels([l for _, l in S4], fontsize=5.5)
    ax.set_ylim(-0.7, 3.7); ax.set_xlim(-0.35, 0.3); ax.set_xticks([-0.2, 0, 0.2]); ax.set_xlabel("Brain − body median ρ")
    ax.text(-0.05, 1.04, "d", transform=ax.transAxes, fontsize=8, fontweight="bold", va="bottom")
    ax.set_box_aspect(1.2)
    fig.text(0.02, 0.005, "Grey bars: 95% range of ρ under 1,000 donor-age permutations (post hoc). Filled: permutation P < 0.05 (unadjusted).",
             fontsize=5.5, color=GREY)
    fig.savefig(OUT / "fig1.pdf"); fig.savefig(OUT / "fig1.png", dpi=300); plt.close(fig)


def sample_b():
    fig = plt.figure(figsize=(W * MM, 70 * MM))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.3, 1.3, 1], wspace=0.35, left=0.07, right=0.98, top=0.9, bottom=0.16)
    sd = H[["W1_nullA_sd", "W3_nullA_sd", "W4_nullA_sd"]].median().values
    for j, br in enumerate([True, False]):
        ax = fig.add_subplot(gs[0, j]); sub = H[H.brain == br]; c = BLUE if br else GREY
        ax.fill_between([0, 1, 2], -1.96 * sd, 1.96 * sd, color="#F3F3F3", lw=0)
        for _, r in sub.iterrows():
            v = r[["W1_rho", "W3_rho", "W4_rho"]].values.astype(float)
            ax.plot(range(3), v, color=c, lw=0.5, alpha=0.6, marker="o", ms=1.8)
        med = sub[["W1_rho", "W3_rho", "W4_rho"]].median().values
        ax.plot(range(3), med, color=INK, lw=1.4, marker="o", ms=3, zorder=4)
        ax.axhline(0, color=INK, lw=0.4); ax.set_xticks(range(3)); ax.set_xticklabels(["Age only", "+ quality,\ndeath type", "+ composition"])
        ax.set_ylim(-0.42, 0.42); ax.set_ylabel("ρ (age effect vs intron length)")
        ax.set_title(f"{'Brain' if br else 'Body'} ({len(sub)} tissues)", fontsize=6, loc="left", color=c)
        ax.text(-0.18, 1.04, "ab"[j], transform=ax.transAxes, fontsize=8, fontweight="bold")
    ax = fig.add_subplot(gs[0, 2])
    for k, (st, _) in enumerate(STEPS):
        obs, nd = contrast(st)
        parts = ax.violinplot(nd, [k], widths=0.7, showextrema=False)
        for pc in parts["bodies"]:
            pc.set_facecolor(LG); pc.set_alpha(1); pc.set_edgecolor("none")
        ax.scatter(k, obs, s=16, color=VERM, zorder=3)
        p = (1 + (np.abs(nd) >= abs(obs)).sum()) / (len(nd) + 1)
        ax.text(k, obs - 0.06, f"P = {p:.3f}", ha="center", fontsize=5.5)
    ax.axhline(0, color=INK, lw=0.4); ax.set_xticks(range(3)); ax.set_xticklabels(["Age only", "+ quality,\ndeath type", "+ composition"])
    ax.set_ylabel("Brain − body median ρ"); ax.set_ylim(-0.4, 0.3)
    ax.text(-0.3, 1.04, "c", transform=ax.transAxes, fontsize=8, fontweight="bold")
    fig.text(0.07, 0.01, "Shaded band (a, b) and violins (c): donor-age permutation null (post hoc). Black line: median.",
             fontsize=5.5, color=GREY)
    fig.savefig(OUT / "sample_fig1_B.pdf"); fig.savefig(OUT / "sample_fig1_B.png", dpi=300); plt.close(fig)


sample_a(); print("fig1 ok")
