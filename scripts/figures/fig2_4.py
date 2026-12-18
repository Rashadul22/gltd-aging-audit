"""FINAL Figures 2-4, same style as Figure 1 (design A). Data from results files only."""
from pathlib import Path
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[2]; R = ROOT / "results"; OUT = ROOT / "figures"
BLUE, VERM, GREEN, OCHRE, INK, GREY, LG = "#3B6FB6", "#D1603D", "#3A9E7E", "#C99A2E", "#2B2B2B", "#8C8C8C", "#D9D9D9"
plt.rcParams.update({"font.family": "Arial", "font.size": 6, "axes.linewidth": 0.5, "xtick.major.width": 0.5,
                     "ytick.major.width": 0.5, "xtick.major.size": 2, "ytick.major.size": 2, "axes.spines.top": False,
                     "axes.spines.right": False, "pdf.fonttype": 42, "legend.frameon": False})
MM = 1 / 25.4
W = 131  # sn-jnl sn-nature text width (mm), measured from the compiled log
CLS = {"DECLINE": VERM, "REVERSE": BLUE, "INCONCLUSIVE": GREY, "ABSENT": GREEN}
P = pd.read_csv(R / "p3_sc_primary_strata.csv")


SHORT = {"dorsolateral prefrontal cortex": "DLPFC", "middle temporal gyrus": "MTG", "peripheral region of retina": "retina",
         "respiratory airway": "airway", "lung parenchyma": "lung parenchyma", "cortex of kidney": "kidney cortex"}


def sh(t):
    return SHORT.get(t, t)


def letter(ax, s, x=-0.12, y=1.03):
    ax.text(x, y, s, transform=ax.transAxes, fontsize=8, fontweight="bold", va="bottom")


def fig2():
    d = P.copy()
    d["grp"] = d.tissue.map(sh) + " (" + d.platform.str.replace("10x3", "10x 3'").str.replace("10x5", "10x 5'") + ")"
    order = d.groupby("grp").N0_rho.median().sort_values().index
    rows, y, yt, ylab, gl = [], 0.0, [], [], []
    for g in order:
        sub = d[d.grp == g].sort_values("N0_rho", ascending=False)
        gl.append((y, g))
        for _, r in sub.iterrows():
            rows.append((y, r)); yt.append(y); ylab.append(r.label); y -= 1
        y -= 1.4
    fig = plt.figure(figsize=(W * MM, 165 * MM))
    ax = fig.add_axes([0.25, 0.06, 0.40, 0.90])
    for yi, r in rows:
        c = CLS[r.N0_class]
        ax.plot([r.N0_lo, r.N0_hi], [yi, yi], color=c if r.N0_class != "INCONCLUSIVE" else LG, lw=0.9)
        ax.scatter(r.N0_rho, yi, s=7, color=c, zorder=3, lw=0)
    ax.axvline(0, color=INK, lw=0.4); ax.set_yticks(yt); ax.set_yticklabels(ylab, fontsize=5.5)
    ax.set_ylim(y + 1, 1.5); ax.set_xlim(-0.65, 0.65); ax.set_xlabel("ρ (age effect vs intron length), 95% donor bootstrap CI")
    for yg, g in gl:
        ax.text(-0.02, yg + 0.6, g, transform=ax.get_yaxis_transform(), fontsize=5.5, fontweight="bold", ha="right")
    for k, (n, c) in enumerate(CLS.items()):
        if n != "ABSENT":
            ax.scatter([], [], color=c, s=10, label=f"{n.capitalize()} ({int((P.N0_class == n).sum())})")
    ax.legend(loc="lower left", fontsize=5.5, handletextpad=0.2)
    letter(ax, "a", -0.55, 1.0)
    # b: tissue medians
    T = pd.read_csv(R / "p3_sc_tissue_medians.csv").sort_values("median_rho")
    bx = fig.add_axes([0.82, 0.55, 0.16, 0.41])
    yy = np.arange(len(T))
    bx.errorbar(T.median_rho, yy, xerr=[T.median_rho - T.lo, T.hi - T.median_rho], fmt="o", ms=2.5, color=INK,
                elinewidth=0.7, capsize=0)
    bx.axvline(0, color=INK, lw=0.4); bx.set_yticks(yy)
    bx.set_yticklabels([f"{sh(t)} ({p.replace('10x3', '3').replace('10x5', '5')}')" for t, p in zip(T.tissue, T.platform)], fontsize=5.5)
    bx.set_xlabel("Median ρ\n(joint bootstrap)"); letter(bx, "b", -0.9, 1.0)
    # c: bootstrap vs permutation
    cx = fig.add_axes([0.83, 0.08, 0.16, 0.30])
    vals = [int(((P.N0_lo > 0) | (P.N0_hi < 0)).sum()), int((P.N0_p < 0.05).sum()), int((P.N0_q < 0.05).sum())]
    cx.barh([2, 1, 0], vals, color=[LG, GREY, INK], height=0.6)
    for v, yv in zip(vals, [2, 1, 0]):
        cx.text(v + 0.8, yv, str(v), va="center", fontsize=5.5)
    cx.set_yticks([2, 1, 0]); cx.set_yticklabels(["Bootstrap CI\nexcludes 0", "Permutation\nP < 0.05", "BH q < 0.05"], fontsize=5.5)
    cx.set_xlabel(f"Strata (of {len(P)})"); cx.set_xlim(0, 32); letter(cx, "c", -0.75, 1.03)
    fig.savefig(OUT / "fig2.pdf"); fig.savefig(OUT / "fig2.png", dpi=300); plt.close(fig)


def fig3():
    M = pd.read_csv(R / "p3_module1_platform.csv").sort_values("delta")
    y = np.arange(len(M))
    fig, (a, b) = plt.subplots(1, 2, figsize=(W * MM, 70 * MM), gridspec_kw={"wspace": 0.08}, sharey=True)
    fig.subplots_adjust(left=0.17, right=0.98, top=0.84, bottom=0.17)
    for yi, (_, r) in zip(y, M.iterrows()):
        a.plot([r.rho_10x3, r.rho_10x5], [yi, yi], color=LG, lw=1)
    a.scatter(M.rho_10x3, y, s=10, color=OCHRE, label="10x 3'", zorder=3)
    a.scatter(M.rho_10x5, y, s=10, color=BLUE, label="10x 5'", zorder=3)
    a.axvline(0, color=INK, lw=0.4); a.set_yticks(y); a.set_yticklabels(M.label)
    a.set_xlabel("ρ (age effect vs intron length)"); a.legend(loc="lower left", bbox_to_anchor=(0, 1.0), ncol=2, fontsize=5.5); letter(a, "a", -0.3, 1.1)
    off = {"": (0, INK, "All donors"), "S3_": (-0.25, GREY, "Common age (S3)"), "S4_": (0.25, OCHRE, "Depth (S4)")}
    for pre, (dy, c, lab) in off.items():
        b.errorbar(M[f"{pre}delta"], y + dy, xerr=[M[f"{pre}delta"] - M[f"{pre}lo"], M[f"{pre}hi"] - M[f"{pre}delta"]],
                   fmt="o", ms=2, color=c, elinewidth=0.6, capsize=0, label=lab)
    b.axvline(0, color=INK, lw=0.4); b.set_xlabel("Δρ (10x 5' − 10x 3'), 95% donor bootstrap CI")
    b.legend(loc="lower left", bbox_to_anchor=(0.0, 1.0), ncol=3, fontsize=5.5, handletextpad=0.2, columnspacing=0.8); letter(b, "b", -0.05, 1.1)
    fig.savefig(OUT / "fig3.pdf"); fig.savefig(OUT / "fig3.png", dpi=300); plt.close(fig)


def fig4():
    G = pd.read_parquet(R / "p3_gtex/results.parquet")
    fig = plt.figure(figsize=(W * MM, 110 * MM))
    gs = fig.add_gridspec(2, 3, wspace=0.45, hspace=0.6, left=0.1, right=0.98, top=0.93, bottom=0.1)
    # a: null calibration
    a = fig.add_subplot(gs[0, 0])
    bins = np.linspace(-0.5, 0.5, 26)
    a.hist(P.NC_rho, bins=bins, color=LG, label="Permuted age (one draw)")
    a.hist(P.N0_rho, bins=bins, histtype="step", color=INK, lw=0.8, label="Real age")
    a.set_xlabel("ρ per stratum"); a.set_ylabel("Strata"); a.legend(fontsize=5.5, loc="upper left"); letter(a, "a", -0.3)
    # b: P3 degradation detector
    b = fig.add_subplot(gs[0, 1])
    for k, (t, lab, c) in enumerate([("SMRIN", "RIN", BLUE), ("SMTSISCH", "Ischaemic\ntime", GREY), ("SM3PBMN", "3' bias", VERM)]):
        v = G[f"P3_{t}_rhoL"].values; sig = ((G[f"P3_{t}_L_lo"] > 0) | (G[f"P3_{t}_L_hi"] < 0)).values
        x = k + np.random.default_rng(k).uniform(-0.18, 0.18, len(v))
        b.scatter(x[sig], v[sig], s=4, color=c, lw=0); b.scatter(x[~sig], v[~sig], s=4, facecolor="white", edgecolor=c, lw=0.4)
        b.plot([k - 0.28, k + 0.28], [np.median(v)] * 2, color=INK, lw=1)
    b.axhline(0, color=INK, lw=0.4); b.set_xticks(range(3)); b.set_xticklabels(["RIN", "Ischaemic\ntime", "3' bias"])
    b.set_ylabel("ρ (covariate effect vs length)"); letter(b, "b", -0.3)
    # c: CDKN2A
    c = fig.add_subplot(gs[0, 2]); g2 = G.dropna(subset=["CDKN2A_beta"]).sort_values("CDKN2A_beta")
    yy = np.arange(len(g2)); pos = (g2.CDKN2A_lo > 0).values
    c.errorbar(g2.CDKN2A_beta, yy, xerr=[g2.CDKN2A_beta - g2.CDKN2A_lo, g2.CDKN2A_hi - g2.CDKN2A_beta], fmt="none",
               ecolor=LG, elinewidth=0.6)
    c.scatter(g2.CDKN2A_beta, yy, s=4, color=np.where(pos, GREEN, GREY), zorder=3)
    c.axvline(0, color=INK, lw=0.4); c.set_yticks([]); c.set_xlabel("CDKN2A age coefficient\n(log2 per decade, W3)")
    c.set_ylabel(f"GTEx tissues ({len(g2)})"); letter(c, "c", -0.2)
    # d: closure for the two DECLINE strata ; e: mechanism coefficients
    dec = P[P.N0_class == "DECLINE"]
    d = fig.add_subplot(gs[1, 0:2])
    norms = ["N0", "N1", "N2", "N3", "N4"]; xs = []
    for i, (_, r) in enumerate(dec.iterrows()):
        for j, n in enumerate(norms):
            x0 = i * 6.5 + j
            for q, col, dx in (("short", BLUE, -0.15), ("long", VERM, 0.15)):
                m, lo, hi = r[f"{n}_{q}_mean"], r[f"{n}_{q}_lo"], r[f"{n}_{q}_hi"]
                d.plot([x0 + dx] * 2, [lo, hi], color=col, lw=0.8); d.scatter(x0 + dx, m, s=6, color=col, zorder=3)
            xs.append((x0, n))
        d.text(i * 6.5 + 2, 1.02, r.stratum.replace("blood | ", "").replace(" | 10x3", " (10x 3')"),
               transform=d.get_xaxis_transform(), ha="center", fontsize=6)
    d.axhline(0, color=INK, lw=0.4); d.set_xticks([x for x, _ in xs]); d.set_xticklabels([n for _, n in xs])
    d.set_ylabel("Mean age β per\nintron quintile")
    d.scatter([], [], color=BLUE, s=8, label="Shortest quintile"); d.scatter([], [], color=VERM, s=8, label="Longest quintile")
    d.legend(fontsize=5.5, loc="upper right", ncol=2); letter(d, "d", -0.08)
    e = fig.add_subplot(gs[1, 2])
    feats = [("intron", "Intron"), ("mature", "Mature"), ("utr3", "3' UTR"), ("gc", "GC"), ("expr", "Expression")]
    for i, (_, r) in enumerate(dec.iterrows()):
        col = [VERM, OCHRE][i]
        for k, (f, _) in enumerate(feats):
            yv = k + (0.15 if i else -0.15)
            e.plot([r[f"M3_{f}_lo"], r[f"M3_{f}_hi"]], [yv, yv], color=col, lw=0.8); e.scatter(r[f"M3_{f}"], yv, s=6, color=col, zorder=3)
        e.scatter([], [], color=col, s=8, label=r.label)
    e.axvline(0, color=INK, lw=0.4); e.set_yticks(range(len(feats))); e.set_yticklabels([l for _, l in feats]); e.invert_yaxis()
    e.set_xlabel("Standardised coefficient on age β"); e.legend(fontsize=5.5, loc="lower left"); letter(e, "e", -0.35)
    fig.savefig(OUT / "fig4.pdf"); fig.savefig(OUT / "fig4.png", dpi=300); plt.close(fig)


fig2(); fig3(); fig4(); print("figs 2-4 ok")
