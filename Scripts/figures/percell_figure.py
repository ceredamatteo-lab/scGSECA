"""Supplementary figure: scGSECA with per-cell mixture classes on simulated Lawlor cells (spec 2026-12-20).

    python3 Scripts/figures/percell_figure.py <results.csv> <density.csv> [out_dir]

(a) per-cell expression density, real vs simulated (median over cells, band = 10th-90th percentile);
(b) type I error per method, one value per null case; (c) power by share of switching genes;
(d) share of scGSECA's detected sets reported in the simulated direction, mean over cases with a detection.
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

M = [("scgseca", "scGSECA (per-cell mixture)", "#B2182B"), ("ucell_set", "UCell", "#2166AC"), ("aucell_set", "AUCell", "#6BAED6")]
EQ, SH = "Equal detection", "X: 20% fewer genes detected"


def se(x):
    x = x.dropna()
    return x.std(ddof=1) / np.sqrt(len(x)) if len(x) > 1 else 0.0


def make(results_csv, density_csv, out_dir):
    R = pd.read_csv(results_csv, keep_default_na=False, na_values=["NA", ""])
    D = pd.read_csv(density_csv)
    fig = plt.figure(figsize=(7.2, 5.3))
    g = fig.add_gridspec(2, 2, hspace=0.62, wspace=0.3)
    a, b, d = fig.add_subplot(g[0, 0]), fig.add_subplot(g[0, 1]), fig.add_subplot(g[1, 1])
    gc = g[1, 0].subgridspec(1, 2, wspace=0.1)
    c1 = fig.add_subplot(gc[0]); c2 = fig.add_subplot(gc[1], sharey=c1)

    for src, col, ls in [("real", "black", "-"), ("simulated", "#E08214", "--")]:
        q = D[D.source == src]
        a.fill_between(q.x, q.lo, q.hi, color=col, alpha=0.15, lw=0)
        a.plot(q.x, q["median"], color=col, ls=ls, lw=1.3, label=src + " cells")
    a.set_xlim(0, 14); a.set_ylim(0, None); a.set_xlabel("expression, log2 TPM"); a.set_ylabel("density of genes in a cell")
    a.set_title("Simulated vs real cells", loc="left"); a.legend(loc="upper right")

    for j, (m, _, col) in enumerate(M):
        for k, st in enumerate(["null", "loss_null"]):
            v = R[(R.method == m) & (R.study == st)].fpr.values
            b.boxplot(v, positions=[k + (j - 1) * 0.25], widths=0.2, patch_artist=True, whis=(0, 100),
                      medianprops=dict(color="white", lw=1.2), whiskerprops=dict(color=col), capprops=dict(color=col),
                      boxprops=dict(facecolor=col, edgecolor=col))
    b.axhline(0.05, color="#555555", lw=0.8, ls="--", zorder=0)
    b.text(1.01, 0.05, "α = 0.05", transform=b.get_yaxis_transform(), fontsize=7, va="center")
    b.set_xticks([0, 1]); b.set_xticklabels([EQ, "X: 20% fewer\ngenes detected"]); b.set_xlim(-0.5, 1.5); b.set_ylim(0, 0.12)
    b.set_ylabel("false-positive rate"); b.set_title("False positives (no set altered)", loc="left")

    for ax, st, t in [(c1, "switch", EQ), (c2, "switch_loss", "X: 20% fewer")]:
        for m, _, col in M:
            q = R[(R.study == st) & (R.method == m)].groupby("gamma").power
            ax.errorbar(100 * q.mean().index, q.mean().values, yerr=q.apply(se).values, color=col, marker="o", ms=3.5, lw=1.3, elinewidth=0.8)
        ax.set_title(t, fontsize=7, loc="center", pad=3); ax.set_xticks([10, 25, 50]); ax.set_xlim(4, 56); ax.set_ylim(-0.03, 1.05)
    plt.setp(c2.get_yticklabels(), visible=False)
    c1.set_ylabel("power (FDR ≤ 5%)"); c1.set_xlabel("genes switching component (%)"); c1.xaxis.set_label_coords(1.05, -0.18)
    c1.text(0, 1.17, "Genes switch component in each cell", transform=c1.transAxes, fontsize=9)

    S = R[(R.method == "scgseca") & R.direction.notna()]
    gam = [0.1, 0.25, 0.5]
    for k, (st, col, lab) in enumerate([("switch", "#4D4D4D", EQ), ("switch_loss", "#D9A441", SH)]):
        v = [S[(S.study == st) & (S.gamma == x)].direction for x in gam]
        xs = np.arange(3) + (k - 0.5) * 0.38
        d.bar(xs, [100 * x.mean() for x in v], width=0.36, color=col, label=lab)
        for x, u in zip(xs, v):
            z = 100 * u.mean()
            d.text(x, z + 2, f"n={len(u)}" if z >= 0.5 else f"0%\nn={len(u)}", ha="center", fontsize=7)
    d.set_xticks(range(3)); d.set_xticklabels(["10", "25", "50"]); d.set_xlabel("genes switching component (%)")
    d.set_ylim(0, 115); d.set_yticks([0, 50, 100]); d.set_ylabel("correct direction (%)")
    d.set_title("Direction reported by scGSECA", loc="left", pad=21)
    d.legend(loc="lower left", bbox_to_anchor=(0, 1.0), ncol=2, handlelength=1.2, columnspacing=1.0, borderaxespad=0.1)

    fig.legend(handles=[Patch(color=col, label=lab) for _, lab, col in M], loc="lower center", bbox_to_anchor=(0.5, 0.94), ncol=3, handlelength=1.2)
    for ax, l, x, y in [(a, "a", -0.2, 1.04), (b, "b", -0.2, 1.04), (c1, "c", -0.42, 1.17), (d, "d", -0.2, 1.15)]:
        ax.text(x, y, l, transform=ax.transAxes, fontsize=10, fontweight="bold")
    out = Path(out_dir); out.mkdir(parents=True, exist_ok=True)
    fig.savefig(out / "fig_percell.png", dpi=400, bbox_inches="tight")
    return fig


if __name__ == "__main__":
    make(sys.argv[1], sys.argv[2], sys.argv[3] if len(sys.argv) > 3 else "Results/figures")
