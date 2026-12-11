"""Benchmark figures for the scGSECA paper.

    python3 Scripts/figures/benchmark_figures.py [Results/confirm/results.csv] [out_dir]

Writes fig_benchmark_calibration.png (false positives, direction, power gap) and
fig_benchmark_power.png (power by alteration type and effect size), 7.2 in wide.
Plain matplotlib; run from the repository root.
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[2]
inp = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "Results/confirm/results.csv"
out = Path(sys.argv[2]) if len(sys.argv) > 2 else ROOT / "Results/figures"
out.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.size": 9, "axes.titlesize": 9, "axes.labelsize": 9, "legend.fontsize": 8,
    "xtick.labelsize": 7, "ytick.labelsize": 7, "axes.spines.top": False, "axes.spines.right": False,
    "axes.titlelocation": "left", "legend.frameon": False, "savefig.dpi": 400, "savefig.bbox": "tight",
    "pdf.fonttype": 42, "xtick.direction": "out", "ytick.direction": "out",
})

# "null" is a scenario name, not a missing value
r = pd.read_csv(inp, keep_default_na=False, na_values=["NA", ""])
DS = ["pancreas", "gbm", "lawlor"]
DSLAB = {"pancreas": "Pancreas α (GSE81547)", "gbm": "Glioblastoma immune (GSE84465)", "lawlor": "Islet β (GSE86469)"}
YL = ["Pancreas α", "Glioblastoma\nimmune", "Islet β"]
METH = ["scgseca", "ucell_set", "aucell_set", "ucell", "aucell", "fry_mixed"]
MLAB = {"scgseca": "scGSECA", "ucell_set": "UCell + set null", "aucell_set": "AUCell + set null",
        "ucell": "UCell", "aucell": "AUCell", "fry_mixed": "fry (pseudobulk)"}
COL = {"scgseca": "#C0392B", "ucell_set": "#2C7FB8", "aucell_set": "#41AB5D", "ucell": "#9ECAE1",
       "aucell": "#A1D99B", "fry_mixed": "#888888"}
ALT = ["uniform", "cells", "both"]
MK = {"pancreas": "o", "gbm": "s", "lawlor": "^"}


def letter(ax, l, dx=-0.18, dy=1.02):
    ax.text(dx, dy, l, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom", ha="left")


fpr = r[r.scenario.isin(["null", "depth"])].groupby(["dataset", "scenario", "method", "seed"]).fpr.mean().reset_index()
pw = r[r.scenario.isin(ALT)].groupby(["dataset", "scenario", "lfc", "method", "seed"]).power.mean().reset_index()
seedpow = r[r.scenario.isin(ALT)].groupby(["dataset", "method", "seed"]).power.mean().unstack("method")
gap = (seedpow[["ucell_set", "aucell_set"]].max(axis=1) - seedpow["scgseca"]).reset_index(name="gap")
u = r[(r.method == "scgseca") & (r.scenario == "uniform") & (r.n_found > 0)]
direction = u.groupby("dataset").apply(lambda d: (d.direction * d.n_found).sum() / d.n_found.sum())
nfound = u.groupby("dataset").n_found.sum()

# Figure: calibration, direction, power gap
rng = np.random.default_rng(1)
fig = plt.figure(figsize=(7.2, 5.2))
gs = fig.add_gridspec(2, 2, hspace=0.75, wspace=0.06)
axa = fig.add_subplot(gs[0, 0]); axb = fig.add_subplot(gs[0, 1], sharey=axa)
gs2 = gs[1, :].subgridspec(1, 2, width_ratios=[0.85, 1.15], wspace=0.55)
axc = fig.add_subplot(gs2[0]); axd = fig.add_subplot(gs2[1])
for ax, scen, title in [(axa, "null", "No change"), (axb, "depth", "Half the sequencing depth in one cohort")]:
    for i, m in enumerate(METH):
        for j, ds in enumerate(DS):
            v = fpr[(fpr.scenario == scen) & (fpr.method == m) & (fpr.dataset == ds)].fpr.values * 100
            xc = i + (j - 1) * 0.24
            ax.scatter(xc + rng.uniform(-0.05, 0.05, len(v)), v, s=9, marker=MK[ds], color=COL[m], alpha=0.6, lw=0, zorder=2)
            ax.plot([xc - 0.09, xc + 0.09], [v.mean()] * 2, color="black", lw=1.2, zorder=3)
    ax.axhline(5, color="#999999", lw=0.6, ls=":", zorder=1)
    ax.axhline(7.5, color="#555555", lw=0.8, ls="--", zorder=1)
    ax.set_xticks(range(len(METH))); ax.set_xticklabels([MLAB[m] for m in METH], rotation=40, ha="right")
    ax.set_title(title); ax.set_xlim(-0.5, len(METH) - 0.5)
axa.set_ylabel("Unaltered sets called (%, p ≤ 0.05)")
plt.setp(axb.get_yticklabels(), visible=False)
axb.text(5.45, 7.8, "go limit 7.5%", ha="right", va="bottom", fontsize=7, color="#555555")
axa.set_ylim(0, 15.5)
for ds in DS:
    axa.scatter([], [], marker=MK[ds], color="#666666", s=12, label=DSLAB[ds])
axa.legend(loc="upper left", fontsize=7, handletextpad=0.2, borderaxespad=0.1)
for k, ds in enumerate(DS):
    axc.plot([0, direction[ds] * 100], [k, k], color="#BBBBBB", lw=1, zorder=1)
    axc.scatter(direction[ds] * 100, k, color=COL["scgseca"], s=28, zorder=2)
    axc.text(direction[ds] * 100 - 2, k + 0.2, f"{direction[ds]*100:.1f}% of {int(nfound[ds])}", ha="right", va="bottom", fontsize=7)
axc.axvline(90, color="#555555", lw=0.8, ls="--")
axc.set_yticks(range(3)); axc.set_yticklabels(YL)
axc.set_xlim(0, 104); axc.set_ylim(-0.5, 2.75)
axc.set_xlabel("Found lowered sets with shift < 0 (%)")
axc.set_title("Direction is reported correctly")
axc.text(88, -0.42, "go ≥ 90%", ha="right", va="bottom", fontsize=7, color="#555555")
for k, ds in enumerate(DS):
    v = gap[gap.dataset == ds].gap.values
    axd.scatter(v, k + rng.uniform(-0.12, 0.12, len(v)), s=14, color=COL["scgseca"], alpha=0.65, lw=0)
    axd.plot([v.mean()] * 2, [k - 0.25, k + 0.25], color="black", lw=1.4)
axd.axvline(0.10, color="#555555", lw=0.8, ls="--"); axd.axvline(0, color="#999999", lw=0.6, ls=":")
axd.set_yticks(range(3)); axd.set_yticklabels(YL)
axd.set_ylim(-0.55, 2.75); axd.set_xlim(-0.03, 0.2); axd.set_xticks([0, 0.05, 0.10, 0.15, 0.20])
axd.set_xlabel("Power behind the best set-aware score\n(one point per seed; bar = mean)")
axd.set_title("Power cost within the margin on 2 of 3")
axd.text(0.104, -0.48, "go margin 0.10", ha="left", va="bottom", fontsize=7, color="#555555")
axd.text(0.197, 2.72, "← lower = better", ha="right", va="top", fontsize=7, color="#777777")
for ax, l, dx, dy in zip([axa, axb, axc, axd], "abcd", [-0.22, -0.05, -0.42, -0.36], [1.0, 1.02, 1.02, 1.02]):
    letter(ax, l, dx, dy)
fig.savefig(out / "fig_benchmark_calibration.png")
plt.close(fig)

# Figure: power by alteration type and effect size
SCEN = {"uniform": "All X cells change", "cells": "25% of X cells change", "both": "Genes up and down in one set"}
pm = pw.groupby(["dataset", "scenario", "lfc", "method"]).power.mean().reset_index()
fig, axs = plt.subplots(3, 3, figsize=(7.2, 6.2), sharex=True, sharey=True)
for i, ds in enumerate(DS):
    for j, sc in enumerate(ALT):
        ax = axs[i, j]
        for m in METH[::-1]:
            d = pm[(pm.dataset == ds) & (pm.scenario == sc) & (pm.method == m)].sort_values("lfc")
            foc = m == "scgseca"
            ax.plot(range(3), d.power.values, marker="o", ms=4 if foc else 3, lw=1.8 if foc else 0.9,
                    color=COL[m], zorder=5 if foc else 2)
        ax.set_ylim(-0.04, 1.04); ax.set_xlim(-0.2, 2.2)
        ax.set_xticks(range(3)); ax.set_xticklabels(["1.19", "1.41", "2"])
        if i == 0:
            ax.set_title(SCEN[sc])
        if j == 0:
            ax.set_ylabel(DSLAB[ds].replace(" (", "\n("), fontsize=8)
        if i == 2 and j == 1:
            ax.set_xlabel("Fold change (lfc 0.25, 0.5, 1)")
fig.text(0.005, 0.5, "Altered sets found at FDR ≤ 0.05", rotation=90, va="center", ha="left", fontsize=9)
handles = [plt.Line2D([], [], color=COL[m], marker="o", ms=4 if m == "scgseca" else 3, lw=1.8 if m == "scgseca" else 0.9) for m in METH]
fig.legend(handles, [MLAB[m] for m in METH], loc="lower center", ncol=6, fontsize=7, bbox_to_anchor=(0.53, -0.005),
           handlelength=1.6, columnspacing=1.0)
fig.subplots_adjust(left=0.14, bottom=0.13, hspace=0.18, wspace=0.08)
for ax, l in zip(axs[:, 0], "abc"):
    letter(ax, l, -0.42, 1.02)
fig.savefig(out / "fig_benchmark_power.png")
plt.close(fig)
print("wrote", out / "fig_benchmark_calibration.png", "and", out / "fig_benchmark_power.png")
