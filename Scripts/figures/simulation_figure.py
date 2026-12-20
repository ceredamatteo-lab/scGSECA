"""Supplementary figure: scGSECA on simulated Smart-seq data (spec 2026-12-13), laid out after
Figure 2 of GSECA (Lauria et al., NAR 2020): type I error as boxplots against the nominal alpha,
power curves per method, and an overall summary of power and F1.

    python3 Scripts/figures/simulation_figure.py <results.csv> <realism.csv> [out_dir]

(a) the simulated cells reproduce Smart-seq sparsity (zeros per expression decile, real vs simulated);
(b) false-positive rate in the two null studies, one box per method, cases pooled over datasets;
(c) power by fold change, (d) power by dispersion factor, each with equal detection (left) and with
    group X detecting 20 % fewer genes (right), mean +/- SE over cases and datasets;
(e) mean power and F1 over all fold-change and dispersion cases (equal detection), mean +/- SE;
(f) share of scGSECA's detected sets whose reported direction is right, per dataset.
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

M = [("scgseca", "scGSECA", "#B2182B"), ("ucell_set", "UCell", "#2166AC"), ("aucell_set", "AUCell", "#6BAED6"),
     ("fry_mixed", "fry (pseudobulk)", "#8C8C8C")]
DS = [("pancreas", "Pancreas", "o"), ("gbm", "Glioblastoma", "s"), ("lawlor", "Islets", "^")]
EQ, SH = "Equal detection", "Group X detects 20% fewer genes"
NOSHIFT_C, SHIFT_C = "#4D4D4D", "#D9A441"


def _se(x):
    x = x.dropna()
    return x.std(ddof=1) / np.sqrt(len(x)) if len(x) > 1 else 0.0


def _curves(ax, R, study, xcol, keep):
    for m, lab, col in M:
        x = keep(R[(R.study == study) & (R.method == m)])
        g = x.groupby(xcol).power
        mu, se = g.mean(), g.apply(_se)
        ax.errorbar(mu.index, mu.values, yerr=se.values, color=col, marker="o", ms=3.5, lw=1.3,
                    capsize=0, elinewidth=0.8, label=lab, zorder=3 if m == "scgseca" else 2)
    ax.set_ylim(0, 1.0)
    ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0])


def make(results_csv, realism_csv, out_dir):
    R = pd.read_csv(results_csv, keep_default_na=False, na_values=["NA", ""])
    # rows written before F1 = 0 was defined for no true calls: power 0 means F1 0
    R.loc[R.f1.isna() & (R.power == 0), "f1"] = 0.0
    Q = pd.read_csv(realism_csv)

    fig = plt.figure(figsize=(7.2, 7.6))
    outer = fig.add_gridspec(3, 2, hspace=0.62, wspace=0.3, height_ratios=[1, 1, 1])
    a = fig.add_subplot(outer[0, 0]); b = fig.add_subplot(outer[0, 1])
    gc = outer[1, 0].subgridspec(1, 2, wspace=0.08); gd = outer[1, 1].subgridspec(1, 2, wspace=0.08)
    c1 = fig.add_subplot(gc[0]); c2 = fig.add_subplot(gc[1], sharey=c1)
    d1 = fig.add_subplot(gd[0]); d2 = fig.add_subplot(gd[1], sharey=d1)
    e = fig.add_subplot(outer[2, 0]); f = fig.add_subplot(outer[2, 1])

    # (a) realism
    dec = [f"zero_dec{i}" for i in range(1, 11)]
    for ds, lab, mk in DS:
        q = Q[Q.dataset == ds]
        a.plot(range(1, 11), q[q.source == "real"][dec].values[0], color="black", marker=mk, ms=3.5, lw=1)
        a.plot(range(1, 11), q[q.source == "simulated"][dec].values[0], color="#E08214", marker=mk, ms=3.5,
               lw=1, ls="--", mfc="none")
    a.set_xticks([1, 5, 10]); a.set_xticklabels(["1 (low)", "5", "10 (high)"])
    a.set_xlabel("gene expression decile"); a.set_ylabel("share of zero counts")
    a.set_ylim(0, 1.0); a.margins(x=0.04)
    a.set_title("Simulated vs real sparsity", loc="left")
    h = [Line2D([], [], color="black", lw=1, label="real"),
         Line2D([], [], color="#E08214", ls="--", lw=1, label="simulated")]
    h += [Line2D([], [], color="#666666", marker=mk, ls="none", ms=3.5, label=lab) for _, lab, mk in DS]
    a.legend(handles=h, loc="lower left", ncol=2, handlelength=1.4, columnspacing=0.8, borderaxespad=0.2)

    # (b) false positives
    nul = R[R.study.isin(["null", "sparsity_null"])]
    w = 0.18
    for j, (m, lab, col) in enumerate(M):
        for k, st in enumerate(["null", "sparsity_null"]):
            v = nul[(nul.method == m) & (nul.study == st)].fpr.dropna().values
            x = k + (j - 1.5) * (w + 0.03)
            b.boxplot(v, positions=[x], widths=w, patch_artist=True, showfliers=False,
                      medianprops=dict(color="white", lw=1.2), whiskerprops=dict(color=col, lw=0.9),
                      capprops=dict(color=col, lw=0.9), boxprops=dict(facecolor=col, edgecolor=col))
    b.set_yscale("function", functions=(np.sqrt, np.square))
    b.set_ylim(0, 1.05); b.set_yticks([0, 0.05, 0.25, 0.5, 1.0]); b.set_yticklabels(["0", "0.05", "0.25", "0.5", "1"])
    b.axhline(0.05, color="#2166AC", lw=0.8, ls="--", zorder=0)
    b.text(1.01, 0.05, "α = 0.05", fontsize=7, va="center", ha="left", color="#2166AC",
           transform=b.get_yaxis_transform())
    b.set_xticks([0, 1]); b.set_xticklabels([EQ, "X: 20% fewer\ngenes detected"])
    b.set_xlim(-0.5, 1.5)
    b.set_ylabel("false-positive rate")
    b.set_title("False positives (no set altered)", loc="left")

    # (c) fold change, (d) dispersion
    fc_keep = lambda x: x[x.n_donor == 6]
    d_keep = lambda x: x[x.fcd == 1]
    _curves(c1, R, "fc", "fc", fc_keep); _curves(c2, R, "fc_confounded", "fc", fc_keep)
    _curves(d1, R, "dispersion", "Ds", d_keep); _curves(d2, R, "dispersion_confounded", "Ds", d_keep)
    for ax in (c1, c2):
        ax.set_xticks([1.5, 2, 3]); ax.set_xticklabels(["1.5", "2", "3"]); ax.set_xlim(1.3, 3.2)
    for ax in (d1, d2):
        ax.set_xscale("log"); ax.set_xticks([1.5, 3, 10]); ax.set_xticklabels(["1.5", "3", "10"])
        ax.minorticks_off(); ax.set_xlim(1.25, 12.5)
    for ax in (c2, d2):
        plt.setp(ax.get_yticklabels(), visible=False)
    c1.set_ylabel("power (FDR ≤ 5%)"); d1.set_ylabel("power (FDR ≤ 5%)")
    for ax, t in [(c1, EQ), (c2, "X: 20% fewer"), (d1, EQ), (d2, "X: 20% fewer")]:
        ax.set_title(t, fontsize=7, loc="center", color="#444444", pad=3)
    for ax, t, xl in [(c1, "Change in mean expression", "fold change"),
                      (d1, "Change in variability only", "dispersion factor")]:
        ax.text(0, 1.2, t, transform=ax.transAxes, fontsize=9, ha="left", va="bottom")
        ax.set_xlabel(xl); ax.xaxis.set_label_coords(1.04, -0.16)

    # (e) overall power and F1
    st = R[R.study.isin(["fc", "dispersion"])]
    st = st[(st.study != "fc") | (st.n_donor == 6)]
    xs = np.arange(2)
    for j, (m, lab, col) in enumerate(M):
        s = st[st.method == m]
        mu = [s.power.mean(), s.f1.mean()]; se = [_se(s.power), _se(s.f1)]
        e.bar(xs + (j - 1.5) * 0.2, mu, width=0.18, color=col, yerr=se, error_kw=dict(lw=0.8, ecolor="black"))
    e.set_xticks(xs); e.set_xticklabels(["power", "F1 score"])
    e.set_ylim(0, 0.5); e.set_yticks([0, 0.25, 0.5])
    e.set_ylabel("mean over simulations")
    e.set_title("Overall power and F1", loc="left")

    # (f) direction
    xs = np.arange(len(DS))
    for k, (study, col, lab) in enumerate([("fc", NOSHIFT_C, EQ), ("fc_confounded", SHIFT_C, "X: 20% fewer genes detected")]):
        mu, se = [], []
        for ds, _, _ in DS:
            v = R[(R.method == "scgseca") & (R.dataset == ds) & (R.study == study) & (R.n_donor == 6)].direction
            mu.append(100 * v.mean()); se.append(100 * _se(v))
        f.bar(xs + (k - 0.5) * 0.38, mu, width=0.36, color=col, yerr=se, error_kw=dict(lw=0.8, ecolor="black"), label=lab)
    f.axhline(50, color="#999999", lw=0.8, ls=":", zorder=0)
    f.set_xticks(xs); f.set_xticklabels([lab for _, lab, _ in DS])
    f.set_ylim(0, 100); f.set_yticks([0, 50, 100])
    f.set_ylabel("correct direction (%)")
    f.set_title("Direction reported by scGSECA", loc="left", pad=16)
    f.legend(loc="lower left", bbox_to_anchor=(0, 1.0), ncol=2, handlelength=1.2, columnspacing=1.0, borderaxespad=0.1)

    # shared method key
    fig.legend(handles=[Patch(facecolor=col, edgecolor=col, label=lab) for _, lab, col in M],
               loc="lower center", bbox_to_anchor=(0.5, 0.925), ncol=4, handlelength=1.2, title=None)

    for ax, l in [(a, "a"), (b, "b"), (c1, "c"), (d1, "d"), (e, "e"), (f, "f")]:
        y = 1.2 if ax in (c1, d1) else (1.12 if ax is f else 1.04)
        ax.text(-0.36 if ax in (c1, d1) else -0.2, y, l, transform=ax.transAxes, fontsize=10,
                fontweight="bold", va="bottom")
    out = Path(out_dir); out.mkdir(parents=True, exist_ok=True)
    fig.savefig(out / "fig_simulation.png", dpi=400, bbox_inches="tight")
    return fig


if __name__ == "__main__":
    out = sys.argv[3] if len(sys.argv) > 3 else Path(__file__).resolve().parents[2] / "Results/figures"
    make(sys.argv[1], sys.argv[2], out)
    print("wrote", Path(out) / "fig_simulation.png")
