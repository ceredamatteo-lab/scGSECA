"""Supplementary figure: scGSECA on simulated Smart-seq data (spec 2026-12-13).

    python3 Scripts/figures/simulation_figure.py <results.csv> <realism.csv> [out_dir]

(a) realism: zero fraction by expression decile, real vs simulated, per fitted dataset;
(b) type I error (p <= 0.05 among unaltered sets) in the null and sparsity-null studies, per method;
(c) power by fold change, unconfounded and with the sparsity shift (main grid);
(d) power by dispersion factor D_s at fc_d = 1, unconfounded and with the sparsity shift.
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

M = [("scgseca", "scGSECA", "#B2182B"), ("ucell_set", "UCell", "#2166AC"), ("aucell_set", "AUCell", "#4393C3"),
     ("fry_mixed", "fry (pseudobulk)", "#7F7F7F")]
DS = {"pancreas": ("Pancreas (Enge)", "o"), "gbm": ("GBM (Darmanis)", "s"), "lawlor": ("Islets (Lawlor)", "^")}


def make(results_csv, realism_csv, out_dir):
    R = pd.read_csv(results_csv, keep_default_na=False, na_values=["NA", ""])
    Q = pd.read_csv(realism_csv)
    plt.rcParams.update({"font.size": 9, "axes.titlesize": 9, "axes.labelsize": 9, "legend.fontsize": 7, "xtick.labelsize": 7,
                         "ytick.labelsize": 7, "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False,
                         "savefig.dpi": 400, "savefig.bbox": "tight", "pdf.fonttype": 42})
    fig, axs = plt.subplots(2, 2, figsize=(7.2, 6.4), gridspec_kw={"hspace": 0.5, "wspace": 0.35})
    a, b, c, d = axs.ravel()

    dec = [f"zero_dec{i}" for i in range(1, 11)]
    for ds, (lab, mk) in DS.items():
        q = Q[Q.dataset == ds]
        if q.empty:
            continue
        a.plot(range(1, 11), q[q.source == "real"][dec].values[0], color="black", marker=mk, ms=3, lw=0.8)
        a.plot(range(1, 11), q[q.source == "simulated"][dec].values[0], color="#D6604D", marker=mk, ms=3, lw=0.8, ls="--")
    a.set_xlabel("gene expression decile (low → high)"); a.set_ylabel("fraction of zeros"); a.set_ylim(0, 1.02)
    a.set_title("Simulated sparsity matches Smart-seq", loc="left")
    h = [plt.Line2D([], [], color="black", lw=0.8, label="real"), plt.Line2D([], [], color="#D6604D", ls="--", lw=0.8, label="simulated")]
    h += [plt.Line2D([], [], color="#555555", marker=mk, ls="none", ms=3, label=lab) for lab, mk in DS.values()]
    a.legend(handles=h, loc="lower left")

    nul = R[R.study.isin(["null", "sparsity_null"])]
    w = 0.2
    for j, (m, lab, col) in enumerate(M):
        for k, st in enumerate(["null", "sparsity_null"]):
            v = nul[(nul.method == m) & (nul.study == st)].groupby("dataset").fpr.mean()
            x = k + (j - 1.5) * w
            b.scatter(np.full(len(v), x), v.values, s=10, color=col, zorder=3)
            b.plot([x - w / 2.5, x + w / 2.5], [v.mean()] * 2, color=col, lw=1.4)
    b.axhline(0.05, color="#999999", lw=0.6, ls=":"); b.axhline(0.075, color="#999999", lw=0.6, ls="--")
    b.set_xticks([0, 1]); b.set_xticklabels(["null", "sparsity null\n(X detects 20% fewer genes)"])
    b.set_ylabel("type I error (p ≤ 0.05)"); b.set_title("Calibration, with and without the sparsity shift", loc="left")
    b.legend(handles=[plt.Line2D([], [], color=col, marker="o", ls="none", ms=4, label=lab) for _, lab, col in M], loc="upper left")
    b.text(1.02, 0.075, "0.075", transform=b.get_yaxis_transform(), fontsize=7, va="center", color="#777777")

    for ax, study, xcol, keep, title, xl in [
        (c, "fc", "fc", lambda x: x[x.n_donor == 6], "Fold change", "fold change"),
        (d, "dispersion", "Ds", lambda x: x[x.fcd == 1], "Dispersion only (mean unchanged)", "dispersion factor D_s")]:
        for m, lab, col in M:
            for conf, ls in [("", "-"), ("_confounded", "--")]:
                x = keep(R[(R.study == study + conf) & (R.method == m)])
                s = x.groupby(xcol).power.mean()
                ax.plot(s.index, s.values, color=col, ls=ls, marker="o", ms=3, lw=1)
        ax.set_xlabel(xl); ax.set_ylabel("power (FDR ≤ 0.05)"); ax.set_ylim(-0.02, 1.02); ax.set_title(title, loc="left")
        ax.legend(handles=[plt.Line2D([], [], color="#555555", ls="-", label="no sparsity shift"),
                           plt.Line2D([], [], color="#555555", ls="--", label="with sparsity shift")],
                  loc="lower right" if study == "fc" else "upper left")
    for ax, l in zip([a, b, c, d], "abcd"):
        ax.text(-0.16, 1.1, l, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom")
    out = Path(out_dir); out.mkdir(parents=True, exist_ok=True)
    fig.savefig(out / "fig_simulation.png")
    return fig


if __name__ == "__main__":
    out = sys.argv[3] if len(sys.argv) > 3 else Path(__file__).resolve().parents[2] / "Results/figures"
    make(sys.argv[1], sys.argv[2], out)
    print("wrote", Path(out) / "fig_simulation.png")
