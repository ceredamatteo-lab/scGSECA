"""Application figure: scGSECA with MSigDB Hallmark sets on eight full-length datasets.

    python3 Scripts/figures/application_figure.py <hallmark_all.csv> <per_donor_examples.csv> [out_dir]

hallmark_all.csv: all run_scgseca.R results with columns app and contrast added.
per_donor_examples.csv: per-donor shifts and class deltas (Scripts/figures/application_per_donor.R).
"""
import re
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from matplotlib.patches import Patch

A = pd.read_csv(sys.argv[1]); P = pd.read_csv(sys.argv[2])
out = Path(sys.argv[3]) if len(sys.argv) > 3 else Path(__file__).resolve().parents[2] / "Results/figures"
out.mkdir(parents=True, exist_ok=True)
A["set"] = A["set"].str.replace("HALLMARK_", "")
plt.rcParams.update({"font.size": 9, "axes.titlesize": 9, "axes.labelsize": 9, "legend.fontsize": 8, "xtick.labelsize": 7,
                     "ytick.labelsize": 7, "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False,
                     "savefig.dpi": 400, "savefig.bbox": "tight", "pdf.fonttype": 42})

COLS = [("segerstolpe", "alpha_vs_beta", "α vs β · Segerstolpe"), ("islet", "alpha_vs_beta", "α vs β · Lawlor"),
        ("pancreas", "alpha_vs_beta", "α vs β · Enge"), ("interneuron", "DCX-_vs_DCX+", "Progenitor vs neuron"),
        ("embryo", "CTBs_vs_STBs", "CTB vs STB · Xiang"), ("embryo", "CTBs_vs_EPI", "CTB vs EPI · Xiang"),
        ("embryo", "EPI_vs_STBs", "EPI vs STB · Xiang"), ("petropoulos", "epiblast_vs_trophectoderm", "EPI vs TE · Petropoulos"),
        ("petropoulos", "epiblast_vs_primitive_endoderm", "EPI vs PE · Petropoulos"),
        ("petropoulos", "primitive_endoderm_vs_trophectoderm", "PE vs TE · Petropoulos"),
        ("gbm_immune", "core_vs_periphery", "GBM immune core vs periph.")]
B = [("segerstolpe", "PANCREAS_BETA_CELLS", "β-cell genes · Segerstolpe"), ("islet", "PANCREAS_BETA_CELLS", "β-cell genes · Lawlor"),
     ("pancreas", "PANCREAS_BETA_CELLS", "β-cell genes · Enge"), ("interneuron", "E2F_TARGETS", "E2F · progenitor vs neuron"),
     ("embryo", "E2F_TARGETS", "E2F · CTB vs STB"), ("gbm_immune", "OXIDATIVE_PHOSPHORYLATION", "OXPHOS · GBM core vs periph.")]
CN = ["LE", "ME", "HE1", "HE2", "HE3", "HE4"]
ECC = {"LE": "#2F356E", "ME": "#EFE663", "HE1": "#EED394", "HE2": "#D9A75B", "HE3": "#C68968", "HE4": "#A04143"}


def nice(s):
    s = re.sub(r"\bdn\b", "down", s.replace("_", " ").lower()).replace("dna", "DNA")
    for a, b in [("e2f", "E2F"), ("g2m", "G2M"), ("myc", "MYC"), ("kras", "KRAS"), ("tnfa", "TNFα"), ("nfkb", "NF-κB"),
                 ("wnt beta catenin", "WNT/β-catenin"), ("il2 stat5", "IL2–STAT5"), ("il6 jak stat3", "IL6–JAK–STAT3"),
                 ("mtorc1", "mTORC1"), ("uv ", "UV "), ("epithelial mesenchymal transition", "EMT"), ("interferon", "IFN")]:
        s = s.replace(a, b)
    return s[0].upper() + s[1:]


sub = pd.concat([A[(A.app == a) & (A.contrast == c)].assign(col=i) for i, (a, c, _) in enumerate(COLS)])
nd = sub.groupby("col").n_donors.max()
order = (sub.assign(sig=sub.fdr <= 0.05).groupby("set").sig.sum().loc[lambda s: s > 0].sort_values(ascending=False).index.tolist())
ri = {s: i for i, s in enumerate(order)}
norm = TwoSlopeNorm(vcenter=0, vmin=-0.8, vmax=0.8); cmap = mpl.colormaps["RdBu_r"]
rng = np.random.default_rng(1)

fig = plt.figure(figsize=(7.2, 7.4))
gs = fig.add_gridspec(2, 2, width_ratios=[1.0, 1], hspace=0.42, wspace=0.9, left=0.25, right=0.88)
axa = fig.add_subplot(gs[:, 0]); axb = fig.add_subplot(gs[0, 1]); axc = fig.add_subplot(gs[1, 1])
for _, r in sub[sub.set.isin(order)].iterrows():
    sig = r.fdr <= 0.05
    axa.scatter(r.col, ri[r.set], s=30 if sig else 7, color=cmap(norm(np.clip(r["shift"], -0.8, 0.8))),
                edgecolors="black" if sig else "none", linewidths=0.5, zorder=2)
axa.set_yticks(range(len(order))); axa.set_yticklabels([nice(s) for s in order]); axa.set_ylim(len(order) - 0.5, -0.5)
axa.set_xticks(range(len(COLS))); axa.set_xticklabels([f"{c[2]} ({nd[i]})" for i, c in enumerate(COLS)], rotation=90)
axa.xaxis.tick_top(); axa.tick_params(length=0)
for sp in axa.spines.values():
    sp.set_visible(False)
axa.set_xlim(-0.6, len(COLS) - 0.4)
for xv in [2.5, 3.5, 6.5, 9.5]:
    axa.axvline(xv, color="#DDDDDD", lw=0.6, zorder=0)
cax = fig.add_axes([0.25, 0.045, 0.2, 0.011])
cb = fig.colorbar(mpl.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax, orientation="horizontal", ticks=[-0.8, 0, 0.8])
cb.set_label("shift: first group − second", fontsize=7)
fig.text(0.5, 0.05, "outlined: FDR ≤ 0.05\n(n) = donors", fontsize=7, va="center")

for i, (a, s, _) in enumerate(B):
    v = P[(P.app == a) & (P.set == s)]["shift"].values; f = A[(A.app == a) & (A.set == s)].fdr.min()
    axb.scatter(v, np.full(len(v), i) + rng.uniform(-0.15, 0.15, len(v)), s=12, color="#B2182B" if v.mean() > 0 else "#2166AC", alpha=0.75, lw=0)
    axb.plot([np.mean(v)] * 2, [i - 0.3, i + 0.3], color="black", lw=1.3)
    agree = (v < 0).sum() if v.mean() < 0 else (v > 0).sum()
    axb.text(1.04, i, f"{agree}/{len(v)}  {f:.2g}", fontsize=7, va="center", ha="left", transform=axb.get_yaxis_transform(),
             color="black" if f <= 0.05 else "#999999")
axb.text(1.04, -0.9, "donors  FDR", fontsize=7, va="center", ha="left", transform=axb.get_yaxis_transform())
axb.axvline(0, color="#999999", lw=0.6)
axb.set_yticks(range(len(B))); axb.set_yticklabels([b[2] for b in B]); axb.set_ylim(len(B) - 0.5, -1.3)
axb.set_xlabel("shift per donor"); axb.set_title("Known biology, donor by donor", loc="left")

for k, (s, off) in enumerate([("E2F_TARGETS", -0.2), ("KRAS_SIGNALING_UP", 0.2)]):
    d = P[(P.app == "interneuron") & (P.set == s)][[f"delta_{c}" for c in CN]] * 100
    axc.bar(np.arange(6) + off, d.mean().values, width=0.38, color=[ECC[c] for c in CN],
            edgecolor="#444444" if k == 0 else "white", lw=0.8, hatch=None if k == 0 else "////")
    for j in range(6):
        axc.scatter(np.full(len(d), j + off), d.iloc[:, j], s=6, color="black", zorder=3)
axc.axhline(0, color="#999999", lw=0.6); axc.set_xticks(range(6)); axc.set_xticklabels(CN); axc.set_ylim(-11, 19)
axc.set_ylabel("Progenitor − neuron (% points)"); axc.set_title("Class signatures tell sets apart", loc="left")
e2f = A[(A.app == "interneuron") & (A.set == "E2F_TARGETS")]["shift"].iloc[0]
kras = A[(A.app == "interneuron") & (A.set == "KRAS_SIGNALING_UP")]["shift"].iloc[0]
axc.legend([Patch(fc="#D9A75B", ec="#444444"), Patch(fc="#D9A75B", hatch="////", ec="white")],
           [f"E2F targets (shift {e2f:+.2f})", f"KRAS up (shift {kras:+.2f})"], loc="upper left", fontsize=7, borderaxespad=0.1)

for ax, l in [(axb, "b"), (axc, "c")]:
    ax.text(-0.02, 1.12, l, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom", ha="right")
fig.text(0.0, 0.985, "a", fontsize=10, fontweight="bold", va="top")
fig.savefig(out / "fig_applications.png")
print("wrote", out / "fig_applications.png")
