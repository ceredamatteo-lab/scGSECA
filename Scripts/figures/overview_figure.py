"""Method overview figure (worked example: GBM immune cells, tumour core vs periphery).

    python3 Scripts/figures/overview_figure.py <dir with overview_example.R output> [out_dir]
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[2]
src = Path(sys.argv[1])
out = Path(sys.argv[2]) if len(sys.argv) > 2 else ROOT / "Results/figures"
out.mkdir(parents=True, exist_ok=True)
plt.rcParams.update({
    "font.size": 9, "axes.titlesize": 9, "axes.labelsize": 9, "legend.fontsize": 8, "xtick.labelsize": 7,
    "ytick.labelsize": 7, "axes.spines.top": False, "axes.spines.right": False, "axes.titlelocation": "left",
    "legend.frameon": False, "savefig.dpi": 400, "savefig.bbox": "tight", "pdf.fonttype": 42})

CN = ["LE", "ME", "HE1", "HE2", "HE3", "HE4"]
ECC = {"LE": "#2F356E", "ME": "#EFE663", "HE1": "#EED394", "HE2": "#D9A75B", "HE3": "#C68968", "HE4": "#A04143"}
TXT = {"LE": "white", "ME": "black", "HE1": "black", "HE2": "black", "HE3": "black", "HE4": "white"}
SHORT = {"oxidative phosphorylation": "Oxidative phosphorylation", "canonical glycolysis": "Canonical glycolysis",
         "glycolytic process": "Glycolytic process", "response to hypoxia": "Response to hypoxia",
         "antigen processing and presentation": "Antigen presentation"}

one = pd.read_csv(src / "one_cell.csv"); ox = pd.read_csv(src / "oxphos_counts.csv"); res = pd.read_csv(src / "res.csv")
e = one[one.tpm > 0].copy(); e["l"] = np.log2(e.tpm); ss = e[e.in_set]
bins = np.linspace(e.l.min(), e.l.max(), 60)
sh = {coh: ox[ox.cohort == coh][CN].sum() / ox[ox.cohort == coh][CN].sum().sum() for coh in ["periphery", "core"]}
pooled = (sh["core"] - sh["periphery"]) * 100
dd = pd.DataFrame([(g[g.cohort == "core"][CN].sum() / g[g.cohort == "core"][CN].sum().sum()
                    - g[g.cohort == "periphery"][CN].sum() / g[g.cohort == "periphery"][CN].sum().sum()) * 100
                   for _, g in ox.groupby("donor")])
r2 = res.sort_values("logAS").reset_index(drop=True)
D = r2[[f"delta_{c}" for c in CN]].values; scale = np.abs(D).max()


def letter(ax, l, dx):
    ax.text(dx, 1.02, l, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom")


fig = plt.figure(figsize=(7.2, 5.0))
gs = fig.add_gridspec(2, 2, hspace=0.62, wspace=0.85)
axa, axb, axc, axd = (fig.add_subplot(gs[i, j]) for i in range(2) for j in range(2))
for c in range(1, 7):
    axa.hist(e.l[e["class"] == c], bins=bins, color=ECC[CN[c - 1]], lw=0, label=CN[c - 1])
axa.plot(ss.l, np.full(len(ss), -4), "|", color="black", ms=6, mew=0.6)
axa.set_ylim(-9, 128); axa.set_xlabel("log2 TPM, expressed genes of one cell"); axa.set_ylabel("Genes")
axa.set_title("Each cell is cut into six fixed bands")
axa.legend(loc="upper left", fontsize=7, ncol=6, handlelength=0.7, columnspacing=0.5, handletextpad=0.3, borderaxespad=0.1)
axa.annotate("set genes", xy=(ss.l.min(), -4), xytext=(-5.4, 45), fontsize=7, arrowprops=dict(arrowstyle="-", lw=0.5, color="#555555"))
for yi, coh in enumerate(["periphery", "core"]):
    left = 0
    for c in CN:
        w = sh[coh][c] * 100
        axb.barh(yi, w, left=left, color=ECC[c], height=0.62, lw=0)
        if w >= 9:
            axb.text(left + w / 2, yi, f"{c}\n{w:.0f}%", ha="center", va="center", fontsize=7, color=TXT[c], linespacing=1.0)
        left += w
axb.set_yticks([0, 1]); axb.set_yticklabels(["Periphery (Y)", "Core (X)"]); axb.set_xlim(0, 100); axb.set_ylim(-0.5, 1.5)
axb.set_xlabel("Share of the set's expressed\ngene–cell pairs (%)"); axb.set_title("Oxidative phosphorylation, 107 genes")
axc.axhline(0, color="#999999", lw=0.6)
axc.bar(range(6), pooled.values, color=[ECC[c] for c in CN], width=0.65, lw=0)
for i, c in enumerate(CN):
    axc.scatter(np.full(len(dd), i) + np.linspace(-0.15, 0.15, len(dd)), dd[c], s=10, color="black", zorder=3)
axc.set_xticks(range(6)); axc.set_xticklabels(CN); axc.set_ylabel("Core − periphery (% points)")
axc.set_title("It moves into HE4 in 4 of 4 patients"); axc.set_ylim(-8, 19)
axc.text(0.02, 0.97, "bars: pooled · dots: patients", transform=axc.transAxes, fontsize=7, color="#555555", va="top")
for i in range(len(r2)):
    for j in range(6):
        d = D[i, j]; y = len(r2) - 1 - i
        axd.add_patch(plt.Rectangle((j - 0.5, y - 0.5), 1, 1, fill=False, ec="#DDDDDD", lw=0.5))
        s_ = 0.9 * np.sqrt(abs(d) / scale)
        if s_ > 0.02:
            sg = np.sign(d)
            axd.add_patch(plt.Polygon([(j - s_ / 2, y - sg * s_ / 2), (j, y + sg * s_ / 2), (j + s_ / 2, y - sg * s_ / 2)],
                                      color="#B2182B" if sg > 0 else "#2166AC", lw=0))
    axd.text(6.7, len(r2) - 1 - i, f"{r2.fdr[i]:.2g}", ha="center", va="center", fontsize=7)
axd.text(6.7, len(r2) - 0.35, "FDR", ha="center", va="bottom", fontsize=7)
axd.set_xlim(-0.5, 7.2); axd.set_ylim(-0.5, len(r2) - 0.5)
axd.set_xticks(range(6)); axd.set_xticklabels(CN)
axd.set_yticks(range(len(r2))); axd.set_yticklabels([SHORT.get(t, t) for t in r2.term][::-1])
for sp in axd.spines.values():
    sp.set_visible(False)
axd.tick_params(length=0); axd.set_title("EC map: change per class")
axd.text(-0.62, -0.24, "red ▲ larger share in core · blue ▼ smaller · area ∝ change", transform=axd.transAxes, fontsize=7, color="#555555")
for ax, l, dx in zip([axa, axb, axc, axd], "abcd", [-0.2, -0.42, -0.26, -0.7]):
    letter(ax, l, dx)
fig.savefig(out / "fig_method_overview.png")
print("wrote", out / "fig_method_overview.png")
