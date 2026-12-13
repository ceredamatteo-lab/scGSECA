"""Cancer application figure: scGSECA with MSigDB Hallmark sets on Smart-seq2 tumour sets.

    python3 Scripts/figures/cancer_application_figure.py <hallmark_all.csv> <cancer_per_donor.csv> [out_dir]

hallmark_all.csv: run_hallmark.R output; cancer_per_donor.csv: Scripts/figures/cancer_per_donor.R output.
Every shift is drawn as tumour minus the other tissue (T cells) or as the first named state minus the second (KP lung).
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

CN = ["LE", "ME", "HE1", "HE2", "HE3", "HE4"]
ECC = {"LE": "#2F356E", "ME": "#EFE663", "HE1": "#EED394", "HE2": "#D9A75B", "HE3": "#C68968", "HE4": "#A04143"}
# (app, contrast as run, sign that makes it "tumour − other" / "first state − second", label)
COLS = []
for study, tum in [("nsclc", "tumour"), ("crc", "tumour")]:
    for sub, lab in [("cd8", "CD8"), ("cd4", "CD4"), ("treg", "Treg")]:
        COLS += [(f"{study}_{sub}", f"blood_vs_{tum}", -1, f"{lab} T vs B"), (f"{study}_{sub}", f"normal_vs_{tum}", -1, f"{lab} T vs N")]
for sub, lab in [("cd8", "CD8"), ("cd4", "CD4"), ("nk", "NK"), ("mac", "Mφ")]:
    COLS += [(f"hcc_{sub}", "blood_vs_tumor", -1, f"{lab} T vs B"), (f"hcc_{sub}", "normal_vs_tumor", -1, f"{lab} T vs N")]
COLS += [("kp_lung", "AT2_like_vs_HPCS", -1, "HPCS vs AT2-like"), ("kp_lung", "AT1_like_vs_HPCS", -1, "HPCS vs AT1-like"),
         ("kp_lung", "AT1_like_vs_AT2_like", 1, "AT1- vs AT2-like")]
GROUPS = [("NSCLC T cells", 0, 6), ("CRC T cells", 6, 12), ("HCC immune", 12, 20), ("KP mouse lung", 20, 23)]
B = [("nsclc_cd8", "IFN-γ resp. · NSCLC CD8"), ("crc_cd8", "IFN-γ resp. · CRC CD8"), ("hcc_cd8", "IFN-γ resp. · HCC CD8"),
     ("kp_lung", "EMT · KP HPCS vs AT2-like")]
B_FDR = {"nsclc_cd8": ("blood_vs_tumour", "INTERFERON_GAMMA_RESPONSE"), "crc_cd8": ("blood_vs_tumour", "INTERFERON_GAMMA_RESPONSE"),
         "hcc_cd8": ("blood_vs_tumor", "INTERFERON_GAMMA_RESPONSE"), "kp_lung": ("AT2_like_vs_HPCS", "EPITHELIAL_MESENCHYMAL_TRANSITION")}


def nice(s):
    s = re.sub(r"\bdn\b", "down", s.replace("_", " ").lower()).replace("dna", "DNA")
    for a, b in [("e2f", "E2F"), ("g2m", "G2M"), ("myc", "MYC"), ("kras", "KRAS"), ("tnfa", "TNFα"), ("nfkb", "NF-κB"),
                 ("wnt beta catenin", "WNT/β-catenin"), ("il2 stat5", "IL2–STAT5"), ("il6 jak stat3", "IL6–JAK–STAT3"),
                 ("tgf beta", "TGF-β"), ("mtorc1", "mTORC1"), ("pi3k akt mtor", "PI3K–AKT–mTOR"), ("uv ", "UV "), ("p53", "p53"),
                 ("epithelial mesenchymal transition", "EMT"), ("interferon", "IFN"), ("reactive oxygen species", "ROS")]:
        s = s.replace(a, b)
    return s[0].upper() + s[1:]


def make(hallmark_csv, per_donor_csv, out_dir, min_cols=3):
    A = pd.read_csv(hallmark_csv); P = pd.read_csv(per_donor_csv)
    A["set"] = A["set"].str.replace("HALLMARK_", "")
    plt.rcParams.update({"font.size": 9, "axes.titlesize": 9, "axes.labelsize": 9, "legend.fontsize": 8, "xtick.labelsize": 7,
                         "ytick.labelsize": 7, "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False,
                         "savefig.dpi": 400, "savefig.bbox": "tight", "pdf.fonttype": 42})
    sub = pd.concat([A[(A.app == a) & (A.contrast == c)].assign(col=i, s=A["shift"] * sg) for i, (a, c, sg, _) in enumerate(COLS)])
    nd = sub.groupby("col").n_donors.max()
    cols = [i for i in range(len(COLS)) if nd.get(i, 0) >= 3]                # the >= 3-donor rule of the first figure
    pos = {c: j for j, c in enumerate(cols)}
    sub = sub[sub.col.isin(cols)].assign(col=lambda d: d.col.map(pos))
    nd = {pos[c]: nd[c] for c in cols}; labels = [COLS[c][3] for c in cols]
    groups = [(n, min(pos[c] for c in cols if lo <= c < hi), max(pos[c] for c in cols if lo <= c < hi) + 1) for n, lo, hi in GROUPS]
    nsig = sub.assign(sig=sub.fdr <= 0.05).groupby("set").sig.sum()
    keep = nsig[nsig >= min_cols].index
    order = (sub[sub.set.isin(keep)].groupby("set").s.mean().sort_values(ascending=False).index.tolist())
    ri = {s: i for i, s in enumerate(order)}
    norm = TwoSlopeNorm(vcenter=0, vmin=-0.8, vmax=0.8); cmap = mpl.colormaps["RdBu_r"]
    rng = np.random.default_rng(1)

    fig = plt.figure(figsize=(7.2, 9.0))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.9, 1], hspace=0.5, wspace=0.95, left=0.27, right=0.86, top=0.86, bottom=0.05)
    axa = fig.add_subplot(gs[0, :]); axb = fig.add_subplot(gs[1, 0]); axc = fig.add_subplot(gs[1, 1])
    for _, r in sub[sub.set.isin(order)].iterrows():
        sig = r.fdr <= 0.05
        axa.scatter(r.col, ri[r.set], s=26 if sig else 6, color=cmap(norm(np.clip(r.s, -0.8, 0.8))),
                    edgecolors="black" if sig else "none", linewidths=0.5, zorder=2)
    axa.set_yticks(range(len(order))); axa.set_yticklabels([nice(s) for s in order]); axa.set_ylim(len(order) - 0.5, -0.5)
    axa.set_xticks(range(len(labels))); axa.set_xticklabels([f"{l} ({nd[i]})" for i, l in enumerate(labels)], rotation=90)
    axa.xaxis.tick_top(); axa.tick_params(length=0)
    for sp in axa.spines.values():
        sp.set_visible(False)
    axa.set_xlim(-0.6, len(labels) - 0.4)
    for name, lo, hi in groups:
        if lo > 0:
            axa.axvline(lo - 0.5, color="#BBBBBB", lw=0.6, zorder=0)
        axa.text((lo + hi - 1) / 2, len(order) - 0.5 + 0.6, name, ha="center", va="top", fontsize=8)
    y0 = axa.get_position().y0
    cax = fig.add_axes([0.27, y0 - 0.052, 0.18, 0.007])
    cb = fig.colorbar(mpl.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax, orientation="horizontal", ticks=[-0.8, 0, 0.8])
    cb.set_label("shift: tumour − other  ·  first state − second", fontsize=7)
    fig.text(0.52, y0 - 0.049, f"outlined: FDR ≤ 0.05; sets significant\nin ≥ {min_cols} contrasts; (n) = donors", fontsize=7, va="center")

    for i, (a, lab) in enumerate(B):
        v = P[P.app == a]["shift"].values
        con, st = B_FDR[a]; f = A[(A.app == a) & (A.contrast == con) & (A.set == st)].fdr.iloc[0]
        axb.scatter(v, np.full(len(v), i) + rng.uniform(-0.15, 0.15, len(v)), s=12, color="#B2182B" if v.mean() > 0 else "#2166AC",
                    alpha=0.75, lw=0)
        axb.plot([np.mean(v)] * 2, [i - 0.3, i + 0.3], color="black", lw=1.3)
        axb.text(1.04, i, f"{(v > 0).sum()}/{len(v)}  {f:.2g}", fontsize=7, va="center", ha="left", transform=axb.get_yaxis_transform(),
                 color="black" if f <= 0.05 else "#999999")
    axb.text(1.04, -0.9, "donors  FDR", fontsize=7, va="center", ha="left", transform=axb.get_yaxis_transform())
    axb.axvline(0, color="#999999", lw=0.6)
    axb.set_yticks(range(len(B))); axb.set_yticklabels([b[1] for b in B]); axb.set_ylim(len(B) - 0.5, -1.3)
    axb.set_xlabel("shift per donor (tumour − blood; HPCS − AT2-like)"); axb.set_title("Pre-stated controls, donor by donor", loc="left")

    kp = A[(A.app == "kp_lung") & (A.contrast == "AT2_like_vs_HPCS")].set_index("set")
    for k, (s, off, lab) in enumerate([("EPITHELIAL_MESENCHYMAL_TRANSITION", -0.2, "EMT"), ("MYC_TARGETS_V1", 0.2, "MYC targets v1")]):
        d = -kp.loc[s, [f"delta_{c}" for c in CN]].values.astype(float) * 100
        axc.bar(np.arange(6) + off, d, width=0.38, color=[ECC[c] for c in CN], edgecolor="#444444" if k == 0 else "white", lw=0.8,
                hatch=None if k == 0 else "////", label=f"{lab} (shift {-kp.loc[s, 'shift']:+.2f}, FDR {kp.loc[s, 'fdr']:.2g})")
    axc.axhline(0, color="#999999", lw=0.6); axc.set_xticks(range(6)); axc.set_xticklabels(CN)
    axc.set_ylabel("HPCS − AT2-like (% points)"); axc.set_title("KP lung: where the change sits", loc="left")
    axc.set_ylim(-3.5, 14); axc.legend(loc="upper left", fontsize=7, borderaxespad=0.1)
    for ax, l in [(axb, "b"), (axc, "c")]:
        ax.text(-0.02, 1.12, l, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom", ha="right")
    fig.text(0.0, 0.995, "a", fontsize=10, fontweight="bold", va="top")
    out = Path(out_dir); out.mkdir(parents=True, exist_ok=True)
    fig.savefig(out / "fig_applications_cancer.png")
    return fig


if __name__ == "__main__":
    out = sys.argv[3] if len(sys.argv) > 3 else Path(__file__).resolve().parents[2] / "Results/figures"
    make(sys.argv[1], sys.argv[2], out)
    print("wrote", Path(out) / "fig_applications_cancer.png")
