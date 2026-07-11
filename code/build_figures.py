#!/usr/bin/env python3
"""Generate publication figures (Fig2, Fig3, Fig4, Fig6) from result TSVs."""
import csv
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

plt.rcParams.update({
    "font.size": 11, "axes.spines.top": False, "axes.spines.right": False,
    "axes.titlesize": 12, "axes.titleweight": "bold", "figure.dpi": 300,
    "savefig.dpi": 300, "savefig.bbox": "tight", "font.family": "DejaVu Sans",
})
OUT = str(Path(__file__).resolve().parent.parent) + "/"
D = OUT + "Date/"

BLUE, TEAL, AMBER, RED, GREY, GREEN = "#3B6FB0", "#2A9D8F", "#E9A23B", "#C24A3E", "#9AA0A6", "#4A9D6F"


def rd(path):
    return list(csv.DictReader(open(path, encoding="utf-8"), delimiter="\t"))


def count_core_in_lcc(path, tier_col, flag_col):
    n = 0
    for r in rd(path):
        if r.get(tier_col) == "Core_seed" and str(r.get(flag_col)).strip() == "True":
            n += 1
    return n


# ---------------- Figure 2 : module connectivity + co-expression rescue ----------------
def fig2():
    rows = rd(D + "D6_P2_3b_summary.tsv")
    dat = {(r["network"], r["module"]): r for r in rows}
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9, 4))

    groups = ["Full", "Core"]
    x = np.arange(len(groups)); w = 0.36
    obs_ppi = [int(dat[("PPI_only", g)]["LCC"]) for g in groups]
    obs_int = [int(dat[("PPI+liver_coexpr", g)]["LCC"]) for g in groups]
    null_ppi = [float(dat[("PPI_only", g)]["null_mean"]) for g in groups]
    null_int = [float(dat[("PPI+liver_coexpr", g)]["null_mean"]) for g in groups]
    sd_ppi = [float(dat[("PPI_only", g)]["null_sd"]) for g in groups]
    sd_int = [float(dat[("PPI+liver_coexpr", g)]["null_sd"]) for g in groups]

    ax1.bar(x - w/2, obs_ppi, w, color=BLUE, label="observed (PPI)")
    ax1.bar(x + w/2, obs_int, w, color=TEAL, label="observed (PPI + liver co-expr)")
    ax1.errorbar(x - w/2, null_ppi, yerr=sd_ppi, fmt="D", color="black", ms=4, capsize=3, lw=1, label="random null")
    ax1.errorbar(x + w/2, null_int, yerr=sd_int, fmt="D", color="black", ms=4, capsize=3, lw=1)
    for xi, g in zip(x, groups):
        p_ppi = float(dat[("PPI_only", g)]["p"]); p_int = float(dat[("PPI+liver_coexpr", g)]["p"])
        ax1.text(xi - w/2, int(dat[("PPI_only", g)]["LCC"]) + 2, f"p={p_ppi:.3f}", ha="center", fontsize=8)
        ax1.text(xi + w/2, int(dat[("PPI+liver_coexpr", g)]["LCC"]) + 2, f"p={p_int:.3f}", ha="center", fontsize=8)
    ax1.set_xticks(x); ax1.set_xticklabels(["Full module", "Core seeds"])
    ax1.set_ylabel("Largest connected component (genes)")
    ax1.set_title("a  Module connectivity")
    ax1.legend(fontsize=8, frameon=False, loc="upper right")

    core_ppi = count_core_in_lcc(D + "D6_P2_2_module_v1_2.tsv", "module_tier", "in_full_lcc")
    core_int = count_core_in_lcc(D + "D6_P2_3b_module_v1_4.tsv", "tier", "in_integrated_full_lcc")
    bars = ax2.bar(["PPI only", "PPI + liver\nco-expression"], [core_ppi, core_int], color=[BLUE, TEAL], width=0.55)
    for b, v in zip(bars, [core_ppi, core_int]):
        ax2.text(b.get_x() + b.get_width()/2, v + 0.4, f"{v}/26", ha="center", fontweight="bold")
    ax2.set_ylabel("Core genetic seeds in module LCC")
    ax2.set_ylim(0, 26); ax2.set_title("b  Genetic-core rescue")
    fig.tight_layout(); fig.savefig(OUT + "Fig2_module_connectivity.png"); plt.close(fig)
    print("Fig2 done", core_ppi, "->", core_int)


# ---------------- Figure 3 : network proximity ranking ----------------
def fig3():
    rows = [r for r in rd(D + "P4_proximity_results.tsv") if r["drug"] != "GLP1R_GIPR_signaling"]
    rows.sort(key=lambda r: float(r["z"]))
    names = [r["drug"].replace("_", " ") for r in rows]
    z = [float(r["z"]) for r in rows]
    glp = {"semaglutide", "tirzepatide", "liraglutide", "dulaglutide", "exenatide", "lixisenatide"}
    colors = []
    for r in rows:
        if float(r["z"]) < 0 and float(r["p"]) < 0.05:
            colors.append(GREEN)
        elif r["drug"] in glp:
            colors.append(RED)
        else:
            colors.append(GREY)
    fig, ax = plt.subplots(figsize=(7.2, 6))
    y = np.arange(len(names))
    ax.barh(y, z, color=colors)
    ax.axvline(0, color="black", lw=0.8)
    ax.set_yticks(y); ax.set_yticklabels(names, fontsize=9)
    ax.invert_yaxis()
    ax.set_xlabel("Proximity z-score  (negative = closer to MASH module)")
    ax.set_title("Network proximity of drug targets to the MASH module")
    for yi, r in zip(y, rows):
        if float(r["z"]) < 0 and float(r["p"]) < 0.05:
            ax.text(float(r["z"]) - 0.05, yi, "*", va="center", ha="right", fontsize=13, color=GREEN)
    leg = [Patch(color=GREEN, label="significantly proximal (p<0.05)"),
           Patch(color=RED, label="GLP-1 / GIP agonist"),
           Patch(color=GREY, label="other")]
    ax.legend(handles=leg, fontsize=8, frameon=True, loc="center left", bbox_to_anchor=(0.02, 0.42))
    fig.tight_layout(); fig.savefig(OUT + "Fig3_network_proximity.png"); plt.close(fig)
    print("Fig3 done")


# ---------------- Figure 4 : transcriptomic reversal ----------------
def fig4():
    rows = rd(D + "P5_reversal_results_genes.tsv")
    dx = np.array([float(r["disease_log2FC"]) for r in rows])
    dy = np.array([float(r["semaglutide_log2FC"]) for r in rows])
    up = np.array([r["disease_dir"] == "up" for r in rows])
    fig, ax = plt.subplots(figsize=(6.2, 5.6))
    xlim = (dx.min() - 0.5, dx.max() + 0.5); ylim = (dy.min() - 0.3, dy.max() + 0.3)
    ax.axhspan(ylim[0], 0, xmin=(0 - xlim[0]) / (xlim[1] - xlim[0]), xmax=1, color=GREEN, alpha=0.06)
    ax.axhspan(0, ylim[1], xmin=0, xmax=(0 - xlim[0]) / (xlim[1] - xlim[0]), color=GREEN, alpha=0.06)
    ax.scatter(dx[up], dy[up], s=14, color=RED, alpha=0.7, label="MASH up-regulated")
    ax.scatter(dx[~up], dy[~up], s=14, color=BLUE, alpha=0.7, label="MASH down-regulated")
    ax.axhline(0, color="grey", lw=0.7); ax.axvline(0, color="grey", lw=0.7)
    b, a = np.polyfit(dx, dy, 1)
    xs = np.array(xlim); ax.plot(xs, a + b * xs, color="black", lw=1.3, ls="--")
    ax.set_xlim(xlim); ax.set_ylim(ylim)
    ax.set_xlabel("MASH disease log2FC (NAFLD vs control)")
    ax.set_ylabel("Semaglutide log2FC (treated vs vehicle)")
    ax.set_title("Semaglutide reverses the MASH transcriptome")
    ax.text(0.03, 0.05, "Spearman r = -0.26\npermutation p = 5x10$^{-4}$\n70% of MASH-up genes lowered",
            transform=ax.transAxes, fontsize=9, va="bottom",
            bbox=dict(boxstyle="round", fc="white", ec="grey", alpha=0.9))
    ax.legend(fontsize=8, frameon=False, loc="upper right")
    fig.tight_layout(); fig.savefig(OUT + "Fig4_transcriptomic_reversal.png"); plt.close(fig)
    print("Fig4 done")


# ---------------- Figure 6 : fusion + validation ROC ----------------
def roc(scores, labels):
    order = np.argsort(-np.array(scores))
    s = np.array(scores)[order]; l = np.array(labels)[order]
    P = l.sum(); N = len(l) - P
    tpr = np.cumsum(l) / P; fpr = np.cumsum(1 - l) / N
    tpr = np.concatenate([[0], tpr]); fpr = np.concatenate([[0], fpr])
    auc = np.trapz(tpr, fpr)
    return fpr, tpr, auc


def fig6():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.5, 4.4))
    # panel a: integrated scorecard
    rows = rd(D + "P7_integrated_scorecard.tsv")
    rows.sort(key=lambda r: float(r["integrated"]))
    names = [r["drug"].replace("_", " ") for r in rows]
    integ = [float(r["integrated"]) for r in rows]
    cols = [RED if r["drug"] == "semaglutide" else GREY for r in rows]
    y = np.arange(len(names))
    ax1.barh(y, integ, color=cols)
    ax1.set_yticks(y); ax1.set_yticklabels(names, fontsize=8); ax1.invert_yaxis()
    ax1.set_xlabel("Integrated evidence score")
    ax1.set_title("a  Multi-evidence fusion")
    si = names.index("semaglutide")
    ax1.text(integ[si] + 0.01, si, "proximity-only rank 9/15\n-> rescued by reversal",
             va="center", fontsize=8, color=RED)
    # panel b: ROC
    vr = [r for r in rd(D + "P8_validation_results.tsv") if r["label"] in ("positive_direct", "negative")]
    scores = [-float(r["z"]) for r in vr]
    labels = [1 if r["label"] == "positive_direct" else 0 for r in vr]
    fpr, tpr, auc = roc(scores, labels)
    ax2.plot(fpr, tpr, color=TEAL, lw=2)
    ax2.plot([0, 1], [0, 1], ls="--", color="grey", lw=1)
    ax2.set_xlabel("False positive rate"); ax2.set_ylabel("True positive rate")
    ax2.set_title("b  Method validation (known MASH drugs)")
    ax2.text(0.55, 0.15, f"AUROC = {auc:.3f}\n8/9 recovered\n0/8 false positives",
             fontsize=9, bbox=dict(boxstyle="round", fc="white", ec="grey"))
    fig.tight_layout(); fig.savefig(OUT + "Fig6_fusion_validation.png"); plt.close(fig)
    print(f"Fig6 done  AUROC={auc:.3f}")


fig2(); fig3(); fig4(); fig6()
