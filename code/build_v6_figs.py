#!/usr/bin/env python3
"""v6 figures: Fig4 (DESeq2 reversal, 4-panel) and Fig6 (proximity ranking / semaglutide evidence profile / LTO ROC).
   Also writes Tier-1 all-drug fair-comparison table."""
import csv
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import spearmanr
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.titlesize": 11, "axes.titleweight": "bold", "savefig.dpi": 300,
                     "savefig.bbox": "tight", "font.family": "DejaVu Sans"})
OUT = str(Path(__file__).resolve().parent.parent) + "/"; D = OUT + "Date/"
BLUE, TEAL, AMBER, RED, GREY, GREEN = "#3B6FB0", "#2A9D8F", "#E9A23B", "#C24A3E", "#9AA0A6", "#4A9D6F"
rd = lambda p: list(csv.DictReader(open(p), delimiter="\t"))


def scatter(ax, path, title, ns=False):
    rows = rd(path)
    dx = np.array([float(r["disease_log2FC"]) for r in rows]); dy = np.array([float(r["semaglutide_log2FC"]) for r in rows])
    up = np.array([r["disease_dir"] == "up" for r in rows]); rho = spearmanr(dx, dy)[0]
    ax.axhline(0, color="grey", lw=.6); ax.axvline(0, color="grey", lw=.6)
    ax.scatter(dx[up], dy[up], s=8, color=RED, alpha=.55); ax.scatter(dx[~up], dy[~up], s=8, color=BLUE, alpha=.55)
    b, a = np.polyfit(dx, dy, 1); xs = np.array([dx.min(), dx.max()]); ax.plot(xs, a + b * xs, "--", color="black", lw=1.1)
    ax.set_xlabel("disease log2FC"); ax.set_ylabel("semaglutide log2FC")
    ax.set_title(title + f"\nsignature ρ = {rho:.2f}" + ("  (ns)" if ns else ""), fontsize=9.5)


# ---- Figure 4 (DESeq2) ----
fig, ax = plt.subplots(2, 2, figsize=(9, 8))
scatter(ax[0, 0], D + "P5_rev_spectrum_DESeq2_genes.tsv", "a  GSE135251 spectrum (DESeq2)")
scatter(ax[0, 1], D + "P5_rev_F3F4_DESeq2_genes.tsv", "b  GSE135251 advanced F3–F4 (DESeq2)")
scatter(ax[1, 0], D + "P5_rev_extF3F4_DESeq2_genes.tsv", "c  GSE162694 external F3–F4 (DESeq2)", ns=True)
axd = ax[1, 1]
lab = ["spectrum", "NASH", "F3–F4", "ext F3–F4", "ext NAS≥4"]
sig = [-0.221, -0.219, -0.226, -0.035, -0.132]; gw = [-0.148, -0.156, -0.185, -0.222, -0.324]
y = np.arange(len(lab)); h = .38
axd.barh(y - h/2, sig, h, color=[TEAL, TEAL, TEAL, GREY, GREY], label="signature ρ")
axd.barh(y + h/2, gw, h, color=[GREEN, GREEN, GREEN, GREEN, GREEN], label="genome-wide ρ")
axd.axvline(0, color="k", lw=.8); axd.set_yticks(y); axd.set_yticklabels(lab, fontsize=8); axd.invert_yaxis()
axd.set_xlabel("Spearman ρ (DESeq2)"); axd.set_title("d  reversal by contrast (DESeq2)", fontsize=9.5)
axd.legend(fontsize=7.5, frameon=False, loc="lower left")
axd.text(-0.03, 3, "sig-level ns", fontsize=7, color=GREY, va="center", ha="right")
fig.tight_layout(); fig.savefig(OUT + "Fig4_transcriptomic_reversal.png"); plt.close(fig); print("Fig4 done")


# ---- Figure 6 ----
def roc_pts(sc, lb):
    o = np.argsort(-np.array(sc)); lb = np.array(lb)[o]; P = lb.sum(); N = len(lb) - P
    return (np.concatenate([[0], np.cumsum(1 - lb) / N]), np.concatenate([[0], np.cumsum(lb) / P]),
            np.trapezoid(np.concatenate([[0], np.cumsum(lb) / P]), np.concatenate([[0], np.cumsum(1 - lb) / N])))

fig, ax = plt.subplots(1, 3, figsize=(14, 4.4))
# 6a proximity-only ranking (all drugs, shared evidence)
pr = [r for r in rd(D + "P4_proximity_results.tsv") if r["drug"] != "GLP1R_GIPR_signaling"]
pr.sort(key=lambda r: float(r["z"]))
names = [r["drug"].replace("_", " ") for r in pr]; z = [float(r["z"]) for r in pr]
glp = {"semaglutide", "tirzepatide", "liraglutide", "dulaglutide", "exenatide", "lixisenatide"}
cols = [GREEN if (float(r["z"]) < 0 and float(r["p"]) < .05) else RED if r["drug"] in glp else GREY for r in pr]
yb = np.arange(len(names)); ax[0].barh(yb, z, color=cols); ax[0].axvline(0, color="k", lw=.8)
ax[0].set_yticks(yb); ax[0].set_yticklabels(names, fontsize=7.5); ax[0].invert_yaxis()
ax[0].set_xlabel("proximity z"); ax[0].set_title("a  Tier 1: all-drug proximity ranking")
# 6b semaglutide evidence profile
dom = ["Network proximity", "Discovery reversal", "Advanced-fibrosis reversal",
       "External cohort (genome-wide/direction)", "Clinical / regulatory"]
supp = [0.0, 0.5, 0.5, 0.5, 1.0]
scol = [RED, AMBER, AMBER, AMBER, GREEN]
note = ["z=+0.63 (ns); robust to module definition", "ρ=−0.22; sample-label p=0.13 (trend)",
        "ρ=−0.23; sample-label p=0.12 (trend)",
        "F3–F4 p=0.08; NAS≥4 p=0.005; 74% up-genes ↓", "FDA-approved 2025; ESSENCE ph3 +"]
yy = np.arange(len(dom))[::-1]
ax[1].barh(yy, supp, color=scol, height=.5)
ax[1].set_yticks(yy); ax[1].set_yticklabels(dom, fontsize=8)
ax[1].set_xlim(0, 1.05); ax[1].set_xticks([0, 0.5, 1]); ax[1].set_xticklabels(["none", "partial", "support"], fontsize=8)
ax[1].set_title("b  Tier 2: semaglutide evidence profile")
for yi, n in zip(yy, note):
    ax[1].text(0.02, yi - 0.32, n, fontsize=6.8, color="#333")
# 6c LTO ROC
lt = [r for r in rd(D + "revision_P8_LTO.tsv") if r["label"] in ("positive_direct", "negative")]
lb = [1 if r["label"] == "positive_direct" else 0 for r in lt]
f1, t1, a1 = roc_pts([-float(r["z_LTO"]) for r in lt], lb)
f0, t0, a0 = roc_pts([-float(r["z_orig"]) for r in lt], lb)
ax[2].plot(f1, t1, color=TEAL, lw=2, label=f"leave-target-out ({a1:.3f})")
ax[2].plot(f0, t0, color=GREY, lw=1.2, ls="--", label=f"uncorrected ({a0:.3f})")
ax[2].plot([0, 1], [0, 1], ls=":", color="grey", lw=1)
ax[2].set_xlabel("false positive rate"); ax[2].set_ylabel("true positive rate")
ax[2].set_title("c  positive-control ROC (primary = LTO)")
ax[2].legend(fontsize=7.5, loc="lower right", frameon=False)
ax[2].text(.4, .12, "AUROC 0.875 (95% CI 0.57–1.00)\nperm p=0.004; PR-AUC 0.79\n9 positive, 8 negative",
           fontsize=7.2, bbox=dict(boxstyle="round", fc="white", ec="grey"))
fig.tight_layout(); fig.savefig(OUT + "Fig6_fusion_validation.png"); plt.close(fig); print("Fig6 done")


# ---- Tier-1 all-drug comparison table ----
lto = {r["drug"]: r for r in rd(D + "revision_P8_LTO.tsv")}
p4 = {r["drug"]: r for r in rd(D + "P4_proximity_results.tsv")}
tg = {}
for r in rd(D + "P3_drug_targets_mapped.tsv"):
    tg.setdefault(r["drug"], []).append(r["target_symbol"])
with open(D + "Tier1_all_drug_comparison.tsv", "w", newline="") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["drug", "targets", "n_targets", "targets_in_module", "proximity_z", "proximity_p", "LTO_z", "LTO_p"])
    for d in sorted(p4):
        if d == "GLP1R_GIPR_signaling": continue
        L = lto.get(d, {}); P = p4[d]
        w.writerow([d, ";".join(tg.get(d, [])), len(tg.get(d, [])),
                    "yes" if (L.get("targets_in_module", "-") not in ("-", "")) else "no",
                    P["z"], P["p"], L.get("z_LTO", ""), L.get("p_LTO", "")])
print("Tier1 table done")
