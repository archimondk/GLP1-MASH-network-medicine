#!/usr/bin/env python3
"""Structure x Function dissociation figure + combined panel table.
x = leave-target-out proximity z (structural); y = functional opposition rho.
Exploratory n=6 panel; class = incretin/systemic vs non-incretin target-directed comparator."""
import csv, itertools
from pathlib import Path
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import spearmanr
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
                     "savefig.dpi": 300, "savefig.bbox": "tight", "font.family": "DejaVu Sans"})
D = str(Path(__file__).resolve().parent) + "/"
OUT = str(Path(__file__).resolve().parent.parent) + "/"     # project folder
rd = lambda p: list(csv.DictReader(open(p), delimiter="\t"))

prox = {r["drug"]: r for r in rd(D + "panel_proximity.tsv")}
func = {r["drug"]: r for r in rd(D + "panel_functional.tsv")}  # all 6 drugs, one uniform pipeline

# class: incretin/systemic vs non-incretin target-directed comparator (no 'systemic vs direct-hepatic' preclassification)
CLS = {"semaglutide": "incretin", "tirzepatide": "incretin",
       "obeticholic_acid": "comparator", "cenicriviroc": "comparator",
       "pioglitazone": "comparator", "resmetirom": "comparator"}
LABEL = {"semaglutide": "semaglutide", "tirzepatide": "tirzepatide", "obeticholic_acid": "obeticholic acid",
         "cenicriviroc": "cenicriviroc", "pioglitazone": "pioglitazone", "resmetirom": "resmetirom"}

rows = []
for d in func:
    if d not in prox: continue
    rows.append((d, CLS[d], float(prox[d]["z_LTO"]), float(func[d]["functional_rho"]), float(func[d]["sample_label_p"])))

with open(D + "panel_combined.tsv", "w", newline="") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["drug", "class", "prox_z", "prox_z_LTO", "func_rho", "func_sample_p", "func_dataset"])
    for d in func:
        if d not in prox: continue
        w.writerow([d, CLS[d], prox[d]["z"], prox[d]["z_LTO"], func[d]["functional_rho"],
                    func[d]["sample_label_p"], func[d]["dataset"]])

xs = np.array([r[2] for r in rows]); ys = np.array([r[3] for r in rows])
rho_ax = spearmanr(xs, ys)[0]
# exact two-sided permutation p (n<=8)
cnt = tot = 0
for perm in itertools.permutations(range(len(ys))):
    r = spearmanr(xs, ys[list(perm)])[0]; tot += 1
    if abs(r) >= abs(rho_ax) - 1e-9: cnt += 1
p_exact = cnt / tot
print(f"panel Spearman(prox_z_LTO, func_rho) = {rho_ax:+.3f}; exact two-sided perm p = {cnt}/{tot} = {p_exact:.4f}; n={len(rows)}")

fig, ax = plt.subplots(figsize=(8.2, 6.4))
RED, BLUE = "#C24A3E", "#3B6FB0"
ax.axhline(0, color="grey", lw=.8, ls="--"); ax.axvline(0, color="grey", lw=.8, ls="--")
for d, cls, x, y, p in rows:
    col = RED if cls == "incretin" else BLUE
    ax.scatter(x, y, s=150, color=col, edgecolor="black", linewidth=0.8, zorder=3, alpha=0.9)
    ax.annotate(LABEL[d], (x, y), textcoords="offset points", xytext=(8, 6), fontsize=9)
ax.set_xlabel("network non-proximity  →  (leave-target-out proximity z)")
ax.set_ylabel("functional opposition  →  (drug–vehicle vs disease Spearman ρ)")
ax.invert_yaxis()
ax.set_title("Exploratory MASH drug panel: structural vs functional evidence (n=6)", fontsize=11, fontweight="bold")
ax.text(0.98, 0.02, "network-distant + opposing", transform=ax.transAxes, ha="right", va="bottom", fontsize=7.5, color=RED)
from matplotlib.lines import Line2D
leg = [Line2D([0], [0], marker='o', color='w', markerfacecolor=RED, markeredgecolor='k', markersize=11, label='incretin / systemic agent'),
       Line2D([0], [0], marker='o', color='w', markerfacecolor=BLUE, markeredgecolor='k', markersize=11, label='non-incretin target-directed comparator')]
ax.legend(handles=leg, fontsize=8, frameon=False, loc="upper left")
ax.text(0.02, 0.02, f"Spearman(x,y)={rho_ax:+.2f}; exact two-sided p={p_exact:.3f} (n={len(rows)}, exploratory)",
        transform=ax.transAxes, fontsize=8, color="#333")
fig.tight_layout(); fig.savefig(OUT + "Fig7_structure_function_dissociation.png"); print("saved Fig7")
