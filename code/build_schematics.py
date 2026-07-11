#!/usr/bin/env python3
"""Schematic figures: Fig1 (framework overview) and Fig5 (indirect mechanism)."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

plt.rcParams.update({"font.family": "DejaVu Sans", "savefig.dpi": 300, "savefig.bbox": "tight"})
OUT = str(Path(__file__).resolve().parent.parent) + "/"
BLUE, TEAL, AMBER, RED, GREEN, GREY, DARK = "#3B6FB0", "#2A9D8F", "#E9A23B", "#C24A3E", "#4A9D6F", "#9AA0A6", "#33404A"


def box(ax, cx, cy, w, h, title, sub="", fc=BLUE, tc="white", fs=10, sfs=8):
    ax.add_patch(FancyBboxPatch((cx - w/2, cy - h/2), w, h, boxstyle="round,pad=0.02,rounding_size=1.2",
                                linewidth=0, facecolor=fc))
    if sub:
        ax.text(cx, cy + h*0.16, title, ha="center", va="center", color=tc, fontsize=fs, fontweight="bold")
        ax.text(cx, cy - h*0.22, sub, ha="center", va="center", color=tc, fontsize=sfs)
    else:
        ax.text(cx, cy, title, ha="center", va="center", color=tc, fontsize=fs, fontweight="bold")


def arrow(ax, x1, y1, x2, y2, color=DARK, lw=2, style="-|>", ls="-"):
    ax.annotate("", xy=(x2, y2), xytext=(x1, y1),
                arrowprops=dict(arrowstyle=style, color=color, lw=lw, linestyle=ls, shrinkA=2, shrinkB=2))


# ---------------- Figure 1 : framework overview ----------------
def fig1():
    fig, ax = plt.subplots(figsize=(12, 6.2)); ax.set_xlim(0, 100); ax.set_ylim(0, 62); ax.axis("off")
    heads = [("Inputs", 10), ("Modules", 30), ("Evidence lines", 51), ("Integration & validation", 72), ("Outcome", 92)]
    for t, x in heads:
        ax.text(x, 60, t, ha="center", fontsize=11, fontweight="bold", color=DARK)
    # col1 inputs
    for cy, t in [(48, "STRING v12 PPI"), (39, "GSE135251 human liver"), (30, "GSE294630 mouse sema"), (21, "Curated drug targets")]:
        box(ax, 10, cy, 18, 7, t, fc=GREY, fs=8.5)
    # col2 modules
    box(ax, 30, 42, 18, 10, "MASH disease module", "PPI + liver co-expression", fc=BLUE, fs=9)
    box(ax, 30, 27, 18, 10, "Drug-target modules", "GLP-1 / GIP + comparators", fc=BLUE, fs=9)
    # col3 evidence
    box(ax, 51, 47, 19, 9, "Network proximity", "Guney closest distance (P4)", fc=TEAL, fs=9)
    box(ax, 51, 34, 19, 9, "Transcriptomic reversal", "disease vs drug signature (P5)", fc=TEAL, fs=9)
    box(ax, 51, 21, 19, 9, "Mechanism explanation", "interpretable path (P6)", fc=TEAL, fs=9)
    # col4 integration
    box(ax, 72, 47, 20, 9, "Screening blind spot", "proximity-only vs function", fc=AMBER, tc=DARK, fs=8.2, sfs=6.6)
    box(ax, 72, 34, 20, 9, "Positive-control test", "AUROC 0.875 (P8)", fc=AMBER, tc=DARK, fs=9)
    box(ax, 72, 21, 20, 9, "Clinical concordance", "phase 3 trials (P9)", fc=AMBER, tc=DARK, fs=9)
    # col5 outcome
    box(ax, 90, 34, 16, 16, "Semaglutide case study", "clinically effective,\nnetwork-distant", fc=GREEN, fs=6.8, sfs=6.4)
    # arrows between column groups
    for y in (30,): arrow(ax, 19.2, 35, 20.8, 35)
    arrow(ax, 39.2, 34, 41.2, 34)
    arrow(ax, 60.7, 34, 61.8, 34)
    arrow(ax, 82.2, 34, 83.0, 34)
    fig.savefig(OUT + "Fig1_framework_overview.png"); plt.close(fig); print("Fig1 done")


# ---------------- Figure 5 : indirect mechanism ----------------
def fig5():
    fig, ax = plt.subplots(figsize=(11, 6.6)); ax.set_xlim(0, 100); ax.set_ylim(0, 74); ax.axis("off")
    ax.text(50, 71, "Semaglutide: network distance versus functional opposition", ha="center", fontsize=12.4, fontweight="bold", color=DARK)
    box(ax, 11, 55, 18, 10, "Semaglutide", "GLP-1RA", fc=BLUE, fs=9.5, sfs=7.8)
    box(ax, 32, 55, 15, 10, "target", "GLP1R", fc=TEAL, fs=9.5, sfs=8)
    arrow(ax, 20.2, 55, 24.3, 55)
    ax.text(50, 5, "Class-level proximity analysis also included tirzepatide and other GLP-1RAs;\n"
            "transcriptomic reversal was evaluated for semaglutide only.",
            ha="center", va="center", fontsize=7.8, color=GREY, style="italic")
    # routes
    arrow(ax, 39.7, 56, 43.5, 61, color=RED, ls=(0, (4, 3)))
    arrow(ax, 39.7, 54, 43.5, 45, color=GREEN)
    box(ax, 57, 61, 26, 12, "direct route - non-specific", "non-specific hub path;  z = +0.63 (ns)", fc=RED, fs=8.8, sfs=7.2)
    box(ax, 57, 44, 26, 12, "functional opposition", "primary p = 0.13; 72% up genes lowered", fc=GREEN, fs=8.8, sfs=6.6)
    # direct route blocked; functional route feeds programs
    ax.text(73, 57, "x", ha="center", va="center", fontsize=16, color=RED, fontweight="bold")
    arrow(ax, 70.2, 44, 75.5, 44, color=GREEN)
    # MASH programs box
    box(ax, 88, 40, 22, 34, "", fc=AMBER, tc=DARK)
    ax.text(88, 53, "MASH programs", ha="center", fontsize=9.5, fontweight="bold", color=DARK)
    ax.text(88, 50, "directionally lowered", ha="center", fontsize=7.4, color=DARK)
    for yy, t in [(46, "lipogenesis (FASN, SCD)"), (42, "inflammation (CCL2)"), (38, "fibrosis / matrix"),
                  (34, "bile acid synthesis"), (30, "oxidative / ER stress")]:
        ax.text(78.5, yy, "↓ " + t, ha="left", fontsize=7.8, color=DARK)
    arrow(ax, 88, 23, 88, 18, color=GREEN)
    box(ax, 88, 13, 22, 9, "MASH improvement", fc=GREEN, fs=9.5)
    fig.savefig(OUT + "Fig5_mechanism.png"); plt.close(fig); print("Fig5 done")
fig1(); fig5()
