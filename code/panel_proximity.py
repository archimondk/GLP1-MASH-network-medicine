#!/usr/bin/env python3
"""Structural axis of the multi-drug dissociation panel:
   proximity z and leave-target-out z for each candidate MASH drug vs the
   full curated MASH module. No new data required (targets are known)."""
import csv, gzip, random, importlib.util, pickle, os
from pathlib import Path
import numpy as np, networkx as nx
D = str(Path(__file__).resolve().parent) + "/"; os.chdir(D)
_P = importlib.util.spec_from_file_location("p23", "D6_MASH_NASH_P2_3_coexpression_integration.py")
p23 = importlib.util.module_from_spec(_P); _P.loader.exec_module(p23)
G = pickle.load(open("revision_modsens_graph.pkl", "rb"))[0]
pref2id = {}
with gzip.open("9606.protein.info.v12.0.txt.gz", "rt") as f:
    next(f)
    for l in f: c = l.rstrip("\n").split("\t"); pref2id[c[1]] = c[0]
to_ids = lambda syms: [pref2id[s] for s in syms if s in pref2id and pref2id[s] in G]
bins, node2bin, deg = p23.degree_bins(G)

def dist_to_set(S):
    SUP = "__S__"; G.add_node(SUP)
    for s in S:
        if s in G: G.add_edge(SUP, s)
    d = nx.single_source_shortest_path_length(G, SUP); G.remove_node(SUP)
    return {n: v - 1 for n, v in d.items() if n != SUP}

def proximity(T, d2S, n=1000, seed=42):
    T = [t for t in T if t in G]
    if not T: return None
    dc = float(np.mean([d2S.get(t, np.nan) for t in T]))
    rng = random.Random(seed); null = np.empty(n)
    for i in range(n):
        null[i] = np.nanmean([d2S.get(rng.choice(bins[node2bin[t]]), np.nan) for t in T])
    mu, sd = float(np.nanmean(null)), float(np.nanstd(null, ddof=1) or 1e-9)
    return round((dc - mu) / sd, 3), round(float((np.sum(null <= dc) + 1) / (n + 1)), 4)

# full curated module
mod_syms = [r["Gene"] for r in csv.DictReader(open("Additional_file_1_MASH_module_genes.tsv", encoding="utf-8"), delimiter="\t")]
S = set(to_ids(mod_syms))
d2S_full = dist_to_set(S)

PANEL = [
    # name, class, targets, expected, has_invivo_perturbation_hint
    ("resmetirom", "direct THR-β", ["THRB"], "direct"),
    ("obeticholic_acid", "direct FXR", ["NR1H4"], "direct"),
    ("pioglitazone", "direct PPARγ", ["PPARG"], "direct"),
    ("lanifibranor", "direct pan-PPAR", ["PPARA", "PPARD", "PPARG"], "direct"),
    ("elafibranor", "direct PPARα/δ", ["PPARA", "PPARD"], "direct"),
    ("firsocostat", "direct ACC", ["ACACA", "ACACB"], "direct"),
    ("aramchol", "direct SCD1", ["SCD"], "direct"),
    ("cenicriviroc", "direct CCR2/5", ["CCR2", "CCR5"], "direct"),
    ("selonsertib", "direct ASK1", ["MAP3K5"], "direct"),
    ("semaglutide", "systemic GLP-1", ["GLP1R"], "systemic"),
    ("tirzepatide", "systemic GLP-1/GIP", ["GLP1R", "GIPR"], "systemic"),
    ("empagliflozin", "systemic SGLT2", ["SLC5A2"], "systemic"),
    ("metformin", "systemic AMPK(ind.)", ["PRKAA1", "PRKAB1"], "systemic"),
    ("insulin", "reference INSR", ["INSR", "IGF1R"], "reference"),
]
rows = []
for name, cls, syms, exp in PANEL:
    T = to_ids(syms)
    if not T:
        rows.append((name, cls, ";".join(syms), "NA", "NA", "NA", "NA", exp, "unmapped")); continue
    z, p = proximity(T, d2S_full)
    S_lto = S - set(T)
    inmod = "yes" if any(t in S for t in T) else "no"
    d2S_lto = dist_to_set(S_lto) if inmod == "yes" else d2S_full
    zl, pl = proximity(T, d2S_lto)
    rows.append((name, cls, ";".join(syms), z, p, zl, pl, exp, inmod))

rows.sort(key=lambda r: (r[7], r[5] if isinstance(r[5], float) else 9))
print("%-17s%-19s%-14s%7s%7s%7s%7s %-9s%s" % ("drug", "class", "targets", "z", "p", "zLTO", "pLTO", "expect", "inmod"))
for r in rows:
    print("%-17s%-19s%-14s%7s%7s%7s%7s %-9s%s" % r)
with open("panel_proximity.tsv", "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["drug", "class", "targets", "z", "p", "z_LTO", "p_LTO", "expected", "target_in_module"])
    for r in rows: w.writerow(r)
print("[out] panel_proximity.tsv")
