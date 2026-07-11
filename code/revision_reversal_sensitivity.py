#!/usr/bin/env python3
"""Revision: reversal sensitivity — up/down separate, one-to-one orthologs, GSEA-style."""
import gzip, csv, random
import numpy as np
from scipy.stats import spearmanr, mannwhitneyu

DRUG = "GSE294630_processed_file.tsv.gz"
ORTHO = "MRK_ENSEMBL.rpt.txt"
SIG = "P5_MASH_signature.tsv"
SEMA = set("41 87 65 91 83 57 47 39 59 55 69 53 95 93 45 43 67 71 81 75 89 63 73 37 49".split())
VEH = set("50 42 40 80 58 72 66 82 78 84 76 74 60 92 44 68 64 94 56 46 36 62 86 52 38 54 88".split())


def perm_p(dvs, gvs, r_obs, n=2000):
    rng = random.Random(0); idx = list(range(len(gvs))); c = 0
    for _ in range(n):
        rng.shuffle(idx)
        if spearmanr(dvs, gvs[idx])[0] <= r_obs: c += 1
    return (c + 1) / (n + 1)


# drug log2FC (mouse ENSMUSG)
with gzip.open(DRUG, "rt") as f:
    r = csv.reader(f, delimiter="\t"); h = next(r); cols = h[1:]
    si = [i for i, c in enumerate(cols) if c in SEMA]; vi = [i for i, c in enumerate(cols) if c in VEH]
    genes, mat = [], []
    for row in r:
        if row and row[0]:
            genes.append(row[0]); mat.append([float(x) if x else 0.0 for x in row[1:]])
X = np.array(mat); lib = X.sum(0); lib[lib == 0] = 1; cpm = X / lib * 1e6
logcpm = np.log2(cpm + 1)
keep = (cpm[:, si + vi] >= 1).mean(1) >= 0.5
lfc = logcpm[:, si].mean(1) - logcpm[:, vi].mean(1)
ens = [g.split(".")[0] for g in genes]
drug = {ens[i]: lfc[i] for i in range(len(genes)) if keep[i]}

# ENSMUSG -> mouse symbol; track human-symbol cardinality (one-to-one)
e2s = {}
for line in open(ORTHO, encoding="utf-8"):
    p = line.rstrip("\n").split("\t")
    if len(p) >= 2:
        en = next((x for x in p if x.startswith("ENSMUSG")), None)
        if en: e2s[en] = p[1].upper()
h2mouse = {}
for en, sym in e2s.items():
    if en in drug:
        h2mouse.setdefault(sym, []).append(en)
hdrug = {h: float(np.mean([drug[e] for e in ms])) for h, ms in h2mouse.items()}
one2one = {h for h, ms in h2mouse.items() if len(ms) == 1}

# disease signature
dis, sd = {}, {}
for row in csv.DictReader(open(SIG, encoding="utf-8"), delimiter="\t"):
    dis[row["gene"]] = float(row["log2FC"]); sd[row["gene"]] = row["direction"]

sig = [g for g in dis if g in hdrug and sd[g] in ("up", "down")]
dvs = np.array([dis[g] for g in sig]); gvs = np.array([hdrug[g] for g in sig])
r_all, _ = spearmanr(dvs, gvs); p_all = perm_p(dvs, gvs, r_all)

# one-to-one
sig1 = [g for g in sig if g in one2one]
d1 = np.array([dis[g] for g in sig1]); g1 = np.array([hdrug[g] for g in sig1])
r1, _ = spearmanr(d1, g1); p1 = perm_p(d1, g1, r1)

# up / down separate: mean drug lfc + one-sided sign test vs 0
up = [hdrug[g] for g in sig if sd[g] == "up"]; dn = [hdrug[g] for g in sig if sd[g] == "down"]
up_mean, dn_mean = float(np.mean(up)), float(np.mean(dn))
up_frac_neg = float(np.mean([x < 0 for x in up])); dn_frac_pos = float(np.mean([x > 0 for x in dn]))

# GSEA-style: are disease-up genes' drug-lfc lower than disease-down genes' drug-lfc?
U, p_mwu = mannwhitneyu(up, dn, alternative="less")

out = [
    ("signature_genes", len(sig)),
    ("spearman_all_perm_p", f"{r_all:.3f} (p={p_all:.4f})"),
    ("one_to_one_genes", len(sig1)),
    ("spearman_1to1_perm_p", f"{r1:.3f} (p={p1:.4f})"),
    ("disease_up_mean_drug_lfc", round(up_mean, 3)),
    ("disease_down_mean_drug_lfc", round(dn_mean, 3)),
    ("disease_up_frac_lowered", round(up_frac_neg, 3)),
    ("disease_down_frac_raised", round(dn_frac_pos, 3)),
    ("MannWhitney_up_vs_down_p", f"{p_mwu:.2e}"),
]
with open("revision_reversal_sensitivity.tsv", "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f, delimiter="\t"); w.writerow(["metric", "value"])
    for k, v in out: w.writerow([k, v])
print("[out] revision_reversal_sensitivity.tsv")
for k, v in out: print(f"  {k:32} {v}")
