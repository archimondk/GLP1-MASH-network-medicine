#!/usr/bin/env python3
"""Revision: covariate-adjusted (age+sex) limma-voom-style DE for GSE162694 external validation."""
import sys, gzip, csv
import numpy as np
from scipy.stats import t as tdist

HGNC = "D6_MASH_NASH_P2_1_QC_results_package/hgnc_complete_set.txt"
contrast = sys.argv[1] if len(sys.argv) > 1 else "F3F4_vs_nonfib"

lines = [l.rstrip("\n") for l in gzip.open("GSE162694_series_matrix.txt.gz", "rt")]
def char(key):
    for l in lines:
        if l.startswith("!Sample_characteristics") and key in l.lower():
            return [c.strip('"').split(": ", 1)[-1] for c in l.split("\t")[1:]]
def ff(x):
    try: return float(x)
    except ValueError: return float("nan")
titles = [c.strip('"') for c in next(l for l in lines if l.startswith("!Sample_title")).split("\t")[1:]]
cid = [t.split()[-1] for t in titles]
stage = dict(zip(cid, char("fibrosis stage"))); nas = dict(zip(cid, [ff(x) for x in char("nas score")]))
age = dict(zip(cid, [ff(x) for x in char("age")])); sex = dict(zip(cid, char("sex")))
grp = lambda c: "normal" if "normal" in stage[c].lower() else "F" + stage[c]

if contrast == "F3F4_vs_nonfib":
    case = [c for c in cid if grp(c) in ("F3", "F4")]; ctrl = [c for c in cid if grp(c) in ("normal", "F0")]
elif contrast == "F3_vs_nonfib":
    case = [c for c in cid if grp(c) == "F3"]; ctrl = [c for c in cid if grp(c) in ("normal", "F0")]
elif contrast == "NAS4_vs_normal":
    case = [c for c in cid if nas[c] >= 4]; ctrl = [c for c in cid if grp(c) == "normal"]
valid = lambda c: (not np.isnan(age[c])) and sex[c] not in ("", "NA", "na")
case = [c for c in case if valid(c)]; ctrl = [c for c in ctrl if valid(c)]
print(f"[{contrast}] case={len(case)} ctrl={len(ctrl)} (age+sex adjusted)")

with gzip.open("GSE162694_raw_counts.csv.gz", "rt") as f:
    rd = csv.reader(f); hdr = [c.strip('"') for c in next(rd)][1:]
    ens, mat = [], []
    for row in rd:
        if row and row[0]:
            ens.append(row[0].strip('"').split(".")[0]); mat.append([float(x) for x in row[1:]])
X = np.array(mat); pos = {c: i for i, c in enumerate(hdr)}
samples = case + ctrl; idx = [pos[c] for c in samples]
sub = X[:, idx]                                        # genes x samples
lib = sub.sum(0); lib[lib == 0] = 1
cpm = sub / lib * 1e6
keep = (cpm >= 1).mean(1) >= 0.3
Y = np.log2(cpm[keep] + 1); ens_k = [g for g, k in zip(ens, keep) if k]   # genes x samples

# design: intercept, age(centered), sex(0/1), condition(0/1 case)
a = np.array([age[c] for c in samples]); a = a - a.mean()
sx = np.array([1.0 if sex[c].lower().startswith("m") else 0.0 for c in samples])
cond = np.array([1.0] * len(case) + [0.0] * len(ctrl))
D = np.column_stack([np.ones(len(samples)), a, sx, cond]); ci = 3
DtDi = np.linalg.inv(D.T @ D)
Beta = (Y @ D) @ DtDi                                  # genes x 4
R = Y - Beta @ D.T
dof = len(samples) - D.shape[1]
sigma2 = (R ** 2).sum(1) / dof
se = np.sqrt(sigma2 * DtDi[ci, ci])
lfc = Beta[:, ci]; tval = lfc / se
pval = 2 * tdist.sf(np.abs(tval), dof)
# BH
o = np.argsort(pval); q = pval[o] * len(pval) / (np.arange(len(pval)) + 1)
q = np.minimum.accumulate(q[::-1])[::-1]; fdr = np.empty(len(pval)); fdr[o] = np.clip(q, 0, 1)

e2s = {}
for r in csv.DictReader(open(HGNC, encoding="utf-8"), delimiter="\t"):
    if r.get("ensembl_gene_id") and r.get("symbol"):
        e2s[r["ensembl_gene_id"].strip()] = r["symbol"].strip()
best = {}
for i, g in enumerate(ens_k):
    s = e2s.get(g)
    if s and (s not in best or fdr[i] < best[s][2]):
        best[s] = (lfc[i], pval[i], fdr[i])
out = f"P5_MASH_signature_ext_{contrast}_adj.tsv"
up = dn = 0
with open(out, "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f, delimiter="\t"); w.writerow(["gene", "log2FC", "pvalue", "FDR", "direction"])
    for s, (l, p, qq) in sorted(best.items()):
        d = "up" if (qq < 0.05 and l >= 1) else "down" if (qq < 0.05 and l <= -1) else "ns"
        up += d == "up"; dn += d == "down"
        w.writerow([s, round(float(l), 4), "%.3e" % p, "%.3e" % qq, d])
print("[out] %s  UP=%d DOWN=%d" % (out, up, dn))
