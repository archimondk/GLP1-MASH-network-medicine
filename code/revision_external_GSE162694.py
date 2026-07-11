#!/usr/bin/env python3
"""Revision: external validation — build MASH signature from GSE162694 (independent cohort)."""
import gzip, csv
import numpy as np
from scipy.stats import ttest_ind

HGNC = "D6_MASH_NASH_P2_1_QC_results_package/hgnc_complete_set.txt"


def bh(p):
    p = np.asarray(p); n = len(p); o = np.argsort(p)
    r = p[o] * n / (np.arange(n) + 1); r = np.minimum.accumulate(r[::-1])[::-1]
    out = np.empty(n); out[o] = np.clip(r, 0, 1); return out


# sample -> fibrosis stage from series matrix (link via '548nashN' token in title)
lines = [l.rstrip("\n") for l in gzip.open("GSE162694_series_matrix.txt.gz", "rt")]
titles = [c.strip('"') for c in next(l for l in lines if l.startswith("!Sample_title")).split("\t")[1:]]
fib = None
for l in lines:
    if l.startswith("!Sample_characteristics") and "fibrosis stage" in l.lower():
        fib = [c.strip('"').split(": ", 1)[-1] for c in l.split("\t")[1:]]
colid2stage = {}
for t, s in zip(titles, fib):
    cid = t.split()[-1]           # e.g. '548nash1'
    colid2stage[cid] = s
from collections import Counter
print("stage distribution:", dict(Counter(colid2stage.values())))

# ENSG -> symbol
e2s = {}
for r in csv.DictReader(open(HGNC, encoding="utf-8"), delimiter="\t"):
    if r.get("ensembl_gene_id") and r.get("symbol"):
        e2s[r["ensembl_gene_id"].strip()] = r["symbol"].strip()

# counts
with gzip.open("GSE162694_raw_counts.csv.gz", "rt") as f:
    rd = csv.reader(f); hdr = next(rd)
    cols = [c.strip('"') for c in hdr[1:]]
    genes, mat = [], []
    for row in rd:
        if not row or not row[0]:
            continue
        genes.append(row[0].strip('"').split(".")[0])
        mat.append([float(x) for x in row[1:]])
X = np.array(mat)
sc = {}
for i, g in enumerate(genes):
    s = e2s.get(g)
    if s:
        sc[s] = sc.get(s, np.zeros(X.shape[1])) + X[i]
syms = sorted(sc); C = np.vstack([sc[s] for s in syms])
lib = C.sum(0); lib[lib == 0] = 1; cpm = C / lib * 1e6
keep = (cpm >= 1).mean(1) >= 0.3
logcpm = np.log2(cpm + 1)[keep]; syms = [s for s, k in zip(syms, keep) if k]

stages = [colid2stage.get(c, "?") for c in cols]
ctrl = [i for i, s in enumerate(stages) if "normal" in s.lower()]
nash = [i for i, s in enumerate(stages) if s in ("0", "1", "2", "3", "4")]
adv = [i for i, s in enumerate(stages) if s in ("3", "4")]
print(f"controls(normal)={len(ctrl)}  NASH(0-4)={len(nash)}  advanced(F3-F4)={len(adv)}")


def sig(case, ctrl, out):
    ca, co = logcpm[:, case], logcpm[:, ctrl]
    lfc = ca.mean(1) - co.mean(1)
    _, p = ttest_ind(ca, co, axis=1, equal_var=False); p = np.nan_to_num(p, nan=1.0); q = bh(p)
    up = dn = 0
    with open(out, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t"); w.writerow(["gene", "log2FC", "pvalue", "FDR", "direction"])
        for s, l, pp, qq in zip(syms, lfc, p, q):
            d = "up" if (qq < 0.05 and l >= 1) else "down" if (qq < 0.05 and l <= -1) else "ns"
            up += d == "up"; dn += d == "down"
            w.writerow([s, round(float(l), 4), f"{pp:.3e}", f"{qq:.3e}", d])
    print(f"[{out}] UP={up} DOWN={dn}")


sig(nash, ctrl, "P5_MASH_signature_ext_NASHvsControl.tsv")
sig(adv, ctrl, "P5_MASH_signature_ext_F3F4vsControl.tsv")
