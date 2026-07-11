#!/usr/bin/env python3
"""DESeq2 (PyDESeq2) signatures for GSE135251, design ~ disease_group (no demographic covariates in GEO)."""
import sys, csv
import numpy as np, pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

HGNC = "D6_MASH_NASH_P2_1_QC_results_package/hgnc_complete_set.txt"
contrast = sys.argv[1] if len(sys.argv) > 1 else "spectrum"

M = np.load("GSE135251_counts.npy")                     # genes x samples (int)
ensg = [l for l in open("GSE135251_genes.txt").read().split("\n") if l]
samples = [l for l in open("GSE135251_samples.txt").read().split("\n") if l]
grp = {r["GSM"]: r["group"] for r in csv.DictReader(open("GSE135251_sample_groups.tsv"), delimiter="\t")}
fib = {r["GSM"]: r["fibrosis_stage"] for r in csv.DictReader(open("GSE135251_sample_groups.tsv"), delimiter="\t")}

ctrl = [s for s in samples if grp.get(s) == "control"]
if contrast == "spectrum":
    case = [s for s in samples if grp.get(s) and grp[s] != "control"]
elif contrast == "NASH":
    case = [s for s in samples if str(grp.get(s)).startswith("NASH")]
elif contrast == "F3F4":
    case = [s for s in samples if fib.get(s) in ("3", "4")]
print(f"[{contrast}] case n={len(case)} ctrl n={len(ctrl)}")

pos = {s: i for i, s in enumerate(samples)}
use = case + ctrl
sub = M[:, [pos[s] for s in use]].T                     # samples x genes
gkeep = (sub >= 5).mean(0) >= 0.2
sub = sub[:, gkeep]; ens_k = [g for g, k in zip(ensg, gkeep) if k]
print(f"[genes] {sub.shape[1]}")
counts = pd.DataFrame(sub.astype(int), index=use, columns=ens_k)
meta = pd.DataFrame({"condition": ["case"] * len(case) + ["control"] * len(ctrl)}, index=use)
meta["condition"] = pd.Categorical(meta["condition"], ["control", "case"])

dds = DeseqDataSet(counts=counts, metadata=meta, design="~condition", quiet=True)
dds.deseq2()
st = DeseqStats(dds, contrast=["condition", "case", "control"], quiet=True)
st.summary()
res = st.results_df.dropna(subset=["padj"])

e2s = {}
for r in csv.DictReader(open(HGNC, encoding="utf-8"), delimiter="\t"):
    if r.get("ensembl_gene_id") and r.get("symbol"):
        e2s[r["ensembl_gene_id"].strip()] = r["symbol"].strip()
best = {}
for g, row in res.iterrows():
    s = e2s.get(g)
    if s and (s not in best or row["padj"] < best[s][2]):
        best[s] = (row["log2FoldChange"], row["pvalue"], row["padj"])
out = f"P5_MASH_signature_{contrast}_DESeq2.tsv"
up = dn = 0
with open(out, "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f, delimiter="\t"); w.writerow(["gene", "log2FC", "pvalue", "FDR", "direction"])
    for s, (l, p, q) in sorted(best.items()):
        d = "up" if (q < 0.05 and l >= 1) else "down" if (q < 0.05 and l <= -1) else "ns"
        up += d == "up"; dn += d == "down"
        w.writerow([s, round(float(l), 4), "%.3e" % p, "%.3e" % q, d])
print("[out] %s  UP=%d DOWN=%d" % (out, up, dn))
