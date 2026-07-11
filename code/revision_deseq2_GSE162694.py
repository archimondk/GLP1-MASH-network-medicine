#!/usr/bin/env python3
"""Revision: DESeq2 external signatures from GSE162694 with age+sex adjustment."""
import sys, gzip, csv
import numpy as np, pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

HGNC = "D6_MASH_NASH_P2_1_QC_results_package/hgnc_complete_set.txt"
contrast = sys.argv[1] if len(sys.argv) > 1 else "F3F4_vs_nonfib"

# --- metadata from series matrix (link via 548nashN token) ---
lines = [l.rstrip("\n") for l in gzip.open("GSE162694_series_matrix.txt.gz", "rt")]
def char(key):
    for l in lines:
        if l.startswith("!Sample_characteristics") and key in l.lower():
            return [c.strip('"').split(": ", 1)[-1] for c in l.split("\t")[1:]]
titles = [c.strip('"') for c in next(l for l in lines if l.startswith("!Sample_title")).split("\t")[1:]]
cid = [t.split()[-1] for t in titles]
def ff(x):
    try:
        return float(x)
    except ValueError:
        return float("nan")
stage = dict(zip(cid, char("fibrosis stage")))
nas = dict(zip(cid, [ff(x) for x in char("nas score")]))
age = dict(zip(cid, [ff(x) for x in char("age")]))
sex = dict(zip(cid, char("sex")))

def grp(c):
    s = stage[c]
    return "normal" if "normal" in s.lower() else "F" + s
def case_ctrl(name):
    if name == "F3F4_vs_nonfib":
        case = [c for c in cid if grp(c) in ("F3", "F4")]
        ctrl = [c for c in cid if grp(c) in ("normal", "F0")]
    elif name == "F3_vs_nonfib":
        case = [c for c in cid if grp(c) == "F3"]
        ctrl = [c for c in cid if grp(c) in ("normal", "F0")]
    elif name == "NAS4_vs_normal":
        case = [c for c in cid if nas[c] >= 4]
        ctrl = [c for c in cid if grp(c) == "normal"]
    return case, ctrl
case, ctrl = case_ctrl(contrast)
valid = lambda c: (not np.isnan(age[c])) and sex[c] not in ("", "NA", "na")
case = [c for c in case if valid(c)]; ctrl = [c for c in ctrl if valid(c)]
print(f"[{contrast}] case n={len(case)}  ctrl n={len(ctrl)} (covariate-complete)")

# --- counts ---
with gzip.open("GSE162694_raw_counts.csv.gz", "rt") as f:
    rd = csv.reader(f); hdr = [c.strip('"') for c in next(rd)][1:]
    ens, mat = [], []
    for row in rd:
        if row and row[0]:
            ens.append(row[0].strip('"').split(".")[0])
            mat.append([int(float(x)) for x in row[1:]])
X = np.array(mat)                                   # genes x samples
colpos = {c: i for i, c in enumerate(hdr)}
samples = case + ctrl
idx = [colpos[c] for c in samples]
sub = X[:, idx].T                                   # samples x genes
gkeep = (sub >= 10).mean(0) >= 0.5
sub = sub[:, gkeep]; ens_k = [g for g, k in zip(ens, gkeep) if k]
print(f"[genes] kept {sub.shape[1]} expressed genes")
counts = pd.DataFrame(sub, index=samples, columns=ens_k)
meta = pd.DataFrame({"condition": ["case"] * len(case) + ["control"] * len(ctrl),
                     "age": [age[c] for c in samples], "sex": [sex[c] for c in samples]}, index=samples)
meta["condition"] = pd.Categorical(meta["condition"], ["control", "case"])
meta["sex"] = pd.Categorical(meta["sex"])

dds = DeseqDataSet(counts=counts, metadata=meta, design="~age+sex+condition", quiet=True)
dds.deseq2()
st = DeseqStats(dds, contrast=["condition", "case", "control"], quiet=True)
st.summary()
res = st.results_df.dropna(subset=["padj"])
print(f"[deseq2] tested {len(res)} genes; DE(padj<0.05,|lfc|>=1): {((res.padj<0.05)&(res.log2FoldChange.abs()>=1)).sum()}")

# --- ENSG -> symbol; write signature (keep min-padj per symbol) ---
e2s = {}
for r in csv.DictReader(open(HGNC, encoding="utf-8"), delimiter="\t"):
    if r.get("ensembl_gene_id") and r.get("symbol"):
        e2s[r["ensembl_gene_id"].strip()] = r["symbol"].strip()
best = {}
for g, row in res.iterrows():
    s = e2s.get(g)
    if not s: continue
    if s not in best or row["padj"] < best[s][2]:
        best[s] = (row["log2FoldChange"], row["pvalue"], row["padj"])
out = f"P5_MASH_signature_ext_{contrast}_DESeq2.tsv"
up = dn = 0
with open(out, "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f, delimiter="\t"); w.writerow(["gene", "log2FC", "pvalue", "FDR", "direction"])
    for s, (l, p, q) in sorted(best.items()):
        d = "up" if (q < 0.05 and l >= 1) else "down" if (q < 0.05 and l <= -1) else "ns"
        up += d == "up"; dn += d == "down"
        w.writerow([s, round(float(l), 4), "%.3e" % p, "%.3e" % q, d])
print("[out] %s  UP=%d DOWN=%d" % (out, up, dn))
