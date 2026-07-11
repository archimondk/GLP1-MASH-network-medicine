#!/usr/bin/env python3
"""Fill the two missing sample-label permutation contrasts:
   internal NASH (drug-side, GSE294630) and external NAS>=4 (disease-side, GSE162694)."""
import gzip, csv
from pathlib import Path
import numpy as np
from scipy.stats import spearmanr, rankdata
D = str(Path(__file__).resolve().parent) + "/"
NP = 2000; rng = np.random.default_rng(0)
opent = lambda p: gzip.open(p, "rt", encoding="utf-8") if p.endswith(".gz") else open(p, encoding="utf-8")

# ---------- internal NASH (drug-side) ----------
SEMA = set("41 87 65 91 83 57 47 39 59 55 69 53 95 93 45 43 67 71 81 75 89 63 73 37 49".split())
VEH = set("50 42 40 80 58 72 66 82 78 84 76 74 60 92 44 68 64 94 56 46 36 62 86 52 38 54 88".split())
with opent(D + "GSE294630_processed_file.tsv.gz") as f:
    r = csv.reader(f, delimiter="\t"); cols = next(r)[1:]
    si = [i for i, c in enumerate(cols) if c in SEMA]; vi = [i for i, c in enumerate(cols) if c in VEH]
    genes, mat = [], []
    for row in r:
        if row and row[0]:
            genes.append(row[0].split(".")[0]); mat.append([float(x) if x not in ("", "NA") else 0.0 for x in row[1:]])
X = np.array(mat); lib = X.sum(0); lib[lib == 0] = 1
logcpm = np.log2(X / lib * 1e6 + 1)
keep = ((X / lib * 1e6 >= 1.0)[:, si + vi].mean(1) >= 0.5)
Lp = logcpm[np.ix_(np.where(keep)[0], si + vi)]; gk = [genes[i] for i in np.where(keep)[0]]; nS = len(si)
m2h = {}
with opent(D + "MRK_ENSEMBL.rpt.txt") as f:
    for line in f:
        p = line.rstrip("\n").split("\t")
        if len(p) >= 2:
            ens = next((x for x in p if x.startswith("ENSMUSG")), None)
            if p[1] and ens: m2h.setdefault(ens, p[1].upper())
hs_rows = {}
for i, g in enumerate(gk):
    hs = m2h.get(g)
    if hs: hs_rows.setdefault(hs, []).append(i)
dis, sdir = {}, {}
for row in csv.DictReader(open(D + "P5_MASH_signature_NASH_DESeq2.tsv", encoding="utf-8"), delimiter="\t"):
    dis[row["gene"]] = float(row["log2FC"]); sdir[row["gene"]] = row["direction"]
sig = [g for g in dis if sdir[g] in ("up", "down") and g in hs_rows]
Csig = np.vstack([Lp[hs_rows[g]].mean(0) for g in sig]); dvr = rankdata([dis[g] for g in sig])
r_obs = spearmanr([dis[g] for g in sig], Csig[:, :nS].mean(1) - Csig[:, nS:].mean(1))[0]
idx = np.arange(Csig.shape[1]); perm = np.empty(NP)
for k in range(NP):
    rng.shuffle(idx)
    perm[k] = np.corrcoef(dvr, rankdata(Csig[:, idx[:nS]].mean(1) - Csig[:, idx[nS:]].mean(1)))[0, 1]
p_nash = float((np.sum(perm <= r_obs) + 1) / (NP + 1))
print(f"[internal NASH] n={len(sig)} rho={r_obs:+.3f} sample-label p={p_nash:.4f}")

# ---------- external NAS>=4 (disease-side, age/sex OLS) ----------
lines = [l.rstrip("\n") for l in opent(D + "GSE162694_series_matrix.txt.gz")]
def char(key):
    for l in lines:
        if l.startswith("!Sample_characteristics") and key in l.lower():
            return [c.strip('"').split(": ", 1)[-1] for c in l.split("\t")[1:]]
titles = [c.strip('"') for c in next(l for l in lines if l.startswith("!Sample_title")).split("\t")[1:]]
cid = [t.split()[-1] for t in titles]
ff = lambda x: (float(x) if x not in ("", "NA", "na") else float("nan"))
stage = dict(zip(cid, char("fibrosis stage"))); nas = dict(zip(cid, [ff(x) for x in char("nas score")]))
age = dict(zip(cid, [ff(x) for x in char("age")])); sex = dict(zip(cid, char("sex")))
grp = lambda c: "normal" if "normal" in stage[c].lower() else "F" + stage[c]
valid = lambda c: (not np.isnan(age[c])) and sex[c] not in ("", "NA", "na")
case = [c for c in cid if (not np.isnan(nas[c])) and nas[c] >= 4 and valid(c)]
ctrl = [c for c in cid if grp(c) == "normal" and valid(c)]
samples = case + ctrl
sema_lfc = {}
for row in csv.DictReader(open(D + "P5_rev_extNAS4_DESeq2_genes.tsv", encoding="utf-8"), delimiter="\t"):
    sema_lfc[row["gene"]] = float(row["semaglutide_log2FC"])
sig_syms = set(sema_lfc)
e2s = {}
for r in csv.DictReader(open(D + "D6_MASH_NASH_P2_1_QC_results_package/hgnc_complete_set.txt", encoding="utf-8"), delimiter="\t"):
    if r.get("ensembl_gene_id") and r.get("symbol"): e2s[r["ensembl_gene_id"].strip()] = r["symbol"].strip()
with gzip.open(D + "GSE162694_raw_counts.csv.gz", "rt") as f:
    rd = csv.reader(f); hdr = [c.strip('"') for c in next(rd)][1:]; colpos = {c: i for i, c in enumerate(hdr)}
    ens, rk = [], []
    for row in rd:
        if row and row[0]:
            s = e2s.get(row[0].strip('"').split(".")[0])
            if s in sig_syms: ens.append(s); rk.append([float(x) for x in row[1:]])
Xc = np.array(rk); sub = Xc[:, [colpos[c] for c in samples]]
libc = sub.sum(0); libc[libc == 0] = 1
Y = np.log2(sub / libc * 1e6 + 1).T
agev = np.array([age[c] for c in samples]); agev = agev - agev.mean()
sexv = np.array([1.0 if sex[c].lower().startswith("m") else 0.0 for c in samples])
sv = np.array([sema_lfc[s] for s in ens]); n_pos = len(case)
def coef(cond):
    Xd = np.column_stack([np.ones(len(samples)), agev, sexv, cond]); return (np.linalg.pinv(Xd) @ Y)[3]
r_obs2 = spearmanr(coef(np.array([1.0] * len(case) + [0.0] * len(ctrl))), sv)[0]
allc = np.arange(len(samples)); perm = np.empty(NP)
for k in range(NP):
    rng.shuffle(allc); cond = np.zeros(len(samples)); cond[allc[:n_pos]] = 1.0
    perm[k] = spearmanr(coef(cond), sv)[0]
p_nas4 = float((np.sum(perm <= r_obs2) + 1) / (NP + 1))
print(f"[external NAS>=4] n={len(ens)} case={len(case)} ctrl={len(ctrl)} rho(OLS)={r_obs2:+.3f} sample-label p={p_nas4:.4f}")

out = Path(__file__).resolve().parent / "revision_samplelabel_perm2.tsv"
out.write_text(
    "analysis\tn_genes\tcase_n\tcontrol_n\trho_obs\tsample_label_perm_p\n"
    f"internal NASH (GSE294630)\t{len(sig)}\t25\t27\t{r_obs:.4f}\t{p_nash:.4f}\n"
    f"external NAS>=4 (GSE162694, age/sex OLS)\t{len(ens)}\t{len(case)}\t{len(ctrl)}\t{r_obs2:.4f}\t{p_nas4:.4f}\n",
    encoding="utf-8",
)
