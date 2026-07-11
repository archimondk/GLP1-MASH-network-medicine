#!/usr/bin/env python3
"""Sample-label permutation nulls (stronger than gene-label shuffling; preserve
gene-gene correlation structure).
  (A) internal reversal: permute semaglutide treatment/vehicle labels (GSE294630),
      recompute drug log2FC each shuffle, correlate with the fixed human signature.
  (B) external advanced-fibrosis: permute disease-group labels (GSE162694),
      refit age/sex-adjusted OLS each shuffle, recompute disease log2FC,
      correlate with the fixed semaglutide signature."""
import gzip, csv, sys
from pathlib import Path
import numpy as np
from scipy.stats import spearmanr

D = str(Path(__file__).resolve().parent) + "/"
NP = 2000
rng = np.random.default_rng(0)
opent = lambda p: gzip.open(p, "rt", encoding="utf-8") if p.endswith(".gz") else open(p, encoding="utf-8")

# ======================================================================
# (A) INTERNAL — drug-side sample-label permutation (GSE294630)
# ======================================================================
SEMA = set("41 87 65 91 83 57 47 39 59 55 69 53 95 93 45 43 67 71 81 75 89 63 73 37 49".split())
VEH = set("50 42 40 80 58 72 66 82 78 84 76 74 60 92 44 68 64 94 56 46 36 62 86 52 38 54 88".split())

with opent(D + "GSE294630_processed_file.tsv.gz") as f:
    r = csv.reader(f, delimiter="\t"); header = next(r); cols = header[1:]
    si = [i for i, c in enumerate(cols) if c in SEMA]
    vi = [i for i, c in enumerate(cols) if c in VEH]
    genes, mat = [], []
    for row in r:
        if row and row[0]:
            genes.append(row[0].split(".")[0])
            mat.append([float(x) if x not in ("", "NA") else 0.0 for x in row[1:]])
X = np.array(mat); lib = X.sum(0); lib[lib == 0] = 1
logcpm = np.log2(X / lib * 1e6 + 1)
keep = ((X / lib * 1e6 >= 1.0)[:, si + vi].mean(1) >= 0.5)
pool = si + vi; nS = len(si)
Lp = logcpm[np.ix_(np.where(keep)[0], pool)]          # kept genes x pooled samples
gk = [genes[i] for i in np.where(keep)[0]]

# mouse->human ortholog
m2h = {}
with opent(D + "MRK_ENSEMBL.rpt.txt") as f:
    for line in f:
        p = line.rstrip("\n").split("\t")
        if len(p) < 2: continue
        ens = next((x for x in p if x.startswith("ENSMUSG")), None)
        if p[1] and ens: m2h.setdefault(ens, p[1].upper())
# human symbol -> kept-gene row indices
hs_rows = {}
for i, g in enumerate(gk):
    hs = m2h.get(g)
    if hs: hs_rows.setdefault(hs, []).append(i)

def hdrug_from_lfc(lfc):
    return {hs: float(np.mean(lfc[rows])) for hs, rows in hs_rows.items()}

from scipy.stats import rankdata
def obs_and_perm(sig_path):
    dis, sdir = {}, {}
    for row in csv.DictReader(open(D + sig_path, encoding="utf-8"), delimiter="\t"):
        dis[row["gene"]] = float(row["log2FC"]); sdir[row["gene"]] = row["direction"]
    sig = [g for g in dis if sdir[g] in ("up", "down") and g in hs_rows]
    # collapse matrix: for each signature gene, mean over its kept-gene rows -> S x samples
    Csig = np.vstack([Lp[hs_rows[g]].mean(0) for g in sig])   # S x samples
    dvs = np.array([dis[g] for g in sig])
    dvr = rankdata(dvs)
    real = Csig[:, :nS].mean(1) - Csig[:, nS:].mean(1)
    r_obs = spearmanr(dvs, real)[0]
    idx = np.arange(Csig.shape[1]); perm = np.empty(NP)
    for k in range(NP):
        rng.shuffle(idx)
        lfc = Csig[:, idx[:nS]].mean(1) - Csig[:, idx[nS:]].mean(1)
        gr = rankdata(lfc)
        perm[k] = np.corrcoef(dvr, gr)[0, 1]
    p = float((np.sum(perm <= r_obs) + 1) / (NP + 1))
    return len(sig), r_obs, p

print("=== (A) internal drug-side sample-label permutation ===")
resA = {}
for name, path in [("spectrum", "P5_MASH_signature_spectrum_DESeq2.tsv"),
                   ("F3-F4", "P5_MASH_signature_F3F4_DESeq2.tsv")]:
    n, r_obs, p = obs_and_perm(path)
    resA[name] = (n, r_obs, p)
    print(f"[{name}] n={n}  rho_obs={r_obs:+.3f}  sample-label perm p={p:.4f}")

# ======================================================================
# (B) EXTERNAL — disease-side sample-label permutation (GSE162694, age/sex OLS)
# ======================================================================
print("=== (B) external advanced-fibrosis disease-side sample-label permutation ===")
lines = [l.rstrip("\n") for l in opent(D + "GSE162694_series_matrix.txt.gz")]
def char(key):
    for l in lines:
        if l.startswith("!Sample_characteristics") and key in l.lower():
            return [c.strip('"').split(": ", 1)[-1] for c in l.split("\t")[1:]]
titles = [c.strip('"') for c in next(l for l in lines if l.startswith("!Sample_title")).split("\t")[1:]]
cid = [t.split()[-1] for t in titles]
def ff(x):
    try: return float(x)
    except: return float("nan")
stage = dict(zip(cid, char("fibrosis stage")))
age = dict(zip(cid, [ff(x) for x in char("age")]))
sex = dict(zip(cid, char("sex")))
grp = lambda c: "normal" if "normal" in stage[c].lower() else "F" + stage[c]
case = [c for c in cid if grp(c) in ("F3", "F4")]
ctrl = [c for c in cid if grp(c) in ("normal", "F0")]
valid = lambda c: (not np.isnan(age[c])) and sex[c] not in ("", "NA", "na")
case = [c for c in case if valid(c)]; ctrl = [c for c in ctrl if valid(c)]
samples = case + ctrl
print(f"[ext] case n={len(case)} ctrl n={len(ctrl)}")

# fixed semaglutide signature (human symbol -> sema log2FC) over the ext signature genes
sema_lfc, sdir = {}, {}
for row in csv.DictReader(open(D + "P5_rev_extF3F4_DESeq2_genes.tsv", encoding="utf-8"), delimiter="\t"):
    sema_lfc[row["gene"]] = float(row["semaglutide_log2FC"]); sdir[row["gene"]] = row["disease_dir"]
sig_syms = set(sema_lfc)

# counts -> log2CPM for signature-mapped genes
e2s = {}
for r in csv.DictReader(open(D + "D6_MASH_NASH_P2_1_QC_results_package/hgnc_complete_set.txt", encoding="utf-8"), delimiter="\t"):
    if r.get("ensembl_gene_id") and r.get("symbol"): e2s[r["ensembl_gene_id"].strip()] = r["symbol"].strip()
with gzip.open(D + "GSE162694_raw_counts.csv.gz", "rt") as f:
    rd = csv.reader(f); hdr = [c.strip('"') for c in next(rd)][1:]
    colpos = {c: i for i, c in enumerate(hdr)}
    ens, rows_keep = [], []
    for row in rd:
        if row and row[0]:
            g = row[0].strip('"').split(".")[0]; s = e2s.get(g)
            if s in sig_syms:
                ens.append(s); rows_keep.append([float(x) for x in row[1:]])
Xc = np.array(rows_keep)                                   # sig-genes x all-samples
idx_s = [colpos[c] for c in samples]
sub = Xc[:, idx_s]                                         # sig-genes x 86
libc = sub.sum(0); libc[libc == 0] = 1
Y = np.log2(sub / libc * 1e6 + 1).T                       # 86 x G
symsG = ens
# design: intercept, age(centred), sex(0/1), condition
agev = np.array([age[c] for c in samples]); agev = agev - agev.mean()
sexv = np.array([1.0 if sex[c].lower().startswith("m") else 0.0 for c in samples])
cond_real = np.array([1.0] * len(case) + [0.0] * len(ctrl))
sv = np.array([sema_lfc[s] for s in symsG])

def ols_condcoef(cond):
    Xd = np.column_stack([np.ones(len(samples)), agev, sexv, cond])
    beta = np.linalg.pinv(Xd) @ Y                         # 4 x G
    return beta[3]

coef_obs = ols_condcoef(cond_real)
rho_obs = spearmanr(coef_obs, sv)[0]
n_pos = len(case)
perm = np.empty(NP)
allc = np.arange(len(samples))
for k in range(NP):
    rng.shuffle(allc)
    cond = np.zeros(len(samples)); cond[allc[:n_pos]] = 1.0
    perm[k] = spearmanr(ols_condcoef(cond), sv)[0]
p_ext = float((np.sum(perm <= rho_obs) + 1) / (NP + 1))
print(f"[ext F3-F4] n={len(symsG)}  rho_obs(OLS age/sex)={rho_obs:+.3f}  sample-label perm p={p_ext:.4f}")
print(f"           null mean={perm.mean():+.3f} sd={perm.std():.3f}  (DESeq2 signature rho=-0.035, gene-label p=0.19)")

with open(D + "revision_samplelabel_perm.tsv", "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["analysis", "signature", "n_genes", "rho_obs", "sample_label_perm_p"])
    for name, (n, r_obs, p) in resA.items():
        w.writerow(["internal drug-side (GSE294630)", name, n, round(r_obs, 4), round(p, 4)])
    w.writerow(["external disease-side (GSE162694, age/sex OLS)", "advanced F3-F4", len(symsG), round(rho_obs, 4), round(p_ext, 4)])
print("[out] revision_samplelabel_perm.tsv")
