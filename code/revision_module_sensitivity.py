#!/usr/bin/env python3
"""Disease-module-definition sensitivity of GLP-1 non-proximity.
Computes Guney closest-distance proximity (paper's P4 method: degree-preserving
randomisation of the drug-target set, disease module fixed) for GLP1R (semaglutide)
and GLP1R+GIPR (tirzepatide) against 5 disease-module definitions."""
import csv, gzip, random, importlib.util, pickle, os, sys
from pathlib import Path
import numpy as np
import networkx as nx

D = str(Path(__file__).resolve().parent) + "/"
os.chdir(D)
_P = importlib.util.spec_from_file_location("p23", "D6_MASH_NASH_P2_3_coexpression_integration.py")
p23 = importlib.util.module_from_spec(_P); _P.loader.exec_module(p23)

CACHE = "revision_modsens_graph.pkl"
if os.path.exists(CACHE):
    G, d_unused = pickle.load(open(CACHE, "rb")); print("[graph] loaded cache", G.number_of_nodes())
else:
    G = p23.build_physical("9606.protein.physical.links.v12.0.txt.gz", 400)
    lcc = max(nx.connected_components(G), key=len); G = G.subgraph(lcc).copy()
    pickle.dump((G, None), open(CACHE, "wb")); print("[graph] built+cached", G.number_of_nodes())

# symbol -> STRING id (preferred_name from info)
pref2id = {}
with gzip.open("9606.protein.info.v12.0.txt.gz", "rt") as f:
    next(f)
    for l in f:
        c = l.rstrip("\n").split("\t"); pref2id[c[1]] = c[0]
def to_ids(syms):
    ids = [pref2id.get(s) for s in syms]
    return [i for i in ids if i and i in G]

bins, node2bin, deg = p23.degree_bins(G)

def dist_to_set(S):
    SUP = "__SUP__"; G.add_node(SUP)
    for s in S:
        if s in G: G.add_edge(SUP, s)
    d = nx.single_source_shortest_path_length(G, SUP); G.remove_node(SUP)
    return {n: v - 1 for n, v in d.items() if n != SUP}

def proximity(T, d2S, n_rand=1000, seed=42):
    T = [t for t in T if t in G]
    if not T: return None
    dc = float(np.mean([d2S.get(t, np.nan) for t in T]))
    rng = random.Random(seed); null = np.empty(n_rand)
    for i in range(n_rand):
        null[i] = np.nanmean([d2S.get(rng.choice(bins[node2bin[t]]), np.nan) for t in T])
    mu, sd = float(np.nanmean(null)), float(np.nanstd(null, ddof=1) or 1e-9)
    return dict(n=len(T), dc=round(dc, 3), z=round((dc - mu) / sd, 3),
                p=round(float((np.sum(null <= dc) + 1) / (n_rand + 1)), 4))

# ---- module definitions ----
af1 = list(csv.DictReader(open("Additional_file_1_MASH_module_genes.tsv", encoding="utf-8"), delimiter="\t"))
genetics = [r["Gene"] for r in af1 if r["Evidence_type"].startswith("genetic")]
core = [r["Gene"] for r in af1 if r["Category"] == "core seed"]
full = [r["Gene"] for r in af1]

def deg_module(path):
    syms = [r["gene"] for r in csv.DictReader(open(path, encoding="utf-8"), delimiter="\t")
            if r["direction"] in ("up", "down")]
    ids = to_ids(syms)
    sub = G.subgraph(ids)
    if sub.number_of_nodes() == 0: return []
    lcc = max(nx.connected_components(sub), key=len)
    return list(lcc)  # disease module = LCC of significant DEGs

modules = {
    "Genetics only (GWAS/OT/DisGeNET/OMIM)": to_ids(genetics),
    "Core seeds": to_ids(core),
    "Full curated": to_ids(full),
    "GSE135251 F3–F4 DEG (LCC)": deg_module("P5_MASH_signature_F3F4_DESeq2.tsv"),
    "GSE162694 F3–F4 DEG (LCC)": deg_module("P5_MASH_signature_ext_F3F4_vs_nonfib_DESeq2.tsv"),
}
GLP1R = to_ids(["GLP1R"]); TIRZ = to_ids(["GLP1R", "GIPR"])
print("[targets] GLP1R", GLP1R, "TIRZ", TIRZ)

rows = []
for name, S in modules.items():
    d2S = dist_to_set(S)
    g = proximity(GLP1R, d2S); t = proximity(TIRZ, d2S)
    rows.append((name, len(S), g["z"], g["p"], t["z"], t["p"], g["dc"], t["dc"]))
    print(f"[{name}] size={len(S)}  GLP1R z={g['z']} p={g['p']}  TIRZ z={t['z']} p={t['p']}")

with open("revision_module_sensitivity.tsv", "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["Disease-module definition", "Module size", "GLP1R z", "GLP1R emp p",
                "Tirzepatide z", "Tirzepatide emp p", "GLP1R d_c", "Tirz d_c"])
    for r in rows: w.writerow(r)
print("[out] revision_module_sensitivity.tsv")
