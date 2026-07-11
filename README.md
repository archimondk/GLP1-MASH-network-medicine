# GLP1-MASH-network-medicine

Code and derived results for:

**Network proximity versus transcriptomic opposition: quantifying a screening blind spot across a MASH drug panel**

Han Zhang, Yuhang Xia\*, Yujing Zhang, Haixia Yang, Zhenhan Mo
(\*Corresponding author: 008bushiwo@163.com). Target journal: *Journal of Translational Medicine*.

An interpretable network-medicine analysis of GLP-1 receptor agonists (semaglutide, tirzepatide) and comparator drugs in metabolic dysfunction-associated steatohepatitis (MASH). The study quantifies the **discordance between target-based network proximity and tissue-relevant transcriptomic opposition**, using semaglutide as a clinically anchored case study and an exploratory six-drug panel as validation.

## Key findings

- GLP-1 receptor agonists are **not network-proximal** to a curated liver MASH disease module (semaglutide z = +0.63, tirzepatide z = +0.56), and this non-proximity is **robust across five disease-module definitions** (genetics-only, curated, and transcriptome-derived).
- Semaglutide's perturbation signature is **directionally opposed** to the human MASLD/MASH-spectrum signature (Spearman rho = -0.16 to -0.23), but under a stringent **sample-label permutation** the reversal is a non-significant trend internally (p = 0.12-0.15); it is therefore reported as directionally consistent but statistically modest.
- In an **exploratory six-drug panel**, network proximity and transcriptome-wide functional opposition are inversely rank-associated (Spearman rho = -0.94; **exact two-sided permutation p = 0.017; n = 6**), robust to disease-signature choice, genome-wide genes and leave-one-drug-out. This is hypothesis-generating and limited by heterogeneous models, sample sizes and mapped gene sets.

## Repository structure

```
code/       analysis scripts (network proximity, DESeq2 reversal, sample-label permutation, multi-drug panel, figures)
results/    small derived tables (proximity, reversal, panel, robustness, module gene lists, additional-file tables)
figures/    Figures 1-7 (PNG)
additional_files/  manuscript Additional files 1-6 and Supplementary Fig. S1
requirements.txt   Python environment
LICENSE     MIT
```

Selected scripts:

- `code/P4_network_proximity.py` — Guney closest-distance proximity on the STRING v12 physical interactome with a degree-preserving null.
- `code/revision_LTO_proximity.py`, `code/revision_module_sensitivity.py` — leave-target-out control and disease-module-definition sensitivity.
- `code/revision_deseq2_GSE135251.py`, `code/revision_deseq2_GSE162694.py` — DESeq2 (PyDESeq2) disease signatures.
- `code/P5_reversal.py`, `code/revision_samplelabel_perm.py`, `code/revision_samplelabel_perm2.py` — transcriptomic reversal and sample-label permutation (primary null).
- `code/panel_proximity.py`, `code/panel_functional.py`, `code/panel_robustness.py`, `code/panel_figure.py` — the exploratory six-drug structure-function panel and Figure 7.

## Data availability

Raw data are **not** redistributed here (public databases; size/licensing). Download from:

- **STRING** v12.0, *Homo sapiens* (9606): protein.info, protein.aliases, protein.physical.links, protein.links.detailed — https://string-db.org
- **HGNC** complete set — https://www.genenames.org
- **GEO** — disease signatures and drug-perturbation transcriptomes:
  - GSE135251 (human MASLD/MASH-spectrum liver)
  - GSE162694 (human liver, fibrosis-staged; external validation)
  - GSE294630 (semaglutide, CDA-HFD mouse liver)
  - GSE246221 (tirzepatide, STZ+high-fat-diet mouse liver)
  - GSE290235 / GSE290237 (obeticholic acid / cenicriviroc / pioglitazone, Ldlr-/-.Leiden HFD mouse liver)
  - GSE310831 (resmetirom, fructose-palmitate-cholesterol diet mouse liver)
- **MGI** MRK_ENSEMBL (mouse-to-human orthology) — https://www.informatics.jax.org
- **ClinicalTrials.gov** API v2

Place downloaded files alongside the scripts (see `.gitignore` for expected filenames) before running.

## Reproducibility

Python 3.10.12 with the versions in `requirements.txt`. Fixed seeds: 42 (degree-preserving randomisations), 0 (label permutations). Each script prints its key outputs and writes a `*.tsv` into the working directory. The panel dissociation uses an exact two-sided permutation test over all 720 rank orderings (`panel_figure.py`).

## Citation

If you use this code, please cite the article (details to be added on publication) and this repository.

## License

MIT — see [LICENSE](LICENSE).
