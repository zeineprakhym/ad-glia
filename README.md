Results website: https://zeineprakhym.github.io/ad-glia/ (static site in this repository: `index.html`, `data/`, `img/`).

# How robust are stage-specific glial findings in Alzheimer's disease snRNA-seq data?

Bachelor thesis project (Near East University, 2026). Re-analysis of public human brain single-nucleus
RNA-seq data from Alzheimer's disease (AD) at the **donor level**, with controls for neuronal signal
(ambient RNA), cross-cohort meta-analysis and a validation cohort whose analysis plan was fixed before processing.

**Status:** code for all analyses is included. Scripts were extracted from the author's R history and are
only lightly cleaned; paths at the top of each script must be edited to your own folders.

## Question
How reliable are stage-specific changes in astrocytes, oligodendrocytes and microglia when the analysis is done
at the donor level, adjusted for donor-level neuronal signal, and checked in independent cohorts?

## Data (public, not included in this repository)
| Name | Accession | Region | Analysis unit | Role |
|---|---|---|---|---|
| Set 1 | GEO GSE243292 | Dorsolateral prefrontal cortex | 15 donors (A-T- 2, A+T- 5, A+T+ 8) | discovery |
| Set 2 | GEO GSE147528 | Superior frontal gyrus | 10 male donors (Braak 0/2/6 = 3/4/3) | discovery |
| Set 3 | GEO GSE138852 | Entorhinal cortex | 6 libraries (2 donors pooled each) | discovery |
| Set 4 | GEO GSE157827 | Prefrontal cortex | 21 samples (20 analysed; 11 AD, 9 control) | validation (not in meta-analysis) |
| EC | GEO GSE147528 (EC1–EC10) | Entorhinal cortex, same donors as Set 2 | 7 donors with enough nuclei | extra check, plan dated before processing |

Download the data from GEO yourself (see `scripts/01` and `scripts/04`); no data are redistributed here.

## Methods in short
Seurat v5 (per-sample / per-cell-type processing because of memory limits, module scores) · pseudobulk per donor and
cell type · DESeq2 (genes with baseMean < 10 removed, then Benjamini–Hochberg) · neuronal score as covariate ·
permutation control (nucleus-level vs donor-level testing) · empty-droplet ambient RNA profile · gene-wise random-effects
meta-analysis (metafor, REML; Knapp–Hartung as sensitivity) · GSEA (clusterProfiler, GO BP and KEGG) · minimal
detectable effect from standard errors · leave-one-donor-out for SLC1A2.

## Scripts
| File | Content |
|---|---|
| `01`–`03` | Set 1: loading, QC, microglia / astrocyte / oligodendrocyte processing |
| `04` | Set 2: download and loading |
| `05`–`06` | Set 1 astrocyte cluster-3 sensitivity; Set 1 – Set 2 concordance |
| `07` | Meta-analysis, summary table, summary figure |
| `08` | Empty-droplet ambient RNA profile |
| `09`–`10` | Pseudobulk tables, gene expression figures |
| `11` | Session information (package versions) |
| `12`–`13` | Set 4: per-sample annotation; pseudobulk DESeq2 (plan fixed 31.10.2026) |
| `14`–`15` | EC samples of GSE147528: per-sample processing; pseudobulk DESeq2 |
| `16` | Set 1: donor-level recomputation |
| `20` | All donor-level results for Sets 1–3, meta-analysis, candidate table, power |
| `21` | SLC1A2 leave-one-donor-out (Sets 1 and 2, with and without neuronal score) |
| `22`–`23` | UMAP figures of Set 2 clusters / cell types |
| `24` | Set 3: donor-level analysis (sensitivity) |
| `25` | Additional figures for the thesis |

Run order: `01`–`11` (sets 1–3), `16`, `20`, `21`; then `12`–`13` (set 4) and `14`–`15` (EC).

## Environment
R 4.6.1, Seurat 5.5.1, DESeq2 1.52.0, metafor 5.2-1, clusterProfiler 4.20.0 (full list: `scripts/11`).
Developed on a Windows PC with 4 GB RAM.

## Note on AI assistance
The analysis scripts were prepared by the author with the help of an AI assistant (Claude, Anthropic).
The author is responsible for the analysis and its interpretation.

## License
MIT (code). Data belong to their original authors; cite the original publications.
