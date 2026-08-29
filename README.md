# Four-gene sepsis transcriptomic score

This repository reproduces a public-data analysis that derives 44 high-confidence genes from three development cohorts, compresses them deterministically to two non-overlapping directional pairs, and evaluates the resulting four-gene within-sample rank score in four non-overlapping external cohorts. GSE28750 is retained separately as a related-cohort cross-platform sensitivity analysis because its participants overlap with the GSE74224 development cohort.

The development-derived formula is:

`rank(PRR11) - rank(GARRE1) + rank(FIG4) - rank(PLA2G7)`

Primary external cohorts are reported in the fixed order GSE236713, GSE189400, GSE32707, and GSE9960; GSE28750 follows as a separately labelled sensitivity analysis.

## Repository layout

```text
00_config/            Cohort registry, fixed parameters, and environment files
01_raw_data/          Public source matrices, annotations, and processing specifications
02_processed_data/    Deterministically generated development expression matrices
03_code/              Audited Python workflow, two required R scripts, and tests
04_results/           Machine-readable analysis results
05_figures/           PDF, SVG, PNG, and 600-dpi TIFF figures
06_tables/            Main and supplementary tables
```

## Requirements

- Python 3.9 or later; install `00_config/environment/requirements-python.txt`.
- R 4.4 or later with `limma`, `data.table`, `GO.db`, and `org.Hs.eg.db`.

Example installation:

```bash
python -m pip install -r 00_config/environment/requirements-python.txt
mkdir -p 00_config/environment/r_library
R_LIBS_USER="$PWD/00_config/environment/r_library" R -e 'install.packages(c("data.table", "BiocManager"), lib=Sys.getenv("R_LIBS_USER")); BiocManager::install(c("limma", "GO.db", "org.Hs.eg.db"), lib=Sys.getenv("R_LIBS_USER"), ask=FALSE, update=FALSE)'
```

## Complete reproduction

Run from this directory. A separate output root keeps the released results unchanged while reproducing everything from the public inputs.

```bash
python 03_code/run_pipeline.py \
  --input-root . \
  --output-root reproduction_run \
  --development-bootstrap 2000 \
  --external-bootstrap 5000
```

The command runs unit tests, data preparation, limma differential analysis, random-effects meta-analysis, deterministic four-gene selection, GO enrichment, four-cohort independent external evaluation, the GSE28750 related-cohort cross-platform sensitivity analysis, figure/table generation, and independent verification.

Expected checkpoints are 13,213 common genes, 397 strict candidates, 44 high-confidence genes (38 higher and 6 lower in sepsis), and the two pairs PRR11-GARRE1 and FIG4-PLA2G7. 

## Large public inputs

The GSE134347 and GSE236713 expression matrices are not stored in this repository. At the start of the complete workflow, they are downloaded from NCBI GEO and verified against locked SHA-256 checksums. The first run therefore requires an internet connection; later runs reuse the verified local copies. Git LFS is not required.

The MIT License covers the analysis code in this repository. Public datasets remain subject to the terms of their source repositories and original studies.

## Scope

The reconstructed SeptiCyte equation is a research comparison on public transcriptomic measurements, not an analytical reproduction of the calibrated commercial RT-qPCR assay. Random-effects summaries are descriptive. When the pooled paired difference is close to zero and shows no consistent disadvantage across cohorts, the candidate is interpreted as performing comparably to the reference within the analysed datasets.
