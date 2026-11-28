# seaad-hippocampus-insulin-signaling

Pseudobulk differential expression of insulin signaling genes in SEA-AD hippocampus snRNA-seq.

This repository contains the code used for the cell-type analysis in "Alterations in insulin signaling in neurons, microglia, and astrocytes in Alzheimer's disease." It tests how the expression of insulin signaling and glucose transport genes changes with Alzheimer's disease neuropathological change (ADNC) in each hippocampal cell type.

## Data

Not included in this repository. The analysis uses the public Seattle Alzheimer's Disease Brain Cell Atlas (SEA-AD) hippocampus single-nucleus RNA-seq file `SEAAD_HIP_RNAseq_final-nuclei.2026-06-22.h5ad` (about 5 GB), downloaded from the SEA-AD AWS S3 bucket (`sea-ad-single-cell-profiling`, `HIP/RNAseq`). It contains 131,402 nuclei, 36,601 genes, and 40 donors. Raw UMI counts are in the `UMIs` layer, and cell types are labeled at the `Subclass` level.

## Pipeline

1. `pseudobulk.py` and `pseudobulk_more.py` read the h5ad file in blocks of 5,000 nuclei, sum raw UMI counts per donor for each Subclass, and write one CSV per cell type (36,601 genes by 40 donors) plus `donor_metadata.csv`. The Subclasses to process are set in the `CELL_TYPES` list at the top of each script.
2. `run_all_celltypes.R` loops over the pseudobulk tables. For each cell type it filters low-expression genes (`filterByExpr`), normalizes library sizes, fits a quasi-likelihood model in edgeR with the design `~ Age + Sex + ADNC_score`, and tests ADNC_score. ADNC is coded Not AD = 0, Low = 1, Intermediate = 2, High = 3. It then examines 28 insulin signaling and glucose transport genes and runs fgsea on 14 MSigDB insulin and glucose pathways (C2 and C5 collections, set.seed(123)).

Edit the file paths at the top of each script before running.

## Software

Python 3.9 (anndata 0.10.9, h5py 3.14.0, numpy 2.0.2, scipy 1.13.1, pandas 2.3.3) and R 4.6.1 (edgeR 4.10.3, limma 3.68.5, fgsea 1.38.0, msigdbr 26.1.1, dplyr 1.2.1, ggplot2 4.0.3).

## Notes

- No donors or nuclei were excluded.
- The Immune Subclass includes microglia and other immune cells such as perivascular macrophages.
- Gene expression is not pathway activity. These scripts measure RNA, not protein or phosphorylation.
- The Python scripts were written with the help of Claude (Anthropic). The R analysis was adapted from a provided R pipeline.
