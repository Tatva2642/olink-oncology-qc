# Olink Proteomics QC and Differential Expression Pipeline

## Overview
End-to-end bioinformatics pipeline for quality control, dimensionality reduction, 
and differential expression analysis of Olink NPX proteomics data.

**Dataset:** OlinkAnalyze example dataset (npx_data1) — 158 samples, 184 proteins  
**Comparison:** Treated vs Untreated  
**Tools:** R, OlinkAnalyze, ggplot2, pheatmap, DESeq2

## Scripts
| Script | Description |
  |--------|-------------|
  | 01_qc.R | QC filtering, missingness analysis, NPX distribution |
  | 02_pca.R | PCA and scree plot |
  | 03_differential_expression.R | Welch t-test, volcano plot, top proteins |
  | 04_heatmap.R | Clustered heatmap of significant proteins |
  
  ## Key Results
  - 13 proteins significantly differentially expressed (Bonferroni p<0.05)
- Top upregulated in Treated: CXCL11, Flt3L, CD6, DEFA1
- Top downregulated in Treated: SERPINA7, TRAIL, MMP-10, DPP4

## Requirements
R packages: OlinkAnalyze, tidyverse, ggplot2, pheatmap, ggrepel, RColorBrewer