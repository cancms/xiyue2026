# COPD smoke-exposure transcriptomics: reproducible analysis repository

This repository contains the code, local processed expression matrices, sample annotations, and key result files used for the manuscript on **cigarette smoke exposure time-series transcriptomics** and **LPS-induced chronic airway inflammation**.

It is designed to directly address reviewer requests for:
- complete differential expression result tables,
- transparent sample annotations,
- public analysis scripts,
- marker-based proxy score sensitivity analysis for potential cell-composition bias.

## Repository contents

```text
.
├── analysis_pipeline.R
├── analysis_proxy_score.R
├── README.md
├── data/
│   └── processed/
│       ├── GSE18344_WT_medium_expression_genelevel.csv
│       └── GSE132661_LPS_PBS_expression_genelevel.csv
├── metadata/
│   ├── GSE18344_sample_annotation.csv
│   └── GSE132661_sample_annotation.csv
├── results/
│   ├── Supplementary_DEG_tables_all_comparisons.xlsx
│   ├── Supplementary_Table_S3_intersection_lists.xlsx
│   ├── marker_proxy_score_results.xlsx
│   ├── GSEA_1day.xlsx
│   ├── GSEA_2month.xlsx
│   ├── GSEA_5month.xlsx
│   ├── GSEA_LPS_vs_PBS.xlsx
├── figures/
│   ├── smoke_marker_proxy_scores.png
│   ├── lps_marker_proxy_scores.png
│   └── smoke_proxy_adjustment_robustness.png
└── references/
    └── c2.cp.all.v2022.1.Hs.symbols.gmt   # add manually if rerunning GSEA
```

## Datasets represented in this repository

### 1. GSE18344 (smoke time series)
This repository includes the **WT + medium-dose** subset used in the revised manuscript:
- sham vs smoke,
- 1 day,
- 2 months,
- 5 months,
- 24 samples total.

### 2. GSE132661 (validation dataset)
This repository includes the **PBS vs LPS** subset used as the external chronic airway inflammation validation set:
- 3 PBS samples,
- 3 LPS samples,
- 6 samples total.

## Scripts

### `analysis_pipeline.R`
Runs the main local analysis workflow:
- load local processed expression matrices,
- collapse probes to gene level by retaining the probe with highest variance per symbol,
- run **limma** differential expression analysis,
- export complete DEG tables for all comparisons,
- export DEG intersection tables for Venn/UpSet support,
- optionally rerun GSEA if the exact GMT file is placed in `references/`.

### `analysis_proxy_score.R`
Runs the reviewer-requested marker-based proxy score sensitivity analysis:
- neutrophil markers: `S100a8`, `S100a9`, `Mmp8`
- macrophage markers: `Emr1`, `Cd68`, `Lyz2`, `Csf1r`
- T-cell markers: `Cd3d`, `Cd3e`, `Lck`, `Lat`

Outputs include:
- sample-level proxy scores,
- statistical comparisons,
- proxy-adjusted robustness summaries,
- adjusted results for the six core genes,
- the three manuscript/rebuttal-ready figures.

## Required R packages

```r
install.packages(c(
  "readr", "dplyr", "tibble", "stringr", "ggplot2",
  "openxlsx", "tidyr"
))
BiocManager::install(c("limma"))
```

For optional GSEA reruns:

```r
BiocManager::install(c("fgsea", "clusterProfiler"))
```

## How to run

From the repository root:

```bash
Rscript analysis_pipeline.R
Rscript analysis_proxy_score.R
```

## Important notes

1. **Complete DEG tables are already included** in `results/Supplementary_DEG_tables_all_comparisons.xlsx`.
2. **Intersection gene lists are already included** in `results/Supplementary_Table_S3_intersection_lists.xlsx`.
3. **Proxy score sensitivity results are already included** in `results/marker_proxy_score_results.xlsx` and the `figures/` folder.
4. The exact GSEA pathway collection used in the manuscript (`c2.cp.all.v2022.1.Hs.symbols.gmt`) is not redistributed here; place it manually in `references/` if a full rerun is needed.
5. The `GSE132661` group annotation file reflects the PBS/LPS sample assignment used in the manuscript and should be retained unchanged for exact reproduction of the revised analysis.

## Code availability statement for the manuscript

Use the following sentence in the revised manuscript:

> The analysis scripts, processed expression matrices, sample annotation files, and key result tables used in this study are publicly available at: **[INSERT YOUR GITHUB REPOSITORY LINK HERE]**.

## Suggested files to highlight in the rebuttal

- `results/Supplementary_DEG_tables_all_comparisons.xlsx`
- `results/Supplementary_Table_S3_intersection_lists.xlsx`
- `results/marker_proxy_score_results.xlsx`
- `figures/smoke_marker_proxy_scores.png`
- `figures/lps_marker_proxy_scores.png`
- `figures/smoke_proxy_adjustment_robustness.png`

## Final pre-upload check

See `PRE_UPLOAD_CHECKLIST.md` before creating the public repository.
