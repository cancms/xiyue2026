# Pre-upload checklist

Before pushing this repository to GitHub, check the following:

1. Replace the placeholder GitHub URL in `README.md` and in the manuscript Data Availability section.
2. Verify that `results/Supplementary_DEG_tables_all_comparisons.xlsx` matches the **exact manuscript-final limma output** from your local R environment.
3. Confirm that the sample annotations in `metadata/` match the final manuscript grouping.
4. If you want full GSEA reruns to be reproducible, add the exact GMT file to `references/`.
5. Confirm that the three proxy-score figures in `figures/` are the same versions cited in the rebuttal and supplementary legend.
6. After your final local R rerun, optionally commit the updated output files and session information.
