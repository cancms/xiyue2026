#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(limma)
  library(readr)
  library(dplyr)
  library(tibble)
  library(ggplot2)
  library(openxlsx)
  library(tidyr)
})

proj_dir <- getwd()
data_dir <- file.path(proj_dir, 'data', 'processed')
meta_dir <- file.path(proj_dir, 'metadata')
res_dir  <- file.path(proj_dir, 'results')
fig_dir  <- file.path(proj_dir, 'figures')
if (!dir.exists(res_dir)) dir.create(res_dir, recursive = TRUE)
if (!dir.exists(fig_dir)) dir.create(fig_dir, recursive = TRUE)

DEG_FDR_CUTOFF   <- 0.05
DEG_LOGFC_CUTOFF <- 1

markers <- list(
  Neutrophil = c('S100a8', 'S100a9', 'Mmp8'),
  Macrophage = c('Emr1', 'Cd68', 'Lyz2', 'Csf1r'),
  T_cell     = c('Cd3d', 'Cd3e', 'Lck', 'Lat')
)
core_genes <- c('Cyp1b1', 'Cd177', 'Gch1', 'Btbd11', 'Krt85', 'Adam8')

read_expr <- function(path) read_csv(path, show_col_types = FALSE)

collapse_to_gene <- function(df) {
  sample_cols <- setdiff(colnames(df), c('id', 'anno'))
  expr <- as.matrix(df[, sample_cols, drop = FALSE])
  rownames(expr) <- df$id
  gene_symbols <- as.character(df$anno)
  gene_symbols <- gsub('///.*$', '', gene_symbols)
  gene_symbols <- gsub('//.*$', '', gene_symbols)
  gene_symbols[gene_symbols %in% c('', 'NA', 'NaN')] <- NA
  keep <- !is.na(gene_symbols)
  expr <- expr[keep, , drop = FALSE]
  gene_symbols <- gene_symbols[keep]
  vars <- apply(expr, 1, var, na.rm = TRUE)
  pick <- tibble(probe_id = rownames(expr), gene_symbol = gene_symbols, probe_var = vars) %>%
    arrange(desc(probe_var)) %>%
    distinct(gene_symbol, .keep_all = TRUE)
  out <- expr[pick$probe_id, , drop = FALSE]
  rownames(out) <- pick$gene_symbol
  out
}

calc_proxy_scores <- function(expr_mat, marker_list) {
  expr_z <- t(scale(t(expr_mat)))
  expr_z[is.na(expr_z)] <- 0
  scores <- lapply(names(marker_list), function(ct) {
    genes <- marker_list[[ct]]
    genes_present <- intersect(genes, rownames(expr_z))
    if (length(genes_present) == 0) {
      score <- rep(NA_real_, ncol(expr_z))
    } else {
      score <- colMeans(expr_z[genes_present, , drop = FALSE])
    }
    data.frame(sample = colnames(expr_z), cell_type = ct, score = score, n_markers = length(genes_present))
  })
  bind_rows(scores)
}

run_limma_basic <- function(expr_mat, treatment_vec, covar_df = NULL) {
  treatment <- factor(treatment_vec)
  if (is.null(covar_df)) {
    design <- model.matrix(~ treatment)
  } else {
    design <- model.matrix(~ treatment + ., data = data.frame(treatment = treatment, covar_df))
  }
  fit <- eBayes(lmFit(expr_mat, design))
  coef_name <- grep('treatment', colnames(design), value = TRUE)[1]
  tab <- topTable(fit, coef = coef_name, number = Inf, sort.by = 'P') %>%
    rownames_to_column('gene_symbol')
  list(tab = tab, fit = fit)
}

bh_within <- function(df, p_col = 'p_value') {
  df %>% mutate(FDR = p.adjust(.data[[p_col]], method = 'BH'))
}

smoke_df <- read_expr(file.path(data_dir, 'GSE18344_WT_medium_expression_genelevel.csv'))
lps_df   <- read_expr(file.path(data_dir, 'GSE132661_LPS_PBS_expression_genelevel.csv'))
meta_smoke <- read_csv(file.path(meta_dir, 'GSE18344_sample_annotation.csv'), show_col_types = FALSE)
meta_lps   <- read_csv(file.path(meta_dir, 'GSE132661_sample_annotation.csv'), show_col_types = FALSE)

expr_smoke <- collapse_to_gene(smoke_df)
expr_lps   <- collapse_to_gene(lps_df)
expr_smoke <- expr_smoke[, meta_smoke$gsm, drop = FALSE]
expr_lps   <- expr_lps[, meta_lps$gsm, drop = FALSE]

# Proxy scores
smoke_scores_long <- calc_proxy_scores(expr_smoke, markers)
lps_scores_long   <- calc_proxy_scores(expr_lps, markers)

smoke_scores <- smoke_scores_long %>%
  left_join(meta_smoke, by = c('sample' = 'gsm'))
lps_scores <- lps_scores_long %>%
  left_join(meta_lps, by = c('sample' = 'gsm'))

smoke_scores_wide <- smoke_scores %>%
  select(sample, cell_type, score) %>%
  pivot_wider(names_from = cell_type, values_from = score)

# Stats for smoke time series
smoke_stats <- bind_rows(lapply(unique(meta_smoke$timepoint), function(tp) {
  sub <- smoke_scores %>% filter(timepoint == tp)
  bind_rows(lapply(unique(sub$cell_type), function(ct) {
    dat <- sub %>% filter(cell_type == ct)
    tst <- t.test(score ~ treatment, data = dat)
    data.frame(
      dataset = 'Smoke_time_series',
      comparison = paste(tp, ': Smoke vs Sham'),
      cell_type = ct,
      mean_Sham = mean(dat$score[dat$treatment == 'Sham']),
      mean_Smoke = mean(dat$score[dat$treatment == 'Smoke']),
      diff = mean(dat$score[dat$treatment == 'Smoke']) - mean(dat$score[dat$treatment == 'Sham']),
      p_value = tst$p.value
    )
  })) %>% bh_within()
}))

# Stats for LPS/PBS
lps_stats <- bind_rows(lapply(unique(lps_scores$cell_type), function(ct) {
  dat <- lps_scores %>% filter(cell_type == ct)
  tst <- t.test(score ~ treatment, data = dat)
  data.frame(
    dataset = 'LPS_validation',
    comparison = 'LPS vs PBS',
    cell_type = ct,
    mean_PBS = mean(dat$score[dat$treatment == 'PBS']),
    mean_LPS = mean(dat$score[dat$treatment == 'LPS']),
    diff = mean(dat$score[dat$treatment == 'LPS']) - mean(dat$score[dat$treatment == 'PBS']),
    p_value = tst$p.value
  )
})) %>% bh_within()

proxy_stats <- bind_rows(smoke_stats, lps_stats)

# Robustness analysis for smoke time series
robust_list <- list()
core_rows <- list()
for (tp in unique(meta_smoke$timepoint)) {
  meta_sub <- meta_smoke %>% filter(timepoint == tp)
  expr_sub <- expr_smoke[, meta_sub$gsm, drop = FALSE]
  fit_orig <- run_limma_basic(expr_sub, meta_sub$treatment)
  covars <- smoke_scores_wide %>% filter(sample %in% meta_sub$gsm) %>% arrange(match(sample, meta_sub$gsm)) %>%
    select(Neutrophil, Macrophage, T_cell)
  fit_adj <- run_limma_basic(expr_sub, meta_sub$treatment, covars)

  merge_tab <- fit_orig$tab %>%
    select(gene_symbol, logFC, P.Value, adj.P.Val, t) %>%
    rename(orig_logFC = logFC, orig_P = P.Value, orig_FDR = adj.P.Val, orig_t = t) %>%
    inner_join(
      fit_adj$tab %>% select(gene_symbol, logFC, P.Value, adj.P.Val, t) %>%
        rename(adj_logFC = logFC, adj_P = P.Value, adj_FDR = adj.P.Val, adj_t = t),
      by = 'gene_symbol'
    )
  merge_tab$timepoint <- tp
  robust_list[[tp]] <- merge_tab

  corr_val <- cor(merge_tab$orig_t, merge_tab$adj_t, use = 'pairwise.complete.obs')
  robust_summary <- data.frame(
    timepoint = tp,
    cor_t = corr_val,
    orig_deg_fdr = sum(merge_tab$orig_FDR < DEG_FDR_CUTOFF, na.rm = TRUE),
    adj_deg_fdr = sum(merge_tab$adj_FDR < DEG_FDR_CUTOFF, na.rm = TRUE),
    orig_deg_fdr_logfc = sum(merge_tab$orig_FDR < DEG_FDR_CUTOFF & abs(merge_tab$orig_logFC) >= DEG_LOGFC_CUTOFF, na.rm = TRUE),
    adj_deg_fdr_logfc = sum(merge_tab$adj_FDR < DEG_FDR_CUTOFF & abs(merge_tab$adj_logFC) >= DEG_LOGFC_CUTOFF, na.rm = TRUE)
  )
  if (tp == unique(meta_smoke$timepoint)[1]) {
    global_robustness <- robust_summary
  } else {
    global_robustness <- bind_rows(global_robustness, robust_summary)
  }

  cg <- merge_tab %>% filter(gene_symbol %in% core_genes)
  core_rows[[tp]] <- cg
}
core_adjusted <- bind_rows(core_rows)

# Export sample-level proxy scores
smoke_proxy_by_sample <- smoke_scores %>% select(sample, timepoint, treatment, cell_type, score) %>%
  pivot_wider(names_from = cell_type, values_from = score)
lps_proxy_by_sample <- lps_scores %>% select(sample, treatment, cell_type, score) %>%
  pivot_wider(names_from = cell_type, values_from = score)

# Workbook
wb <- createWorkbook()
addWorksheet(wb, 'Smoke_proxy_by_sample'); writeData(wb, 'Smoke_proxy_by_sample', smoke_proxy_by_sample)
addWorksheet(wb, 'LPS_proxy_by_sample');   writeData(wb, 'LPS_proxy_by_sample', lps_proxy_by_sample)
addWorksheet(wb, 'Proxy_score_stats');     writeData(wb, 'Proxy_score_stats', proxy_stats)
addWorksheet(wb, 'Global_robustness');     writeData(wb, 'Global_robustness', global_robustness)
addWorksheet(wb, 'Core_genes_adjusted');   writeData(wb, 'Core_genes_adjusted', core_adjusted)
for (tp in names(robust_list)) {
  addWorksheet(wb, paste0('Adj_', tp))
  writeData(wb, paste0('Adj_', tp), robust_list[[tp]])
}
addWorksheet(wb, 'Readme')
writeData(wb, 'Readme', data.frame(
  note = c(
    'Marker-based proxy score analysis for neutrophils, macrophages, and T cells.',
    'Smoke time series uses GSE18344 WT + medium-dose samples (24 total).',
    'Validation set uses GSE132661 PBS/LPS samples (6 total).',
    'Adjusted models include all three proxy scores as covariates.'
  )
))
saveWorkbook(wb, file.path(res_dir, 'marker_proxy_score_results.xlsx'), overwrite = TRUE)

# Figures
p_smoke <- ggplot(smoke_scores, aes(x = interaction(timepoint, treatment, sep = '_'), y = score)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.15, alpha = 0.8) +
  facet_wrap(~ cell_type, scales = 'free_y', ncol = 1) +
  theme_bw(base_size = 11) +
  labs(x = NULL, y = 'Proxy score', title = 'Smoke time-series marker-based proxy scores') +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), plot.title = element_text(hjust = 0.5))
ggsave(file.path(fig_dir, 'smoke_marker_proxy_scores.png'), p_smoke, width = 8, height = 10, dpi = 300)

p_lps <- ggplot(lps_scores, aes(x = treatment, y = score)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.12, alpha = 0.8) +
  facet_wrap(~ cell_type, scales = 'free_y', ncol = 1) +
  theme_bw(base_size = 11) +
  labs(x = NULL, y = 'Proxy score', title = 'LPS validation marker-based proxy scores') +
  theme(plot.title = element_text(hjust = 0.5))
ggsave(file.path(fig_dir, 'lps_marker_proxy_scores.png'), p_lps, width = 6, height = 8, dpi = 300)

robust_plot_df <- bind_rows(lapply(names(robust_list), function(tp) {
  robust_list[[tp]] %>% mutate(timepoint = tp)
}))
p_robust <- ggplot(robust_plot_df, aes(x = orig_t, y = adj_t)) +
  geom_point(alpha = 0.25, size = 0.6) +
  geom_smooth(method = 'lm', se = FALSE) +
  facet_wrap(~ timepoint, scales = 'free') +
  theme_bw(base_size = 11) +
  labs(x = 'Original moderated t statistic', y = 'Proxy-adjusted moderated t statistic', title = 'Robustness after proxy-score adjustment') +
  theme(plot.title = element_text(hjust = 0.5))
ggsave(file.path(fig_dir, 'smoke_proxy_adjustment_robustness.png'), p_robust, width = 10, height = 4, dpi = 300)

capture.output(sessionInfo(), file = file.path(res_dir, 'sessionInfo_analysis_proxy_score.txt'))
message('analysis_proxy_score.R completed successfully.')
