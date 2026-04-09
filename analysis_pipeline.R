#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(limma)
  library(readr)
  library(dplyr)
  library(tibble)
  library(stringr)
  library(openxlsx)
})

proj_dir <- getwd()
data_dir <- file.path(proj_dir, 'data', 'processed')
meta_dir <- file.path(proj_dir, 'metadata')
res_dir  <- file.path(proj_dir, 'results')
fig_dir  <- file.path(proj_dir, 'figures')
ref_dir  <- file.path(proj_dir, 'references')
if (!dir.exists(res_dir)) dir.create(res_dir, recursive = TRUE)
if (!dir.exists(fig_dir)) dir.create(fig_dir, recursive = TRUE)

DEG_FDR_CUTOFF   <- 0.05
DEG_LOGFC_CUTOFF <- 1

# Optional GSEA settings (only run when GMT is manually added)
GSEA_MIN_SIZE <- 10
GSEA_MAX_SIZE <- 500
GSEA_NPERM    <- 10000
GMT_PATH      <- file.path(ref_dir, 'c2.cp.all.v2022.1.Hs.symbols.gmt')

read_expression_table <- function(path) {
  ext <- tools::file_ext(path)
  if (tolower(ext) == 'csv') {
    read_csv(path, show_col_types = FALSE)
  } else {
    stop('Unsupported file extension: ', ext)
  }
}

collapse_to_gene <- function(df) {
  stopifnot(all(c('id', 'anno') %in% colnames(df)))
  sample_cols <- setdiff(colnames(df), c('id', 'anno'))
  expr <- as.matrix(df[, sample_cols, drop = FALSE])
  rownames(expr) <- df$id
  gene_symbols <- df$anno %>% as.character()
  gene_symbols <- stringr::str_replace_all(gene_symbols, '///.*$', '')
  gene_symbols <- stringr::str_replace_all(gene_symbols, '//.*$', '')
  gene_symbols <- stringr::str_replace_all(gene_symbols, '\\s+', '')
  gene_symbols[gene_symbols %in% c('', 'NA', 'NaN')] <- NA

  keep <- !is.na(gene_symbols)
  expr <- expr[keep, , drop = FALSE]
  gene_symbols <- gene_symbols[keep]

  vars <- apply(expr, 1, var, na.rm = TRUE)
  out <- tibble(probe_id = rownames(expr), gene_symbol = gene_symbols, probe_var = vars) %>%
    arrange(desc(probe_var)) %>%
    distinct(gene_symbol, .keep_all = TRUE)

  expr2 <- expr[out$probe_id, , drop = FALSE]
  rownames(expr2) <- out$gene_symbol
  expr2
}

run_limma <- function(expr_mat, meta, group_col = 'treatment', ref_label, test_label) {
  group <- factor(meta[[group_col]], levels = c(ref_label, test_label))
  design <- model.matrix(~0 + group)
  colnames(design) <- levels(group)
  contrast <- makeContrasts(contrasts = paste0(test_label, '-', ref_label), levels = design)
  fit <- lmFit(expr_mat, design)
  fit <- contrasts.fit(fit, contrast)
  fit <- eBayes(fit)
  tab <- topTable(fit, number = Inf, sort.by = 'P') %>%
    rownames_to_column('gene_symbol') %>%
    mutate(direction = case_when(
      adj.P.Val < DEG_FDR_CUTOFF & logFC >= DEG_LOGFC_CUTOFF ~ 'Up',
      adj.P.Val < DEG_FDR_CUTOFF & logFC <= -DEG_LOGFC_CUTOFF ~ 'Down',
      TRUE ~ 'NS'
    ))
  list(fit = fit, table = tab)
}

make_intersection_table <- function(gene_sets_named) {
  all_genes <- sort(unique(unlist(gene_sets_named)))
  inc <- sapply(gene_sets_named, function(gs) all_genes %in% gs)
  inc <- as.data.frame(inc)
  inc$gene_symbol <- all_genes
  inc$intersection_key <- apply(inc[, names(gene_sets_named), drop = FALSE], 1, function(x) {
    present <- names(gene_sets_named)[as.logical(x)]
    if (length(present) == 0) return('None')
    paste(present, collapse = ' & ')
  })
  detail <- inc %>%
    group_by(intersection_key) %>%
    summarise(n_genes = n(), genes = paste(gene_symbol, collapse = ', '), .groups = 'drop') %>%
    arrange(desc(n_genes))
  list(binary_membership = inc, intersection_detail = detail)
}

run_optional_gsea <- function(deg_table) {
  if (!file.exists(GMT_PATH)) return(NULL)
  if (!requireNamespace('fgsea', quietly = TRUE)) return(NULL)
  if (!requireNamespace('clusterProfiler', quietly = TRUE)) return(NULL)
  gmt <- clusterProfiler::read.gmt(GMT_PATH)
  colnames(gmt) <- c('term', 'gene')
  pathways <- split(gmt$gene, gmt$term)
  stats <- deg_table$t
  names(stats) <- deg_table$gene_symbol
  stats <- stats[!is.na(stats)]
  stats <- sort(stats, decreasing = TRUE)
  fg <- fgsea::fgseaSimple(
    pathways = pathways,
    stats = stats,
    nperm = GSEA_NPERM,
    minSize = GSEA_MIN_SIZE,
    maxSize = GSEA_MAX_SIZE
  )
  as.data.frame(fg) %>%
    arrange(padj, desc(abs(NES))) %>%
    mutate(
      Nominal_P = pval,
      FDR_q = padj,
      Leading_edge_genes = sapply(leadingEdge, function(x) paste(x, collapse = ', '))
    )
}

# Load local processed expression matrices
smoke_df <- read_expression_table(file.path(data_dir, 'GSE18344_WT_medium_expression_genelevel.csv'))
lps_df   <- read_expression_table(file.path(data_dir, 'GSE132661_LPS_PBS_expression_genelevel.csv'))
meta_smoke <- read_csv(file.path(meta_dir, 'GSE18344_sample_annotation.csv'), show_col_types = FALSE)
meta_lps   <- read_csv(file.path(meta_dir, 'GSE132661_sample_annotation.csv'), show_col_types = FALSE)

expr_smoke <- collapse_to_gene(smoke_df)
expr_lps   <- collapse_to_gene(lps_df)

meta_smoke <- meta_smoke %>% filter(gsm %in% colnames(expr_smoke))
expr_smoke <- expr_smoke[, meta_smoke$gsm, drop = FALSE]
meta_lps   <- meta_lps %>% filter(gsm %in% colnames(expr_lps))
expr_lps   <- expr_lps[, meta_lps$gsm, drop = FALSE]

comparisons <- list(
  Smoke_1day_vs_Control   = meta_smoke %>% filter(timepoint == '1day'),
  Smoke_2month_vs_Control = meta_smoke %>% filter(timepoint == '2month'),
  Smoke_5month_vs_Control = meta_smoke %>% filter(timepoint == '5month')
)

all_deg_tables <- list()
up_sets <- list()
down_sets <- list()

for (nm in names(comparisons)) {
  meta_sub <- comparisons[[nm]]
  expr_sub <- expr_smoke[, meta_sub$gsm, drop = FALSE]
  fitres <- run_limma(expr_sub, meta_sub, group_col = 'treatment', ref_label = 'Sham', test_label = 'Smoke')
  tab <- fitres$table %>% mutate(comparison = nm)
  all_deg_tables[[nm]] <- tab
  up_sets[[nm]] <- tab %>% filter(direction == 'Up') %>% pull(gene_symbol) %>% unique()
  down_sets[[nm]] <- tab %>% filter(direction == 'Down') %>% pull(gene_symbol) %>% unique()

  gsea_res <- run_optional_gsea(tab)
  if (!is.null(gsea_res)) {
    write.xlsx(gsea_res, file.path(res_dir, paste0(nm, '_GSEA_from_local_data.xlsx')), overwrite = TRUE)
  }
}

fitres_lps <- run_limma(expr_lps, meta_lps, group_col = 'treatment', ref_label = 'PBS', test_label = 'LPS')
tab_lps <- fitres_lps$table %>% mutate(comparison = 'LPS_vs_PBS')
all_deg_tables[['LPS_vs_PBS']] <- tab_lps
up_sets[['LPS_vs_PBS']] <- tab_lps %>% filter(direction == 'Up') %>% pull(gene_symbol) %>% unique()
down_sets[['LPS_vs_PBS']] <- tab_lps %>% filter(direction == 'Down') %>% pull(gene_symbol) %>% unique()

# Export complete DEG tables required by the reviewer
wb <- createWorkbook()
for (nm in names(all_deg_tables)) {
  addWorksheet(wb, nm)
  writeData(wb, nm, all_deg_tables[[nm]])
}
saveWorkbook(wb, file.path(res_dir, 'Supplementary_DEG_tables_all_comparisons.xlsx'), overwrite = TRUE)

# Intersection support tables
all_sets <- lapply(all_deg_tables, function(x) x %>% filter(direction != 'NS') %>% pull(gene_symbol) %>% unique())
inter_all  <- make_intersection_table(all_sets)
inter_up   <- make_intersection_table(up_sets)
inter_down <- make_intersection_table(down_sets)

wb2 <- createWorkbook()
addWorksheet(wb2, 'All_DEGs_binary');          writeData(wb2, 'All_DEGs_binary', inter_all$binary_membership)
addWorksheet(wb2, 'All_DEGs_intersections');   writeData(wb2, 'All_DEGs_intersections', inter_all$intersection_detail)
addWorksheet(wb2, 'Up_DEGs_binary');           writeData(wb2, 'Up_DEGs_binary', inter_up$binary_membership)
addWorksheet(wb2, 'Up_DEGs_intersections');    writeData(wb2, 'Up_DEGs_intersections', inter_up$intersection_detail)
addWorksheet(wb2, 'Down_DEGs_binary');         writeData(wb2, 'Down_DEGs_binary', inter_down$binary_membership)
addWorksheet(wb2, 'Down_DEGs_intersections');  writeData(wb2, 'Down_DEGs_intersections', inter_down$intersection_detail)
saveWorkbook(wb2, file.path(res_dir, 'Supplementary_Table_S3_intersection_lists.xlsx'), overwrite = TRUE)

capture.output(sessionInfo(), file = file.path(res_dir, 'sessionInfo_analysis_pipeline.txt'))
message('analysis_pipeline.R completed successfully.')
