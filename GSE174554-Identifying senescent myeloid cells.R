# ============================================================
# Cell type-level senescence analysis
# CDKN1A / CDKN2A / SenMayo score / SenMayo-high cells
# 新 Rscript 起点
# 图先不保存，只显示
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(Matrix)
  library(patchwork)
})

# ============================================================
# 1. 读取最终注释后的对象
# ============================================================

rds_file <- "/home/sjq/GSE174554 30v30/results/rds/GSE174554_singlet_res0.1_final_annotated.rds"

gse <- readRDS(rds_file)

DefaultAssay(gse) <- "RNA"

celltype_order <- c(
  "Tumor",
  "Oligodendrocyte",
  "Myeloid",
  "Mesenchymal",
  "Astrocyte",
  "Neuron",
  "T_cell",
  "Unknown"
)

gse$celltype_final <- factor(
  as.character(gse$celltype_final),
  levels = celltype_order
)

celltype_cols <- c(
  "Tumor"           = "#AFA2D5",
  "Oligodendrocyte" = "#80B8D1",
  "Myeloid"         = "#7DC3C2",
  "Mesenchymal"     = "#88C9AA",
  "Astrocyte"       = "#C6DB72",
  "Neuron"          = "#D29BC0",
  "T_cell"          = "#E6B98C",
  "Unknown"         = "#B8B8B8"
)

cat("\n===== Final cell type counts =====\n")
print(table(gse$celltype_final))




# ============================================================
# 2. Human SenMayo 125 genes
# 文献补充文件提供的人类基因，不再读 GSEA / MSigDB
# ============================================================

senmayo125_genes <- c(
  "ACVR1B", "ANG", "ANGPT1", "ANGPTL4", "AREG", "AXL", "BEX3",
  "BMP2", "BMP6", "C3", "CCL1", "CCL13", "CCL16", "CCL2",
  "CCL20", "CCL24", "CCL26", "CCL3", "CCL3L1", "CCL4", "CCL5",
  "CCL7", "CCL8", "CD55", "CD9", "CSF1", "CSF2", "CSF2RB",
  "CST4", "CTNNB1", "CTSB", "CXCL1", "CXCL10", "CXCL12",
  "CXCL16", "CXCL2", "CXCL3", "CXCL8", "CXCR2", "DKK1", "EDN1",
  "EGF", "EGFR", "EREG", "ESM1", "ETS2", "FAS", "FGF1", "FGF2",
  "FGF7", "GDF15", "GEM", "GMFG", "HGF", "HMGB1", "ICAM1",
  "ICAM3", "IGF1", "IGFBP1", "IGFBP2", "IGFBP3", "IGFBP4",
  "IGFBP5", "IGFBP6", "IGFBP7", "IL10", "IL13", "IL15", "IL18",
  "IL1A", "IL1B", "IL2", "IL32", "IL6", "IL6ST", "IL7", "INHA",
  "IQGAP2", "ITGA2", "ITPKA", "JUN", "KITLG", "LCP1", "MIF",
  "MMP1", "MMP10", "MMP12", "MMP13", "MMP14", "MMP2", "MMP3",
  "MMP9", "NAP1L4", "NRG1", "PAPPA", "PECAM1", "PGF", "PIGF",
  "PLAT", "PLAU", "PLAUR", "PTBP1", "PTGER2", "PTGES", "RPS6KA5",
  "SCAMP4", "SELPLG", "SEMA3F", "SERPINB4", "SERPINE1",
  "SERPINE2", "SPP1", "SPX", "TIMP2", "TNF", "TNFRSF10C",
  "TNFRSF11B", "TNFRSF1A", "TNFRSF1B", "TUBGCP2", "VEGFA",
  "VEGFC", "VGF", "WNT16", "WNT2"
)

senmayo_genes_use <- intersect(senmayo125_genes, rownames(gse))

cat("\n===== SenMayo 125 genes =====\n")
cat("Input genes:", length(senmayo125_genes), "\n")
cat("Matched genes:", length(senmayo_genes_use), "\n")
cat("Missing genes:", length(setdiff(senmayo125_genes, rownames(gse))), "\n")
print(senmayo_genes_use)

if (length(senmayo_genes_use) < 50) {
  stop("SenMayo 匹配基因过少，请检查对象基因名。")
}



# ============================================================
# 3. 计算 CDKN1A / CDKN2A / SenMayo AUCell
# ============================================================

DefaultAssay(gse) <- "RNA"

expr_data <- Seurat::GetAssayData(gse, assay = "RNA", slot = "data")
senmayo_genes_use <- intersect(senmayo125_genes, rownames(gse))

# CDKN1A / CDKN2A
gse$CDKN1A_expr <- if ("CDKN1A" %in% rownames(expr_data)) {
  as.numeric(expr_data["CDKN1A", colnames(gse)])
} else {
  NA_real_
}

gse$CDKN2A_expr <- if ("CDKN2A" %in% rownames(expr_data)) {
  as.numeric(expr_data["CDKN2A", colnames(gse)])
} else {
  NA_real_
}

# AUCell SenMayo score
library(AUCell)

set.seed(123)

auc_rankings <- AUCell::AUCell_buildRankings(
  expr_data,
  plotStats = FALSE,
  verbose = TRUE
)

auc_scores <- AUCell::AUCell_calcAUC(
  geneSets = list(SenMayo = senmayo_genes_use),
  rankings = auc_rankings,
  aucMaxRank = ceiling(0.05 * nrow(expr_data))
)

gse$SenMayo_AUCell <- as.numeric(
  SummarizedExperiment::assay(auc_scores)["SenMayo", colnames(gse)]
)

# 敏感性评分：gene-wise z-score mean
sen_mat <- as.matrix(expr_data[senmayo_genes_use, , drop = FALSE])
sen_z <- t(scale(t(sen_mat)))
sen_z[is.na(sen_z)] <- 0
sen_z[sen_z > 2.5] <- 2.5
sen_z[sen_z < -2.5] <- -2.5
gse$SenMayo_zmean <- colMeans(sen_z)

# SenMayo genes detected
gse$SenMayo_n_genes_pos <- Matrix::colSums(expr_data[senmayo_genes_use, , drop = FALSE] > 0)
gse$SenMayo_pct_genes_pos <- gse$SenMayo_n_genes_pos / length(senmayo_genes_use) * 100

# SenMayo-high
senmayo_auc_cutoff <- quantile(gse$SenMayo_AUCell, 0.80, na.rm = TRUE)

gse$SenMayo_high <- gse$SenMayo_AUCell >= senmayo_auc_cutoff

gse$SenMayo_high_CDKN1A_or_CDKN2A_pos <- gse$SenMayo_high &
  (gse$CDKN1A_expr > 0 | gse$CDKN2A_expr > 0)

cat("Matched SenMayo genes:", length(senmayo_genes_use), "\n")
cat("SenMayo AUCell top20 cutoff:", senmayo_auc_cutoff, "\n")
cat("SenMayo-high cells:", sum(gse$SenMayo_high, na.rm = TRUE), "\n")
cat("SenMayo-high & CDKN1A/CDKN2A+ cells:",
    sum(gse$SenMayo_high_CDKN1A_or_CDKN2A_pos, na.rm = TRUE), "\n")

# ============================================================
# 4. 构建 cell-level 数据表
# ============================================================

gse$celltype_final <- factor(
  as.character(gse$celltype_final),
  levels = celltype_order
)

cell_sen_df <- data.frame(
  cell = colnames(gse),
  celltype_final = as.character(gse$celltype_final),
  sample_uid = as.character(gse$sample_uid),
  pair = as.character(gse$pair),
  progression = as.character(gse$progression),
  CDKN1A = gse$CDKN1A_expr,
  CDKN2A = gse$CDKN2A_expr,
  SenMayo_AUCell = gse$SenMayo_AUCell,
  SenMayo_zmean = gse$SenMayo_zmean,
  SenMayo_n_genes_pos = gse$SenMayo_n_genes_pos,
  SenMayo_pct_genes_pos = gse$SenMayo_pct_genes_pos,
  SenMayo_high = gse$SenMayo_high,
  SenMayo_high_CDKN1A_or_CDKN2A_pos = gse$SenMayo_high_CDKN1A_or_CDKN2A_pos,
  stringsAsFactors = FALSE
)

cell_sen_df$celltype_final <- factor(cell_sen_df$celltype_final, levels = celltype_order)

head(cell_sen_df)



# ============================================================
# 5. sample × celltype 汇总
# ============================================================

sample_celltype_sen <- cell_sen_df %>%
  dplyr::group_by(celltype_final, sample_uid, pair, progression) %>%
  dplyr::summarise(
    n_cells = dplyr::n(),
    mean_CDKN1A = mean(CDKN1A, na.rm = TRUE),
    mean_CDKN2A = mean(CDKN2A, na.rm = TRUE),
    pct_CDKN1A_pos = mean(CDKN1A > 0, na.rm = TRUE) * 100,
    pct_CDKN2A_pos = mean(CDKN2A > 0, na.rm = TRUE) * 100,
    mean_SenMayo_AUCell = mean(SenMayo_AUCell, na.rm = TRUE),
    mean_SenMayo_zmean = mean(SenMayo_zmean, na.rm = TRUE),
    mean_SenMayo_pct_genes_pos = mean(SenMayo_pct_genes_pos, na.rm = TRUE),
    pct_SenMayo_high = mean(SenMayo_high, na.rm = TRUE) * 100,
    pct_SenMayo_high_CDKN1A_or_CDKN2A_pos =
      mean(SenMayo_high_CDKN1A_or_CDKN2A_pos, na.rm = TRUE) * 100,
    .groups = "drop"
  ) %>%
  dplyr::filter(n_cells >= 20)

print(table(sample_celltype_sen$celltype_final))





# ============================================================
# 6. 统计
# ============================================================

metric_cols <- c(
  "mean_CDKN1A",
  "mean_CDKN2A",
  "pct_CDKN1A_pos",
  "pct_CDKN2A_pos",
  "mean_SenMayo_AUCell",
  "mean_SenMayo_zmean",
  "mean_SenMayo_pct_genes_pos",
  "pct_SenMayo_high",
  "pct_SenMayo_high_CDKN1A_or_CDKN2A_pos"
)

metric_labels <- c(
  mean_CDKN1A = "CDKN1A mean expression",
  mean_CDKN2A = "CDKN2A mean expression",
  pct_CDKN1A_pos = "CDKN1A+ cells (%)",
  pct_CDKN2A_pos = "CDKN2A+ cells (%)",
  mean_SenMayo_AUCell = "SenMayo AUCell score",
  mean_SenMayo_zmean = "SenMayo z-score",
  mean_SenMayo_pct_genes_pos = "SenMayo genes detected (%)",
  pct_SenMayo_high = "SenMayo-high cells (%)",
  pct_SenMayo_high_CDKN1A_or_CDKN2A_pos =
    "SenMayo-high & CDKN1A/CDKN2A+ cells (%)"
)

metric_long <- sample_celltype_sen %>%
  dplyr::select(celltype_final, sample_uid, dplyr::all_of(metric_cols)) %>%
  tidyr::pivot_longer(
    cols = dplyr::all_of(metric_cols),
    names_to = "metric",
    values_to = "value"
  ) %>%
  dplyr::mutate(
    metric_label = metric_labels[metric],
    celltype_final = factor(celltype_final, levels = celltype_order)
  )

kw_stats <- do.call(rbind, lapply(metric_cols, function(m) {
  x <- metric_long %>% dplyr::filter(metric == m)
  kt <- kruskal.test(value ~ celltype_final, data = x)
  data.frame(metric = m, metric_label = metric_labels[m], p_value = kt$p.value)
}))

kw_stats$p_adj_BH <- p.adjust(kw_stats$p_value, method = "BH")

print(kw_stats, row.names = FALSE)










fig_dir <- "/home/sjq/GSE174554 30v30/results/figures"
table_dir <- "/home/sjq/GSE174554 30v30/results/tables"

while (grDevices::dev.cur() > 1) grDevices::dev.off()

# ============================================================
# 简洁统计函数
# ============================================================

get_stats <- function(df, metrics, prefix) {
  
  d <- df %>% dplyr::filter(metric %in% metrics)
  
  summary_tab <- d %>%
    dplyr::group_by(metric, metric_label, celltype_final) %>%
    dplyr::summarise(
      n = dplyr::n(),
      mean = mean(value, na.rm = TRUE),
      median = median(value, na.rm = TRUE),
      sd = sd(value, na.rm = TRUE),
      sem = sd(value, na.rm = TRUE) / sqrt(dplyr::n()),
      q25 = stats::quantile(value, 0.25, na.rm = TRUE),
      q75 = stats::quantile(value, 0.75, na.rm = TRUE),
      .groups = "drop"
    )
  
  kw_tab <- do.call(rbind, lapply(metrics, function(m) {
    x <- d %>% dplyr::filter(metric == m)
    kt <- stats::kruskal.test(value ~ celltype_final, data = x)
    data.frame(
      metric = m,
      metric_label = unique(x$metric_label)[1],
      p_value = kt$p.value
    )
  }))
  kw_tab$p_adj_BH <- stats::p.adjust(kw_tab$p_value, method = "BH")
  
  wilcox_tab <- do.call(rbind, lapply(metrics, function(m) {
    x <- d %>% dplyr::filter(metric == m)
    
    do.call(rbind, lapply(celltype_order, function(ct) {
      v1 <- x$value[x$celltype_final == ct]
      v2 <- x$value[x$celltype_final != ct]
      
      p <- if (length(v1) >= 2 && length(v2) >= 2) {
        stats::wilcox.test(v1, v2)$p.value
      } else {
        NA_real_
      }
      
      data.frame(
        metric = m,
        metric_label = unique(x$metric_label)[1],
        celltype_final = ct,
        n_ct = length(v1),
        n_rest = length(v2),
        mean_ct = mean(v1, na.rm = TRUE),
        mean_rest = mean(v2, na.rm = TRUE),
        median_ct = median(v1, na.rm = TRUE),
        median_rest = median(v2, na.rm = TRUE),
        delta_mean = mean(v1, na.rm = TRUE) - mean(v2, na.rm = TRUE),
        p_value = p
      )
    }))
  }))
  
  wilcox_tab$p_adj_BH <- ave(
    wilcox_tab$p_value,
    wilcox_tab$metric,
    FUN = function(x) stats::p.adjust(x, method = "BH")
  )
  
  utils::write.csv(summary_tab, file.path(table_dir, paste0(prefix, "_summary.csv")), row.names = FALSE)
  utils::write.csv(kw_tab, file.path(table_dir, paste0(prefix, "_kruskal.csv")), row.names = FALSE)
  utils::write.csv(wilcox_tab, file.path(table_dir, paste0(prefix, "_one_vs_rest_wilcox.csv")), row.names = FALSE)
  
  list(summary = summary_tab, kruskal = kw_tab, wilcox = wilcox_tab)
}

# ============================================================
# 后续绘图 + 统计导出
# ============================================================

stats_dir <- file.path(table_dir, "senescence_celltype_stats")
dir.create(stats_dir, recursive = TRUE, showWarnings = FALSE)

table_dir_old <- table_dir
table_dir <- stats_dir

while (grDevices::dev.cur() > 1) grDevices::dev.off()





# ============================================================
# pairwise Wilcoxon 函数：两两比较
# ============================================================

get_pairwise <- function(df, metrics, prefix) {
  
  out <- do.call(rbind, lapply(metrics, function(m) {
    x <- df %>% dplyr::filter(metric == m)
    cp <- combn(celltype_order, 2, simplify = FALSE)
    
    do.call(rbind, lapply(cp, function(z) {
      v1 <- x$value[x$celltype_final == z[1]]
      v2 <- x$value[x$celltype_final == z[2]]
      
      p <- if (length(v1) >= 2 && length(v2) >= 2) {
        stats::wilcox.test(v1, v2, exact = FALSE)$p.value
      } else {
        NA_real_
      }
      
      data.frame(
        metric = m,
        metric_label = unique(x$metric_label)[1],
        group1 = z[1],
        group2 = z[2],
        n_group1 = length(v1),
        n_group2 = length(v2),
        mean_group1 = mean(v1, na.rm = TRUE),
        mean_group2 = mean(v2, na.rm = TRUE),
        median_group1 = median(v1, na.rm = TRUE),
        median_group2 = median(v2, na.rm = TRUE),
        delta_mean = mean(v1, na.rm = TRUE) - mean(v2, na.rm = TRUE),
        p_value = p
      )
    }))
  }))
  
  out$p_adj_BH <- ave(
    out$p_value,
    out$metric,
    FUN = function(x) stats::p.adjust(x, method = "BH")
  )
  
  utils::write.csv(
    out,
    file.path(stats_dir, paste0(prefix, "_pairwise_wilcox.csv")),
    row.names = FALSE
  )
  
  out
}




# ============================================================
# 通用画图函数
# ============================================================

plot_violin_metric <- function(df, metrics, title_text, ylab_text) {
  
  df %>%
    dplyr::filter(metric %in% metrics) %>%
    dplyr::mutate(
      metric_label = factor(metric_label, levels = metric_labels[metrics])
    ) %>%
    ggplot2::ggplot(
      ggplot2::aes(x = celltype_final, y = value, fill = celltype_final)
    ) +
    ggplot2::geom_violin(
      scale = "width",
      trim = TRUE,
      color = NA,
      alpha = 0.75
    ) +
    ggplot2::geom_boxplot(
      width = 0.14,
      outlier.shape = NA,
      fill = "white",
      color = "grey25",
      linewidth = 0.35
    ) +
    ggplot2::geom_point(
      ggplot2::aes(color = celltype_final),
      position = ggplot2::position_jitter(width = 0.12, height = 0),
      size = 1.25,
      alpha = 0.55
    ) +
    ggplot2::facet_wrap(~ metric_label, scales = "free_y", nrow = 1) +
    ggplot2::scale_fill_manual(values = celltype_cols) +
    ggplot2::scale_color_manual(values = celltype_cols) +
    ggplot2::theme_classic(base_size = 13) +
    ggplot2::theme(
      axis.title.x = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(
        angle = 45,
        hjust = 1,
        face = "bold",
        color = "black"
      ),
      axis.text.y = ggplot2::element_text(color = "black"),
      strip.background = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(face = "bold"),
      legend.position = "none",
      plot.title = ggplot2::element_text(hjust = 0.5, face = "bold")
    ) +
    ggplot2::ylab(ylab_text) +
    ggplot2::ggtitle(title_text)
}






# ============================================================
# Figure 1
# ============================================================

fig1_metrics <- c(
  "mean_CDKN1A",
  "mean_CDKN2A",
  "mean_SenMayo_AUCell"
)

fig1_prefix <- "Fig1_score_CDKN1A_CDKN2A_SenMayo_AUCell"

fig1_stats <- get_stats(metric_long, fig1_metrics, fig1_prefix)
fig1_pairwise <- get_pairwise(metric_long, fig1_metrics, fig1_prefix)

p_score <- plot_violin_metric(
  df = metric_long,
  metrics = fig1_metrics,
  title_text = "CDKN1A, CDKN2A and SenMayo activity across cell types",
  ylab_text = "Sample-level value"
)

ggplot2::ggsave(
  filename = file.path(fig_dir, paste0(fig1_prefix, ".pdf")),
  plot = p_score,
  device = "pdf",
  width = 14,
  height = 6,
  useDingbats = FALSE
)

cat("\nSaved Figure 1:\n")
cat(file.path(fig_dir, paste0(fig1_prefix, ".pdf")), "\n")
cat("\nFigure 1 statistics saved in:\n")
cat(stats_dir, "\n")















# ============================================================
# Figure 2
# ============================================================

fig2_metrics <- c(
  "pct_CDKN1A_pos",
  "pct_CDKN2A_pos",
  "pct_SenMayo_high",
  "pct_SenMayo_high_CDKN1A_or_CDKN2A_pos"
)

fig2_prefix <- "Fig2_fraction_CDKN1A_CDKN2A_SenMayo_high"

fig2_stats <- get_stats(metric_long, fig2_metrics, fig2_prefix)
fig2_pairwise <- get_pairwise(metric_long, fig2_metrics, fig2_prefix)

p_fraction <- plot_violin_metric(
  df = metric_long,
  metrics = fig2_metrics,
  title_text = "Senescence-like cell fractions across cell types",
  ylab_text = "Positive / high cells (%)"
)

ggplot2::ggsave(
  filename = file.path(fig_dir, paste0(fig2_prefix, ".pdf")),
  plot = p_fraction,
  device = "pdf",
  width = 16,
  height = 6,
  useDingbats = FALSE
)

cat("\nSaved Figure 2:\n")
cat(file.path(fig_dir, paste0(fig2_prefix, ".pdf")), "\n")
cat("\nFigure 2 statistics saved in:\n")
cat(stats_dir, "\n")









# ============================================================
# Figure 3
# ============================================================

fig3_prefix <- "Fig3_composition_SenMayo_high_cells"

senhigh_tab <- cell_sen_df %>%
  dplyr::count(celltype_final, SenMayo_high, name = "n") %>%
  tidyr::pivot_wider(
    names_from = SenMayo_high,
    values_from = n,
    values_fill = 0
  )

colnames(senhigh_tab) <- gsub("^FALSE$", "n_not_high", colnames(senhigh_tab))
colnames(senhigh_tab) <- gsub("^TRUE$", "n_high", colnames(senhigh_tab))

senhigh_tab <- senhigh_tab %>%
  dplyr::mutate(
    total = n_high + n_not_high,
    pct_high_within_celltype = n_high / total * 100,
    pct_among_all_high = n_high / sum(n_high) * 100,
    celltype_final = factor(celltype_final, levels = celltype_order)
  ) %>%
  dplyr::arrange(celltype_final)

senhigh_chisq <- stats::chisq.test(
  table(cell_sen_df$celltype_final, cell_sen_df$SenMayo_high)
)

senhigh_chisq_tab <- data.frame(
  test = "Chi-square: celltype vs SenMayo_high",
  statistic = as.numeric(senhigh_chisq$statistic),
  df = as.numeric(senhigh_chisq$parameter),
  p_value = senhigh_chisq$p.value
)

senhigh_fisher <- do.call(rbind, lapply(celltype_order, function(ct) {
  
  a <- sum(cell_sen_df$celltype_final == ct & cell_sen_df$SenMayo_high)
  b <- sum(cell_sen_df$celltype_final == ct & !cell_sen_df$SenMayo_high)
  c <- sum(cell_sen_df$celltype_final != ct & cell_sen_df$SenMayo_high)
  d <- sum(cell_sen_df$celltype_final != ct & !cell_sen_df$SenMayo_high)
  
  ft <- stats::fisher.test(matrix(c(a, b, c, d), nrow = 2, byrow = TRUE))
  
  data.frame(
    celltype_final = ct,
    n_high_in_celltype = a,
    n_not_high_in_celltype = b,
    n_high_in_rest = c,
    n_not_high_in_rest = d,
    odds_ratio = as.numeric(ft$estimate),
    p_value = ft$p.value
  )
}))

senhigh_fisher$p_adj_BH <- stats::p.adjust(
  senhigh_fisher$p_value,
  method = "BH"
)

utils::write.csv(
  senhigh_tab,
  file.path(stats_dir, paste0(fig3_prefix, "_summary.csv")),
  row.names = FALSE
)

utils::write.csv(
  senhigh_chisq_tab,
  file.path(stats_dir, paste0(fig3_prefix, "_chisq.csv")),
  row.names = FALSE
)

utils::write.csv(
  senhigh_fisher,
  file.path(stats_dir, paste0(fig3_prefix, "_one_vs_rest_fisher.csv")),
  row.names = FALSE
)

p_comp <- ggplot2::ggplot(
  senhigh_tab,
  ggplot2::aes(x = celltype_final, y = pct_among_all_high, fill = celltype_final)
) +
  ggplot2::geom_col(
    width = 0.72,
    color = "white",
    linewidth = 0.25,
    alpha = 0.9
  ) +
  ggplot2::geom_text(
    ggplot2::aes(label = sprintf("%.1f%%", pct_among_all_high)),
    vjust = -0.35,
    size = 3.5,
    fontface = "bold"
  ) +
  ggplot2::scale_fill_manual(values = celltype_cols) +
  ggplot2::theme_classic(base_size = 13) +
  ggplot2::theme(
    axis.title.x = ggplot2::element_blank(),
    axis.text.x = ggplot2::element_text(
      angle = 45,
      hjust = 1,
      face = "bold",
      color = "black"
    ),
    axis.text.y = ggplot2::element_text(color = "black"),
    legend.position = "none",
    plot.title = ggplot2::element_text(hjust = 0.5, face = "bold")
  ) +
  ggplot2::ylab("Composition among SenMayo-high cells (%)") +
  ggplot2::ggtitle("Cell type composition of SenMayo-high cells")

ggplot2::ggsave(
  filename = file.path(fig_dir, paste0(fig3_prefix, ".pdf")),
  plot = p_comp,
  device = "pdf",
  width = 7,
  height = 5.5,
  useDingbats = FALSE
)

cat("\nSaved Figure 3:\n")
cat(file.path(fig_dir, paste0(fig3_prefix, ".pdf")), "\n")
cat("\nFigure 3 statistics saved in:\n")
cat(stats_dir, "\n")









#改进画图效果
#1. Figure 1 / Figure 2 小提琴图不再画散点。
#2. 删除 SenMayo-high & CDKN1A/CDKN2A+ 这一项。
#3. 每张图对应统计文件单独保存。
#4. 统计文件统一放到 table_dir/senescence_celltype_stats。
#5. 图仍保存到原 fig_dir。




# ============================================================
# Re-generate Figure 1-3 + statistics
# ============================================================

fig_dir <- "/home/sjq/GSE174554 30v30/results/figures"
table_dir <- "/home/sjq/GSE174554 30v30/results/tables"
stats_dir <- file.path(table_dir, "senescence_celltype_stats")
dir.create(stats_dir, recursive = TRUE, showWarnings = FALSE)

while (grDevices::dev.cur() > 1) grDevices::dev.off()

# ----------------------------
# statistic functions
# ----------------------------

save_stats <- function(df, metrics, prefix) {
  
  d <- df %>% dplyr::filter(metric %in% metrics)
  
  summary_tab <- d %>%
    dplyr::group_by(metric, metric_label, celltype_final) %>%
    dplyr::summarise(
      n = dplyr::n(),
      mean = mean(value, na.rm = TRUE),
      median = median(value, na.rm = TRUE),
      sd = sd(value, na.rm = TRUE),
      sem = sd(value, na.rm = TRUE) / sqrt(dplyr::n()),
      q25 = stats::quantile(value, 0.25, na.rm = TRUE),
      q75 = stats::quantile(value, 0.75, na.rm = TRUE),
      .groups = "drop"
    )
  
  kw_tab <- do.call(rbind, lapply(metrics, function(m) {
    x <- d %>% dplyr::filter(metric == m)
    kt <- stats::kruskal.test(value ~ celltype_final, data = x)
    data.frame(metric = m, metric_label = unique(x$metric_label)[1], p_value = kt$p.value)
  }))
  kw_tab$p_adj_BH <- stats::p.adjust(kw_tab$p_value, method = "BH")
  
  one_vs_rest <- do.call(rbind, lapply(metrics, function(m) {
    x <- d %>% dplyr::filter(metric == m)
    do.call(rbind, lapply(celltype_order, function(ct) {
      v1 <- x$value[x$celltype_final == ct]
      v2 <- x$value[x$celltype_final != ct]
      p <- if (length(v1) >= 2 && length(v2) >= 2) stats::wilcox.test(v1, v2, exact = FALSE)$p.value else NA_real_
      data.frame(
        metric = m,
        metric_label = unique(x$metric_label)[1],
        celltype_final = ct,
        n_ct = length(v1),
        n_rest = length(v2),
        mean_ct = mean(v1, na.rm = TRUE),
        mean_rest = mean(v2, na.rm = TRUE),
        median_ct = median(v1, na.rm = TRUE),
        median_rest = median(v2, na.rm = TRUE),
        delta_mean = mean(v1, na.rm = TRUE) - mean(v2, na.rm = TRUE),
        p_value = p
      )
    }))
  }))
  one_vs_rest$p_adj_BH <- ave(one_vs_rest$p_value, one_vs_rest$metric, FUN = function(x) stats::p.adjust(x, "BH"))
  
  pairwise_tab <- do.call(rbind, lapply(metrics, function(m) {
    x <- d %>% dplyr::filter(metric == m)
    comps <- combn(celltype_order, 2, simplify = FALSE)
    do.call(rbind, lapply(comps, function(cp) {
      v1 <- x$value[x$celltype_final == cp[1]]
      v2 <- x$value[x$celltype_final == cp[2]]
      p <- if (length(v1) >= 2 && length(v2) >= 2) stats::wilcox.test(v1, v2, exact = FALSE)$p.value else NA_real_
      data.frame(
        metric = m,
        metric_label = unique(x$metric_label)[1],
        group1 = cp[1],
        group2 = cp[2],
        n_group1 = length(v1),
        n_group2 = length(v2),
        mean_group1 = mean(v1, na.rm = TRUE),
        mean_group2 = mean(v2, na.rm = TRUE),
        median_group1 = median(v1, na.rm = TRUE),
        median_group2 = median(v2, na.rm = TRUE),
        delta_mean = mean(v1, na.rm = TRUE) - mean(v2, na.rm = TRUE),
        p_value = p
      )
    }))
  }))
  pairwise_tab$p_adj_BH <- ave(pairwise_tab$p_value, pairwise_tab$metric, FUN = function(x) stats::p.adjust(x, "BH"))
  
  myeloid_pairwise <- pairwise_tab %>%
    dplyr::filter(group1 == "Myeloid" | group2 == "Myeloid") %>%
    dplyr::mutate(
      compared_with = ifelse(group1 == "Myeloid", group2, group1),
      myeloid_mean = ifelse(group1 == "Myeloid", mean_group1, mean_group2),
      other_mean = ifelse(group1 == "Myeloid", mean_group2, mean_group1),
      myeloid_median = ifelse(group1 == "Myeloid", median_group1, median_group2),
      other_median = ifelse(group1 == "Myeloid", median_group2, median_group1),
      myeloid_minus_other = myeloid_mean - other_mean
    )
  
  utils::write.csv(summary_tab, file.path(stats_dir, paste0(prefix, "_summary.csv")), row.names = FALSE)
  utils::write.csv(kw_tab, file.path(stats_dir, paste0(prefix, "_kruskal.csv")), row.names = FALSE)
  utils::write.csv(one_vs_rest, file.path(stats_dir, paste0(prefix, "_one_vs_rest_wilcox.csv")), row.names = FALSE)
  utils::write.csv(pairwise_tab, file.path(stats_dir, paste0(prefix, "_pairwise_wilcox.csv")), row.names = FALSE)
  utils::write.csv(myeloid_pairwise, file.path(stats_dir, paste0(prefix, "_Myeloid_vs_each_celltype.csv")), row.names = FALSE)
  
  invisible(list(summary = summary_tab, kruskal = kw_tab, one_vs_rest = one_vs_rest, pairwise = pairwise_tab, myeloid = myeloid_pairwise))
}

plot_violin_no_points <- function(df, metrics, title_text, ylab_text) {
  df %>%
    dplyr::filter(metric %in% metrics) %>%
    dplyr::mutate(metric_label = factor(metric_label, levels = metric_labels[metrics])) %>%
    ggplot2::ggplot(ggplot2::aes(x = celltype_final, y = value, fill = celltype_final)) +
    ggplot2::geom_violin(scale = "width", trim = TRUE, color = NA, alpha = 0.78) +
    ggplot2::geom_boxplot(width = 0.16, outlier.shape = NA, fill = "white", color = "grey25", linewidth = 0.38) +
    ggplot2::facet_wrap(~ metric_label, scales = "free_y", nrow = 1) +
    ggplot2::scale_fill_manual(values = celltype_cols) +
    ggplot2::theme_classic(base_size = 13) +
    ggplot2::theme(
      axis.title.x = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, face = "bold", color = "black"),
      axis.text.y = ggplot2::element_text(color = "black"),
      strip.background = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(face = "bold"),
      legend.position = "none",
      plot.title = ggplot2::element_text(hjust = 0.5, face = "bold")
    ) +
    ggplot2::ylab(ylab_text) +
    ggplot2::ggtitle(title_text)
}






# ============================================================
# Figure 1: CDKN1A / CDKN2A / SenMayo AUCell
# ============================================================

fig1_metrics <- c("mean_CDKN1A", "mean_CDKN2A", "mean_SenMayo_AUCell")
fig1_prefix <- "Fig1_score_CDKN1A_CDKN2A_SenMayo_AUCell"

fig1_stats <- save_stats(metric_long, fig1_metrics, fig1_prefix)

p_score <- plot_violin_no_points(
  metric_long,
  fig1_metrics,
  "CDKN1A, CDKN2A and SenMayo activity across cell types",
  "Sample-level value"
)

ggplot2::ggsave(
  file.path(fig_dir, paste0(fig1_prefix, ".pdf")),
  p_score,
  device = "pdf",
  width = 14,
  height = 6,
  useDingbats = FALSE
)

cat("Saved Figure 1 and statistics\n")




# ============================================================
# Figure 2: CDKN1A+ / CDKN2A+ / SenMayo-high
# ============================================================

fig2_metrics <- c("pct_CDKN1A_pos", "pct_CDKN2A_pos", "pct_SenMayo_high")
fig2_prefix <- "Fig2_fraction_CDKN1A_CDKN2A_SenMayo_high"

fig2_stats <- save_stats(metric_long, fig2_metrics, fig2_prefix)

p_fraction <- plot_violin_no_points(
  metric_long,
  fig2_metrics,
  "Senescence-like cell fractions across cell types",
  "Positive / high cells (%)"
)

ggplot2::ggsave(
  file.path(fig_dir, paste0(fig2_prefix, ".pdf")),
  p_fraction,
  device = "pdf",
  width = 12,
  height = 6,
  useDingbats = FALSE
)

cat("Saved Figure 2 and statistics\n")




# ============================================================
# Figure 3: SenMayo-high cell composition
# ============================================================

fig3_prefix <- "Fig3_composition_SenMayo_high_cells"

senhigh_tab <- cell_sen_df %>%
  dplyr::count(celltype_final, SenMayo_high, name = "n") %>%
  tidyr::pivot_wider(names_from = SenMayo_high, values_from = n, values_fill = 0)

colnames(senhigh_tab) <- gsub("^FALSE$", "n_not_high", colnames(senhigh_tab))
colnames(senhigh_tab) <- gsub("^TRUE$", "n_high", colnames(senhigh_tab))

senhigh_tab <- senhigh_tab %>%
  dplyr::mutate(
    total = n_high + n_not_high,
    pct_high_within_celltype = n_high / total * 100,
    pct_among_all_high = n_high / sum(n_high) * 100,
    celltype_final = factor(celltype_final, levels = celltype_order)
  ) %>%
  dplyr::arrange(celltype_final)

senhigh_chisq <- stats::chisq.test(table(cell_sen_df$celltype_final, cell_sen_df$SenMayo_high))

senhigh_chisq_tab <- data.frame(
  test = "Chi-square: celltype vs SenMayo_high",
  statistic = as.numeric(senhigh_chisq$statistic),
  df = as.numeric(senhigh_chisq$parameter),
  p_value = senhigh_chisq$p.value
)

senhigh_fisher <- do.call(rbind, lapply(celltype_order, function(ct) {
  a <- sum(cell_sen_df$celltype_final == ct & cell_sen_df$SenMayo_high)
  b <- sum(cell_sen_df$celltype_final == ct & !cell_sen_df$SenMayo_high)
  c <- sum(cell_sen_df$celltype_final != ct & cell_sen_df$SenMayo_high)
  d <- sum(cell_sen_df$celltype_final != ct & !cell_sen_df$SenMayo_high)
  ft <- stats::fisher.test(matrix(c(a, b, c, d), nrow = 2, byrow = TRUE))
  data.frame(
    celltype_final = ct,
    n_high_in_celltype = a,
    n_not_high_in_celltype = b,
    n_high_in_rest = c,
    n_not_high_in_rest = d,
    odds_ratio = as.numeric(ft$estimate),
    p_value = ft$p.value
  )
}))

senhigh_fisher$p_adj_BH <- stats::p.adjust(senhigh_fisher$p_value, method = "BH")

utils::write.csv(senhigh_tab, file.path(stats_dir, paste0(fig3_prefix, "_summary.csv")), row.names = FALSE)
utils::write.csv(senhigh_chisq_tab, file.path(stats_dir, paste0(fig3_prefix, "_chisq.csv")), row.names = FALSE)
utils::write.csv(senhigh_fisher, file.path(stats_dir, paste0(fig3_prefix, "_one_vs_rest_fisher.csv")), row.names = FALSE)

p_comp <- ggplot2::ggplot(
  senhigh_tab,
  ggplot2::aes(x = celltype_final, y = pct_among_all_high, fill = celltype_final)
) +
  ggplot2::geom_col(width = 0.72, color = "white", linewidth = 0.25, alpha = 0.9) +
  ggplot2::geom_text(
    ggplot2::aes(label = sprintf("%.1f%%", pct_among_all_high)),
    vjust = -0.35,
    size = 3.5,
    fontface = "bold"
  ) +
  ggplot2::scale_fill_manual(values = celltype_cols) +
  ggplot2::theme_classic(base_size = 13) +
  ggplot2::theme(
    axis.title.x = ggplot2::element_blank(),
    axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, face = "bold", color = "black"),
    axis.text.y = ggplot2::element_text(color = "black"),
    legend.position = "none",
    plot.title = ggplot2::element_text(hjust = 0.5, face = "bold")
  ) +
  ggplot2::ylab("Composition among SenMayo-high cells (%)") +
  ggplot2::ggtitle("Cell type composition of SenMayo-high cells")

ggplot2::ggsave(
  file.path(fig_dir, paste0(fig3_prefix, ".pdf")),
  p_comp,
  device = "pdf",
  width = 7,
  height = 5.5,
  useDingbats = FALSE
)

cat("Saved Figure 3 and statistics\n")
cat("Figures saved to:\n", fig_dir, "\n")
cat("Statistics saved to:\n", stats_dir, "\n")






#以上是按样本统计，接下来按细胞池统计

# Final senescence figures: Fig1-Fig4
# 输入需要已有：
# cell_sen_df, celltype_order, celltype_cols
# ============================================================

fig_dir <- "/home/sjq/GSE174554 30v30/results/figures"
table_dir <- "/home/sjq/GSE174554 30v30/results/tables"
stats_dir <- file.path(table_dir, "senescence_celltype_stats")

dir.create(stats_dir, recursive = TRUE, showWarnings = FALSE)

while (grDevices::dev.cur() > 1) grDevices::dev.off()

cell_sen_df$celltype_final <- factor(
  as.character(cell_sen_df$celltype_final),
  levels = celltype_order
)


# ============================================================
# 工具函数
# ============================================================

pairwise_wilcox_simple <- function(df, value_col, metric_name, prefix) {
  
  comps <- combn(celltype_order, 2, simplify = FALSE)
  
  out <- do.call(rbind, lapply(comps, function(cp) {
    v1 <- df[[value_col]][df$celltype_final == cp[1]]
    v2 <- df[[value_col]][df$celltype_final == cp[2]]
    wt <- stats::wilcox.test(v1, v2, exact = FALSE)
    
    data.frame(
      metric = metric_name,
      group1 = cp[1],
      group2 = cp[2],
      n_group1 = length(v1),
      n_group2 = length(v2),
      mean_group1 = mean(v1, na.rm = TRUE),
      mean_group2 = mean(v2, na.rm = TRUE),
      median_group1 = median(v1, na.rm = TRUE),
      median_group2 = median(v2, na.rm = TRUE),
      delta_mean = mean(v1, na.rm = TRUE) - mean(v2, na.rm = TRUE),
      p_value = wt$p.value
    )
  }))
  
  out$p_adj_BH <- stats::p.adjust(out$p_value, method = "BH")
  
  myeloid_out <- out %>%
    dplyr::filter(group1 == "Myeloid" | group2 == "Myeloid") %>%
    dplyr::mutate(
      compared_with = ifelse(group1 == "Myeloid", group2, group1),
      myeloid_mean = ifelse(group1 == "Myeloid", mean_group1, mean_group2),
      other_mean = ifelse(group1 == "Myeloid", mean_group2, mean_group1),
      myeloid_minus_other = myeloid_mean - other_mean
    )
  
  utils::write.csv(out, file.path(stats_dir, paste0(prefix, "_pairwise_wilcox.csv")), row.names = FALSE)
  utils::write.csv(myeloid_out, file.path(stats_dir, paste0(prefix, "_Myeloid_vs_each.csv")), row.names = FALSE)
  
  invisible(out)
}


pairwise_fisher_simple <- function(df, positive_col, metric_name, prefix) {
  
  comps <- combn(celltype_order, 2, simplify = FALSE)
  
  out <- do.call(rbind, lapply(comps, function(cp) {
    
    a <- sum(df$celltype_final == cp[1] & df[[positive_col]], na.rm = TRUE)
    b <- sum(df$celltype_final == cp[1] & !df[[positive_col]], na.rm = TRUE)
    c <- sum(df$celltype_final == cp[2] & df[[positive_col]], na.rm = TRUE)
    d <- sum(df$celltype_final == cp[2] & !df[[positive_col]], na.rm = TRUE)
    
    ft <- stats::fisher.test(matrix(c(a, b, c, d), nrow = 2, byrow = TRUE))
    
    data.frame(
      metric = metric_name,
      group1 = cp[1],
      group2 = cp[2],
      pct_group1 = a / (a + b) * 100,
      pct_group2 = c / (c + d) * 100,
      odds_ratio = as.numeric(ft$estimate),
      p_value = ft$p.value
    )
  }))
  
  out$p_adj_BH <- stats::p.adjust(out$p_value, method = "BH")
  
  myeloid_out <- out %>%
    dplyr::filter(group1 == "Myeloid" | group2 == "Myeloid") %>%
    dplyr::mutate(
      compared_with = ifelse(group1 == "Myeloid", group2, group1),
      myeloid_pct = ifelse(group1 == "Myeloid", pct_group1, pct_group2),
      other_pct = ifelse(group1 == "Myeloid", pct_group2, pct_group1),
      myeloid_minus_other = myeloid_pct - other_pct
    )
  
  utils::write.csv(out, file.path(stats_dir, paste0(prefix, "_pairwise_fisher.csv")), row.names = FALSE)
  utils::write.csv(myeloid_out, file.path(stats_dir, paste0(prefix, "_Myeloid_vs_each.csv")), row.names = FALSE)
  
  invisible(out)
}








# ============================================================
# Figure 1: CDKN1A / CDKN2A dot plot
# color = mean expression, size = positive fraction
# ============================================================

fig1_prefix <- "Fig1_CDKN1A_CDKN2A_dotplot"

fig1_df <- cell_sen_df %>%
  dplyr::mutate(
    CDKN1A_pos = CDKN1A > 0,
    CDKN2A_pos = CDKN2A > 0
  ) %>%
  dplyr::group_by(celltype_final) %>%
  dplyr::summarise(
    CDKN1A_mean = mean(CDKN1A, na.rm = TRUE),
    CDKN2A_mean = mean(CDKN2A, na.rm = TRUE),
    CDKN1A_pct = mean(CDKN1A_pos, na.rm = TRUE) * 100,
    CDKN2A_pct = mean(CDKN2A_pos, na.rm = TRUE) * 100,
    n_cells = dplyr::n(),
    .groups = "drop"
  ) %>%
  tidyr::pivot_longer(
    cols = c(CDKN1A_mean, CDKN2A_mean, CDKN1A_pct, CDKN2A_pct),
    names_to = c("gene", ".value"),
    names_pattern = "(CDKN1A|CDKN2A)_(mean|pct)"
  ) %>%
  dplyr::mutate(
    celltype_final = factor(celltype_final, levels = celltype_order),
    gene = factor(gene, levels = c("CDKN2A", "CDKN1A"))
  )

utils::write.csv(
  fig1_df,
  file.path(stats_dir, paste0(fig1_prefix, "_summary.csv")),
  row.names = FALSE
)

pairwise_wilcox_simple(cell_sen_df, "CDKN1A", "CDKN1A expression", paste0(fig1_prefix, "_CDKN1A_expression"))
pairwise_wilcox_simple(cell_sen_df, "CDKN2A", "CDKN2A expression", paste0(fig1_prefix, "_CDKN2A_expression"))

cell_sen_df$CDKN1A_pos <- cell_sen_df$CDKN1A > 0
cell_sen_df$CDKN2A_pos <- cell_sen_df$CDKN2A > 0

pairwise_fisher_simple(cell_sen_df, "CDKN1A_pos", "CDKN1A+ fraction", paste0(fig1_prefix, "_CDKN1A_positive"))
pairwise_fisher_simple(cell_sen_df, "CDKN2A_pos", "CDKN2A+ fraction", paste0(fig1_prefix, "_CDKN2A_positive"))

p_fig1 <- ggplot2::ggplot(
  fig1_df,
  ggplot2::aes(x = celltype_final, y = gene)
) +
  ggplot2::geom_point(
    ggplot2::aes(size = pct, color = mean),
    alpha = 0.95
  ) +
  ggplot2::scale_color_gradientn(
    colors = c("#F2F2F2", "#F4A582", "#B2182B"),
    name = "Mean\nexpression"
  ) +
  ggplot2::scale_size(
    range = c(2.5, 11),
    name = "% positive"
  ) +
  ggplot2::theme_classic(base_size = 13) +
  ggplot2::theme(
    axis.title = ggplot2::element_blank(),
    axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, face = "bold", color = "black"),
    axis.text.y = ggplot2::element_text(face = "bold", color = "black"),
    legend.title = ggplot2::element_text(face = "bold"),
    plot.title = ggplot2::element_text(hjust = 0.5, face = "bold")
  ) +
  ggplot2::ggtitle("CDKN1A and CDKN2A expression across cell types")

p_fig1
ggplot2::ggsave(
  file.path(fig_dir, paste0(fig1_prefix, ".pdf")),
  p_fig1,
  device = "pdf",
  width = 8.5,
  height = 4.2,
  useDingbats = FALSE
)





# ============================================================
# Figure 2: SenMayo AUCell violin
# ============================================================

fig2_prefix <- "Fig2_SenMayo_AUCell_violin"

fig2_df <- cell_sen_df %>%
  dplyr::select(cell, celltype_final, SenMayo_AUCell)

fig2_summary <- fig2_df %>%
  dplyr::group_by(celltype_final) %>%
  dplyr::summarise(
    n_cells = dplyr::n(),
    mean = mean(SenMayo_AUCell, na.rm = TRUE),
    median = median(SenMayo_AUCell, na.rm = TRUE),
    q25 = stats::quantile(SenMayo_AUCell, 0.25, na.rm = TRUE),
    q75 = stats::quantile(SenMayo_AUCell, 0.75, na.rm = TRUE),
    .groups = "drop"
  )

fig2_kruskal <- data.frame(
  metric = "SenMayo AUCell score",
  p_value = stats::kruskal.test(SenMayo_AUCell ~ celltype_final, data = fig2_df)$p.value
)

utils::write.csv(fig2_summary, file.path(stats_dir, paste0(fig2_prefix, "_summary.csv")), row.names = FALSE)
utils::write.csv(fig2_kruskal, file.path(stats_dir, paste0(fig2_prefix, "_kruskal.csv")), row.names = FALSE)

pairwise_wilcox_simple(fig2_df, "SenMayo_AUCell", "SenMayo AUCell score", fig2_prefix)

p_fig2 <- ggplot2::ggplot(
  fig2_df,
  ggplot2::aes(x = celltype_final, y = SenMayo_AUCell, fill = celltype_final)
) +
  ggplot2::geom_violin(scale = "width", trim = TRUE, color = NA, alpha = 0.78) +
  ggplot2::geom_boxplot(width = 0.16, outlier.shape = NA, fill = "white", color = "grey25", linewidth = 0.35) +
  ggplot2::scale_fill_manual(values = celltype_cols) +
  ggplot2::theme_classic(base_size = 13) +
  ggplot2::theme(
    axis.title.x = ggplot2::element_blank(),
    axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, face = "bold", color = "black"),
    axis.text.y = ggplot2::element_text(color = "black"),
    legend.position = "none",
    plot.title = ggplot2::element_text(hjust = 0.5, face = "bold")
  ) +
  ggplot2::ylab("SenMayo AUCell score") +
  ggplot2::ggtitle("SenMayo activity across cell types")

ggplot2::ggsave(
  file.path(fig_dir, paste0(fig2_prefix, ".pdf")),
  p_fig2,
  device = "pdf",
  width = 7.5,
  height = 5.5,
  useDingbats = FALSE
)




# ============================================================
# Figure 3: SenMayo-high fraction
# ============================================================

fig3_prefix <- "Fig3_SenMayo_high_fraction"

fig3_df <- cell_sen_df %>%
  dplyr::group_by(celltype_final) %>%
  dplyr::summarise(
    n_cells = dplyr::n(),
    n_high = sum(SenMayo_high, na.rm = TRUE),
    pct_high = n_high / n_cells * 100,
    .groups = "drop"
  ) %>%
  dplyr::mutate(celltype_final = factor(celltype_final, levels = celltype_order))

utils::write.csv(
  fig3_df,
  file.path(stats_dir, paste0(fig3_prefix, "_summary.csv")),
  row.names = FALSE
)

pairwise_fisher_simple(
  cell_sen_df,
  "SenMayo_high",
  "SenMayo-high fraction",
  fig3_prefix
)

p_fig3 <- ggplot2::ggplot(
  fig3_df,
  ggplot2::aes(x = celltype_final, y = pct_high, fill = celltype_final)
) +
  ggplot2::geom_col(width = 0.72, color = "white", linewidth = 0.25, alpha = 0.9) +
  ggplot2::geom_text(
    ggplot2::aes(label = sprintf("%.1f%%", pct_high)),
    vjust = -0.35,
    size = 3.5,
    fontface = "bold"
  ) +
  ggplot2::scale_fill_manual(values = celltype_cols) +
  ggplot2::theme_classic(base_size = 13) +
  ggplot2::theme(
    axis.title.x = ggplot2::element_blank(),
    axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, face = "bold", color = "black"),
    axis.text.y = ggplot2::element_text(color = "black"),
    legend.position = "none",
    plot.title = ggplot2::element_text(hjust = 0.5, face = "bold")
  ) +
  ggplot2::ylab("SenMayo-high cells (%)") +
  ggplot2::ggtitle("SenMayo-high fraction across cell types")

ggplot2::ggsave(
  file.path(fig_dir, paste0(fig3_prefix, ".pdf")),
  p_fig3,
  device = "pdf",
  width = 7.5,
  height = 5.5,
  useDingbats = FALSE
)





# ============================================================
# Figure 4: composition of SenMayo-high cells
# 描述性组成图，只导出 summary
# ============================================================

fig4_prefix <- "Fig4_SenMayo_high_composition"

fig4_df <- cell_sen_df %>%
  dplyr::filter(SenMayo_high) %>%
  dplyr::count(celltype_final, name = "n_high") %>%
  dplyr::mutate(
    pct_among_high = n_high / sum(n_high) * 100,
    celltype_final = factor(celltype_final, levels = celltype_order)
  ) %>%
  dplyr::arrange(celltype_final)

utils::write.csv(
  fig4_df,
  file.path(stats_dir, paste0(fig4_prefix, "_summary.csv")),
  row.names = FALSE
)

p_fig4 <- ggplot2::ggplot(
  fig4_df,
  ggplot2::aes(x = "SenMayo-high cells", y = pct_among_high, fill = celltype_final)
) +
  ggplot2::geom_col(width = 0.55, color = "white", linewidth = 0.25) +
  ggplot2::geom_text(
    data = fig4_df %>% dplyr::filter(pct_among_high >= 3),
    ggplot2::aes(label = sprintf("%.1f%%", pct_among_high)),
    position = ggplot2::position_stack(vjust = 0.5),
    size = 3.4,
    fontface = "bold",
    color = "black"
  ) +
  ggplot2::scale_fill_manual(values = celltype_cols, name = "Cell type") +
  ggplot2::coord_flip() +
  ggplot2::theme_classic(base_size = 13) +
  ggplot2::theme(
    axis.title = ggplot2::element_blank(),
    axis.text.y = ggplot2::element_blank(),
    axis.ticks.y = ggplot2::element_blank(),
    axis.text.x = ggplot2::element_text(color = "black"),
    legend.title = ggplot2::element_blank(),
    plot.title = ggplot2::element_text(hjust = 0.5, face = "bold")
  ) +
  ggplot2::ggtitle("Cell type composition of SenMayo-high cells")

ggplot2::ggsave(
  file.path(fig_dir, paste0(fig4_prefix, ".pdf")),
  p_fig4,
  device = "pdf",
  width = 8,
  height = 4.5,
  useDingbats = FALSE
)

cat("Figures saved to:\n", fig_dir, "\n")
cat("Statistics saved to:\n", stats_dir, "\n")






# ============================================================
# Fig4 backup pie + Fig5 mean expression
# 需要已有：cell_sen_df, celltype_order, celltype_cols, fig_dir, table_dir/stats_dir
# ============================================================

fig_dir <- "/home/sjq/GSE174554 30v30/results/figures"
table_dir <- "/home/sjq/GSE174554 30v30/results/tables"
stats_dir <- file.path(table_dir, "senescence_celltype_stats")
dir.create(stats_dir, recursive = TRUE, showWarnings = FALSE)

while (grDevices::dev.cur() > 1) grDevices::dev.off()

cell_sen_df$celltype_final <- factor(
  as.character(cell_sen_df$celltype_final),
  levels = celltype_order
)




# ============================================================
# Fig4 backup: pie chart
# ============================================================

fig4_pie_prefix <- "Fig4_SenMayo_high_composition_pie"

fig4_pie_df <- cell_sen_df %>%
  dplyr::filter(SenMayo_high) %>%
  dplyr::count(celltype_final, name = "n_high") %>%
  dplyr::mutate(
    pct_among_high = n_high / sum(n_high) * 100,
    celltype_final = factor(celltype_final, levels = celltype_order),
    label = ifelse(
      pct_among_high >= 3,
      paste0(celltype_final, "\n", sprintf("%.1f%%", pct_among_high)),
      ""
    )
  ) %>%
  dplyr::arrange(celltype_final)

utils::write.csv(
  fig4_pie_df,
  file.path(stats_dir, paste0(fig4_pie_prefix, "_summary.csv")),
  row.names = FALSE
)

p_fig4_pie <- ggplot2::ggplot(
  fig4_pie_df,
  ggplot2::aes(x = "", y = pct_among_high, fill = celltype_final)
) +
  ggplot2::geom_col(width = 1, color = "white", linewidth = 0.35) +
  ggplot2::coord_polar(theta = "y") +
  ggplot2::geom_text(
    ggplot2::aes(label = label),
    position = ggplot2::position_stack(vjust = 0.5),
    size = 3.6,
    fontface = "bold",
    color = "black"
  ) +
  ggplot2::scale_fill_manual(values = celltype_cols, name = "Cell type") +
  ggplot2::theme_void(base_size = 13) +
  ggplot2::theme(
    legend.title = ggplot2::element_blank(),
    plot.title = ggplot2::element_text(hjust = 0.5, face = "bold")
  ) +
  ggplot2::ggtitle("Cell type composition of SenMayo-high cells")

ggplot2::ggsave(
  file.path(fig_dir, paste0(fig4_pie_prefix, ".pdf")),
  p_fig4_pie,
  device = "pdf",
  width = 6.2,
  height = 5.2,
  useDingbats = FALSE
)





# ============================================================
# Figure 5: CDKN1A / CDKN2A expression violin by cell type
# ============================================================

library(dplyr)
library(tidyr)
library(ggplot2)

fig5_prefix <- "Fig5_CDKN1A_CDKN2A_violin_by_celltype"

cell_sen_df$celltype_final <- factor(
  as.character(cell_sen_df$celltype_final),
  levels = celltype_order
)

fig5_df <- cell_sen_df %>%
  select(celltype_final, CDKN1A, CDKN2A) %>%
  pivot_longer(
    cols = c(CDKN1A, CDKN2A),
    names_to = "gene",
    values_to = "expression"
  ) %>%
  filter(!is.na(expression), !is.na(celltype_final)) %>%
  mutate(
    gene = factor(gene, levels = c("CDKN1A", "CDKN2A")),
    celltype_final = factor(celltype_final, levels = celltype_order)
  )

# 只用于画图，避免极端高值把主体压扁；统计仍用原始 expression
fig5_df <- fig5_df %>%
  group_by(gene) %>%
  mutate(
    y_cap = quantile(expression, 0.995, na.rm = TRUE),
    expression_plot = pmin(expression, y_cap)
  ) %>%
  ungroup()

# 导出统计表
fig5_summary <- fig5_df %>%
  group_by(gene, celltype_final) %>%
  summarise(
    n_cells = n(),
    mean_expression = mean(expression, na.rm = TRUE),
    median_expression = median(expression, na.rm = TRUE),
    pct_positive = mean(expression > 0, na.rm = TRUE) * 100,
    q25 = quantile(expression, 0.25, na.rm = TRUE),
    q75 = quantile(expression, 0.75, na.rm = TRUE),
    .groups = "drop"
  )

write.csv(
  fig5_summary,
  file.path(stats_dir, paste0(fig5_prefix, "_summary.csv")),
  row.names = FALSE
)

# 作图
p_fig5 <- ggplot(
  fig5_df,
  aes(x = celltype_final, y = expression_plot, fill = celltype_final)
) +
  geom_violin(
    scale = "width",
    trim = TRUE,
    color = "grey25",
    linewidth = 0.25,
    alpha = 0.85
  ) +
  geom_boxplot(
    width = 0.14,
    outlier.shape = NA,
    fill = "white",
    color = "grey20",
    linewidth = 0.35
  ) +
  facet_wrap(~ gene, nrow = 1, scales = "free_y") +
  scale_fill_manual(values = celltype_cols, drop = FALSE) +
  scale_y_continuous(
    limits = c(0, NA),
    expand = expansion(mult = c(0, 0.06))
  ) +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 24),
    axis.title.x = element_text(face = "bold", size = 18),
    axis.title.y = element_text(face = "bold", size = 18),
    axis.text.x = element_text(angle = 45, hjust = 1, color = "black", size = 12),
    axis.text.y = element_text(color = "black", size = 12),
    strip.text = element_text(face = "bold", size = 18),
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    legend.position = "none"
  ) +
  labs(
    title = "Gene Expression by Cell Type",
    x = "Cell Type",
    y = "Expression"
  )

p_fig5

ggsave(
  file.path(fig_dir, paste0(fig5_prefix, ".pdf")),
  p_fig5,
  width = 9.5,
  height = 6,
  useDingbats = FALSE
)

ggsave(
  file.path(fig_dir, paste0(fig5_prefix, ".png")),
  p_fig5,
  width = 9.5,
  height = 6,
  dpi = 450,
  bg = "white"
)

cat("Saved Figure 5:\n")
cat(file.path(fig_dir, paste0(fig5_prefix, ".pdf")), "\n")
cat(file.path(fig_dir, paste0(fig5_prefix, ".png")), "\n")