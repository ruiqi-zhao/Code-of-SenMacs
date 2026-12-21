# ============================================================
# GSE173278 / 2V2
# All cells: Primary vs Recurrent senescence analysis
#
# 1. SenMayo AUCell
# 2. CDKN1A expression
# 3. CDKN2A expression
#
# Figures: PDF ONLY
# Output:
# D:/衰老2V2重做
# ============================================================


suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(ggplot2)
  library(Matrix)
  library(AUCell)
  library(SummarizedExperiment)
  library(scales)
})


set.seed(123)

options(stringsAsFactors = FALSE)


# ============================================================
# 0. 本地路径
# ============================================================

base_dir <- "D:/衰老2V2重做"

rds_dir <- file.path(
  base_dir,
  "RDS"
)

if (!dir.exists(rds_dir)) {
  stop(
    "RDS directory does not exist:\n",
    rds_dir
  )
}


# ============================================================
# 1. 查看 RDS 文件
# ============================================================

rds_files <- list.files(
  rds_dir,
  pattern = "\\.rds$",
  full.names = TRUE,
  ignore.case = TRUE
)


cat("\n============================================\n")
cat("RDS files found:\n")
cat("============================================\n")

print(rds_files)


if (length(rds_files) == 0) {
  stop(
    "在以下目录没有发现 RDS 文件：\n",
    rds_dir
  )
}


# ------------------------------------------------------------
# 如果只有一个 RDS，自动读取
# 如果有多个 RDS，Windows 弹窗让你选择
# ------------------------------------------------------------

if (length(rds_files) == 1) {
  
  rds_file <- rds_files[1]
  
} else {
  
  cat(
    "\n检测到多个 RDS。\n",
    "请在弹出的窗口中选择你最终完成降维聚类注释的 pbmc RDS。\n"
  )
  
  rds_file <- choose.files(
    default = file.path(
      rds_dir,
      "*.rds"
    ),
    caption = "请选择最终完成注释的 Seurat RDS",
    multi = FALSE
  )
}


if (
  length(rds_file) == 0 ||
  !file.exists(rds_file)
) {
  stop("没有选择有效的 RDS 文件。")
}


cat("\nUsing RDS:\n")
cat(rds_file, "\n")


# ============================================================
# 2. 读取 pbmc
# ============================================================

pbmc <- readRDS(
  rds_file
)


cat("\n============================================\n")
cat("Loaded Seurat object\n")
cat("============================================\n")

print(pbmc)


# ============================================================
# 3. 首先确认 group
# ============================================================

cat("\n============================================\n")
cat("CHECK: pbmc$group\n")
cat("============================================\n")


if (!"group" %in% colnames(pbmc@meta.data)) {
  
  stop(
    "当前 RDS 中没有 pbmc$group。\n",
    "说明你选择的可能不是最终对象，或者 group 元数据没有保存进去。"
  )
}


cat("\nUnique groups:\n")
print(
  unique(
    as.character(pbmc$group)
  )
)


cat("\nCell numbers by group:\n")
print(
  table(
    pbmc$group,
    useNA = "ifany"
  )
)


cat("\nFirst metadata rows:\n")
print(
  head(
    pbmc@meta.data
  )
)


# ============================================================
# 4. 统一 Primary / Recurrent
# ============================================================

pbmc$group <- as.character(
  pbmc$group
)


pbmc$group <- case_when(
  
  pbmc$group %in%
    c(
      "Primary",
      "primary",
      "P",
      "pGB"
    ) ~ "Primary",
  
  pbmc$group %in%
    c(
      "Recurrent",
      "recurrent",
      "R",
      "rGB"
    ) ~ "Recurrent",
  
  TRUE ~ pbmc$group
)


unexpected_groups <- setdiff(
  unique(pbmc$group),
  c(
    "Primary",
    "Recurrent"
  )
)


if (length(unexpected_groups) > 0) {
  
  stop(
    paste0(
      "发现非 Primary/Recurrent 分组：",
      paste(
        unexpected_groups,
        collapse = ", "
      )
    )
  )
}


pbmc$group <- factor(
  pbmc$group,
  levels = c(
    "Primary",
    "Recurrent"
  )
)


cat("\n===== Final group table =====\n")

print(
  table(
    pbmc$group
  )
)


# ============================================================
# 5. 检查细胞注释
# ============================================================

cat("\n============================================\n")
cat("Cell annotation check\n")
cat("============================================\n")


if (
  "celltype_annotation" %in%
  colnames(pbmc@meta.data)
) {
  
  print(
    table(
      pbmc$celltype_annotation,
      pbmc$group
    )
  )
  
} else {
  
  cat(
    "celltype_annotation not found.\n",
    "这不影响本次 all-cell analysis，",
    "但下一步做各细胞类型分析前需要处理。\n"
  )
}


# ============================================================
# 6. 切换 RNA assay
# ============================================================

DefaultAssay(pbmc) <- "RNA"


# ============================================================
# 7. 确保 RNA normalized data 存在
# ============================================================

# 兼容 Seurat v4 / v5
rna_data <- tryCatch(
  
  GetAssayData(
    pbmc,
    assay = "RNA",
    layer = "data"
  ),
  
  error = function(e) {
    
    tryCatch(
      
      GetAssayData(
        pbmc,
        assay = "RNA",
        slot = "data"
      ),
      
      error = function(e2) NULL
    )
  }
)


# 如果 RNA data layer 不存在，重新 Normalize
if (
  is.null(rna_data) ||
  nrow(rna_data) == 0
) {
  
  cat(
    "\nRNA normalized data not found.\n",
    "Running NormalizeData...\n"
  )
  
  pbmc <- NormalizeData(
    pbmc,
    assay = "RNA",
    normalization.method = "LogNormalize",
    scale.factor = 10000,
    verbose = FALSE
  )
  
}


# 再重新提取一次
expr_data <- tryCatch(
  
  GetAssayData(
    pbmc,
    assay = "RNA",
    layer = "data"
  ),
  
  error = function(e) {
    
    GetAssayData(
      pbmc,
      assay = "RNA",
      slot = "data"
    )
  }
)


cat("\nRNA expression matrix:\n")

cat(
  nrow(expr_data),
  "genes x",
  ncol(expr_data),
  "cells\n"
)


# ============================================================
# 8. SenMayo 125 genes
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


# ============================================================
# 9. 匹配 SenMayo genes
# ============================================================

senmayo_genes_use <- intersect(
  senmayo125_genes,
  rownames(expr_data)
)


senmayo_missing <- setdiff(
  senmayo125_genes,
  rownames(expr_data)
)


cat("\n============================================\n")
cat("SenMayo gene matching\n")
cat("============================================\n")


cat(
  "Input SenMayo genes:",
  length(senmayo125_genes),
  "\n"
)


cat(
  "Matched genes:",
  length(senmayo_genes_use),
  "\n"
)


cat(
  "Missing genes:",
  length(senmayo_missing),
  "\n"
)


if (length(senmayo_missing) > 0) {
  
  cat("\nMissing SenMayo genes:\n")
  
  print(
    senmayo_missing
  )
}


if (length(senmayo_genes_use) < 20) {
  
  stop(
    "匹配到的 SenMayo 基因过少，",
    "请检查基因名格式。"
  )
}


# ============================================================
# 10. AUCell
# ============================================================

cat("\n============================================\n")
cat("Running AUCell\n")
cat("============================================\n")


set.seed(123)


auc_rankings <- AUCell_buildRankings(
  
  exprMat = expr_data,
  
  plotStats = FALSE,
  
  verbose = TRUE
)


auc_res <- AUCell_calcAUC(
  
  geneSets = list(
    SenMayo = senmayo_genes_use
  ),
  
  rankings = auc_rankings,
  
  aucMaxRank = ceiling(
    0.05 *
      nrow(expr_data)
  )
)


pbmc$SenMayo_AUCell <- as.numeric(
  
  SummarizedExperiment::assay(
    auc_res
  )[
    "SenMayo",
    colnames(pbmc)
  ]
)


cat("\n===== SenMayo AUCell summary =====\n")

print(
  summary(
    pbmc$SenMayo_AUCell
  )
)


# ============================================================
# 11. 提取 CDKN1A / CDKN2A
# ============================================================

genes_interest <- c(
  "CDKN1A",
  "CDKN2A"
)


missing_cdkn <- setdiff(
  genes_interest,
  rownames(pbmc)
)


if (length(missing_cdkn) > 0) {
  
  stop(
    "Missing genes: ",
    paste(
      missing_cdkn,
      collapse = ", "
    )
  )
}


analysis_df <- FetchData(
  
  pbmc,
  
  vars = c(
    "group",
    "SenMayo_AUCell",
    "CDKN1A",
    "CDKN2A"
  ),
  
  assay = "RNA"
)


analysis_df$group <- factor(
  
  analysis_df$group,
  
  levels = c(
    "Primary",
    "Recurrent"
  )
)


# ============================================================
# 12. 统一颜色
# ============================================================
#
# 与你原来的图 / 新参考图统一
#
# Primary / pGB    = lavender
# Recurrent / rGB  = teal
#
# ============================================================

group_cols <- c(
  
  "Primary"   = "#B3B1CD",
  
  "Recurrent" = "#A4D1D0"
)


# ============================================================
# 13. p value → stars
# ============================================================

p_to_star <- function(p) {
  
  if (is.na(p)) {
    return("NA")
  }
  
  if (p < 0.0001) {
    return("****")
  }
  
  if (p < 0.001) {
    return("***")
  }
  
  if (p < 0.01) {
    return("**")
  }
  
  if (p < 0.05) {
    return("*")
  }
  
  return("ns")
}


format_p <- function(p) {
  
  if (is.na(p)) {
    return("NA")
  }
  
  if (p < 0.001) {
    
    return(
      format.pval(
        p,
        digits = 3,
        eps = 0.001
      )
    )
  }
  
  sprintf("%.3f", p)
}


# ============================================================
# 14. Figure 1
# SenMayo AUCell
# Primary vs Recurrent
# ============================================================

sen_primary <- analysis_df$SenMayo_AUCell[
  analysis_df$group == "Primary"
]


sen_recurrent <- analysis_df$SenMayo_AUCell[
  analysis_df$group == "Recurrent"
]


sen_wt <- wilcox.test(
  
  sen_recurrent,
  
  sen_primary,
  
  exact = FALSE
)


cat("\n============================================\n")
cat("SenMayo AUCell: Primary vs Recurrent\n")
cat("============================================\n")


cat(
  "Primary n =",
  length(sen_primary),
  "\n"
)


cat(
  "Recurrent n =",
  length(sen_recurrent),
  "\n"
)


cat(
  "Primary mean =",
  mean(sen_primary, na.rm = TRUE),
  "\n"
)


cat(
  "Recurrent mean =",
  mean(sen_recurrent, na.rm = TRUE),
  "\n"
)


cat(
  "Wilcoxon p =",
  sen_wt$p.value,
  "\n"
)


sen_ymax <- max(
  analysis_df$SenMayo_AUCell,
  na.rm = TRUE
)


sen_star_y <- sen_ymax * 1.05


p_senmayo_all <- ggplot(
  
  analysis_df,
  
  aes(
    x = group,
    y = SenMayo_AUCell,
    fill = group
  )
  
) +
  
  geom_violin(
    
    trim = FALSE,
    
    scale = "width",
    
    width = 0.82,
    
    color = "#222222",
    
    linewidth = 0.75,
    
    alpha = 0.88
  ) +
  
  geom_jitter(
    
    aes(
      color = group
    ),
    
    width = 0.18,
    
    height = 0,
    
    size = 0.55,
    
    alpha = 0.22,
    
    show.legend = FALSE
  ) +
  
  scale_fill_manual(
    values = group_cols
  ) +
  
  scale_color_manual(
    values = group_cols
  ) +
  
  scale_x_discrete(
    
    labels = c(
      "Primary" = "pGB",
      "Recurrent" = "rGB"
    )
  ) +
  
  annotate(
    
    "text",
    
    x = 2,
    
    y = sen_star_y,
    
    label = p_to_star(
      sen_wt$p.value
    ),
    
    fontface = "bold",
    
    size = 6
  ) +
  
  coord_cartesian(
    
    ylim = c(
      0,
      sen_ymax * 1.12
    ),
    
    clip = "off"
  ) +
  
  labs(
    
    title =
      "SenMayo activity in All cells",
    
    x = NULL,
    
    y =
      "SenMayo AUCell score"
  ) +
  
  theme_classic(
    base_size = 15
  ) +
  
  theme(
    
    plot.title = element_text(
      hjust = 0.5,
      face = "bold",
      size = 16
    ),
    
    axis.title.y = element_text(
      face = "bold",
      size = 14
    ),
    
    axis.text.x = element_text(
      face = "bold",
      color = "black",
      size = 13
    ),
    
    axis.text.y = element_text(
      color = "black",
      size = 12
    ),
    
    axis.line = element_line(
      color = "black",
      linewidth = 0.9
    ),
    
    axis.ticks = element_line(
      color = "black",
      linewidth = 0.8
    ),
    
    legend.position = "none"
  )


print(
  p_senmayo_all
)


ggsave(
  
  filename = file.path(
    base_dir,
    "01_AllCells_SenMayo_AUCell_Primary_vs_Recurrent.pdf"
  ),
  
  plot = p_senmayo_all,
  
  device = "pdf",
  
  width = 4.8,
  
  height = 4.5,
  
  units = "in"
)


# ============================================================
# 15. CDKN violin function
#
# 与我们之前的展示逻辑统一：
#
# Expression:
# Mann-Whitney
#
# Positive fraction:
# Fisher exact test
#
# 同时显示：
# n
# positive %
# mean
# delta mean
# ============================================================

plot_cdkn_primary_recurrent <- function(
    df,
    gene,
    output_file
) {
  
  
  gene_df <- data.frame(
    
    group = df$group,
    
    expression = df[[gene]]
    
  ) %>%
    
    filter(
      !is.na(group),
      !is.na(expression)
    ) %>%
    
    mutate(
      
      group = factor(
        group,
        levels = c(
          "Primary",
          "Recurrent"
        )
      ),
      
      positive =
        expression > 0
    )
  
  
  # ----------------------------------------------------------
  # summary
  # ----------------------------------------------------------
  
  summary_df <- gene_df %>%
    
    group_by(group) %>%
    
    summarise(
      
      n_cells = n(),
      
      mean_expression =
        mean(
          expression,
          na.rm = TRUE
        ),
      
      median_expression =
        median(
          expression,
          na.rm = TRUE
        ),
      
      pct_positive =
        mean(
          positive,
          na.rm = TRUE
        ) * 100,
      
      .groups = "drop"
    )
  
  
  cat(
    "\n============================================\n"
  )
  
  cat(
    gene,
    "\n"
  )
  
  cat(
    "============================================\n"
  )
  
  print(
    summary_df
  )
  
  
  # ----------------------------------------------------------
  # Mann-Whitney
  # ----------------------------------------------------------
  
  p_exp <- gene_df$expression[
    gene_df$group == "Primary"
  ]
  
  
  r_exp <- gene_df$expression[
    gene_df$group == "Recurrent"
  ]
  
  
  wt <- wilcox.test(
    
    r_exp,
    
    p_exp,
    
    exact = FALSE
  )
  
  
  # ----------------------------------------------------------
  # Fisher positive fraction
  # OR = Recurrent relative to Primary
  # ----------------------------------------------------------
  
  rp <- sum(
    gene_df$group == "Recurrent" &
      gene_df$positive,
    na.rm = TRUE
  )
  
  
  rn <- sum(
    gene_df$group == "Recurrent" &
      !gene_df$positive,
    na.rm = TRUE
  )
  
  
  pp <- sum(
    gene_df$group == "Primary" &
      gene_df$positive,
    na.rm = TRUE
  )
  
  
  pn <- sum(
    gene_df$group == "Primary" &
      !gene_df$positive,
    na.rm = TRUE
  )
  
  
  ft <- fisher.test(
    
    matrix(
      
      c(
        rp,
        rn,
        pp,
        pn
      ),
      
      nrow = 2,
      
      byrow = TRUE
    )
  )
  
  
  fisher_or <- as.numeric(
    ft$estimate
  )
  
  
  # ----------------------------------------------------------
  # mean
  # ----------------------------------------------------------
  
  mean_primary <- mean(
    p_exp,
    na.rm = TRUE
  )
  
  
  mean_recurrent <- mean(
    r_exp,
    na.rm = TRUE
  )
  
  
  delta_mean <-
    mean_recurrent -
    mean_primary
  
  
  pct_primary <-
    mean(
      p_exp > 0,
      na.rm = TRUE
    ) * 100
  
  
  pct_recurrent <-
    mean(
      r_exp > 0,
      na.rm = TRUE
    ) * 100
  
  
  # ----------------------------------------------------------
  # x-axis labels
  # ----------------------------------------------------------
  
  x_labels <- c(
    
    "Primary" = paste0(
      
      "pGB",
      
      "\n",
      
      "n=",
      scales::comma(
        length(p_exp)
      ),
      
      "\n",
      
      gene,
      "+ ",
      sprintf(
        "%.1f%%",
        pct_primary
      )
    ),
    
    
    "Recurrent" = paste0(
      
      "rGB",
      
      "\n",
      
      "n=",
      scales::comma(
        length(r_exp)
      ),
      
      "\n",
      
      gene,
      "+ ",
      sprintf(
        "%.1f%%",
        pct_recurrent
      )
    )
  )
  
  
  expression_text <- paste0(
    
    "Expression: Mann-Whitney p=",
    
    format_p(
      wt$p.value
    )
  )
  
  
  fisher_text <- paste0(
    
    "Positive fraction: Fisher OR=",
    
    sprintf(
      "%.2f",
      fisher_or
    ),
    
    ", p=",
    
    format_p(
      ft$p.value
    )
  )
  
  
  # ----------------------------------------------------------
  # y positions
  # ----------------------------------------------------------
  
  ymax <- max(
    gene_df$expression,
    na.rm = TRUE
  )
  
  
  if (
    !is.finite(ymax) ||
    ymax <= 0
  ) {
    
    ymax <- 1
  }
  
  
  ylim_top <-
    ymax * 1.17
  
  
  annotation_y1 <-
    ylim_top * 0.97
  
  
  annotation_y2 <-
    ylim_top * 0.91
  
  
  delta_y <-
    max(
      mean_primary,
      mean_recurrent
    ) +
    ylim_top * 0.075
  
  
  # ----------------------------------------------------------
  # plot
  # ----------------------------------------------------------
  
  p <- ggplot(
    
    gene_df,
    
    aes(
      x = group,
      y = expression,
      fill = group
    )
    
  ) +
    
    geom_violin(
      
      trim = FALSE,
      
      scale = "width",
      
      width = 0.78,
      
      color = NA,
      
      alpha = 0.95
    ) +
    
    stat_summary(
      
      fun = mean,
      
      geom = "crossbar",
      
      width = 0.30,
      
      linewidth = 1.0,
      
      color = "#555555"
    ) +
    
    geom_hline(
      
      yintercept = 0,
      
      linetype = "dashed",
      
      linewidth = 0.7,
      
      color = "#777777"
    ) +
    
    scale_fill_manual(
      values = group_cols
    ) +
    
    scale_x_discrete(
      labels = x_labels
    ) +
    
    coord_cartesian(
      
      ylim = c(
        -0.03,
        ylim_top
      ),
      
      clip = "off"
    ) +
    
    annotate(
      
      "text",
      
      x = 0.58,
      
      y = annotation_y1,
      
      label = expression_text,
      
      hjust = 0,
      
      vjust = 1,
      
      size = 4.8
    ) +
    
    annotate(
      
      "text",
      
      x = 0.58,
      
      y = annotation_y2,
      
      label = fisher_text,
      
      hjust = 0,
      
      vjust = 1,
      
      size = 4.8
    ) +
    
    annotate(
      
      "text",
      
      x = 1,
      
      y =
        mean_primary +
        ylim_top * 0.018,
      
      label = paste0(
        
        "mean=",
        
        sprintf(
          "%.2f",
          mean_primary
        )
      ),
      
      size = 4.6
    ) +
    
    annotate(
      
      "text",
      
      x = 2,
      
      y =
        mean_recurrent +
        ylim_top * 0.018,
      
      label = paste0(
        
        "mean=",
        
        sprintf(
          "%.2f",
          mean_recurrent
        )
      ),
      
      size = 4.6
    ) +
    
    annotate(
      
      "label",
      
      x = 1.68,
      
      y = delta_y,
      
      label = paste0(
        
        "\u0394 mean = ",
        
        sprintf(
          "%.3f",
          delta_mean
        )
      ),
      
      size = 4.7,
      
      fontface = "bold",
      
      fill = "white",
      
      linewidth = 0.4
    ) +
    
    labs(
      
      title = paste0(
        gene,
        " expression"
      ),
      
      x = NULL,
      
      y = paste0(
        gene,
        " expression"
      )
    ) +
    
    theme_classic(
      base_size = 15
    ) +
    
    theme(
      
      plot.title = element_text(
        hjust = 0.5,
        size = 20
      ),
      
      axis.title.y = element_text(
        size = 16
      ),
      
      axis.text.x = element_text(
        angle = 22,
        hjust = 1,
        color = "black",
        size = 12
      ),
      
      axis.text.y = element_text(
        color = "black",
        size = 12
      ),
      
      axis.line = element_line(
        color = "black",
        linewidth = 0.8
      ),
      
      axis.ticks = element_line(
        color = "black",
        linewidth = 0.7
      ),
      
      panel.grid.major.y = element_line(
        color = "#E6E6E6",
        linewidth = 0.45
      ),
      
      panel.grid.major.x =
        element_blank(),
      
      panel.grid.minor =
        element_blank(),
      
      legend.position =
        "none"
    )
  
  
  print(p)
  
  
  ggsave(
    
    filename = file.path(
      base_dir,
      output_file
    ),
    
    plot = p,
    
    device = "pdf",
    
    width = 7.2,
    
    height = 6.8,
    
    units = "in"
  )
  
  
  cat(
    "\nExpression Mann-Whitney p =",
    wt$p.value,
    "\n"
  )
  
  
  cat(
    "Positive fraction Fisher OR =",
    fisher_or,
    "\n"
  )
  
  
  cat(
    "Positive fraction Fisher p =",
    ft$p.value,
    "\n"
  )
  
  
  cat(
    "Primary mean =",
    mean_primary,
    "\n"
  )
  
  
  cat(
    "Recurrent mean =",
    mean_recurrent,
    "\n"
  )
  
  
  cat(
    "Delta mean (Recurrent - Primary) =",
    delta_mean,
    "\n"
  )
  
  
  invisible(
    list(
      plot = p,
      summary = summary_df,
      wilcox = wt,
      fisher = ft
    )
  )
}


# ============================================================
# 16. Figure 2: CDKN1A
# ============================================================

res_CDKN1A <- plot_cdkn_primary_recurrent(
  
  df = analysis_df,
  
  gene = "CDKN1A",
  
  output_file =
    "02_AllCells_CDKN1A_Primary_vs_Recurrent.pdf"
)


# ============================================================
# 17. Figure 3: CDKN2A
# ============================================================

res_CDKN2A <- plot_cdkn_primary_recurrent(
  
  df = analysis_df,
  
  gene = "CDKN2A",
  
  output_file =
    "03_AllCells_CDKN2A_Primary_vs_Recurrent.pdf"
)


# ============================================================
# 18. 最终确认
# ============================================================

cat("\n\n============================================\n")
cat("DONE\n")
cat("============================================\n")


cat(
  "\nOutput directory:\n",
  base_dir,
  "\n"
)


cat(
  "\nPDF files:\n",
  "01_AllCells_SenMayo_AUCell_Primary_vs_Recurrent.pdf\n",
  "02_AllCells_CDKN1A_Primary_vs_Recurrent.pdf\n",
  "03_AllCells_CDKN2A_Primary_vs_Recurrent.pdf\n"
)







# ============================================================
# 2V2
# Recover sample / patient / paired Primary-Recurrent metadata
#
# 已确认：
#
# Pair 1:
#   Primary   = JK136
#   Recurrent = JK202
#
# Pair 2:
#   Primary   = JK142
#   Recurrent = JK196
#
# patient1 = JK136 Primary
# patient2 = JK142 Primary
# patient3 = JK202 Recurrent, paired with JK136
# patient4 = JK196 Recurrent, paired with JK142
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tibble)
})


# ============================================================
# 0. 路径
# ============================================================

base_dir <- "D:/衰老2V2重做/患者"

txt_file <- file.path(
  base_dir,
  "2v2.txt"
)

patient_file <- file.path(
  base_dir,
  "2v2-patient.csv"
)


# 如果你把两个文件放在别处，
# 修改上面两个路径即可。


# ============================================================
# 1. 检查当前 pbmc
# ============================================================

if (!exists("pbmc")) {
  stop("当前环境中没有 pbmc，请先读取你最终的 Seurat RDS。")
}


cat("\n===== Current pbmc =====\n")
print(pbmc)

cat("\nCurrent cell number:\n")
print(ncol(pbmc))


# ============================================================
# 2. 读取 2v2.txt
# ============================================================
#
# 文件没有 header
#
# 根据内容可确定：
#
# col1 = cell barcode
# col2 = tissue/sample block
# col3 = paired patient ID
# col4 = reg1 / reg2 / rec
# col5 = original broad cell type
#
# ============================================================

meta_original <- read.delim(
  txt_file,
  header = FALSE,
  stringsAsFactors = FALSE,
  sep = "\t"
)


colnames(meta_original) <- c(
  "cell",
  "sample_block",
  "pair_patient",
  "region_original",
  "original_cellclass"
)


cat("\n===== Original metadata =====\n")
print(head(meta_original))

cat("\nDimensions:\n")
print(dim(meta_original))


cat("\n===== sample_block =====\n")
print(
  table(
    meta_original$sample_block
  )
)


cat("\n===== pair_patient =====\n")
print(
  table(
    meta_original$pair_patient
  )
)


cat("\n===== region_original =====\n")
print(
  table(
    meta_original$region_original
  )
)


# ============================================================
# 3. 从 sample_block 获取实际取材样本 ID
# ============================================================
#
# JK136_reg1_tis_1 -> JK136
# JK142_reg2_tis_2.1_br -> JK142
# JK202_reg1_tis_1 -> JK202
# JK196_reg1_tis_2.1_br -> JK196
#
# ============================================================

meta_original$sample_id <-
  sub(
    "_.*$",
    "",
    meta_original$sample_block
  )


cat("\n===== Actual sample IDs =====\n")
print(
  table(
    meta_original$sample_id
  )
)


# ============================================================
# 4. 明确定义 progression
# ============================================================

meta_original$progression <- case_when(
  
  meta_original$sample_id %in%
    c(
      "JK136",
      "JK142"
    ) ~ "Primary",
  
  meta_original$sample_id %in%
    c(
      "JK202",
      "JK196"
    ) ~ "Recurrent",
  
  TRUE ~ NA_character_
)


meta_original$progression <- factor(
  meta_original$progression,
  levels = c(
    "Primary",
    "Recurrent"
  )
)


# ============================================================
# 5. 明确定义 pair
# ============================================================
#
# Pair1 = JK136 -> JK202
# Pair2 = JK142 -> JK196
#
# 注意：
# 文件第三列 pair_patient 本身已经保存了这个关系：
#
# JK202 的第三列仍是 JK136
# JK196 的第三列仍是 JK142
#
# ============================================================

meta_original$pair <- case_when(
  
  meta_original$pair_patient ==
    "JK136" ~ "Pair1",
  
  meta_original$pair_patient ==
    "JK142" ~ "Pair2",
  
  TRUE ~ NA_character_
)


meta_original$pair <- factor(
  meta_original$pair,
  levels = c(
    "Pair1",
    "Pair2"
  )
)


# ============================================================
# 6. 建立 human-readable sample label
# ============================================================

meta_original$sample_label <- case_when(
  
  meta_original$sample_id ==
    "JK136" ~ "Pair1_Primary_JK136",
  
  meta_original$sample_id ==
    "JK202" ~ "Pair1_Recurrent_JK202",
  
  meta_original$sample_id ==
    "JK142" ~ "Pair2_Primary_JK142",
  
  meta_original$sample_id ==
    "JK196" ~ "Pair2_Recurrent_JK196",
  
  TRUE ~ NA_character_
)


# ============================================================
# 7. 再读取 2v2-patient.csv
# ============================================================
#
# 这个文件同样没有 header：
#
# barcode     patient1
# barcode     patient1
# ...
#
# ============================================================

patient_meta <- read.csv(
  patient_file,
  header = FALSE,
  stringsAsFactors = FALSE
)


colnames(patient_meta) <- c(
  "cell",
  "patient_old"
)


cat("\n===== Old patient labels =====\n")

print(
  table(
    patient_meta$patient_old
  )
)


# ============================================================
# 8. 合并两份旧 metadata
# ============================================================

meta_recovered <- meta_original %>%
  left_join(
    patient_meta,
    by = "cell"
  )


cat("\n===== patient_old x sample_id =====\n")

print(
  table(
    meta_recovered$patient_old,
    meta_recovered$sample_id
  )
)


cat("\n===== patient_old x progression =====\n")

print(
  table(
    meta_recovered$patient_old,
    meta_recovered$progression
  )
)


# ============================================================
# 9. 核对我们恢复出来的关系
# ============================================================

cat("\n============================================\n")
cat("Recovered paired design\n")
cat("============================================\n")


print(
  meta_recovered %>%
    distinct(
      patient_old,
      sample_id,
      pair_patient,
      pair,
      progression
    ) %>%
    arrange(
      pair,
      progression
    )
)


# 理论上应该得到：
#
# patient1   JK136   JK136   Pair1   Primary
# patient3   JK202   JK136   Pair1   Recurrent
#
# patient2   JK142   JK142   Pair2   Primary
# patient4   JK196   JK142   Pair2   Recurrent


# ============================================================
# 10. 与当前 pbmc barcode 匹配
# ============================================================

current_cells <- colnames(pbmc)


cat("\n===== Barcode matching =====\n")

cat(
  "Current pbmc cells:",
  length(current_cells),
  "\n"
)


cat(
  "Cells in recovered metadata:",
  nrow(meta_recovered),
  "\n"
)


common_cells <- intersect(
  current_cells,
  meta_recovered$cell
)


cat(
  "Matched cells:",
  length(common_cells),
  "\n"
)


cat(
  "Match percentage:",
  round(
    length(common_cells) /
      length(current_cells) *
      100,
    2
  ),
  "%\n"
)


# ============================================================
# 11. 检查是否有未匹配 barcode
# ============================================================

missing_in_meta <- setdiff(
  current_cells,
  meta_recovered$cell
)


cat(
  "\nCells in pbmc but absent from metadata:",
  length(missing_in_meta),
  "\n"
)


if (length(missing_in_meta) > 0) {
  
  cat("\nFirst missing barcodes:\n")
  
  print(
    head(
      missing_in_meta,
      20
    )
  )
}


# ============================================================
# 12. 按 pbmc 的 cell 顺序排列 metadata
# ============================================================

meta_match <- meta_recovered[
  match(
    current_cells,
    meta_recovered$cell
  ),
]


# 检查顺序
stopifnot(
  identical(
    meta_match$cell,
    current_cells
  )
)


# ============================================================
# 13. 写入当前 pbmc
# ============================================================

pbmc$sample_id <-
  meta_match$sample_id


pbmc$sample_block <-
  meta_match$sample_block


pbmc$pair_patient <-
  meta_match$pair_patient


pbmc$pair <-
  meta_match$pair


pbmc$progression <-
  meta_match$progression


pbmc$region_original <-
  meta_match$region_original


pbmc$original_cellclass <-
  meta_match$original_cellclass


pbmc$patient_old <-
  meta_match$patient_old


pbmc$sample_label <-
  meta_match$sample_label


# ============================================================
# 14. 与旧 pbmc$group 再进行一次交叉验证
# ============================================================

cat("\n============================================\n")
cat("CHECK: old group vs recovered progression\n")
cat("============================================\n")


if ("group" %in% colnames(pbmc@meta.data)) {
  
  print(
    table(
      old_group =
        pbmc$group,
      
      recovered_progression =
        pbmc$progression,
      
      useNA = "ifany"
    )
  )
  
}


# ============================================================
# 15. 最关键的样本表
# ============================================================

cat("\n============================================\n")
cat("FINAL SAMPLE TABLE\n")
cat("============================================\n")


sample_table <- pbmc@meta.data %>%
  as.data.frame() %>%
  count(
    pair,
    pair_patient,
    sample_id,
    progression,
    patient_old,
    name = "n_cells"
  ) %>%
  arrange(
    pair,
    progression
  )


print(
  sample_table,
  row.names = FALSE
)


# ============================================================
# 16. Pair x progression
# ============================================================

cat("\n===== Pair x progression =====\n")


print(
  table(
    pbmc$pair,
    pbmc$progression
  )
)


# ============================================================
# 17. 如果已有 celltype_annotation，再检查每个样本构成
# ============================================================

if (
  "celltype_annotation" %in%
  colnames(pbmc@meta.data)
) {
  
  cat(
    "\n===== Sample x cell type =====\n"
  )
  
  print(
    table(
      pbmc$sample_id,
      pbmc$celltype_annotation
    )
  )
  
}


# ============================================================
# 18. 如果 SenMayo_AUCell 已经存在，
#     直接看每个样本的基本结果
# ============================================================

if (
  "SenMayo_AUCell" %in%
  colnames(pbmc@meta.data)
) {
  
  cat(
    "\n============================================\n"
  )
  
  cat(
    "SenMayo AUCell by biological sample\n"
  )
  
  cat(
    "============================================\n"
  )
  
  
  sample_senmayo <- pbmc@meta.data %>%
    as.data.frame() %>%
    group_by(
      pair,
      sample_id,
      progression
    ) %>%
    summarise(
      
      n_cells = n(),
      
      mean_SenMayo =
        mean(
          SenMayo_AUCell,
          na.rm = TRUE
        ),
      
      median_SenMayo =
        median(
          SenMayo_AUCell,
          na.rm = TRUE
        ),
      
      .groups = "drop"
    ) %>%
    arrange(
      pair,
      progression
    )
  
  
  print(
    sample_senmayo,
    row.names = FALSE
  )
  
}


# ============================================================
# FIX: sample-level summary
# 从这里继续，不需要重跑前面的代码
# ============================================================

cat("\n============================================\n")
cat("FINAL SAMPLE TABLE\n")
cat("============================================\n")

sample_table <- pbmc@meta.data %>%
  as.data.frame() %>%
  dplyr::count(
    pair,
    pair_patient,
    sample_id,
    progression,
    patient_old,
    name = "n_cells"
  ) %>%
  dplyr::arrange(
    pair,
    progression
  )

print(
  sample_table,
  row.names = FALSE
)


# ============================================================
# Pair x progression
# ============================================================

cat("\n===== Pair x progression =====\n")

print(
  table(
    pbmc$pair,
    pbmc$progression,
    useNA = "ifany"
  )
)


# ============================================================
# Sample x progression
# ============================================================

cat("\n===== Sample x progression =====\n")

print(
  table(
    pbmc$sample_id,
    pbmc$progression,
    useNA = "ifany"
  )
)


# ============================================================
# Sample x current cell annotation
# ============================================================

if ("celltype_annotation" %in%
    colnames(pbmc@meta.data)) {
  
  cat("\n===== Sample x cell type =====\n")
  
  print(
    table(
      pbmc$sample_id,
      pbmc$celltype_annotation
    )
  )
}


# ============================================================
# SenMayo AUCell by biological sample
# ============================================================

if ("SenMayo_AUCell" %in%
    colnames(pbmc@meta.data)) {
  
  cat("\n============================================\n")
  cat("SenMayo AUCell by biological sample\n")
  cat("============================================\n")
  
  sample_senmayo <- pbmc@meta.data %>%
    as.data.frame() %>%
    dplyr::group_by(
      pair,
      sample_id,
      progression
    ) %>%
    dplyr::summarise(
      n_cells = dplyr::n(),
      
      mean_SenMayo = mean(
        SenMayo_AUCell,
        na.rm = TRUE
      ),
      
      median_SenMayo = median(
        SenMayo_AUCell,
        na.rm = TRUE
      ),
      
      .groups = "drop"
    ) %>%
    dplyr::arrange(
      pair,
      progression
    )
  
  print(
    sample_senmayo,
    row.names = FALSE
  )
}


# ============================================================
# 正确保存补齐 paired metadata 的 RDS
# ============================================================

rds_dir <- "D:/衰老2V2重做/RDS"

dir.create(
  rds_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

new_rds <- file.path(
  rds_dir,
  "GBM2v2_final_annotated_with_paired_metadata.rds"
)

saveRDS(
  pbmc,
  new_rds
)

cat("\n============================================\n")
cat("Saved updated RDS:\n")
cat(new_rds, "\n")
cat("============================================\n")




# ============================================================
# 2V2 paired validation
# All cells, 2 paired Primary-Recurrent patients
#
# Pair1: JK136 -> JK202
# Pair2: JK142 -> JK196
#
# Outputs: PDF ONLY
# D:/衰老2V2重做
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(ggplot2)
})

base_dir <- "D:/衰老2V2重做"

DefaultAssay(pbmc) <- "RNA"


# ============================================================
# 1. 基础检查
# ============================================================

required_meta <- c(
  "pair",
  "sample_id",
  "progression",
  "SenMayo_AUCell"
)

missing_meta <- setdiff(
  required_meta,
  colnames(pbmc@meta.data)
)

if (length(missing_meta) > 0) {
  stop(
    "Missing metadata: ",
    paste(missing_meta, collapse = ", ")
  )
}

genes_use <- c("CDKN1A", "CDKN2A")

missing_genes <- setdiff(
  genes_use,
  rownames(pbmc)
)

if (length(missing_genes) > 0) {
  stop(
    "Missing genes: ",
    paste(missing_genes, collapse = ", ")
  )
}


# ============================================================
# 2. 提取 cell-level 数据
# ============================================================

cell_df <- FetchData(
  pbmc,
  vars = c(
    "pair",
    "sample_id",
    "progression",
    "SenMayo_AUCell",
    "CDKN1A",
    "CDKN2A"
  )
) %>%
  tibble::rownames_to_column("cell") %>%
  mutate(
    progression = factor(
      progression,
      levels = c("Primary", "Recurrent")
    ),
    CDKN1A_pos = CDKN1A > 0,
    CDKN2A_pos = CDKN2A > 0
  )


# ============================================================
# 3. sample-level summary
# 一个 biological sample = 一个点
# ============================================================

sample_summary <- cell_df %>%
  group_by(
    pair,
    sample_id,
    progression
  ) %>%
  summarise(
    n_cells = n(),
    
    mean_SenMayo =
      mean(SenMayo_AUCell, na.rm = TRUE),
    
    median_SenMayo =
      median(SenMayo_AUCell, na.rm = TRUE),
    
    mean_CDKN1A =
      mean(CDKN1A, na.rm = TRUE),
    
    pct_CDKN1A_pos =
      mean(CDKN1A_pos, na.rm = TRUE) * 100,
    
    mean_CDKN2A =
      mean(CDKN2A, na.rm = TRUE),
    
    pct_CDKN2A_pos =
      mean(CDKN2A_pos, na.rm = TRUE) * 100,
    
    .groups = "drop"
  ) %>%
  arrange(
    pair,
    progression
  )


cat("\n============================================\n")
cat("Sample-level senescence summary\n")
cat("============================================\n")

print(
  sample_summary,
  row.names = FALSE
)


# ============================================================
# 4. 计算每一对 P -> R 的变化
# ============================================================

paired_change <- sample_summary %>%
  select(
    pair,
    progression,
    mean_SenMayo,
    median_SenMayo,
    mean_CDKN1A,
    pct_CDKN1A_pos,
    mean_CDKN2A,
    pct_CDKN2A_pos
  ) %>%
  pivot_wider(
    names_from = progression,
    values_from = c(
      mean_SenMayo,
      median_SenMayo,
      mean_CDKN1A,
      pct_CDKN1A_pos,
      mean_CDKN2A,
      pct_CDKN2A_pos
    )
  ) %>%
  mutate(
    delta_mean_SenMayo =
      mean_SenMayo_Recurrent -
      mean_SenMayo_Primary,
    
    delta_median_SenMayo =
      median_SenMayo_Recurrent -
      median_SenMayo_Primary,
    
    delta_mean_CDKN1A =
      mean_CDKN1A_Recurrent -
      mean_CDKN1A_Primary,
    
    delta_pct_CDKN1A =
      pct_CDKN1A_pos_Recurrent -
      pct_CDKN1A_pos_Primary,
    
    delta_mean_CDKN2A =
      mean_CDKN2A_Recurrent -
      mean_CDKN2A_Primary,
    
    delta_pct_CDKN2A =
      pct_CDKN2A_pos_Recurrent -
      pct_CDKN2A_pos_Primary
  )


cat("\n============================================\n")
cat("Paired Recurrent - Primary changes\n")
cat("============================================\n")

print(
  paired_change,
  row.names = FALSE
)


# ============================================================
# 5. 配色
# 与前面统一
# ============================================================

group_cols <- c(
  "Primary"   = "#B3B1CD",
  "Recurrent" = "#A4D1D0"
)


# ============================================================
# 6. 通用 paired plot 函数
# ============================================================

make_paired_plot <- function(
    data,
    yvar,
    title_text,
    ylab_text,
    output_file,
    digits = 3
) {
  
  plot_df <- data %>%
    select(
      pair,
      sample_id,
      progression,
      value = all_of(yvar)
    )
  
  # ----------------------------------------------------------
  # 判断 2 对病例有多少对 recurrent 增加
  # ----------------------------------------------------------
  
  direction_df <- plot_df %>%
    select(
      pair,
      progression,
      value
    ) %>%
    pivot_wider(
      names_from = progression,
      values_from = value
    ) %>%
    mutate(
      delta = Recurrent - Primary
    )
  
  n_up <- sum(
    direction_df$delta > 0,
    na.rm = TRUE
  )
  
  n_down <- sum(
    direction_df$delta < 0,
    na.rm = TRUE
  )
  
  subtitle_text <- paste0(
    n_up,
    "/",
    nrow(direction_df),
    " pairs increased in Recurrent"
  )
  
  # ----------------------------------------------------------
  # y轴留白
  # ----------------------------------------------------------
  
  y_range <- range(
    plot_df$value,
    na.rm = TRUE
  )
  
  y_span <- diff(y_range)
  
  if (!is.finite(y_span) || y_span == 0) {
    y_span <- max(abs(y_range), 1) * 0.15
  }
  
  # ----------------------------------------------------------
  # Plot
  # ----------------------------------------------------------
  
  p <- ggplot(
    plot_df,
    aes(
      x = progression,
      y = value,
      group = pair
    )
  ) +
    
    geom_line(
      linewidth = 1.0,
      color = "#666666",
      alpha = 0.85
    ) +
    
    geom_point(
      aes(
        fill = progression
      ),
      shape = 21,
      size = 4.3,
      stroke = 0.9,
      color = "black"
    ) +
    
    scale_fill_manual(
      values = group_cols
    ) +
    
    scale_x_discrete(
      labels = c(
        "Primary" = "pGB",
        "Recurrent" = "rGB"
      )
    ) +
    
    labs(
      title = title_text,
      subtitle = subtitle_text,
      x = NULL,
      y = ylab_text
    ) +
    
    theme_classic(
      base_size = 15
    ) +
    
    theme(
      plot.title = element_text(
        hjust = 0.5,
        face = "bold",
        size = 18
      ),
      
      plot.subtitle = element_text(
        hjust = 0.5,
        size = 11
      ),
      
      axis.title.y = element_text(
        face = "bold",
        size = 14
      ),
      
      axis.text.x = element_text(
        face = "bold",
        color = "black",
        size = 13
      ),
      
      axis.text.y = element_text(
        color = "black",
        size = 12
      ),
      
      axis.line = element_line(
        color = "black",
        linewidth = 0.9
      ),
      
      axis.ticks = element_line(
        color = "black",
        linewidth = 0.8
      ),
      
      legend.position = "none"
    )
  
  print(p)
  
  ggsave(
    filename = file.path(
      base_dir,
      output_file
    ),
    plot = p,
    device = "pdf",
    width = 4.5,
    height = 4.6,
    units = "in"
  )
  
  invisible(p)
}


# ============================================================
# 7. SenMayo paired mean
# ============================================================

p_pair_senmayo <- make_paired_plot(
  data = sample_summary,
  
  yvar = "mean_SenMayo",
  
  title_text =
    "Paired SenMayo activity in All cells",
  
  ylab_text =
    "Mean SenMayo AUCell score",
  
  output_file =
    "04_AllCells_Paired_SenMayo_AUCell.pdf"
)


# ============================================================
# 8. CDKN1A mean expression
# ============================================================

p_pair_cdkn1a_mean <- make_paired_plot(
  data = sample_summary,
  
  yvar = "mean_CDKN1A",
  
  title_text =
    "Paired CDKN1A expression in All cells",
  
  ylab_text =
    "Mean CDKN1A expression",
  
  output_file =
    "05_AllCells_Paired_CDKN1A_mean_expression.pdf"
)


# ============================================================
# 9. CDKN1A positive fraction
# ============================================================

p_pair_cdkn1a_pct <- make_paired_plot(
  data = sample_summary,
  
  yvar = "pct_CDKN1A_pos",
  
  title_text =
    "Paired CDKN1A-positive fraction in All cells",
  
  ylab_text =
    "CDKN1A+ cells (%)",
  
  output_file =
    "06_AllCells_Paired_CDKN1A_positive_fraction.pdf"
)


# ============================================================
# 10. CDKN2A mean expression
# ============================================================

p_pair_cdkn2a_mean <- make_paired_plot(
  data = sample_summary,
  
  yvar = "mean_CDKN2A",
  
  title_text =
    "Paired CDKN2A expression in All cells",
  
  ylab_text =
    "Mean CDKN2A expression",
  
  output_file =
    "07_AllCells_Paired_CDKN2A_mean_expression.pdf"
)


# ============================================================
# 11. CDKN2A positive fraction
# ============================================================

p_pair_cdkn2a_pct <- make_paired_plot(
  data = sample_summary,
  
  yvar = "pct_CDKN2A_pos",
  
  title_text =
    "Paired CDKN2A-positive fraction in All cells",
  
  ylab_text =
    "CDKN2A+ cells (%)",
  
  output_file =
    "08_AllCells_Paired_CDKN2A_positive_fraction.pdf"
)


# ============================================================
# 12. 最终打印方向一致性
# ============================================================

cat("\n\n============================================\n")
cat("DIRECTION CONSISTENCY\n")
cat("============================================\n")

direction_summary <- data.frame(
  
  metric = c(
    "Mean SenMayo",
    "Median SenMayo",
    "Mean CDKN1A",
    "CDKN1A positive fraction",
    "Mean CDKN2A",
    "CDKN2A positive fraction"
  ),
  
  n_pairs_recurrent_higher = c(
    
    sum(
      paired_change$delta_mean_SenMayo > 0,
      na.rm = TRUE
    ),
    
    sum(
      paired_change$delta_median_SenMayo > 0,
      na.rm = TRUE
    ),
    
    sum(
      paired_change$delta_mean_CDKN1A > 0,
      na.rm = TRUE
    ),
    
    sum(
      paired_change$delta_pct_CDKN1A > 0,
      na.rm = TRUE
    ),
    
    sum(
      paired_change$delta_mean_CDKN2A > 0,
      na.rm = TRUE
    ),
    
    sum(
      paired_change$delta_pct_CDKN2A > 0,
      na.rm = TRUE
    )
  ),
  
  total_pairs = 2
)


print(
  direction_summary,
  row.names = FALSE
)


cat("\n============================================\n")
cat("PDF files saved to:\n")
cat(base_dir, "\n")
cat("============================================\n")

# ============================================================
# SenMayo AUCell across major cell types
# 2V2 dataset
#
# Goal:
# Compare senescence-associated activity across cell types
# and determine whether Myeloid is particularly enriched.
#
# Output: PDF ONLY
# D:/衰老2V2重做
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(ggplot2)
  library(tibble)
})

base_dir <- "D:/衰老2V2重做"


# ============================================================
# 1. Basic checks
# ============================================================

required_meta <- c(
  "celltype_annotation",
  "SenMayo_AUCell"
)

missing_meta <- setdiff(
  required_meta,
  colnames(pbmc@meta.data)
)

if (length(missing_meta) > 0) {
  stop(
    "Missing metadata: ",
    paste(missing_meta, collapse = ", ")
  )
}


# ============================================================
# 2. Prepare major cell-type labels
# ============================================================
#
# Merge:
# Tumor_0 / Tumor_1 / Tumor_3 / Tumor_5
# -> Tumor
#
# Keep:
# Myeloid
# Oligodendrocyte
# Endothelial
# Prol.tumor
# Pericyte
#
# ============================================================

sen_celltype_df <- pbmc@meta.data %>%
  as.data.frame() %>%
  tibble::rownames_to_column("cell") %>%
  mutate(
    
    celltype_major = as.character(celltype_annotation),
    
    celltype_major = case_when(
      
      celltype_major %in% c(
        "Tumor_0",
        "Tumor_1",
        "Tumor_3",
        "Tumor_5"
      ) ~ "Tumor",
      
      TRUE ~ celltype_major
    )
  ) %>%
  filter(
    !is.na(SenMayo_AUCell),
    !is.na(celltype_major)
  )


# ============================================================
# 3. Set cell-type order
# ============================================================

celltype_order <- c(
  "Tumor",
  "Myeloid",
  "Oligodendrocyte",
  "Endothelial",
  "Prol.tumor",
  "Pericyte"
)

sen_celltype_df$celltype_major <- factor(
  sen_celltype_df$celltype_major,
  levels = celltype_order
)


# ============================================================
# 4. Colors
# Exactly matched to your annotated tSNE
# ============================================================

celltype_cols <- c(
  
  "Tumor" = "#B29DD9",
  
  "Myeloid" = "#7DC3C2",
  
  "Oligodendrocyte" = "#A2D37A",
  
  "Endothelial" = "#F3C762",
  
  "Prol.tumor" = "#D29BC0",
  
  "Pericyte" = "#E07A5F"
)


# ============================================================
# 5. Summary statistics
# ============================================================

celltype_summary <- sen_celltype_df %>%
  group_by(celltype_major) %>%
  summarise(
    
    n_cells = n(),
    
    mean_SenMayo = mean(
      SenMayo_AUCell,
      na.rm = TRUE
    ),
    
    median_SenMayo = median(
      SenMayo_AUCell,
      na.rm = TRUE
    ),
    
    sd_SenMayo = sd(
      SenMayo_AUCell,
      na.rm = TRUE
    ),
    
    .groups = "drop"
  ) %>%
  arrange(
    desc(mean_SenMayo)
  )


cat("\n============================================\n")
cat("SenMayo AUCell by major cell type\n")
cat("Ranked by mean SenMayo\n")
cat("============================================\n")

print(
  celltype_summary,
  row.names = FALSE
)


# ============================================================
# 6. Global Kruskal-Wallis test
# ============================================================

kw <- kruskal.test(
  SenMayo_AUCell ~ celltype_major,
  data = sen_celltype_df
)


cat("\n============================================\n")
cat("Global Kruskal-Wallis test\n")
cat("============================================\n")

print(kw)


# ============================================================
# 7. Optional:
# Myeloid vs every other cell type
# ============================================================

other_types <- setdiff(
  celltype_order,
  "Myeloid"
)

myeloid_vs_others <- do.call(
  rbind,
  lapply(
    other_types,
    function(ct) {
      
      myeloid_values <- sen_celltype_df$SenMayo_AUCell[
        sen_celltype_df$celltype_major == "Myeloid"
      ]
      
      other_values <- sen_celltype_df$SenMayo_AUCell[
        sen_celltype_df$celltype_major == ct
      ]
      
      wt <- wilcox.test(
        myeloid_values,
        other_values,
        exact = FALSE
      )
      
      data.frame(
        comparison = paste0(
          "Myeloid vs ",
          ct
        ),
        
        other_celltype = ct,
        
        n_myeloid = length(
          myeloid_values
        ),
        
        n_other = length(
          other_values
        ),
        
        mean_myeloid = mean(
          myeloid_values,
          na.rm = TRUE
        ),
        
        mean_other = mean(
          other_values,
          na.rm = TRUE
        ),
        
        delta_mean_myeloid_minus_other =
          mean(
            myeloid_values,
            na.rm = TRUE
          ) -
          mean(
            other_values,
            na.rm = TRUE
          ),
        
        p_value = wt$p.value
      )
    }
  )
)


myeloid_vs_others$p_adj_BH <- p.adjust(
  myeloid_vs_others$p_value,
  method = "BH"
)


cat("\n============================================\n")
cat("Myeloid vs other cell types\n")
cat("============================================\n")

print(
  myeloid_vs_others,
  row.names = FALSE
)


# ============================================================
# Add significance stars:
# each cell type vs Myeloid
# BH-adjusted Wilcoxon p values
# ============================================================

p_to_star <- function(p) {
  if (is.na(p)) return("")
  if (p < 0.0001) return("****")
  if (p < 0.001)  return("***")
  if (p < 0.01)   return("**")
  if (p < 0.05)   return("*")
  return("ns")
}


# ------------------------------------------------------------
# 1. Prepare significance annotations
# ------------------------------------------------------------

sig_df <- myeloid_vs_others %>%
  mutate(
    star = vapply(
      p_adj_BH,
      p_to_star,
      character(1)
    ),
    
    celltype_major = factor(
      other_celltype,
      levels = celltype_order
    )
  )


print(sig_df)


# ------------------------------------------------------------
# 2. 给每个 cell type 单独计算星号高度
#    避免星号都挤在同一条线上
# ------------------------------------------------------------

celltype_ymax <- sen_celltype_df %>%
  group_by(celltype_major) %>%
  summarise(
    ymax = max(
      SenMayo_AUCell,
      na.rm = TRUE
    ),
    .groups = "drop"
  )


sig_df <- sig_df %>%
  left_join(
    celltype_ymax,
    by = "celltype_major"
  ) %>%
  mutate(
    y_star = ymax + 0.008
  )


# ------------------------------------------------------------
# 3. Myeloid 本身不标星号
# ------------------------------------------------------------

myeloid_ymax <- sen_celltype_df %>%
  filter(
    celltype_major == "Myeloid"
  ) %>%
  summarise(
    ymax = max(
      SenMayo_AUCell,
      na.rm = TRUE
    )
  ) %>%
  pull(ymax)


# ------------------------------------------------------------
# 4. 重新作图
# ------------------------------------------------------------

overall_ymax <- max(
  c(
    sen_celltype_df$SenMayo_AUCell,
    sig_df$y_star
  ),
  na.rm = TRUE
)


p_celltype_senmayo_sig <- ggplot(
  sen_celltype_df,
  aes(
    x = celltype_major,
    y = SenMayo_AUCell,
    fill = celltype_major
  )
) +
  
  geom_violin(
    trim = FALSE,
    scale = "width",
    width = 0.88,
    color = NA,
    alpha = 0.95
  ) +
  
  geom_boxplot(
    width = 0.13,
    outlier.shape = NA,
    color = "#555555",
    fill = "white",
    linewidth = 0.55
  ) +
  
  geom_text(
    data = sig_df,
    aes(
      x = celltype_major,
      y = y_star,
      label = star
    ),
    inherit.aes = FALSE,
    fontface = "bold",
    size = 5.5,
    color = "black"
  ) +
  
  scale_fill_manual(
    values = celltype_cols,
    drop = FALSE
  ) +
  
  coord_cartesian(
    ylim = c(
      0,
      overall_ymax + 0.008
    ),
    clip = "off"
  ) +
  
  labs(
    title = "SenMayo activity across cell types",
    subtitle = "Significance: each cell type vs Myeloid, BH-adjusted Wilcoxon test",
    x = NULL,
    y = "SenMayo AUCell score"
  ) +
  
  theme_classic(
    base_size = 15
  ) +
  
  theme(
    plot.title = element_text(
      hjust = 0.5,
      face = "bold",
      size = 18
    ),
    
    plot.subtitle = element_text(
      hjust = 0.5,
      size = 10
    ),
    
    axis.title.y = element_text(
      face = "bold",
      size = 14
    ),
    
    axis.text.x = element_text(
      angle = 35,
      hjust = 1,
      vjust = 1,
      face = "bold",
      color = "black",
      size = 11
    ),
    
    axis.text.y = element_text(
      color = "black",
      size = 12
    ),
    
    axis.line = element_line(
      color = "black",
      linewidth = 0.9
    ),
    
    axis.ticks = element_line(
      color = "black",
      linewidth = 0.8
    ),
    
    legend.position = "none",
    
    plot.margin = margin(
      t = 10,
      r = 12,
      b = 12,
      l = 10
    )
  )


print(
  p_celltype_senmayo_sig
)


# ------------------------------------------------------------
# 5. Save PDF ONLY
# ------------------------------------------------------------

ggsave(
  filename = file.path(
    base_dir,
    "09_AllCells_SenMayo_by_CellType_with_significance.pdf"
  ),
  plot = p_celltype_senmayo_sig,
  device = "pdf",
  width = 8.2,
  height = 6.0,
  units = "in"
)







# ============================================================
# 2V2
# Myeloid: Primary vs Recurrent
#
# 1. SenMayo AUCell
# 2. CDKN1A
# 3. CDKN2A
#
# Cell-pool statistics:
#   SenMayo: Mann-Whitney / Wilcoxon
#   CDKN expression: Mann-Whitney / Wilcoxon
#   CDKN positive fraction: Fisher exact test
#
# Also print paired Pair1 / Pair2 biological-sample results
#
# PDF ONLY
# D:/衰老2V2重做
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(ggplot2)
  library(scales)
})

base_dir <- "D:/衰老2V2重做"

DefaultAssay(pbmc) <- "RNA"


# ============================================================
# 1. Basic checks
# ============================================================

required_meta <- c(
  "celltype_annotation",
  "progression",
  "pair",
  "sample_id",
  "SenMayo_AUCell"
)

missing_meta <- setdiff(
  required_meta,
  colnames(pbmc@meta.data)
)

if (length(missing_meta) > 0) {
  stop(
    "Missing metadata: ",
    paste(missing_meta, collapse = ", ")
  )
}

required_genes <- c(
  "CDKN1A",
  "CDKN2A"
)

missing_genes <- setdiff(
  required_genes,
  rownames(pbmc)
)

if (length(missing_genes) > 0) {
  stop(
    "Missing genes: ",
    paste(missing_genes, collapse = ", ")
  )
}


# ============================================================
# 2. Extract Myeloid cells
# ============================================================

myeloid <- subset(
  pbmc,
  subset = celltype_annotation == "Myeloid"
)

DefaultAssay(myeloid) <- "RNA"

cat("\n============================================\n")
cat("MYELOID OBJECT\n")
cat("============================================\n")

print(myeloid)

cat("\nMyeloid cells by progression:\n")

print(
  table(
    myeloid$progression
  )
)

cat("\nMyeloid cells by sample:\n")

print(
  table(
    myeloid$sample_id
  )
)

cat("\nPair x progression:\n")

print(
  table(
    myeloid$pair,
    myeloid$progression
  )
)


# ============================================================
# 3. Prepare analysis dataframe
# ============================================================

myeloid_df <- FetchData(
  myeloid,
  vars = c(
    "pair",
    "sample_id",
    "progression",
    "SenMayo_AUCell",
    "CDKN1A",
    "CDKN2A"
  )
) %>%
  tibble::rownames_to_column("cell") %>%
  mutate(
    
    progression = factor(
      progression,
      levels = c(
        "Primary",
        "Recurrent"
      )
    ),
    
    CDKN1A_pos = CDKN1A > 0,
    
    CDKN2A_pos = CDKN2A > 0
  )


# ============================================================
# 4. Colors
# Same as previous Primary / Recurrent plots
# ============================================================

group_cols <- c(
  "Primary"   = "#B3B1CD",
  "Recurrent" = "#A4D1D0"
)


# ============================================================
# 5. Helper: p-value formatting
# ============================================================

format_p <- function(p) {
  
  if (is.na(p)) {
    return("NA")
  }
  
  if (p < 0.001) {
    return(
      format.pval(
        p,
        digits = 3,
        eps = 0.001
      )
    )
  }
  
  sprintf("%.3f", p)
}


p_to_star <- function(p) {
  
  if (is.na(p)) {
    return("NA")
  }
  
  if (p < 0.0001) {
    return("****")
  }
  
  if (p < 0.001) {
    return("***")
  }
  
  if (p < 0.01) {
    return("**")
  }
  
  if (p < 0.05) {
    return("*")
  }
  
  return("ns")
}


# ============================================================
# 6. SenMayo statistics
# ============================================================

sen_primary <- myeloid_df$SenMayo_AUCell[
  myeloid_df$progression == "Primary"
]

sen_recurrent <- myeloid_df$SenMayo_AUCell[
  myeloid_df$progression == "Recurrent"
]


sen_wt <- wilcox.test(
  sen_recurrent,
  sen_primary,
  exact = FALSE
)


sen_summary <- myeloid_df %>%
  group_by(progression) %>%
  summarise(
    
    n_cells = n(),
    
    mean_SenMayo = mean(
      SenMayo_AUCell,
      na.rm = TRUE
    ),
    
    median_SenMayo = median(
      SenMayo_AUCell,
      na.rm = TRUE
    ),
    
    .groups = "drop"
  )


cat("\n============================================\n")
cat("Myeloid SenMayo: Primary vs Recurrent\n")
cat("============================================\n")

print(
  sen_summary,
  row.names = FALSE
)

cat(
  "\nMann-Whitney p =",
  sen_wt$p.value,
  "\n"
)


# ============================================================
# 7. Figure 10
# Myeloid SenMayo
# Same style as previous SenMayo figure
# ============================================================

sen_ymax <- max(
  myeloid_df$SenMayo_AUCell,
  na.rm = TRUE
)

sen_star_y <- sen_ymax + 0.008


p_myeloid_senmayo <- ggplot(
  myeloid_df,
  aes(
    x = progression,
    y = SenMayo_AUCell,
    fill = progression
  )
) +
  
  geom_violin(
    trim = FALSE,
    scale = "width",
    width = 0.82,
    color = "#222222",
    linewidth = 0.75,
    alpha = 0.88
  ) +
  
  geom_jitter(
    aes(
      color = progression
    ),
    width = 0.18,
    height = 0,
    size = 0.60,
    alpha = 0.22,
    show.legend = FALSE
  ) +
  
  scale_fill_manual(
    values = group_cols
  ) +
  
  scale_color_manual(
    values = group_cols
  ) +
  
  scale_x_discrete(
    labels = c(
      "Primary" = "pGB",
      "Recurrent" = "rGB"
    )
  ) +
  
  annotate(
    "text",
    x = 2,
    y = sen_star_y,
    label = p_to_star(
      sen_wt$p.value
    ),
    fontface = "bold",
    size = 6
  ) +
  
  coord_cartesian(
    ylim = c(
      0,
      sen_ymax + 0.018
    ),
    clip = "off"
  ) +
  
  labs(
    title = "SenMayo activity in Myeloid cells",
    x = NULL,
    y = "SenMayo AUCell score"
  ) +
  
  theme_classic(
    base_size = 15
  ) +
  
  theme(
    
    plot.title = element_text(
      hjust = 0.5,
      face = "bold",
      size = 16
    ),
    
    axis.title.y = element_text(
      face = "bold",
      size = 14
    ),
    
    axis.text.x = element_text(
      face = "bold",
      color = "black",
      size = 13
    ),
    
    axis.text.y = element_text(
      color = "black",
      size = 12
    ),
    
    axis.line = element_line(
      color = "black",
      linewidth = 0.9
    ),
    
    axis.ticks = element_line(
      color = "black",
      linewidth = 0.8
    ),
    
    legend.position = "none"
  )


print(
  p_myeloid_senmayo
)


ggsave(
  filename = file.path(
    base_dir,
    "10_Myeloid_SenMayo_Primary_vs_Recurrent.pdf"
  ),
  plot = p_myeloid_senmayo,
  device = "pdf",
  width = 4.8,
  height = 4.5,
  units = "in"
)


# ============================================================
# 8. General CDKN plotting function
# ============================================================

make_myeloid_cdkn_plot <- function(
    data,
    gene,
    output_file
) {
  
  gene_df <- data.frame(
    
    progression = data$progression,
    
    expression = data[[gene]]
    
  ) %>%
    filter(
      !is.na(progression),
      !is.na(expression)
    ) %>%
    mutate(
      
      progression = factor(
        progression,
        levels = c(
          "Primary",
          "Recurrent"
        )
      ),
      
      positive = expression > 0
    )
  
  
  # ==========================================================
  # Summary
  # ==========================================================
  
  summary_df <- gene_df %>%
    group_by(progression) %>%
    summarise(
      
      n_cells = n(),
      
      mean_expression =
        mean(
          expression,
          na.rm = TRUE
        ),
      
      median_expression =
        median(
          expression,
          na.rm = TRUE
        ),
      
      pct_positive =
        mean(
          positive,
          na.rm = TRUE
        ) * 100,
      
      .groups = "drop"
    )
  
  
  cat("\n============================================\n")
  cat(gene, " in Myeloid\n")
  cat("============================================\n")
  
  print(
    summary_df,
    row.names = FALSE
  )
  
  
  # ==========================================================
  # Expression Wilcoxon
  # ==========================================================
  
  p_exp <- gene_df$expression[
    gene_df$progression == "Primary"
  ]
  
  r_exp <- gene_df$expression[
    gene_df$progression == "Recurrent"
  ]
  
  
  wt <- wilcox.test(
    r_exp,
    p_exp,
    exact = FALSE
  )
  
  
  # ==========================================================
  # Positive fraction Fisher
  #
  # OR = Recurrent relative to Primary
  # ==========================================================
  
  rp <- sum(
    gene_df$progression == "Recurrent" &
      gene_df$positive,
    na.rm = TRUE
  )
  
  rn <- sum(
    gene_df$progression == "Recurrent" &
      !gene_df$positive,
    na.rm = TRUE
  )
  
  pp <- sum(
    gene_df$progression == "Primary" &
      gene_df$positive,
    na.rm = TRUE
  )
  
  pn <- sum(
    gene_df$progression == "Primary" &
      !gene_df$positive,
    na.rm = TRUE
  )
  
  
  ft <- fisher.test(
    matrix(
      c(
        rp,
        rn,
        pp,
        pn
      ),
      nrow = 2,
      byrow = TRUE
    )
  )
  
  
  fisher_or <- as.numeric(
    ft$estimate
  )
  
  
  # ==========================================================
  # Mean difference
  # ==========================================================
  
  mean_primary <- mean(
    p_exp,
    na.rm = TRUE
  )
  
  mean_recurrent <- mean(
    r_exp,
    na.rm = TRUE
  )
  
  delta_mean <-
    mean_recurrent -
    mean_primary
  
  
  pct_primary <-
    mean(
      p_exp > 0,
      na.rm = TRUE
    ) * 100
  
  
  pct_recurrent <-
    mean(
      r_exp > 0,
      na.rm = TRUE
    ) * 100
  
  
  # ==========================================================
  # Console statistics
  # ==========================================================
  
  cat(
    "\nExpression Mann-Whitney p =",
    wt$p.value,
    "\n"
  )
  
  cat(
    "Positive fraction Fisher OR =",
    fisher_or,
    "\n"
  )
  
  cat(
    "Positive fraction Fisher p =",
    ft$p.value,
    "\n"
  )
  
  cat(
    "Primary mean =",
    mean_primary,
    "\n"
  )
  
  cat(
    "Recurrent mean =",
    mean_recurrent,
    "\n"
  )
  
  cat(
    "Delta mean (Recurrent - Primary) =",
    delta_mean,
    "\n"
  )
  
  
  # ==========================================================
  # X-axis labels
  # ==========================================================
  
  x_labels <- c(
    
    "Primary" = paste0(
      "pGB",
      "\n",
      "n=",
      scales::comma(
        length(p_exp)
      ),
      "\n",
      gene,
      "+ ",
      sprintf(
        "%.1f%%",
        pct_primary
      )
    ),
    
    "Recurrent" = paste0(
      "rGB",
      "\n",
      "n=",
      scales::comma(
        length(r_exp)
      ),
      "\n",
      gene,
      "+ ",
      sprintf(
        "%.1f%%",
        pct_recurrent
      )
    )
  )
  
  
  # ==========================================================
  # Statistical text
  # ==========================================================
  
  expression_text <- paste0(
    "Expression: Mann-Whitney p=",
    format_p(
      wt$p.value
    )
  )
  
  
  fisher_text <- paste0(
    "Positive fraction: Fisher OR=",
    sprintf(
      "%.2f",
      fisher_or
    ),
    ", p=",
    format_p(
      ft$p.value
    )
  )
  
  
  delta_text <- paste0(
    "\u0394 mean = ",
    sprintf(
      "%.3f",
      delta_mean
    )
  )
  
  
  # ==========================================================
  # Y-axis positions
  # ==========================================================
  
  ymax <- max(
    gene_df$expression,
    na.rm = TRUE
  )
  
  
  if (
    !is.finite(ymax) ||
    ymax <= 0
  ) {
    ymax <- 1
  }
  
  
  ylim_top <- ymax * 1.18
  
  annotation_y1 <- ylim_top * 0.97
  
  annotation_y2 <- ylim_top * 0.915
  
  delta_y <- max(
    mean_primary,
    mean_recurrent
  ) + ylim_top * 0.075
  
  
  # ==========================================================
  # Plot
  # ==========================================================
  
  p <- ggplot(
    gene_df,
    aes(
      x = progression,
      y = expression,
      fill = progression
    )
  ) +
    
    geom_violin(
      trim = FALSE,
      scale = "width",
      width = 0.78,
      color = NA,
      alpha = 0.95
    ) +
    
    stat_summary(
      fun = mean,
      geom = "crossbar",
      width = 0.30,
      linewidth = 1.0,
      color = "#555555"
    ) +
    
    geom_hline(
      yintercept = 0,
      linetype = "dashed",
      linewidth = 0.7,
      color = "#777777"
    ) +
    
    scale_fill_manual(
      values = group_cols
    ) +
    
    scale_x_discrete(
      labels = x_labels
    ) +
    
    coord_cartesian(
      ylim = c(
        -0.03,
        ylim_top
      ),
      clip = "off"
    ) +
    
    # --------------------------------------------------------
  # Expression statistic
  # --------------------------------------------------------
  
  annotate(
    "text",
    x = 0.58,
    y = annotation_y1,
    label = expression_text,
    hjust = 0,
    vjust = 1,
    size = 4.8
  ) +
    
    # --------------------------------------------------------
  # Positive fraction statistic
  # --------------------------------------------------------
  
  annotate(
    "text",
    x = 0.58,
    y = annotation_y2,
    label = fisher_text,
    hjust = 0,
    vjust = 1,
    size = 4.8
  ) +
    
    # --------------------------------------------------------
  # Mean labels
  # --------------------------------------------------------
  
  annotate(
    "text",
    x = 1,
    y =
      mean_primary +
      ylim_top * 0.018,
    label = paste0(
      "mean=",
      sprintf(
        "%.2f",
        mean_primary
      )
    ),
    size = 4.6
  ) +
    
    annotate(
      "text",
      x = 2,
      y =
        mean_recurrent +
        ylim_top * 0.018,
      label = paste0(
        "mean=",
        sprintf(
          "%.2f",
          mean_recurrent
        )
      ),
      size = 4.6
    ) +
    
    # --------------------------------------------------------
  # Delta mean
  # --------------------------------------------------------
  
  annotate(
    "label",
    x = 1.68,
    y = delta_y,
    label = delta_text,
    size = 4.7,
    fontface = "bold",
    fill = "white",
    linewidth = 0.4
  ) +
    
    labs(
      title = paste0(
        gene,
        " expression in Myeloid cells"
      ),
      x = NULL,
      y = paste0(
        gene,
        " expression"
      )
    ) +
    
    theme_classic(
      base_size = 15
    ) +
    
    theme(
      
      plot.title = element_text(
        hjust = 0.5,
        size = 19
      ),
      
      axis.title.y = element_text(
        size = 16
      ),
      
      axis.text.x = element_text(
        angle = 22,
        hjust = 1,
        color = "black",
        size = 12
      ),
      
      axis.text.y = element_text(
        color = "black",
        size = 12
      ),
      
      axis.line = element_line(
        color = "black",
        linewidth = 0.8
      ),
      
      axis.ticks = element_line(
        color = "black",
        linewidth = 0.7
      ),
      
      panel.grid.major.y = element_line(
        color = "#E6E6E6",
        linewidth = 0.45
      ),
      
      panel.grid.major.x =
        element_blank(),
      
      panel.grid.minor =
        element_blank(),
      
      legend.position =
        "none"
    )
  
  
  print(p)
  
  
  ggsave(
    filename = file.path(
      base_dir,
      output_file
    ),
    plot = p,
    device = "pdf",
    width = 7.2,
    height = 6.8,
    units = "in"
  )
  
  
  invisible(
    list(
      plot = p,
      summary = summary_df,
      wilcox = wt,
      fisher = ft,
      delta_mean = delta_mean
    )
  )
}


# ============================================================
# 9. Figure 11
# Myeloid CDKN1A
# ============================================================

res_myeloid_CDKN1A <- make_myeloid_cdkn_plot(
  data = myeloid_df,
  gene = "CDKN1A",
  output_file =
    "11_Myeloid_CDKN1A_Primary_vs_Recurrent.pdf"
)


# ============================================================
# 10. Figure 12
# Myeloid CDKN2A
# ============================================================

res_myeloid_CDKN2A <- make_myeloid_cdkn_plot(
  data = myeloid_df,
  gene = "CDKN2A",
  output_file =
    "12_Myeloid_CDKN2A_Primary_vs_Recurrent.pdf"
)


# ============================================================
# 11. Biological-sample-level paired summary
#
# Important:
# only 2 pairs, so do NOT over-interpret a paired p-value.
# We mainly inspect direction consistency.
# ============================================================

myeloid_sample_summary <- myeloid_df %>%
  group_by(
    pair,
    sample_id,
    progression
  ) %>%
  summarise(
    
    n_myeloid = n(),
    
    mean_SenMayo =
      mean(
        SenMayo_AUCell,
        na.rm = TRUE
      ),
    
    median_SenMayo =
      median(
        SenMayo_AUCell,
        na.rm = TRUE
      ),
    
    mean_CDKN1A =
      mean(
        CDKN1A,
        na.rm = TRUE
      ),
    
    pct_CDKN1A_pos =
      mean(
        CDKN1A > 0,
        na.rm = TRUE
      ) * 100,
    
    mean_CDKN2A =
      mean(
        CDKN2A,
        na.rm = TRUE
      ),
    
    pct_CDKN2A_pos =
      mean(
        CDKN2A > 0,
        na.rm = TRUE
      ) * 100,
    
    .groups = "drop"
  ) %>%
  arrange(
    pair,
    progression
  )


cat("\n\n============================================\n")
cat("MYELOID SAMPLE-LEVEL SUMMARY\n")
cat("============================================\n")

print(
  myeloid_sample_summary,
  row.names = FALSE
)


# ============================================================
# 12. Calculate paired R - P changes
# ============================================================

myeloid_paired_change <- myeloid_sample_summary %>%
  select(
    pair,
    progression,
    mean_SenMayo,
    median_SenMayo,
    mean_CDKN1A,
    pct_CDKN1A_pos,
    mean_CDKN2A,
    pct_CDKN2A_pos
  ) %>%
  pivot_wider(
    names_from = progression,
    values_from = c(
      mean_SenMayo,
      median_SenMayo,
      mean_CDKN1A,
      pct_CDKN1A_pos,
      mean_CDKN2A,
      pct_CDKN2A_pos
    )
  ) %>%
  mutate(
    
    delta_mean_SenMayo =
      mean_SenMayo_Recurrent -
      mean_SenMayo_Primary,
    
    delta_median_SenMayo =
      median_SenMayo_Recurrent -
      median_SenMayo_Primary,
    
    delta_mean_CDKN1A =
      mean_CDKN1A_Recurrent -
      mean_CDKN1A_Primary,
    
    delta_pct_CDKN1A =
      pct_CDKN1A_pos_Recurrent -
      pct_CDKN1A_pos_Primary,
    
    delta_mean_CDKN2A =
      mean_CDKN2A_Recurrent -
      mean_CDKN2A_Primary,
    
    delta_pct_CDKN2A =
      pct_CDKN2A_pos_Recurrent -
      pct_CDKN2A_pos_Primary
  )


cat("\n============================================\n")
cat("MYELOID PAIRED CHANGE: Recurrent - Primary\n")
cat("============================================\n")

print(
  myeloid_paired_change,
  row.names = FALSE
)


# ============================================================
# 13. Direction consistency
# ============================================================

direction_summary <- data.frame(
  
  metric = c(
    "Mean SenMayo",
    "Median SenMayo",
    "Mean CDKN1A",
    "CDKN1A positive fraction",
    "Mean CDKN2A",
    "CDKN2A positive fraction"
  ),
  
  n_pairs_recurrent_higher = c(
    
    sum(
      myeloid_paired_change$delta_mean_SenMayo > 0,
      na.rm = TRUE
    ),
    
    sum(
      myeloid_paired_change$delta_median_SenMayo > 0,
      na.rm = TRUE
    ),
    
    sum(
      myeloid_paired_change$delta_mean_CDKN1A > 0,
      na.rm = TRUE
    ),
    
    sum(
      myeloid_paired_change$delta_pct_CDKN1A > 0,
      na.rm = TRUE
    ),
    
    sum(
      myeloid_paired_change$delta_mean_CDKN2A > 0,
      na.rm = TRUE
    ),
    
    sum(
      myeloid_paired_change$delta_pct_CDKN2A > 0,
      na.rm = TRUE
    )
  ),
  
  total_pairs = 2
)


cat("\n============================================\n")
cat("MYELOID DIRECTION CONSISTENCY\n")
cat("============================================\n")

print(
  direction_summary,
  row.names = FALSE
)


cat("\n============================================\n")
cat("PDF files saved:\n")
cat("10_Myeloid_SenMayo_Primary_vs_Recurrent.pdf\n")
cat("11_Myeloid_CDKN1A_Primary_vs_Recurrent.pdf\n")
cat("12_Myeloid_CDKN2A_Primary_vs_Recurrent.pdf\n")
cat("Directory:\n")
cat(base_dir, "\n")
cat("============================================\n")