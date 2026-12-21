# ============================================================
# CDKN1A / CDKN2A expression
#
# 1. 全髓系内部 SenMayo top20%
#    Senescent myeloid vs Non-senescent myeloid
#
# 2. Macrophage/TAM-like 内部 SenMayo top20%
#    Senescent macrophage vs Non-senescent macrophage
#
# 输出：
# PDF only
#
# 本地 Windows 路径：
# D:/衰老生信探索/GSE174554全部分析内容/GSE174554 30v30/results/figures
# ============================================================


suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(ggplot2)
  library(scales)
})


options(stringsAsFactors = FALSE)


# ============================================================
# 0. 本地路径
# ============================================================

result_dir <- "D:/衰老生信探索/GSE174554全部分析内容/GSE174554 30v30/results"

rds_dir <- file.path(
  result_dir,
  "rds"
)

fig_dir <- file.path(
  result_dir,
  "figures"
)

dir.create(
  fig_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# ============================================================
# 1. 自动寻找最终髓系 RDS
# ============================================================

rds_candidate1 <- file.path(
  rds_dir,
  "GSE174554_myeloid_new.rds"
)

rds_candidate2 <- file.path(
  rds_dir,
  "GSE174554_myeloid_dims15_res01_final_annotated.rds"
)


if (file.exists(rds_candidate1)) {
  
  myeloid_rds <- rds_candidate1
  
} else if (file.exists(rds_candidate2)) {
  
  myeloid_rds <- rds_candidate2
  
} else {
  
  stop(
    paste0(
      "没有找到髓系 RDS。\n请检查目录：\n",
      rds_dir,
      "\n\n预期文件名之一：\n",
      basename(rds_candidate1),
      "\n",
      basename(rds_candidate2)
    )
  )
}


cat("\n============================================\n")
cat("Using myeloid RDS:\n")
cat(myeloid_rds, "\n")
cat("============================================\n")


# ============================================================
# 2. 读取髓系对象
# ============================================================

myeloid15 <- readRDS(
  myeloid_rds
)

DefaultAssay(myeloid15) <- "RNA"


cat("\n===== Loaded myeloid object =====\n")
print(myeloid15)


# ============================================================
# 3. 基础检查
# ============================================================

required_meta <- c(
  "myeloid_major_anno_new",
  "SenMayo_AUCell"
)


missing_meta <- setdiff(
  required_meta,
  colnames(myeloid15@meta.data)
)


if (length(missing_meta) > 0) {
  
  stop(
    paste0(
      "Missing metadata columns: ",
      paste(missing_meta, collapse = ", ")
    )
  )
}


genes_interest <- c(
  "CDKN1A",
  "CDKN2A"
)


missing_genes <- setdiff(
  genes_interest,
  rownames(myeloid15)
)


if (length(missing_genes) > 0) {
  
  stop(
    paste0(
      "Missing genes in myeloid object: ",
      paste(missing_genes, collapse = ", ")
    )
  )
}


cat("\n===== Myeloid annotation counts =====\n")
print(
  table(
    myeloid15$myeloid_major_anno_new,
    useNA = "ifany"
  )
)


cat("\n===== SenMayo AUCell summary =====\n")
print(
  summary(
    myeloid15$SenMayo_AUCell
  )
)


# ============================================================
# 4. 定义全髓系内部 top20%
# ============================================================
#
# 注意：
# 这里不使用以前的 gse$SenMayo_high
#
# 因为以前的 SenMayo_high 是：
# 所有细胞整体的 top20%
#
# 这次我们明确重新定义：
# 所有 Myeloid 内部的 SenMayo_AUCell top20%
#
# ============================================================


myeloid_cutoff <- quantile(
  myeloid15$SenMayo_AUCell,
  probs = 0.80,
  na.rm = TRUE
)


myeloid15$Myeloid_intrinsic_SenMayo_high <-
  myeloid15$SenMayo_AUCell >= myeloid_cutoff


myeloid15$MyeloidSen_state_intrinsic <- ifelse(
  myeloid15$Myeloid_intrinsic_SenMayo_high,
  "senescent_myeloid",
  "non_senescent_myeloid"
)


myeloid15$MyeloidSen_state_intrinsic <- factor(
  myeloid15$MyeloidSen_state_intrinsic,
  levels = c(
    "non_senescent_myeloid",
    "senescent_myeloid"
  )
)


cat("\n============================================\n")
cat("All-myeloid intrinsic SenMayo definition\n")
cat("============================================\n")

cat(
  "Myeloid SenMayo 80% cutoff = ",
  myeloid_cutoff,
  "\n"
)

print(
  table(
    myeloid15$MyeloidSen_state_intrinsic
  )
)

cat(
  "Senescent myeloid fraction = ",
  round(
    mean(
      myeloid15$Myeloid_intrinsic_SenMayo_high,
      na.rm = TRUE
    ) * 100,
    2
  ),
  "%\n"
)


# ============================================================
# 5. 提取 Macrophage/TAM-like
# ============================================================

mac <- subset(
  myeloid15,
  subset =
    myeloid_major_anno_new == "Macrophage/TAM-like"
)


DefaultAssay(mac) <- "RNA"


cat("\n===== Macrophage/TAM-like object =====\n")
print(mac)


# ============================================================
# 6. 定义巨噬细胞内部 top20%
# ============================================================

mac_cutoff <- quantile(
  mac$SenMayo_AUCell,
  probs = 0.80,
  na.rm = TRUE
)


mac$Mac_intrinsic_SenMayo_high <-
  mac$SenMayo_AUCell >= mac_cutoff


mac$MacSen_state_intrinsic <- ifelse(
  mac$Mac_intrinsic_SenMayo_high,
  "senescent_macrophage",
  "non_senescent_macrophage"
)


mac$MacSen_state_intrinsic <- factor(
  mac$MacSen_state_intrinsic,
  levels = c(
    "non_senescent_macrophage",
    "senescent_macrophage"
  )
)


cat("\n============================================\n")
cat("Macrophage intrinsic SenMayo definition\n")
cat("============================================\n")

cat(
  "Macrophage SenMayo 80% cutoff = ",
  mac_cutoff,
  "\n"
)

print(
  table(
    mac$MacSen_state_intrinsic
  )
)

cat(
  "Senescent macrophage fraction = ",
  round(
    mean(
      mac$Mac_intrinsic_SenMayo_high,
      na.rm = TRUE
    ) * 100,
    2
  ),
  "%\n"
)


# ============================================================
# 7. 配色
# ============================================================
#
# 完全沿用你给我的 AURKB 图的视觉关系
#
# non-senescent：浅紫
# senescent：浅青
#
# ============================================================

non_sen_col <- "#C9C7E2"
sen_col     <- "#B8DDDD"


# ============================================================
# 8. p 值格式函数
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
  
  sprintf(
    "%.3f",
    p
  )
}


# ============================================================
# 9. 通用 violin 绘图函数
# ============================================================

make_expression_violin <- function(
    obj,
    gene,
    group_col,
    group_levels,
    display_group_names,
    title_text,
    output_filename
) {
  
  cat(
    "\n\n============================================\n",
    gene,
    "\n============================================\n"
  )
  
  
  # ----------------------------------------------------------
  # 9.1 提取数据
  # ----------------------------------------------------------
  
  plot_df <- FetchData(
    obj,
    vars = c(
      group_col,
      gene
    )
  )
  
  
  colnames(plot_df) <- c(
    "group",
    "expression"
  )
  
  
  plot_df <- plot_df %>%
    filter(
      !is.na(group),
      !is.na(expression)
    ) %>%
    mutate(
      
      group = factor(
        as.character(group),
        levels = group_levels
      ),
      
      positive =
        expression > 0
    )
  
  
  # ----------------------------------------------------------
  # 9.2 每组 summary
  # ----------------------------------------------------------
  
  summary_df <- plot_df %>%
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
  
  
  cat("\n===== Summary =====\n")
  print(summary_df)
  
  
  # ----------------------------------------------------------
  # 9.3 Expression：
  # Mann-Whitney / Wilcoxon rank-sum
  # ----------------------------------------------------------
  
  non_exp <- plot_df$expression[
    plot_df$group == group_levels[1]
  ]
  
  
  sen_exp <- plot_df$expression[
    plot_df$group == group_levels[2]
  ]
  
  
  wt <- wilcox.test(
    sen_exp,
    non_exp,
    exact = FALSE
  )
  
  
  # ----------------------------------------------------------
  # 9.4 Positive fraction：
  # Fisher exact
  #
  # OR方向：
  # senescent / non-senescent
  # ----------------------------------------------------------
  
  sen_positive <- sum(
    plot_df$group == group_levels[2] &
      plot_df$positive,
    na.rm = TRUE
  )
  
  
  sen_negative <- sum(
    plot_df$group == group_levels[2] &
      !plot_df$positive,
    na.rm = TRUE
  )
  
  
  non_positive <- sum(
    plot_df$group == group_levels[1] &
      plot_df$positive,
    na.rm = TRUE
  )
  
  
  non_negative <- sum(
    plot_df$group == group_levels[1] &
      !plot_df$positive,
    na.rm = TRUE
  )
  
  
  fisher_matrix <- matrix(
    
    c(
      sen_positive,
      sen_negative,
      non_positive,
      non_negative
    ),
    
    nrow = 2,
    byrow = TRUE
  )
  
  
  ft <- fisher.test(
    fisher_matrix
  )
  
  
  fisher_or <- as.numeric(
    ft$estimate
  )
  
  
  # ----------------------------------------------------------
  # 9.5 mean difference
  # ----------------------------------------------------------
  
  mean_non <- mean(
    non_exp,
    na.rm = TRUE
  )
  
  
  mean_sen <- mean(
    sen_exp,
    na.rm = TRUE
  )
  
  
  delta_mean <-
    mean_sen -
    mean_non
  
  
  # ----------------------------------------------------------
  # 9.6 两组细胞数与阳性率
  # ----------------------------------------------------------
  
  n_non <- length(non_exp)
  n_sen <- length(sen_exp)
  
  
  pct_non <- mean(
    non_exp > 0,
    na.rm = TRUE
  ) * 100
  
  
  pct_sen <- mean(
    sen_exp > 0,
    na.rm = TRUE
  ) * 100
  
  
  # ----------------------------------------------------------
  # 9.7 x 轴文字
  # ----------------------------------------------------------
  
  x_label_non <- paste0(
    display_group_names[1],
    "\n",
    "n=",
    scales::comma(n_non),
    "\n",
    gene,
    "+ ",
    sprintf(
      "%.1f%%",
      pct_non
    )
  )
  
  
  x_label_sen <- paste0(
    display_group_names[2],
    "\n",
    "n=",
    scales::comma(n_sen),
    "\n",
    gene,
    "+ ",
    sprintf(
      "%.1f%%",
      pct_sen
    )
  )
  
  
  x_labels <- c(
    x_label_non,
    x_label_sen
  )
  
  
  names(x_labels) <-
    group_levels
  
  
  # ----------------------------------------------------------
  # 9.8 顶部统计文字
  # ----------------------------------------------------------
  
  expression_text <- paste0(
    "Expression: Mann-Whitney p=",
    format_p(
      wt$p.value
    )
  )
  
  
  positive_text <- paste0(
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
  
  
  # ----------------------------------------------------------
  # 9.9 计算 y 轴范围
  # ----------------------------------------------------------
  
  ymax <- max(
    plot_df$expression,
    na.rm = TRUE
  )
  
  
  if (
    !is.finite(ymax) ||
    ymax <= 0
  ) {
    
    ymax <- 1
  }
  
  
  # 给顶部统计文字留位置
  ylim_top <-
    ymax * 1.16
  
  
  # 如果有特别离谱的单个高表达细胞，
  # 防止整个图被极端值拉得过高
  q999 <- as.numeric(
    quantile(
      plot_df$expression,
      probs = 0.999,
      na.rm = TRUE
    )
  )
  
  
  if (
    is.finite(q999) &&
    q999 > 0 &&
    ymax > q999 * 2
  ) {
    
    ylim_top <-
      q999 * 1.65
  }
  
  
  annotation_y1 <-
    ylim_top * 0.965
  
  
  annotation_y2 <-
    ylim_top * 0.915
  
  
  # Δ mean 框的位置
  delta_y <- max(
    mean_non,
    mean_sen
  ) + ylim_top * 0.07
  
  
  # ----------------------------------------------------------
  # 9.10 作图
  # ----------------------------------------------------------
  
  p <- ggplot(
    plot_df,
    aes(
      x = group,
      y = expression,
      fill = group
    )
  ) +
    
    
    # 小提琴
    geom_violin(
      
      width = 0.78,
      
      trim = FALSE,
      
      scale = "width",
      
      color = NA,
      
      alpha = 0.95
    ) +
    
    
    # mean 横线
    stat_summary(
      
      fun = mean,
      
      geom = "crossbar",
      
      width = 0.30,
      
      fatten = 0,
      
      linewidth = 1.1,
      
      color = "#555555"
    ) +
    
    
    # 0 水平虚线
    geom_hline(
      
      yintercept = 0,
      
      linetype = "dashed",
      
      linewidth = 0.8,
      
      color = "#777777"
    ) +
    
    
    # 颜色
    scale_fill_manual(
      
      values = setNames(
        
        c(
          non_sen_col,
          sen_col
        ),
        
        group_levels
      )
    ) +
    
    
    # x 轴文字
    scale_x_discrete(
      labels = x_labels
    ) +
    
    
    # 顶部留白
    coord_cartesian(
      ylim = c(
        -0.05,
        ylim_top
      ),
      clip = "off"
    ) +
    
    
    # --------------------------------------------------------
  # 顶部统计
  # --------------------------------------------------------
  
  annotate(
    
    "text",
    
    x = 0.60,
    
    y = annotation_y1,
    
    label = expression_text,
    
    hjust = 0,
    
    vjust = 1,
    
    size = 5.2
  ) +
    
    
    annotate(
      
      "text",
      
      x = 0.60,
      
      y = annotation_y2,
      
      label = positive_text,
      
      hjust = 0,
      
      vjust = 1,
      
      size = 5.2
    ) +
    
    
    # --------------------------------------------------------
  # mean 标签
  # --------------------------------------------------------
  
  annotate(
    
    "text",
    
    x = 1,
    
    y =
      mean_non +
      ylim_top * 0.018,
    
    label = paste0(
      "mean=",
      sprintf(
        "%.2f",
        mean_non
      )
    ),
    
    size = 5.0,
    
    vjust = 0
  ) +
    
    
    annotate(
      
      "text",
      
      x = 2,
      
      y =
        mean_sen +
        ylim_top * 0.018,
      
      label = paste0(
        "mean=",
        sprintf(
          "%.2f",
          mean_sen
        )
      ),
      
      size = 5.0,
      
      vjust = 0
    ) +
    
    
    # --------------------------------------------------------
  # Δ mean 框
  # --------------------------------------------------------
  
  annotate(
    
    "label",
    
    x = 1.68,
    
    y = delta_y,
    
    label = delta_text,
    
    size = 5.2,
    
    fontface = "bold",
    
    fill = "white",
    
    color = "black",
    
    linewidth = 0.45,
    
    label.padding = unit(
      0.15,
      "lines"
    )
  ) +
    
    
    labs(
      
      title = title_text,
      
      x = NULL,
      
      y = paste0(
        gene,
        " expression"
      )
    ) +
    
    
    theme_classic(
      base_size = 16
    ) +
    
    
    theme(
      
      # 标题
      plot.title = element_text(
        hjust = 0.5,
        face = "plain",
        size = 22,
        margin = margin(
          b = 7
        )
      ),
      
      # y轴标题
      axis.title.y = element_text(
        face = "plain",
        size = 17
      ),
      
      # x轴不需要标题
      axis.title.x =
        element_blank(),
      
      # x轴标签倾斜
      axis.text.x = element_text(
        angle = 22,
        hjust = 1,
        vjust = 1,
        color = "black",
        size = 13
      ),
      
      axis.text.y = element_text(
        color = "black",
        size = 13
      ),
      
      axis.line = element_line(
        color = "black",
        linewidth = 0.8
      ),
      
      axis.ticks = element_line(
        color = "black",
        linewidth = 0.7
      ),
      
      # 参考图有淡淡的横线
      panel.grid.major.y = element_line(
        color = "#E6E6E6",
        linewidth = 0.5
      ),
      
      panel.grid.major.x =
        element_blank(),
      
      panel.grid.minor =
        element_blank(),
      
      legend.position =
        "none",
      
      plot.margin = margin(
        t = 12,
        r = 18,
        b = 18,
        l = 12
      )
    )
  
  
  # ----------------------------------------------------------
  # 9.11 打印图
  # ----------------------------------------------------------
  
  print(p)
  
  
  # ----------------------------------------------------------
  # 9.12 保存 PDF
  # ----------------------------------------------------------
  
  pdf_file <- file.path(
    fig_dir,
    output_filename
  )
  
  
  ggsave(
    
    filename = pdf_file,
    
    plot = p,
    
    device = cairo_pdf,
    
    width = 7.3,
    
    height = 7.1,
    
    units = "in"
  )
  
  
  cat("\n===== Statistical tests =====\n")
  
  cat(
    "Expression Mann-Whitney p = ",
    wt$p.value,
    "\n"
  )
  
  cat(
    "Positive Fisher OR = ",
    fisher_or,
    "\n"
  )
  
  cat(
    "Positive Fisher p = ",
    ft$p.value,
    "\n"
  )
  
  cat(
    "Mean non-senescent = ",
    mean_non,
    "\n"
  )
  
  cat(
    "Mean senescent = ",
    mean_sen,
    "\n"
  )
  
  cat(
    "Delta mean = ",
    delta_mean,
    "\n"
  )
  
  cat(
    "\nSaved PDF:\n",
    pdf_file,
    "\n"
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
# 10. 全髓系 CDKN1A
# ============================================================

res_myeloid_CDKN1A <- make_expression_violin(
  
  obj = myeloid15,
  
  gene = "CDKN1A",
  
  group_col =
    "MyeloidSen_state_intrinsic",
  
  group_levels = c(
    "non_senescent_myeloid",
    "senescent_myeloid"
  ),
  
  display_group_names = c(
    "non_senescent_myeloid",
    "senescent_myeloid"
  ),
  
  title_text =
    "CDKN1A expression",
  
  output_filename =
    "CDKN1A_expression_non_senescent_vs_senescent_myeloid.pdf"
)


# ============================================================
# 11. 全髓系 CDKN2A
# ============================================================

res_myeloid_CDKN2A <- make_expression_violin(
  
  obj = myeloid15,
  
  gene = "CDKN2A",
  
  group_col =
    "MyeloidSen_state_intrinsic",
  
  group_levels = c(
    "non_senescent_myeloid",
    "senescent_myeloid"
  ),
  
  display_group_names = c(
    "non_senescent_myeloid",
    "senescent_myeloid"
  ),
  
  title_text =
    "CDKN2A expression",
  
  output_filename =
    "CDKN2A_expression_non_senescent_vs_senescent_myeloid.pdf"
)


# ============================================================
# 12. 巨噬细胞 CDKN1A
# ============================================================

res_mac_CDKN1A <- make_expression_violin(
  
  obj = mac,
  
  gene = "CDKN1A",
  
  group_col =
    "MacSen_state_intrinsic",
  
  group_levels = c(
    "non_senescent_macrophage",
    "senescent_macrophage"
  ),
  
  display_group_names = c(
    "non_senescent_macrophage",
    "senescent_macrophage"
  ),
  
  title_text =
    "CDKN1A expression",
  
  output_filename =
    "CDKN1A_expression_non_senescent_vs_senescent_macrophage.pdf"
)


# ============================================================
# 13. 巨噬细胞 CDKN2A
# ============================================================

res_mac_CDKN2A <- make_expression_violin(
  
  obj = mac,
  
  gene = "CDKN2A",
  
  group_col =
    "MacSen_state_intrinsic",
  
  group_levels = c(
    "non_senescent_macrophage",
    "senescent_macrophage"
  ),
  
  display_group_names = c(
    "non_senescent_macrophage",
    "senescent_macrophage"
  ),
  
  title_text =
    "CDKN2A expression",
  
  output_filename =
    "CDKN2A_expression_non_senescent_vs_senescent_macrophage.pdf"
)


# ============================================================
# 14. 最终确认
# ============================================================

cat("\n\n")
cat("============================================\n")
cat("DONE\n")
cat("============================================\n")

cat(
  "All PDF figures were saved to:\n"
)

cat(
  fig_dir,
  "\n"
)


cat("\nFiles:\n")

cat(
  "1. CDKN1A_expression_non_senescent_vs_senescent_myeloid.pdf\n"
)

cat(
  "2. CDKN2A_expression_non_senescent_vs_senescent_myeloid.pdf\n"
)

cat(
  "3. CDKN1A_expression_non_senescent_vs_senescent_macrophage.pdf\n"
)

cat(
  "4. CDKN2A_expression_non_senescent_vs_senescent_macrophage.pdf\n"
)




