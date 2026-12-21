# ============================================================
# Load the finalized myeloid object used for downstream analyses.
# The submission version does not save a pre-existing session object here.
# ============================================================

rds_dir <- "/home/sjq/GSE174554 30v30/results/rds"
myeloid15 <- readRDS(
  file.path(rds_dir, "GSE174554_myeloid_new.rds")
)

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(AUCell)
  library(Matrix)
})

DefaultAssay(myeloid15) <- "RNA"

# ============================================================
# 1. 基础检查
# ============================================================

required_meta <- c(
  "myeloid_major_anno_new",
  "SenMayo_AUCell",
  "SenMayo_high",
  "sample_uid",
  "pair",
  "progression"
)

missing_meta <- setdiff(required_meta, colnames(myeloid15@meta.data))
if (length(missing_meta) > 0) {
  stop("Missing metadata columns: ", paste(missing_meta, collapse = ", "))
}

genes_interest <- c("FGF2", "FGF4")
genes_use <- intersect(genes_interest, rownames(myeloid15))

cat("\n===== Gene availability =====\n")
print(data.frame(
  gene = genes_interest,
  in_object = genes_interest %in% rownames(myeloid15)
))



# 1. 提取 Macrophage/TAM-like，并按内部 top20% 定义衰老
# ============================================================

mac <- subset(
  myeloid15,
  subset = myeloid_major_anno_new == "Macrophage/TAM-like"
)

DefaultAssay(mac) <- "RNA"

# 内部 top20% cutoff
mac_cutoff <- quantile(mac$SenMayo_AUCell, 0.80, na.rm = TRUE)

mac$Mac_intrinsic_SenMayo_high <- mac$SenMayo_AUCell >= mac_cutoff

mac$MacSen_state_intrinsic <- ifelse(
  mac$Mac_intrinsic_SenMayo_high,
  "Senescent TAM",
  "Non-senescent TAM"
)

mac$MacSen_state_intrinsic <- factor(
  mac$MacSen_state_intrinsic,
  levels = c("Non-senescent TAM", "Senescent TAM")
)

cat("\n===== Macrophage/TAM-like intrinsic senescence definition =====\n")
cat("Cutoff =", mac_cutoff, "\n")
print(table(mac$MacSen_state_intrinsic))

# ============================================================
# 2. 提取 FGF2 表达数据
# ============================================================

fgf2_df <- FetchData(
  mac,
  vars = c(
    "MacSen_state_intrinsic",
    "sample_uid",
    "pair",
    "progression",
    "FGF2"
  )
) %>%
  tibble::rownames_to_column("cell") %>%
  mutate(
    FGF2_pos = FGF2 > 0
  )

# ============================================================
# 3. 统计汇总
# ============================================================

fgf2_summary <- fgf2_df %>%
  group_by(MacSen_state_intrinsic) %>%
  summarise(
    n_cells = n(),
    mean_expr = mean(FGF2, na.rm = TRUE),
    median_expr = median(FGF2, na.rm = TRUE),
    pct_positive = mean(FGF2_pos, na.rm = TRUE) * 100,
    .groups = "drop"
  )

print(fgf2_summary)

# 表达量差异：Wilcoxon
x1 <- fgf2_df$FGF2[fgf2_df$MacSen_state_intrinsic == "Non-senescent TAM"]
x2 <- fgf2_df$FGF2[fgf2_df$MacSen_state_intrinsic == "Senescent TAM"]

wt <- wilcox.test(x2, x1, exact = FALSE)

# 阳性比例差异：Fisher
sen_pos <- sum(fgf2_df$MacSen_state_intrinsic == "Senescent TAM" & fgf2_df$FGF2_pos, na.rm = TRUE)
sen_neg <- sum(fgf2_df$MacSen_state_intrinsic == "Senescent TAM" & !fgf2_df$FGF2_pos, na.rm = TRUE)
non_pos <- sum(fgf2_df$MacSen_state_intrinsic == "Non-senescent TAM" & fgf2_df$FGF2_pos, na.rm = TRUE)
non_neg <- sum(fgf2_df$MacSen_state_intrinsic == "Non-senescent TAM" & !fgf2_df$FGF2_pos, na.rm = TRUE)

ft <- fisher.test(matrix(
  c(sen_pos, sen_neg,
    non_pos, non_neg),
  nrow = 2,
  byrow = TRUE
))

cat("\n===== Statistics =====\n")
cat("Wilcoxon p =", wt$p.value, "\n")
cat("Fisher p   =", ft$p.value, "\n")
cat("Fisher OR  =", as.numeric(ft$estimate), "\n")

# 保存统计表
stat_table <- fgf2_summary %>%
  mutate(
    Wilcoxon_p_expression = wt$p.value,
    Fisher_p_positive_fraction = ft$p.value,
    Fisher_OR_positive_fraction = as.numeric(ft$estimate)
  )

write.csv(
  stat_table,
  "/home/sjq/GSE174554 30v30/results/tables/FGF2_intrinsic_TAM_summary_stats.csv",
  row.names = FALSE
)

# ============================================================
# 4. 图上注释文本
# ============================================================

# p值标签
p_wt_label <- ifelse(
  wt$p.value < 0.001,
  "Wilcoxon p < 0.001",
  paste0("Wilcoxon p = ", signif(wt$p.value, 3))
)

p_ft_label <- ifelse(
  ft$p.value < 0.001,
  "Fisher p < 0.001",
  paste0("Fisher p = ", signif(ft$p.value, 3))
)

# 组内标签
anno_df <- fgf2_summary %>%
  mutate(
    label = paste0(
      "n = ", n_cells,
      "\nMean = ", sprintf("%.3f", mean_expr),
      "\nFGF2+ = ", sprintf("%.1f", pct_positive), "%"
    )
  )






library(ggplot2)
library(dplyr)

# ------------------------------------------------------------
# 1. 配色：更柔和、更高级
# ------------------------------------------------------------
group_cols <- c(
  "Non-senescent TAM" = "#D8CFC4",   # 温和灰米色
  "Senescent TAM"     = "#5FA8D3"    # 清爽蓝
)

# ------------------------------------------------------------
# 2. 只保留均值标签
# ------------------------------------------------------------
anno_mean <- fgf2_summary %>%
  mutate(
    mean_label = paste0("Mean = ", sprintf("%.3f", mean_expr))
  )

# ------------------------------------------------------------
# 3. p值标签
# ------------------------------------------------------------
p_label <- ifelse(
  wt$p.value < 0.001,
  "Wilcoxon p < 0.001",
  paste0("Wilcoxon p = ", signif(wt$p.value, 3))
)

# ------------------------------------------------------------
# 4. 关键：纵坐标不要被极端值拉太高
#    用 99.5% 分位数作为显示上限
# ------------------------------------------------------------
y_upper <- quantile(fgf2_df$FGF2, 0.995, na.rm = TRUE)

# 给文字留空间
y_mean  <- y_upper * 0.90
y_p     <- y_upper * 1.02

# ------------------------------------------------------------
# 5. 作图
# ------------------------------------------------------------
p_fgf2_pretty <- ggplot(
  fgf2_df,
  aes(x = MacSen_state_intrinsic, y = FGF2, fill = MacSen_state_intrinsic)
) +
  geom_violin(
    width = 0.78,
    trim = FALSE,
    color = "#3A3A3A",
    linewidth = 0.7,
    alpha = 0.95
  ) +
  geom_boxplot(
    width = 0.14,
    outlier.shape = NA,
    fill = "white",
    color = "#3A3A3A",
    linewidth = 0.45
  ) +
  stat_summary(
    fun = mean,
    geom = "point",
    shape = 21,
    size = 3.2,
    fill = "black",
    color = "black",
    stroke = 0.4
  ) +
  geom_text(
    data = anno_mean,
    aes(
      x = MacSen_state_intrinsic,
      y = y_mean,
      label = mean_label
    ),
    inherit.aes = FALSE,
    fontface = "bold",
    size = 4.8
  ) +
  annotate(
    "text",
    x = 1.5,
    y = y_p,
    label = p_label,
    fontface = "bold",
    size = 5.5
  ) +
  scale_fill_manual(values = group_cols) +
  coord_cartesian(ylim = c(0, y_upper * 1.08)) +
  labs(
    title = "FGF2 expression in Macrophage/TAM-like cells",
    subtitle = "Senescent TAMs were defined as the top 20% of SenMayo AUCell scores within Macrophage/TAM-like cells",
    x = NULL,
    y = "FGF2 expression (log-normalized)"
  ) +
  theme_classic(base_size = 15) +
  theme(
    legend.position = "none",
    plot.title = element_text(hjust = 0.5, face = "bold", size = 18),
    plot.subtitle = element_text(hjust = 0.5, size = 12, color = "#444444"),
    axis.text.x = element_text(face = "bold", size = 14, color = "black"),
    axis.text.y = element_text(size = 13, color = "black"),
    axis.title.y = element_text(face = "bold", size = 15),
    axis.line = element_line(linewidth = 0.9, color = "black"),
    axis.ticks = element_line(linewidth = 0.8, color = "black"),
    plot.margin = margin(12, 18, 10, 12)
  )

print(p_fgf2_pretty)

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(tibble)
})

DefaultAssay(myeloid15) <- "RNA"

# ============================================================
# 1. 基因检查
# ============================================================

genes_check <- c("AURKB", "TAL1")

gene_check_df <- data.frame(
  gene = genes_check,
  in_object = genes_check %in% rownames(myeloid15)
)

cat("\n===== Gene availability =====\n")
print(gene_check_df)

genes_use <- genes_check[genes_check %in% rownames(myeloid15)]

if (length(genes_use) == 0) {
  stop("AURKB 和 TAL1 都不在 myeloid15 对象中。")
}

# ============================================================
# 2. 如果 mac 对象不存在，则重新提取 Macrophage/TAM-like
# ============================================================

if (!exists("mac")) {
  mac <- subset(
    myeloid15,
    subset = myeloid_major_anno_new == "Macrophage/TAM-like"
  )
}

DefaultAssay(mac) <- "RNA"

# ============================================================
# 3. 如果还没有衰老/非衰老标签，则重新按 TAM 内部 top20% 定义
# ============================================================

if (!"MacSen_state_intrinsic" %in% colnames(mac@meta.data)) {
  
  mac_cutoff <- quantile(mac$SenMayo_AUCell, 0.80, na.rm = TRUE)
  
  mac$Mac_intrinsic_SenMayo_high <- mac$SenMayo_AUCell >= mac_cutoff
  
  mac$MacSen_state_intrinsic <- ifelse(
    mac$Mac_intrinsic_SenMayo_high,
    "Senescent TAM",
    "Non-senescent TAM"
  )
  
  mac$MacSen_state_intrinsic <- factor(
    mac$MacSen_state_intrinsic,
    levels = c("Non-senescent TAM", "Senescent TAM")
  )
}

cat("\n===== Group counts =====\n")
print(table(mac$MacSen_state_intrinsic))

# ============================================================
# 4. 提取表达数据
# ============================================================
library(tibble)
gene_df <- FetchData(
  mac,
  vars = c(
    "MacSen_state_intrinsic",
    "sample_uid",
    "pair",
    "progression",
    genes_use
  )
) %>%
  rownames_to_column("cell") %>%
  pivot_longer(
    cols = all_of(genes_use),
    names_to = "gene",
    values_to = "expression"
  ) %>%
  mutate(
    positive = expression > 0,
    MacSen_state_intrinsic = factor(
      MacSen_state_intrinsic,
      levels = c("Non-senescent TAM", "Senescent TAM")
    )
  )

# ============================================================
# 5. 每组描述性统计
# ============================================================

summary_table <- gene_df %>%
  group_by(gene, MacSen_state_intrinsic) %>%
  summarise(
    n_cells = n(),
    mean_expr = mean(expression, na.rm = TRUE),
    median_expr = median(expression, na.rm = TRUE),
    pct_positive = mean(positive, na.rm = TRUE) * 100,
    .groups = "drop"
  )

cat("\n===== Descriptive statistics =====\n")
print(summary_table)

# ============================================================
# 6. Wilcoxon 表达量检验 + Fisher 阳性比例检验
# ============================================================

stat_table <- do.call(rbind, lapply(genes_use, function(g) {
  
  df_g <- gene_df %>% filter(gene == g)
  
  expr_non <- df_g$expression[
    df_g$MacSen_state_intrinsic == "Non-senescent TAM"
  ]
  
  expr_sen <- df_g$expression[
    df_g$MacSen_state_intrinsic == "Senescent TAM"
  ]
  
  # Wilcoxon：表达量分布差异
  wt <- wilcox.test(expr_sen, expr_non, exact = FALSE)
  
  # Fisher：阳性比例差异
  sen_pos <- sum(expr_sen > 0, na.rm = TRUE)
  sen_neg <- sum(expr_sen <= 0, na.rm = TRUE)
  non_pos <- sum(expr_non > 0, na.rm = TRUE)
  non_neg <- sum(expr_non <= 0, na.rm = TRUE)
  
  ft <- fisher.test(matrix(
    c(sen_pos, sen_neg,
      non_pos, non_neg),
    nrow = 2,
    byrow = TRUE
  ))
  
  data.frame(
    gene = g,
    
    n_non_senescent = length(expr_non),
    n_senescent = length(expr_sen),
    
    mean_non_senescent = mean(expr_non, na.rm = TRUE),
    mean_senescent = mean(expr_sen, na.rm = TRUE),
    delta_mean_senescent_minus_non =
      mean(expr_sen, na.rm = TRUE) - mean(expr_non, na.rm = TRUE),
    
    median_non_senescent = median(expr_non, na.rm = TRUE),
    median_senescent = median(expr_sen, na.rm = TRUE),
    
    pct_positive_non_senescent = non_pos / length(expr_non) * 100,
    pct_positive_senescent = sen_pos / length(expr_sen) * 100,
    delta_pct_positive_senescent_minus_non =
      sen_pos / length(expr_sen) * 100 - non_pos / length(expr_non) * 100,
    
    wilcox_p_expression = wt$p.value,
    fisher_p_positive_fraction = ft$p.value,
    fisher_OR_positive_fraction = as.numeric(ft$estimate)
  )
}))

stat_table$wilcox_p_adj_BH <- p.adjust(
  stat_table$wilcox_p_expression,
  method = "BH"
)

stat_table$fisher_p_adj_BH <- p.adjust(
  stat_table$fisher_p_positive_fraction,
  method = "BH"
)

cat("\n===== AURKB / TAL1 statistics: Senescent TAM vs Non-senescent TAM =====\n")
print(stat_table, row.names = FALSE)









library(Seurat)
library(dplyr)
library(ggplot2)

DefaultAssay(mac) <- "RNA"

fgf2_df <- FetchData(mac, vars = c("MacSen_state_intrinsic", "FGF2")) %>%
  mutate(
    MacSen_state_intrinsic = factor(
      MacSen_state_intrinsic,
      levels = c("Non-senescent TAM", "Senescent TAM")
    )
  )

fgf2_sum <- fgf2_df %>%
  group_by(MacSen_state_intrinsic) %>%
  summarise(
    mean_expr = mean(FGF2, na.rm = TRUE),
    sem = sd(FGF2, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  )

wt <- wilcox.test(
  FGF2 ~ MacSen_state_intrinsic,
  data = fgf2_df,
  exact = FALSE
)

p_lab <- ifelse(
  wt$p.value < 0.001,
  "Wilcoxon p < 0.001",
  paste0("Wilcoxon p = ", signif(wt$p.value, 3))
)

y_max <- max(fgf2_sum$mean_expr + fgf2_sum$sem) * 2.2

p_fgf2 <- ggplot(fgf2_sum, aes(x = MacSen_state_intrinsic, y = mean_expr, fill = MacSen_state_intrinsic)) +
  geom_col(width = 0.55, color = "black") +
  geom_errorbar(aes(ymin = mean_expr, ymax = mean_expr + sem), width = 0.12) +
  geom_text(aes(y = mean_expr + y_max * 0.08, label = paste0("Mean = ", sprintf("%.3f", mean_expr))),
            fontface = "bold", size = 5) +
  annotate("segment", x = 1, xend = 2, y = y_max * 0.78, yend = y_max * 0.78) +
  annotate("segment", x = 1, xend = 1, y = y_max * 0.74, yend = y_max * 0.78) +
  annotate("segment", x = 2, xend = 2, y = y_max * 0.74, yend = y_max * 0.78) +
  annotate("text", x = 1.5, y = y_max * 0.86, label = p_lab, fontface = "bold", size = 5.5) +
  scale_fill_manual(values = c("Non-senescent TAM" = "#F3E6D2", "Senescent TAM" = "#5A9BCF")) +
  scale_y_continuous(limits = c(0, y_max), expand = expansion(mult = c(0, 0.02))) +
  labs(
    title = "FGF2 expression in Macrophage/TAM-like cells",
    x = NULL,
    y = "Mean FGF2 expression (log-normalized)"
  ) +
  theme_classic(base_size = 15) +
  theme(
    legend.position = "none",
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.text.x = element_text(face = "bold", color = "black"),
    axis.title.y = element_text(face = "bold")
  )

print(p_fgf2)










p_dot <- DotPlot(
  mac,
  features = c("AURKB", "TAL1"),
  group.by = "MacSen_state_intrinsic",
  dot.scale = 8
) +
  scale_color_gradient(low = "#FEE5D9", high = "#CB181D") +
  scale_size(
    range = c(4, 12),
    limits = c(0, 15),
    breaks = c(1, 5, 10, 15),
    name = "Percent Expressed"
  ) +
  labs(
    title = "AURKB and TAL1 in senescent vs non-senescent TAMs",
    x = NULL,
    y = NULL
  ) +
  theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.text.x = element_text(face = "bold", color = "black"),
    axis.text.y = element_text(face = "bold", color = "black")
  )

print(p_dot)




library(Seurat)
library(dplyr)
library(tidyr)

DefaultAssay(mac) <- "RNA"

genes_use <- c("AURKB", "TAL1")

# 提取表达数据
gene_df <- FetchData(
  mac,
  vars = c("MacSen_state_intrinsic", genes_use)
) %>%
  pivot_longer(
    cols = all_of(genes_use),
    names_to = "gene",
    values_to = "expression"
  ) %>%
  mutate(
    positive = expression > 0,
    MacSen_state_intrinsic = factor(
      MacSen_state_intrinsic,
      levels = c("Non-senescent TAM", "Senescent TAM")
    )
  )

# 统计检验
stat_table_AURKB_TAL1 <- do.call(rbind, lapply(genes_use, function(g) {
  
  df_g <- gene_df %>% filter(gene == g)
  
  expr_non <- df_g$expression[df_g$MacSen_state_intrinsic == "Non-senescent TAM"]
  expr_sen <- df_g$expression[df_g$MacSen_state_intrinsic == "Senescent TAM"]
  
  wt <- wilcox.test(expr_sen, expr_non, exact = FALSE)
  
  sen_pos <- sum(expr_sen > 0, na.rm = TRUE)
  sen_neg <- sum(expr_sen <= 0, na.rm = TRUE)
  non_pos <- sum(expr_non > 0, na.rm = TRUE)
  non_neg <- sum(expr_non <= 0, na.rm = TRUE)
  
  ft <- fisher.test(matrix(
    c(sen_pos, sen_neg, non_pos, non_neg),
    nrow = 2,
    byrow = TRUE
  ))
  
  data.frame(
    gene = g,
    n_non_senescent = length(expr_non),
    n_senescent = length(expr_sen),
    mean_non_senescent = mean(expr_non, na.rm = TRUE),
    mean_senescent = mean(expr_sen, na.rm = TRUE),
    delta_mean_senescent_minus_non =
      mean(expr_sen, na.rm = TRUE) - mean(expr_non, na.rm = TRUE),
    median_non_senescent = median(expr_non, na.rm = TRUE),
    median_senescent = median(expr_sen, na.rm = TRUE),
    pct_positive_non_senescent = non_pos / length(expr_non) * 100,
    pct_positive_senescent = sen_pos / length(expr_sen) * 100,
    delta_pct_positive_senescent_minus_non =
      sen_pos / length(expr_sen) * 100 - non_pos / length(expr_non) * 100,
    wilcox_p_expression = wt$p.value,
    fisher_p_positive_fraction = ft$p.value,
    fisher_OR_positive_fraction = as.numeric(ft$estimate)
  )
}))

# BH校正
stat_table_AURKB_TAL1$wilcox_p_adj_BH <- p.adjust(
  stat_table_AURKB_TAL1$wilcox_p_expression,
  method = "BH"
)

stat_table_AURKB_TAL1$fisher_p_adj_BH <- p.adjust(
  stat_table_AURKB_TAL1$fisher_p_positive_fraction,
  method = "BH"
)

# 导出完整统计文件
out_file <- "/home/sjq/GSE174554 30v30/results/tables/AURKB_TAL1_senescent_vs_nonsenescent_TAM_statistics.csv"

write.csv(
  stat_table_AURKB_TAL1,
  out_file,
  row.names = FALSE
)

cat("\n统计文件已导出到：\n")
cat(out_file, "\n")

# 打印适合截图的简洁表格
print_table <- stat_table_AURKB_TAL1 %>%
  transmute(
    Gene = gene,
    `Non-senescent mean` = sprintf("%.4f", mean_non_senescent),
    `Senescent mean` = sprintf("%.4f", mean_senescent),
    `Delta mean` = sprintf("%.4f", delta_mean_senescent_minus_non),
    `Non-senescent positive (%)` = sprintf("%.2f", pct_positive_non_senescent),
    `Senescent positive (%)` = sprintf("%.2f", pct_positive_senescent),
    `Delta positive (%)` = sprintf("%.2f", delta_pct_positive_senescent_minus_non),
    `Wilcoxon p` = format.pval(wilcox_p_expression, digits = 3, eps = 1e-300),
    `Wilcoxon BH` = format.pval(wilcox_p_adj_BH, digits = 3, eps = 1e-300),
    `Fisher p` = format.pval(fisher_p_positive_fraction, digits = 3, eps = 1e-300),
    `Fisher BH` = format.pval(fisher_p_adj_BH, digits = 3, eps = 1e-300)
  )
cat("\n===== AURKB / TAL1 statistics: Senescent TAM vs Non-senescent TAM =====\n")
print(print_table, row.names = FALSE)












#开始分析有丝分裂相关基因集
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)

final_pathways <- c(
  "HALLMARK_MITOTIC_SPINDLE",
  "HALLMARK_G2M_CHECKPOINT",
  "GOBP_CYTOKINESIS",
  "REACTOME_CELL_CYCLE_MITOTIC",
  "GOBP_CHROMOSOME_SEGREGATION",
  "GOBP_ATTACHMENT_OF_SPINDLE_MICROTUBULES_TO_KINETOCHORE",
  "REACTOME_MITOTIC_PROMETAPHASE",
  "GOBP_MITOTIC_SISTER_CHROMATID_SEGREGATION"
)

score_cols_final <- paste0(final_pathways, "_AUCell")

missing_scores <- setdiff(score_cols_final, colnames(mac@meta.data))
if (length(missing_scores) > 0) {
  stop("这些通路分数不存在：", paste(missing_scores, collapse = ", "))
}

pathway_labels <- c(
  "HALLMARK_MITOTIC_SPINDLE" = "Mitotic spindle",
  "HALLMARK_G2M_CHECKPOINT" = "G2/M checkpoint",
  "GOBP_CYTOKINESIS" = "Cytokinesis",
  "REACTOME_CELL_CYCLE_MITOTIC" = "Mitotic cell cycle",
  "GOBP_CHROMOSOME_SEGREGATION" = "Chromosome segregation",
  "GOBP_ATTACHMENT_OF_SPINDLE_MICROTUBULES_TO_KINETOCHORE" = "Spindle-kinetochore attachment",
  "REACTOME_MITOTIC_PROMETAPHASE" = "Mitotic prometaphase",
  "GOBP_MITOTIC_SISTER_CHROMATID_SEGREGATION" = "Sister chromatid segregation"
)

cor_table_final <- do.call(rbind, lapply(score_cols_final, function(s) {
  ct <- cor.test(
    mac$SenMayo_AUCell,
    mac@meta.data[[s]],
    method = "spearman",
    exact = FALSE
  )
  data.frame(
    pathway = gsub("_AUCell$", "", s),
    spearman_rho = as.numeric(ct$estimate),
    p_value = ct$p.value,
    n_cells = ncol(mac)
  )
}))

cor_table_final$p_adj_BH <- p.adjust(cor_table_final$p_value, method = "BH")

cor_table_final <- cor_table_final %>%
  mutate(pathway_label = pathway_labels[pathway]) %>%
  arrange(desc(spearman_rho))

print(cor_table_final, row.names = FALSE)

pathway_stat_final <- do.call(rbind, lapply(score_cols_final, function(s) {
  x_non <- mac@meta.data[[s]][mac$MacSen_state_intrinsic == "Non-senescent TAM"]
  x_sen <- mac@meta.data[[s]][mac$MacSen_state_intrinsic == "Senescent TAM"]
  wt <- wilcox.test(x_sen, x_non, exact = FALSE)
  
  data.frame(
    pathway = gsub("_AUCell$", "", s),
    mean_non_senescent = mean(x_non, na.rm = TRUE),
    mean_senescent = mean(x_sen, na.rm = TRUE),
    delta_mean_senescent_minus_non = mean(x_sen, na.rm = TRUE) - mean(x_non, na.rm = TRUE),
    wilcox_p = wt$p.value
  )
}))

pathway_stat_final$p_adj_BH <- p.adjust(pathway_stat_final$wilcox_p, method = "BH")

pathway_stat_final <- pathway_stat_final %>%
  mutate(pathway_label = pathway_labels[pathway]) %>%
  arrange(desc(delta_mean_senescent_minus_non))

print(pathway_stat_final, row.names = FALSE)




plot_df <- FetchData(
  mac,
  vars = c("SenMayo_AUCell", "MacSen_state_intrinsic", score_cols_final)
) %>%
  mutate(cell = rownames(.)) %>%
  pivot_longer(
    cols = all_of(score_cols_final),
    names_to = "score_col",
    values_to = "pathway_score"
  ) %>%
  mutate(
    pathway = gsub("_AUCell$", "", score_col),
    pathway_label = pathway_labels[pathway],
    pathway_label = factor(
      pathway_label,
      levels = rev(cor_table_final$pathway_label)
    )
  )

label_df <- cor_table_final %>%
  mutate(
    pathway_label = factor(
      pathway_label,
      levels = rev(cor_table_final$pathway_label)
    ),
    label = ifelse(
      p_adj_BH < 0.001,
      paste0("rho = ", sprintf("%.3f", spearman_rho), "\nBH p < 0.001"),
      paste0("rho = ", sprintf("%.3f", spearman_rho), "\nBH p = ", signif(p_adj_BH, 2))
    )
  )

p_scatter <- ggplot(
  plot_df,
  aes(x = SenMayo_AUCell, y = pathway_score)
) +
  geom_point(
    aes(color = MacSen_state_intrinsic),
    size = 0.25,
    alpha = 0.22
  ) +
  geom_smooth(
    method = "lm",
    se = FALSE,
    color = "black",
    linewidth = 0.45
  ) +
  geom_text(
    data = label_df,
    aes(x = -Inf, y = Inf, label = label),
    inherit.aes = FALSE,
    hjust = -0.05,
    vjust = 1.15,
    size = 3.4,
    fontface = "bold"
  ) +
  facet_wrap(~ pathway_label, scales = "free_y", ncol = 3) +
  scale_color_manual(
    values = c(
      "Non-senescent TAM" = "#F3E6D2",
      "Senescent TAM" = "#5A9BCF"
    )
  ) +
  labs(
    title = "Correlation between SenMayo score and mitosis-related pathway scores",
    x = "SenMayo AUCell score",
    y = "Pathway AUCell score",
    color = NULL
  ) +
  theme_classic(base_size = 13) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    strip.text = element_text(face = "bold", size = 11),
    axis.title = element_text(face = "bold"),
    legend.position = "top"
  )

print(p_scatter)






library(patchwork)
ordered_meta <- data.frame(
  cell = colnames(mac),
  SenMayo_AUCell = mac$SenMayo_AUCell,
  MacSen_state_intrinsic = mac$MacSen_state_intrinsic
) %>%
  arrange(SenMayo_AUCell) %>%
  mutate(cell_rank = row_number())

ordered_cells <- ordered_meta$cell

score_mat <- t(as.matrix(mac@meta.data[ordered_cells, score_cols_final, drop = FALSE]))
rownames(score_mat) <- pathway_labels[gsub("_AUCell$", "", rownames(score_mat))]
colnames(score_mat) <- seq_len(ncol(score_mat))

score_z <- t(scale(t(score_mat)))
score_z[is.na(score_z)] <- 0
score_z[score_z > 2] <- 2
score_z[score_z < -2] <- -2

heat_df <- as.data.frame(as.table(score_z))
colnames(heat_df) <- c("pathway", "cell_rank", "zscore")
heat_df$cell_rank <- as.integer(as.character(heat_df$cell_rank))

pathway_order <- cor_table_final$pathway_label

heat_df$pathway <- factor(
  heat_df$pathway,
  levels = rev(pathway_order)
)

cut_rank <- sum(ordered_meta$MacSen_state_intrinsic == "Non-senescent TAM")

p_top <- ggplot(
  ordered_meta,
  aes(x = cell_rank, y = 1, fill = MacSen_state_intrinsic)
) +
  geom_raster() +
  geom_vline(
    xintercept = cut_rank + 0.5,
    linetype = "dashed",
    color = "black",
    linewidth = 0.5
  ) +
  annotate(
    "text",
    x = cut_rank / 2,
    y = 1.35,
    label = "Bottom 80%\nNon-senescent TAM",
    fontface = "bold",
    size = 3.6
  ) +
  annotate(
    "text",
    x = cut_rank + (nrow(ordered_meta) - cut_rank) / 2,
    y = 1.35,
    label = "Top 20%\nSenescent TAM",
    fontface = "bold",
    size = 3.6
  ) +
  scale_fill_manual(
    values = c(
      "Non-senescent TAM" = "#F3E6D2",
      "Senescent TAM" = "#5A9BCF"
    )
  ) +
  coord_cartesian(ylim = c(0.8, 1.5), clip = "off") +
  theme_void() +
  theme(
    legend.position = "none",
    plot.margin = margin(18, 10, 0, 10)
  )

p_heat_single <- ggplot(
  heat_df,
  aes(x = cell_rank, y = pathway, fill = zscore)
) +
  geom_raster() +
  geom_vline(
    xintercept = cut_rank + 0.5,
    linetype = "dashed",
    color = "black",
    linewidth = 0.5
  ) +
  scale_fill_gradient2(
    low = "#4575B4",
    mid = "white",
    high = "#CB181D",
    midpoint = 0,
    limits = c(-2, 2),
    name = "Row-scaled\nAUCell score"
  ) +
  labs(
    title = "Single-cell ordered pathway heatmap",
    x = "Macrophage/TAM-like cells ordered by SenMayo AUCell score",
    y = NULL
  ) +
  theme_minimal(base_size = 13) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.text.y = element_text(face = "bold", color = "black"),
    axis.title.x = element_text(face = "bold"),
    panel.grid = element_blank(),
    legend.title = element_text(face = "bold"),
    plot.margin = margin(0, 10, 10, 10)
  )

p_single_heatmap <- p_top / p_heat_single + plot_layout(heights = c(0.45, 5))

print(p_single_heatmap)









library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)

n_bins <- 100

ordered_df <- mac@meta.data %>%
  as.data.frame() %>%
  mutate(cell = rownames(.)) %>%
  select(
    cell,
    SenMayo_AUCell,
    MacSen_state_intrinsic,
    all_of(score_cols_final)
  ) %>%
  arrange(SenMayo_AUCell) %>%
  mutate(
    cell_rank = row_number(),
    bin = pmin(n_bins, ceiling(cell_rank / n() * n_bins))
  )

bin_df <- ordered_df %>%
  group_by(bin) %>%
  summarise(
    n_cells = n(),
    SenMayo_mean = mean(SenMayo_AUCell, na.rm = TRUE),
    Senescent_fraction = mean(MacSen_state_intrinsic == "Senescent TAM", na.rm = TRUE),
    across(all_of(score_cols_final), ~ mean(.x, na.rm = TRUE)),
    .groups = "drop"
  )

heat_bin_df <- bin_df %>%
  pivot_longer(
    cols = all_of(score_cols_final),
    names_to = "score_col",
    values_to = "mean_score"
  ) %>%
  mutate(
    pathway = gsub("_AUCell$", "", score_col),
    pathway_label = pathway_labels[pathway]
  ) %>%
  group_by(pathway_label) %>%
  mutate(
    zscore = as.numeric(scale(mean_score)),
    zscore = pmax(pmin(zscore, 2), -2)
  ) %>%
  ungroup()

heat_bin_df$pathway_label <- factor(
  heat_bin_df$pathway_label,
  levels = rev(cor_table_final$pathway_label)
)

anno_bin_df <- bin_df %>%
  mutate(
    state = ifelse(
      bin <= 80,
      "Bottom 80%",
      "Top 20%"
    )
  )

low_col  <- "#2F5D7C"
mid_col  <- "#F7F3EA"
high_col <- "#A23E48"

p_top_bin <- ggplot(
  anno_bin_df,
  aes(x = bin, y = 1, fill = state)
) +
  geom_tile(width = 1, height = 0.55) +
  geom_vline(
    xintercept = 80.5,
    linetype = "dashed",
    color = "black",
    linewidth = 0.6
  ) +
  annotate(
    "text",
    x = 40,
    y = 1.42,
    label = "Bottom 80%",
    fontface = "bold",
    size = 4.8
  ) +
  annotate(
    "text",
    x = 90,
    y = 1.42,
    label = "Top 20%",
    fontface = "bold",
    size = 4.8
  ) +
  scale_fill_manual(
    values = c(
      "Bottom 80%" = "#EFE1C8",
      "Top 20%" = "#6AAED6"
    )
  ) +
  coord_cartesian(ylim = c(0.75, 1.6), clip = "off") +
  theme_void() +
  theme(
    legend.position = "none",
    plot.margin = margin(12, 15, 0, 15)
  )

p_heat_bin <- ggplot(
  heat_bin_df,
  aes(x = bin, y = pathway_label, fill = zscore)
) +
  geom_tile(width = 1, height = 0.92) +
  geom_vline(
    xintercept = 80.5,
    linetype = "dashed",
    color = "black",
    linewidth = 0.6
  ) +
  scale_fill_gradient2(
    low = low_col,
    mid = mid_col,
    high = high_col,
    midpoint = 0,
    limits = c(-2, 2),
    name = "Row-scaled\nmean score"
  ) +
  labs(
    title = "Mitosis-related pathway activities ordered by SenMayo score",
    x = "Macrophage/TAM-like cells ordered by SenMayo AUCell score and grouped into 100 bins",
    y = NULL
  ) +
  theme_minimal(base_size = 13) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 12),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.text.y = element_text(face = "bold", color = "black", size = 10),
    axis.title.x = element_text(face = "bold", size = 11),
    panel.grid = element_blank(),
    legend.title = element_text(face = "bold"),
    legend.text = element_text(color = "black"),
    plot.margin = margin(0, 15, 10, 15)
  )

p_bin_heatmap <- p_top_bin / p_heat_bin + plot_layout(heights = c(0.42, 5))

print(p_bin_heatmap)



library(dplyr)

out_dir <- "/home/sjq/GSE174554 30v30/results/tables"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cor_export <- cor_table_final %>%
  select(
    pathway,
    pathway_label,
    spearman_rho,
    p_value,
    p_adj_BH,
    n_cells
  ) %>%
  arrange(desc(spearman_rho))

stat_export <- pathway_stat_final %>%
  select(
    pathway,
    pathway_label,
    mean_non_senescent,
    mean_senescent,
    delta_mean_senescent_minus_non,
    wilcox_p,
    p_adj_BH
  ) %>%
  arrange(desc(delta_mean_senescent_minus_non))

summary_export <- stat_export %>%
  left_join(
    cor_export %>%
      select(
        pathway,
        spearman_rho,
        cor_p_value = p_value,
        cor_p_adj_BH = p_adj_BH,
        n_cells
      ),
    by = "pathway"
  ) %>%
  arrange(desc(spearman_rho))

write.csv(
  cor_export,
  file.path(out_dir, "mitosis_correlation_with_SenMayo.csv"),
  row.names = FALSE
)

write.csv(
  stat_export,
  file.path(out_dir, "mitosis_senescent_vs_nonsenescent_TAM.csv"),
  row.names = FALSE
)

write.csv(
  summary_export,
  file.path(out_dir, "mitosis_final_summary_correlation_and_group_comparison.csv"),
  row.names = FALSE
)









