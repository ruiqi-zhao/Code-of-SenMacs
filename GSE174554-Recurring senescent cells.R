# ============================================================
# Figure 6-8: Myeloid Primary vs Recurrent
# 只画图 + 打印统计结果，不导出统计文件
# ============================================================

library(dplyr)
library(tidyr)
library(ggplot2)

while (grDevices::dev.cur() > 1) grDevices::dev.off()

# ------------------------------------------------------------
# 0. 提取 Myeloid 细胞
# ------------------------------------------------------------

myeloid_df <- cell_sen_df %>%
  filter(
    celltype_final == "Myeloid",
    progression %in% c("Primary", "Recurrent")
  ) %>%
  mutate(
    progression = factor(progression, levels = c("Primary", "Recurrent")),
    CDKN1A_pos = CDKN1A > 0,
    CDKN2A_pos = CDKN2A > 0,
    SenMayo_label = ifelse(SenMayo_high, "Senescent", "Non-senescent"),
    SenMayo_label = factor(SenMayo_label, levels = c("Non-senescent", "Senescent"))
  )

cat("\n===== Myeloid cell counts =====\n")
print(table(myeloid_df$progression))

group_cols <- c(
  "Primary" = "#9AC7E2",
  "Recurrent" = "#F4A582"
)

sen_cols <- c(
  "Non-senescent" = "#F3E6D2",
  "Senescent" = "#5A9BCF"
)

# ============================================================
# 1. Figure 6: Myeloid CDKN1A / CDKN2A dot plot
# 点大小 = 阳性细胞比例
# 颜色 = 平均表达量
# 配色与前面 p_fig1 保持一致
# ============================================================

fig6_prefix <- "Fig6_Myeloid_Primary_Recurrent_CDKN1A_CDKN2A_dotplot"

fig6_df <- myeloid_df %>%
  select(progression, CDKN1A, CDKN2A) %>%
  pivot_longer(
    cols = c(CDKN1A, CDKN2A),
    names_to = "gene",
    values_to = "expression"
  ) %>%
  mutate(
    gene = factor(gene, levels = c("CDKN2A", "CDKN1A")),
    progression = factor(progression, levels = c("Primary", "Recurrent"))
  )

fig6_summary <- fig6_df %>%
  group_by(gene, progression) %>%
  summarise(
    n_cells = n(),
    avg_exp = mean(expression, na.rm = TRUE),
    median_exp = median(expression, na.rm = TRUE),
    pct_exp = mean(expression > 0, na.rm = TRUE) * 100,
    avg_exp_positive = ifelse(
      sum(expression > 0, na.rm = TRUE) > 0,
      mean(expression[expression > 0], na.rm = TRUE),
      NA_real_
    ),
    .groups = "drop"
  )

fig6_cont_stats <- do.call(rbind, lapply(c("CDKN1A", "CDKN2A"), function(g) {
  x <- fig6_df %>% filter(gene == g)
  pdat <- x$expression[x$progression == "Primary"]
  rdat <- x$expression[x$progression == "Recurrent"]
  wt <- wilcox.test(rdat, pdat, exact = FALSE)
  
  data.frame(
    gene = g,
    test = "Wilcoxon expression: Recurrent vs Primary",
    n_primary = length(pdat),
    n_recurrent = length(rdat),
    mean_primary = mean(pdat, na.rm = TRUE),
    mean_recurrent = mean(rdat, na.rm = TRUE),
    median_primary = median(pdat, na.rm = TRUE),
    median_recurrent = median(rdat, na.rm = TRUE),
    delta_mean_recurrent_minus_primary =
      mean(rdat, na.rm = TRUE) - mean(pdat, na.rm = TRUE),
    p_value = wt$p.value
  )
}))

fig6_cont_stats$p_adj_BH <- p.adjust(fig6_cont_stats$p_value, method = "BH")

fig6_pos_stats <- do.call(rbind, lapply(c("CDKN1A", "CDKN2A"), function(g) {
  pos_col <- paste0(g, "_pos")
  
  rp <- sum(myeloid_df$progression == "Recurrent" & myeloid_df[[pos_col]], na.rm = TRUE)
  rn <- sum(myeloid_df$progression == "Recurrent" & !myeloid_df[[pos_col]], na.rm = TRUE)
  pp <- sum(myeloid_df$progression == "Primary" & myeloid_df[[pos_col]], na.rm = TRUE)
  pn <- sum(myeloid_df$progression == "Primary" & !myeloid_df[[pos_col]], na.rm = TRUE)
  
  ft <- fisher.test(matrix(c(rp, rn, pp, pn), nrow = 2, byrow = TRUE))
  
  data.frame(
    gene = g,
    test = "Fisher positive fraction: Recurrent vs Primary",
    recurrent_positive = rp,
    recurrent_total = rp + rn,
    primary_positive = pp,
    primary_total = pp + pn,
    pct_recurrent = rp / (rp + rn) * 100,
    pct_primary = pp / (pp + pn) * 100,
    delta_pct_recurrent_minus_primary =
      rp / (rp + rn) * 100 - pp / (pp + pn) * 100,
    odds_ratio_recurrent_vs_primary = as.numeric(ft$estimate),
    p_value = ft$p.value
  )
}))

fig6_pos_stats$p_adj_BH <- p.adjust(fig6_pos_stats$p_value, method = "BH")

cat("\n===== Figure 6 summary =====\n")
print(fig6_summary)

cat("\n===== Figure 6 expression Wilcoxon =====\n")
print(fig6_cont_stats, row.names = FALSE)

cat("\n===== Figure 6 positive fraction Fisher test =====\n")
print(fig6_pos_stats, row.names = FALSE)

p_fig6 <- ggplot(
  fig6_summary,
  aes(x = progression, y = gene)
) +
  geom_point(
    aes(size = pct_exp, color = avg_exp),
    alpha = 0.95
  ) +
  scale_color_gradientn(
    colors = c("#F2F2F2", "#F4A582", "#B2182B"),
    name = "Average\nexpression"
  ) +
  scale_size(
    range = c(4, 15),
    name = "% positive"
  ) +
  theme_classic(base_size = 14) +
  theme(
    axis.title = element_blank(),
    axis.text.x = element_text(face = "bold", color = "black", size = 13),
    axis.text.y = element_text(face = "bold", color = "black", size = 15),
    axis.line = element_line(color = "black", linewidth = 0.4),
    axis.ticks = element_line(color = "black", linewidth = 0.35),
    legend.title = element_text(face = "bold"),
    plot.title = element_text(hjust = 0.5, face = "bold", size = 20),
    plot.subtitle = element_text(hjust = 0.5, size = 12)
  ) +
  labs(
    title = "CDKN1A and CDKN2A expression in Myeloid cells",
    subtitle = "Dot size = % positive cells; color = average expression"
  )

p_fig6














# ============================================================
# Figure 7 revised: SenMayo violin + jitter
# 风格参考你发来的 SASP 图
# ============================================================

# 统计
pdat <- myeloid_df$SenMayo_AUCell[myeloid_df$progression == "Primary"]
rdat <- myeloid_df$SenMayo_AUCell[myeloid_df$progression == "Recurrent"]

fig7_wilcox <- wilcox.test(rdat, pdat, exact = FALSE)

fig7_stats <- data.frame(
  metric = "SenMayo_AUCell",
  test = "Wilcoxon: Recurrent vs Primary",
  n_primary = length(pdat),
  n_recurrent = length(rdat),
  mean_primary = mean(pdat, na.rm = TRUE),
  mean_recurrent = mean(rdat, na.rm = TRUE),
  median_primary = median(pdat, na.rm = TRUE),
  median_recurrent = median(rdat, na.rm = TRUE),
  delta_mean_recurrent_minus_primary =
    mean(rdat, na.rm = TRUE) - mean(pdat, na.rm = TRUE),
  p_value = fig7_wilcox$p.value
)

cat("\n===== Figure 7 SenMayo AUCell Wilcoxon =====\n")
print(fig7_stats, row.names = FALSE)

# 配色：更接近你想要的这种柔和风格
group_fill <- c(
  "Primary"   = "#C9C7E2",   # 淡紫灰
  "Recurrent" = "#B8DDDD"    # 淡青蓝
)

group_point <- c(
  "Primary"   = "#B8B6D6",
  "Recurrent" = "#A8D4D4"
)

p_fig7 <- ggplot(
  myeloid_df,
  aes(x = progression, y = SenMayo_AUCell, fill = progression)
) +
  geom_violin(
    width = 0.8,
    trim = FALSE,
    scale = "width",
    color = "#333333",
    linewidth = 0.9,
    alpha = 0.9
  ) +
  geom_jitter(
    aes(color = progression),
    width = 0.18,
    size = 0.8,
    alpha = 0.25,
    show.legend = FALSE
  ) +
  scale_fill_manual(values = group_fill) +
  scale_color_manual(values = group_point) +
  theme_classic(base_size = 16) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 24),
    axis.title.x = element_text(face = "bold", size = 18),
    axis.title.y = element_text(face = "bold", size = 18),
    axis.text.x = element_text(angle = 45, hjust = 1, color = "black", size = 13),
    axis.text.y = element_text(color = "black", size = 13),
    axis.line = element_line(color = "black", linewidth = 1.1),
    axis.ticks = element_line(color = "black", linewidth = 0.9),
    legend.position = "none"
  ) +
  labs(
    title = "SenMayo activity in Myeloid cells",
    subtitle = paste0("Wilcoxon p = ", signif(fig7_wilcox$p.value, 3)),
    x = "Group",
    y = "SenMayo AUCell score"
  )

p_fig7











# ============================================================
# Figure 8: SenMayo-high fraction in Myeloid cells
# 只画总体占比，不加 error bar，不标具体百分比
# ============================================================

rp <- sum(myeloid_df$progression == "Recurrent" & myeloid_df$SenMayo_high, na.rm = TRUE)
rn <- sum(myeloid_df$progression == "Recurrent" & !myeloid_df$SenMayo_high, na.rm = TRUE)
pp <- sum(myeloid_df$progression == "Primary" & myeloid_df$SenMayo_high, na.rm = TRUE)
pn <- sum(myeloid_df$progression == "Primary" & !myeloid_df$SenMayo_high, na.rm = TRUE)

fig8_fisher <- fisher.test(
  matrix(c(rp, rn, pp, pn), nrow = 2, byrow = TRUE)
)

fig8_df <- data.frame(
  progression = factor(c("Primary", "Recurrent"),
                       levels = c("Primary", "Recurrent")),
  pct_high = c(
    pp / (pp + pn) * 100,
    rp / (rp + rn) * 100
  )
)

cat("\n===== Figure 8 Fisher test =====\n")
print(data.frame(
  primary_high = pp,
  primary_total = pp + pn,
  recurrent_high = rp,
  recurrent_total = rp + rn,
  pct_primary = pp / (pp + pn) * 100,
  pct_recurrent = rp / (rp + rn) * 100,
  delta_pct = rp / (rp + rn) * 100 - pp / (pp + pn) * 100,
  p_value = fig8_fisher$p.value
), row.names = FALSE)

group_cols <- c(
  "Primary"   = "#C9C7E2",
  "Recurrent" = "#B8DDDD"
)

p_fig8 <- ggplot(
  fig8_df,
  aes(x = progression, y = pct_high, fill = progression)
) +
  geom_col(
    width = 0.55,
    color = NA,
    alpha = 0.95
  ) +
  scale_fill_manual(values = group_cols) +
  coord_cartesian(ylim = c(55, 65)) +
  scale_y_continuous(
    breaks = seq(55, 65, 5),
    labels = function(x) paste0(x, "%")
  ) +
  theme_classic(base_size = 16) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 20),
    plot.subtitle = element_text(hjust = 0.5, size = 12),
    axis.title.x = element_blank(),
    axis.title.y = element_text(face = "bold", size = 18),
    axis.text.x = element_text(face = "bold", color = "black", size = 14),
    axis.text.y = element_text(color = "black", size = 13),
    axis.line = element_line(color = "black", linewidth = 1.1),
    axis.ticks = element_line(color = "black", linewidth = 0.9),
    legend.position = "none"
  ) +
  labs(
    title = "SenMayo-high fraction in Myeloid cells",
    subtitle = paste0("Fisher p = ", signif(fig8_fisher$p.value, 3)),
    y = "SenMayo-high cells (%)"
  )

p_fig8






# ============================================================
# Export statistics for Figure 6-8
# Cell-pool analysis only
# NO pair-level analysis
# NO sample-level analysis
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
})

# ------------------------------------------------------------
# 0. 输出目录
# ------------------------------------------------------------

if (!exists("stats_dir")) {
  stats_dir <- file.path(table_dir, "senescence_celltype_stats")
}

fig68_stats_dir <- file.path(
  stats_dir,
  "Fig6_Fig8_Myeloid_cell_pool_stats"
)

dir.create(fig68_stats_dir, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------
# 1. 提取 Myeloid 细胞池
# ------------------------------------------------------------

myeloid_df <- cell_sen_df %>%
  filter(
    celltype_final == "Myeloid",
    progression %in% c("Primary", "Recurrent")
  ) %>%
  mutate(
    progression = factor(progression, levels = c("Primary", "Recurrent")),
    CDKN1A_pos = CDKN1A > 0,
    CDKN2A_pos = CDKN2A > 0,
    SenMayo_high = as.logical(SenMayo_high),
    SenMayo_label = ifelse(SenMayo_high, "Senescent", "Non-senescent"),
    SenMayo_label = factor(
      SenMayo_label,
      levels = c("Non-senescent", "Senescent")
    )
  )

# Myeloid 细胞数
myeloid_cell_counts <- myeloid_df %>%
  count(progression, name = "n_cells")

write.csv(
  myeloid_cell_counts,
  file.path(fig68_stats_dir, "Myeloid_cell_counts.csv"),
  row.names = FALSE
)

cat("\n===== Myeloid cell counts =====\n")
print(myeloid_cell_counts)

# ============================================================
# Figure 6 statistics
# CDKN1A / CDKN2A dot plot
# 点大小 = 阳性比例
# 颜色 = 平均表达
# ============================================================

fig6_df <- myeloid_df %>%
  select(progression, CDKN1A, CDKN2A) %>%
  pivot_longer(
    cols = c(CDKN1A, CDKN2A),
    names_to = "gene",
    values_to = "expression"
  ) %>%
  mutate(
    gene = factor(gene, levels = c("CDKN2A", "CDKN1A")),
    progression = factor(progression, levels = c("Primary", "Recurrent")),
    positive = expression > 0
  )

# Dot plot 对应 summary
fig6_summary <- fig6_df %>%
  group_by(gene, progression) %>%
  summarise(
    n_cells = n(),
    n_positive = sum(positive, na.rm = TRUE),
    n_negative = sum(!positive, na.rm = TRUE),
    pct_positive = mean(positive, na.rm = TRUE) * 100,
    mean_expression = mean(expression, na.rm = TRUE),
    median_expression = median(expression, na.rm = TRUE),
    q25_expression = quantile(expression, 0.25, na.rm = TRUE),
    q75_expression = quantile(expression, 0.75, na.rm = TRUE),
    mean_positive_expression = ifelse(
      sum(positive, na.rm = TRUE) > 0,
      mean(expression[positive], na.rm = TRUE),
      NA_real_
    ),
    median_positive_expression = ifelse(
      sum(positive, na.rm = TRUE) > 0,
      median(expression[positive], na.rm = TRUE),
      NA_real_
    ),
    .groups = "drop"
  )

write.csv(
  fig6_summary,
  file.path(fig68_stats_dir, "Fig6_CDKN1A_CDKN2A_dotplot_summary.csv"),
  row.names = FALSE
)

# CDKN1A / CDKN2A 表达量：Wilcoxon
fig6_expression_wilcox <- do.call(rbind, lapply(c("CDKN1A", "CDKN2A"), function(g) {
  
  x <- fig6_df %>% filter(gene == g)
  
  pdat <- x$expression[x$progression == "Primary"]
  rdat <- x$expression[x$progression == "Recurrent"]
  
  wt <- wilcox.test(rdat, pdat, exact = FALSE)
  
  data.frame(
    gene = g,
    test = "Wilcoxon rank-sum test",
    comparison = "Recurrent vs Primary",
    n_primary = length(pdat),
    n_recurrent = length(rdat),
    mean_primary = mean(pdat, na.rm = TRUE),
    mean_recurrent = mean(rdat, na.rm = TRUE),
    median_primary = median(pdat, na.rm = TRUE),
    median_recurrent = median(rdat, na.rm = TRUE),
    delta_mean_recurrent_minus_primary =
      mean(rdat, na.rm = TRUE) - mean(pdat, na.rm = TRUE),
    delta_median_recurrent_minus_primary =
      median(rdat, na.rm = TRUE) - median(pdat, na.rm = TRUE),
    p_value = wt$p.value
  )
}))

fig6_expression_wilcox$p_adj_BH <- p.adjust(
  fig6_expression_wilcox$p_value,
  method = "BH"
)

write.csv(
  fig6_expression_wilcox,
  file.path(fig68_stats_dir, "Fig6_CDKN1A_CDKN2A_expression_wilcox.csv"),
  row.names = FALSE
)

# CDKN1A+ / CDKN2A+ 阳性比例：Fisher exact test
fig6_positive_fisher <- do.call(rbind, lapply(c("CDKN1A", "CDKN2A"), function(g) {
  
  pos_col <- paste0(g, "_pos")
  
  recurrent_positive <- sum(
    myeloid_df$progression == "Recurrent" & myeloid_df[[pos_col]],
    na.rm = TRUE
  )
  recurrent_negative <- sum(
    myeloid_df$progression == "Recurrent" & !myeloid_df[[pos_col]],
    na.rm = TRUE
  )
  primary_positive <- sum(
    myeloid_df$progression == "Primary" & myeloid_df[[pos_col]],
    na.rm = TRUE
  )
  primary_negative <- sum(
    myeloid_df$progression == "Primary" & !myeloid_df[[pos_col]],
    na.rm = TRUE
  )
  
  mat <- matrix(
    c(
      recurrent_positive, recurrent_negative,
      primary_positive, primary_negative
    ),
    nrow = 2,
    byrow = TRUE
  )
  
  rownames(mat) <- c("Recurrent", "Primary")
  colnames(mat) <- c("Positive", "Negative")
  
  ft <- fisher.test(mat)
  
  data.frame(
    gene = g,
    test = "Fisher exact test",
    comparison = "Recurrent vs Primary",
    recurrent_positive = recurrent_positive,
    recurrent_negative = recurrent_negative,
    recurrent_total = recurrent_positive + recurrent_negative,
    primary_positive = primary_positive,
    primary_negative = primary_negative,
    primary_total = primary_positive + primary_negative,
    pct_recurrent_positive =
      recurrent_positive / (recurrent_positive + recurrent_negative) * 100,
    pct_primary_positive =
      primary_positive / (primary_positive + primary_negative) * 100,
    delta_pct_recurrent_minus_primary =
      recurrent_positive / (recurrent_positive + recurrent_negative) * 100 -
      primary_positive / (primary_positive + primary_negative) * 100,
    odds_ratio_recurrent_vs_primary = as.numeric(ft$estimate),
    p_value = ft$p.value
  )
}))

fig6_positive_fisher$p_adj_BH <- p.adjust(
  fig6_positive_fisher$p_value,
  method = "BH"
)

write.csv(
  fig6_positive_fisher,
  file.path(fig68_stats_dir, "Fig6_CDKN1A_CDKN2A_positive_fraction_fisher.csv"),
  row.names = FALSE
)

cat("\n===== Figure 6 summary =====\n")
print(fig6_summary)

cat("\n===== Figure 6 expression Wilcoxon =====\n")
print(fig6_expression_wilcox, row.names = FALSE)

cat("\n===== Figure 6 positive fraction Fisher =====\n")
print(fig6_positive_fisher, row.names = FALSE)

# ============================================================
# Figure 7 statistics
# SenMayo AUCell violin
# ============================================================

pdat <- myeloid_df$SenMayo_AUCell[myeloid_df$progression == "Primary"]
rdat <- myeloid_df$SenMayo_AUCell[myeloid_df$progression == "Recurrent"]

fig7_wilcox <- wilcox.test(rdat, pdat, exact = FALSE)

fig7_summary <- myeloid_df %>%
  group_by(progression) %>%
  summarise(
    n_cells = n(),
    mean_SenMayo_AUCell = mean(SenMayo_AUCell, na.rm = TRUE),
    median_SenMayo_AUCell = median(SenMayo_AUCell, na.rm = TRUE),
    q25_SenMayo_AUCell = quantile(SenMayo_AUCell, 0.25, na.rm = TRUE),
    q75_SenMayo_AUCell = quantile(SenMayo_AUCell, 0.75, na.rm = TRUE),
    min_SenMayo_AUCell = min(SenMayo_AUCell, na.rm = TRUE),
    max_SenMayo_AUCell = max(SenMayo_AUCell, na.rm = TRUE),
    .groups = "drop"
  )

fig7_stats <- data.frame(
  metric = "SenMayo_AUCell",
  test = "Wilcoxon rank-sum test",
  comparison = "Recurrent vs Primary",
  n_primary = length(pdat),
  n_recurrent = length(rdat),
  mean_primary = mean(pdat, na.rm = TRUE),
  mean_recurrent = mean(rdat, na.rm = TRUE),
  median_primary = median(pdat, na.rm = TRUE),
  median_recurrent = median(rdat, na.rm = TRUE),
  delta_mean_recurrent_minus_primary =
    mean(rdat, na.rm = TRUE) - mean(pdat, na.rm = TRUE),
  delta_median_recurrent_minus_primary =
    median(rdat, na.rm = TRUE) - median(pdat, na.rm = TRUE),
  p_value = fig7_wilcox$p.value
)

write.csv(
  fig7_summary,
  file.path(fig68_stats_dir, "Fig7_SenMayo_AUCell_summary.csv"),
  row.names = FALSE
)

write.csv(
  fig7_stats,
  file.path(fig68_stats_dir, "Fig7_SenMayo_AUCell_wilcox.csv"),
  row.names = FALSE
)

cat("\n===== Figure 7 SenMayo AUCell summary =====\n")
print(fig7_summary)

cat("\n===== Figure 7 SenMayo AUCell Wilcoxon =====\n")
print(fig7_stats, row.names = FALSE)

# ============================================================
# Figure 8 statistics
# SenMayo-high fraction
# ============================================================

recurrent_high <- sum(
  myeloid_df$progression == "Recurrent" & myeloid_df$SenMayo_high,
  na.rm = TRUE
)
recurrent_non_high <- sum(
  myeloid_df$progression == "Recurrent" & !myeloid_df$SenMayo_high,
  na.rm = TRUE
)
primary_high <- sum(
  myeloid_df$progression == "Primary" & myeloid_df$SenMayo_high,
  na.rm = TRUE
)
primary_non_high <- sum(
  myeloid_df$progression == "Primary" & !myeloid_df$SenMayo_high,
  na.rm = TRUE
)

fig8_mat <- matrix(
  c(
    recurrent_high, recurrent_non_high,
    primary_high, primary_non_high
  ),
  nrow = 2,
  byrow = TRUE
)

rownames(fig8_mat) <- c("Recurrent", "Primary")
colnames(fig8_mat) <- c("SenMayo_high", "Non_SenMayo_high")

fig8_fisher <- fisher.test(fig8_mat)

fig8_summary <- data.frame(
  progression = c("Primary", "Recurrent"),
  n_SenMayo_high = c(primary_high, recurrent_high),
  n_non_SenMayo_high = c(primary_non_high, recurrent_non_high),
  n_total = c(
    primary_high + primary_non_high,
    recurrent_high + recurrent_non_high
  ),
  pct_SenMayo_high = c(
    primary_high / (primary_high + primary_non_high) * 100,
    recurrent_high / (recurrent_high + recurrent_non_high) * 100
  )
)

fig8_stats <- data.frame(
  metric = "SenMayo-high fraction",
  test = "Fisher exact test",
  comparison = "Recurrent vs Primary",
  primary_high = primary_high,
  primary_non_high = primary_non_high,
  primary_total = primary_high + primary_non_high,
  recurrent_high = recurrent_high,
  recurrent_non_high = recurrent_non_high,
  recurrent_total = recurrent_high + recurrent_non_high,
  pct_primary_high =
    primary_high / (primary_high + primary_non_high) * 100,
  pct_recurrent_high =
    recurrent_high / (recurrent_high + recurrent_non_high) * 100,
  delta_pct_recurrent_minus_primary =
    recurrent_high / (recurrent_high + recurrent_non_high) * 100 -
    primary_high / (primary_high + primary_non_high) * 100,
  odds_ratio_recurrent_vs_primary = as.numeric(fig8_fisher$estimate),
  p_value = fig8_fisher$p.value
)

fig8_contingency_table <- as.data.frame.matrix(fig8_mat)
fig8_contingency_table$progression <- rownames(fig8_contingency_table)
fig8_contingency_table <- fig8_contingency_table %>%
  select(progression, SenMayo_high, Non_SenMayo_high)

write.csv(
  fig8_summary,
  file.path(fig68_stats_dir, "Fig8_SenMayo_high_fraction_summary.csv"),
  row.names = FALSE
)

write.csv(
  fig8_stats,
  file.path(fig68_stats_dir, "Fig8_SenMayo_high_fraction_fisher.csv"),
  row.names = FALSE
)

write.csv(
  fig8_contingency_table,
  file.path(fig68_stats_dir, "Fig8_SenMayo_high_contingency_table.csv"),
  row.names = FALSE
)

cat("\n===== Figure 8 SenMayo-high fraction summary =====\n")
print(fig8_summary)

cat("\n===== Figure 8 Fisher test =====\n")
print(fig8_stats, row.names = FALSE)

# ============================================================
# Combined test summary
# 只汇总 Figure 6-8 的 cell-pool 统计
# ============================================================

combined_test_summary <- bind_rows(
  fig6_expression_wilcox %>%
    transmute(
      figure = "Figure 6",
      metric = paste0(gene, " expression"),
      test = test,
      comparison = comparison,
      effect = delta_mean_recurrent_minus_primary,
      effect_name = "delta_mean_recurrent_minus_primary",
      p_value = p_value,
      p_adj_BH = p_adj_BH
    ),
  fig6_positive_fisher %>%
    transmute(
      figure = "Figure 6",
      metric = paste0(gene, " positive fraction"),
      test = test,
      comparison = comparison,
      effect = delta_pct_recurrent_minus_primary,
      effect_name = "delta_pct_recurrent_minus_primary",
      p_value = p_value,
      p_adj_BH = p_adj_BH
    ),
  fig7_stats %>%
    transmute(
      figure = "Figure 7",
      metric = metric,
      test = test,
      comparison = comparison,
      effect = delta_mean_recurrent_minus_primary,
      effect_name = "delta_mean_recurrent_minus_primary",
      p_value = p_value,
      p_adj_BH = NA_real_
    ),
  fig8_stats %>%
    transmute(
      figure = "Figure 8",
      metric = metric,
      test = test,
      comparison = comparison,
      effect = delta_pct_recurrent_minus_primary,
      effect_name = "delta_pct_recurrent_minus_primary",
      p_value = p_value,
      p_adj_BH = NA_real_
    )
)

write.csv(
  combined_test_summary,
  file.path(fig68_stats_dir, "Fig6_Fig8_combined_cell_pool_test_summary.csv"),
  row.names = FALSE
)

cat("\n===== Combined test summary =====\n")
print(combined_test_summary)

cat("\nAll Figure 6-8 CELL-POOL statistics exported to:\n")
cat(fig68_stats_dir, "\n")

cat("\nExported files:\n")
print(list.files(fig68_stats_dir, full.names = TRUE))













