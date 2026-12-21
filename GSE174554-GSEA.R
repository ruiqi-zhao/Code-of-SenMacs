# ============================================================
# GSEA: Senescent TAM vs Non-senescent TAM
# 从当前环境 myeloid15 / mac 开始，不读取文件
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tibble)
  library(ggplot2)
  library(msigdbr)
  library(clusterProfiler)
  library(enrichplot)
  library(stringr)
})

# ============================================================
# 1. 准备 Macrophage/TAM-like 对象
# ============================================================

if (!exists("mac")) {
  myeloid <- myeloid15
  DefaultAssay(myeloid) <- "RNA"
  
  mac <- subset(
    myeloid,
    subset = myeloid_major_anno_new == "Macrophage/TAM-like"
  )
}

DefaultAssay(mac) <- "RNA"

cat("\n===== Macrophage/TAM-like cells =====\n")
print(mac)

cat("\n===== SenMayo summary =====\n")
print(summary(mac$SenMayo_AUCell))

# ============================================================
# 2. 定义衰老 TAM / 非衰老 TAM
#    Macrophage/TAM-like 内部 SenMayo top 20%
# ============================================================

if (!"MacSen_state_intrinsic" %in% colnames(mac@meta.data)) {
  
  mac_cutoff <- quantile(
    mac$SenMayo_AUCell,
    0.80,
    na.rm = TRUE
  )
  
  mac$MacSen_state_intrinsic <- ifelse(
    mac$SenMayo_AUCell >= mac_cutoff,
    "Senescent TAM",
    "Non-senescent TAM"
  )
  
  mac$MacSen_state_intrinsic <- factor(
    mac$MacSen_state_intrinsic,
    levels = c("Non-senescent TAM", "Senescent TAM")
  )
  
} else {
  mac_cutoff <- quantile(
    mac$SenMayo_AUCell,
    0.80,
    na.rm = TRUE
  )
}

cat("\n===== SenMayo cutoff =====\n")
cat("cutoff =", mac_cutoff, "\n")

cat("\n===== TAM groups =====\n")
print(table(mac$MacSen_state_intrinsic))

Idents(mac) <- mac$MacSen_state_intrinsic


# ============================================================
# 3. Differential expression
# Senescent TAM vs Non-senescent TAM
# ============================================================

deg_sen_vs_non <- FindMarkers(
  mac,
  ident.1 = "Senescent TAM",
  ident.2 = "Non-senescent TAM",
  group.by = "MacSen_state_intrinsic",
  assay = "RNA",
  slot = "data",
  test.use = "wilcox",
  logfc.threshold = 0,
  min.pct = 0.01,
  only.pos = FALSE,
  verbose = TRUE
)

deg_sen_vs_non <- deg_sen_vs_non %>%
  rownames_to_column("gene")

# 兼容不同 Seurat 版本的 logFC 列名
fc_col <- grep("^avg_log", colnames(deg_sen_vs_non), value = TRUE)[1]

cat("\n===== logFC column used =====\n")
print(fc_col)

deg_sen_vs_non <- deg_sen_vs_non %>%
  mutate(
    avg_log2FC_use = .data[[fc_col]],
    direction = case_when(
      avg_log2FC_use > 0 ~ "Up in Senescent TAM",
      avg_log2FC_use < 0 ~ "Up in Non-senescent TAM",
      TRUE ~ "No change"
    )
  ) %>%
  arrange(desc(avg_log2FC_use))

cat("\n===== Top genes up in Senescent TAM =====\n")
print(
  deg_sen_vs_non %>%
    filter(avg_log2FC_use > 0) %>%
    select(gene, avg_log2FC_use, pct.1, pct.2, p_val, p_val_adj) %>%
    head(30)
)

cat("\n===== Top genes up in Non-senescent TAM =====\n")
print(
  deg_sen_vs_non %>%
    filter(avg_log2FC_use < 0) %>%
    arrange(avg_log2FC_use) %>%
    select(gene, avg_log2FC_use, pct.1, pct.2, p_val, p_val_adj) %>%
    head(30)
)





# ============================================================
# 4. Prepare ranked gene list for GSEA
# ============================================================

gene_rank_df <- deg_sen_vs_non %>%
  filter(
    !is.na(avg_log2FC_use),
    is.finite(avg_log2FC_use)
  ) %>%
  group_by(gene) %>%
  summarise(
    rank_value = mean(avg_log2FC_use, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(desc(rank_value))

gene_list <- gene_rank_df$rank_value
names(gene_list) <- gene_rank_df$gene

gene_list <- sort(gene_list, decreasing = TRUE)

cat("\n===== Ranked gene list summary =====\n")
print(summary(gene_list))
cat("Number of ranked genes:", length(gene_list), "\n")

cat("\nTop ranked genes:\n")
print(head(gene_list, 20))

cat("\nBottom ranked genes:\n")
print(tail(gene_list, 20))





# 5. Prepare MSigDB gene sets
# 适配你当前 msigdbr 版本：gs_cat / gs_subcat
# ============================================================

msig_all <- msigdbr(species = "Homo sapiens")

gene_col <- intersect(
  c("gene_symbol", "human_gene_symbol"),
  colnames(msig_all)
)[1]

if (is.na(gene_col)) {
  stop("msigdbr 结果中没有 gene_symbol 或 human_gene_symbol 列。")
}

cat("\n===== msigdbr columns =====\n")
print(colnames(msig_all))

cat("\n===== gene column used =====\n")
print(gene_col)

cat("\n===== gs_cat table =====\n")
print(table(msig_all$gs_cat, useNA = "ifany"))

cat("\n===== gs_subcat examples =====\n")
print(sort(unique(msig_all$gs_subcat))[1:50])

# Hallmark
msig_h <- msig_all %>%
  filter(gs_cat == "H") %>%
  select(gs_name, gene = all_of(gene_col)) %>%
  distinct()

# GO Biological Process
msig_gobp <- msig_all %>%
  filter(gs_cat == "C5", gs_subcat == "GO:BP") %>%
  select(gs_name, gene = all_of(gene_col)) %>%
  distinct()

# Reactome
msig_reactome <- msig_all %>%
  filter(gs_cat == "C2", gs_subcat == "CP:REACTOME") %>%
  select(gs_name, gene = all_of(gene_col)) %>%
  distinct()

cat("\n===== Gene set numbers =====\n")
cat("Hallmark:", length(unique(msig_h$gs_name)), "\n")
cat("GO BP:", length(unique(msig_gobp$gs_name)), "\n")
cat("Reactome:", length(unique(msig_reactome$gs_name)), "\n")

# ============================================================
# 6. Run GSEA
# ============================================================

run_gsea_safe <- function(gene_list, term2gene, label) {
  
  cat("\n===== Running GSEA:", label, "=====\n")
  
  if (nrow(term2gene) == 0) {
    stop(paste0(label, " 的 TERM2GENE 为空，请检查 msigdbr 分类名称。"))
  }
  
  gsea_res <- GSEA(
    geneList = gene_list,
    TERM2GENE = term2gene,
    minGSSize = 10,
    maxGSSize = 500,
    pvalueCutoff = 1,
    pAdjustMethod = "BH",
    eps = 0,
    verbose = FALSE,
    seed = TRUE
  )
  
  gsea_df <- as.data.frame(gsea_res)
  
  if (nrow(gsea_df) > 0) {
    gsea_df <- gsea_df %>%
      arrange(p.adjust) %>%
      mutate(
        direction = ifelse(
          NES > 0,
          "Enriched in Senescent TAM",
          "Enriched in Non-senescent TAM"
        )
      )
  }
  
  return(list(
    gsea = gsea_res,
    table = gsea_df
  ))
}

gsea_h <- run_gsea_safe(gene_list, msig_h, "Hallmark")
gsea_gobp <- run_gsea_safe(gene_list, msig_gobp, "GO BP")
gsea_reactome <- run_gsea_safe(gene_list, msig_reactome, "Reactome")








# ============================================================
# 7. Print top GSEA pathways
# ============================================================

print_top_gsea <- function(gsea_table, label, n = 20) {
  
  cat("\n\n==============================\n")
  cat("Top positive pathways:", label, "\n")
  cat("Enriched in Senescent TAM\n")
  cat("==============================\n")
  
  print(
    gsea_table %>%
      filter(NES > 0) %>%
      arrange(p.adjust) %>%
      select(ID, NES, pvalue, p.adjust, direction, core_enrichment) %>%
      head(n),
    row.names = FALSE
  )
  
  cat("\n\n==============================\n")
  cat("Top negative pathways:", label, "\n")
  cat("Enriched in Non-senescent TAM\n")
  cat("==============================\n")
  
  print(
    gsea_table %>%
      filter(NES < 0) %>%
      arrange(p.adjust) %>%
      select(ID, NES, pvalue, p.adjust, direction, core_enrichment) %>%
      head(n),
    row.names = FALSE
  )
}

print_top_gsea(gsea_h$table, "Hallmark", n = 20)
print_top_gsea(gsea_gobp$table, "GO BP", n = 20)
print_top_gsea(gsea_reactome$table, "Reactome", n = 20)







# ============================================================
# 8. Combine top GSEA results
# ============================================================

gsea_all_table <- bind_rows(
  gsea_h$table %>% mutate(database = "Hallmark"),
  gsea_gobp$table %>% mutate(database = "GO_BP"),
  gsea_reactome$table %>% mutate(database = "Reactome")
)

top_senescent_pathways <- gsea_all_table %>%
  filter(NES > 0) %>%
  arrange(p.adjust) %>%
  select(database, ID, NES, pvalue, p.adjust, direction, core_enrichment) %>%
  head(50)

top_non_senescent_pathways <- gsea_all_table %>%
  filter(NES < 0) %>%
  arrange(p.adjust) %>%
  select(database, ID, NES, pvalue, p.adjust, direction, core_enrichment) %>%
  head(50)

cat("\n===== Top 50 pathways enriched in Senescent TAM =====\n")
print(top_senescent_pathways, row.names = FALSE)

cat("\n===== Top 50 pathways enriched in Non-senescent TAM =====\n")
print(top_non_senescent_pathways, row.names = FALSE)


















# ============================================================
# 1. 输出目录
# ============================================================

outdir <- "/home/sjq/GSE174554 30v30/results/GSEA/GSEA_Senescent_TAM_full_results"

if (!dir.exists(outdir)) {
  dir.create(outdir, recursive = TRUE)
}

cat("\nResults will be saved to:\n")
cat(normalizePath(outdir), "\n")



# ============================================================
# 2. Helper: clean GSEA table
# ============================================================

clean_gsea_table <- function(gsea_obj, database_name) {
  
  df <- as.data.frame(gsea_obj)
  
  if (nrow(df) == 0) {
    return(data.frame())
  }
  
  df <- df %>%
    mutate(
      database = database_name,
      direction = ifelse(
        NES > 0,
        "Enriched in Senescent TAM",
        "Enriched in Non-senescent TAM"
      ),
      abs_NES = abs(NES),
      ID_clean = ID %>%
        str_replace_all("^HALLMARK_", "") %>%
        str_replace_all("^GOBP_", "") %>%
        str_replace_all("^REACTOME_", "") %>%
        str_replace_all("_", " ")
    ) %>%
    arrange(p.adjust, desc(abs_NES))
  
  df$rank_by_padj <- seq_len(nrow(df))
  
  df <- df %>%
    arrange(desc(NES)) %>%
    mutate(rank_by_NES = seq_len(n()))
  
  df <- df %>%
    arrange(p.adjust, desc(abs_NES))
  
  return(df)
}

gsea_h_full <- clean_gsea_table(gsea_h$gsea, "Hallmark")
gsea_gobp_full <- clean_gsea_table(gsea_gobp$gsea, "GO_BP")
gsea_reactome_full <- clean_gsea_table(gsea_reactome$gsea, "Reactome")

gsea_all_full <- bind_rows(
  gsea_h_full,
  gsea_gobp_full,
  gsea_reactome_full
) %>%
  arrange(p.adjust, desc(abs_NES)) %>%
  mutate(global_rank_by_padj = seq_len(n()))

cat("\n===== Full GSEA result numbers =====\n")
print(table(gsea_all_full$database))
cat("Total pathways:", nrow(gsea_all_full), "\n")

# 保存所有结果
write.csv(
  gsea_all_full,
  file.path(outdir, "GSEA_all_Hallmark_GOBP_Reactome_full_ranked.csv"),
  row.names = FALSE
)

write.csv(
  gsea_all_full %>% filter(NES > 0) %>% arrange(p.adjust, desc(NES)),
  file.path(outdir, "GSEA_enriched_in_Senescent_TAM_full_ranked.csv"),
  row.names = FALSE
)

write.csv(
  gsea_all_full %>% filter(NES < 0) %>% arrange(p.adjust, NES),
  file.path(outdir, "GSEA_enriched_in_Non_senescent_TAM_full_ranked.csv"),
  row.names = FALSE
)

write.csv(
  deg_sen_vs_non,
  file.path(outdir, "DEG_Senescent_TAM_vs_Non_senescent_TAM_full.csv"),
  row.names = FALSE
)

gene_rank_df <- data.frame(
  gene = names(gene_list),
  rank_value = as.numeric(gene_list)
)

write.csv(
  gene_rank_df,
  file.path(outdir, "GSEA_ranked_gene_list_by_avg_log2FC.csv"),
  row.names = FALSE
)























# ============================================================
# Macrophage behavior GSEA:
# Senescent TAM vs Non-senescent TAM
# One GSEA plot per macrophage behavior
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(msigdbr)
  library(clusterProfiler)
  library(enrichplot)
  library(ggplot2)
  library(stringr)
})

# ============================================================
# 1. Prepare Macrophage/TAM-like object
# ============================================================

myeloid <- myeloid15
DefaultAssay(myeloid) <- "RNA"

if (!exists("mac")) {
  mac <- subset(
    myeloid,
    subset = myeloid_major_anno_new == "Macrophage/TAM-like"
  )
}

DefaultAssay(mac) <- "RNA"

# Define Senescent TAM by top 20% SenMayo_AUCell
mac_cutoff <- quantile(mac$SenMayo_AUCell, 0.80, na.rm = TRUE)

mac$MacSen_state_intrinsic <- ifelse(
  mac$SenMayo_AUCell >= mac_cutoff,
  "Senescent TAM",
  "Non-senescent TAM"
)

mac$MacSen_state_intrinsic <- factor(
  mac$MacSen_state_intrinsic,
  levels = c("Non-senescent TAM", "Senescent TAM")
)

cat("\n===== Macrophage/TAM-like SenMayo groups =====\n")
cat("SenMayo cutoff =", mac_cutoff, "\n")
print(table(mac$MacSen_state_intrinsic))




# ============================================================
# 2. Differential expression ranking
# Positive avg_log2FC = higher in Senescent TAM
# Negative avg_log2FC = higher in Non-senescent TAM
# ============================================================

Idents(mac) <- "MacSen_state_intrinsic"

deg_mac_sen_vs_non <- FindMarkers(
  mac,
  ident.1 = "Senescent TAM",
  ident.2 = "Non-senescent TAM",
  assay = "RNA",
  logfc.threshold = 0,
  min.pct = 0,
  test.use = "wilcox"
)

deg_mac_sen_vs_non <- deg_mac_sen_vs_non %>%
  rownames_to_column("gene")

# Compatible with different Seurat versions
fc_col <- intersect(
  c("avg_log2FC", "avg_logFC"),
  colnames(deg_mac_sen_vs_non)
)[1]

if (is.na(fc_col)) {
  stop("Cannot find avg_log2FC or avg_logFC column in FindMarkers result.")
}

gene_rank_df <- deg_mac_sen_vs_non %>%
  dplyr::select(gene, score = all_of(fc_col)) %>%
  dplyr::filter(
    !is.na(gene),
    !is.na(score),
    is.finite(score)
  ) %>%
  dplyr::group_by(gene) %>%
  dplyr::summarise(
    score = mean(score),
    .groups = "drop"
  ) %>%
  dplyr::arrange(desc(score))

gene_rank <- gene_rank_df$score
names(gene_rank) <- gene_rank_df$gene
gene_rank <- sort(gene_rank, decreasing = TRUE)

cat("\n===== Ranked gene list summary =====\n")
print(summary(gene_rank))
cat("Number of ranked genes:", length(gene_rank), "\n")



# ============================================================
# 3. Define macrophage behavior pathways
# ============================================================

behavior_pathway_map <- data.frame(
  behavior = c(
    "Inflammatory activation",
    "Cytokine production",
    "Chemokine / leukocyte recruitment",
    "Phagocytosis",
    "Antigen processing and presentation",
    "Interferon response",
    "Complement activation",
    "Oxidative stress / ROS",
    "Lipid handling / cholesterol homeostasis",
    "TGF-beta signaling / tissue remodeling",
    "Hypoxia response",
    "T-cell suppression"
  ),
  pathway = c(
    "HALLMARK_TNFA_SIGNALING_VIA_NFKB",
    "GOBP_CYTOKINE_PRODUCTION",
    "GOBP_LEUKOCYTE_MIGRATION",
    "GOBP_PHAGOCYTOSIS",
    "GOBP_ANTIGEN_PROCESSING_AND_PRESENTATION",
    "HALLMARK_INTERFERON_GAMMA_RESPONSE",
    "HALLMARK_COMPLEMENT",
    "GOBP_RESPONSE_TO_OXIDATIVE_STRESS",
    "HALLMARK_CHOLESTEROL_HOMEOSTASIS",
    "HALLMARK_TGF_BETA_SIGNALING",
    "HALLMARK_HYPOXIA",
    "GOBP_NEGATIVE_REGULATION_OF_T_CELL_ACTIVATION"
  ),
  label = c(
    "TNFα/NF-κB inflammatory activation",
    "Cytokine production",
    "Leukocyte migration / recruitment",
    "Phagocytosis",
    "Antigen processing and presentation",
    "IFN-γ response",
    "Complement activation",
    "Response to oxidative stress",
    "Cholesterol homeostasis",
    "TGF-β signaling",
    "Hypoxia response",
    "Negative regulation of T cell activation"
  ),
  stringsAsFactors = FALSE
)

print(behavior_pathway_map)




# ============================================================
# 4. Extract selected gene sets from msigdbr
# Compatible with old and new msigdbr column names
# ============================================================

msig_all <- msigdbr(species = "Homo sapiens")

cat_col <- if ("gs_cat" %in% colnames(msig_all)) {
  "gs_cat"
} else {
  "gs_collection"
}

subcat_col <- if ("gs_subcat" %in% colnames(msig_all)) {
  "gs_subcat"
} else {
  "gs_subcollection"
}

gene_col <- intersect(
  c("gene_symbol", "human_gene_symbol"),
  colnames(msig_all)
)[1]

if (is.na(gene_col)) {
  stop("Cannot find gene_symbol or human_gene_symbol column in msigdbr result.")
}

pathways_use <- unique(behavior_pathway_map$pathway)

term2gene_behavior <- msig_all %>%
  dplyr::filter(gs_name %in% pathways_use) %>%
  dplyr::transmute(
    term = gs_name,
    gene = .data[[gene_col]]
  ) %>%
  dplyr::distinct()

found_pathways <- unique(term2gene_behavior$term)
missing_pathways <- setdiff(pathways_use, found_pathways)

cat("\n===== Found pathways =====\n")
print(found_pathways)

cat("\n===== Missing pathways =====\n")
print(missing_pathways)

# Keep only pathways found in msigdbr
behavior_pathway_map_found <- behavior_pathway_map %>%
  dplyr::filter(pathway %in% found_pathways)

cat("\n===== Behavior pathways used for GSEA =====\n")
print(behavior_pathway_map_found)

if (nrow(behavior_pathway_map_found) == 0) {
  stop("No behavior pathways found in msigdbr. Please check pathway names.")
}








# ============================================================
# 5. Run GSEA
# ============================================================

set.seed(123)

gsea_behavior <- clusterProfiler::GSEA(
  geneList = gene_rank,
  TERM2GENE = term2gene_behavior,
  minGSSize = 5,
  maxGSSize = 500,
  pvalueCutoff = 1,
  pAdjustMethod = "BH",
  verbose = FALSE
)

gsea_behavior_df <- as.data.frame(gsea_behavior) %>%
  as_tibble() %>%
  dplyr::left_join(
    behavior_pathway_map_found,
    by = c("ID" = "pathway")
  ) %>%
  dplyr::mutate(
    enriched_in = ifelse(NES > 0, "Senescent TAM", "Non-senescent TAM")
  ) %>%
  dplyr::arrange(desc(NES))

cat("\n===== Macrophage behavior GSEA results =====\n")
print(gsea_behavior_df, n = Inf)











# ============================================================
# Compact 9-panel GSEA plot
# 自定义精简版，不用 gseaplot2 拼图
# 每个小图显示：
# 1. Running enrichment score curve
# 2. Gene hit ticks
# 3. NES and p value
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(enrichplot)
})

# ============================================================
# 1. 保留 FDR 显著的 9 个通路
# ============================================================

gsea_behavior_sig <- gsea_behavior_df %>%
  filter(p.adjust < 0.05) %>%
  arrange(desc(NES))

cat("\n===== Significant macrophage behavior pathways =====\n")
print(
  gsea_behavior_sig %>%
    select(behavior, ID, label, NES, pvalue, p.adjust, enriched_in),
  n = Inf
)

# ============================================================
# 2. p值格式化
# ============================================================

fmt_p <- function(x) {
  if (is.na(x)) {
    return("NA")
  } else if (x < 0.001) {
    return("<0.001")
  } else {
    return(sprintf("%.3f", x))
  }
}

# ============================================================
# 3. 更短的标题标签
# ============================================================

behavior_short_label <- c(
  "Inflammatory activation" = "Inflammation",
  "Cytokine production" = "Cytokine production",
  "Chemokine / leukocyte recruitment" = "Leukocyte recruitment",
  "Phagocytosis" = "Phagocytosis",
  "Antigen processing and presentation" = "Antigen presentation",
  "Interferon response" = "IFN-γ response",
  "Complement activation" = "Complement",
  "Oxidative stress / ROS" = "Oxidative stress",
  "Lipid handling / cholesterol homeostasis" = "Cholesterol homeostasis",
  "TGF-beta signaling / tissue remodeling" = "TGF-β signaling",
  "Hypoxia response" = "Hypoxia"
)

gsea_behavior_sig <- gsea_behavior_sig %>%
  mutate(
    behavior_plot = ifelse(
      behavior %in% names(behavior_short_label),
      behavior_short_label[behavior],
      behavior
    )
  )


# ============================================================
# 4. 自定义单个 GSEA 小图函数
# ============================================================

plot_compact_gsea <- function(gsea_obj, pathway_id, title_text, NES_i, p_i) {
  
  # 从 enrichplot 内部函数提取 running ES 数据
  gsInfo_fun <- getFromNamespace("gsInfo", "enrichplot")
  gs_df <- gsInfo_fun(gsea_obj, geneSetID = pathway_id)
  
  # 兼容不同 enrichplot 版本
  if (!"x" %in% colnames(gs_df)) {
    gs_df$x <- seq_len(nrow(gs_df))
  }
  
  if (!"runningScore" %in% colnames(gs_df)) {
    stop("gsInfo output does not contain runningScore column.")
  }
  
  # gene hit tick 数据
  hit_df <- gs_df %>%
    filter(position == 1)
  
  y_min <- min(gs_df$runningScore, na.rm = TRUE)
  y_max <- max(gs_df$runningScore, na.rm = TRUE)
  y_tick <- y_min - 0.08 * (y_max - y_min)
  
  title_i <- paste0(
    title_text,
    "\nNES = ", sprintf("%.2f", NES_i),
    " | p = ", fmt_p(p_i)
  )
  
  p <- ggplot(gs_df, aes(x = x, y = runningScore)) +
    geom_hline(
      yintercept = 0,
      linetype = "dashed",
      linewidth = 0.35,
      color = "grey55"
    ) +
    geom_line(
      linewidth = 0.75,
      color = "#1B9E77"
    ) +
    geom_segment(
      data = hit_df,
      aes(
        x = x,
        xend = x,
        y = y_tick,
        yend = y_tick + 0.05 * (y_max - y_min)
      ),
      inherit.aes = FALSE,
      linewidth = 0.25,
      color = "black",
      alpha = 0.7
    ) +
    scale_y_continuous(
      limits = c(y_tick - 0.03 * (y_max - y_min), y_max + 0.06 * (y_max - y_min)),
      expand = expansion(mult = c(0.02, 0.04))
    ) +
    labs(
      title = title_i,
      x = NULL,
      y = "Enrichment score"
    ) +
    theme_classic(base_size = 9) +
    theme(
      plot.title = element_text(
        hjust = 0.5,
        face = "bold",
        size = 9.2,
        lineheight = 0.95,
        margin = margin(b = 4)
      ),
      axis.title.y = element_text(
        face = "bold",
        size = 8
      ),
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      axis.text.y = element_text(
        color = "black",
        size = 7
      ),
      axis.line = element_line(
        linewidth = 0.45,
        color = "black"
      ),
      axis.ticks.y = element_line(
        linewidth = 0.4,
        color = "black"
      ),
      plot.margin = margin(t = 5, r = 5, b = 5, l = 5)
    )
  
  return(p)
}




# ============================================================
# 5. 生成 9 个小图
# ============================================================

gsea_plot_list_compact <- lapply(seq_len(nrow(gsea_behavior_sig)), function(i) {
  
  plot_compact_gsea(
    gsea_obj = gsea_behavior,
    pathway_id = gsea_behavior_sig$ID[i],
    title_text = gsea_behavior_sig$behavior_plot[i],
    NES_i = gsea_behavior_sig$NES[i],
    p_i = gsea_behavior_sig$pvalue[i]
  )
})

# 检查是否都是 ggplot
print(sapply(gsea_plot_list_compact, function(x) class(x)[1]))

# ============================================================
# 6. 拼成 3×3 图
# ============================================================

p_gsea_9panel_compact <- patchwork::wrap_plots(
  gsea_plot_list_compact,
  ncol = 3
) +
  patchwork::plot_annotation(
    title = "Macrophage behavior programs enriched in Senescent TAMs",
    subtitle = "Positive NES indicates enrichment in Senescent TAMs",
    theme = theme(
      plot.title = element_text(
        hjust = 0.5,
        face = "bold",
        size = 16
      ),
      plot.subtitle = element_text(
        hjust = 0.5,
        size = 10
      )
    )
  )

print(p_gsea_9panel_compact)












# ============================================================
# Classic-style multi-panel GSEA plot
# 12 representative pathways, 3 x 4 layout
# Style: running ES + hit ticks/color bar + ranked metric
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(msigdbr)
  library(clusterProfiler)
  library(enrichplot)
  library(ggplot2)
  library(patchwork)
  library(grid)
  library(stringr)
})

# ============================================================
# 0. Prepare ranked gene list
# ============================================================

if (exists("gene_list")) {
  rank_vec <- gene_list
} else if (exists("gene_rank")) {
  rank_vec <- gene_rank
} else {
  stop("当前环境中既没有 gene_list，也没有 gene_rank。请先准备好 GSEA 排序基因列表。")
}

rank_vec <- rank_vec[!is.na(rank_vec)]
rank_vec <- rank_vec[!duplicated(names(rank_vec))]
rank_vec <- sort(rank_vec, decreasing = TRUE)

cat("\n===== Ranked gene list summary =====\n")
print(summary(rank_vec))
cat("Number of ranked genes:", length(rank_vec), "\n")

# ============================================================
# 1. Select 12 representative pathways
# ============================================================

selected_pathways <- tibble(
  behavior = c(
    "Inflammatory activation",
    "Cytokine / SASP-like output",
    "Innate immune sensing",
    "IFN-gamma response",
    "Leukocyte recruitment",
    "T-cell regulation",
    "Complement activation",
    "Phagocytosis",
    "TGF-beta remodeling",
    "Coagulation / matrix state",
    "Lipid handling",
    "Hypoxia adaptation"
  ),
  pathway = c(
    "HALLMARK_TNFA_SIGNALING_VIA_NFKB",
    "GOBP_CYTOKINE_PRODUCTION",
    "GOBP_RESPONSE_TO_MOLECULE_OF_BACTERIAL_ORIGIN",
    "HALLMARK_INTERFERON_GAMMA_RESPONSE",
    "GOBP_LEUKOCYTE_MIGRATION",
    "GOBP_REGULATION_OF_T_CELL_ACTIVATION",
    "HALLMARK_COMPLEMENT",
    "GOBP_PHAGOCYTOSIS",
    "HALLMARK_TGF_BETA_SIGNALING",
    "HALLMARK_COAGULATION",
    "HALLMARK_CHOLESTEROL_HOMEOSTASIS",
    "HALLMARK_HYPOXIA"
  ),
  label = c(
    "Inflammation",
    "Cytokine / SASP",
    "Innate sensing",
    "IFN-\u03b3 response",
    "Leukocyte recruitment",
    "T-cell regulation",
    "Complement",
    "Phagocytosis",
    "TGF-\u03b2 remodeling",
    "Coagulation / matrix",
    "Cholesterol homeostasis",
    "Hypoxia"
  )
)

# ============================================================
# 2. Extract gene sets from msigdbr
# ============================================================

msig_all <- msigdbr(species = "Homo sapiens")

gene_col <- intersect(
  c("gene_symbol", "human_gene_symbol"),
  colnames(msig_all)
)[1]

if (is.na(gene_col)) {
  stop("msigdbr 中没有 gene_symbol / human_gene_symbol 列。")
}

term2gene_selected <- msig_all %>%
  filter(gs_name %in% selected_pathways$pathway) %>%
  transmute(
    term = gs_name,
    gene = .data[[gene_col]]
  ) %>%
  distinct()

selected_pathways_found <- selected_pathways %>%
  filter(pathway %in% unique(term2gene_selected$term))

cat("\n===== Found pathways =====\n")
print(selected_pathways_found$pathway)

cat("\n===== Missing pathways =====\n")
print(setdiff(selected_pathways$pathway, selected_pathways_found$pathway))

if (nrow(selected_pathways_found) == 0) {
  stop("没有找到任何目标通路，请检查通路名称。")
}

# ============================================================
# 3. Run GSEA
# ============================================================

set.seed(123)

gsea_selected <- clusterProfiler::GSEA(
  geneList = rank_vec,
  TERM2GENE = term2gene_selected,
  minGSSize = 5,
  maxGSSize = 500,
  pvalueCutoff = 1,
  pAdjustMethod = "BH",
  verbose = FALSE
)

gsea_selected_df <- as.data.frame(gsea_selected) %>%
  as_tibble() %>%
  left_join(
    selected_pathways_found,
    by = c("ID" = "pathway")
  ) %>%
  mutate(
    enriched_in = ifelse(NES > 0, "Senescent TAM", "Non-senescent TAM")
  )

cat("\n===== GSEA statistics =====\n")
print(
  gsea_selected_df %>%
    select(behavior, ID, label, setSize, NES, pvalue, p.adjust, enriched_in),
  n = Inf
)

# ============================================================
# 4. Format FDR
# ============================================================

fmt_fdr <- function(x) {
  if (is.na(x)) {
    return("NA")
  } else if (x < 0.001) {
    return(formatC(x, format = "e", digits = 1))
  } else {
    return(sprintf("%.3f", x))
  }
}

# ============================================================
# 5. Classic GSEA plot function
# ============================================================

make_gsea_classic_clean <- function(
    gsea_obj,
    pathway_id,
    pathway_label,
    NES_i,
    FDR_i,
    show_y_label = FALSE
) {
  
  gsInfo_fun <- getFromNamespace("gsInfo", "enrichplot")
  info <- gsInfo_fun(gsea_obj, geneSetID = pathway_id)
  
  if (!"x" %in% colnames(info)) {
    info$x <- seq_len(nrow(info))
  }
  
  hit_df <- info %>%
    filter(position == 1)
  
  # 处理 running score 范围
  es_min <- min(info$runningScore, na.rm = TRUE)
  es_max <- max(info$runningScore, na.rm = TRUE)
  es_range <- es_max - es_min
  if (!is.finite(es_range) || es_range == 0) es_range <- 1
  
  # 处理 ranked metric 范围
  metric_min <- min(info$geneList, na.rm = TRUE)
  metric_max <- max(info$geneList, na.rm = TRUE)
  metric_range <- metric_max - metric_min
  if (!is.finite(metric_range) || metric_range == 0) metric_range <- 1
  
  # 标题不要太长
  title_label <- str_wrap(pathway_label, width = 24)
  
  # -----------------------------
  # Panel 1: running enrichment score
  # -----------------------------
  
  p1 <- ggplot(info, aes(x = x, y = runningScore)) +
    geom_hline(
      yintercept = 0,
      linetype = "dashed",
      linewidth = 0.3,
      color = "grey60"
    ) +
    geom_line(
      color = "#00C800",
      linewidth = 0.75
    ) +
    annotate(
      "text",
      x = Inf,
      y = Inf,
      label = paste0(
        "NES = ", sprintf("%.2f", NES_i),
        "\nFDR = ", fmt_fdr(FDR_i)
      ),
      hjust = 1.03,
      vjust = 1.15,
      size = 2.5,
      lineheight = 0.95
    ) +
    labs(
      title = title_label,
      x = NULL,
      y = ifelse(show_y_label, "Running ES", NULL)
    ) +
    scale_y_continuous(
      expand = expansion(mult = c(0.08, 0.16))
    ) +
    theme_classic(base_size = 7.5) +
    theme(
      plot.title = element_text(
        hjust = 0,
        face = "plain",
        size = 8.5,
        margin = margin(b = 2)
      ),
      axis.title.y = element_text(
        size = 7,
        margin = margin(r = 2)
      ),
      axis.text.y = element_text(
        size = 6,
        color = "black"
      ),
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      axis.title.x = element_blank(),
      axis.line = element_line(linewidth = 0.35),
      axis.ticks.y = element_line(linewidth = 0.3),
      plot.margin = margin(t = 2, r = 4, b = 0, l = 3)
    )
  
  # -----------------------------
  # Panel 2: hit ticks + ranked color bar
  # -----------------------------
  
  band_df <- info %>%
    mutate(y_band = 0.18)
  
  p2 <- ggplot() +
    geom_segment(
      data = hit_df,
      aes(
        x = x,
        xend = x,
        y = 0.48,
        yend = 1.00
      ),
      color = "black",
      linewidth = 0.20,
      alpha = 0.85
    ) +
    geom_tile(
      data = band_df,
      aes(
        x = x,
        y = y_band,
        fill = geneList
      ),
      width = 1,
      height = 0.28
    ) +
    scale_fill_gradient2(
      low = "#2166AC",
      mid = "#F7F7F7",
      high = "#D73027",
      midpoint = 0,
      guide = "none"
    ) +
    coord_cartesian(
      ylim = c(0, 1),
      expand = FALSE
    ) +
    theme_void() +
    theme(
      plot.margin = margin(t = 0, r = 4, b = 0, l = 3)
    )
  
  # -----------------------------
  # Panel 3: ranked list metric
  # -----------------------------
  
  p3 <- ggplot(info, aes(x = x, y = geneList)) +
    geom_area(
      fill = "grey78",
      color = NA
    ) +
    geom_hline(
      yintercept = 0,
      color = "grey45",
      linewidth = 0.25
    ) +
    labs(
      x = NULL,
      y = ifelse(show_y_label, "Ranked metric", NULL)
    ) +
    theme_classic(base_size = 7.5) +
    theme(
      axis.title.y = element_text(
        size = 7,
        margin = margin(r = 2)
      ),
      axis.text.y = element_text(
        size = 6,
        color = "black"
      ),
      axis.text.x = element_text(
        size = 6,
        color = "black"
      ),
      axis.title.x = element_blank(),
      axis.line = element_line(linewidth = 0.35),
      axis.ticks = element_line(linewidth = 0.3),
      plot.margin = margin(t = 0, r = 4, b = 3, l = 3)
    )
  
  # -----------------------------
  # Combine three panels
  # -----------------------------
  
  p_all <- p1 / p2 / p3 +
    plot_layout(heights = c(2.15, 0.48, 0.95))
  
  return(p_all)
}

# ============================================================
# 6. Generate 12 plots
# 只在每行第一个图显示 y-label，避免全图乱
# ============================================================
# ============================================================
# 修正版 classic GSEA plot function
# 修复 ifelse(..., NULL) 报错
# ============================================================

make_gsea_classic_clean <- function(
    gsea_obj,
    pathway_id,
    pathway_label,
    NES_i,
    FDR_i,
    show_y_label = FALSE
) {
  
  gsInfo_fun <- getFromNamespace("gsInfo", "enrichplot")
  info <- gsInfo_fun(gsea_obj, geneSetID = pathway_id)
  
  if (!"x" %in% colnames(info)) {
    info$x <- seq_len(nrow(info))
  }
  
  hit_df <- info %>%
    dplyr::filter(position == 1)
  
  # y 轴标题不能用 ifelse(..., NULL)
  y_lab_es <- if (show_y_label) "Running ES" else NULL
  y_lab_metric <- if (show_y_label) "Ranked metric" else NULL
  
  # 处理 running score 范围
  es_min <- min(info$runningScore, na.rm = TRUE)
  es_max <- max(info$runningScore, na.rm = TRUE)
  es_range <- es_max - es_min
  if (!is.finite(es_range) || es_range == 0) es_range <- 1
  
  # 处理 ranked metric 范围
  metric_min <- min(info$geneList, na.rm = TRUE)
  metric_max <- max(info$geneList, na.rm = TRUE)
  metric_range <- metric_max - metric_min
  if (!is.finite(metric_range) || metric_range == 0) metric_range <- 1
  
  title_label <- stringr::str_wrap(pathway_label, width = 24)
  
  # -----------------------------
  # Panel 1: running enrichment score
  # -----------------------------
  
  p1 <- ggplot(info, aes(x = x, y = runningScore)) +
    geom_hline(
      yintercept = 0,
      linetype = "dashed",
      linewidth = 0.3,
      color = "grey60"
    ) +
    geom_line(
      color = "#00C800",
      linewidth = 0.75
    ) +
    annotate(
      "text",
      x = Inf,
      y = Inf,
      label = paste0(
        "NES = ", sprintf("%.2f", NES_i),
        "\nFDR = ", fmt_fdr(FDR_i)
      ),
      hjust = 1.03,
      vjust = 1.15,
      size = 2.5,
      lineheight = 0.95
    ) +
    labs(
      title = title_label,
      x = NULL,
      y = y_lab_es
    ) +
    scale_y_continuous(
      expand = expansion(mult = c(0.08, 0.16))
    ) +
    theme_classic(base_size = 7.5) +
    theme(
      plot.title = element_text(
        hjust = 0,
        face = "plain",
        size = 8.5,
        margin = margin(b = 2)
      ),
      axis.title.y = element_text(
        size = 7,
        margin = margin(r = 2)
      ),
      axis.text.y = element_text(
        size = 6,
        color = "black"
      ),
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      axis.title.x = element_blank(),
      axis.line = element_line(linewidth = 0.35),
      axis.ticks.y = element_line(linewidth = 0.3),
      plot.margin = margin(t = 2, r = 4, b = 0, l = 3)
    )
  
  # -----------------------------
  # Panel 2: hit ticks + ranked color bar
  # -----------------------------
  
  band_df <- info %>%
    dplyr::mutate(y_band = 0.18)
  
  p2 <- ggplot() +
    geom_segment(
      data = hit_df,
      aes(
        x = x,
        xend = x,
        y = 0.48,
        yend = 1.00
      ),
      color = "black",
      linewidth = 0.20,
      alpha = 0.85
    ) +
    geom_tile(
      data = band_df,
      aes(
        x = x,
        y = y_band,
        fill = geneList
      ),
      width = 1,
      height = 0.28
    ) +
    scale_fill_gradient2(
      low = "#2166AC",
      mid = "#F7F7F7",
      high = "#D73027",
      midpoint = 0,
      guide = "none"
    ) +
    coord_cartesian(
      ylim = c(0, 1),
      expand = FALSE
    ) +
    theme_void() +
    theme(
      plot.margin = margin(t = 0, r = 4, b = 0, l = 3)
    )
  
  # -----------------------------
  # Panel 3: ranked list metric
  # -----------------------------
  
  p3 <- ggplot(info, aes(x = x, y = geneList)) +
    geom_area(
      fill = "grey78",
      color = NA
    ) +
    geom_hline(
      yintercept = 0,
      color = "grey45",
      linewidth = 0.25
    ) +
    labs(
      x = NULL,
      y = y_lab_metric
    ) +
    theme_classic(base_size = 7.5) +
    theme(
      axis.title.y = element_text(
        size = 7,
        margin = margin(r = 2)
      ),
      axis.text.y = element_text(
        size = 6,
        color = "black"
      ),
      axis.text.x = element_text(
        size = 6,
        color = "black"
      ),
      axis.title.x = element_blank(),
      axis.line = element_line(linewidth = 0.35),
      axis.ticks = element_line(linewidth = 0.3),
      plot.margin = margin(t = 0, r = 4, b = 3, l = 3)
    )
  
  p_all <- p1 / p2 / p3 +
    patchwork::plot_layout(heights = c(2.15, 0.48, 0.95))
  
  return(p_all)
}



# ============================================================
# 重新生成 12 个图
# ============================================================

plot_info <- selected_pathways_found %>%
  dplyr::left_join(
    gsea_selected_df %>%
      dplyr::select(ID, NES, p.adjust),
    by = c("pathway" = "ID")
  )

gsea_plot_list <- lapply(seq_len(nrow(plot_info)), function(i) {
  
  make_gsea_classic_clean(
    gsea_obj = gsea_selected,
    pathway_id = plot_info$pathway[i],
    pathway_label = plot_info$label[i],
    NES_i = plot_info$NES[i],
    FDR_i = plot_info$p.adjust[i],
    show_y_label = i %in% c(1, 5, 9)
  )
})

p_gsea_12panel_clean <- patchwork::wrap_plots(
  gsea_plot_list,
  ncol = 4
) +
  patchwork::plot_annotation(
    title = "Representative pathways enriched in Senescent TAMs",
    subtitle = "Positive NES indicates enrichment in Senescent TAMs",
    theme = theme(
      plot.title = element_text(
        hjust = 0.5,
        face = "bold",
        size = 15
      ),
      plot.subtitle = element_text(
        hjust = 0.5,
        size = 9
      )
    )
  )

print(p_gsea_12panel_clean)














































#画山脊图
# ============================================================
# Ridgeplot for representative pathways
# Style similar to your 2nd example
# ============================================================
# ============================================================
# Custom GSEA ridgeplot
# Style similar to the second example
# No enrichplot::ridgeplot(), avoid label_format error
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(tidyr)
  library(ggplot2)
  library(ggridges)
  library(stringr)
})

# ------------------------------------------------------------
# 0. 准备 ranked gene list
# ------------------------------------------------------------

if (exists("gene_list")) {
  rank_vec <- gene_list
} else if (exists("gene_rank")) {
  rank_vec <- gene_rank
} else {
  stop("当前环境中既没有 gene_list，也没有 gene_rank。")
}

rank_vec <- rank_vec[!is.na(rank_vec)]
rank_vec <- rank_vec[!duplicated(names(rank_vec))]
rank_vec <- sort(rank_vec, decreasing = TRUE)

cat("\n===== Ranked gene list =====\n")
cat("Number of genes:", length(rank_vec), "\n")
print(summary(rank_vec))

# ------------------------------------------------------------
# 1. 代表性通路
# 注意：这是代表性功能通路，不是 top 12
# ------------------------------------------------------------

plot_info <- tibble::tribble(
  ~pathway,                                              ~label,
  "HALLMARK_TNFA_SIGNALING_VIA_NFKB",                    "inflammation",
  "GOBP_CYTOKINE_PRODUCTION",                            "cytokine / SASP-like output",
  "GOBP_RESPONSE_TO_MOLECULE_OF_BACTERIAL_ORIGIN",       "innate immune sensing",
  "HALLMARK_INTERFERON_GAMMA_RESPONSE",                  "IFN-\u03b3 response",
  "GOBP_LEUKOCYTE_MIGRATION",                            "leukocyte recruitment",
  "GOBP_REGULATION_OF_T_CELL_ACTIVATION",                "T-cell regulation",
  "HALLMARK_COMPLEMENT",                                 "complement activation",
  
  "HALLMARK_COAGULATION",                                "coagulation / matrix state",
  "HALLMARK_CHOLESTEROL_HOMEOSTASIS",                    "cholesterol homeostasis",
  "HALLMARK_HYPOXIA",                                    "hypoxia response"
)

# ------------------------------------------------------------
# 2. 读取 GSEA 结果
# 要求环境中已有 gsea_selected
# ------------------------------------------------------------

if (!exists("gsea_selected")) {
  stop("当前环境中没有 gsea_selected，请先运行 GSEA。")
}

gsea_res_df <- as.data.frame(gsea_selected@result) %>%
  as_tibble()

ridge_stat <- gsea_res_df %>%
  filter(ID %in% plot_info$pathway) %>%
  left_join(plot_info, by = c("ID" = "pathway")) %>%
  filter(!is.na(label)) %>%
  mutate(
    label = factor(
      label,
      levels = rev(plot_info$label[plot_info$pathway %in% ID])
    )
  )

cat("\n===== Pathways used in ridgeplot =====\n")
print(
  ridge_stat %>%
    select(ID, label, setSize, NES, pvalue, p.adjust),
  n = Inf
)

cat("\n===== Missing pathways =====\n")
print(setdiff(plot_info$pathway, ridge_stat$ID))

if (nrow(ridge_stat) == 0) {
  stop("没有任何通路匹配到 gsea_selected@result，请检查 pathway ID。")
}

# ------------------------------------------------------------
# 3. 提取 core enrichment genes
# 每条山脊显示该通路 core genes 在 ranked metric 中的分布
# ------------------------------------------------------------

ridge_data <- ridge_stat %>%
  select(
    ID,
    label,
    NES,
    pvalue,
    p.adjust,
    core_enrichment
  ) %>%
  mutate(
    core_enrichment = as.character(core_enrichment),
    core_genes = strsplit(core_enrichment, "/")
  ) %>%
  tidyr::unnest(core_genes) %>%
  rename(gene = core_genes) %>%
  mutate(
    rank_metric = as.numeric(rank_vec[gene])
  ) %>%
  filter(
    !is.na(rank_metric),
    is.finite(rank_metric),
    !is.na(label),
    !is.na(p.adjust),
    is.finite(p.adjust)
  )

# 去掉 core genes 太少的通路，避免密度图异常
ridge_data_count <- ridge_data %>%
  count(label, name = "n_core_genes")

cat("\n===== Core gene counts =====\n")
print(ridge_data_count, n = Inf)

ridge_data <- ridge_data %>%
  group_by(label) %>%
  filter(n() >= 3) %>%
  ungroup()

if (nrow(ridge_data) == 0) {
  stop("所有通路 core genes 数量都不足，无法画 ridgeplot。")
}

# ------------------------------------------------------------
# 4. 为了图像更像第二张图，按 p.adjust 排序
# 如果想保留 plot_info 里的原始功能顺序，把下面 order_by_padj 改成 FALSE
# ------------------------------------------------------------

order_by_padj <- FALSE

if (order_by_padj) {
  label_levels <- ridge_stat %>%
    arrange(desc(p.adjust), NES) %>%
    pull(label) %>%
    as.character() %>%
    unique()
} else {
  label_levels <- plot_info$label
}

ridge_data <- ridge_data %>%
  mutate(
    label = factor(label, levels = rev(label_levels))
  )

# ------------------------------------------------------------
# 5. 画第二张图风格的 ridgeplot
# ------------------------------------------------------------

p_ridge_clean2 <- ggplot(
  ridge_data,
  aes(
    x = rank_metric,
    y = label,
    fill = p.adjust
  )
) +
  geom_density_ridges(
    scale = 1.05,
    rel_min_height = 0.01,
    color = "black",
    linewidth = 0.35,
    alpha = 0.95
  ) +
  scale_fill_gradient(
    low = "#F21A00",
    high = "#2256A5",
    name = "p.adjust",
    trans = "reverse"
  ) +
  labs(
    title = NULL,
    subtitle = NULL,
    x = NULL,
    y = NULL
  ) +
  theme_classic(base_size = 13) +
  theme(
    axis.text.y = element_text(
      size = 13,
      color = "black",
      face = "plain"
    ),
    axis.text.x = element_text(
      size = 11,
      color = "black"
    ),
    axis.title = element_blank(),
    axis.ticks.y = element_blank(),
    axis.line.y = element_blank(),
    axis.line.x = element_line(
      linewidth = 0.4,
      color = "black"
    ),
    panel.grid.major.x = element_line(
      color = "grey88",
      linewidth = 0.35
    ),
    panel.grid.minor.x = element_line(
      color = "grey93",
      linewidth = 0.25
    ),
    panel.grid.major.y = element_blank(),
    panel.grid.minor.y = element_blank(),
    legend.title = element_text(
      size = 13,
      face = "plain",
      color = "black"
    ),
    legend.text = element_text(
      size = 12,
      color = "black"
    ),
    legend.key.height = unit(0.55, "cm"),
    legend.key.width = unit(0.35, "cm"),
    plot.margin = margin(8, 14, 8, 8)
  )

print(p_ridge_clean2)

# ------------------------------------------------------------
# 7. 输出统计表
# ------------------------------------------------------------

ridge_stat_table <- ridge_stat %>%
  transmute(
    label = as.character(label),
    pathway = ID,
    setSize,
    NES = round(NES, 3),
    pvalue = signif(pvalue, 3),
    p.adjust = signif(p.adjust, 3),
    enriched_in = ifelse(NES > 0, "Senescent TAM", "Non-senescent TAM")
  ) %>%
  arrange(match(label, plot_info$label))

cat("\n===== Ridgeplot statistics =====\n")
print(ridge_stat_table, n = Inf)

ridge_data_count <- ridge_data %>%
  dplyr::count(label, name = "n_core_genes")
# ------------------------------------------------------------
# 统计每条通路 core enriched genes 数量
# ------------------------------------------------------------

ridge_data_count <- ridge_data %>%
  dplyr::count(label, name = "n_core_genes")

cat("\n===== Core gene counts =====\n")
print(ridge_data_count, n = Inf)

# 去掉 core genes 太少的通路，避免密度图异常
ridge_data <- ridge_data %>%
  dplyr::group_by(label) %>%
  dplyr::filter(dplyr::n() >= 3) %>%
  dplyr::ungroup()

if (nrow(ridge_data) == 0) {
  stop("所有通路 core genes 数量都不足，无法画 ridgeplot。")
}

# ------------------------------------------------------------
# 排序
# ------------------------------------------------------------

order_by_padj <- FALSE

if (order_by_padj) {
  label_levels <- ridge_stat %>%
    dplyr::arrange(desc(p.adjust), NES) %>%
    dplyr::pull(label) %>%
    as.character() %>%
    unique()
} else {
  label_levels <- plot_info$label
}

ridge_data <- ridge_data %>%
  dplyr::mutate(
    label = factor(label, levels = rev(label_levels))
  )

# ------------------------------------------------------------
# 画第二张图风格的 ridgeplot
# ------------------------------------------------------------

p_ridge_clean2 <- ggplot(
  ridge_data,
  aes(
    x = rank_metric,
    y = label,
    fill = p.adjust
  )
) +
  ggridges::geom_density_ridges(
    scale = 1.05,
    rel_min_height = 0.01,
    color = "black",
    linewidth = 0.35,
    alpha = 0.95
  ) +
  scale_fill_gradient(
    low = "#2256A5",
    high = "#F21A00",
    name = "p.adjust",
    trans = "reverse"
  ) +
  labs(
    title = NULL,
    subtitle = NULL,
    x = NULL,
    y = NULL
  ) +
  theme_classic(base_size = 13) +
  theme(
    axis.text.y = element_text(
      size = 13,
      color = "black",
      face = "plain"
    ),
    axis.text.x = element_text(
      size = 11,
      color = "black"
    ),
    axis.title = element_blank(),
    axis.ticks.y = element_blank(),
    axis.line.y = element_blank(),
    axis.line.x = element_line(
      linewidth = 0.4,
      color = "black"
    ),
    panel.grid.major.x = element_line(
      color = "grey88",
      linewidth = 0.35
    ),
    panel.grid.minor.x = element_line(
      color = "grey93",
      linewidth = 0.25
    ),
    panel.grid.major.y = element_blank(),
    panel.grid.minor.y = element_blank(),
    legend.title = element_text(
      size = 13,
      face = "plain",
      color = "black"
    ),
    legend.text = element_text(
      size = 12,
      color = "black"
    ),
    legend.key.height = unit(0.55, "cm"),
    legend.key.width = unit(0.35, "cm"),
    plot.margin = margin(8, 14, 8, 8)
  )

print(p_ridge_clean2)
