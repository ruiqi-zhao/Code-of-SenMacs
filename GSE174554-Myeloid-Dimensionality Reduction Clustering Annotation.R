# ============================================================
# Myeloid subclustering step 1
# Extract myeloid cells and re-run standard Seurat workflow
# No sample-level / no pair-level analysis
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})

set.seed(123)

# ------------------------------------------------------------
# 1. 提取髓系细胞
# ------------------------------------------------------------

DefaultAssay(gse) <- "RNA"

myeloid <- subset(
  gse,
  subset = celltype_final == "Myeloid"
)

DefaultAssay(myeloid) <- "RNA"

cat("\n===== Myeloid cells =====\n")
print(table(myeloid$celltype_final))

cat("\n===== Progression in myeloid =====\n")
print(table(myeloid$progression))

# ------------------------------------------------------------
# 2. 重新标准化 + 高变基因 + scale
# ------------------------------------------------------------

myeloid <- NormalizeData(
  myeloid,
  normalization.method = "LogNormalize",
  scale.factor = 10000,
  verbose = FALSE
)

myeloid <- FindVariableFeatures(
  myeloid,
  selection.method = "vst",
  nfeatures = 3000,
  verbose = FALSE
)

myeloid <- ScaleData(
  myeloid,
  features = VariableFeatures(myeloid),
  verbose = FALSE
)

# ------------------------------------------------------------
# 3. PCA
# ------------------------------------------------------------

myeloid <- RunPCA(
  myeloid,
  features = VariableFeatures(myeloid),
  npcs = 50,
  verbose = FALSE
)

# 先看 PC 贡献，之后你把图发我，我帮你定 dims
p_elbow <- ElbowPlot(myeloid, ndims = 50) +
  ggtitle("Myeloid PCA elbow plot") +
  theme_classic(base_size = 14)

p_elbow




# ============================================================
# Myeloid subclustering: rerun with dims = 1:15
# lower resolution to avoid over-clustering
# ============================================================

library(Seurat)
library(dplyr)
library(ggplot2)
library(patchwork)

set.seed(123)

# 保留原 myeloid 对象，另建一个 dims15 版本，避免混乱
myeloid15 <- myeloid

use_dims <- 1:15

myeloid15 <- FindNeighbors(
  myeloid15,
  reduction = "pca",
  dims = use_dims,
  verbose = FALSE
)

myeloid15 <- FindClusters(
  myeloid15,
  resolution = c(0.05, 0.1, 0.15, 0.2, 0.25, 0.3),
  verbose = FALSE
)

myeloid15 <- RunUMAP(
  myeloid15,
  reduction = "pca",
  dims = use_dims,
  reduction.name = "umap.dims15",
  reduction.key = "UMAP15_",
  verbose = FALSE
)

# 看不同 resolution 分了多少群
res_cols <- c(
  "RNA_snn_res.0.05",
  "RNA_snn_res.0.1",
  "RNA_snn_res.0.15",
  "RNA_snn_res.0.2",
  "RNA_snn_res.0.25",
  "RNA_snn_res.0.3"
)

cat("\n===== Cluster numbers under dims 1:15 =====\n")
for (res in res_cols) {
  cat(res, ":", length(unique(myeloid15[[res]][, 1])), "clusters\n")
}






p005 <- DimPlot(
  myeloid15,
  reduction = "umap.dims15",
  group.by = "RNA_snn_res.0.05",
  label = TRUE,
  repel = TRUE
) + ggtitle("dims 1:15, res 0.05") + theme_classic(base_size = 13)
p005
p01 <- DimPlot(
  myeloid15,
  reduction = "umap.dims15",
  group.by = "RNA_snn_res.0.1",
  label = TRUE,
  repel = TRUE
) + ggtitle("dims 1:15, res 0.1") + theme_classic(base_size = 13)
p01
p015 <- DimPlot(
  myeloid15,
  reduction = "umap.dims15",
  group.by = "RNA_snn_res.0.15",
  label = TRUE,
  repel = TRUE
) + ggtitle("dims 1:15, res 0.15") + theme_classic(base_size = 13)
p015
p02 <- DimPlot(
  myeloid15,
  reduction = "umap.dims15",
  group.by = "RNA_snn_res.0.2",
  label = TRUE,
  repel = TRUE
) + ggtitle("dims 1:15, res 0.2") + theme_classic(base_size = 13)
p02
p025 <- DimPlot(
  myeloid15,
  reduction = "umap.dims15",
  group.by = "RNA_snn_res.0.25",
  label = TRUE,
  repel = TRUE
) + ggtitle("dims 1:15, res 0.25") + theme_classic(base_size = 13)

DimPlot(
  myeloid15,
  reduction = "umap.dims15",
  group.by = "progression",
  cols = c("Primary" = "#C9C7E2", "Recurrent" = "#B8DDDD")
) +
  ggtitle("Myeloid UMAP by progression, dims 1:15") +
  theme_classic(base_size = 14)













#选择dims=15;resolution=0.1

# ============================================================
# Myeloid annotation step
# Use dims 1:15, resolution 0.1
# ============================================================

library(Seurat)
library(dplyr)
library(ggplot2)
library(patchwork)

cluster_col <- "RNA_snn_res.0.1"
Idents(myeloid15) <- cluster_col

# ------------------------------------------------------------
# 1. 看最终选定聚类
# ------------------------------------------------------------

p_cluster <- DimPlot(
  myeloid15,
  reduction = "umap.dims15",
  group.by = cluster_col,
  label = TRUE,
  repel = TRUE
) +
  ggtitle("Myeloid subclusters: dims 1:15, res 0.1") +
  theme_classic(base_size = 14)

p_cluster

# ------------------------------------------------------------
# 2. 看每群细胞数，以及 Primary/Recurrent 构成
# ------------------------------------------------------------

cluster_count <- myeloid15@meta.data %>%
  count(cluster = .data[[cluster_col]], name = "n_cells") %>%
  arrange(as.numeric(as.character(cluster)))

print(cluster_count)

cluster_progression <- myeloid15@meta.data %>%
  count(cluster = .data[[cluster_col]], progression, name = "n") %>%
  group_by(cluster) %>%
  mutate(pct = n / sum(n) * 100) %>%
  ungroup() %>%
  arrange(as.numeric(as.character(cluster)), progression)

print(cluster_progression)






# ------------------------------------------------------------
# 5. 找每个 cluster 的 marker
# ------------------------------------------------------------

myeloid15_markers_res01 <- FindAllMarkers(
  myeloid15,
  assay = "RNA",
  only.pos = TRUE,
  min.pct = 0.25,
  logfc.threshold = 0.25
)

top20_res01 <- myeloid15_markers_res01 %>%
  group_by(cluster) %>%
  slice_max(order_by = avg_log2FC, n = 20) %>%
  ungroup()

print(top20_res01)

write.csv(
  myeloid15_markers_res01,
  file = "/home/sjq/GSE174554 30v30/results/tables/Myeloid_subcluster_dims15_res01_FindAllMarkers.csv",
  row.names = FALSE
)

write.csv(
  top20_res01,
  file = "/home/sjq/GSE174554 30v30/results/tables/Myeloid_subcluster_dims15_res01_top20_markers.csv",
  row.names = FALSE
)















# ============================================================
# Final myeloid annotation
# Exploratory four-class annotation (including Unknown) was removed from the submission version.
# The final three-class annotation used in the manuscript starts below.
# ============================================================

#现在把unknown并入巨噬，因为可排除其为小胶质和单核，像TAM
# ============================================================
# Re-draw myeloid annotation figures
# Merge previous Unknown clusters 4 and 7 into Macrophage/TAM-like
# Dims 1:15, resolution 0.1
# No saving; display only
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})

DefaultAssay(myeloid15) <- "RNA"

cluster_col <- "RNA_snn_res.0.1"
use_dims <- 1:15

# ------------------------------------------------------------
# 1. Updated annotation
# cluster 4 and 7 are merged into Macrophage/TAM-like
# ------------------------------------------------------------

myeloid_anno_new <- c(
  "0"  = "Macrophage/TAM-like",
  "1"  = "Microglia-like",
  "2"  = "Monocyte-like",
  "3"  = "Microglia-like",
  "4"  = "Macrophage/TAM-like",
  "5"  = "Macrophage/TAM-like",
  "6"  = "Macrophage/TAM-like",
  "7"  = "Macrophage/TAM-like",
  "8"  = "Monocyte-like",
  "9"  = "Microglia-like",
  "10" = "Monocyte-like"
)

myeloid15$myeloid_major_anno_new <- myeloid_anno_new[
  as.character(myeloid15[[cluster_col]][, 1])
]

myeloid15$myeloid_major_anno_new <- factor(
  myeloid15$myeloid_major_anno_new,
  levels = c(
    "Microglia-like",
    "Monocyte-like",
    "Macrophage/TAM-like"
  )
)

anno_cols_new <- c(
  "Microglia-like"        = "#8FB7C9",
  "Monocyte-like"         = "#E3A07B",
  "Macrophage/TAM-like"   = "#7FBF9B"
)

cat("\n===== Updated annotation counts =====\n")
print(table(myeloid15$myeloid_major_anno_new))

cat("\n===== Cluster to updated annotation =====\n")
print(
  myeloid15@meta.data %>%
    mutate(cluster = as.character(.data[[cluster_col]])) %>%
    count(cluster, myeloid_major_anno_new, name = "n_cells") %>%
    arrange(as.numeric(cluster)),
  row.names = FALSE
)

# ============================================================
# Figure 1. UMAP cluster plot
# ============================================================

p_umap_cluster_new <- DimPlot(
  myeloid15,
  reduction = "umap.dims15",
  group.by = cluster_col,
  label = TRUE,
  repel = TRUE,
  pt.size = 0.3
) +
  ggtitle("Myeloid subclusters: dims 1:15, res 0.1") +
  theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    legend.title = element_blank()
  )

print(p_umap_cluster_new)

# ============================================================
# Figure 2. UMAP updated annotation
# ============================================================

p_umap_anno_new <- DimPlot(
  myeloid15,
  reduction = "umap.dims15",
  group.by = "myeloid_major_anno_new",
  cols = anno_cols_new,
  label = TRUE,
  repel = TRUE,
  pt.size = 0.3
) +
  ggtitle("Broad myeloid annotation") +
  theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    legend.title = element_blank()
  )

print(p_umap_anno_new)

# ============================================================
# Figure 3. DotPlot
# Updated version:
# 1) Unknown merged into Macrophage/TAM-like
# 2) Remove DC control markers from main DotPlot
# 3) Use TAM-associated markers instead of macrophage-specific markers
# ============================================================

marker_groups <- list(
  "Microglia-like" = c(
    "P2RY12", "GPR34", "CX3CR1", "TMEM119"
  ),
  "Monocyte-like" = c(
    "VCAN", "S100A8", "S100A9", "FCN1", "IL1B", "PLAUR"
  ),
  "Macrophage/TAM-like" = c(
    "APOE", "C1QA", "C1QC", "SPP1", "TREM2", "GPNMB"
  )
)

features_all <- unlist(marker_groups, use.names = FALSE)
features_use <- features_all[features_all %in% rownames(myeloid15)]

marker_groups_use <- lapply(marker_groups, function(x) x[x %in% features_use])
marker_groups_use <- marker_groups_use[lengths(marker_groups_use) > 0]

# ------------------------------------------------------------
# 生成 DotPlot 数据
# ------------------------------------------------------------

p_dot_base <- DotPlot(
  myeloid15,
  features = features_use,
  assay = "RNA",
  group.by = "myeloid_major_anno_new",
  dot.scale = 6.5
)

df_dot <- p_dot_base$data

df_dot$features.plot <- factor(
  df_dot$features.plot,
  levels = features_use
)

df_dot$id <- factor(
  df_dot$id,
  levels = c(
    "Microglia-like",
    "Monocyte-like",
    "Macrophage/TAM-like"
  )
)

# ------------------------------------------------------------
# 分组分隔线和标题位置
# ------------------------------------------------------------

group_lengths <- sapply(marker_groups_use, length)
group_ends <- cumsum(group_lengths)
group_starts <- c(1, head(group_ends + 1, -1))
group_mids <- (group_starts + group_ends) / 2

sep_df <- data.frame(
  x = group_ends[-length(group_ends)] + 0.5
)

lab_df <- data.frame(
  label = names(marker_groups_use),
  x = group_mids
)

# ------------------------------------------------------------
# 画 DotPlot
# 点大小适中，避免过大遮挡
# ------------------------------------------------------------

p_dot_new <- ggplot(
  df_dot,
  aes(x = features.plot, y = id)
) +
  geom_point(
    aes(size = pct.exp, color = avg.exp.scaled),
    alpha = 0.95
  ) +
  scale_size(
    range = c(1.8, 8.5),
    name = "Percent Expressed"
  ) +
  scale_color_gradientn(
    colors = c("#F2F2F2", "#F4A582", "#B2182B"),
    name = "Average Expression"
  ) +
  geom_vline(
    data = sep_df,
    aes(xintercept = x),
    inherit.aes = FALSE,
    linetype = "dashed",
    linewidth = 0.45,
    color = "grey55"
  ) +
  annotate(
    "text",
    x = lab_df$x,
    y = 3.45,
    label = lab_df$label,
    fontface = "bold",
    size = 5
  ) +
  coord_cartesian(
    clip = "off",
    ylim = c(0.7, 3.55)
  ) +
  theme_classic(base_size = 13) +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      face = "bold",
      color = "black"
    ),
    axis.text.y = element_text(
      face = "bold",
      color = "black",
      size = 13
    ),
    axis.title.x = element_text(
      face = "bold",
      size = 18
    ),
    axis.title.y = element_text(
      face = "bold",
      size = 18
    ),
    plot.title = element_text(
      hjust = 0.5,
      face = "bold",
      size = 18
    ),
    legend.title = element_text(
      face = "bold",
      size = 11
    ),
    legend.text = element_text(size = 11),
    plot.margin = margin(t = 38, r = 20, b = 10, l = 10)
  ) +
  labs(
    title = "Focused markers for broad myeloid annotation",
    x = "Features",
    y = "Identity"
  )

print(p_dot_new)


# ============================================================
# Figure 4. UMAP FeaturePlot
# Keep the same genes as previous version for comparability
# ============================================================
feature_genes_main <- c(
  # Microglia-like
  "P2RY12", "GPR34", "CX3CR1",
  
  # Monocyte-like
  "VCAN", "S100A8", "PLAUR",
  
  # Macrophage/TAM-like / TAM-associated
  "APOE", "C1QA", "C1QC", "TREM2"
)

feature_genes_main <- feature_genes_main[
  feature_genes_main %in% rownames(myeloid15)
]

cat("\n===== FeaturePlot genes used =====\n")
print(feature_genes_main)
# 2. UMAP FeaturePlot
# ------------------------------------------------------------

p_umap_feature_list <- FeaturePlot(
  myeloid15,
  features = feature_genes_main,
  reduction = "umap.dims15",
  ncol = 5,
  min.cutoff = "q05",
  max.cutoff = "q95",
  order = TRUE,
  cols = c("#D9D9D9", "#3B4CC0"),
  combine = FALSE
)
p_umap_feature_list <- lapply(
  p_umap_feature_list,
  function(p) {
    p +
      theme_classic(base_size = 12) +
      theme(
        plot.title = element_text(
          hjust = 0.5,
          face = "bold",
          size = 16
        ),
        axis.title = element_text(
          face = "bold",
          size = 11
        ),
        axis.text = element_text(
          color = "black",
          size = 9
        ),
        legend.title = element_blank(),
        legend.text = element_text(size = 8)
      )
  }
)
p_umap_feature_main <- wrap_plots(
  p_umap_feature_list,
  ncol = 5
) +
  plot_annotation(
    title = "Feature expression for broad myeloid annotation on UMAP",
    theme = theme(
      plot.title = element_text(
        hjust = 0.5,
        face = "bold",
        size = 20
      )
    )
  )

print(p_umap_feature_main)

# ============================================================
# Figure 5. tSNE cluster plot
# ============================================================

set.seed(123)

if (!"tsne.dims15" %in% names(myeloid15@reductions)) {
  myeloid15 <- RunTSNE(
    myeloid15,
    reduction = "pca",
    dims = use_dims,
    reduction.name = "tsne.dims15",
    reduction.key = "tSNE15_",
    check_duplicates = FALSE
  )
}

p_tsne_cluster_new <- DimPlot(
  myeloid15,
  reduction = "tsne.dims15",
  group.by = cluster_col,
  label = TRUE,
  repel = TRUE,
  pt.size = 0.3
) +
  ggtitle("Myeloid subclusters on tSNE, res = 0.1") +
  theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    legend.title = element_blank()
  )

print(p_tsne_cluster_new)


# ============================================================
# Figure 6. tSNE updated annotation
# ============================================================

p_tsne_anno_new <- DimPlot(
  myeloid15,
  reduction = "tsne.dims15",
  group.by = "myeloid_major_anno_new",
  cols = anno_cols_new,
  label = TRUE,
  repel = TRUE,
  pt.size = 0.3
) +
  ggtitle("Broad myeloid annotation on tSNE") +
  theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    legend.title = element_blank()
  )

print(p_tsne_anno_new)





# tSNE FeaturePlot
# ------------------------------------------------------------

if (!"tsne.dims15" %in% names(myeloid15@reductions)) {
  set.seed(123)
  myeloid15 <- RunTSNE(
    myeloid15,
    reduction = "pca",
    dims = 1:15,
    reduction.name = "tsne.dims15",
    reduction.key = "tSNE15_",
    check_duplicates = FALSE
  )
}

p_tsne_feature_list <- FeaturePlot(
  myeloid15,
  features = feature_genes_main,
  reduction = "tsne.dims15",
  ncol = 5,
  min.cutoff = "q05",
  max.cutoff = "q95",
  order = TRUE,
  cols = c("#D9D9D9", "#3B4CC0"),
  combine = FALSE
)
p_tsne_feature_list <- lapply(
  p_tsne_feature_list,
  function(p) {
    p +
      theme_classic(base_size = 12) +
      theme(
        plot.title = element_text(
          hjust = 0.5,
          face = "bold",
          size = 16
        ),
        axis.title = element_text(
          face = "bold",
          size = 11
        ),
        axis.text = element_text(
          color = "black",
          size = 9
        ),
        legend.title = element_blank(),
        legend.text = element_text(size = 8)
      )
  }
)




p_tsne_feature_main <- wrap_plots(
  p_tsne_feature_list,
  ncol = 5
) +
  plot_annotation(
    title = "Feature expression for broad myeloid annotation on tSNE",
    theme = theme(
      plot.title = element_text(
        hjust = 0.5,
        face = "bold",
        size = 20
      )
    )
  )

print(p_tsne_feature_main)






# ============================================================
# Save current myeloid Seurat object
# Path: /home/sjq/GSE174554 30v30/results/rds
# ============================================================

rds_dir <- "/home/sjq/GSE174554 30v30/results/rds"

dir.create(
  rds_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

saveRDS(
  myeloid15,
  file = file.path(rds_dir, "GSE174554_myeloid_dims15_res01_final_annotated.rds")
)

cat("Saved myeloid RDS to:\n")
cat(file.path(rds_dir, "GSE174554_myeloid_dims15_res01_final_annotated.rds"), "\n")







