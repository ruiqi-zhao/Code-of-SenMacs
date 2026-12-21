suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(readr)
  library(ggplot2)
  library(patchwork)
})

set.seed(1234)

# ============================================================
# 0. 路径
# ============================================================

singlet_rds <- "/home/sjq/GSE174554 30v30/results/rds/GSE174554_after_QC_DoubletFinder_singlets_no_dimred.rds"

result_dir <- "/home/sjq/GSE174554 30v30/results"
table_dir <- file.path(result_dir, "tables")
rds_dir <- file.path(result_dir, "rds")
log_dir <- file.path(result_dir, "logs")

dir.create(table_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(rds_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(log_dir, showWarnings = FALSE, recursive = TRUE)

stopifnot(file.exists(singlet_rds))

# ============================================================
# 1. 读取对象
# ============================================================

gse <- readRDS(singlet_rds)

DefaultAssay(gse) <- "RNA"

gse$progression <- factor(gse$progression, levels = c("Primary", "Recurrent"))
gse$pair <- droplevels(factor(gse$pair))
gse$sample_uid <- droplevels(factor(gse$sample_uid))
gse$library_id <- droplevels(factor(gse$library_id))
gse$batch <- droplevels(factor(gse$batch))

# 确保没有旧降维聚类
gse@reductions <- list()
gse@graphs <- list()
gse@neighbors <- list()
gse@commands <- list()

old_cluster_cols <- grep(
  "^RNA_snn_res\\.|^SCT_snn_res\\.|^integrated_snn_res\\.|^seurat_clusters$|^cluster_res_",
  colnames(gse@meta.data),
  value = TRUE
)

if (length(old_cluster_cols) > 0) {
  gse@meta.data <- gse@meta.data[
    ,
    setdiff(colnames(gse@meta.data), old_cluster_cols),
    drop = FALSE
  ]
}

Idents(gse) <- "progression"

cat("Loaded singlet object:\n")
print(gse)

# ============================================================
# 2. 保存分析参数
# ============================================================

dims_use <- 1:15
main_resolution <- 0.2
all_resolutions <- c(0.1, 0.2, 0.4, 0.6, 0.8)

analysis_parameters <- tibble::tibble(
  parameter = c(
    "input_rds",
    "normalization",
    "scale_factor",
    "variable_feature_method",
    "n_variable_features",
    "scale_features",
    "n_pcs_calculated",
    "dims_used",
    "main_cluster_resolution",
    "all_cluster_resolutions",
    "batch_correction"
  ),
  value = c(
    singlet_rds,
    "LogNormalize",
    "10000",
    "vst",
    "2000",
    "variable features only",
    "50",
    paste(dims_use, collapse = ","),
    as.character(main_resolution),
    paste(all_resolutions, collapse = ","),
    "none"
  )
)

readr::write_csv(
  analysis_parameters,
  file.path(table_dir, "10_formal_Seurat_analysis_parameters.csv")
)

# ============================================================
# 3. Normalize / HVG / Scale / PCA
# ============================================================

gse <- NormalizeData(
  gse,
  normalization.method = "LogNormalize",
  scale.factor = 10000,
  verbose = TRUE
)

gse <- FindVariableFeatures(
  gse,
  selection.method = "vst",
  nfeatures = 2000,
  verbose = TRUE
)

variable_features <- tibble::tibble(
  rank = seq_along(VariableFeatures(gse)),
  gene = VariableFeatures(gse)
)

readr::write_csv(
  variable_features,
  file.path(table_dir, "11_variable_features_vst_2000.csv")
)

gse <- ScaleData(
  gse,
  features = VariableFeatures(gse),
  verbose = TRUE
)

gse <- RunPCA(
  gse,
  features = VariableFeatures(gse),
  npcs = 50,
  verbose = TRUE
)

# ============================================================
# 4. Neighbors / clusters / tSNE / UMAP
# ============================================================

gse <- FindNeighbors(
  gse,
  dims = dims_use,
  verbose = TRUE
)

gse <- FindClusters(
  gse,
  resolution = all_resolutions,
  verbose = TRUE
)

main_cluster_col <- paste0("RNA_snn_res.", main_resolution)

if (!main_cluster_col %in% colnames(gse@meta.data)) {
  stop("找不到主聚类列：", main_cluster_col)
}

gse$cluster_res_0.2 <- gse@meta.data[[main_cluster_col]]
Idents(gse) <- "cluster_res_0.2"

set.seed(1234)
gse <- RunTSNE(
  gse,
  dims = dims_use,
  reduction = "pca",
  check_duplicates = FALSE,
  verbose = TRUE
)

set.seed(1234)
gse <- RunUMAP(
  gse,
  dims = dims_use,
  reduction = "pca",
  verbose = TRUE
)

# ============================================================
# 5. 保存主 RDS
# ============================================================

main_rds <- file.path(
  rds_dir,
  "GSE174554_singlet_LogNorm_PCA15_cluster_tsne_umap.rds"
)

saveRDS(gse, main_rds)

cat("\nSaved main RDS:\n")
cat(main_rds, "\n")



suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})

rds_file <- "/home/sjq/GSE174554 30v30/results/rds/GSE174554_singlet_LogNorm_PCA15_cluster_tsne_umap.rds"

stopifnot(file.exists(rds_file))

gse <- readRDS(rds_file)

DefaultAssay(gse) <- "RNA"

gse$progression <- factor(gse$progression, levels = c("Primary", "Recurrent"))
gse$pair <- droplevels(factor(gse$pair))
gse$sample_uid <- droplevels(factor(gse$sample_uid))
gse$library_id <- droplevels(factor(gse$library_id))
gse$batch <- droplevels(factor(gse$batch))

Idents(gse) <- "cluster_res_0.2"

cat("Loaded object:\n")
print(gse)

cat("\nReductions:\n")
print(names(gse@reductions))

cat("\nCluster table:\n")
print(table(gse$cluster_res_0.2))




#画出过程中的图
p_elbow <- ElbowPlot(gse, ndims = 50)
print(p_elbow)


p_pca_progression <- DimPlot(
  gse,
  reduction = "pca",
  group.by = "progression",
  raster = FALSE
) +
  ggtitle("PCA by progression") +
  theme(plot.title = element_text(hjust = 0.5))

ggsave(
  filename = "/home/sjq/GSE174554 30v30/results/figures/PCA_progression.pdf",
  plot = p_pca_progression,
  width = 9,
  height = 6
)


p_qc_singlet <- VlnPlot(
  gse,
  features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
  group.by = "progression",
  pt.size = 0,
  ncol = 3
) 

print(p_qc_singlet)




library(Seurat)
library(ggplot2)

# 定义输出路径，自动创建文件夹
out_dir <- "/home/sjq/GSE174554 30v30/results/figures"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# 1. PCA batch
p_pca_batch <- DimPlot(
  gse,
  reduction = "pca",
  group.by = "batch",
  raster = FALSE
) +
  ggtitle("PCA by batch") +
  theme(plot.title = element_text(hjust = 0.5))

ggsave(
  filename = file.path(out_dir, "PCA_batch.pdf"),
  plot = p_pca_batch,
  width = 9,
  height = 6
)

# 2. tSNE cluster res0.2
p_tsne_cluster <- DimPlot(
  gse,
  reduction = "tsne",
  group.by = "cluster_res_0.2",
  label = TRUE,
  repel = TRUE,
  raster = FALSE
) +
  ggtitle("tSNE: clusters, res 0.2") +
  theme(plot.title = element_text(hjust = 0.5))

ggsave(
  filename = file.path(out_dir, "tSNE_cluster_res0.2.pdf"),
  plot = p_tsne_cluster,
  width = 9,
  height = 6
)

# 3. tSNE progression
p_tsne_progression <- DimPlot(
  gse,
  reduction = "tsne",
  group.by = "progression",
  raster = FALSE
) +
  ggtitle("tSNE by progression") +
  theme(plot.title = element_text(hjust = 0.5))

ggsave(
  filename = file.path(out_dir, "tSNE_progression.pdf"),
  plot = p_tsne_progression,
  width = 9,
  height = 6
)

# 4. UMAP cluster res0.2
p_umap_cluster <- DimPlot(
  gse,
  reduction = "umap",
  group.by = "cluster_res_0.2",
  label = TRUE,
  repel = TRUE,
  raster = FALSE
) +
  ggtitle("UMAP: clusters, res 0.2") +
  theme(plot.title = element_text(hjust = 0.5))

ggsave(
  filename = file.path(out_dir, "UMAP_cluster_res0.2.pdf"),
  plot = p_umap_cluster,
  width = 9,
  height = 6
)

# 5. UMAP progression
p_umap_progression <- DimPlot(
  gse,
  reduction = "umap",
  group.by = "progression",
  raster = FALSE
) +
  ggtitle("UMAP by progression") +
  theme(plot.title = element_text(hjust = 0.5))

ggsave(
  filename = file.path(out_dir, "UMAP_progression.pdf"),
  plot = p_umap_progression,
  width = 9,
  height = 6
)





table(gse$RNA_snn_res.0.1)
table(gse$RNA_snn_res.0.2)
table(gse$RNA_snn_res.0.4)


# 定义输出路径并自动创建文件夹
out_dir <- "/home/sjq/GSE174554 30v30/results/figures"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

if ("RNA_snn_res.0.1" %in% colnames(gse@meta.data)) {
  gse$cluster_res_0.1 <- gse@meta.data[["RNA_snn_res.0.1"]]
  
  # UMAP res0.1
  p_umap_01 <- DimPlot(
    gse,
    reduction = "umap",
    group.by = "cluster_res_0.1",
    label = TRUE,
    repel = TRUE,
    raster = FALSE
  ) +
    ggtitle("UMAP: clusters, res 0.1") +
    theme(plot.title = element_text(hjust = 0.5))
  
  ggsave(
    filename = file.path(out_dir, "UMAP_cluster_res0.1.pdf"),
    plot = p_umap_01,
    width = 9,
    height = 6
  )
  
  # tSNE res0.1
  p_tsne_01 <- DimPlot(
    gse,
    reduction = "tsne",
    group.by = "cluster_res_0.1",
    label = TRUE,
    repel = TRUE,
    raster = FALSE
  ) +
    ggtitle("tSNE: clusters, res 0.1") +
    theme(plot.title = element_text(hjust = 0.5))
  
  ggsave(
    filename = file.path(out_dir, "tSNE_cluster_res0.1.pdf"),
    plot = p_tsne_01,
    width = 9,
    height = 6
  )
}










gse$cluster_res_0.1 <- gse@meta.data[["RNA_snn_res.0.1"]]

gse$cluster_res_0.1 <- factor(
  gse$cluster_res_0.1,
  levels = sort(unique(as.numeric(as.character(gse$cluster_res_0.1))))
)

Idents(gse) <- "cluster_res_0.1"

cat("\n===== res 0.1 cluster sizes =====\n")
print(as.data.frame(table(gse$cluster_res_0.1)), row.names = FALSE)

table_dir <- "/home/sjq/GSE174554 30v30/results/tables"
rds_dir <- "/home/sjq/GSE174554 30v30/results/rds"

cluster_summary_01 <- gse@meta.data %>%
  tibble::as_tibble(rownames = "cell") %>%
  dplyr::count(cluster_res_0.1, name = "n_cells") %>%
  dplyr::mutate(
    pct_cells = n_cells / sum(n_cells) * 100
  ) %>%
  dplyr::arrange(as.numeric(as.character(cluster_res_0.1)))

cluster_by_progression_01 <- gse@meta.data %>%
  tibble::as_tibble(rownames = "cell") %>%
  dplyr::count(cluster_res_0.1, progression, name = "n_cells") %>%
  dplyr::group_by(cluster_res_0.1) %>%
  dplyr::mutate(
    pct_within_cluster = n_cells / sum(n_cells) * 100
  ) %>%
  dplyr::ungroup() %>%
  dplyr::arrange(as.numeric(as.character(cluster_res_0.1)), progression)

cluster_by_batch_01 <- gse@meta.data %>%
  tibble::as_tibble(rownames = "cell") %>%
  dplyr::count(cluster_res_0.1, batch, name = "n_cells") %>%
  dplyr::group_by(cluster_res_0.1) %>%
  dplyr::mutate(
    pct_within_cluster = n_cells / sum(n_cells) * 100
  ) %>%
  dplyr::ungroup() %>%
  dplyr::arrange(as.numeric(as.character(cluster_res_0.1)), batch)

readr::write_csv(
  cluster_summary_01,
  file.path(table_dir, "20_cluster_summary_res0.1.csv")
)

readr::write_csv(
  cluster_by_progression_01,
  file.path(table_dir, "21_cluster_by_progression_res0.1.csv")
)

readr::write_csv(
  cluster_by_batch_01,
  file.path(table_dir, "22_cluster_by_batch_res0.1.csv")
)

cat("\n===== cluster_summary_01 =====\n")
print(as.data.frame(cluster_summary_01), row.names = FALSE)

cat("\n===== cluster_by_progression_01 =====\n")
print(as.data.frame(cluster_by_progression_01), row.names = FALSE)

cat("\n===== cluster_by_batch_01 =====\n")
print(as.data.frame(cluster_by_batch_01), row.names = FALSE)





#开始计算高变基因
DefaultAssay(gse) <- "RNA"
Idents(gse) <- "cluster_res_0.1"

cluster_markers_01 <- FindAllMarkers(
  gse,
  only.pos = TRUE,
  test.use = "wilcox",
  min.pct = 0.25,
  logfc.threshold = 0.25
)

readr::write_csv(
  cluster_markers_01,
  file.path(table_dir, "30_FindAllMarkers_cluster_res0.1_all_positive_markers.csv")
)

cluster_top30_markers_01 <- cluster_markers_01 %>%
  dplyr::group_by(cluster) %>%
  dplyr::arrange(dplyr::desc(avg_log2FC), .by_group = TRUE) %>%
  dplyr::slice_head(n = 30) %>%
  dplyr::ungroup()

readr::write_csv(
  cluster_top30_markers_01,
  file.path(table_dir, "31_FindAllMarkers_cluster_res0.1_top30_by_avg_log2FC.csv")
)

cat("\n===== Top30 markers by cluster, res 0.1 =====\n")
print(as.data.frame(cluster_top30_markers_01), row.names = FALSE)














#看看不确定的群的情况

uncertain_clusters <- c("2", "5", "6", "7", "12", "13", "14")

if (!exists("cluster_top30_markers_01")) {
  cluster_top30_markers_01 <- readr::read_csv(
    "/home/sjq/GSE174554 30v30/results/tables/31_FindAllMarkers_cluster_res0.1_top30_by_avg_log2FC.csv",
    show_col_types = FALSE
  )
}

marker_df <- as.data.frame(cluster_top30_markers_01)

cat("Columns in marker table:\n")
print(colnames(marker_df))

if (!"gene" %in% colnames(marker_df)) {
  stop("marker 表里没有 gene 列，请先看 colnames(marker_df)")
}

marker_df$cluster_chr <- as.character(marker_df$cluster)
marker_df <- marker_df[marker_df$cluster_chr %in% uncertain_clusters, , drop = FALSE]

marker_df <- marker_df[order(
  as.numeric(marker_df$cluster_chr),
  -marker_df$avg_log2FC
), , drop = FALSE]

uncertain_top_markers <- do.call(
  rbind,
  lapply(split(marker_df, marker_df$cluster_chr), function(x) {
    data.frame(
      cluster = unique(x$cluster_chr),
      top20_genes = paste(head(x$gene, 20), collapse = ", "),
      stringsAsFactors = FALSE
    )
  })
)

uncertain_top_markers <- uncertain_top_markers[
  order(as.numeric(uncertain_top_markers$cluster)),
  ,
  drop = FALSE
]

cat("\n===== Top20 markers of uncertain clusters =====\n")
print(uncertain_top_markers, row.names = FALSE)



cluster_col <- "cluster_res_0.1"

marker_sets <- list(
  myeloid_core = c("PTPRC", "AIF1", "TYROBP", "FCER1G", "LST1", "CTSS"),
  myeloid_TAM = c("C1QA", "C1QB", "C1QC", "APOE", "MERTK", "SLC11A1", "MSR1", "CD68"),
  microglia = c("P2RY12", "CX3CR1", "TMEM119", "SALL1", "GPR34"),
  oligodendrocyte = c("MBP", "PLP1", "MOG", "MOBP", "CLDN11", "MAG", "TF"),
  OPC_like = c("PDGFRA", "CSPG4", "VCAN", "OLIG1", "OLIG2", "SOX10"),
  neuron_pan = c("RBFOX3", "RBFOX1", "SNAP25", "SYT1", "STMN2", "MAP2", "TUBB3"),
  neuron_excitatory = c("SLC17A7", "CAMK2A", "GRIA1", "GRIN2A"),
  neuron_inhibitory = c("GAD1", "GAD2", "SLC6A1", "DLX1", "DLX2"),
  tumor_glial = c("EGFR", "PTPRZ1", "SOX2", "NES", "IGFBP2", "TNC"),
  AC_like = c("GFAP", "AQP4", "SLC1A3", "MLC1", "S100B", "CST3"),
  OPC_tumor_like = c("OLIG1", "OLIG2", "PDGFRA", "OMG", "PLP1", "TNR"),
  NPC_like = c("SOX4", "SOX11", "DCX", "CD24", "DLL3", "STMN2", "STMN4"),
  MES_like = c("CHI3L1", "CD44", "VIM", "ANXA1", "ANXA2", "SERPINE1", "VEGFA"),
  ECM_stromal = c("COL1A1", "COL1A2", "COL3A1", "COL6A3", "FN1", "POSTN", "DCN", "LUM"),
  endothelial = c("PECAM1", "VWF", "CLDN5", "FLT1", "KDR"),
  pericyte = c("RGS5", "PDGFRB", "ACTA2", "MCAM"),
  T_cell = c("CD3D", "CD3E", "TRAC", "CD2", "IL7R", "CCL5"),
  cycling = c("MKI67", "TOP2A", "CENPF", "NUSAP1", "UBE2C")
)

calc_signature_scores_base <- function(obj, marker_sets, cluster_col, clusters = NULL) {
  all_genes <- unique(unlist(marker_sets))
  all_genes <- intersect(all_genes, rownames(obj))
  
  dat <- FetchData(obj, vars = c(cluster_col, all_genes))
  dat[[cluster_col]] <- as.character(dat[[cluster_col]])
  
  if (!is.null(clusters)) {
    dat <- dat[dat[[cluster_col]] %in% clusters, , drop = FALSE]
  }
  
  cluster_levels <- sort(unique(dat[[cluster_col]]))
  out_list <- list()
  
  k <- 1
  for (cl in cluster_levels) {
    x <- dat[dat[[cluster_col]] == cl, , drop = FALSE]
    
    for (sig in names(marker_sets)) {
      genes_use <- intersect(marker_sets[[sig]], colnames(x))
      
      if (length(genes_use) == 0) {
        score <- NA_real_
        pct_any <- NA_real_
        n_genes <- 0
      } else {
        mat <- as.matrix(x[, genes_use, drop = FALSE])
        score <- mean(rowMeans(mat, na.rm = TRUE), na.rm = TRUE)
        pct_any <- mean(rowSums(mat > 0, na.rm = TRUE) > 0, na.rm = TRUE) * 100
        n_genes <- length(genes_use)
      }
      
      out_list[[k]] <- data.frame(
        cluster = cl,
        signature = sig,
        n_genes_used = n_genes,
        score = score,
        pct_any_pos = pct_any,
        stringsAsFactors = FALSE
      )
      k <- k + 1
    }
  }
  
  out <- do.call(rbind, out_list)
  out <- out[order(as.numeric(out$cluster), -out$score), , drop = FALSE]
  out
}

signature_scores_uncertain <- calc_signature_scores_base(
  obj = gse,
  marker_sets = marker_sets,
  cluster_col = cluster_col,
  clusters = uncertain_clusters
)

cat("\n===== Top signatures for uncertain clusters =====\n")

top_sig_uncertain <- do.call(
  rbind,
  lapply(split(signature_scores_uncertain, signature_scores_uncertain$cluster), function(x) {
    x <- x[order(-x$score), , drop = FALSE]
    head(x, 8)
  })
)

options(OutDec = ".")
options(scipen = 999)

if (exists("strOptions", envir = baseenv())) {
  options(str = strOptions(strict.width = "no"))
}

cat("OutDec = ")
print(getOption("OutDec"))

cat("str option fixed\n")
print(as.data.frame(top_sig_uncertain), row.names = FALSE)




diagnostic_genes <- unique(c(
  "COL1A1", "COL1A2", "COL3A1", "COL6A3", "FN1", "POSTN", "DCN", "LUM",
  "CHI3L1", "CD44", "VIM", "ANXA1", "ANXA2", "SERPINE1", "VEGFA",
  "EGFR", "PTPRZ1", "SOX2", "NES", "IGFBP2", "TNC",
  "GFAP", "AQP4", "SLC1A3", "MLC1",
  "OLIG1", "OLIG2", "PDGFRA", "CSPG4", "VCAN",
  "SOX4", "SOX11", "DCX", "CD24", "DLL3", "STMN2", "STMN4",
  "RBFOX3", "RBFOX1", "SNAP25", "SYT1", "MAP2", "TUBB3",
  "SLC17A7", "CAMK2A", "GRIA1", "GRIN2A",
  "GAD1", "GAD2", "SLC6A1", "DLX1", "DLX2",
  "PTPRC", "AIF1", "TYROBP", "FCER1G", "LST1", "CTSS",
  "C1QA", "C1QB", "C1QC", "APOE", "MERTK", "SLC11A1", "MSR1", "CD68",
  "P2RY12", "CX3CR1", "TMEM119",
  "MBP", "PLP1", "MOG", "MOBP", "CLDN11",
  "CD3D", "TRAC", "PECAM1", "VWF", "RGS5", "PDGFRB"
))

diagnostic_genes_use <- intersect(diagnostic_genes, rownames(gse))

cells_uncertain <- rownames(gse@meta.data)[
  as.character(gse$cluster_res_0.1) %in% uncertain_clusters
]

gse_uncertain <- subset(gse, cells = cells_uncertain)

p_dot_uncertain <- DotPlot(
  gse_uncertain,
  features = diagnostic_genes_use,
  group.by = "cluster_res_0.1"
) +
  RotatedAxis() +
  ggtitle("Diagnostic markers for uncertain clusters")

print(p_dot_uncertain)






#画图看marker基因表达情况
options(warn = 0)
options(verbose = FALSE)
options(OutDec = ".")
options(scipen = 999)

graphics.off()
gc()

cat("warn = "); print(getOption("warn"))
cat("verbose = "); print(getOption("verbose"))
cat("OutDec = "); print(getOption("OutDec"))
result_dir <- "/home/sjq/GSE174554 30v30/results"
fig_dir <- file.path(result_dir, "figures")

temp_diag_fig_dir <- file.path(
  fig_dir,
  "TEMP_annotation_diagnostic_not_for_publication"
)

dir.create(temp_diag_fig_dir, recursive = TRUE, showWarnings = FALSE)

cat("TEMP diagnostic figures saved to:\n")
cat(temp_diag_fig_dir, "\n")

save_plot_manual <- function(p, filename_prefix, width = 10, height = 7, res = 220) {
  pdf_file <- file.path(temp_diag_fig_dir, paste0(filename_prefix, ".pdf"))
  png_file <- file.path(temp_diag_fig_dir, paste0(filename_prefix, ".png"))
  
  grDevices::pdf(pdf_file, width = width, height = height, onefile = TRUE)
  print(p)
  grDevices::dev.off()
  
  grDevices::png(
    filename = png_file,
    width = width,
    height = height,
    units = "in",
    res = res
  )
  print(p)
  grDevices::dev.off()
  
  cat("Saved:\n")
  cat(pdf_file, "\n")
  cat(png_file, "\n\n")
}



Seurat::DefaultAssay(gse) <- "RNA"

cluster_col <- "cluster_res_0.1"

if (!cluster_col %in% colnames(gse@meta.data)) {
  gse$cluster_res_0.1 <- as.character(gse@meta.data[["RNA_snn_res.0.1"]])
}

gse$cluster_res_0.1 <- factor(
  as.character(gse$cluster_res_0.1),
  levels = as.character(sort(as.numeric(unique(as.character(gse$cluster_res_0.1)))))
)

umap_df <- as.data.frame(Seurat::Embeddings(gse, reduction = "umap"))
colnames(umap_df)[1:2] <- c("UMAP_1", "UMAP_2")

umap_df$cell <- rownames(umap_df)
umap_df$cluster_res_0.1 <- as.character(gse@meta.data[umap_df$cell, "cluster_res_0.1"])
umap_df$progression <- as.character(gse@meta.data[umap_df$cell, "progression"])
umap_df$sample_uid <- as.character(gse@meta.data[umap_df$cell, "sample_uid"])

expr_mat <- Seurat::GetAssayData(gse, assay = "RNA", slot = "data")

cat("UMAP cells:", nrow(umap_df), "\n")
cat("Expression matrix cells:", ncol(expr_mat), "\n")


save_plot_manual <- function(p, filename_prefix, width = 10, height = 7, res = 220) {
  pdf_file <- file.path(temp_diag_fig_dir, paste0(filename_prefix, ".pdf"))
  png_file <- file.path(temp_diag_fig_dir, paste0(filename_prefix, ".png"))
  
  grDevices::pdf(pdf_file, width = width, height = height, onefile = TRUE)
  print(p)
  grDevices::dev.off()
  
  grDevices::png(
    filename = png_file,
    width = width,
    height = height,
    units = "in",
    res = res
  )
  print(p)
  grDevices::dev.off()
  
  cat("Saved:\n")
  cat(pdf_file, "\n")
  cat(png_file, "\n\n")
}
result_dir <- "/home/sjq/GSE174554 30v30/results"
fig_dir <- file.path(result_dir, "figures")

temp_diag_fig_dir <- file.path(
  fig_dir,
  "TEMP_annotation_diagnostic_not_for_publication"
)

dir.create(temp_diag_fig_dir, recursive = TRUE, showWarnings = FALSE)

cat("TEMP diagnostic figures saved to:\n")
cat(temp_diag_fig_dir, "\n")




genes_cluster5 <- c(
  "COL1A1", "COL1A2", "FN1", "POSTN",
  "CHI3L1", "CD44", "VIM", "SERPINE1",
  "EGFR", "PTPRZ1", "SOX2", "TNC"
)

p_feat_cluster5 <- make_feature_patchwork(
  obj_umap_df = umap_df,
  expr_mat = expr_mat,
  genes = genes_cluster5,
  ncol = 4,
  point_size = 0.04
)

save_plot_manual(
  p_feat_cluster5,
  filename_prefix = "TEMP_DIAG_FeaturePlot_cluster5_ECM_MES_tumor_markers",
  width = 14,
  height = 10
)


genes_neuron_diag <- c(
  "RBFOX3", "RBFOX1", "SNAP25", "SYT1",
  "STMN2", "MAP2", "SLC17A7", "GAD1",
  "SOX4", "SOX11", "DCX", "DLL3",
  "EGFR", "PTPRZ1", "SOX2", "TNC"
)

p_feat_neuron_diag <- make_feature_patchwork(
  obj_umap_df = umap_df,
  expr_mat = expr_mat,
  genes = genes_neuron_diag,
  ncol = 4,
  point_size = 0.04
)

save_plot_manual(
  p_feat_neuron_diag,
  filename_prefix = "TEMP_DIAG_FeaturePlot_neuron_vs_neuron_like_tumor_markers",
  width = 14,
  height = 14
)


genes_myeloid14_diag <- c(
  "PTPRC", "AIF1", "TYROBP", "FCER1G",
  "C1QA", "C1QB", "C1QC", "MERTK",
  "SLC11A1", "MSR1", "APOE", "CD68",
  "P2RY12", "CX3CR1", "TMEM119",
  "MBP", "PLP1", "MOG", "MOBP", "CLDN11"
)

p_feat_myeloid14_diag <- make_feature_patchwork(
  obj_umap_df = umap_df,
  expr_mat = expr_mat,
  genes = genes_myeloid14_diag,
  ncol = 4,
  point_size = 0.04
)

save_plot_manual(
  p_feat_myeloid14_diag,
  filename_prefix = "TEMP_DIAG_FeaturePlot_cluster2_14_myeloid_myelin_markers",
  width = 14,
  height = 15
)


uncertain_clusters <- c("2", "5", "6", "7", "12", "13", "14")

umap_uncertain_df <- umap_df[
  as.character(umap_df$cluster_res_0.1) %in% uncertain_clusters,
  ,
  drop = FALSE
]

p_umap_uncertain <- ggplot2::ggplot(
  umap_df,
  ggplot2::aes(x = UMAP_1, y = UMAP_2)
) +
  ggplot2::geom_point(color = "grey88", size = 0.05) +
  ggplot2::geom_point(
    data = umap_uncertain_df,
    ggplot2::aes(color = cluster_res_0.1),
    size = 0.12
  ) +
  ggplot2::theme_classic(base_size = 12) +
  ggplot2::ggtitle("TEMP diagnostic: uncertain clusters highlighted") +
  ggplot2::labs(color = "cluster")

save_plot_manual(
  p_umap_uncertain,
  filename_prefix = "TEMP_DIAG_UMAP_uncertain_clusters_highlighted_res0.1",
  width = 8,
  height = 7
)



cat("\nSaved TEMP diagnostic files:\n")
print(
  list.files(
    temp_diag_fig_dir,
    pattern = "^TEMP_DIAG_.*\\.(png|pdf)$",
    full.names = TRUE
  )
)

















#得到注释图

# ============================================================
# 1. 写入最终注释
# ============================================================

cluster_to_celltype <- c(
  "0"  = "Tumor",
  "1"  = "Oligodendrocyte",
  "2"  = "Myeloid",
  "3"  = "Tumor",
  "4"  = "Tumor",
  "5"  = "Mesenchymal",
  "6"  = "Neuron",
  "7"  = "Neuron",
  "8"  = "Tumor",
  "9"  = "Astrocyte",
  "10" = "Tumor",
  "11" = "T_cell",
  "12" = "Unknown",
  "13" = "Neuron",
  "14" = "Unknown"
)

gse$celltype_final <- unname(
  cluster_to_celltype[as.character(gse$cluster_res_0.1)]
)

gse$celltype_final <- factor(
  gse$celltype_final,
  levels = c(
    "Tumor",
    "Oligodendrocyte",
    "Myeloid",
    "Mesenchymal",
    "Astrocyte",
    "Neuron",
    "T_cell",
    "Unknown"
  )
)

cat("\n===== cluster -> final annotation =====\n")
print(table(gse$cluster_res_0.1, gse$celltype_final))

cat("\n===== final annotation counts =====\n")
print(table(gse$celltype_final))


# ============================================================
# 2. 定义配色
# Tumor 用你指定的 #AFA2D5
# 另外补两个不突兀的颜色：T_cell = #E6B98C, Unknown = #B8B8B8
# ============================================================

celltype_cols <- c(
  "Tumor"            = "#AFA2D5",
  "Oligodendrocyte"  = "#80B8D1",
  "Myeloid"          = "#7DC3C2",
  "Mesenchymal"      = "#88C9AA",
  "Astrocyte"        = "#C6DB72",
  "Neuron"           = "#D29BC0",
  "T_cell"           = "#E6B98C",
  "Unknown"          = "#B8B8B8"
)


# ============================================================
# 最终注释图使用下方修正版 UMAP / tSNE 绘图代码。
# 前一版重复绘图代码已从投稿版本中删除。
# ============================================================

# ============================================================
# 0. 修复当前 R 会话异常 options
# ============================================================

options(warn = 0)
options(verbose = FALSE)
options(OutDec = ".")
options(encoding = "native.enc")
options(scipen = 999)

if (exists("strOptions", envir = baseenv())) {
  options(str = strOptions(strict.width = "no"))
}

while (grDevices::dev.cur() > 1) {
  grDevices::dev.off()
}

gc()

cat("encoding = "); print(getOption("encoding"))
cat("warn = "); print(getOption("warn"))
cat("verbose = "); print(getOption("verbose"))
cat("OutDec = "); print(getOption("OutDec"))






# ============================================================
# 1. 重新生成最终 UMAP / tSNE 图，不显示，只保存
# ============================================================

fig_dir <- "/home/sjq/GSE174554 30v30/results/figures"
table_dir <- "/home/sjq/GSE174554 30v30/results/tables"
rds_dir <- "/home/sjq/GSE174554 30v30/results/rds"

dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(rds_dir, recursive = TRUE, showWarnings = FALSE)

make_reduction_df <- function(obj, reduction_name, group_col) {
  emb <- as.data.frame(Seurat::Embeddings(obj, reduction = reduction_name))
  colnames(emb)[1:2] <- c("dim_1", "dim_2")
  
  emb$cell <- rownames(emb)
  emb$celltype_final <- as.character(obj@meta.data[emb$cell, group_col])
  
  emb$celltype_final <- factor(
    emb$celltype_final,
    levels = levels(obj@meta.data[[group_col]])
  )
  
  emb
}

plot_reduction_manual <- function(df, title_text, xlab_text, ylab_text, cols_use) {
  ggplot2::ggplot(
    df,
    ggplot2::aes(x = dim_1, y = dim_2, color = celltype_final)
  ) +
    ggplot2::geom_point(size = 0.08, alpha = 0.85) +
    ggplot2::scale_color_manual(values = cols_use, drop = FALSE) +
    ggplot2::theme_classic(base_size = 16) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(hjust = 0.5, face = "bold"),
      axis.text = ggplot2::element_text(color = "black"),
      axis.title = ggplot2::element_text(color = "black"),
      legend.title = ggplot2::element_blank(),
      legend.text = ggplot2::element_text(size = 13),
      legend.key = ggplot2::element_blank()
    ) +
    ggplot2::guides(
      color = ggplot2::guide_legend(
        override.aes = list(size = 5, alpha = 1)
      )
    ) +
    ggplot2::labs(
      title = title_text,
      x = xlab_text,
      y = ylab_text
    )
}

save_plot_no_display <- function(p, file_prefix, width = 10, height = 8, dpi = 300) {
  pdf_file <- file.path(fig_dir, paste0(file_prefix, ".pdf"))
  png_file <- file.path(fig_dir, paste0(file_prefix, ".png"))
  
  grDevices::pdf(pdf_file, width = width, height = height, onefile = TRUE)
  print(p)
  grDevices::dev.off()
  
  grDevices::png(
    filename = png_file,
    width = width,
    height = height,
    units = "in",
    res = dpi
  )
  print(p)
  grDevices::dev.off()
  
  cat("Saved:\n")
  cat(pdf_file, "\n")
  cat(png_file, "\n\n")
}

umap_final_df <- make_reduction_df(
  obj = gse,
  reduction_name = "umap",
  group_col = "celltype_final"
)

p_umap_final <- plot_reduction_manual(
  df = umap_final_df,
  title_text = "UMAP - final annotation",
  xlab_text = "UMAP_1",
  ylab_text = "UMAP_2",
  cols_use = celltype_cols
)

save_plot_no_display(
  p = p_umap_final,
  file_prefix = "UMAP_final_annotation_res0.1_v2",
  width = 10,
  height = 8,
  dpi = 300
)

tsne_final_df <- make_reduction_df(
  obj = gse,
  reduction_name = "tsne",
  group_col = "celltype_final"
)

p_tsne_final <- plot_reduction_manual(
  df = tsne_final_df,
  title_text = "tSNE - final annotation",
  xlab_text = "tSNE_1",
  ylab_text = "tSNE_2",
  cols_use = celltype_cols
)

save_plot_no_display(
  p = p_tsne_final,
  file_prefix = "tSNE_final_annotation_res0.1_v2",
  width = 10,
  height = 8,
  dpi = 300
)




# ============================================================
# 2. 保存最终注释表，避免 write.csv encoding 报错
# ============================================================

annotation_table <- data.frame(
  cluster_res_0.1 = names(cluster_to_celltype),
  celltype_final = unname(cluster_to_celltype),
  stringsAsFactors = FALSE
)

utils::write.table(
  annotation_table,
  file = file.path(table_dir, "final_cluster_annotation_res0.1.csv"),
  sep = ",",
  row.names = FALSE,
  col.names = TRUE,
  quote = TRUE,
  fileEncoding = "UTF-8"
)

cell_annotation_table <- data.frame(
  cell = rownames(gse@meta.data),
  cluster_res_0.1 = as.character(gse$cluster_res_0.1),
  celltype_final = as.character(gse$celltype_final),
  stringsAsFactors = FALSE
)

utils::write.table(
  cell_annotation_table,
  file = file.path(table_dir, "cell_level_final_annotation_res0.1.csv"),
  sep = ",",
  row.names = FALSE,
  col.names = TRUE,
  quote = TRUE,
  fileEncoding = "UTF-8"
)

celltype_summary <- as.data.frame(table(gse$celltype_final), stringsAsFactors = FALSE)
colnames(celltype_summary) <- c("celltype_final", "n_cells")
celltype_summary$pct_cells <- celltype_summary$n_cells / sum(celltype_summary$n_cells) * 100

utils::write.table(
  celltype_summary,
  file = file.path(table_dir, "final_celltype_summary_res0.1.csv"),
  sep = ",",
  row.names = FALSE,
  col.names = TRUE,
  quote = TRUE,
  fileEncoding = "UTF-8"
)

cat("Tables saved:\n")
cat(file.path(table_dir, "final_cluster_annotation_res0.1.csv"), "\n")
cat(file.path(table_dir, "cell_level_final_annotation_res0.1.csv"), "\n")
cat(file.path(table_dir, "final_celltype_summary_res0.1.csv"), "\n")





# ============================================================
# 3. 保存最终注释 RDS，显式指定 connection encoding
# ============================================================

rds_file_final <- file.path(
  rds_dir,
  "GSE174554_singlet_res0.1_final_annotated.rds"
)

con <- gzfile(
  description = rds_file_final,
  open = "wb",
  encoding = "native.enc"
)

saveRDS(gse, file = con)
close(con)

cat("RDS saved:\n")
cat(rds_file_final, "\n")





















# ============================================================
# Final annotation single-cell heatmap
# Proportional downsampling + top30 marker genes
# 保存 PDF，不显示图
# ============================================================

options(warn = 0)
options(verbose = FALSE)
options(OutDec = ".")
options(encoding = "native.enc")
options(scipen = 999)

while (grDevices::dev.cur() > 1) {
  grDevices::dev.off()
}

fig_dir <- "/home/sjq/GSE174554 30v30/results/figures"
table_dir <- "/home/sjq/GSE174554 30v30/results/tables"

dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

# ============================================================
# 1. 确保最终注释存在
# ============================================================

cluster_to_celltype <- c(
  "0"  = "Tumor",
  "1"  = "Oligodendrocyte",
  "2"  = "Myeloid",
  "3"  = "Tumor",
  "4"  = "Tumor",
  "5"  = "Mesenchymal",
  "6"  = "Neuron",
  "7"  = "Neuron",
  "8"  = "Tumor",
  "9"  = "Astrocyte",
  "10" = "Tumor",
  "11" = "T_cell",
  "12" = "Unknown",
  "13" = "Neuron",
  "14" = "Unknown"
)

if (!"celltype_final" %in% colnames(gse@meta.data)) {
  gse$celltype_final <- unname(
    cluster_to_celltype[as.character(gse$cluster_res_0.1)]
  )
}

gse$celltype_final <- factor(
  as.character(gse$celltype_final),
  levels = c(
    "Tumor",
    "Oligodendrocyte",
    "Myeloid",
    "Mesenchymal",
    "Astrocyte",
    "Neuron",
    "T_cell",
    "Unknown"
  )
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

Seurat::DefaultAssay(gse) <- "RNA"
Seurat::Idents(gse) <- "celltype_final"

cat("Final celltype counts:\n")
print(table(gse$celltype_final))


# ============================================================
# 2. 按最终注释计算 marker
# marker 计算用全部细胞，不抽样
# 如果已经算过，就直接读取
# ============================================================

marker_all_file <- file.path(
  table_dir,
  "final_celltype_FindAllMarkers_all_positive_markers.csv"
)

if (file.exists(marker_all_file)) {
  
  final_celltype_markers <- utils::read.csv(
    marker_all_file,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  
} else {
  
  final_celltype_markers <- Seurat::FindAllMarkers(
    gse,
    only.pos = TRUE,
    test.use = "wilcox",
    min.pct = 0.20,
    logfc.threshold = 0.25
  )
  
  final_celltype_markers <- as.data.frame(final_celltype_markers)
  
  utils::write.table(
    final_celltype_markers,
    file = marker_all_file,
    sep = ",",
    row.names = FALSE,
    col.names = TRUE,
    quote = TRUE,
    fileEncoding = "UTF-8"
  )
}

cat("Marker table ready:\n")
cat(marker_all_file, "\n")


# ============================================================
# 3. 每类取 top30 marker genes
# Unknown 不参与 marker 行选择，但 Unknown 细胞仍可作为列展示
# ============================================================

celltypes_marker <- c(
  "Tumor",
  "Oligodendrocyte",
  "Myeloid",
  "Mesenchymal",
  "Astrocyte",
  "Neuron",
  "T_cell"
)

celltypes_columns <- c(
  "Tumor",
  "Oligodendrocyte",
  "Myeloid",
  "Mesenchymal",
  "Astrocyte",
  "Neuron",
  "T_cell",
  "Unknown"
)

top_n_per_celltype <- 30

logfc_col <- if ("avg_log2FC" %in% colnames(final_celltype_markers)) {
  "avg_log2FC"
} else if ("avg_logFC" %in% colnames(final_celltype_markers)) {
  "avg_logFC"
} else {
  stop("marker 表里没有 avg_log2FC 或 avg_logFC 列")
}

padj_col <- if ("p_val_adj" %in% colnames(final_celltype_markers)) {
  "p_val_adj"
} else {
  NA_character_
}

# ============================================================
# 4. 每类取 top30 marker
# 标注基因必须从该类 top30 中选择
# ============================================================

top_marker_list <- lapply(celltypes_marker, function(ct) {
  
  x <- final_celltype_markers[
    as.character(final_celltype_markers$cluster) == ct,
    ,
    drop = FALSE
  ]
  
  if (nrow(x) == 0) {
    return(character(0))
  }
  
  if (!is.na(padj_col)) {
    x <- x[order(-x[[logfc_col]], x[[padj_col]]), , drop = FALSE]
  } else {
    x <- x[order(-x[[logfc_col]]), , drop = FALSE]
  }
  
  x$gene <- as.character(x$gene)
  unique(head(x$gene, top_n_per_celltype))
})

names(top_marker_list) <- celltypes_marker

# 去掉表达矩阵中不存在的基因
top_marker_list <- lapply(top_marker_list, function(x) {
  intersect(unique(x), rownames(gse))
})

# 保存每类 top30 marker
top30_out <- do.call(
  rbind,
  lapply(names(top_marker_list), function(ct) {
    data.frame(
      celltype = ct,
      rank = seq_along(top_marker_list[[ct]]),
      gene = top_marker_list[[ct]],
      stringsAsFactors = FALSE
    )
  })
)

top30_file <- file.path(
  table_dir,
  "final_celltype_top30_markers_for_heatmap.csv"
)

utils::write.table(
  top30_out,
  file = top30_file,
  sep = ",",
  row.names = FALSE,
  col.names = TRUE,
  quote = TRUE,
  fileEncoding = "UTF-8"
)

cat("Saved top30 markers:\n")
cat(top30_file, "\n")






# ============================================================
# 5. 从 top30 里挑选 2-3 个最典型 marker 用于图上标注
# ============================================================

canonical_priority <- list(
  Tumor = c(
    "EGFR", "PTPRZ1", "IGFBP2", "VEGFA", "NRCAM", "LHFPL3", "SLC4A4"
  ),
  
  Oligodendrocyte = c(
    "MBP", "PLP1", "CLDN11", "TF", "PTGDS", "ST18", "MOBP", "MOG"
  ),
  
  Myeloid = c(
    "SLC11A1", "MERTK", "MSR1", "CD74", "INPP5D",
    "CSF2RA", "TBXAS1", "SRGN", "PLXDC2"
  ),
  
  Mesenchymal = c(
    "COL1A1", "COL1A2", "COL3A1", "FN1", "POSTN",
    "COL6A3", "MGP", "COL11A1"
  ),
  
  Astrocyte = c(
    "AQP4", "SLC1A2", "CLU", "APOE", "SPARCL1",
    "ATP1A2", "NTRK2"
  ),
  
  Neuron = c(
    "RBFOX1", "SYT1", "MYT1L", "CNTNAP2", "RIMS2",
    "CACNA1B", "RYR2", "KCNB2"
  ),
  
  T_cell = c(
    "CD247", "CD2", "TRAC", "ITK", "BCL11B",
    "SKAP1", "THEMIS", "IL7R", "CCL5"
  )
)

label_marker_list <- lapply(celltypes_marker, function(ct) {
  
  top30_ct <- top_marker_list[[ct]]
  priority_ct <- canonical_priority[[ct]]
  
  selected <- priority_ct[priority_ct %in% top30_ct]
  
  # 如果某类优先 marker 不足 3 个，就从 top30 前排补足
  if (length(selected) < 3) {
    selected <- unique(c(selected, top30_ct))
  }
  
  selected <- selected[seq_len(min(length(selected), 3))]
  selected
})

names(label_marker_list) <- celltypes_marker

label_marker_out <- do.call(
  rbind,
  lapply(names(label_marker_list), function(ct) {
    data.frame(
      celltype = ct,
      labeled_gene = label_marker_list[[ct]],
      stringsAsFactors = FALSE
    )
  })
)

label_marker_file <- file.path(
  table_dir,
  "final_celltype_labeled_markers_selected_from_top30.csv"
)

utils::write.table(
  label_marker_out,
  file = label_marker_file,
  sep = ",",
  row.names = FALSE,
  col.names = TRUE,
  quote = TRUE,
  fileEncoding = "UTF-8"
)

cat("\n===== Labeled markers selected from top30 =====\n")
print(label_marker_out, row.names = FALSE)

cat("\nSaved labeled marker table:\n")
cat(label_marker_file, "\n")


# ============================================================
# 6. 整理热图行基因顺序
# 每类 top30 marker 作为热图行
# 重复基因只保留第一次出现
# ============================================================

marker_order_df <- do.call(
  rbind,
  lapply(names(top_marker_list), function(ct) {
    data.frame(
      celltype_marker_source = ct,
      gene = top_marker_list[[ct]],
      stringsAsFactors = FALSE
    )
  })
)

marker_order_df <- marker_order_df[
  !duplicated(marker_order_df$gene),
  ,
  drop = FALSE
]

marker_order_df <- marker_order_df[
  marker_order_df$gene %in% rownames(gse),
  ,
  drop = FALSE
]

marker_genes <- marker_order_df$gene

labeled_genes <- unique(label_marker_out$labeled_gene)
labeled_genes <- intersect(labeled_genes, marker_genes)

cat("\nNumber of heatmap marker genes:\n")
print(length(marker_genes))

cat("\nFinal labeled genes:\n")
print(labeled_genes)






# ============================================================
# 7. 按真实细胞比例抽样用于热图展示
# marker 计算用全部细胞；这里只是为了画图
# ============================================================

set.seed(123)

total_cells_for_heatmap <- 12000
min_cells_per_type <- 50

meta_heat <- as.data.frame(gse@meta.data)
meta_heat$cell <- rownames(meta_heat)
meta_heat$celltype_final <- as.character(meta_heat$celltype_final)

meta_heat <- meta_heat[
  meta_heat$celltype_final %in% celltypes_columns,
  ,
  drop = FALSE
]

celltype_counts <- table(meta_heat$celltype_final)
celltype_counts <- celltype_counts[celltypes_columns]
celltype_counts[is.na(celltype_counts)] <- 0

target_n <- round(
  as.numeric(celltype_counts) / sum(as.numeric(celltype_counts)) *
    total_cells_for_heatmap
)

names(target_n) <- names(celltype_counts)

# 稀有群保证最少能看见，但仍保留总体比例关系
target_n <- ifelse(
  celltype_counts > 0 & target_n < min_cells_per_type,
  pmin(min_cells_per_type, as.numeric(celltype_counts)),
  target_n
)

target_n <- pmin(target_n, as.numeric(celltype_counts))
names(target_n) <- names(celltype_counts)

cat("\nOriginal cell counts:\n")
print(celltype_counts)

cat("\nTarget sampled cells for heatmap:\n")
print(target_n)

sampled_cells <- unlist(
  lapply(celltypes_columns, function(ct) {
    cells_ct <- meta_heat$cell[meta_heat$celltype_final == ct]
    cells_ct <- intersect(cells_ct, colnames(gse))
    
    n_ct <- target_n[ct]
    
    if (length(cells_ct) == 0 || is.na(n_ct) || n_ct <= 0) {
      return(character(0))
    }
    
    if (length(cells_ct) <= n_ct) {
      cells_ct
    } else {
      sample(cells_ct, n_ct)
    }
  }),
  use.names = FALSE
)

sampled_cells <- sampled_cells[!is.na(sampled_cells)]

cell_anno <- as.character(gse@meta.data[sampled_cells, "celltype_final"])
cell_anno <- factor(cell_anno, levels = celltypes_columns)

cell_order <- order(cell_anno)
sampled_cells <- sampled_cells[cell_order]
cell_anno <- cell_anno[cell_order]

cat("\nActual sampled cells:\n")
print(table(cell_anno))







# ============================================================
# 8. 提取表达矩阵并做 gene-wise z score
# ============================================================

expr_data <- Seurat::GetAssayData(
  gse,
  assay = "RNA",
  slot = "data"
)

expr_mat <- as.matrix(
  expr_data[marker_genes, sampled_cells, drop = FALSE]
)

expr_scaled <- t(scale(t(expr_mat)))

expr_scaled[is.na(expr_scaled)] <- 0
expr_scaled[expr_scaled > 2] <- 2
expr_scaled[expr_scaled < -2] <- -2

expr_scaled <- expr_scaled[marker_order_df$gene, , drop = FALSE]

row_split <- factor(
  marker_order_df$celltype_marker_source,
  levels = celltypes_marker
)

row_labels <- ifelse(
  rownames(expr_scaled) %in% labeled_genes,
  rownames(expr_scaled),
  ""
)



# ============================================================
# 9. 保存 ComplexHeatmap PDF
# 样式接近示例图
# ============================================================

col_fun <- circlize::colorRamp2(
  c(-2, 0, 2),
  c("#4477AA", "#F7F7F7", "#CC6677")
)

ha_top <- ComplexHeatmap::HeatmapAnnotation(
  CellType = cell_anno,
  col = list(CellType = celltype_cols[celltypes_columns]),
  show_annotation_name = FALSE,
  gp = grid::gpar(col = NA),
  annotation_height = grid::unit(3, "mm")
)

ht <- ComplexHeatmap::Heatmap(
  expr_scaled,
  name = "z score",
  col = col_fun,
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  show_column_names = FALSE,
  show_row_names = TRUE,
  row_labels = row_labels,
  row_names_side = "right",
  row_names_gp = grid::gpar(fontface = "italic", fontsize = 6),
  row_split = row_split,
  row_title = NULL,
  top_annotation = ha_top,
  column_split = cell_anno,
  column_title = NULL,
  column_gap = grid::unit(0.4, "mm"),
  row_gap = grid::unit(0.6, "mm"),
  use_raster = TRUE,
  raster_quality = 2,
  border = FALSE,
  heatmap_legend_param = list(
    title = "z score",
    title_gp = grid::gpar(fontsize = 8),
    labels_gp = grid::gpar(fontsize = 7),
    legend_height = grid::unit(22, "mm")
  )
)

heatmap_pdf <- file.path(
  fig_dir,
  "Heatmap_final_annotation_top30_markers_single_cell_proportional_res0.1.pdf"
)

grDevices::pdf(
  file = heatmap_pdf,
  width = 8,
  height = 7,
  onefile = TRUE
)

ComplexHeatmap::draw(
  ht,
  heatmap_legend_side = "right",
  annotation_legend_side = "bottom",
  merge_legends = FALSE
)

grDevices::dev.off()

cat("\nSaved heatmap PDF:\n")
cat(heatmap_pdf, "\n")





#以上是按比例抽样，总共展示了1.2万个细胞，而且图的排版有问题，以下要改进
# ============================================================
# 7. 使用全部细胞画热图（不抽样）
# ============================================================

all_cells <- colnames(gse)

meta_heat <- as.data.frame(gse@meta.data)
meta_heat$cell <- rownames(meta_heat)
meta_heat$celltype_final <- as.character(meta_heat$celltype_final)

# 只保留需要展示的细胞类型
meta_heat <- meta_heat[
  meta_heat$cell %in% all_cells &
    meta_heat$celltype_final %in% celltypes_columns,
  ,
  drop = FALSE
]

# 按 celltype 排序；如果你想在每个 celltype 内再按 cluster 排序，也一起加上
meta_heat$celltype_final <- factor(
  meta_heat$celltype_final,
  levels = celltypes_columns
)

meta_heat$cluster_res_0.1 <- as.character(meta_heat$cluster_res_0.1)

meta_heat <- meta_heat[order(meta_heat$celltype_final, meta_heat$cluster_res_0.1), , drop = FALSE]

all_cells_ordered <- meta_heat$cell
cell_anno <- meta_heat$celltype_final

cat("Total cells used in heatmap:", length(all_cells_ordered), "\n")
print(table(cell_anno))

# ============================================================
# 8. 提取表达矩阵并做 gene-wise z score
# ============================================================

expr_data <- Seurat::GetAssayData(
  gse,
  assay = "RNA",
  slot = "data"
)

marker_genes <- marker_order_df$gene
marker_genes <- marker_genes[marker_genes %in% rownames(expr_data)]

expr_mat <- as.matrix(
  expr_data[marker_genes, all_cells_ordered, drop = FALSE]
)

# 按基因做 z score
expr_scaled <- t(scale(t(expr_mat)))
expr_scaled[is.na(expr_scaled)] <- 0

# 截断，避免极端值影响颜色
expr_scaled[expr_scaled > 2] <- 2
expr_scaled[expr_scaled < -2] <- -2

# 行顺序按之前整理好的 marker 顺序
marker_order_df2 <- marker_order_df[marker_order_df$gene %in% rownames(expr_scaled), , drop = FALSE]
expr_scaled <- expr_scaled[marker_order_df2$gene, , drop = FALSE]

# 每个基因块按来源 celltype 分组
row_split <- factor(
  marker_order_df2$celltype_marker_source,
  levels = celltypes_marker
)

# 需要标注出来的代表性 marker
labeled_genes <- unique(label_marker_out$labeled_gene)
labeled_genes <- labeled_genes[labeled_genes %in% rownames(expr_scaled)]

# 这些基因在热图中的位置
mark_at <- match(labeled_genes, rownames(expr_scaled))
mark_at <- mark_at[!is.na(mark_at)]
mark_labels <- rownames(expr_scaled)[mark_at]

cat("Genes to label on heatmap:\n")
print(mark_labels)




# ============================================================
# 9. Heatmap 注释：上方 celltype 色条 + 右侧连线基因标注
# ============================================================

library(ComplexHeatmap)
library(circlize)
library(grid)

col_fun <- circlize::colorRamp2(
  c(-2, 0, 2),
  c("#4477AA", "#F7F7F7", "#CC6677")
)

# 顶部细胞类型色条
ha_top <- ComplexHeatmap::HeatmapAnnotation(
  CellType = cell_anno,
  col = list(CellType = celltype_cols[celltypes_columns]),
  show_annotation_name = FALSE,
  gp = grid::gpar(col = NA),
  annotation_height = grid::unit(3, "mm")
)

# 右侧基因标注：连线 + 基因名
row_anno_right <- ComplexHeatmap::rowAnnotation(
  marker_label = ComplexHeatmap::anno_mark(
    at = mark_at,
    labels = mark_labels,
    which = "row",
    side = "right",
    labels_gp = grid::gpar(fontsize = 10, fontface = "italic"),
    lines_gp = grid::gpar(lwd = 0.8),
    padding = grid::unit(1.5, "mm"),
    link_width = grid::unit(8, "mm"),
    link_height = grid::unit(3, "mm")
  ),
  width = grid::unit(35, "mm")
)



# ============================================================
# 10. 画最终热图（全部细胞）
# ============================================================

ht <- ComplexHeatmap::Heatmap(
  expr_scaled,
  name = "z score",
  col = col_fun,
  
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  
  show_row_names = FALSE,      # 不直接显示行名，改用右侧 anno_mark
  show_column_names = FALSE,
  
  row_split = row_split,
  row_title = NULL,
  row_gap = grid::unit(1, "mm"),
  
  column_split = cell_anno,
  column_title = NULL,
  column_gap = grid::unit(0.6, "mm"),
  
  top_annotation = ha_top,
  right_annotation = row_anno_right,
  
  use_raster = TRUE,
  raster_quality = 2,
  border = FALSE,
  
  heatmap_legend_param = list(
    title = "z score",
    title_gp = grid::gpar(fontsize = 12, fontface = "bold"),
    labels_gp = grid::gpar(fontsize = 10),
    legend_height = grid::unit(35, "mm")
  )
)

heatmap_pdf_full <- file.path(
  fig_dir,
  "Heatmap_final_annotation_top30_markers_ALL_cells_res0.1.pdf"
)

grDevices::pdf(
  file = heatmap_pdf_full,
  width = 12,
  height = 10,
  onefile = TRUE
)






# ============================================================
# 超大热图稳定保存版
# 全部细胞，不抽样
# 手动 raster 绘制，避免 ComplexHeatmap bitmap 报错
# ============================================================

options(warn = 0)
options(verbose = FALSE)
options(OutDec = ".")
options(encoding = "native.enc")
options(scipen = 999)

while (grDevices::dev.cur() > 1) {
  grDevices::dev.off()
}

# ============================================================
# 1. 准备热图颜色映射
# ============================================================

zlim <- c(-2, 2)

z_to_color <- function(z) {
  z <- pmax(pmin(z, zlim[2]), zlim[1])
  
  pal <- grDevices::colorRampPalette(
    c("#4477AA", "#F7F7F7", "#CC6677")
  )(256)
  
  idx <- round((z - zlim[1]) / diff(zlim) * 255) + 1
  idx[idx < 1] <- 1
  idx[idx > 256] <- 256
  
  pal[idx]
}

# expr_scaled: genes x cells
color_mat <- matrix(
  z_to_color(as.vector(expr_scaled)),
  nrow = nrow(expr_scaled),
  ncol = ncol(expr_scaled),
  dimnames = dimnames(expr_scaled)
)

# grid.raster 第一行在上方，所以不用翻转行
# 但为了确保视觉上第一个 marker group 在最上面，保持当前 row order


# ============================================================
# 2. 准备顶部 celltype 色条
# ============================================================

cell_anno_chr <- as.character(cell_anno)

top_col <- celltype_cols[cell_anno_chr]
top_col[is.na(top_col)] <- "#B8B8B8"

top_bar_mat <- matrix(
  top_col,
  nrow = 1,
  ncol = length(top_col)
)


# ============================================================
# 3. 准备列分割线位置
# ============================================================

celltype_run <- rle(cell_anno_chr)

col_group_lengths <- celltype_run$lengths
col_group_names <- celltype_run$values

col_group_ends <- cumsum(col_group_lengths)
col_group_starts <- c(1, head(col_group_ends, -1) + 1)

# 转成 npc 坐标，0-1
col_boundaries_npc <- col_group_ends[-length(col_group_ends)] / ncol(expr_scaled)


# ============================================================
# 4. 准备行分割线位置
# ============================================================

row_group_chr <- as.character(row_split)
row_run <- rle(row_group_chr)

row_group_lengths <- row_run$lengths
row_group_names <- row_run$values

row_group_ends <- cumsum(row_group_lengths)

# 注意 y 从上往下，所以边界坐标要转换
row_boundaries_npc <- 1 - row_group_ends[-length(row_group_ends)] / nrow(expr_scaled)


# ============================================================
# 5. 准备右侧 marker 连线坐标
# ============================================================

mark_at <- mark_at[!is.na(mark_at)]
mark_labels <- rownames(expr_scaled)[mark_at]

# y 坐标：第 i 行的中心
mark_y <- 1 - (mark_at - 0.5) / nrow(expr_scaled)

# 如果 label 很近，自动稍微错开
adjust_label_y <- function(y, min_gap = 0.025) {
  if (length(y) <= 1) return(y)
  
  ord <- order(y, decreasing = TRUE)
  y2 <- y[ord]
  
  for (i in 2:length(y2)) {
    if ((y2[i - 1] - y2[i]) < min_gap) {
      y2[i] <- y2[i - 1] - min_gap
    }
  }
  
  # 如果最下面小于0，整体往上挪
  if (min(y2) < 0.02) {
    y2 <- y2 + (0.02 - min(y2))
  }
  
  out <- y
  out[ord] <- y2
  out
}

label_y <- adjust_label_y(mark_y, min_gap = 0.022)


# ============================================================
# 6. 手动画图函数
# ============================================================

draw_large_heatmap_manual <- function(
    color_mat,
    top_bar_mat,
    celltype_cols,
    col_group_names,
    col_group_lengths,
    col_boundaries_npc,
    row_boundaries_npc,
    mark_y,
    label_y,
    mark_labels
) {
  
  grid::grid.newpage()
  
  # 主布局：左边热图，中间 marker 连线，右边图例
  lay <- grid::grid.layout(
    nrow = 2,
    ncol = 3,
    heights = grid::unit.c(grid::unit(0.25, "in"), grid::unit(1, "null")),
    widths = grid::unit.c(grid::unit(1, "null"), grid::unit(1.45, "in"), grid::unit(1.25, "in"))
  )
  
  grid::pushViewport(grid::viewport(layout = lay))
  
  # ----------------------------
  # 顶部 annotation bar
  # ----------------------------
  grid::pushViewport(grid::viewport(layout.pos.row = 1, layout.pos.col = 1))
  grid::grid.raster(
    top_bar_mat,
    width = grid::unit(1, "npc"),
    height = grid::unit(1, "npc"),
    interpolate = FALSE
  )
  grid::grid.rect(gp = grid::gpar(fill = NA, col = NA))
  grid::popViewport()
  
  # ----------------------------
  # 主热图
  # ----------------------------
  grid::pushViewport(grid::viewport(layout.pos.row = 2, layout.pos.col = 1))
  
  grid::grid.raster(
    color_mat,
    width = grid::unit(1, "npc"),
    height = grid::unit(1, "npc"),
    interpolate = FALSE
  )
  
  # 列分割线
  if (length(col_boundaries_npc) > 0) {
    for (x in col_boundaries_npc) {
      grid::grid.lines(
        x = grid::unit(c(x, x), "npc"),
        y = grid::unit(c(0, 1), "npc"),
        gp = grid::gpar(col = "white", lwd = 0.7)
      )
    }
  }
  
  # 行分割线
  if (length(row_boundaries_npc) > 0) {
    for (y in row_boundaries_npc) {
      grid::grid.lines(
        x = grid::unit(c(0, 1), "npc"),
        y = grid::unit(c(y, y), "npc"),
        gp = grid::gpar(col = "white", lwd = 0.7)
      )
    }
  }
  
  grid::popViewport()
  
  # ----------------------------
  # 右侧 marker 连线 + label
  # ----------------------------
  grid::pushViewport(grid::viewport(layout.pos.row = 2, layout.pos.col = 2))
  
  for (i in seq_along(mark_labels)) {
    grid::grid.lines(
      x = grid::unit(c(0, 0.35, 0.70), "npc"),
      y = grid::unit(c(mark_y[i], mark_y[i], label_y[i]), "npc"),
      gp = grid::gpar(col = "black", lwd = 0.7)
    )
    
    grid::grid.text(
      label = mark_labels[i],
      x = grid::unit(0.73, "npc"),
      y = grid::unit(label_y[i], "npc"),
      just = "left",
      gp = grid::gpar(fontsize = 9, fontface = "italic")
    )
  }
  
  grid::popViewport()
  
  # ----------------------------
  # 右侧 legend
  # ----------------------------
  grid::pushViewport(grid::viewport(layout.pos.row = 2, layout.pos.col = 3))
  
  # CellType legend
  y0 <- 0.95
  grid::grid.text(
    "CellType",
    x = grid::unit(0, "npc"),
    y = grid::unit(y0, "npc"),
    just = "left",
    gp = grid::gpar(fontsize = 11, fontface = "bold")
  )
  
  legend_names <- names(celltype_cols)
  legend_cols <- unname(celltype_cols)
  
  for (i in seq_along(legend_names)) {
    yy <- y0 - 0.045 * i
    grid::grid.rect(
      x = grid::unit(0.04, "npc"),
      y = grid::unit(yy, "npc"),
      width = grid::unit(0.055, "npc"),
      height = grid::unit(0.025, "npc"),
      just = "center",
      gp = grid::gpar(fill = legend_cols[i], col = NA)
    )
    grid::grid.text(
      legend_names[i],
      x = grid::unit(0.10, "npc"),
      y = grid::unit(yy, "npc"),
      just = "left",
      gp = grid::gpar(fontsize = 9)
    )
  }
  
  # z score legend
  z_title_y <- y0 - 0.045 * (length(legend_names) + 2)
  grid::grid.text(
    "z score",
    x = grid::unit(0, "npc"),
    y = grid::unit(z_title_y, "npc"),
    just = "left",
    gp = grid::gpar(fontsize = 10, fontface = "bold")
  )
  
  z_cols <- grDevices::colorRampPalette(
    c("#4477AA", "#F7F7F7", "#CC6677")
  )(100)
  
  z_mat <- matrix(rev(z_cols), ncol = 1)
  
  grid::grid.raster(
    z_mat,
    x = grid::unit(0.05, "npc"),
    y = grid::unit(z_title_y - 0.11, "npc"),
    width = grid::unit(0.06, "npc"),
    height = grid::unit(0.18, "npc"),
    interpolate = FALSE
  )
  
  grid::grid.text(
    "2",
    x = grid::unit(0.13, "npc"),
    y = grid::unit(z_title_y - 0.02, "npc"),
    just = "left",
    gp = grid::gpar(fontsize = 8)
  )
  grid::grid.text(
    "0",
    x = grid::unit(0.13, "npc"),
    y = grid::unit(z_title_y - 0.11, "npc"),
    just = "left",
    gp = grid::gpar(fontsize = 8)
  )
  grid::grid.text(
    "-2",
    x = grid::unit(0.13, "npc"),
    y = grid::unit(z_title_y - 0.20, "npc"),
    just = "left",
    gp = grid::gpar(fontsize = 8)
  )
  
  grid::popViewport()
  
  grid::popViewport()
}


# ============================================================
# 7. 保存 PDF
# ============================================================

heatmap_pdf_manual <- file.path(
  fig_dir,
  "Heatmap_final_annotation_top30_markers_ALL_cells_manualRaster_res0.1.pdf"
)

grDevices::pdf(
  file = heatmap_pdf_manual,
  width = 12,
  height = 8,
  onefile = TRUE
)

draw_large_heatmap_manual(
  color_mat = color_mat,
  top_bar_mat = top_bar_mat,
  celltype_cols = celltype_cols[celltypes_columns],
  col_group_names = col_group_names,
  col_group_lengths = col_group_lengths,
  col_boundaries_npc = col_boundaries_npc,
  row_boundaries_npc = row_boundaries_npc,
  mark_y = mark_y,
  label_y = label_y,
  mark_labels = mark_labels
)

grDevices::dev.off()

cat("Saved manual raster all-cell heatmap PDF:\n")
cat(heatmap_pdf_manual, "\n")



#右边基因显示不全，再改一下

# ============================================================
# 修正版：全部细胞 heatmap，右侧 marker label 不截断
# ============================================================

draw_large_heatmap_manual_v2 <- function(
    color_mat,
    top_bar_mat,
    celltype_cols,
    col_boundaries_npc,
    row_boundaries_npc,
    mark_y,
    label_y,
    mark_labels
) {
  
  grid::grid.newpage()
  
  # 三列：
  # 1 = heatmap 主体
  # 2 = 右侧 marker 连线 + 基因名
  # 3 = legend
  lay <- grid::grid.layout(
    nrow = 2,
    ncol = 3,
    heights = grid::unit.c(
      grid::unit(0.22, "in"),
      grid::unit(1, "null")
    ),
    widths = grid::unit.c(
      grid::unit(1, "null"),
      grid::unit(2.2, "in"),
      grid::unit(1.45, "in")
    )
  )
  
  grid::pushViewport(grid::viewport(layout = lay))
  
  # ----------------------------
  # 顶部 CellType 色条
  # ----------------------------
  grid::pushViewport(grid::viewport(layout.pos.row = 1, layout.pos.col = 1))
  grid::grid.raster(
    top_bar_mat,
    width = grid::unit(1, "npc"),
    height = grid::unit(1, "npc"),
    interpolate = FALSE
  )
  grid::popViewport()
  
  # ----------------------------
  # 主热图
  # ----------------------------
  grid::pushViewport(grid::viewport(layout.pos.row = 2, layout.pos.col = 1))
  
  grid::grid.raster(
    color_mat,
    width = grid::unit(1, "npc"),
    height = grid::unit(1, "npc"),
    interpolate = FALSE
  )
  
  # 列分割线
  if (length(col_boundaries_npc) > 0) {
    for (x in col_boundaries_npc) {
      grid::grid.lines(
        x = grid::unit(c(x, x), "npc"),
        y = grid::unit(c(0, 1), "npc"),
        gp = grid::gpar(col = "white", lwd = 0.7)
      )
    }
  }
  
  # 行分割线
  if (length(row_boundaries_npc) > 0) {
    for (y in row_boundaries_npc) {
      grid::grid.lines(
        x = grid::unit(c(0, 1), "npc"),
        y = grid::unit(c(y, y), "npc"),
        gp = grid::gpar(col = "white", lwd = 0.7)
      )
    }
  }
  
  grid::popViewport()
  
  # ----------------------------
  # 右侧 marker 连线 + 基因名
  # ----------------------------
  grid::pushViewport(grid::viewport(layout.pos.row = 2, layout.pos.col = 2))
  
  for (i in seq_along(mark_labels)) {
    
    # 线从热图右边界延伸出来
    grid::grid.lines(
      x = grid::unit(c(0.00, 0.26, 0.58), "npc"),
      y = grid::unit(c(mark_y[i], mark_y[i], label_y[i]), "npc"),
      gp = grid::gpar(col = "black", lwd = 0.6)
    )
    
    # 基因名，不要太靠右
    grid::grid.text(
      label = mark_labels[i],
      x = grid::unit(0.61, "npc"),
      y = grid::unit(label_y[i], "npc"),
      just = "left",
      gp = grid::gpar(
        fontsize = 8.5,
        fontface = "italic"
      )
    )
  }
  
  grid::popViewport()
  
  # ----------------------------
  # 右侧 legend
  # ----------------------------
  grid::pushViewport(grid::viewport(layout.pos.row = 2, layout.pos.col = 3))
  
  y0 <- 0.96
  
  grid::grid.text(
    "CellType",
    x = grid::unit(0.00, "npc"),
    y = grid::unit(y0, "npc"),
    just = "left",
    gp = grid::gpar(fontsize = 11, fontface = "bold")
  )
  
  legend_names <- names(celltype_cols)
  legend_cols <- unname(celltype_cols)
  
  for (i in seq_along(legend_names)) {
    yy <- y0 - 0.045 * i
    
    grid::grid.rect(
      x = grid::unit(0.05, "npc"),
      y = grid::unit(yy, "npc"),
      width = grid::unit(0.055, "npc"),
      height = grid::unit(0.025, "npc"),
      gp = grid::gpar(fill = legend_cols[i], col = NA)
    )
    
    grid::grid.text(
      legend_names[i],
      x = grid::unit(0.12, "npc"),
      y = grid::unit(yy, "npc"),
      just = "left",
      gp = grid::gpar(fontsize = 9)
    )
  }
  
  # z score legend
  z_title_y <- y0 - 0.045 * (length(legend_names) + 2)
  
  grid::grid.text(
    "z score",
    x = grid::unit(0.00, "npc"),
    y = grid::unit(z_title_y, "npc"),
    just = "left",
    gp = grid::gpar(fontsize = 10, fontface = "bold")
  )
  
  z_cols <- grDevices::colorRampPalette(
    c("#4477AA", "#F7F7F7", "#CC6677")
  )(100)
  
  z_mat <- matrix(rev(z_cols), ncol = 1)
  
  grid::grid.raster(
    z_mat,
    x = grid::unit(0.05, "npc"),
    y = grid::unit(z_title_y - 0.11, "npc"),
    width = grid::unit(0.06, "npc"),
    height = grid::unit(0.18, "npc"),
    interpolate = FALSE
  )
  
  grid::grid.text(
    "2",
    x = grid::unit(0.13, "npc"),
    y = grid::unit(z_title_y - 0.02, "npc"),
    just = "left",
    gp = grid::gpar(fontsize = 8)
  )
  
  grid::grid.text(
    "0",
    x = grid::unit(0.13, "npc"),
    y = grid::unit(z_title_y - 0.11, "npc"),
    just = "left",
    gp = grid::gpar(fontsize = 8)
  )
  
  grid::grid.text(
    "-2",
    x = grid::unit(0.13, "npc"),
    y = grid::unit(z_title_y - 0.20, "npc"),
    just = "left",
    gp = grid::gpar(fontsize = 8)
  )
  
  grid::popViewport()
  
  grid::popViewport()
}



# ============================================================
# 保存修正版 PDF
# ============================================================

heatmap_pdf_manual_v2 <- file.path(
  fig_dir,
  "Heatmap_final_annotation_top30_markers_ALL_cells_manualRaster_res0.1_v2.pdf"
)

grDevices::pdf(
  file = heatmap_pdf_manual_v2,
  width = 14,
  height = 8,
  onefile = TRUE
)

draw_large_heatmap_manual_v2(
  color_mat = color_mat,
  top_bar_mat = top_bar_mat,
  celltype_cols = celltype_cols[celltypes_columns],
  col_boundaries_npc = col_boundaries_npc,
  row_boundaries_npc = row_boundaries_npc,
  mark_y = mark_y,
  label_y = label_y,
  mark_labels = mark_labels
)

grDevices::dev.off()

cat("Saved fixed all-cell heatmap PDF:\n")
cat(heatmap_pdf_manual_v2, "\n")



















#画dotplot

# ============================================================
# 美化版 DotPlot（按 marker 所属细胞类型分组）
# ============================================================
# ============================================================
# 代表性 marker DotPlot（主推荐，发表友好版）
# ============================================================

library(Seurat)
library(ggplot2)
library(dplyr)

# -----------------------------
# 1. 设定细胞类型顺序与颜色
# -----------------------------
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

celltype_cols <- c(
  "Tumor"            = "#AFA2D5",
  "Oligodendrocyte"  = "#80B8D1",
  "Myeloid"          = "#7DC3C2",
  "Mesenchymal"      = "#88C9AA",
  "Astrocyte"        = "#C6DB72",
  "Neuron"           = "#D29BC0",
  "T_cell"           = "#E6B98C",
  "Unknown"          = "#B8B8B8"
)

gse$celltype_final <- factor(gse$celltype_final, levels = celltype_order)
Idents(gse) <- gse$celltype_final

# -----------------------------
# 2. 代表性 marker
# 建议都从你前面 FindAllMarkers 的 top marker 里挑
# -----------------------------
marker_list <- list(
  Tumor           = c("EGFR", "PTPRZ1", "IGFBP2"),
  Oligodendrocyte = c("MBP", "PLP1", "CLDN11"),
  Myeloid         = c("SLC11A1", "MERTK", "MSR1"),
  Mesenchymal     = c("COL1A1", "COL1A2", "COL3A1"),
  Astrocyte       = c("CLU", "SLC1A2", "AQP4"),
  Neuron          = c("RBFOX1", "SYT1", "MYT1L"),
  T_cell          = c("CD247", "CD2", "TRAC")
)

marker_vec <- unlist(marker_list, use.names = FALSE)
marker_vec <- unique(marker_vec)
marker_vec <- marker_vec[marker_vec %in% rownames(gse)]

# 为了控制显示顺序，按细胞类型顺序拼接
marker_ordered <- c(
  intersect(marker_list$Tumor, rownames(gse)),
  intersect(marker_list$Oligodendrocyte, rownames(gse)),
  intersect(marker_list$Myeloid, rownames(gse)),
  intersect(marker_list$Mesenchymal, rownames(gse)),
  intersect(marker_list$Astrocyte, rownames(gse)),
  intersect(marker_list$Neuron, rownames(gse)),
  intersect(marker_list$T_cell, rownames(gse))
)

# -----------------------------
# 3. 画 DotPlot
# -----------------------------
p_dot <- DotPlot(
  object = gse,
  features = marker_ordered,
  group.by = "celltype_final",
  cols = c("#F3F3F3", "#CC6677"),
  dot.scale = 7
) +
  coord_flip() +
  theme_classic(base_size = 13) +
  theme(
    axis.title = element_blank(),
    axis.text.x = element_text(size = 11, face = "bold", color = "black"),
    axis.text.y = element_text(size = 10, face = "italic", color = "black"),
    strip.background = element_blank(),
    legend.position = "right",
    legend.title = element_text(size = 10, face = "bold"),
    legend.text = element_text(size = 9),
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5)
  ) +
  ggtitle("Representative markers across final annotated cell types")

# -----------------------------
# 4. 保存
# -----------------------------
dotplot_pdf <- file.path(fig_dir, "Marker_DotPlot_representative_final_celltypes.pdf")

ggsave(dotplot_pdf, p_dot, width = 8.5, height = 7.5, useDingbats = FALSE)

cat("Saved:\n", dotplot_pdf, "\n")


# ============================================================
# 美化版 DotPlot（按 marker 所属细胞类型分组）
# ============================================================

library(ggplot2)
library(dplyr)

dot_df <- DotPlot(
  object = gse,
  features = marker_ordered,
  group.by = "celltype_final",
  cols = c("#F3F3F3", "#CC6677"),
  dot.scale = 7
)$data

# 给每个基因加上所属大类
gene_to_type <- data.frame(
  features.plot = unlist(marker_list, use.names = FALSE),
  marker_group = rep(names(marker_list), times = sapply(marker_list, length)),
  stringsAsFactors = FALSE
)

dot_df <- dplyr::left_join(dot_df, gene_to_type, by = "features.plot")

dot_df$features.plot <- factor(dot_df$features.plot, levels = rev(marker_ordered))
dot_df$id <- factor(dot_df$id, levels = celltype_order)

p_dot2 <- ggplot(dot_df, aes(x = id, y = features.plot)) +
  geom_point(aes(size = pct.exp, color = avg.exp.scaled)) +
  scale_color_gradient2(
    low = "#4477AA",
    mid = "#F7F7F7",
    high = "#CC6677",
    midpoint = 0,
    name = "Scaled\nexpression"
  ) +
  scale_size(range = c(1, 8), name = "% expressed") +
  theme_classic(base_size = 13) +
  theme(
    axis.title = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, face = "bold", color = "black"),
    axis.text.y = element_text(face = "italic", color = "black"),
    legend.position = "right",
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5)
  ) +
  ggtitle("Representative markers by cell type")

dotplot2_pdf <- file.path(fig_dir, "Marker_DotPlot_representative_final_celltypes_alt.pdf")

ggsave(dotplot2_pdf, p_dot2, width = 8.5, height = 7.5, useDingbats = FALSE)

cat("Saved:\n", dotplot2_pdf, "\n")









#用公认的marker画dotplot




# ============================================================
# Canonical marker validation DotPlot
# 用公认 marker 验证最终注释，不依赖右下角显示
# ============================================================

options(warn = 0)
options(verbose = FALSE)
options(OutDec = ".")
options(encoding = "native.enc")
options(scipen = 999)

while (grDevices::dev.cur() > 1) {
  grDevices::dev.off()
}

fig_dir <- "/home/sjq/GSE174554 30v30/results/figures"
table_dir <- "/home/sjq/GSE174554 30v30/results/tables"

dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

# ============================================================
# 1. 细胞类型顺序和颜色
# ============================================================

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

# ============================================================
# 2. 预定义 canonical marker panel
# 这些不是从 top30 中挑出来的，而是用于验证注释的公认 marker
# ============================================================

canonical_marker_list <- list(
  Tumor = c(
    "EGFR", "PTPRZ1", "SOX2", "IGFBP2", "TNC"
  ),
  
  Oligodendrocyte = c(
    "MBP", "PLP1", "MOG", "MOBP", "CLDN11"
  ),
  
  Myeloid = c(
    "PTPRC", "AIF1", "TYROBP", "C1QA", "C1QB", "C1QC",
    "MERTK", "SLC11A1", "MSR1"
  ),
  
  Mesenchymal = c(
    "COL1A1", "COL1A2", "COL3A1", "FN1", "POSTN", "VIM"
  ),
  
  Astrocyte = c(
    "AQP4", "SLC1A2", "SLC1A3", "CLU", "APOE", "GFAP"
  ),
  
  Neuron = c(
    "RBFOX1", "RBFOX3", "SNAP25", "SYT1", "MAP2", "STMN2"
  ),
  
  T_cell = c(
    "CD3D", "CD3E", "TRAC", "CD2", "CD247", "IL7R", "CCL5"
  )
)

canonical_marker_df <- do.call(
  rbind,
  lapply(names(canonical_marker_list), function(ct) {
    data.frame(
      expected_celltype = ct,
      gene = canonical_marker_list[[ct]],
      stringsAsFactors = FALSE
    )
  })
)

canonical_marker_df <- canonical_marker_df[
  canonical_marker_df$gene %in% rownames(gse),
  ,
  drop = FALSE
]

marker_ordered <- canonical_marker_df$gene

cat("Canonical markers used:\n")
print(canonical_marker_df, row.names = FALSE)

# ============================================================
# 3. 检查 canonical marker 是否进入对应 celltype top30
# ============================================================

if (!exists("top30_out")) {
  top30_file <- file.path(
    table_dir,
    "final_celltype_top30_markers_for_heatmap.csv"
  )
  
  if (file.exists(top30_file)) {
    top30_out <- utils::read.csv(
      top30_file,
      stringsAsFactors = FALSE,
      check.names = FALSE
    )
  } else {
    stop("没有找到 top30_out 或 top30_file，请先生成 final_celltype_top30_markers_for_heatmap.csv")
  }
}

canonical_marker_check <- merge(
  canonical_marker_df,
  top30_out[, c("celltype", "rank", "gene")],
  by = "gene",
  all.x = TRUE
)

canonical_marker_check$in_expected_top30 <- (
  canonical_marker_check$expected_celltype == canonical_marker_check$celltype
)

canonical_marker_check <- canonical_marker_check[
  order(
    match(canonical_marker_check$expected_celltype, names(canonical_marker_list)),
    canonical_marker_check$gene
  ),
  ,
  drop = FALSE
]

canonical_marker_check_file <- file.path(
  table_dir,
  "canonical_marker_validation_in_top30_check.csv"
)

utils::write.table(
  canonical_marker_check,
  file = canonical_marker_check_file,
  sep = ",",
  row.names = FALSE,
  col.names = TRUE,
  quote = TRUE,
  fileEncoding = "UTF-8"
)

cat("Saved canonical marker top30 check:\n")
cat(canonical_marker_check_file, "\n")

# ============================================================
# 4. 手动计算 DotPlot 数据
# 平均表达 + 阳性比例
# ============================================================

expr_data <- Seurat::GetAssayData(
  gse,
  assay = "RNA",
  slot = "data"
)

celltype_vec <- as.character(gse$celltype_final)
names(celltype_vec) <- colnames(gse)

dot_list <- list()
k <- 1

for (ct in celltype_order) {
  
  cells_ct <- names(celltype_vec)[celltype_vec == ct]
  cells_ct <- intersect(cells_ct, colnames(expr_data))
  
  if (length(cells_ct) == 0) {
    next
  }
  
  for (gene in marker_ordered) {
    
    x <- as.numeric(expr_data[gene, cells_ct])
    
    dot_list[[k]] <- data.frame(
      celltype = ct,
      gene = gene,
      avg_exp = mean(x, na.rm = TRUE),
      pct_exp = mean(x > 0, na.rm = TRUE) * 100,
      stringsAsFactors = FALSE
    )
    
    k <- k + 1
  }
}

dot_df <- do.call(rbind, dot_list)

# 每个 gene 在所有 celltype 中 scale，避免表达量尺度差异
dot_df$avg_exp_scaled <- NA_real_

for (gene in unique(dot_df$gene)) {
  idx <- dot_df$gene == gene
  z <- scale(dot_df$avg_exp[idx])
  z <- as.numeric(z)
  z[is.na(z)] <- 0
  z[z > 2] <- 2
  z[z < -1] <- -1
  dot_df$avg_exp_scaled[idx] <- z
}

dot_df <- merge(
  dot_df,
  canonical_marker_df,
  by = "gene",
  all.x = TRUE
)

dot_df$celltype <- factor(dot_df$celltype, levels = celltype_order)
dot_df$gene <- factor(dot_df$gene, levels = rev(marker_ordered))
dot_df$expected_celltype <- factor(
  dot_df$expected_celltype,
  levels = names(canonical_marker_list)
)

dot_data_file <- file.path(
  table_dir,
  "canonical_marker_validation_dotplot_data.csv"
)

utils::write.table(
  dot_df,
  file = dot_data_file,
  sep = ",",
  row.names = FALSE,
  col.names = TRUE,
  quote = TRUE,
  fileEncoding = "UTF-8"
)

cat("Saved DotPlot data:\n")
cat(dot_data_file, "\n")

# ============================================================
# 5. 美化版 canonical marker DotPlot
# ============================================================

p_canonical_dot <- ggplot2::ggplot(
  dot_df,
  ggplot2::aes(x = celltype, y = gene)
) +
  ggplot2::geom_point(
    ggplot2::aes(size = pct_exp, color = avg_exp_scaled),
    alpha = 0.95
  ) +
  ggplot2::scale_color_gradient2(
    low = "#4477AA",
    mid = "#F7F7F7",
    high = "#CC6677",
    midpoint = 0,
    limits = c(-1, 2),
    name = "Scaled\nexpression"
  ) +
  ggplot2::scale_size(
    range = c(0.3, 7.5),
    limits = c(0, 100),
    breaks = c(0, 25, 50, 75),
    name = "% expressed"
  ) +
  ggplot2::facet_grid(
    expected_celltype ~ .,
    scales = "free_y",
    space = "free_y",
    switch = "y"
  ) +
  ggplot2::theme_classic(base_size = 13) +
  ggplot2::theme(
    axis.title = ggplot2::element_blank(),
    axis.text.x = ggplot2::element_text(
      angle = 45,
      hjust = 1,
      vjust = 1,
      color = "black",
      face = "bold",
      size = 10
    ),
    axis.text.y = ggplot2::element_text(
      color = "black",
      face = "italic",
      size = 9
    ),
    strip.placement = "outside",
    strip.background = ggplot2::element_blank(),
    strip.text.y.left = ggplot2::element_text(
      angle = 0,
      face = "bold",
      size = 10
    ),
    panel.spacing.y = grid::unit(0.8, "lines"),
    legend.position = "right",
    legend.title = ggplot2::element_text(size = 10, face = "bold"),
    legend.text = ggplot2::element_text(size = 9),
    plot.title = ggplot2::element_text(
      hjust = 0.5,
      face = "bold",
      size = 16
    )
  ) +
  ggplot2::ggtitle("Canonical marker validation of final cell annotations")

# ============================================================
# 6. 保存，不显示
# ============================================================

canonical_dot_pdf <- file.path(
  fig_dir,
  "Marker_DotPlot_canonical_validation_final_celltypes.pdf"
)

canonical_dot_png <- file.path(
  fig_dir,
  "Marker_DotPlot_canonical_validation_final_celltypes.png"
)

grDevices::pdf(
  file = canonical_dot_pdf,
  width = 9,
  height = 9.5,
  onefile = TRUE
)
print(p_canonical_dot)
grDevices::dev.off()

grDevices::png(
  filename = canonical_dot_png,
  width = 9,
  height = 9.5,
  units = "in",
  res = 300
)
print(p_canonical_dot)
grDevices::dev.off()

cat("Saved canonical validation DotPlot:\n")
cat(canonical_dot_pdf, "\n")
cat(canonical_dot_png, "\n")