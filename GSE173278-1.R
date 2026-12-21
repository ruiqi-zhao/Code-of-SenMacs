#setwd("D:\\衰老生信\\2v2(8v2)")
#pbmc<-readRDS("D:/衰老生信/2v2(8v2)/GBM2v2-SCT-umaptsne.rds")
library(Seurat)
library(dplyr)
pbmc.data <- Read10X(data.dir = "/home/sjq/GSE173278-2V2")
pbmc <- CreateSeuratObject(counts = pbmc.data, project = "pbmc",min.cells = 3, min.features = 200)

sample1= read.table("/home/sjq/GSE173278-2V2/2v2.csv", sep="\t", header = F)
sample1.1=as.vector(unlist(sample1))


group = c(rep("Primary", 4427), rep("Recurrent", length(sample1.1) - 4427))
names(group) <- sample1.1  # 设置细胞名为向量名

# 第三步：从 pbmc 中筛选细胞，并添加分组元数据
pbmc <- subset(pbmc, cells = sample1.1)
pbmc$group <- group[colnames(pbmc)] 



pbmc[["percent.mt"]] <- PercentageFeatureSet(pbmc, pattern = "^MT-") 
#鼠源的需要换成mt
head(pbmc@meta.data,5)
VlnPlot(pbmc, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3) 
#nFeature是基因数，counts是RNA数
plot1 <- FeatureScatter(pbmc, feature1 = "nCount_RNA", feature2 = "percent.mt")
plot2 <- FeatureScatter(pbmc, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
if(!require(patchwork))install.packages("patchwork")
CombinePlots(plots = list(plot1, plot2)) 


pbmc <- subset(pbmc, subset = nFeature_RNA > 200 & nFeature_RNA < 6500 & percent.mt < 2.5)   
ncol(pbmc@assays$RNA@layers$counts)







library(ggplot2)
library(Seurat)

# 设置 Seurat 对象的分组信息
Idents(pbmc) <- pbmc$group  # 设置分组信息为主标识

library(Seurat)
library(dplyr)






pbmc <- SCTransform(pbmc, verbose = FALSE) 

DefaultAssay(pbmc) <- "SCT"

pbmc <- RunPCA(pbmc, verbose = FALSE)
ElbowPlot(pbmc)
ElbowPlot(pbmc, ndims = 50)
pbmc <- RunUMAP(pbmc, dims = 1:15)
pbmc <- RunTSNE(pbmc, dims = 1:15)

pbmc <- FindNeighbors(pbmc, dims = 1:15)
pbmc <- FindClusters(pbmc, resolution = 0.1)

DimPlot(pbmc, reduction = "umap", label = TRUE)

DimPlot(pbmc, reduction = "tsne", label = TRUE)



markers <- FindAllMarkers(pbmc, min.pct = 0.25, logfc.threshold = 0.25)

# 按照 'cluster' 和 'avg_log2FC' 排序，选择每个聚类的前15个基因
top_markers <- markers %>%
  group_by(cluster) %>%
  top_n(20, wt = avg_log2FC) %>%
  ungroup()

# 查看结果
head(top_markers)

# 保存为 CSV 文件
write.csv(top_markers, "/home/sjq/GSE173278-2V2/top_20_markers.csv", row.names = FALSE)


FeaturePlot(pbmc, features = c("SOX2", "OLIG2", "CD44", "CHI3L1", "MKI67", "EGFR"),reduction = "tsne")

#展示美化TSNE图
adjusted_colors <- c(
  "#AFA2D5",  # Cluster 0 - lavender purple
  "#80B8D1",  # Cluster 1 - soft blue
  "#7DC3C2",  # Cluster 2 - turquoise
  "#88C9AA",  # Cluster 3 - mint green
  "#A2D37A",  # Cluster 4 - light lime
  "#C6DB72",  # Cluster 5 - yellow-green
  "#F3C762",  # Cluster 6 - warm amber （新增，柔和但醒目）
  "#D29BC0",  # Cluster 7 - pink-purple
  "#E07A5F"   # Cluster 8 - terracotta（新增，饱和橘棕色）
)

DimPlot(pbmc, reduction = "tsne", label = TRUE, cols = adjusted_colors) +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    legend.title = element_blank(),
    panel.grid = element_blank()
  ) 

#注释热图
library(Seurat)
library(dplyr)
library(ComplexHeatmap)
library(circlize)

pbmc$celltype_annotation <- plyr::mapvalues(
  pbmc$seurat_clusters,
  from = c("0",       "1",       "2",         "3",       "4",              "5",       "6",             "7",              "8"),
  to   = c("Tumor_0", "Tumor_1", "Myeloid",   "Tumor_3", "Oligodendrocyte", "Tumor_5", "Endothelial",   "Prol.tumor",     "Pericyte")
)

# 2. 颜色映射（每类名称唯一！）
celltype_colors <- structure(
  c(
    "#AFA2D5",  # Tumor_0
    "#80B8D1",  # Tumor_1
    "#7DC3C2",  # Myeloid
    "#88C9AA",  # Tumor_3
    "#A2D37A",  # Oligodendrocyte
    "#C6DB72",  # Tumor_5
    "#F3C762",  # Endothelial
    "#D29BC0",  # Prol.tumor
    "#E07A5F"   # Pericyte
  ),
  names = c(
    "Tumor_0", "Tumor_1", "Myeloid", "Tumor_3",
    "Oligodendrocyte", "Tumor_5", "Endothelial", "Prol.tumor", "Pericyte"
  )
)

# 3. 获取表达矩阵
pbmc <- ScaleData(pbmc, assay = "SCT")
available_genes <- rownames(GetAssayData(pbmc, slot = "scale.data", assay = "SCT"))
marker_genes <- intersect(unique(top_markers$gene), available_genes)
expr_mat <- GetAssayData(pbmc, slot = "scale.data", assay = "SCT")[marker_genes, ]
cell_anno <- pbmc$celltype_annotation
expr_mat <- expr_mat[, names(cell_anno)]

# 4. 设置显示的 marker gene 标签
labeled_genes <- c(
  # Tumor_0
  "PTPRZ1", "IGFBP2", "VEGFA",
  # Tumor_1
  "EGFR", "POSTN", "FABP7",
  # Myeloid
  "C1QA", "TYROBP", "CD74",
  # Tumor_3
  "BCAN", "GRIA2", "NRXN1",
  # Oligodendrocyte
  "PLP1", "MBP", "MOG",
  # Tumor_5
  "CHI3L2", "EGFR", "SLPI",
  # Endothelial
  "VWF", "CLDN5", "ESAM",
  # Prol.tumor
  "TOP2A", "MKI67", "CENPF",
  # Pericyte
  "ACTA2", "COL1A1", "TAGLN"
)
row_labels <- ifelse(rownames(expr_mat) %in% labeled_genes, rownames(expr_mat), "")

# 5. 热图颜色映射与注释
library(ComplexHeatmap)
library(circlize)
col_fun <- colorRamp2(c(-2.5, 0, 2.5), c("#4477AA", "#F7F7F7", "#CC6677"))

ha_top <- HeatmapAnnotation(
  CellType = cell_anno,
  col = list(CellType = celltype_colors),
  show_annotation_name = FALSE,
  gp = gpar(col = NA)
)

# 6. 构建热图
ht <- Heatmap(
  expr_mat,
  name = "Scaled\nExpression",
  col = col_fun,
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  show_column_names = FALSE,
  show_row_names = TRUE,
  row_names_gp = gpar(fontface = "italic", fontsize = 2.5),
  row_labels = row_labels,
  top_annotation = ha_top,
  column_split = factor(pbmc$celltype_annotation, levels = names(celltype_colors)),
  column_title = names(celltype_colors),
  column_title_gp = gpar(fontsize = 9, fontface = "bold"),
  column_title_rot = 45,
  column_title_side = "bottom",
  use_raster = FALSE
)
ht

#注释后的TSNE
library(ggplot2)
library(ggforce)  # 提供 geom_mark_ellipse()
library(ggplot2)

# 从最终 Seurat 对象中显式提取 t-SNE 坐标和细胞注释，避免依赖当前 R session 中预先存在的 tsne_df
tsne_df <- as.data.frame(Embeddings(pbmc, reduction = "tsne"))
tsne_df$celltype <- pbmc@meta.data[rownames(tsne_df), "celltype_annotation"]

tsne_df$celltype_plot <- as.character(tsne_df$celltype)
tsne_df$celltype_plot[tsne_df$celltype_plot %in% c("Tumor_0", "Tumor_1", "Tumor_3", "Tumor_5")] <- "Tumor"
tsne_df$celltype_plot <- factor(tsne_df$celltype_plot)

# 指定颜色（确保包含 Tumor）
celltype_colors <- c(
  "Tumor"           = "#B29DD9",   # 紫色肿瘤
  "Myeloid"         = "#7DC3C2",
  "Oligodendrocyte" = "#A2D37A",
  "Endothelial"     = "#F3C762",
  "Prol.tumor"      = "#D29BC0",
  "Pericyte"        = "#E07A5F"
)

# 绘图
ggplot(tsne_df, aes(x = tSNE_1, y = tSNE_2, color = celltype_plot)) +
  geom_point(size = 0.15, alpha = 0.8) +
  scale_color_manual(values = celltype_colors) +
  theme_minimal(base_size = 14) +
  theme(
    legend.title = element_blank(),
    plot.title = element_text(hjust = 0.5, face = "bold"),
    panel.grid = element_blank()
  ) +
  labs(title = "tSNE by Annotated Cell Types")
