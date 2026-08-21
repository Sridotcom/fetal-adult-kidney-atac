library(Seurat)
library(Signac)
library(ggplot2)

# 1) Reload saved objects
fetal_rna  <- readRDS("/wynton/protected/group/loeb/srivishal/srivishal/full_atac_pipeline/integrated_analysis_2025-07-20/gene_activity_output/Human_fetal_N_UE_snRNA-seq.Rds")
fetal_atac <- readRDS("/wynton/protected/group/loeb/srivishal/srivishal/full_atac_pipeline/integrated_analysis_2025-07-20/fetal_atac_labeled.rds")

# 2) Make sure plotting columns/reductions exist
stopifnot("integrated_snn_res.0.8" %in% colnames(fetal_rna@meta.data))

if (!"predicted.id" %in% colnames(fetal_atac@meta.data)) {
  stop("predicted.id not found in fetal_atac@meta.data — did the previous TransferData/AddMetaData run complete before saving?")
}

# If UMAP missing on ATAC, build from LSI
if (!"umap" %in% names(fetal_atac@reductions)) {
  stopifnot("lsi" %in% names(fetal_atac@reductions))
  set.seed(1234)
  fetal_atac <- FindNeighbors(fetal_atac, reduction = "lsi", dims = 2:30)
  fetal_atac <- RunUMAP(fetal_atac, reduction = "lsi", dims = 2:30)
}

# 3) Plots
plot_dir <- "/wynton/protected/group/loeb/srivishal/srivishal/full_atac_pipeline/integrated_analysis_2025-07-20/plots/rna_integration"
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

p1 <- DimPlot(fetal_rna, group.by = "integrated_snn_res.0.8", label = TRUE, repel = TRUE) +
  NoLegend() + ggtitle("scRNA-seq")

p2 <- DimPlot(fetal_atac, reduction = "umap", group.by = "predicted.id", label = TRUE, repel = TRUE) +
  NoLegend() + ggtitle("scATAC-seq")

ggsave(file.path(plot_dir, "fetal_rna_umap.pdf"), plot = p1, height = 6, width = 12)
ggsave(file.path(plot_dir, "fetal_atac_umap.pdf"), plot = p2, height = 6, width = 12)

