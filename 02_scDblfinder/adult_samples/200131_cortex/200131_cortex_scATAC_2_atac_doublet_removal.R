#!/usr/bin/env Rscript

library(Signac)
library(Seurat)
library(ggplot2)
library(patchwork)
library(AnnotationHub)
library(SingleCellExperiment)
library(scDblFinder)

# -------- Settings --------
base_path <- "/wynton/protected/group/loeb/srivishal/adult_kidney/cellranger_outputs"
sample_id <- "200131_cortex_scATAC_2_atac"
qc_rds_file <- file.path(base_path, sample_id, "outs", paste0(sample_id, "_qc_seurat_obj.rds"))
output_dir <- file.path(base_path, sample_id, "outs", "Scldoubletresults")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# -------- Load QCed Object --------
pbmc <- readRDS(qc_rds_file)

# -------- Quantile-Based QC --------
initial_cells <- ncol(pbmc)
blacklist_cutoff <- quantile(pbmc$blacklist_ratio, 0.99, na.rm = TRUE)
nucleosome_cutoff <- quantile(pbmc$nucleosome_signal, 0.99, na.rm = TRUE)
pbmc$log10_unique_fragments <- log10(pbmc$frequency_count)
seurat_obj <- subset(
  x = pbmc,
  subset =
    TSS.enrichment >= 3.5 &
    log10_unique_fragments >= 3.9
)

remaining_cells <- ncol(seurat_obj)
cat(sprintf("Cells before QC: %d\n", initial_cells))
cat(sprintf("Cells after QC:  %d\n", remaining_cells))

# -------- Doublet Detection --------
sce <- as.SingleCellExperiment(seurat_obj)
sce <- scDblFinder(sce, artificialDoublets = 1, aggregateFeatures = TRUE, nfeatures = 25, processing = "normFeatures")
seurat_obj$scDblFinder.class <- colData(sce)$scDblFinder.class

# -------- Dimensional Reduction --------
DefaultAssay(seurat_obj) <- "peaks"
seurat_obj <- RunTFIDF(seurat_obj)
seurat_obj <- FindTopFeatures(seurat_obj, min.cutoff = 5)
seurat_obj <- RunSVD(seurat_obj)
seurat_obj <- RunUMAP(seurat_obj, reduction = "lsi", dims = 2:30)

# -------- Save Output --------
doublets_umap <- DimPlot(seurat_obj, group.by = "scDblFinder.class") +
  ggtitle(paste("Doublets vs Singlets:", sample_id))

saveRDS(seurat_obj, file = file.path(output_dir, paste0(sample_id, "_with_doublets_new.rds")))
ggsave(
  filename = file.path(output_dir, paste0(sample_id, "_umap_with_doublets_new.pdf")),
  plot = doublets_umap, width = 6, height = 5
)



