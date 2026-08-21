library(Seurat)
library(ggplot2)
library(scDblFinder)
library(dplyr)

# Load merged Seurat object with doublet scores already added
seurat_obj <- readRDS("/wynton/protected/group/loeb/srivishal/srivishal/full_atac_pipeline/integrated_analysis_2025-07-20/merged_object_with_dbl_score.rds")

# Check necessary columns
stopifnot("scDblFinder.score" %in% colnames(seurat_obj@meta.data))
stopifnot("TSS.enrichment" %in% colnames(seurat_obj@meta.data))

# Quantile thresholds
tss_cutoff <- quantile(seurat_obj$TSS.enrichment, 0.01, na.rm = TRUE)  # Bottom 1%
dbl_cutoff <- quantile(seurat_obj$scDblFinder.score, 0.99, na.rm = TRUE)  # Top 1%

# Filter cells
cells_to_keep <- WhichCells(seurat_obj,
                            expression = TSS.enrichment > tss_cutoff &
                                         scDblFinder.score < dbl_cutoff)

filtered_obj <- subset(seurat_obj, cells = cells_to_keep)

# UMAPs post filtering
tss_umap <- FeaturePlot(filtered_obj, features = "TSS.enrichment", reduction = "umap") +
  ggtitle("TSS Enrichment After Filtering") +
  scale_color_gradient(low = "lightgrey", high = "red")

dbl_umap <- FeaturePlot(filtered_obj, features = "scDblFinder.score", reduction = "umap") +
  ggtitle("Doublet Score After Filtering") +
  scale_color_gradient(low = "lightgrey", high = "blue")

# Save plots
outdir <- "/wynton/protected/group/loeb/srivishal/srivishal/full_atac_pipeline/integrated_analysis_2025-07-20"

ggsave(file.path(outdir, "TSS_enrichment_umap_filtered.pdf"), tss_umap, width = 6, height = 5)
ggsave(file.path(outdir, "doublet_score_umap_filtered.pdf"), dbl_umap, width = 6, height = 5)

# Save filtered object
saveRDS(filtered_obj, file.path(outdir, "merged_object_filtered_postTSS_and_doublets.rds"))

