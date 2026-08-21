library(Seurat)
library(ggplot2)
library(scDblFinder)

# Load Seurat object
seurat_obj <- readRDS("/wynton/protected/group/loeb/srivishal/adult_kidney/cellranger_outputs/adult_integrated_analysis_2025-07-20/03_integrated_clustered_noDbl.rds")
if ("scDblFinder.score" %in% colnames(seurat_obj@meta.data)) {
  score_range <- range(seurat_obj$scDblFinder.score, na.rm = TRUE)
  cat("Range of scDblFinder.score:\n")
  print(score_range)
} else {
  cat("scDblFinder.score not found in Seurat object metadata.\n")
}



DefaultAssay(seurat_obj) <- "ATAC"

sce <- as.SingleCellExperiment(seurat_obj)
sce <- scDblFinder(sce)
seurat_obj$scDblFinder.score <- colData(sce)$scDblFinder.score
# seurat_obj$log10_unique_fragments <- log10(seurat_obj$frequency_count)

# Doublet probability UMAP
doublet_umap <- FeaturePlot(seurat_obj, features = "scDblFinder.score", reduction = "umap") +
	ggtitle("Doublet Probability Before Further QC") +
	scale_color_gradient(low = "lightgrey", high = "blue")

# UNCOMENT OUT ALL OF THESE UMAPS, I just did it right now because I already created them
# TSS Enrichment UMAP

tss_umap <- FeaturePlot(seurat_obj, features = "TSS.enrichment", reduction = "umap") +
  ggtitle("TSS Enrichment") +
  scale_color_gradient(low = "lightgrey", high = "red")

# Unique Fragments
#p_unique_fragments_umap <- FeaturePlot(seurat_obj, features = "log10_unique_fragments", reduction = "umap") +
 # ggtitle("Unique Fragments") +
  #scale_color_gradient(low = "lightgrey", high = "red")

# Save plots
ggsave("/wynton/protected/group/loeb/srivishal/adult_kidney/cellranger_outputs/adult_integrated_analysis_2025-07-20/TSS_enrichment_umap_postQC.pdf", tss_umap, width = 6, height = 5)
# ggsave("/wynton/protected/group/loeb/srivishal/srivishal/full_atac_pipeline/integrated_analysis_2025-07-20/unique_fragments_umap_postQC.pdf", p_unique_fragments_umap, width = 6, height = 5)
ggsave("/wynton/protected/group/loeb/srivishal/adult_kidney/cellranger_outputs/adult_integrated_analysis_2025-07-20/doublet_probability_umap_pre_furtherQC.pdf", doublet_umap, width = 6, height = 5)
saveRDS(seurat_obj, "/wynton/protected/group/loeb/srivishal/adult_kidney/cellranger_outputs/adult_integrated_analysis_2025-07-20/merged_object_with_dbl_score.rds")
