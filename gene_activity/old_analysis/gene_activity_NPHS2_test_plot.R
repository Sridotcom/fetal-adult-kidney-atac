suppressPackageStartupMessages({
  library(Seurat)
  library(Signac)
  library(GenomicRanges)
  library(ggplot2)
})

# Load ATAC object
obj <- readRDS("/wynton/protected/group/loeb/srivishal/srivishal/full_atac_pipeline/gene_activity/annotated_final_with_activity.rds")

# Set ACTIVITY as default assay
DefaultAssay(obj) <- "ACTIVITY"

# Check gene activity matrix
print(head(rownames(obj[["ACTIVITY"]])))
print(summary(GetAssayData(obj, layer = "data")["NPHS2", ]))  # <- use `layer`, not `slot`

# Generate and save the FeaturePlot (Seurat v5-compatible syntax)
pdf("/wynton/protected/group/loeb/srivishal/srivishal/full_atac_pipeline/gene_activity/test_plot_NPHS2.pdf", width = 6, height = 5)
FeaturePlot(obj, features = "NPHS2", reduction = "umap")  # `assay` is inferred from DefaultAssay
dev.off()

