seurat_obj <- readRDS("/wynton/protected/group/loeb/srivishal/srivishal/full_atac_pipeline/gene_activity/annotated_with_doublet_scores.rds")
# Assume your Seurat object is named `seurat_obj`
# Replace "scDblFinder.score" with the actual column name if different

min_score <- min(seurat_obj$scDblFinder.score, na.rm = TRUE)
max_score <- max(seurat_obj$scDblFinder.score, na.rm = TRUE)

cat("Min score:", min_score, "\n")
cat("Max score:", max_score, "\n")

