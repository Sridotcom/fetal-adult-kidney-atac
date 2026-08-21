library(Seurat)
library(Signac)
library(edgeR)
library(preprocessCore)
library(ComplexHeatmap)

outdir <- "/wynton/group/loeb/srivishal/srivishal/full_atac_pipeline/09_peakcalling_kmeans/june_run_final"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)


obj <- readRDS("/wynton/group/loeb/srivishal/fetal_kidney/full_atac_pipeline/08.5_combining_objects/fetal_adult_combined_june.rds")


DefaultAssay(obj) <- "ATAC"
Idents(obj) <- obj$celltype_stage

pathToMacs2 <- "/wynton/home/loeb/srivishal/.conda/envs/macs2_env/bin/macs2"
peaks <- CallPeaks(obj, group.by = "celltype_stage", macs2.path = pathToMacs2)
saveRDS(peaks, file.path(outdir, "macs2_peaks_by_celltype_stage.rds"))


macs2_counts <- FeatureMatrix(
  fragments = Fragments(obj),
  features  = peaks,
  cells     = colnames(obj)
)

obj[["peaks_macs2"]] <- CreateChromatinAssay(
  counts    = macs2_counts,
  fragments = Fragments(obj)
)

DefaultAssay(obj) <- "peaks_macs2"

pseudobulk <- AggregateExpression(
  obj,
  assays        = "peaks_macs2",
  group.by      = "celltype_stage",
  return.seurat = FALSE
)

pseudobulk_mat <- as.matrix(pseudobulk$peaks_macs2)
saveRDS(pseudobulk_mat, file.path(outdir, "pseudobulk_peaks_unnorm_celltype_stage.rds"))


cpm_log <- cpm(pseudobulk_mat, log = TRUE, prior.count = 1)

lognorm <- normalize.quantiles(cpm_log)
colnames(lognorm) <- colnames(cpm_log)
rownames(lognorm) <- rownames(cpm_log)


colnames(lognorm) <- gsub("-fetal$", "_fetal", colnames(lognorm))
colnames(lognorm) <- gsub("-adult$", "_adult", colnames(lognorm))
colnames(lognorm) <- gsub("-", " ", colnames(lognorm))



ordered_celltypes <- c(
  "NPC_fetal",
  "Transitional Cell_fetal",

  "Podocytes_fetal",
  "Podocytes_adult",
  "PEC_adult",

  "PT_fetal",
  "PT_adult",

  "LOH_fetal",
  "Descending Limb_adult",
  "Ascending Limb_adult",

  "Immature DT_fetal",
  "DCT_fetal",
  "DTL_adult",

  "Ureteric Progenitor Cells_fetal",
  "Fetal Principal Cells_fetal",
  "Fetal Urothelial Cells_fetal",
  "Intercalated Cell_adult",

  "Stromal Cell_fetal",
  "Stromal Cell_adult",

  "Endothelial Cell_fetal",
  "Endothelial Cell_adult",

  "Immune Cell_fetal",
  "Myeloid Cells_adult",
  "Lymphocytes_adult"
)

missing <- ordered_celltypes[!ordered_celltypes %in% colnames(lognorm)]
if (length(missing) > 0) {
  cat("WARNING - these names don't match your matrix columns:\n")
  print(missing)
  stop("Fix column names in ordered_celltypes before proceeding.")
} else {
  cat("All column names matched successfully!\n")
}

lognorm_ordered <- lognorm[, ordered_celltypes]
saveRDS(lognorm_ordered, file.path(outdir, "pseudobulk_peaks_lognorm_ordered_celltype_stage.rds"))


set.seed(1234)
ks <- c(16, 20, 24, 28, 32)
kmeans_results <- list()

for (k in ks) {
  cat("Running k-means for k =", k, "\n")
  clust <- kmeans(lognorm_ordered, centers = k, nstart = 1000, iter.max = 200)
  kmeans_results[[paste0("k", k)]] <- clust
  saveRDS(clust, file.path(outdir, paste0("kmeans_k", k, "_celltype_stage.rds")))
}


for (k in ks) {
  clust <- kmeans_results[[paste0("k", k)]]
  pdf(file.path(outdir, paste0("heatmap_kmeans_k", k, "_celltype_stage.pdf")), width = 14, height = 12)
  H <- Heatmap(
    lognorm_ordered[order(clust$cluster), ],
    use_raster      = TRUE,
    show_row_names  = FALSE,
    cluster_rows    = FALSE,
    cluster_columns = FALSE,
    row_split       = clust$cluster[order(clust$cluster)],
    column_title    = paste0("K-means k=", k, " (celltype_stage)")
  )
  draw(H)
  dev.off()
  cat("Saved heatmap for k =", k, "\n")
}
