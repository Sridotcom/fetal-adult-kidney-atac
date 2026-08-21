library(ComplexHeatmap)

# ---------------------------------------------------------------
# Use existing output from final_run_2

outdir <- "/wynton/group/loeb/srivishal/fetal_kidney/full_atac_pipeline/09_peakcalling_kmeans/june_run_final"

mcdir <- file.path(outdir, "meancentered_analysis")
dir.create(mcdir, recursive = TRUE, showWarnings = FALSE)

# Load already-created ordered log-normalized pseudobulk matrix
lognorm_ordered <- readRDS(file.path(outdir, "pseudobulk_peaks_lognorm_ordered_celltype_stage.rds"))

cat("Loaded matrix:", nrow(lognorm_ordered), "peaks x", ncol(lognorm_ordered), "celltype_stage groups\n")

# ---------------------------------------------------------------
# Mean-center each peak/row

row_means <- rowMeans(lognorm_ordered)
centered_mat <- lognorm_ordered - row_means

saveRDS(centered_mat, file.path(mcdir, "pseudobulk_peaks_meancentered_celltype_stage.rds"))
write.csv(
  as.data.frame(centered_mat),
  file.path(mcdir, "pseudobulk_peaks_meancentered_celltype_stage.csv")
)

cat("Mean-centered matrix dimensions:", nrow(centered_mat), "peaks x", ncol(centered_mat), "cell types\n")
cat("Value range:", round(min(centered_mat), 2), "to", round(max(centered_mat), 2), "\n")
cat("Mean of row means should be ~0:", round(mean(rowMeans(centered_mat)), 6), "\n\n")

# ---------------------------------------------------------------
# K-means clustering on mean-centered matrix

set.seed(1234)

ks <- c(16, 20, 24, 28, 32)
kmeans_results <- list()

for (k in ks) {
  cat("Running mean-centered k-means for k =", k, "\n")

  clust <- kmeans(centered_mat, centers = k, nstart = 1000, iter.max = 200)
  kmeans_results[[paste0("k", k)]] <- clust

  saveRDS(
    clust,
    file.path(mcdir, paste0("kmeans_meancentered_k", k, "_celltype_stage.rds"))
  )

  # Heatmap
  pdf(
    file.path(mcdir, paste0("heatmap_kmeans_meancentered_k", k, "_celltype_stage.pdf")),
    width = 14,
    height = 12
  )

  H <- Heatmap(
    centered_mat[order(clust$cluster), ],
    use_raster      = TRUE,
    show_row_names  = FALSE,
    cluster_rows    = FALSE,
    cluster_columns = FALSE,
    row_split       = clust$cluster[order(clust$cluster)],
    column_title    = paste0("K-means k=", k, " mean-centered peaks by celltype_stage")
  )

  draw(H)
  dev.off()

  cat("Saved mean-centered heatmap for k =", k, "\n")

  # -------------------------------------------------------------
  # Extract BED files per k-means cluster

  bed_dir <- file.path(mcdir, paste0("cluster_beds_meancentered_k", k))
  dir.create(bed_dir, recursive = TRUE, showWarnings = FALSE)

  for (i in sort(unique(clust$cluster))) {
    peak_names <- names(clust$cluster[clust$cluster == i])

    # Assumes peak names are formatted like chr1-12345-67890
    parts <- strsplit(peak_names, "-")

    bed <- data.frame(
      chr   = sapply(parts, `[`, 1),
      start = as.numeric(sapply(parts, `[`, 2)),
      end   = as.numeric(sapply(parts, `[`, 3))
    )

    write.table(
      bed,
      file.path(bed_dir, paste0("cluster_", i, ".bed")),
      sep = "\t",
      row.names = FALSE,
      col.names = FALSE,
      quote = FALSE
    )
  }

  cat("Saved BED files for k =", k, "to:", bed_dir, "\n\n")
}

# ---------------------------------------------------------------
# Hierarchical clustering on sampled peaks

set.seed(1234)

n_sample <- min(20000, nrow(centered_mat))
sample_idx <- sort(sample(nrow(centered_mat), n_sample))
hclust_mat <- centered_mat[sample_idx, ]

cat("Running hierarchical clustering on", nrow(hclust_mat), "sampled peaks\n")

peak_dist <- dist(hclust_mat, method = "euclidean")
hclust_result <- hclust(peak_dist, method = "ward.D2")

saveRDS(
  hclust_result,
  file.path(mcdir, "hclust_meancentered_celltype_stage.rds")
)

rm(peak_dist)
gc()

# No-split hierarchical heatmap
pdf(
  file.path(mcdir, "heatmap_hclust_meancentered_nosplit_celltype_stage.pdf"),
  width = 14,
  height = 12
)

H <- Heatmap(
  hclust_mat,
  use_raster      = TRUE,
  show_row_names  = FALSE,
  cluster_rows    = hclust_result,
  cluster_columns = FALSE,
  column_title    = paste0(
    "Hierarchical clustering, mean-centered, ",
    nrow(hclust_mat),
    " sampled peaks"
  )
)

draw(H)
dev.off()

# Split hierarchical heatmaps
for (k in ks) {
  hclust_cut <- cutree(hclust_result, k = k)

  pdf(
    file.path(mcdir, paste0("heatmap_hclust_meancentered_k", k, "_celltype_stage.pdf")),
    width = 14,
    height = 12
  )

  H <- Heatmap(
    hclust_mat[order(hclust_cut), ],
    use_raster      = TRUE,
    show_row_names  = FALSE,
    cluster_rows    = FALSE,
    cluster_columns = FALSE,
    row_split       = hclust_cut[order(hclust_cut)],
    column_title    = paste0(
      "Hierarchical clustering k=", k,
      ", mean-centered, ",
      nrow(hclust_mat),
      " sampled peaks"
    )
  )

  draw(H)
  dev.off()

  cat("Saved hierarchical heatmap for k =", k, "\n")
}

cat("Done. Outputs saved to:\n", mcdir, "\n")
