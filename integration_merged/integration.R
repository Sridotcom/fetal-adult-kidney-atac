# data_integration_final_resumable.R
suppressPackageStartupMessages({
  library(Signac)
  library(Seurat)
  library(future)
  library(patchwork)
  library(ggplot2)
})

datasets <- c("1_10.6wk_dnb", "2_11.1wk_dnb", "3_11.6wk_dnb",
              "4_11.3wk_dnb", "5_11.2wk_illmn", "6_17.1wk_illmn",
              "7_17.5wk_illmn", "9_17.1wk_illmn", "10_17.6wk_illmn")

base_path <- "/wynton/protected/group/loeb/srivishal/srivishal/cellranger_outputs"
outdir <- file.path(base_path, "integrated_analysis_2025-07-20")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# 1. Preprocess objects
objs_path <- file.path(outdir, "01A_objs_preprocessed_noDbl.rds")
if (file.exists(objs_path)) {
  objs <- readRDS(objs_path)
} else {
  objs <- readRDS(file.path(base_path, "integration_inputs/01_per_sample_objects_noDbl.rds"))
  objs <- mapply(RenameCells, object = objs, add.cell.id = datasets, SIMPLIFY = FALSE)
  for (i in seq_along(objs)) {
    DefaultAssay(objs[[i]]) <- "ATAC"
    objs[[i]] <- RunTFIDF(objs[[i]], verbose = FALSE)
    objs[[i]] <- FindTopFeatures(objs[[i]], min.cutoff = 5)
    objs[[i]] <- RunSVD(objs[[i]], reduction.name = "lsi", n = 50, verbose = FALSE)
  }
  saveRDS(objs, objs_path)
}

# 2. Integration anchors
anchors_path <- file.path(outdir, "02_integration_anchors_noDbl.rds")
if (file.exists(anchors_path)) {
  anchors <- readRDS(anchors_path)
} else {
  anchors <- FindIntegrationAnchors(object.list = objs, reduction = "rlsi", dims = 2:30)
  saveRDS(anchors, anchors_path)
}

# 3. Merge and compute LSI on merged
merged_lsi_path <- file.path(outdir, "02A_merged_LSI_noDbl.rds")
if (file.exists(merged_lsi_path)) {
  merged <- readRDS(merged_lsi_path)
} else {
  merged <- merge(objs[[1]], y = objs[-1])
  DefaultAssay(merged) <- "ATAC"
  merged <- RunTFIDF(merged, verbose = FALSE)
  merged <- FindTopFeatures(merged, min.cutoff = 5)
  merged <- RunSVD(merged, reduction.name = "lsi", n = 50, verbose = FALSE)
  saveRDS(merged, merged_lsi_path)
}

# 4. Integrate embeddings
integrated_path <- file.path(outdir, "02_combined_ATAC_integrated_noDbl.rds")
if (!file.exists(integrated_path)) {
  merged <- IntegrateEmbeddings(
    anchorset = anchors,
    reductions = merged[["lsi"]],
    new.reduction.name = "integrated_lsi",
    dims.to.integrate = 2:30
  )
  saveRDS(merged, integrated_path)
} else {
  merged <- readRDS(integrated_path)
}

# 5. UMAP, neighbors, clustering
clustered_path <- file.path(outdir, "03_integrated_clustered_noDbl.rds")
if (!file.exists(clustered_path)) {
  dims_use <- 2:min(30, ncol(Embeddings(merged[["integrated_lsi"]])))
  merged <- RunUMAP(merged, reduction = "integrated_lsi", dims = dims_use)
  merged <- FindNeighbors(merged, reduction = "integrated_lsi", dims = dims_use)
  merged <- FindClusters(merged, resolution = 0.8, algorithm = 3)
  saveRDS(merged, clustered_path)
} else {
  merged <- readRDS(clustered_path)
}

# 6. Save UMAP plots
p_ds <- DimPlot(merged, group.by = "dataset") + ggtitle("Datasets (after ATAC integration)")
p_clu <- DimPlot(merged, group.by = "seurat_clusters", label = TRUE) + ggtitle("Clusters")

ggsave(file.path(outdir, "umap_by_dataset_integrated_noDbl.pdf"), p_ds, width = 6, height = 5)
ggsave(file.path(outdir, "umap_by_cluster_integrated_noDbl.pdf"), p_clu, width = 6, height = 5)

# Optional: save plots as R object for reuse
saveRDS(list(dataset_plot = p_ds, cluster_plot = p_clu), file.path(outdir, "04_final_umap_plots.rds"))

