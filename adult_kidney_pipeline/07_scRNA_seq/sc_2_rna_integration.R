#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(Seurat); library(Signac); library(EnsDb.Hsapiens.v86)
  library(ggplot2); library(patchwork)
})

# ---------- paths ----------
rna_path  <- "/wynton/protected/group/loeb/srivishal/adult_kidney/WilsonSeurat_Alllibraries_SCT_strict_222_widents.rds"
atac_path <- "/wynton/protected/group/loeb/srivishal/srivishal/full_atac_pipeline/integrated_analysis_2025-07-20/fetal_kidney_with_annotations_activity_final_2.rds"
out_dir   <- "/wynton/protected/group/loeb/srivishal/adult_kidney/07_scRNA_seq"

# ---------- read objects ----------
pbmc_rna <- readRDS(rna_path)
pbmc     <- readRDS(atac_path)

# ---------- speed knobs ----------
NFEAT <- 1500   # number of shared features to use
NDIMS <- 30     # PCA dims to use

# ---------- ensure reference PCA on SCT ----------
DefaultAssay(pbmc_rna) <- "SCT"
if (!"pca" %in% Reductions(pbmc_rna)) {
  pbmc_rna <- RunPCA(pbmc_rna, assay = "SCT", npcs = NDIMS, verbose = FALSE)
}

# ---------- map ATAC ACTIVITY -> Ensembl once (fast) ----------
qa <- if ("ACTIVITY_ENS" %in% Assays(pbmc)) "ACTIVITY_ENS" else "ACTIVITY"
if (qa == "ACTIVITY") {
  ens <- genes(EnsDb.Hsapiens.v86)
  sym2ens <- setNames(ens$gene_id, ens$gene_name)

  DefaultAssay(pbmc) <- "ACTIVITY"
  act_counts <- GetAssayData(pbmc, assay = "ACTIVITY", slot = "counts")
  # ensure a "data" layer exists quickly
  if (!"data" %in% Layers(pbmc[["ACTIVITY"]])) {
    pbmc <- NormalizeData(pbmc, assay = "ACTIVITY", verbose = FALSE)
  }
  act_data <- GetAssayData(pbmc, assay = "ACTIVITY", slot = "data")

  ens_rows <- sym2ens[rownames(act_counts)]
  keep <- !is.na(ens_rows) & nzchar(ens_rows)
  act_counts <- act_counts[keep, , drop = FALSE]
  act_data   <- act_data[keep, , drop = FALSE]
  rownames(act_counts) <- make.unique(ens_rows[keep])
  rownames(act_data)   <- rownames(act_counts)

  pbmc[["ACTIVITY_ENS"]] <- CreateAssayObject(counts = act_counts, data = act_data)
  qa <- "ACTIVITY_ENS"
}
DefaultAssay(pbmc) <- qa

# ---------- shared features (cap for speed) ----------
feat_ref <- VariableFeatures(pbmc_rna)
feat_qry <- rownames(pbmc[[qa]])
features_use <- intersect(feat_ref, feat_qry)
if (length(features_use) == 0) stop("No shared features between reference and query.")
features_use <- head(features_use, NFEAT)

# ---------- quick normalize/scale ONLY those features on query ----------
pbmc <- NormalizeData(pbmc, assay = qa, features = features_use, verbose = FALSE)
pbmc <- ScaleData(pbmc, assay = qa, features = features_use, verbose = FALSE)

# ---------- fast anchors via PCA projection (no CCA) ----------
anchors <- FindTransferAnchors(
  reference = pbmc_rna, query = pbmc,
  normalization.method = "SCT",
  reference.assay = "SCT", query.assay = qa,
  reduction = "pcaproject",
  features = features_use, dims = 1:NDIMS, verbose = FALSE
)

# ---------- transfer labels ----------
predicted <- TransferData(
  anchorset = anchors,
  refdata = pbmc_rna$celltype,
  weight.reduction = if ("lsi" %in% Reductions(pbmc)) pbmc[["lsi"]] else NULL,
  dims = 1:NDIMS
)
pbmc <- AddMetaData(pbmc, predicted)

# ---------- plots ----------
plot1 <- DimPlot(
  pbmc_rna,
  reduction = ifelse("umap" %in% Reductions(pbmc_rna), "umap", "pca"),
  group.by = "celltype", label = TRUE, repel = TRUE
) + NoLegend() + ggtitle("scRNA-seq (reference)")

plot2 <- DimPlot(
  pbmc,
  reduction = ifelse("umap" %in% Reductions(pbmc), "umap",
                     ifelse("lsi" %in% Reductions(pbmc), "lsi", "pca")),
  group.by = "predicted.id", label = TRUE, repel = TRUE
) + NoLegend() + ggtitle("scATAC-seq (predicted, fast)")

combined_plot <- plot1 + plot2

# ---------- save ----------
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
ggsave(file.path(out_dir, "label_transfer_umap_fast.pdf"), combined_plot, width = 14, height = 6, units = "in")
ggsave(file.path(out_dir, "label_transfer_umap_fast.png"), combined_plot, width = 14, height = 6, units = "in", dpi = 300, bg = "white")

# (optional) quick sanity outputs
write.csv(as.data.frame(sort(table(pbmc$predicted.id), TRUE)),
          file = file.path(out_dir, "predicted_counts_fast.csv"))

