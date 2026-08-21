# --- 0) Packages
library(Seurat)
library(Signac)
library(Matrix)
library(ggplot2)

# --- 1) Load your objects (RNA + ATAC)
fetal_rna  <- UpdateSeuratObject(readRDS("~/srivishal/New_Human_fetal_all_lineage_snRNA-seq.Rds"))
fetal_atac <- readRDS("/wynton/protected/group/loeb/srivishal/srivishal/full_atac_pipeline/integrated_analysis_2025-07-20/fetal_kidney_with_annotations_activity_final_2.rds")

# Pick the correct reference assay for RNA (SCT if present, else RNA)
ref.assay <- if ("SCT" %in% Assays(fetal_rna)) "SCT" else "RNA"
DefaultAssay(fetal_rna) <- ref.assay

# --- 2) Ensure the reductions you need exist on ATAC
# You need LSI for weight.reduction, and UMAP for plotting.
if (!"lsi" %in% names(fetal_atac@reductions)) {
  # Build minimal LSI on the peaks assay (assume it's named 'peaks' or 'ATAC'; adjust if needed)
  peaks_assay <- if ("peaks" %in% Assays(fetal_atac)) "peaks" else DefaultAssay(fetal_atac)
  DefaultAssay(fetal_atac) <- peaks_assay
  fetal_atac <- FindTopFeatures(fetal_atac, min.cutoff = "q0", verbose = FALSE)
  fetal_atac <- RunTFIDF(fetal_atac, verbose = FALSE)
  fetal_atac <- RunSVD(fetal_atac, reduction.name = "lsi", n = 50, verbose = FALSE)
}

if (!"umap" %in% names(fetal_atac@reductions)) {
  fetal_atac <- RunUMAP(fetal_atac, reduction = "lsi", dims = 2:30, verbose = FALSE)
}

# (Optional) Switch default assay back if you prefer
# DefaultAssay(fetal_atac) <- "ACTIVITY"  # only if you actively use ACTIVITY later

# --- 3) Load the precomputed anchors (so you don’t redo the heavy steps)
transfer.anchors <- readRDS("/wynton/protected/group/loeb/srivishal/srivishal/full_atac_pipeline/rna_integration_updated_anchors.rds")

# --- 4) Re-run label transfer using RNA seurat_clusters
predicted.labels <- TransferData(
  anchorset        = transfer.anchors,
  refdata          = fetal_rna$seurat_clusters,  # labels to transfer
  weight.reduction = fetal_atac[["lsi"]],
  dims             = 2:30
)
fetal_atac <- AddMetaData(fetal_atac, predicted.labels)

# --- 5) Plot and save
plot1 <- DimPlot(fetal_rna, group.by = "seurat_clusters", label = TRUE, repel = TRUE) +
  NoLegend() + ggtitle("scRNA-seq")
plot2 <- DimPlot(fetal_atac, reduction = "umap", group.by = "predicted.id", label = TRUE, repel = TRUE) +
  NoLegend() + ggtitle("scATAC-seq (predicted RNA clusters)")

ggsave("/wynton/protected/group/loeb/srivishal/srivishal/full_atac_pipeline/integrated_analysis_2025-07-20/plots/rna_integration/fetal_rna_updated_umap.pdf",
       plot = plot1, height = 6, width = 12)
ggsave("/wynton/protected/group/loeb/srivishal/srivishal/full_atac_pipeline/integrated_analysis_2025-07-20/plots/rna_integration/fetal_atac_updated_umap.pdf",
       plot = plot2, height = 6, width = 12)
