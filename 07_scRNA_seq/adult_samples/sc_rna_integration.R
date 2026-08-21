# --- 0) Packages
library(Seurat)
library(Signac)
library(Matrix)
library(ggplot2)
library(SeuratDisk)
# --- 1) Load objects
fetal_rna  <- LoadH5Seurat("/wynton/protected/group/loeb/srivishal/adult_kidney/07_scRNA_seq/0f95993d-1bbc-427e-8f5c-14ccf630ef26_KPMP_PREMIERE_SC_version1.5_ForExplorer_withRC.032624.h5Seurat", images = FALSE)
fetal_atac <- readRDS("/wynton/protected/group/loeb/srivishal/adult_kidney/cellranger_outputs/adult_integrated_analysis_2025-07-20/gene_activity_output/adult_kidney_with_annotations_activity.rds")


DefaultAssay(fetal_atac) <- "ATAC"

# Pick RNA assay
ref.assay <- if ("SCT" %in% Assays(fetal_rna)) "SCT" else "RNA"
DefaultAssay(fetal_rna) <- ref.assay

# --- 2) (optional) Normalize gene activity assay if not already
DefaultAssay(fetal_atac) <- "ACTIVITY"
fetal_atac <- NormalizeData(
  object = fetal_atac,
  assay = "ACTIVITY",
  normalization.method = "LogNormalize",
  scale.factor = median(fetal_atac$nCount_ATAC)
)


# --- 4) Find transfer anchors between RNA and ATAC
# This step takes time! It's finding correspondences between the datasets
DefaultAssay(fetal_atac) <- 'ACTIVITY'
common_features <- intersect(rownames(fetal_rna), rownames(fetal_atac[["ACTIVITY"]]))
transfer.anchors <- FindTransferAnchors(
  reference = fetal_rna,
  query = fetal_atac,
features = common_features,
  reduction = 'rpca',
  dims = 1:30,
  verbose = TRUE
)

# Save the anchors so you don't have to recompute
saveRDS(transfer.anchors, 
        "/wynton/protected/group/loeb/srivishal/adult_kidney/rna_integration_anchors.rds")

# --- 5) Transfer labels from RNA to ATAC
DefaultAssay(fetal_atac) <- "ATAC"

fetal_atac <- RunTFIDF(fetal_atac)
fetal_atac <- FindTopFeatures(fetal_atac, min.cutoff = 'q0')
fetal_atac <- RunSVD(fetal_atac)




predicted.labels <- TransferData(
  anchorset        = transfer.anchors,
  refdata          = fetal_rna$celltype,  # labels to transfer
  weight.reduction = fetal_atac[["lsi"]],
  dims             = 2:30
)
fetal_atac <- AddMetaData(fetal_atac, predicted.labels)

saveRDS(
  fetal_atac,
  "/wynton/protected/group/loeb/srivishal/adult_kidney/fetal_atac_with_predicted_labels.rds"
)


# --- 6) Plot and save
plot1 <- DimPlot(fetal_rna, group.by = "celltype", label = TRUE, repel = TRUE) +
  NoLegend() + ggtitle("scRNA-seq")
plot2 <- DimPlot(fetal_atac, reduction = "umap", group.by = "predicted.id", label = TRUE, repel = TRUE) +
  NoLegend() + ggtitle("scATAC-seq (predicted RNA clusters)")


ggsave("/wynton/protected/group/loeb/srivishal/adult_kidney/fetal_rna_umap.pdf",
       plot = plot1, height = 6, width = 12)
ggsave("/wynton/protected/group/loeb/srivishal/adult_kidney/fetal_atac_umap.pdf",
       plot = plot2, height = 6, width = 12)

print("Integration complete!")
