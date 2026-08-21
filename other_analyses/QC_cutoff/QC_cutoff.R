# This code will take in the dataset and removes more of the lower bound QC values specifically for TSS enrichment and pct_peaks

library(Seurat)
library(ggplot2)


seurat_obj <- readRDS("/wynton/protected/group/loeb/srivishal/srivishal/full_atac_pipeline/gene_activity/annotated_final_with_activity.rds")

qc_obj <- subset(
  x = seurat_obj,
  subset =
    TSS.enrichment >= 3 &
    pct_reads_in_peaks >= 30
)

qc_umap <- DimPlot(qc_obj, reduction = "umap", group.by = "seurat_clusters", label = TRUE) +
  ggtitle("UMAP After Further QC")
ggsave(file.path("/wynton/protected/group/loeb/srivishal/srivishal/full_atac_pipeline/other_analyses/QC_cutoff/QC_umap_clusters.pdf"), qc_umap, width = 6, height = 5)

saveRDS(qc_obj, "/wynton/protected/group/loeb/srivishal/srivishal/full_atac_pipeline/other_analyses/QC_cutoff/QCed_fetal_data.rds")
