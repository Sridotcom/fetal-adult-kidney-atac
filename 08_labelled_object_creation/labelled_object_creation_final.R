library(Seurat)
library(Signac)
library(ggplot2)

fetal_atac <- readRDS("/wynton/group/loeb/srivishal/fetal_kidney/full_atac_pipeline/08_labelled_object_creation/fetal_atac_filtered_object.rds")

# ---- 1) Define your cluster-to-celltype mapping ----
cluster_to_celltype <- c(
  # Stromal
  "22" = "Stromal Cell",
  "15" = "Stromal Cell",
  "18" = "Stromal Cell",
  "14" = "Stromal Cell",
  "2"  = "Stromal Cell",
  "9"  = "Stromal Cell",
  
  # Endothelial
  "13" = "Endothelial Cell",
  
  # Immune
  "24" = "Immune Cell",
  "31" = "Immune Cell",
  
  "25" = "Podocytes",
  "1"  = "DCT",
  
  # Nephron Progenitor Cells
  "0" = "NPC",
  "3" = "NPC",
  
  # Podocytes
  "12" = "Podocytes",
  "17" = "Podocytes",
  
  # Proximal Tubule
  "6"  = "PT",
  "10" = "PT",
  
  # Loop of Henle
  "8" = "LOH",
  
  # Distal Tubule (less mature)
  "7"  = "Immature DT",
  "23" = "Immature DT",
  
  # Transitional cells
  "11" = "Transitional Cell",
  "16" = "Transitional Cell",
  
  # Ureteric Bud
  "4"  = "Ureteric Progenitor Cells",
  "5"  = "Fetal Principal Cells",
  "20" = "Fetal Urothelial Cells"
)

# ---- 2) Add the manual cell type assignment ----
test_mapping <- cluster_to_celltype[as.character(fetal_atac$seurat_clusters)]
fetal_atac@meta.data$celltype_manual <- test_mapping

# ---- 3) Remove unwanted clusters ----
clusters_to_remove <- c()  # no clusters removed for fetal data

fetal_atac_filtered <- subset(
  fetal_atac,
  subset = !(as.character(seurat_clusters) %in% clusters_to_remove)
)

# Check how many cells remain
print(paste("Original cells:", ncol(fetal_atac)))
print(paste("Filtered cells:", ncol(fetal_atac_filtered)))


# ---- 4) Plot the UMAP ----
umap_plot <- DimPlot(
  fetal_atac_filtered,
  reduction = "umap",
  group.by = "celltype_manual",
  label = TRUE,
  repel = TRUE
) + ggtitle("Final UMAP with Celltype Clustering for Fetal Data")

ggsave(
  "/wynton/group/loeb/srivishal/fetal_kidney/full_atac_pipeline/08_labelled_object_creation/june_umap_updated_new.pdf",
  umap_plot,
  width = 10,
  height = 8
)

saveRDS(
  fetal_atac_filtered,
  "/wynton/group/loeb/srivishal/fetal_kidney/full_atac_pipeline/08_labelled_object_creation/june_fetal_atac_final_object_clustered.rds"
)

