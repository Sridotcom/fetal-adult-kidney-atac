library(Seurat)
library(ggplot2)

# Step 1: Create the cluster to cell type mapping
cluster_to_celltype <- c(
  "0" = "Podocytes",
  "1" = "NPCs/Induced Progenitors",
  "2" = "DCT",
  "3" = "NPCs/Induced Progenitors",
  "4" = "LOH/MD",
  "5" = "Ureteric Epithelium",
  "6" = "PT",
  "7" = "Ureteric Epithelium",
  "8" = "Transitional",
  "9" = "PEC-like",
  "10" = "NPCs/Induced Progenitors",
  "11" = "Transitional",
  "12" = "PEC-like",
  "13" = "Podocytes",
  "14" = "Ureteric Epithelium",
  "15" = "PT",
  "16" = "NPCs/Induced Progenitors",
  "18" = "Ureteric Epithelium",
  "19" = "Ureteric Epithelium",
  "20" = "PT",
  "21" = "LOH/MD",
  "22" = "Podocytes",
  "23" = "DCT"
)
fetal_atac_labeled_updated <- readRDS("/wynton/protected/group/loeb/srivishal/srivishal/full_atac_pipeline/integrated_analysis_2025-07-20/fetal_atac_labeled_updated.rds")
# Step 2: Add cell type labels to your object
celltype_vector <- cluster_to_celltype[as.character(fetal_atac_labeled_updated$predicted.id)]
names(celltype_vector) <- colnames(fetal_atac_labeled_updated)
celltype_vector[is.na(celltype_vector)] <- "Unassigned"

fetal_atac_labeled_updated <- AddMetaData(
  object = fetal_atac_labeled_updated,
  metadata = celltype_vector,
  col.name = "celltype"
)

# Step 3: Create ATAC UMAP
DefaultAssay(fetal_atac_labeled_updated) <- "ATAC"
# Step 4: Plot ATAC UMAP with cell type labels
p <- DimPlot(
  fetal_atac_labeled_updated, 
  reduction = "umap", 
  group.by = "celltype", 
  label = TRUE,
  label.size = 3.5,
  repel = TRUE,
  pt.size = 0.5
) +
  ggtitle("scATAC-seq") +
  theme_minimal()

# Step 5: Save the plot
ggsave("fetal_atac_celltype_umap.pdf", p, width = 10, height = 8)

# Save the updated object
saveRDS(fetal_atac_labeled_updated, "fetal_atac_with_celltypes.rds")

print("Done! Cell types added and ATAC UMAP created.")
