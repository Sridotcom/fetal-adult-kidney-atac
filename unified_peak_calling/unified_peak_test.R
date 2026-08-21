# This code now takes in .rds objects from scdblfinder
# Creates a common peak set and applies it to each sample
# Removes doublets (for now)
# Then pass this into integration script


suppressPackageStartupMessages({
  library(Signac)
  library(Seurat)
library(ggplot2)
})	

set.seed(1234)


obj <- readRDS("/wynton/protected/group/loeb/srivishal/srivishal/integration_inputs/01_per_sample_objects_noDbl_TEST.rds")[[1]]

print("✅ Seurat object overview:")
print(obj)

print("✅ scDblFinder.class breakdown:")
print(table(obj$scDblFinder.class))

print("✅ ATAC assay details:")
print(obj[["ATAC"]])


obj <- RunTFIDF(obj)
obj <- FindTopFeatures(obj, min.cutoff = "q0")
obj <- RunSVD(obj)
obj <- RunUMAP(obj, reduction = "lsi", dims = 2:30)

test_plot <- DimPlot(obj, group.by = "dataset") + ggtitle("UMAP of Single Sample")

dim(GetAssayData(obj, slot = "counts"))

ggsave(filename = file.path("/wynton/protected/group/loeb/srivishal/srivishal/integration_inputs/umap_single_sample.pdf"), plot = test_plot, width = 6, height = 5)
