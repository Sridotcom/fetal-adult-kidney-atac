library(Signac)
library(Seurat)
library(EnsDb.Hsapiens.v86)
library(GenomicRanges)
library(GenomeInfoDb)
library(glue)
library(ggplot2)
library(AnnotationHub)

obj <- readRDS("/wynton/protected/group/loeb/srivishal/adult_kidney/cellranger_outputs/adult_integrated_analysis_2025-07-20/gene_activity_output/adult_kidney_with_annotations_activity.rds")
outdir <- "/wynton/protected/group/loeb/srivishal/adult_kidney/cellranger_outputs/adult_integrated_analysis_2025-07-20/gene_activity_output/gene_activity_output"


# Markers (fix IKZF1)
celltype_markers <- list("LMX1A", "MIXL1", "TCF12", "MYOG", "TEAD1", "EGR1", "ZNF148",
                         "NFIA", "HNF4A", "HNF4G", "HNF1B", "NR2F1", "RXRA",
                         "BACH1", "NFE2L2", "TFAP2B", "SNAI2", "MESP2", "TCF4",
                         "TFCP2L1", "GRHL1", "FOXP1", "FOXO1", "FOXN3", "BPTF",
                         "ZSCAN16", "STAT6", "KLF4", "EBF1", "SRF", "TFAP4", "ERG",
                         "ELK4", "GABPA", "RUNX1", "SPI1", "BCL11B", "ETV6"
)

DefaultAssay(obj) <- "ACTIVITY"
present_markers <- intersect(unlist(celltype_markers, use.names = FALSE),
                             rownames(obj[["ACTIVITY"]]))
cat("Markers found:", length(present_markers), "\n")


p <- DotPlot(obj, features = present_markers, dot.min = 0.05) + RotatedAxis() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))

