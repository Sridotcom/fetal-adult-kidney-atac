library(Signac)
library(Seurat)
library(EnsDb.Hsapiens.v86)
library(GenomicRanges)
library(GenomeInfoDb)
library(glue)
library(ggplot2)
library(AnnotationHub)

obj <- readRDS("/wynton/protected/group/loeb/srivishal/adult_kidney/cellranger_outputs/adult_integrated_analysis_2025-07-20/merged_object_with_dbl_score.rds")
peaks.keep <- seqnames(granges(obj)) %in% standardChromosomes(granges(obj))
obj <- obj[as.vector(peaks.keep), ]
ah <- AnnotationHub()
query(ah, "EnsDb.Hsapiens.v98")
ensdb_v98 <- ah[["AH75011"]]
annotations <- GetGRangesFromEnsDb(ensdb = ensdb_v98)
seqlevels(annotations) <- paste0('chr', seqlevels(annotations))
genome(annotations) <- "hg38"
Annotation(obj) <- annotations

saveRDS(obj, "/wynton/protected/group/loeb/srivishal/adult_kidney/cellranger_outputs/adult_integrated_analysis_2025-07-20/05_integrated_annotated_pre_geneactivity.rds")