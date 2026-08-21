# THIS CODE TAKES IN a sample, runs QC on that sample, and then runs Scldoublet finder. Finally returns a Seurat object
# This is the first part of the pipeline for data integration. Run merging + integration after this


# 1. QC Metrics
# 2. Scldblfinder to remove doublets but keep doublet labels
# 3. Perform normalization, SVD, 
library(Signac)
library(Seurat)
library(GenomicRanges)
library(ggplot2)
library(patchwork)
library(AnnotationHub)
library(hdf5r)
library(ensembldb)
library(biovizBase)


args <- commandArgs(trailingOnly = TRUE)
sample_id <- args[1]
plan("multicore", workers = as.numeric(Sys.getenv("OMP_NUM_THREADS")))
options(future.globals.maxSize = 100 * 1024^3)

# ------ QC METRICS -----
base_path <- "/wynton/protected/group/loeb/srivishal/srivishal/cellranger_outputs/"
output_dir <- file.path(base_path, sample_id, "outs", "composite_output", "Scldoubletresults")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)





counts <- Read10X_h5(filename = paste0(base_path, sample_id, "/outs/filtered_peak_bc_matrix.h5"))
metadata <- read.csv(
  file = paste0(base_path, sample_id, "/outs/singlecell.csv"),
  header = TRUE,
  row.names = 1
)

chrom_assay <- CreateChromatinAssay(
  counts = counts,
  sep = c(":", "-"),
  fragments = paste0(base_path, sample_id, "/outs/fragments.tsv.gz"),
  min.cells = 10,
  min.features = 200
)

pbmc <- CreateSeuratObject(
  counts = chrom_assay,
  assay = "ATAC",
  meta.data = metadata
)

peaks.keep <- seqnames(granges(pbmc)) %in% standardChromosomes(granges(pbmc))
pbmc <- pbmc[as.vector(peaks.keep), ]

ah <- AnnotationHub(localHub=TRUE)

# Search for the Ensembl 98 EnsDb for Homo sapiens on AnnotationHub
query(ah, "EnsDb.Hsapiens.v98")
ensdb_v98 <- ah[["AH75011"]]

# extract gene annotations from EnsDb
annotations <- GetGRangesFromEnsDb(ensdb = ensdb_v98)

# change to UCSC style since the data was mapped to hg38
seqlevels(annotations) <- paste0('chr', seqlevels(annotations))
genome(annotations) <- "hg38"
# add the gene information to the object
Annotation(pbmc) <- annotations

# compute nucleosome signal score per cell
pbmc <- NucleosomeSignal(object = pbmc)

# compute TSS enrichment score per cell
pbmc <- TSSEnrichment(object = pbmc)

# add fraction of reads in peaks
pbmc$pct_reads_in_peaks <- pbmc$peak_region_fragments / pbmc$passed_filters * 100

# add blacklist ratio
pbmc$blacklist_ratio <- FractionCountsInRegion(
  object = pbmc, 
  assay = 'ATAC',
  regions = blacklist_hg38_unified
)

initial_cells <- ncol(pbmc)


# --- QUANTILE-BASED QC ---
tss_cutoff <- max(2, quantile(pbmc$TSS.enrichment, 0.01, na.rm = TRUE))
blacklist_cutoff <- quantile(pbmc$blacklist_ratio, 0.99, na.rm = TRUE)
nucleosome_cutoff <- quantile(pbmc$nucleosome_signal, 0.99, na.rm = TRUE)
pct_peaks_cutoff <- quantile(pbmc$pct_reads_in_peaks, 0.01, na.rm = TRUE)
ncount_cutoffs <- quantile(pbmc$nCount_ATAC, probs = c(0.01, 0.99), na.rm = TRUE)

seurat_obj <- subset(
  x = pbmc,
  subset =
    TSS.enrichment >= tss_cutoff &
    blacklist_ratio <= blacklist_cutoff &
    nucleosome_signal <= nucleosome_cutoff &
    pct_reads_in_peaks >= pct_peaks_cutoff &
    nCount_ATAC >= ncount_cutoffs[1] &
    nCount_ATAC <= ncount_cutoffs[2]
)

remaining_cells <- ncol(seurat_obj)

cat(sprintf("Cells before QC: %d\n", initial_cells))
cat(sprintf("Cells after QC:  %d\n", remaining_cells))


# --- NOW REMOVING DOUBLETS USING SCLDBLFINDER -----
library(SingleCellExperiment)
library(scDblFinder)


# Load count matrix
# Convert QC'ed Seurat object to SingleCellExperiment
sce <- as.SingleCellExperiment(seurat_obj)

sce <- scDblFinder(sce, artificialDoublets = 1, aggregateFeatures = TRUE, nfeatures = 25, processing = "normFeatures")

# Add doublet labels back to the original Seurat object
seurat_obj$scDblFinder.class <- colData(sce)$scDblFinder.class

table(seurat_obj$scDblFinder.class)

DefaultAssay(seurat_obj) <- "ATAC"


seurat_obj <- RunTFIDF(seurat_obj)
seurat_obj <- FindTopFeatures(seurat_obj, min.cutoff = 5)
seurat_obj <- RunSVD(seurat_obj)
seurat_obj <- RunUMAP(seurat_obj, reduction = "lsi", dims = 2:30)

doublets_umap <- DimPlot(seurat_obj, group.by = "scDblFinder.class") +
  ggtitle(paste("Doublets vs Singlets:", sample_id))

# Save Seurat object
saveRDS(
  seurat_obj,
  file = file.path(output_dir, paste0(sample_id, "_with_doublets_new.rds"))
)

# Save UMAP plot
ggsave(
  filename = file.path(output_dir, paste0(sample_id, "_umap_with_doublets_new.pdf")),
  plot = doublets_umap,
  width = 6, height = 5
)



