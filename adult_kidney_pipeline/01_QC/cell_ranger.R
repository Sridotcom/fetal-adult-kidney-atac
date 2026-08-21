#!/usr/bin/env Rscript

# Define the list of samples to process
sample_list <- c("200131_cortex_scATAC_2_atac",  "200317_cortex_scATAC_atac"  ,"200317_medulla_scATAC_atac",  "200707_cortex_scATAC_atac"  ,"200707_medulla_scATAC_atac")

# Base path for cellranger outputs
base_path <- "/wynton/protected/group/loeb/srivishal/adult_kidney/cellranger_outputs"

# Load required libraries (load once outside the loop)
library(Signac)
library(Seurat)
library(GenomicRanges)
library(ggplot2)
library(patchwork)
library(AnnotationHub)
ah <- AnnotationHub(localHub=TRUE)

# Search for the Ensembl 98 EnsDb for Homo sapiens on AnnotationHub
query(ah, "EnsDb.Hsapiens.v98")
ensdb_v98 <- ah[["AH75011"]]
# extract gene annotations from EnsDb
annotations <- GetGRangesFromEnsDb(ensdb = ensdb_v98)

# change to UCSC style since the data was mapped to hg38
seqlevels(annotations) <- paste0('chr', seqlevels(annotations))
genome(annotations) <- "hg38"

# Process each sample
for (sample_id in sample_list) {
  cat("Processing sample:", sample_id, "\n")
  
  # Define paths for this sample
  h5_file <- paste0(base_path, sample_id, "/outs/filtered_peak_bc_matrix.h5")
  metadata_file <- paste0(base_path, sample_id, "/outs/singlecell.csv")
  fragments_file <- paste0(base_path, sample_id, "/outs/fragments.tsv.gz")
  output_file <- paste0(base_path, sample_id, "/outs")
  
  # Check if files exist
# Check if individual files exist and report missing ones
  missing_files <- c()

  if (!file.exists(h5_file)) {
  missing_files <- c(missing_files, "filtered_peak_bc_matrix.h5")
  }
  if (!file.exists(metadata_file)) {
   missing_files <- c(missing_files, "singlecell.csv")
    }
  if (!file.exists(fragments_file)) {
  missing_files <- c(missing_files, "fragments.tsv.gz")
  }

  if (length(missing_files) > 0) {
  cat("Error: Missing file(s) for sample", sample_id, ":", paste(missing_files, collapse = ", "), "\n")
  next
}
  
  # Load the data
  tryCatch({
    counts <- Read10X_h5(filename = h5_file)
    metadata <- read.csv(file = metadata_file, header = TRUE, row.names = 1)
    
    # Create chromatin assay
    chrom_assay <- CreateChromatinAssay(
      counts = counts,
      sep = c(":", "-"),
      fragments = fragments_file,
      min.cells = 10,
      min.features = 200
    )
    
    # Create Seurat object
    pbmc <- CreateSeuratObject(
      counts = chrom_assay,
      assay = "peaks",
      meta.data = metadata
    )
    
    # Filter peaks
    peaks.keep <- seqnames(granges(pbmc)) %in% standardChromosomes(granges(pbmc))
    pbmc <- pbmc[as.vector(peaks.keep), ]
    
    # Add annotations
    Annotation(pbmc) <- annotations
    
    # QC metrics
    pbmc <- NucleosomeSignal(object = pbmc)
    pbmc <- TSSEnrichment(object = pbmc)
    pbmc$pct_reads_in_peaks <- pbmc$peak_region_fragments / pbmc$passed_filters * 100
    pbmc$blacklist_ratio <- FractionCountsInRegion(
      object = pbmc, 
      assay = 'peaks',
      regions = blacklist_hg38_unified
    )
    
    # Generate QC plots and save
    violin_plot <- (VlnPlot(
      object = pbmc,
      features = c('nCount_peaks', 'TSS.enrichment', 'nucleosome_signal', 'pct_reads_in_peaks', 'blacklist_ratio'),
      pt.size = 0.1,
      ncol = 2
    ))
    
    ggsave(filename = paste0(output_file ,"/violin_plot.png"), plot = violin_plot, width = 12, height = 5, units = "in")
    
    saveRDS(pbmc, file = paste0(output_file, "/", sample_id, "_qc_seurat_obj.rds"))
    cat("Analysis completed for sample:", sample_id, "\n")
  }, error = function(e) {
    cat("Error processing sample", sample_id, ":", conditionMessage(e), "\n")
  })
  
  # Clear memory to avoid buildup
  gc()
}

cat("All samples processed\n")
