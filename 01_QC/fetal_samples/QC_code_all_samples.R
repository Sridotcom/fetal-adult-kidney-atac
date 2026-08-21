#!/usr/bin/env Rscript

library(Signac)
library(Seurat)
library(GenomicRanges)
library(ggplot2)
library(AnnotationHub)

# List of sample IDs to process
sample_ids <- c(
"2_11.1wk_dnb",
"1_10.6wk_dnb",
"10_17.6wk_illmn",
"4_11.3wk_dnb",
"6_17.1wk_illmn",
"9_17.1wk_illmn",  
"3_11.6wk_dnb",
"5_11.2wk_illmn",
"7_17.5wk_illmn"
  # Add more sample IDs as needed
)

# Base path for cellranger outputs
base_path <- "/wynton/protected/group/loeb/srivishal/srivishal/cellranger_outputs"

# Load gene annotations once
ah <- AnnotationHub(localHub = TRUE)
ensdb_v98 <- ah[["AH75011"]]  # EnsDb.Hsapiens.v98
annotations <- GetGRangesFromEnsDb(ensdb = ensdb_v98)
seqlevels(annotations) <- paste0('chr', seqlevels(annotations))
genome(annotations) <- "hg38"

# Process each sample
for (sample_id in sample_ids) {
  cat("🚀 Starting sample:", sample_id, "\n")
  sample_path <- file.path(base_path, sample_id, "outs")
  
  # Input files
  h5_file <- file.path(sample_path, "raw_peak_bc_matrix.h5")
  metadata_file <- file.path(sample_path, "singlecell.csv")
  fragments_file <- file.path(sample_path, "fragments.tsv.gz")
  
  # Output files
  qc_plot_dir <- file.path(sample_path, "QC_plots")
  dir.create(qc_plot_dir, showWarnings = FALSE, recursive = TRUE)
  output_rds <- file.path(sample_path, paste0(sample_id, "_qc_seurat_obj.rds"))
  output_plot <- file.path(qc_plot_dir, paste0("TSS_vs_Unique_Fragments_", sample_id, ".pdf"))
  
  # Check for missing files
  missing_files <- c()
  if (!file.exists(h5_file)) missing_files <- c(missing_files, h5_file)
  if (!file.exists(metadata_file)) missing_files <- c(missing_files, metadata_file)
  if (!file.exists(fragments_file)) missing_files <- c(missing_files, fragments_file)
  
  if (length(missing_files) > 0) {
    cat("❌ Skipping", sample_id, "- missing file(s):", paste(missing_files, collapse = ", "), "\n")
    next
  }
  
  # Try processing the sample
  tryCatch({
    counts <- Read10X_h5(filename = h5_file)
    metadata <- read.csv(file = metadata_file, header = TRUE, row.names = 1)
    
    chrom_assay <- CreateChromatinAssay(
      counts = counts,
      sep = c(":", "-"),
      fragments = fragments_file,
      min.cells = 10,
      min.features = 200
    )
    
    seurat_obj <- CreateSeuratObject(
      counts = chrom_assay,
      assay = "peaks",
      meta.data = metadata
    )
    
    # Filter to standard chromosomes
    peaks.keep <- seqnames(granges(seurat_obj)) %in% standardChromosomes(granges(seurat_obj))
    seurat_obj <- seurat_obj[as.vector(peaks.keep), ]
    
    # Add annotation
    Annotation(seurat_obj) <- annotations
    
    # Compute QC metrics
    seurat_obj <- NucleosomeSignal(seurat_obj)
    seurat_obj <- TSSEnrichment(seurat_obj)
    seurat_obj$pct_reads_in_peaks <- seurat_obj$peak_region_fragments / seurat_obj$passed_filters * 100
    seurat_obj$blacklist_ratio <- FractionCountsInRegion(
      object = seurat_obj,
      assay = 'peaks',
      regions = blacklist_hg38_unified
    )
    
    # Add unique fragment counts
    frag_counts <- CountFragments(fragments = fragments_file)
    rownames(frag_counts) <- frag_counts$CB
    frag_counts <- frag_counts[Cells(seurat_obj), ]
    seurat_obj$frequency_count <- frag_counts$frequency_count
    
    # Create and save plot
    qc_plot <- ggplot(seurat_obj@meta.data, aes(x = log10(frequency_count), y = TSS.enrichment)) +
      geom_point(alpha = 0.3, size = 0.5, color = "darkblue") +
      geom_hline(yintercept = 2, linetype = "solid", color = "red") +
      geom_vline(xintercept = 3.2, linetype = "solid", color = "red") +
      coord_cartesian(ylim = c(0, 10)) +
      theme_minimal() +
      labs(
        x = "log10(Unique Fragments)",
        y = "TSS Enrichment Score",
        title = paste("TSS vs Unique Fragments —", sample_id)
      )
    
    ggsave(output_plot, plot = qc_plot, width = 6, height = 5, dpi = 300)
    saveRDS(seurat_obj, file = output_rds)
    
    cat("✅ Finished sample:", sample_id, "\n\n")
  }, error = function(e) {
    cat("❌ Error in sample", sample_id, ":", conditionMessage(e), "\n\n")
  })
}

cat("🎉 All samples processed.\n")

