# This code now takes in .rds objects from scdblfinder
# Creates a common peak set and applies it to each sample
# Removes doublets (for now)
# Then pass this into integration script


suppressPackageStartupMessages({
  library(Signac)
  library(Seurat)
  library(GenomicRanges)
  library(rtracklayer)  # for importing .bed files
  library(BSgenome.Hsapiens.UCSC.hg38)
  library(future)
})

set.seed(1234)

samples <- c("200131_cortex_scATAC_2_atac" ,"200317_cortex_scATAC_atac" ,"200317_medulla_scATAC_atac","200707_cortex_scATAC_atac", "200707_medulla_scATAC_atac")

base_path <- "/wynton/protected/group/loeb/srivishal/adult_kidney/cellranger_outputs"
output_dir <- file.path(base_path, "integration_inputs")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

peak_list <- lapply(samples, function(sample_id) {
  bed_path <- file.path(base_path, sample_id, "outs", "peaks.bed")
  import(bed_path, format = "BED") |> as("GRanges")
})
names(peak_list) <- samples

combined_peaks <- reduce(Reduce(c, peak_list))
combined_peaks <- combined_peaks[width(combined_peaks) > 20 & width(combined_peaks) < 10000]

print("Combined Peaks created")

# Apply standard chromosomes
print("Filtering to standard chromosomes")

hg38_seq <- seqinfo(BSgenome.Hsapiens.UCSC.hg38)
combined_peaks <- keepStandardChromosomes(combined_peaks, pruning.mode = "coarse")
seqlevels(combined_peaks) <- intersect(seqlevels(hg38_seq), seqlevels(combined_peaks))
seqinfo(combined_peaks) <- hg38_seq[seqlevels(combined_peaks)]


print("loading barcodes that passed QC")
get_cells <- function(sample_id) {
  rds_path <- file.path(base_path, sample_id, "outs", "Scldoubletresults", paste0(sample_id, "_with_doublets_new.rds"))
  colnames(readRDS(rds_path))  # get barcodes that passed QC
}

cells_list <- lapply(samples, get_cells)
names(cells_list) <- samples

frag_paths <- file.path(base_path, samples, "outs", "fragments.tsv.gz")

frag_objs <- mapply(function(fp, cells) {
  CreateFragmentObject(path = fp, cells = cells, validate.fragments = FALSE)
}, frag_paths, cells_list, SIMPLIFY = FALSE)
names(frag_objs) <- samples

print("Recomputing or loading peak matrix using unified peak set")
peak_mats <- mapply(function(frags, cells, sample_id) {
  message(sprintf("▶ Loading or creating FeatureMatrix for %s", sample_id))
  
  mat_path <- file.path(output_dir, paste0("peak_matrix_", sample_id, ".rds"))
  
  if (file.exists(mat_path)) {
    mat <- readRDS(mat_path)
  } else {
    mat <- FeatureMatrix(fragments = frags, features = combined_peaks, cells = cells)
    saveRDS(mat, file = mat_path)
  }

  return(mat)
}, frag_objs, cells_list, names(frag_objs), SIMPLIFY = FALSE)


print("Creating combined seurat object")
seurat_objects <- lapply(samples, function(sample_id) {
  # Load RDS file
  rds_path <- file.path(base_path, sample_id, "outs", "Scldoubletresults", paste0(sample_id, "_with_doublets_new.rds"))
  obj <- readRDS(rds_path)
  
  # Filter for singlets
  obj <- subset(obj, subset = scDblFinder.class == "singlet")
  
  # Keep metadata
  meta_data <- obj@meta.data

  # Remove old ATAC assay (to prevent Seurat cell mismatch error)
  obj@assays$ATAC <- NULL

  # Create new ATAC assay
  atac_assay <- CreateChromatinAssay(
    counts    = peak_mats[[sample_id]],
    fragments = frag_objs[[sample_id]],
    genome    = seqinfo(BSgenome.Hsapiens.UCSC.hg38)
  )
  
  # Create a new Seurat object from new ATAC assay
  new_obj <- CreateSeuratObject(counts = atac_assay, assay = "ATAC", meta.data = meta_data)
  new_obj$dataset <- sample_id
  
  return(new_obj)
})
names(seurat_objects) <- samples

names(seurat_objects) <- samples

saveRDS(seurat_objects, file.path(output_dir, "01_per_sample_objects_noDbl.rds"))



