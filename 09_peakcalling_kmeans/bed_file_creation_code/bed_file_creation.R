outdir <- "/wynton/group/loeb/srivishal/fetal_kidney/full_atac_pipeline/09_peakcalling_kmeans/june_run_final"


library(GenomicRanges)
library(rtracklayer)

lognorm_ordered <- readRDS(file.path(
  outdir,
  "pseudobulk_peaks_lognorm_ordered_celltype_stage.rds"
))

ks <- c(16, 20, 24, 28, 32)

for (k in ks) {
  
  cat("Creating BED files for k =", k, "\n")
  
  clust <- readRDS(file.path(
    outdir,
    paste0("kmeans_k", k, "_celltype_stage.rds")
  ))
  
  bed_dir <- file.path(outdir, paste0("bed_files_k", k))
  dir.create(bed_dir, recursive = TRUE, showWarnings = FALSE)
  
  peak_names <- rownames(lognorm_ordered)
  
  peak_df <- data.frame(
    peak = peak_names,
    cluster = clust$cluster,
    stringsAsFactors = FALSE
  )
  
  coords <- do.call(rbind, strsplit(peak_df$peak, "-"))
  
  peak_df$chr <- coords[, 1]
  peak_df$start <- as.numeric(coords[, 2])
  peak_df$end <- as.numeric(coords[, 3])
  
  for (cluster_id in sort(unique(peak_df$cluster))) {
    
    sub_df <- peak_df[peak_df$cluster == cluster_id, ]
    
    bed_df <- sub_df[, c("chr", "start", "end", "peak")]
    
    write.table(
      bed_df,
      file = file.path(
        bed_dir,
        paste0("k", k, "_cluster_", cluster_id, ".bed")
      ),
      sep = "\t",
      quote = FALSE,
      row.names = FALSE,
      col.names = FALSE
    )
  }
}
