# ============================================================
# MOTIF ENRICHMENT (re-run on ArchR-style peak set):
# Fetal proximal tubule vs adult proximal tubule
#
# Same structure/logic as your original PT_fetal_vs_adult
# motif enrichment script, with two changes:
#   1. Runs on the NEW ArchR-style peak set / assay produced
#      by 02_archr_style_peak_calling.R (assay: "ATAC_ArchR"),
#      instead of the original "ATAC" assay/peak set.
#   2. Uses logFC = 1 (instead of 0.6) for both the FindMarkers
#      pre-filter and the fetal/adult peak-splitting thresholds.
#
# Run 02_archr_style_peak_calling.R first — this script reads
# its saved output (combined_with_archr_style_peaks.rds).
# ============================================================

library(Signac)
library(Seurat)
library(JASPAR2020)
library(TFBSTools)
library(BSgenome.Hsapiens.UCSC.hg38)
library(motifmatchr)

set.seed(123)


# ============================================================
# 1. INPUTS
# ============================================================

combined <- readRDS(
  "PT_fetal_adult_ArchR_style_peaks/combined_with_archr_style_peaks.rds"
)

ATAC_ASSAY <- "ATAC_ArchR"     # <- new ArchR-style peak assay
GROUP_COLUMN <- "celltype_stage"

FETAL_PT <- "PT_fetal"
ADULT_PT <- "PT_adult"

# Recompute depth for the NEW peak set (counts differ from the
# original assay, so nCount_ATAC from before is no longer the
# right depth covariate).
DEPTH_COLUMN <- paste0("nCount_", ATAC_ASSAY)

LOGFC_THRESHOLD <- 1   # <- requested: logFC of 1 (was 0.6)

OUTPUT_DIR <- "PT_fetal_vs_adult_motif_analysis_ArchR_peaks_logFC1"

dir.create(
  OUTPUT_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)


# ============================================================
# 2. CHECK INPUTS
# ============================================================

cat("\nAvailable assays:\n")
print(Assays(combined))

if (!ATAC_ASSAY %in% Assays(combined)) {
  stop(
    "ATAC assay not found. Available assays: ",
    paste(Assays(combined), collapse = ", ")
  )
}

if (!GROUP_COLUMN %in% colnames(combined[[]])) {
  stop("Metadata column not found: ", GROUP_COLUMN)
}

if (!DEPTH_COLUMN %in% colnames(combined[[]])) {

  message(
    DEPTH_COLUMN, " not found in metadata — computing it from ",
    ATAC_ASSAY, " counts."
  )

  combined[[DEPTH_COLUMN]] <- colSums(
    GetAssayData(combined, assay = ATAC_ASSAY, slot = "counts")
  )
}

cat("\nCell-type/stage counts:\n")
print(table(combined[[GROUP_COLUMN]][, 1]))


# ============================================================
# 3. SET ACTIVE ASSAY AND IDENTITIES
# ============================================================

DefaultAssay(combined) <- ATAC_ASSAY
Idents(combined) <- GROUP_COLUMN

cat("\nFull object identities:\n")
print(table(Idents(combined)))


# ============================================================
# 4. ADD HUMAN JASPAR MOTIFS
#
# New peak set -> motifs must be (re-)added for this assay,
# even if they were already computed for the original "ATAC"
# assay.
# ============================================================

if (is.null(Motifs(combined[[ATAC_ASSAY]]))) {

  message("Motifs are not present for ", ATAC_ASSAY, ". Loading human JASPAR motifs.")

  pfm <- getMatrixSet(
    x = JASPAR2020,
    opts = list(
      collection = "CORE",
      tax_group = "vertebrates",
      species = 9606,
      all_versions = FALSE
    )
  )

  combined <- AddMotifs(
    object = combined,
    genome = BSgenome.Hsapiens.UCSC.hg38,
    pfm = pfm,
    assay = ATAC_ASSAY
  )

} else {

  message("Motifs are already present for ", ATAC_ASSAY, ". Skipping AddMotifs().")
}

cat("\nMotif object:\n")
print(Motifs(combined[[ATAC_ASSAY]]))


# ============================================================
# 5. SUBSET TO FETAL PT AND ADULT PT
# ============================================================

pt <- subset(
  x = combined,
  idents = c(FETAL_PT, ADULT_PT)
)

DefaultAssay(pt) <- ATAC_ASSAY
Idents(pt) <- GROUP_COLUMN

cat("\nPT cells:\n")
print(table(Idents(pt)))


# ============================================================
# 6. FIND DIFFERENTIALLY ACCESSIBLE PEAKS
#
# Fetal PT = ident.1
# Positive FC = fetal-biased, Negative FC = adult-biased
#
# logfc.threshold set to LOGFC_THRESHOLD (1) as requested,
# instead of 0 + a post-hoc 0.6 filter.
# ============================================================

da_pt <- FindMarkers(
  object = pt,
  ident.1 = FETAL_PT,
  ident.2 = ADULT_PT,
  assay = ATAC_ASSAY,
  test.use = "LR",
  latent.vars = DEPTH_COLUMN,
  min.pct = 0.05,
  logfc.threshold = LOGFC_THRESHOLD,
  only.pos = FALSE
)

write.csv(
  da_pt,
  file.path(OUTPUT_DIR, "PT_fetal_vs_adult_differential_accessibility.csv")
)

cat("\nTop differential peaks:\n")
print(head(da_pt))

cat("\nDA columns:\n")
print(colnames(da_pt))


# ============================================================
# 7. DETERMINE FOLD-CHANGE COLUMN
# ============================================================

if ("avg_log2FC" %in% colnames(da_pt)) {
  FC_COLUMN <- "avg_log2FC"
} else if ("avg_logFC" %in% colnames(da_pt)) {
  FC_COLUMN <- "avg_logFC"
} else {
  stop("Could not find avg_log2FC or avg_logFC in FindMarkers output.")
}

cat("\nUsing fold-change column:", FC_COLUMN, "\n")


# ============================================================
# 8. SPLIT INTO FETAL-BIASED AND ADULT-BIASED PEAKS
#
# SAME thresholds applied symmetrically, updated to logFC = 1:
#
# Fetal:  adjusted p < 0.05, log2FC > +1, pct fetal > 0.10
# Adult:  adjusted p < 0.05, log2FC < -1, pct adult > 0.10
# ============================================================

fetal_pt_peaks <- rownames(
  da_pt[
    da_pt$p_val_adj < 0.05 &
      da_pt[[FC_COLUMN]] > LOGFC_THRESHOLD &
      da_pt$pct.1 > 0.10,
    ,
    drop = FALSE
  ]
)

adult_pt_peaks <- rownames(
  da_pt[
    da_pt$p_val_adj < 0.05 &
      da_pt[[FC_COLUMN]] < -LOGFC_THRESHOLD &
      da_pt$pct.2 > 0.10,
    ,
    drop = FALSE
  ]
)

cat("\nFetal-biased peaks:", length(fetal_pt_peaks), "\n")
cat("Adult-biased peaks:", length(adult_pt_peaks), "\n")

if (length(fetal_pt_peaks) == 0) stop("No fetal-biased peaks passed the filters.")
if (length(adult_pt_peaks) == 0) stop("No adult-biased peaks passed the filters.")

write.table(
  fetal_pt_peaks,
  file.path(OUTPUT_DIR, "fetal_PT_more_accessible_peaks.txt"),
  quote = FALSE, row.names = FALSE, col.names = FALSE
)

write.table(
  adult_pt_peaks,
  file.path(OUTPUT_DIR, "adult_PT_more_accessible_peaks.txt"),
  quote = FALSE, row.names = FALSE, col.names = FALSE
)


# ============================================================
# 9. FIND PEAKS ACCESSIBLE IN FETAL OR ADULT PT
# ============================================================

open_pt_peaks <- AccessiblePeaks(
  object = pt,
  assay = ATAC_ASSAY,
  idents = c(FETAL_PT, ADULT_PT),
  min.cells = 10
)

cat("\nPeaks accessible in fetal or adult PT:", length(open_pt_peaks), "\n")


# ============================================================
# 10. GET PEAK-LEVEL SEQUENCE INFORMATION
# ============================================================

peak_metadata <- pt[[ATAC_ASSAY]][[]]

cat("\nPeak metadata columns:\n")
print(colnames(peak_metadata))

if (!"GC.percent" %in% colnames(peak_metadata)) {
  stop("GC.percent is missing. AddMotifs() or RegionStats() must be run before background matching.")
}


# ============================================================
# 11. CREATE BACKGROUND POOL
# ============================================================

directional_peaks <- union(fetal_pt_peaks, adult_pt_peaks)
candidate_background <- setdiff(open_pt_peaks, directional_peaks)

cat("\nCandidate background peaks:", length(candidate_background), "\n")

if (length(candidate_background) == 0) stop("No candidate background peaks are available.")


# ============================================================
# 12. GC-MATCHED BACKGROUND FOR FETAL PEAKS
# ============================================================

set.seed(123)

fetal_background <- MatchRegionStats(
  meta.feature = peak_metadata[candidate_background, , drop = FALSE],
  query.feature = peak_metadata[fetal_pt_peaks, , drop = FALSE],
  features.match = "GC.percent",
  n = min(50000, length(candidate_background))
)

cat("\nFetal background peaks:", length(fetal_background), "\n")


# ============================================================
# 13. GC-MATCHED BACKGROUND FOR ADULT PEAKS
# ============================================================

set.seed(123)

adult_background <- MatchRegionStats(
  meta.feature = peak_metadata[candidate_background, , drop = FALSE],
  query.feature = peak_metadata[adult_pt_peaks, , drop = FALSE],
  features.match = "GC.percent",
  n = min(50000, length(candidate_background))
)

cat("\nAdult background peaks:", length(adult_background), "\n")


# ============================================================
# 14. CREATE BACKGROUND + QUERY GRANGES
# ============================================================

all_peak_ranges <- granges(pt[[ATAC_ASSAY]])
names(all_peak_ranges) <- rownames(pt[[ATAC_ASSAY]])

missing_fetal_bg <- setdiff(fetal_background, names(all_peak_ranges))
missing_adult_bg <- setdiff(adult_background, names(all_peak_ranges))
missing_fetal_query <- setdiff(fetal_pt_peaks, names(all_peak_ranges))
missing_adult_query <- setdiff(adult_pt_peaks, names(all_peak_ranges))

if (length(missing_fetal_bg) > 0) stop("Some fetal background peaks are missing from GRanges.")
if (length(missing_adult_bg) > 0) stop("Some adult background peaks are missing from GRanges.")
if (length(missing_fetal_query) > 0) stop("Some fetal query peaks are missing from GRanges.")
if (length(missing_adult_query) > 0) stop("Some adult query peaks are missing from GRanges.")

fetal_background_granges <- all_peak_ranges[fetal_background]
adult_background_granges <- all_peak_ranges[adult_background]
fetal_PT_peak_granges <- all_peak_ranges[fetal_pt_peaks]
adult_PT_peak_granges <- all_peak_ranges[adult_pt_peaks]

message("Background and query GRanges successfully created.")


# ============================================================
# 15-18. SAVE PEAK NAMES / GRANGES / COORDINATE TABLES
# ============================================================

saveRDS(fetal_background, file.path(OUTPUT_DIR, "fetal_PT_background_peak_names.rds"))
saveRDS(adult_background, file.path(OUTPUT_DIR, "adult_PT_background_peak_names.rds"))
saveRDS(fetal_pt_peaks, file.path(OUTPUT_DIR, "fetal_PT_query_peak_names.rds"))
saveRDS(adult_pt_peaks, file.path(OUTPUT_DIR, "adult_PT_query_peak_names.rds"))

saveRDS(fetal_background_granges, file.path(OUTPUT_DIR, "fetal_PT_background_peaks_granges.rds"))
saveRDS(adult_background_granges, file.path(OUTPUT_DIR, "adult_PT_background_peaks_granges.rds"))
saveRDS(fetal_PT_peak_granges, file.path(OUTPUT_DIR, "fetal_PT_query_peaks_granges.rds"))
saveRDS(adult_PT_peak_granges, file.path(OUTPUT_DIR, "adult_PT_query_peaks_granges.rds"))

to_coord_df <- function(gr) {
  data.frame(
    peak = names(gr),
    chr = as.character(seqnames(gr)),
    start = start(gr),
    end = end(gr),
    stringsAsFactors = FALSE
  )
}

write.csv(to_coord_df(fetal_background_granges), file.path(OUTPUT_DIR, "fetal_PT_background_peaks_coordinates.csv"), row.names = FALSE)
write.csv(to_coord_df(adult_background_granges), file.path(OUTPUT_DIR, "adult_PT_background_peaks_coordinates.csv"), row.names = FALSE)
write.csv(to_coord_df(fetal_PT_peak_granges), file.path(OUTPUT_DIR, "fetal_PT_query_peaks_coordinates.csv"), row.names = FALSE)
write.csv(to_coord_df(adult_PT_peak_granges), file.path(OUTPUT_DIR, "adult_PT_query_peaks_coordinates.csv"), row.names = FALSE)

message("Background and query coordinate CSV files successfully saved.")


# ============================================================
# 19-20. RUN FETAL + ADULT MOTIF ENRICHMENT
# ============================================================

message("Running fetal PT motif enrichment...")

fetal_enriched_motifs <- FindMotifs(
  object = pt,
  features = fetal_pt_peaks,
  background = fetal_background,
  assay = ATAC_ASSAY
)

fetal_enriched_motifs$direction <- "Fetal_PT_more_accessible"

write.csv(fetal_enriched_motifs, file.path(OUTPUT_DIR, "fetal_PT_enriched_motifs.csv"))

message("Fetal motif enrichment complete.")

message("Running adult PT motif enrichment...")

adult_enriched_motifs <- FindMotifs(
  object = pt,
  features = adult_pt_peaks,
  background = adult_background,
  assay = ATAC_ASSAY
)

adult_enriched_motifs$direction <- "Adult_PT_more_accessible"

write.csv(adult_enriched_motifs, file.path(OUTPUT_DIR, "adult_PT_enriched_motifs.csv"))

message("Adult motif enrichment complete.")


# ============================================================
# 21-23. FILTER + SORT SIGNIFICANT ENRICHED MOTIFS
# (FDR < 0.05, fold enrichment > 1 — unchanged from original)
# ============================================================

fetal_significant_motifs <- fetal_enriched_motifs[
  fetal_enriched_motifs$p.adjust < 0.05 &
    fetal_enriched_motifs$fold.enrichment > 1,
  , drop = FALSE
]

adult_significant_motifs <- adult_enriched_motifs[
  adult_enriched_motifs$p.adjust < 0.05 &
    adult_enriched_motifs$fold.enrichment > 1,
  , drop = FALSE
]

if (nrow(fetal_significant_motifs) > 0) {
  fetal_significant_motifs <- fetal_significant_motifs[
    order(fetal_significant_motifs$p.adjust, -fetal_significant_motifs$fold.enrichment),
    , drop = FALSE
  ]
}

if (nrow(adult_significant_motifs) > 0) {
  adult_significant_motifs <- adult_significant_motifs[
    order(adult_significant_motifs$p.adjust, -adult_significant_motifs$fold.enrichment),
    , drop = FALSE
  ]
}

write.csv(fetal_significant_motifs, file.path(OUTPUT_DIR, "fetal_PT_significant_enriched_motifs.csv"))
write.csv(adult_significant_motifs, file.path(OUTPUT_DIR, "adult_PT_significant_enriched_motifs.csv"))


# ============================================================
# 24-25. PRINT TOP FETAL / ADULT MOTIFS
# ============================================================

cat("\n=====================================\n")
cat("TOP FETAL PT MOTIFS (ArchR-style peaks, logFC=1)\n")
cat("=====================================\n")

if (nrow(fetal_significant_motifs) > 0) {
  print(head(fetal_significant_motifs[, c("motif.name", "percent.observed", "percent.background", "fold.enrichment", "p.adjust")], 20))
} else {
  cat("No significant fetal motifs found.\n")
}

cat("\n=====================================\n")
cat("TOP ADULT PT MOTIFS (ArchR-style peaks, logFC=1)\n")
cat("=====================================\n")

if (nrow(adult_significant_motifs) > 0) {
  print(head(adult_significant_motifs[, c("motif.name", "percent.observed", "percent.background", "fold.enrichment", "p.adjust")], 20))
} else {
  cat("No significant adult motifs found.\n")
}


# ============================================================
# 26-27. PLOT TOP MOTIF SEQUENCE LOGOS
# ============================================================

if (nrow(fetal_significant_motifs) > 0) {
  n_fetal_plot <- min(6, nrow(fetal_significant_motifs))
  pdf(file.path(OUTPUT_DIR, "fetal_PT_top_motif_logos.pdf"), width = 10, height = 8)
  print(MotifPlot(object = pt, motifs = head(rownames(fetal_significant_motifs), n_fetal_plot), assay = ATAC_ASSAY))
  dev.off()
}

if (nrow(adult_significant_motifs) > 0) {
  n_adult_plot <- min(6, nrow(adult_significant_motifs))
  pdf(file.path(OUTPUT_DIR, "adult_PT_top_motif_logos.pdf"), width = 10, height = 8)
  print(MotifPlot(object = pt, motifs = head(rownames(adult_significant_motifs), n_adult_plot), assay = ATAC_ASSAY))
  dev.off()
}


# ============================================================
# 28. SAVE COMPLETE RESULTS
# ============================================================

saveRDS(
  list(
    differential_accessibility = da_pt,
    logfc_threshold_used = LOGFC_THRESHOLD,
    peak_set = "ArchR-style (archr_style_peaks.rds)",
    fetal_PT_peaks = fetal_pt_peaks,
    adult_PT_peaks = adult_pt_peaks,
    open_PT_peaks = open_pt_peaks,
    candidate_background = candidate_background,
    fetal_background = fetal_background,
    adult_background = adult_background,
    fetal_background_granges = fetal_background_granges,
    adult_background_granges = adult_background_granges,
    fetal_PT_peak_granges = fetal_PT_peak_granges,
    adult_PT_peak_granges = adult_PT_peak_granges,
    fetal_enriched_motifs = fetal_enriched_motifs,
    adult_enriched_motifs = adult_enriched_motifs,
    fetal_significant_motifs = fetal_significant_motifs,
    adult_significant_motifs = adult_significant_motifs
  ),
  file.path(OUTPUT_DIR, "PT_fetal_vs_adult_complete_motif_results_ArchR_peaks_logFC1.rds")
)


# ============================================================
# 29-30. SAVE OBJECT + SESSION INFO
# ============================================================

saveRDS(combined, file.path(OUTPUT_DIR, "combined_with_motif_information_ArchR_peaks.rds"))

capture.output(sessionInfo(), file = file.path(OUTPUT_DIR, "sessionInfo.txt"))


# ============================================================
# 31. FINAL SUMMARY
# ============================================================

cat("\n=====================================\n")
cat("ANALYSIS COMPLETE (ArchR-style peaks, logFC = 1)\n")
cat("=====================================\n")
cat("Fetal-biased query peaks:", length(fetal_pt_peaks), "\n")
cat("Adult-biased query peaks:", length(adult_pt_peaks), "\n")
cat("Fetal background peaks:", length(fetal_background), "\n")
cat("Adult background peaks:", length(adult_background), "\n")
cat("Significant fetal motifs:", nrow(fetal_significant_motifs), "\n")
cat("Significant adult motifs:", nrow(adult_significant_motifs), "\n")
cat("Results saved in:", normalizePath(OUTPUT_DIR), "\n")

message("Finished successfully.")
