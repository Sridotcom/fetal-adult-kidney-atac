# ============================================================
# ARCHR-STYLE PEAK CALLING (within Signac)
# on the combined fetal + adult object
#
# What this script does:
#   1. Calls peaks per group (celltype_stage) with MACS2,
#      using --call-summits (like ArchR does).
#   2. Resizes every peak to a FIXED WIDTH centered on its
#      summit (ArchR default = 501 bp), matching ArchR's
#      "fixed-width peaks" design.
#   3. Removes ENCODE blacklist regions.
#   4. Performs ArchR's ITERATIVE OVERLAP REMOVAL, first
#      within each group, then again across all groups
#      pooled together, so the final peak set has NO
#      overlapping peaks and keeps the most significant
#      peak whenever peaks from different groups collide.
#   5. Builds a new peak x cell count matrix from this new
#      peak set, wraps it in a new ChromatinAssay, and runs
#      RunTFIDF() on it (normalization).
#   6. Compares the new peak set to the ORIGINAL peak set
#      already stored in the object:
#         - total peak count
#         - total nucleotides covered
#         - peak width distributions
#         - example genome-browser views so you can eyeball
#           the difference
#
# IMPORTANT — please read before running:
#
#   - This assumes MACS2 is available on Wynton, either on
#     your PATH or via `module load`. Edit MACS2_PATH /
#     add a `system("module load ...")` call as needed for
#     your Wynton environment — I don't know your module
#     setup, so this is left as a placeholder.
#
#   - True ArchR peak calling also does a "reproducibility"
#     filter across biological replicates within each group
#     before the first merge tier. Your object doesn't look
#     like it's set up with per-group replicates, so this
#     script skips that step and goes straight to iterative
#     overlap removal per group. If you DO have replicate
#     structure (e.g. per-sample pseudobulk within
#     celltype_stage), tell me and I'll add that tier.
#
#   - The iterative overlap removal step uses the BPCells
#     package's `merge_peaks_iterative()`, which is a fast,
#     already-vetted implementation of exactly ArchR's
#     algorithm (rank by score, keep the top peak, drop
#     anything that overlaps it, repeat). A hand-rolled pure
#     R loop over a genome-wide peak set (often hundreds of
#     thousands of peaks) is either too slow or too easy to
#     get subtly wrong, so I'm relying on BPCells here rather
#     than reinventing it. Install with:
#         install.packages("BPCells")
#     (or see https://bnprks.github.io/BPCells/ if that
#     fails on Wynton — you may need remotes::install_github
#     ("bnprks/BPCells/r")). A slower pure-R fallback is
#     provided below in case BPCells truly can't be
#     installed, but prefer BPCells if at all possible.
#
#   - Calling MACS2 once per group on a whole-genome fragment
#     file is not fast. Budget real wall-clock time and
#     submit this as a proper Wynton batch job (qsub) with
#     enough memory (start around 64-128GB depending on how
#     many cells/fragments you have) rather than running it
#     on the login node.
#
#   - EXAMPLE_GENES below is a placeholder — swap in the PT
#     marker genes (or any loci) you actually want to eyeball.
# ============================================================

library(Signac)
library(Seurat)
library(GenomicRanges)
library(BSgenome.Hsapiens.UCSC.hg38)
library(ggplot2)
library(patchwork)

set.seed(123)


# ============================================================
# 1. INPUTS
# ============================================================

combined <- readRDS(
  "/wynton/group/loeb/srivishal/fetal_kidney/full_atac_pipeline/08.5_combining_objects/fetal_adult_combined_june.rds"
)

ATAC_ASSAY   <- "ATAC"
GROUP_COLUMN <- "celltype_stage"

NEW_ASSAY_NAME <- "ATAC_ArchR"

# MACS2 — confirmed working path in your macs2_env conda environment.
MACS2_PATH <- "/wynton/home/loeb/srivishal/miniconda3/envs/macs2_env/bin/macs2"

EFFECTIVE_GENOME_SIZE <- 2.7e9   # hg38
PEAK_WIDTH             <- 501     # ArchR default fixed width
MIN_CELLS_PER_GROUP    <- 50      # skip groups too small for MACS2 to be reliable

OUTPUT_DIR <- "PT_fetal_adult_ArchR_style_peaks"
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

MACS2_TMP_DIR <- file.path(OUTPUT_DIR, "macs2_tmp")
dir.create(MACS2_TMP_DIR, recursive = TRUE, showWarnings = FALSE)

# Loci to eyeball at the end — REPLACE with genes you care about
EXAMPLE_GENES <- c("LRP2", "SLC34A1", "CUBN")


# ============================================================
# 2. CHECK INPUTS
# ============================================================

cat("\nAvailable assays:\n")
print(Assays(combined))

if (!ATAC_ASSAY %in% Assays(combined)) {
  stop("ATAC assay not found. Available assays: ", paste(Assays(combined), collapse = ", "))
}

if (!GROUP_COLUMN %in% colnames(combined[[]])) {
  stop("Metadata column not found: ", GROUP_COLUMN)
}

DefaultAssay(combined) <- ATAC_ASSAY
Idents(combined) <- GROUP_COLUMN

cat("\nGroup sizes (", GROUP_COLUMN, "):\n", sep = "")
group_sizes <- table(Idents(combined))
print(group_sizes)

groups_to_call <- names(group_sizes)[group_sizes >= MIN_CELLS_PER_GROUP]
groups_dropped <- setdiff(names(group_sizes), groups_to_call)

if (length(groups_dropped) > 0) {
  cat(
    "\nSkipping these groups for MACS2 peak calling (< ",
    MIN_CELLS_PER_GROUP, " cells):\n", sep = ""
  )
  print(groups_dropped)
}


# ============================================================
# 3. CAPTURE THE ORIGINAL PEAK SET (for later comparison)
# ============================================================

original_peaks <- granges(combined[[ATAC_ASSAY]])
names(original_peaks) <- rownames(combined[[ATAC_ASSAY]])

cat("\nOriginal peak set:", length(original_peaks), "peaks\n")


# ============================================================
# 4. LOAD BLACKLIST (ENCODE hg38, shipped with Signac)
# ============================================================

blacklist_regions <- tryCatch(
  Signac::blacklist_hg38_unified,
  error = function(e) {
    warning(
      "Could not find Signac::blacklist_hg38_unified for your ",
      "installed Signac version — check the exact object name ",
      "with data(package = 'Signac') and update this line. ",
      "Continuing WITHOUT blacklist filtering."
    )
    GRanges()
  }
)

cat("\nBlacklist regions loaded:", length(blacklist_regions), "\n")


# ============================================================
# 5. CALL PEAKS PER GROUP WITH MACS2 (--call-summits)
#
# combine.peaks = FALSE so we get back a per-group list and
# can do the fixed-width + iterative-merge steps ourselves,
# rather than Signac's default GenomicRanges::reduce() merge
# (which just unions peak boundaries and throws away
# score/summit information — not what ArchR does).
# ============================================================

# CHECKPOINT: this step is by far the slowest part of the whole
# script (splitting multi-hundred-million-line fragment files per
# group, then running MACS2 per group). If a bug further down the
# script causes a crash, we do NOT want to redo this from scratch —
# so cache the raw result to disk and reuse it on any re-run.
RAW_PEAKS_CACHE <- file.path(OUTPUT_DIR, "raw_macs2_peaks_per_group.rds")

if (file.exists(RAW_PEAKS_CACHE)) {

  message(
    "Found cached raw MACS2 output at ", RAW_PEAKS_CACHE,
    " — loading it instead of re-running CallPeaks(). ",
    "Delete this file if you want to force a full re-run of MACS2."
  )

  peaks_per_group <- readRDS(RAW_PEAKS_CACHE)

} else {

  cat("\nCalling peaks per group with MACS2 (this can take a while)...\n")

  peaks_per_group <- CallPeaks(
    object               = combined,
    assay                = ATAC_ASSAY,
    group.by             = GROUP_COLUMN,
    idents               = groups_to_call,
    macs2.path           = MACS2_PATH,
    outdir               = MACS2_TMP_DIR,
    fragment.tempdir     = MACS2_TMP_DIR,
    effective.genome.size = EFFECTIVE_GENOME_SIZE,
    combine.peaks        = FALSE,
    additional.args      = "--call-summits",
    cleanup              = TRUE,
    verbose              = TRUE
  )

  # CallPeaks with a single-element idents list may return a
  # GRanges instead of a list — normalize to a named list.
  if (!is.list(peaks_per_group)) {
    peaks_per_group <- setNames(list(peaks_per_group), groups_to_call[1])
  }

  saveRDS(peaks_per_group, RAW_PEAKS_CACHE)
}

cat("\nRaw MACS2 peaks called per group:\n")
print(sapply(peaks_per_group, length))


# ============================================================
# 6. HELPER: resize to fixed width around the summit,
#    clip to chromosome bounds, drop blacklist overlaps
# ============================================================

hg38_seqlengths <- seqlengths(BSgenome.Hsapiens.UCSC.hg38)

resize_and_filter_group_peaks <- function(gr, width, blacklist, chrom_lengths) {

  # Signac's narrowPeak parser reports:
  #   relative_summit_position = summit offset from peak start
  # Absolute summit position (1-based):
  summit_pos <- start(gr) + gr$relative_summit_position

  half_down <- floor(width / 2)
  half_up   <- width - half_down - 1

  # IMPORTANT: pass seqnames as a plain character vector, not
  # seqnames(gr) directly. seqnames(gr) is an Rle that carries
  # over ALL of gr's original seqlevels (often hundreds of alt
  # contigs/scaffolds inherited from the Cell Ranger reference),
  # and subsetting a GRanges by row never drops unused seqlevels.
  # Those stale, unused levels don't exist in chrom_lengths
  # (BSgenome.Hsapiens.UCSC.hg38's seqlengths), and assigning
  # seqlengths() against a mismatched set of names is what causes
  # "subscript contains invalid names" below.
  fixed <- GRanges(
    seqnames = as.character(seqnames(gr)),
    ranges   = IRanges(
      start = summit_pos - half_down,
      end   = summit_pos + half_up
    ),
    strand = "*"
  )

  mcols(fixed)$score   <- gr$neg_log10qvalue_summit
  mcols(fixed)$name    <- gr$name

  # keep only standard chromosomes we have lengths for
  keep_chr <- as.character(seqnames(fixed)) %in% names(chrom_lengths)
  fixed <- fixed[keep_chr]

  # belt-and-suspenders: explicitly drop any remaining unused
  # seqlevels so what's left matches chrom_lengths exactly
  seqlevels(fixed) <- seqlevelsInUse(fixed)

  seqlengths(fixed) <- chrom_lengths[seqlevels(fixed)]
  fixed <- trim(fixed)                       # clip any out-of-bound ranges
  fixed <- fixed[width(fixed) == width]       # drop peaks clipped to a shorter width

  if (length(blacklist) > 0) {
    fixed <- fixed[!overlapsAny(fixed, blacklist)]
  }

  fixed
}


# ============================================================
# 7. ITERATIVE OVERLAP REMOVAL
#
# Primary path: BPCells::merge_peaks_iterative()
# Fallback: a simple (slower) pure-R greedy implementation,
# only intended for small peak sets / sanity checks.
# ============================================================

have_bpcells <- requireNamespace("BPCells", quietly = TRUE)

if (!have_bpcells) {
  message(
    "BPCells is not installed — falling back to a pure-R ",
    "iterative overlap removal. This will be noticeably ",
    "slower on genome-wide peak sets. Consider ",
    "install.packages('BPCells') and re-running this step."
  )
}

iterative_overlap_removal <- function(gr, score_col = "score") {

  if (length(gr) == 0) return(gr)

  # peaks must be pre-ordered by descending priority
  gr <- gr[order(-mcols(gr)[[score_col]])]

  if (have_bpcells) {
    merged <- BPCells::merge_peaks_iterative(gr)

    # BPCells::merge_peaks_iterative() does not preserve mcols -- it
    # strips them entirely and returns bare ranges. It DOES guarantee
    # the returned ranges are an exact subset of the input `gr`, so
    # re-attach the original metadata (score, name, etc.) by matching
    # coordinates back to `gr`.
    idx <- GenomicRanges::match(merged, gr)
    if (anyNA(idx)) {
      stop(
        "iterative_overlap_removal: BPCells::merge_peaks_iterative() ",
        "returned ", sum(is.na(idx)), " ranges that do not exactly ",
        "match the input -- cannot safely re-attach metadata."
      )
    }
    mcols(merged) <- mcols(gr)[idx, , drop = FALSE]
    return(merged)
  }

  # --- pure-R fallback (greedy, one-at-a-time) ---
  keep <- logical(length(gr))
  remaining_idx <- seq_along(gr)

  while (length(remaining_idx) > 0) {
    top <- remaining_idx[1]
    keep[top] <- TRUE
    ov <- findOverlaps(gr[remaining_idx], gr[top])
    drop <- remaining_idx[unique(queryHits(ov))]
    remaining_idx <- setdiff(remaining_idx, drop)
  }

  gr[keep]
}


# ============================================================
# 8. TIER 1 — fixed-width + blacklist filter + iterative
#    overlap removal WITHIN each group
# ============================================================

cat("\nResizing to fixed width, filtering blacklist, and running\n")
cat("within-group iterative overlap removal...\n")

group_peaks_final <- lapply(names(peaks_per_group), function(g) {

  fixed <- resize_and_filter_group_peaks(
    gr            = peaks_per_group[[g]],
    width         = PEAK_WIDTH,
    blacklist     = blacklist_regions,
    chrom_lengths = hg38_seqlengths
  )

  merged <- iterative_overlap_removal(fixed, score_col = "score")
  mcols(merged)$group <- g

  cat("  ", g, ": ", length(fixed), " fixed-width peaks -> ",
      length(merged), " after within-group merge\n", sep = "")

  merged
})
names(group_peaks_final) <- names(peaks_per_group)


# ============================================================
# 9. TIER 2 — pool across groups, score-normalize, and run
#    iterative overlap removal ACROSS groups
#
# ArchR re-normalizes scores across samples/groups before the
# cross-group merge (since raw MACS2 scores aren't directly
# comparable across groups with different depth/cell counts).
# Here each group's peaks are converted to within-group score
# QUANTILES (0-1) before pooling, which is the same idea.
# ============================================================

cat("\nPooling peaks across groups and running cross-group\n")
cat("iterative overlap removal...\n")

pooled_peaks <- unlist(GRangesList(lapply(group_peaks_final, function(gr) {
  gr$score_quantile <- rank(gr$score) / length(gr$score)
  gr
})))

archr_style_peaks <- iterative_overlap_removal(pooled_peaks, score_col = "score_quantile")

# drop the merge-only bookkeeping columns, keep it clean
missing_cols <- setdiff(c("group", "score"), colnames(mcols(archr_style_peaks)))
if (length(missing_cols) > 0) {
  stop(
    "Expected columns missing from archr_style_peaks mcols: ",
    paste(missing_cols, collapse = ", "),
    ". Columns present: ", paste(colnames(mcols(archr_style_peaks)), collapse = ", ")
  )
}
mcols(archr_style_peaks) <- mcols(archr_style_peaks)[, c("group", "score"), drop = FALSE]
names(archr_style_peaks) <- paste0(
  seqnames(archr_style_peaks), "-",
  start(archr_style_peaks), "-",
  end(archr_style_peaks)
)

cat("\nFinal ArchR-style peak set:", length(archr_style_peaks), "peaks\n")
cat("Any residual overlaps? ", any(countOverlaps(archr_style_peaks) > 1), "\n")

saveRDS(archr_style_peaks, file.path(OUTPUT_DIR, "archr_style_peaks.rds"))

rtracklayer::export.bed(
  archr_style_peaks,
  file.path(OUTPUT_DIR, "archr_style_peaks.bed")
)


# ============================================================
# 10. BUILD NEW PEAK x CELL MATRIX, NEW ASSAY, RunTFIDF()
# ============================================================

cat("\nBuilding new peak x cell count matrix (FeatureMatrix)...\n")

new_counts <- FeatureMatrix(
  fragments = Fragments(combined[[ATAC_ASSAY]]),
  features  = archr_style_peaks,
  cells     = colnames(combined)
)

new_chrom_assay <- CreateChromatinAssay(
  counts    = new_counts,
  fragments = Fragments(combined[[ATAC_ASSAY]]),
  genome    = "hg38"
)

combined[[NEW_ASSAY_NAME]] <- new_chrom_assay

DefaultAssay(combined) <- NEW_ASSAY_NAME
combined <- RunTFIDF(combined, assay = NEW_ASSAY_NAME)

cat("\nNew assay added: ", NEW_ASSAY_NAME, "\n")
print(combined[[NEW_ASSAY_NAME]])

saveRDS(combined, file.path(OUTPUT_DIR, "combined_with_archr_style_peaks.rds"))


# ============================================================
# 11. COMPARISON — original peak set vs ArchR-style peak set
# ============================================================

original_peaks_reduced <- GenomicRanges::reduce(original_peaks)

comparison <- data.frame(
  metric = c(
    "Total peaks",
    "Total nucleotides covered",
    "Median peak width",
    "Mean peak width"
  ),
  original = c(
    length(original_peaks),
    sum(width(original_peaks_reduced)),
    median(width(original_peaks)),
    round(mean(width(original_peaks)), 1)
  ),
  archr_style = c(
    length(archr_style_peaks),
    sum(width(archr_style_peaks)),
    median(width(archr_style_peaks)),
    round(mean(width(archr_style_peaks)), 1)
  )
)

cat("\n=====================================\n")
cat("ORIGINAL vs ARCHR-STYLE PEAK SET\n")
cat("=====================================\n")
print(comparison)

write.csv(
  comparison,
  file.path(OUTPUT_DIR, "peak_set_comparison_summary.csv"),
  row.names = FALSE
)

# overlap between the two sets, for context
pct_original_recovered <- mean(overlapsAny(original_peaks, archr_style_peaks)) * 100
pct_new_novel          <- mean(!overlapsAny(archr_style_peaks, original_peaks)) * 100

cat(
  "\n% of original peaks that overlap an ArchR-style peak: ",
  round(pct_original_recovered, 1), "%\n", sep = ""
)
cat(
  "% of ArchR-style peaks with NO overlap in the original set (novel): ",
  round(pct_new_novel, 1), "%\n", sep = ""
)


# ============================================================
# 12. VISUAL COMPARISON — "how do the peaks look by eye"
# ============================================================

# 12a. Peak width distributions
width_df <- rbind(
  data.frame(width = width(original_peaks), peak_set = "Original"),
  data.frame(width = width(archr_style_peaks), peak_set = "ArchR-style")
)

width_plot <- ggplot(width_df, aes(x = width, fill = peak_set)) +
  geom_histogram(position = "identity", alpha = 0.5, bins = 100) +
  labs(
    title = "Peak width distribution: original vs ArchR-style",
    x = "Peak width (bp)", y = "Count"
  ) +
  theme_minimal()

ggsave(
  file.path(OUTPUT_DIR, "peak_width_distribution_comparison.pdf"),
  width_plot, width = 8, height = 5
)

# 12b. Genome-browser style view at example loci, both peak
# sets shown as separate annotation tracks so you can eyeball
# peak shape/placement directly.

DefaultAssay(combined) <- ATAC_ASSAY

pdf(file.path(OUTPUT_DIR, "example_locus_peak_comparison.pdf"), width = 10, height = 6)

for (gene in EXAMPLE_GENES) {

  p <- tryCatch({
    CoveragePlot(
      object   = combined,
      region   = gene,
      assay    = ATAC_ASSAY,
      group.by = GROUP_COLUMN,
      ranges   = original_peaks,
      ranges.title = "Original peaks",
      extend.upstream = 5000,
      extend.downstream = 5000
    ) /
      CoveragePlot(
        object   = combined,
        region   = gene,
        assay    = ATAC_ASSAY,
        group.by = GROUP_COLUMN,
        ranges   = archr_style_peaks,
        ranges.title = "ArchR-style peaks",
        extend.upstream = 5000,
        extend.downstream = 5000
      )
  }, error = function(e) {
    message("Could not plot region for gene ", gene, ": ", conditionMessage(e))
    NULL
  })

  if (!is.null(p)) print(p)
}

dev.off()

cat(
  "\nSaved side-by-side peak comparison plots for: ",
  paste(EXAMPLE_GENES, collapse = ", "),
  "\nto ", file.path(OUTPUT_DIR, "example_locus_peak_comparison.pdf"), "\n"
)


# ============================================================
# 13. SESSION INFO
# ============================================================

capture.output(sessionInfo(), file = file.path(OUTPUT_DIR, "sessionInfo.txt"))

cat("\n=====================================\n")
cat("ARCHR-STYLE PEAK CALLING COMPLETE\n")
cat("=====================================\n")
cat("Results saved in:", normalizePath(OUTPUT_DIR), "\n")
message("Finished successfully.")
