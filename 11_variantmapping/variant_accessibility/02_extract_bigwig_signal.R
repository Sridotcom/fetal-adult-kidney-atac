library(data.table)

# ============================================================
# 1. DIRECTORIES
# ============================================================

variant_dir <- "/wynton/group/loeb/srivishal/fetal_kidney/full_atac_pipeline/11_variantmapping/variant_accessibility"

adult_dir <- "/wynton/group/loeb/srivishal/fetal_kidney/full_atac_pipeline/10_bigwigs/june_bigwigs/adult_macs2bigwigs"

fetal_dir <- "/wynton/group/loeb/srivishal/fetal_kidney/full_atac_pipeline/10_bigwigs/june_fetal/macs2_bigwigs"

# Change this if megadepth is somewhere else
MEGADEPTH <- "/wynton/home/loeb/srivishal/miniconda3/envs/megadepth_env/bin/megadepth"


# ============================================================
# 2. INPUT FILE
# ============================================================

variant_file <- file.path(
  variant_dir,
  "variants_500bp_windows_metadata.tsv"
)

if (!file.exists(variant_file)) {
  stop("Variant file does not exist: ", variant_file)
}

variants_bed <- fread(variant_file)

cat(
  "Variant metadata:",
  nrow(variants_bed),
  "rows x",
  ncol(variants_bed),
  "columns\n"
)


# ============================================================
# 3. DETERMINE BED COLUMNS
# ============================================================

cat("\nVariant columns:\n")
print(names(variants_bed))

# Try to automatically identify chromosome/start/end columns
chr_candidates <- c("chr", "chrom", "chromosome")
start_candidates <- c("start", "window_start")
end_candidates <- c("end", "stop", "window_end")

chr_col <- chr_candidates[
  chr_candidates %in% names(variants_bed)
][1]

start_col <- start_candidates[
  start_candidates %in% names(variants_bed)
][1]

end_col <- end_candidates[
  end_candidates %in% names(variants_bed)
][1]


if (is.na(chr_col) ||
    is.na(start_col) ||
    is.na(end_col)) {

  stop(
    "Could not automatically identify chr/start/end columns.\n",
    "Available columns: ",
    paste(names(variants_bed), collapse = ", ")
  )
}


cat("\nUsing BED columns:\n")
cat("Chromosome:", chr_col, "\n")
cat("Start:", start_col, "\n")
cat("End:", end_col, "\n")


# ============================================================
# 4. CREATE BED FILE FOR MEGADEPTH
# ============================================================

variants_bed[, row_id := .I]

bed_for_md <- variants_bed[
  ,
  .(
    chr = get(chr_col),
    start = get(start_col),
    end = get(end_col),
    row_id = row_id
  )
]

# --- FIX: pin down exact types up front ---------------------
# megadepth's --annotation output echoes back the chr/start/end it
# processed for each interval. The fix below joins signal values
# back to bed_for_md using those coordinates instead of assuming
# megadepth preserves row order (it doesn't, in general -- see the
# note in extract_bigwig_signal() below). Coercing types here
# guarantees that join lines up cleanly (e.g. no integer vs. double
# mismatches) with the coercions applied to megadepth's output.
bed_for_md[, chr := as.character(chr)]
bed_for_md[, start := as.integer(start)]
bed_for_md[, end := as.integer(end)]
# --------------------------------------------------------------

bed_file <- file.path(
  variant_dir,
  "variants_500bp_windows_for_megadepth.bed"
)

fwrite(
  bed_for_md,
  bed_file,
  sep = "\t",
  col.names = FALSE
)

cat(
  "\nBED file written:",
  bed_file,
  "\n"
)

cat(
  "BED rows:",
  nrow(bed_for_md),
  "\n"
)


# ============================================================
# 5. FIND ADULT/FETAL BIGWIGS
# ============================================================

adult_files <- list.files(
  adult_dir,
  pattern = "_adult_treat_pileup\\.bw$",
  full.names = TRUE
)

fetal_files <- list.files(
  fetal_dir,
  pattern = "_fetal_treat_pileup\\.bw$",
  full.names = TRUE
)


cat(
  "\nAdult BigWigs found:",
  length(adult_files),
  "\n"
)

print(basename(adult_files))


cat(
  "\nFetal BigWigs found:",
  length(fetal_files),
  "\n"
)

print(basename(fetal_files))


if (length(adult_files) == 0) {
  stop(
    "No adult treat_pileup BigWigs found in: ",
    adult_dir
  )
}

if (length(fetal_files) == 0) {
  stop(
    "No fetal treat_pileup BigWigs found in: ",
    fetal_dir
  )
}


# ============================================================
# 6. CHECK MEGADEPTH
# ============================================================

megadepth_path <- Sys.which(MEGADEPTH)

if (megadepth_path == "") {
  stop(
    "megadepth was not found in PATH.\n",
    "Run `which megadepth` in the terminal and set MEGADEPTH ",
    "to the full executable path."
  )
}

cat(
  "\nUsing megadepth:",
  megadepth_path,
  "\n"
)


# ============================================================
# 7. FUNCTION TO EXTRACT SIGNAL FROM ONE BIGWIG
#
# THE BUG THIS FIXES:
#   megadepth does NOT guarantee its --annotation output rows are
#   in the same order as your input BED file. Per megadepth's own
#   --help text: "The default is to output annotation coverage in
#   the order chromosomes appear in the annotation BED file" --
#   i.e. it groups output into contiguous blocks per chromosome.
#   If variants_500bp_windows_metadata.tsv isn't already sorted so
#   every row for a given chromosome is contiguous (unlikely, since
#   it's ordered by variant/SNP list, not position), megadepth's
#   output row order silently diverges from your input row order.
#   The old code assumed row i of the annotation output == row i of
#   variants_bed (`row_id <- seq_len(nrow(dt))`), and only checked
#   that the ROW COUNT matched -- not that the rows were actually
#   the same variant. That's why some "top accessibility" celltype
#   calls didn't match what you saw in IGV: the signal value
#   attached to a given variant's row could belong to a completely
#   different variant's window.
#
#   Fix: megadepth's annotation output includes the chr/start/end
#   for every interval it processed (columns 2-4 of its 5-column
#   output). Join back to your original windows using those
#   coordinates instead of row position -- correct regardless of
#   how megadepth reorders things internally.
# ============================================================

extract_bigwig_signal <- function(bigwig_file, stage) {

  filename <- basename(bigwig_file)

  celltype <- sub(
    "_treat_pileup\\.bw$",
    "",
    filename
  )

  cat(
    "\n============================================================\n",
    "Processing: ", filename, "\n",
    "Cell type: ", celltype, "\n",
    "Stage: ", stage, "\n",
    "============================================================\n",
    sep = ""
  )

  output_prefix <- file.path(
    variant_dir,
    paste0(
      "megadepth_",
      celltype
    )
  )

  annotation_file <- paste0(
    output_prefix,
    ".annotation.tsv"
  )

  # Remove an old output file if one exists
  if (file.exists(annotation_file)) {
    file.remove(annotation_file)
  }

  # ----------------------------------------------------------
  # Run Megadepth
  #
  # NOTE: --op sum matches what you actually asked for ("sum up
  # peaks across the window"). Just be aware when eyeballing IGV
  # that this is TOTAL AREA under the coverage curve across the
  # whole 501bp window, not the tallest single point in the
  # window. A short-but-wide peak can out-sum a tall-but-narrow
  # one, so "highest sum" and "looks tallest in IGV" won't always
  # agree even with the row-matching bug fixed -- that's expected,
  # not a bug.
  # ----------------------------------------------------------

  cmd <- sprintf(
    "%s %s --annotation %s --op sum --prefix %s --no-annotation-stdout",
    shQuote(megadepth_path),
    shQuote(bigwig_file),
    shQuote(bed_file),
    shQuote(output_prefix)
  )

  cat(
    "\nRunning:\n",
    cmd,
    "\n"
  )

  status <- system(cmd)

  cat(
    "Megadepth exit status:",
    status,
    "\n"
  )

  if (status != 0) {
    stop(
      "Megadepth failed for:\n",
      bigwig_file,
      "\nExit status: ",
      status
    )
  }

  if (!file.exists(annotation_file)) {

    cat(
      "\nExpected annotation file:\n",
      annotation_file,
      "\n"
    )

    cat("\nFiles created with this prefix:\n")

    possible_files <- list.files(
      variant_dir,
      pattern = paste0(
        "^",
        basename(output_prefix)
      ),
      full.names = TRUE
    )

    print(possible_files)

    stop(
      "Megadepth finished but annotation file was not created:\n",
      annotation_file
    )
  }

  # ----------------------------------------------------------
  # Read Megadepth output
  #
  # megadepth's --annotation output format is 5 columns:
  #   V1 = megadepth's own internal processing index
  #        (NOT the same as your input BED row order -- ignored)
  #   V2 = chr
  #   V3 = start
  #   V4 = end
  #   V5 = summary value (sum, since --op sum was used)
  # ----------------------------------------------------------

  dt <- fread(
    annotation_file,
    header = FALSE
  )

  cat(
    "Annotation rows:",
    nrow(dt),
    "\n"
  )

  cat(
    "Annotation columns:",
    ncol(dt),
    "\n"
  )

  if (nrow(dt) != nrow(variants_bed)) {
    stop(
      "Row count mismatch for ",
      filename,
      "\nExpected: ",
      nrow(variants_bed),
      "\nObserved: ",
      nrow(dt)
    )
  }

  if (ncol(dt) < 4) {
    stop(
      "Megadepth output has fewer than 4 columns for ",
      filename,
      "\nColumns found: ",
      ncol(dt)
    )
  }

  # Megadepth's own reported chr/start/end -- use these as the
  # join key instead of trusting row order.
  n_dt_cols <- ncol(dt)
  setnames(
    dt,
    old = names(dt)[(n_dt_cols - 3):n_dt_cols],
    new = c("md_chr", "md_start", "md_end", "md_signal")
  )
  dt[, md_chr   := as.character(md_chr)]
  dt[, md_start := as.integer(md_start)]
  dt[, md_end   := as.integer(md_end)]

  # ----------------------------------------------------------
  # Some of your variant windows share the EXACT same chr/start/end
  # (two different SNPs whose +/-250bp windows happen to land on
  # the same 500bp bin). megadepth still reports one output row per
  # line in the BED file it was given, so those duplicate windows
  # appear more than once in dt. If we joined bed_for_md straight
  # against dt on chr/start/end, each duplicate pair would match
  # every combination of itself (a 2x2 match instead of 2 rows),
  # inflating the row count -- which is exactly the "expected 6114,
  # got 6116" error. Collapse dt to one row per unique coordinate
  # first, so the join is always many-to-one.
  # ----------------------------------------------------------

  dup_check <- dt[, .(n_vals = uniqueN(md_signal)), by = .(md_chr, md_start, md_end)]
  inconsistent_dups <- dup_check[n_vals > 1]
  if (nrow(inconsistent_dups) > 0) {
    stop(
      "Found ", nrow(inconsistent_dups), " duplicate window(s) in ",
      filename, " where megadepth reported DIFFERENT signal values ",
      "for the exact same chr/start/end. That shouldn't happen for ",
      "identical coordinates -- something is off with the BED file ",
      "or the megadepth run. First few:\n",
      paste(capture.output(print(head(inconsistent_dups))), collapse = "\n")
    )
  }

  n_dup_coords <- sum(duplicated(bed_for_md, by = c("chr", "start", "end")))
  if (n_dup_coords > 0) {
    cat(
      "\nNote: ", n_dup_coords, " variant window(s) in this dataset share ",
      "chr/start/end coordinates with another variant window (i.e. two or ",
      "more SNPs fall in the same 500bp bin). They'll correctly get the ",
      "same signal value here since it's literally the same genomic ",
      "window -- just flagging it in case it matters for how you count ",
      "or interpret unique SNPs downstream.\n",
      sep = ""
    )
  }

  dt_unique <- unique(dt, by = c("md_chr", "md_start", "md_end"))

  # ----------------------------------------------------------
  # Coordinate-based join back to the original variant windows.
  # This is the actual fix: no assumption about row order at all.
  # ----------------------------------------------------------

  joined <- merge(
    bed_for_md,
    dt_unique[, .(md_chr, md_start, md_end, md_signal)],
    by.x = c("chr", "start", "end"),
    by.y = c("md_chr", "md_start", "md_end"),
    all.x = TRUE,
    sort = FALSE
  )

  n_missing <- sum(is.na(joined$md_signal))
  if (n_missing > 0) {
    stop(
      "After coordinate-based join, ", n_missing,
      " variant window(s) did not get a megadepth signal value for ",
      filename,
      ".\nThis usually means a chr/start/end mismatch between your ",
      "BED file and this BigWig's chromosome naming (e.g. 'chr1' vs '1') ",
      "or an off-by-one in how the windows were built. Check bed_file: ",
      bed_file
    )
  }

  if (nrow(joined) != nrow(bed_for_md)) {
    stop(
      "Row count changed after coordinate join for ", filename,
      " even after de-duplicating by coordinate. Expected ",
      nrow(bed_for_md), " rows, got ", nrow(joined),
      ". This means something beyond simple duplicate windows is going ",
      "on -- worth inspecting bed_for_md and dt_unique directly before ",
      "re-running."
    )
  }

  # Make sure row order matches bed_for_md's original row_id order
  setorder(joined, row_id)

  # --- Diagnostic: how much did the OLD (buggy) approach differ? ---
  old_naive_signal <- as.numeric(dt$md_signal)
  new_correct_signal <- as.numeric(joined$md_signal)
  n_disagree <- sum(old_naive_signal != new_correct_signal, na.rm = TRUE)
  if (n_disagree > 0) {
    cat(
      "\n*** DIAGNOSTIC: the old row-position-based matching would have\n",
      "*** assigned a DIFFERENT signal value than the coordinate-based\n",
      "*** join for ", n_disagree, " out of ", nrow(joined),
      " variant windows in this file.\n",
      "*** This confirms the row-order bug was actively affecting your\n",
      "*** results for ", celltype, ".\n",
      sep = ""
    )
  } else {
    cat(
      "\nDiagnostic: old and new matching agree for all rows in this file ",
      "(this file's chromosomes happened to already be contiguous in the ",
      "BED file, so the bug didn't bite here -- but it likely still bit ",
      "other files/celltypes where chromosomes are more interleaved).\n",
      sep = ""
    )
  }

  result <- data.table(
    row_id = joined$row_id,
    signal = new_correct_signal
  )

  setnames(
    result,
    "signal",
    celltype
  )

  cat(
    "Successfully extracted:",
    celltype,
    "\n"
  )

  cat(
    "Signal range:",
    min(result[[celltype]], na.rm = TRUE),
    "to",
    max(result[[celltype]], na.rm = TRUE),
    "\n"
  )

  return(result)
}

# ============================================================
# 8. EXTRACT ALL ADULT BIGWIG SIGNALS
# ============================================================

adult_list <- lapply(
  adult_files,
  extract_bigwig_signal,
  stage = "adult"
)


# ============================================================
# 9. EXTRACT ALL FETAL BIGWIG SIGNALS
# ============================================================

fetal_list <- lapply(
  fetal_files,
  extract_bigwig_signal,
  stage = "fetal"
)


# ============================================================
# 10. COMBINE ALL SIGNAL TABLES
# ============================================================

df_list <- c(
  adult_list,
  fetal_list
)


if (length(df_list) == 0) {
  stop(
    "No signal tables were generated."
  )
}


signal_table <- Reduce(
  function(x, y) {
    merge(
      x,
      y,
      by = "row_id",
      all = TRUE
    )
  },
  df_list
)


cat(
  "\nCombined signal table:",
  nrow(signal_table),
  "rows x",
  ncol(signal_table),
  "columns\n"
)


# ============================================================
# 11. MERGE WITH VARIANT METADATA
# ============================================================

summary <- merge(
  variants_bed,
  signal_table,
  by = "row_id",
  all.x = TRUE,
  sort = FALSE
)


cat(
  "\nMerged summary:",
  nrow(summary),
  "rows x",
  ncol(summary),
  "columns\n"
)


# ============================================================
# 12. IDENTIFY ADULT/FETAL SIGNAL COLUMNS
# ============================================================

adult_cols <- grep(
  "_adult$",
  names(summary),
  value = TRUE
)

fetal_cols <- grep(
  "_fetal$",
  names(summary),
  value = TRUE
)


cat(
  "\nAdult columns:",
  length(adult_cols),
  "\n"
)

print(adult_cols)


cat(
  "\nFetal columns:",
  length(fetal_cols),
  "\n"
)

print(fetal_cols)


if (length(adult_cols) == 0) {
  stop("No adult signal columns found.")
}

if (length(fetal_cols) == 0) {
  stop("No fetal signal columns found.")
}


# ============================================================
# 13. ADULT/FETAL MAX ACCESSIBILITY
# ============================================================

summary[
  ,
  adult_max := do.call(
    pmax,
    c(.SD, na.rm = TRUE)
  ),
  .SDcols = adult_cols
]


summary[
  ,
  fetal_max := do.call(
    pmax,
    c(.SD, na.rm = TRUE)
  ),
  .SDcols = fetal_cols
]


summary[
  is.infinite(adult_max),
  adult_max := NA_real_
]

summary[
  is.infinite(fetal_max),
  fetal_max := NA_real_
]


# ============================================================
# 14. ACCESSIBILITY RATIOS
# ============================================================

summary[
  ,
  fetal_to_adult_ratio :=
    fifelse(
      adult_max > 0,
      fetal_max / adult_max,
      NA_real_
    )
]


summary[
  ,
  adult_to_fetal_ratio :=
    fifelse(
      fetal_max > 0,
      adult_max / fetal_max,
      NA_real_
    )
]


# ============================================================
# 15. TOP ADULT CELL TYPE
# ============================================================

adult_matrix <- as.matrix(
  summary[, ..adult_cols]
)

adult_matrix_for_max <- adult_matrix

adult_matrix_for_max[
  is.na(adult_matrix_for_max)
] <- -Inf


adult_index <- max.col(
  adult_matrix_for_max,
  ties.method = "first"
)


summary[
  ,
  top_adult_celltype :=
    adult_cols[adult_index]
]


adult_all_na <- apply(
  is.na(adult_matrix),
  1,
  all
)


summary[
  adult_all_na,
  top_adult_celltype := NA_character_
]


# ============================================================
# 16. TOP FETAL CELL TYPE
# ============================================================

fetal_matrix <- as.matrix(
  summary[, ..fetal_cols]
)

fetal_matrix_for_max <- fetal_matrix

fetal_matrix_for_max[
  is.na(fetal_matrix_for_max)
] <- -Inf


fetal_index <- max.col(
  fetal_matrix_for_max,
  ties.method = "first"
)


summary[
  ,
  top_fetal_celltype :=
    fetal_cols[fetal_index]
]


fetal_all_na <- apply(
  is.na(fetal_matrix),
  1,
  all
)


summary[
  fetal_all_na,
  top_fetal_celltype := NA_character_
]


# ============================================================
# 17. REMOVE INTERNAL ROW ID
# ============================================================

summary[, row_id := NULL]


# ============================================================
# 18. SAVE FINAL OUTPUT
# ============================================================

outfile <- file.path(
  variant_dir,
  "variant_accessibility_adult_fetal_summary_june_FIXED.tsv"
)


fwrite(
  summary,
  outfile,
  sep = "\t",
  na = "NA"
)


# ============================================================
# 19. FINAL SUMMARY
# ============================================================

cat(
  "\n=====================================\n"
)

cat(
  "DONE\n"
)

cat(
  "=====================================\n"
)


cat(
  "Rows:",
  nrow(summary),
  "\n"
)


if ("SNP" %in% names(summary)) {

  cat(
    "Unique SNPs:",
    uniqueN(summary$SNP),
    "\n"
  )
}


cat(
  "Adult cell types:",
  length(adult_cols),
  "\n"
)


cat(
  "Fetal cell types:",
  length(fetal_cols),
  "\n"
)


cat(
  "Saved:",
  outfile,
  "\n"
)
