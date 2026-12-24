#!/usr/bin/env Rscript
# ============================================================
# PPMI Project 314 CSF
# Five final proteome-wide contrasts after curated/genetic remapping
# ============================================================

suppressPackageStartupMessages({
  library(DBI)
  library(duckdb)
  library(data.table)
  library(limma)
})

# ----------------------------
# Inputs and outputs
# ----------------------------

input_dir <- "work"
output_dir <- input_dir
run_tag <- "CURATED_GENETIC_20260920"

participants_file <- file.path(
  input_dir, "PROJECT314_CSF_BASELINE_PARTICIPANTS.csv"
)
assays_file <- file.path(
  input_dir, "PROJECT314_CSF_BASELINE_ASSAYS.csv"
)
values_file <- file.path(
  input_dir, "PROJECT314_CSF_BASELINE_VALUES.parquet"
)

combined_results_file <- file.path(
  output_dir,
  paste0("PROJECT314_FINAL_5_CSF_CONTRASTS_", run_tag, "_ALL_RESULTS.csv")
)
marker_file <- file.path(
  output_dir,
  paste0("PROJECT314_FINAL_5_CSF_CONTRASTS_", run_tag, "_8_MARKERS.csv")
)
counts_file <- file.path(
  output_dir,
  paste0("PROJECT314_FINAL_5_CSF_CONTRASTS_", run_tag, "_COHORT_COUNTS.csv")
)
summary_file <- file.path(
  output_dir,
  paste0("PROJECT314_FINAL_5_CSF_CONTRASTS_", run_tag, "_SUMMARY.md")
)

focus_markers <- c(
  "ITGB2", "TLR3", "GPNMB", "GPX1",
  "TMEM106A", "OLR1", "PRL", "CHIT1"
)

expected_group_n <- c(
  LRRK2_PD = 93L,
  Sporadic_PD = 458L,
  Healthy_Control = 117L,
  G2019S_PD = 84L,
  LRRK2_Prodromal = 121L
)

contrasts <- list(
  list(
    group1 = "LRRK2_PD",
    group0 = "Sporadic_PD",
    label = "LRRK2_PD_vs_Sporadic_PD"
  ),
  list(
    group1 = "LRRK2_PD",
    group0 = "Healthy_Control",
    label = "LRRK2_PD_vs_Healthy_Control"
  ),
  list(
    group1 = "G2019S_PD",
    group0 = "Sporadic_PD",
    label = "G2019S_PD_vs_Sporadic_PD"
  ),
  list(
    group1 = "LRRK2_Prodromal",
    group0 = "Healthy_Control",
    label = "LRRK2_Prodromal_vs_Healthy_Control"
  ),
  list(
    group1 = "LRRK2_Prodromal",
    group0 = "LRRK2_PD",
    label = "LRRK2_Prodromal_vs_LRRK2_PD"
  )
)

for (i in seq_along(contrasts)) {
  contrasts[[i]]$prefix <- paste0(
    "PROJECT314_", contrasts[[i]]$label, "_", run_tag
  )
}

required_inputs <- c(participants_file, assays_file, values_file)
if (!all(file.exists(required_inputs))) {
  stop(
    "Missing input file(s):\n",
    paste(required_inputs[!file.exists(required_inputs)], collapse = "\n")
  )
}

per_contrast_outputs <- unlist(lapply(contrasts, function(z) {
  file.path(
    output_dir,
    paste0(
      z$prefix,
      c(
        "_ALL_RESULTS.csv",
        "_FDR_LT_0_05.csv",
        "_TOP30.csv",
        "_DETECTABILITY.csv"
      )
    )
  )
}))

all_outputs <- c(
  per_contrast_outputs,
  combined_results_file,
  marker_file,
  counts_file,
  summary_file
)

if (any(file.exists(all_outputs))) {
  stop(
    "Output file(s) already exist. Move them before rerunning:\n",
    paste(all_outputs[file.exists(all_outputs)], collapse = "\n")
  )
}

# ----------------------------
# Helpers
# ----------------------------

normalize_patno <- function(x) {
  y <- trimws(as.character(x))
  y <- sub("\\.0+$", "", y)
  y[y == ""] <- NA_character_
  y
}

as_flag <- function(x) {
  y <- toupper(trimws(as.character(x)))
  out <- rep(NA, length(y))
  out[y %in% c("TRUE", "T", "1", "YES", "Y")] <- TRUE
  out[y %in% c("FALSE", "F", "0", "NO", "N")] <- FALSE
  out
}

atomic_fwrite <- function(x, path) {
  temp <- paste0(path, ".tmp")
  on.exit(unlink(temp), add = TRUE)
  fwrite(x, temp, na = "")
  if (!file.rename(temp, path)) stop("Cannot finalize: ", path)
}

atomic_write_lines <- function(x, path) {
  temp <- paste0(path, ".tmp")
  on.exit(unlink(temp), add = TRUE)
  writeLines(x, temp, useBytes = TRUE)
  if (!file.rename(temp, path)) stop("Cannot finalize: ", path)
}

fmt <- function(x, digits = 4L) {
  ifelse(
    is.na(x), "NA",
    formatC(x, format = "g", digits = digits)
  )
}

# ----------------------------
# Corrected participant mapping
# ----------------------------

participants <- fread(participants_file, na.strings = c("", "NA"))
assays <- fread(assays_file, na.strings = c("", "NA"))

required_participant_columns <- c(
  "PATNO", "FINAL_GROUP", "ANALYSIS_AGE", "SEX",
  "PRIMARY_SAMPLE_ELIGIBLE", "G2019S_ONLY_SENSITIVITY_FLAG",
  "CONSENSUS_VAR_GENE"
)

missing_columns <- setdiff(
  required_participant_columns, names(participants)
)
if (length(missing_columns) > 0L) {
  stop(
    "Corrected participant mapping is not active. Missing column(s): ",
    paste(missing_columns, collapse = ", ")
  )
}

if (!"OlinkID" %in% names(assays)) {
  stop("OlinkID is absent from the assay table.")
}

participants[, PATNO := normalize_patno(PATNO)]
participants[, FINAL_GROUP := trimws(as.character(FINAL_GROUP))]
participants[, ANALYSIS_AGE := suppressWarnings(as.numeric(ANALYSIS_AGE))]
participants[, SEX := trimws(as.character(SEX))]
participants[, PRIMARY_ELIGIBLE := as_flag(PRIMARY_SAMPLE_ELIGIBLE)]
participants[, G2019S_FLAG := as_flag(G2019S_ONLY_SENSITIVITY_FLAG)]
assays[, OlinkID := trimws(as.character(OlinkID))]

if (anyNA(participants$PATNO) || anyDuplicated(participants$PATNO)) {
  stop("PATNO is missing or duplicated in the participant mapping.")
}
if (anyNA(assays$OlinkID) || anyDuplicated(assays$OlinkID)) {
  stop("OlinkID is missing or duplicated in the assay table.")
}

base_cohort <- participants[
  PRIMARY_ELIGIBLE == TRUE &
    !is.na(ANALYSIS_AGE) &
    !is.na(SEX) & SEX != "",
  .(
    PATNO,
    FINAL_GROUP,
    ANALYSIS_AGE,
    SEX,
    G2019S_FLAG
  )
]

observed_counts <- c(
  LRRK2_PD = base_cohort[FINAL_GROUP == "LRRK2_PD", uniqueN(PATNO)],
  Sporadic_PD = base_cohort[FINAL_GROUP == "Sporadic_PD", uniqueN(PATNO)],
  Healthy_Control = base_cohort[
    FINAL_GROUP == "Healthy_Control", uniqueN(PATNO)
  ],
  G2019S_PD = base_cohort[
    FINAL_GROUP == "LRRK2_PD" & G2019S_FLAG == TRUE,
    uniqueN(PATNO)
  ],
  LRRK2_Prodromal = base_cohort[
    FINAL_GROUP == "LRRK2_Prodromal", uniqueN(PATNO)
  ]
)

if (!identical(as.integer(observed_counts), as.integer(expected_group_n))) {
  stop(
    "Corrected cohort counts do not match the locked mapping:\n",
    paste(
      paste0(
        names(expected_group_n),
        ": expected ", expected_group_n,
        ", observed ", observed_counts[names(expected_group_n)]
      ),
      collapse = "\n"
    )
  )
}

# ----------------------------
# DuckDB connection
# ----------------------------

duckdb_temp <- tempfile("project314_final5_duckdb_")
dir.create(duckdb_temp, recursive = TRUE, showWarnings = FALSE)

con <- dbConnect(duckdb::duckdb(), dbdir = ":memory:")
on.exit({
  try(dbDisconnect(con, shutdown = TRUE), silent = TRUE)
  unlink(duckdb_temp, recursive = TRUE, force = TRUE)
}, add = TRUE)

dbExecute(con, "SET memory_limit = '2GB'")
dbExecute(con, "SET max_temp_directory_size = '2GB'")
dbExecute(
  con,
  paste0(
    "SET temp_directory = '",
    gsub("'", "''", normalizePath(duckdb_temp), fixed = TRUE),
    "'"
  )
)
dbExecute(con, "SET threads = 2")

values_path_sql <- gsub(
  "'", "''", normalizePath(values_file), fixed = TRUE
)

value_columns <- dbGetQuery(
  con,
  paste0(
    "DESCRIBE SELECT * FROM read_parquet('",
    values_path_sql, "')"
  )
)$column_name

required_value_columns <- c("PATNO", "OlinkID", "NPX_PRIMARY", "LOD")
if (!all(required_value_columns %in% value_columns)) {
  stop(
    "Missing values-Parquet column(s): ",
    paste(setdiff(required_value_columns, value_columns), collapse = ", ")
  )
}

# ----------------------------
# Cohort constructor
# ----------------------------

get_group <- function(group_name) {
  if (group_name == "G2019S_PD") {
    out <- base_cohort[
      FINAL_GROUP == "LRRK2_PD" & G2019S_FLAG == TRUE
    ]
  } else {
    out <- base_cohort[FINAL_GROUP == group_name]
  }

  out[, .(
    PATNO,
    ANALYSIS_AGE,
    SEX
  )]
}

# ----------------------------
# One complete proteome-wide contrast
# ----------------------------

run_contrast <- function(spec) {
  group1 <- get_group(spec$group1)
  group0 <- get_group(spec$group0)

  group1[, ANALYSIS_GROUP := spec$group1]
  group0[, ANALYSIS_GROUP := spec$group0]
  cohort <- rbind(group1, group0, use.names = TRUE)

  if (anyDuplicated(cohort$PATNO)) {
    stop("A participant occurs in both groups: ", spec$label)
  }

  counts <- cohort[, .(N = uniqueN(PATNO)), by = ANALYSIS_GROUP]
  n1 <- counts[ANALYSIS_GROUP == spec$group1, N]
  n0 <- counts[ANALYSIS_GROUP == spec$group0, N]

  if (n1 != expected_group_n[[spec$group1]] ||
      n0 != expected_group_n[[spec$group0]]) {
    stop("Unexpected group count in contrast: ", spec$label)
  }

  dbWriteTable(con, "cohort_current", cohort, overwrite = TRUE)

  detect_long <- as.data.table(dbGetQuery(
    con,
    paste0(
      "SELECT CAST(v.OlinkID AS VARCHAR) AS OlinkID, ",
      "c.ANALYSIS_GROUP, ",
      "COUNT(DISTINCT c.PATNO) AS N_group_total, ",
      "COUNT(v.NPX_PRIMARY) AS N_nonmissing, ",
      "100.0 * COUNT(v.NPX_PRIMARY) / COUNT(DISTINCT c.PATNO) ",
      "AS percent_nonmissing, ",
      "SUM(CASE WHEN v.NPX_PRIMARY IS NOT NULL ",
      "AND v.LOD IS NOT NULL AND v.NPX_PRIMARY > v.LOD ",
      "THEN 1 ELSE 0 END) AS N_above_LOD, ",
      "100.0 * SUM(CASE WHEN v.NPX_PRIMARY IS NOT NULL ",
      "AND v.LOD IS NOT NULL AND v.NPX_PRIMARY > v.LOD ",
      "THEN 1 ELSE 0 END) / COUNT(DISTINCT c.PATNO) ",
      "AS percent_above_LOD, ",
      "MEDIAN(v.NPX_PRIMARY) AS median_NPX ",
      "FROM read_parquet('", values_path_sql, "') v ",
      "INNER JOIN cohort_current c ",
      "ON CAST(v.PATNO AS VARCHAR) = c.PATNO ",
      "GROUP BY v.OlinkID, c.ANALYSIS_GROUP"
    )
  ))

  detect_wide <- dcast(
    detect_long,
    OlinkID ~ ANALYSIS_GROUP,
    value.var = c(
      "N_group_total", "N_nonmissing", "percent_nonmissing",
      "N_above_LOD", "percent_above_LOD", "median_NPX"
    )
  )

  nonmissing1 <- paste0("percent_nonmissing_", spec$group1)
  nonmissing0 <- paste0("percent_nonmissing_", spec$group0)
  above_lod1 <- paste0("percent_above_LOD_", spec$group1)
  above_lod0 <- paste0("percent_above_LOD_", spec$group0)

  needed <- c(nonmissing1, nonmissing0, above_lod1, above_lod0)
  if (!all(needed %in% names(detect_wide))) {
    stop("Incomplete detectability table: ", spec$label)
  }

  detect_wide[, eligible :=
    get(nonmissing1) >= 80 &
      get(nonmissing0) >= 80 &
      (get(above_lod1) >= 50 | get(above_lod0) >= 50)
  ]

  detect_wide <- merge(
    detect_wide,
    assays,
    by = "OlinkID",
    all.x = TRUE,
    sort = FALSE
  )

  eligible_ids <- detect_wide[eligible == TRUE, OlinkID]
  if (length(eligible_ids) < 100L) {
    stop("Fewer than 100 eligible assays: ", spec$label)
  }

  dbWriteTable(
    con,
    "eligible_current",
    data.table(OlinkID = eligible_ids),
    overwrite = TRUE
  )

  npx_long <- as.data.table(dbGetQuery(
    con,
    paste0(
      "SELECT c.PATNO, CAST(v.OlinkID AS VARCHAR) AS OlinkID, ",
      "v.NPX_PRIMARY ",
      "FROM read_parquet('", values_path_sql, "') v ",
      "INNER JOIN cohort_current c ",
      "ON CAST(v.PATNO AS VARCHAR) = c.PATNO ",
      "INNER JOIN eligible_current e ",
      "ON CAST(v.OlinkID AS VARCHAR) = e.OlinkID ",
      "WHERE v.NPX_PRIMARY IS NOT NULL"
    )
  ))

  npx_long[, PATNO := normalize_patno(PATNO)]
  npx_long[, NPX_PRIMARY := as.numeric(NPX_PRIMARY)]

  if (npx_long[, anyDuplicated(paste(PATNO, OlinkID, sep = "||"))] > 0L) {
    stop("PATNO x OlinkID is not unique: ", spec$label)
  }

  npx_wide <- dcast(
    npx_long,
    PATNO ~ OlinkID,
    value.var = "NPX_PRIMARY"
  )

  model_data <- merge(
    cohort,
    npx_wide,
    by = "PATNO",
    all.x = TRUE,
    sort = FALSE
  )

  assay_columns <- intersect(eligible_ids, names(model_data))
  if (length(assay_columns) != length(eligible_ids)) {
    stop("An eligible assay is missing from the NPX matrix: ", spec$label)
  }

  expression_matrix <- t(as.matrix(model_data[, ..assay_columns]))
  storage.mode(expression_matrix) <- "double"
  rownames(expression_matrix) <- assay_columns
  colnames(expression_matrix) <- model_data$PATNO

  model_data[, Group := relevel(
    factor(ANALYSIS_GROUP),
    ref = spec$group0
  )]
  model_data[, SEX_MODEL := droplevels(factor(SEX))]

  if (nlevels(model_data$SEX_MODEL) < 2L) {
    stop("SEX has fewer than two levels: ", spec$label)
  }

  design <- model.matrix(
    ~ Group + ANALYSIS_AGE + SEX_MODEL,
    data = model_data
  )

  group_coef <- grep("^Group", colnames(design), value = TRUE)
  if (length(group_coef) != 1L) {
    stop("Cannot identify the group coefficient: ", spec$label)
  }

  fit <- lmFit(expression_matrix, design)
  fit <- eBayes(fit, robust = TRUE)

  result <- as.data.table(topTable(
    fit,
    coef = group_coef,
    number = Inf,
    sort.by = "none",
    adjust.method = "none",
    confint = TRUE
  ), keep.rownames = "OlinkID")

  ci_columns <- grep("^CI\\.", names(result), value = TRUE)
  if (length(ci_columns) != 2L) {
    stop("Confidence intervals were not returned: ", spec$label)
  }

  setnames(
    result,
    c("logFC", "t", "P.Value", ci_columns),
    c(
      "log2FC", "moderated_t", "raw_P",
      "CI95_lower", "CI95_upper"
    )
  )
  if ("adj.P.Val" %in% names(result)) result[, adj.P.Val := NULL]

  result[, BH_FDR := p.adjust(raw_P, method = "BH")]
  result[, contrast := spec$label]
  result[, group_1 := spec$group1]
  result[, group_0 := spec$group0]
  result[, N_group_1 := as.integer(n1)]
  result[, N_group_0 := as.integer(n0)]
  result[, effect_definition := paste0(
    "Positive log2FC = higher NPX in ", spec$group1
  )]

  result <- merge(
    result,
    detect_wide[eligible == TRUE],
    by = "OlinkID",
    all.x = TRUE,
    sort = FALSE
  )

  result[, abs_effect_order := abs(log2FC)]
  setorder(result, raw_P, BH_FDR, -abs_effect_order, OlinkID)
  result[, abs_effect_order := NULL]
  result[, rank := seq_len(.N)]

  if (nrow(result) != length(eligible_ids)) {
    stop("Result count differs from eligible assays: ", spec$label)
  }
  if (anyNA(result$raw_P) || anyNA(result$BH_FDR)) {
    stop("Missing P or FDR values: ", spec$label)
  }
  if (!isTRUE(all.equal(
    result$BH_FDR,
    p.adjust(result$raw_P, method = "BH"),
    tolerance = 1e-12
  ))) {
    stop("BH-FDR validation failed: ", spec$label)
  }

  list(
    specification = spec,
    counts = counts,
    detectability = detect_wide,
    results = result
  )
}

# ----------------------------
# Run all five contrasts
# ----------------------------

analyses <- lapply(contrasts, run_contrast)

combined_results <- rbindlist(
  lapply(analyses, function(x) x$results),
  use.names = TRUE,
  fill = TRUE
)

all_counts <- rbindlist(lapply(analyses, function(x) {
  y <- copy(x$counts)
  y[, contrast := x$specification$label]
  setcolorder(y, c("contrast", "ANALYSIS_GROUP", "N"))
  y
}))

marker_results <- rbindlist(lapply(analyses, function(x) {
  z <- copy(x$results)
  z[, Assay_key := toupper(trimws(as.character(Assay)))]
  z[
    Assay_key %in% focus_markers,
    .(
      contrast,
      group_1,
      group_0,
      N_group_1,
      N_group_0,
      OlinkID,
      Assay = Assay_key,
      UniProt,
      log2FC,
      CI95_lower,
      CI95_upper,
      moderated_t,
      raw_P,
      BH_FDR,
      rank
    )
  ]
}), use.names = TRUE, fill = TRUE)

marker_results[, marker_order := match(Assay, focus_markers)]
marker_results[, contrast_order := match(
  contrast,
  vapply(contrasts, function(z) z$label, character(1L))
)]
setorder(marker_results, contrast_order, marker_order)
marker_results[, c("marker_order", "contrast_order") := NULL]

# ----------------------------
# Save outputs only after every contrast succeeds
# ----------------------------

for (x in analyses) {
  prefix_path <- file.path(output_dir, x$specification$prefix)
  atomic_fwrite(
    x$results,
    paste0(prefix_path, "_ALL_RESULTS.csv")
  )
  atomic_fwrite(
    x$results[BH_FDR < 0.05],
    paste0(prefix_path, "_FDR_LT_0_05.csv")
  )
  atomic_fwrite(
    x$results[seq_len(min(30L, nrow(x$results)))],
    paste0(prefix_path, "_TOP30.csv")
  )
  atomic_fwrite(
    x$detectability[order(-eligible, OlinkID)],
    paste0(prefix_path, "_DETECTABILITY.csv")
  )
}

atomic_fwrite(combined_results, combined_results_file)
atomic_fwrite(marker_results, marker_file)
atomic_fwrite(all_counts, counts_file)

# ----------------------------
# Compact factual summary
# ----------------------------

summary_lines <- c(
  "# Project 314 CSF — Five final curated/genetic contrasts",
  "",
  paste0("Participant mapping: ", basename(participants_file)),
  paste0("Run tag: ", run_tag),
  ""
)

for (x in analyses) {
  r <- x$results
  s <- x$specification
  strongest <- r[1L]
  n1 <- x$counts[ANALYSIS_GROUP == s$group1, N]
  n0 <- x$counts[ANALYSIS_GROUP == s$group0, N]

  summary_lines <- c(
    summary_lines,
    paste0("## ", s$label),
    "",
    paste0("- ", s$group1, " N: ", n1),
    paste0("- ", s$group0, " N: ", n0),
    paste0("- Eligible assays tested: ", nrow(r)),
    paste0("- raw P < 0.05: ", r[raw_P < 0.05, .N]),
    paste0("- BH-FDR < 0.05: ", r[BH_FDR < 0.05, .N]),
    paste0("- BH-FDR < 0.10: ", r[BH_FDR < 0.10, .N]),
    paste0("- Minimum BH-FDR: ", fmt(min(r$BH_FDR))),
    paste0(
      "- Strongest assay: ", strongest$Assay,
      " (log2FC=", fmt(strongest$log2FC),
      ", 95% CI [", fmt(strongest$CI95_lower),
      ", ", fmt(strongest$CI95_upper), "]",
      ", raw P=", fmt(strongest$raw_P),
      ", BH-FDR=", fmt(strongest$BH_FDR), ")"
    ),
    ""
  )
}

summary_lines <- c(
  summary_lines,
  "All five analyses were proteome-wide; the eight markers were extracted only afterward.",
  "No plasma, sensitivity, SAA, pathway, score, progression, or figure analysis was performed."
)

atomic_write_lines(summary_lines, summary_file)

cat("Project 314 five final CSF contrasts complete.\n")
cat(normalizePath(summary_file, mustWork = FALSE), "\n")
