#!/usr/bin/env Rscript
# ============================================================
# PPMI Project 314 CSF
# Final baseline proteome-wide GBA analysis
# Locked preprocessing/mapping: CURATED_GENETIC_20260920
# New run tag: CURATED_GENETIC_GBA_20260920
#
# This script uses only the three locked analysis-ready tables.
# It does not read or reconstruct the original 13.8-million-row file.
# ============================================================

suppressPackageStartupMessages({
  library(DBI)
  library(duckdb)
  library(data.table)
  library(limma)
})

# ----------------------------
# Paths and locked settings
# ----------------------------

input_dir <- "work"
locked_run_tag <- "CURATED_GENETIC_20260920"
run_tag <- "CURATED_GENETIC_GBA_20260920"

participants_file <- file.path(
  input_dir, "PROJECT314_CSF_BASELINE_PARTICIPANTS.csv"
)
assays_file <- file.path(
  input_dir, "PROJECT314_CSF_BASELINE_ASSAYS.csv"
)
values_file <- file.path(
  input_dir, "PROJECT314_CSF_BASELINE_VALUES.parquet"
)

previous_lrrk2_sporadic_file <- file.path(
  input_dir,
  paste0(
    "PROJECT314_LRRK2_PD_vs_Sporadic_PD_",
    locked_run_tag,
    "_ALL_RESULTS.csv"
  )
)

previous_five_contrasts_file <- file.path(
  input_dir,
  paste0(
    "PROJECT314_FINAL_5_CSF_CONTRASTS_",
    locked_run_tag,
    "_ALL_RESULTS.csv"
  )
)

previous_gsea_dir <- file.path(
  input_dir,
  paste0("PROJECT314_FINAL_CSF_GSEA_", locked_run_tag)
)

output_dir <- file.path(
  input_dir,
  paste0("PROJECT314_FINAL_BASELINE_CSF_GBA_", run_tag)
)

contrast_specs <- list(
  list(
    group1 = "GBA_PD",
    group0 = "Sporadic_PD",
    label = "GBA_PD_vs_Sporadic_PD"
  ),
  list(
    group1 = "GBA_PD",
    group0 = "Healthy_Control",
    label = "GBA_PD_vs_Healthy_Control"
  ),
  list(
    group1 = "LRRK2_PD",
    group0 = "GBA_PD",
    label = "LRRK2_PD_vs_GBA_PD"
  )
)

for (i in seq_along(contrast_specs)) {
  contrast_specs[[i]]$result_file <- file.path(
    output_dir,
    paste0(
      "PROJECT314_", contrast_specs[[i]]$label, "_",
      run_tag, "_ALL_RESULTS.csv"
    )
  )
}

significant_file <- file.path(
  output_dir,
  paste0("PROJECT314_FINAL_GBA_", run_tag, "_ALL_FDR_SIGNIFICANT.csv")
)
effect_profile_file <- file.path(
  output_dir,
  paste0(
    "PROJECT314_FINAL_GBA_", run_tag,
    "_LRRK2_GBA_EFFECT_PROFILE_COMPARISON.csv"
  )
)
participant_audit_file <- file.path(
  output_dir,
  paste0("PROJECT314_FINAL_GBA_", run_tag, "_PARTICIPANT_AUDIT.csv")
)
summary_file <- file.path(
  output_dir,
  paste0("PROJECT314_FINAL_GBA_", run_tag, "_SUMMARY.md")
)

required_inputs <- c(
  participants_file,
  assays_file,
  values_file,
  previous_lrrk2_sporadic_file,
  previous_five_contrasts_file
)

if (!all(file.exists(required_inputs))) {
  stop(
    "Missing required input file(s):\n",
    paste(required_inputs[!file.exists(required_inputs)], collapse = "\n")
  )
}

if (!dir.exists(previous_gsea_dir)) {
  stop("Previous final GSEA directory is missing: ", previous_gsea_dir)
}

all_outputs <- c(
  vapply(contrast_specs, `[[`, character(1L), "result_file"),
  significant_file,
  effect_profile_file,
  participant_audit_file,
  summary_file
)

if (dir.exists(output_dir) &&
    length(list.files(output_dir, all.files = TRUE, no.. = TRUE)) > 0L) {
  stop(
    "The new output directory already exists and is not empty:\n",
    output_dir
  )
}

if (any(file.exists(all_outputs))) {
  stop(
    "Output file(s) already exist; nothing was overwritten:\n",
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

clean_text <- function(x) {
  y <- trimws(as.character(x))
  y[y %in% c("", "NA", "N/A", "NULL")] <- NA_character_
  y
}

atomic_fwrite <- function(x, path) {
  temp <- paste0(path, ".tmp")
  on.exit(unlink(temp), add = TRUE)
  fwrite(x, temp, na = "")
  if (!file.rename(temp, path)) stop("Cannot finalize output: ", path)
}

atomic_write_lines <- function(x, path) {
  temp <- paste0(path, ".tmp")
  on.exit(unlink(temp), add = TRUE)
  writeLines(x, temp, useBytes = TRUE)
  if (!file.rename(temp, path)) stop("Cannot finalize output: ", path)
}

fmt <- function(x, digits = 5L) {
  ifelse(is.na(x), "NA", formatC(x, format = "g", digits = digits))
}

safe_cor <- function(x, y, method = "pearson") {
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < 3L) return(NA_real_)
  suppressWarnings(cor(x[ok], y[ok], method = method))
}

append_reason <- function(current, condition, label) {
  condition[is.na(condition)] <- FALSE
  current[condition] <- ifelse(
    nzchar(current[condition]),
    paste0(current[condition], ";", label),
    label
  )
  current
}

# ----------------------------
# Protect locked inputs and previous results
# ----------------------------

previous_final_files <- list.files(
  input_dir,
  pattern = locked_run_tag,
  full.names = TRUE,
  recursive = FALSE
)
previous_gsea_files <- list.files(
  previous_gsea_dir,
  full.names = TRUE,
  recursive = TRUE
)

protected_files <- sort(unique(c(
  participants_file,
  assays_file,
  values_file,
  previous_final_files,
  previous_gsea_files
)))
protected_files <- protected_files[file.exists(protected_files)]
protected_files <- protected_files[!dir.exists(protected_files)]

if (!previous_five_contrasts_file %in% protected_files ||
    length(previous_gsea_files) == 0L) {
  stop("Previous five-contrast or GSEA outputs were not found for protection.")
}

protected_md5_before <- tools::md5sum(protected_files)

# ----------------------------
# Locked participant mapping
# ----------------------------

participants <- fread(participants_file, na.strings = c("", "NA"))
assays <- fread(assays_file, na.strings = c("", "NA"))

required_participant_columns <- c(
  "PATNO", "FINAL_GROUP", "ANALYSIS_AGE", "SEX",
  "PRIMARY_SAMPLE_ELIGIBLE", "CODE6_ANY", "CODE7_ANY",
  "OFFICIAL_GBA1", "CURATED_SUBGROUP",
  "CURATED_COHORT_CODE", "CURATED_PRIMDIAG_CODE",
  "PURE_GBA", "CONSENSUS_GBA"
)
missing_participant_columns <- setdiff(
  required_participant_columns,
  names(participants)
)
if (length(missing_participant_columns) > 0L) {
  stop(
    "Locked participant table is missing column(s): ",
    paste(missing_participant_columns, collapse = ", ")
  )
}

required_assay_columns <- c("OlinkID", "Assay", "UniProt", "Panel")
missing_assay_columns <- setdiff(required_assay_columns, names(assays))
if (length(missing_assay_columns) > 0L) {
  stop(
    "Locked assay table is missing column(s): ",
    paste(missing_assay_columns, collapse = ", ")
  )
}

participants[, PATNO := normalize_patno(PATNO)]
participants[, FINAL_GROUP := clean_text(FINAL_GROUP)]
participants[, ANALYSIS_AGE := suppressWarnings(as.numeric(ANALYSIS_AGE))]
participants[, SEX := clean_text(SEX)]
participants[, PRIMARY_ELIGIBLE_LOCKED := as_flag(PRIMARY_SAMPLE_ELIGIBLE)]
participants[, CODE6_LOCKED := as_flag(CODE6_ANY)]
participants[, CODE7_LOCKED := as_flag(CODE7_ANY)]
participants[, OFFICIAL_GBA_LOCKED := as_flag(OFFICIAL_GBA1)]
participants[, PURE_GBA_LOCKED := as_flag(PURE_GBA)]
participants[, CURATED_SUBGROUP_LOCKED := clean_text(CURATED_SUBGROUP)]
participants[, COHORT_LOCKED := suppressWarnings(
  as.integer(CURATED_COHORT_CODE)
)]
participants[, PRIMDIAG_LOCKED := suppressWarnings(
  as.integer(CURATED_PRIMDIAG_CODE)
)]

assays[, OlinkID := clean_text(OlinkID)]
assays[, Assay := clean_text(Assay)]
assays[, UniProt := clean_text(UniProt)]
assays[, Panel := clean_text(Panel)]

if (anyNA(participants$PATNO) || anyDuplicated(participants$PATNO)) {
  stop("PATNO is missing or duplicated in the locked participant table.")
}
if (anyNA(assays$OlinkID) || anyDuplicated(assays$OlinkID)) {
  stop("OlinkID is missing or duplicated in the locked assay table.")
}

# The actual locked-table column corresponding to OFFICIAL_GBA is
# OFFICIAL_GBA1. The actual COHORT/PRIMDIAG fields are the curated codes.
participants[, GBA_PD_CANDIDATE :=
  OFFICIAL_GBA_LOCKED == TRUE &
    COHORT_LOCKED == 1L &
    PRIMDIAG_LOCKED == 1L
]

participants[, EXCLUDED_MIXED_GBA :=
  GBA_PD_CANDIDATE == TRUE &
    (
      is.na(CURATED_SUBGROUP_LOCKED) |
        CURATED_SUBGROUP_LOCKED != "GBA"
    )
]

participants[, BASIC_PRIMARY_COMPLETE :=
  PRIMARY_ELIGIBLE_LOCKED == TRUE &
    !is.na(ANALYSIS_AGE) &
    !is.na(SEX) & SEX != ""
]

participants[, IN_GBA_PD :=
  BASIC_PRIMARY_COMPLETE == TRUE &
    GBA_PD_CANDIDATE == TRUE &
    CURATED_SUBGROUP_LOCKED == "GBA"
]
participants[, IN_LRRK2_PD :=
  BASIC_PRIMARY_COMPLETE == TRUE & FINAL_GROUP == "LRRK2_PD"
]
participants[, IN_SPORADIC_PD :=
  BASIC_PRIMARY_COMPLETE == TRUE & FINAL_GROUP == "Sporadic_PD"
]
participants[, IN_HEALTHY_CONTROL :=
  BASIC_PRIMARY_COMPLETE == TRUE & FINAL_GROUP == "Healthy_Control"
]

# The explicit requested GBA rule must agree with the locked final mapping.
if (participants[IN_GBA_PD == TRUE, any(FINAL_GROUP != "GBA_PD")]) {
  stop("The explicit GBA rule disagrees with FINAL_GROUP == GBA_PD.")
}
if (participants[IN_GBA_PD == TRUE, any(PURE_GBA_LOCKED != TRUE)]) {
  stop("A non-pure GBA participant passed the requested GBA definition.")
}
if (participants[IN_GBA_PD == TRUE,
                 any(CURATED_SUBGROUP_LOCKED != "GBA")]) {
  stop("A mixed curated genetic subgroup entered GBA_PD.")
}

membership_columns <- c(
  "IN_GBA_PD", "IN_LRRK2_PD", "IN_SPORADIC_PD", "IN_HEALTHY_CONTROL"
)
participants[, ANALYSIS_GROUP_OVERLAP_N := rowSums(
  as.data.frame(.SD) == TRUE,
  na.rm = TRUE
), .SDcols = membership_columns]

if (participants[, any(ANALYSIS_GROUP_OVERLAP_N > 1L)]) {
  stop("At least one participant belongs to more than one analysis group.")
}

participants[, ANALYSIS_GROUP := fcase(
  IN_GBA_PD == TRUE, "GBA_PD",
  IN_LRRK2_PD == TRUE, "LRRK2_PD",
  IN_SPORADIC_PD == TRUE, "Sporadic_PD",
  IN_HEALTHY_CONTROL == TRUE, "Healthy_Control",
  default = NA_character_
)]

locked_expected_counts <- c(
  LRRK2_PD = 93L,
  Sporadic_PD = 458L,
  Healthy_Control = 117L
)

observed_locked_counts <- c(
  LRRK2_PD = participants[IN_LRRK2_PD == TRUE, uniqueN(PATNO)],
  Sporadic_PD = participants[IN_SPORADIC_PD == TRUE, uniqueN(PATNO)],
  Healthy_Control = participants[IN_HEALTHY_CONTROL == TRUE, uniqueN(PATNO)]
)

if (!identical(
  as.integer(observed_locked_counts[names(locked_expected_counts)]),
  as.integer(locked_expected_counts)
)) {
  stop(
    "Locked comparison groups were not reproduced:\n",
    paste(
      paste0(
        names(locked_expected_counts),
        ": expected ", locked_expected_counts,
        ", observed ",
        observed_locked_counts[names(locked_expected_counts)]
      ),
      collapse = "\n"
    )
  )
}

gba_n <- participants[IN_GBA_PD == TRUE, uniqueN(PATNO)]
if (gba_n < 2L) {
  stop("Fewer than two GBA-PD participants passed the locked definition.")
}

group_n <- c(observed_locked_counts, GBA_PD = gba_n)

# Variant label is descriptive only; variants are not filtered or stratified.
participants[, GBA_VARIANT_AUDIT := clean_text(CONSENSUS_GBA)]
participants[GBA_VARIANT_AUDIT %in% c("0", "NA"),
             GBA_VARIANT_AUDIT := NA_character_]

if ("GBA1_test_codes" %in% names(participants)) {
  fallback <- clean_text(participants$GBA1_test_codes)
  missing_variant <- which(is.na(participants$GBA_VARIANT_AUDIT))
  participants[missing_variant, GBA_VARIANT_AUDIT :=
    fallback[missing_variant]]
}
if ("GBA1_VARIANT_LABELS" %in% names(participants)) {
  fallback <- clean_text(participants$GBA1_VARIANT_LABELS)
  missing_variant <- which(is.na(participants$GBA_VARIANT_AUDIT))
  participants[missing_variant, GBA_VARIANT_AUDIT :=
    fallback[missing_variant]]
}

participants[, EXCLUSION_REASON := fcase(
  EXCLUDED_MIXED_GBA == TRUE,
  "Excluded from pure GBA-PD: mixed/non-GBA curated subgroup",
  GBA_PD_CANDIDATE == TRUE & PRIMARY_ELIGIBLE_LOCKED != TRUE,
  "Excluded from GBA-PD: not primary-sample eligible",
  GBA_PD_CANDIDATE == TRUE & is.na(ANALYSIS_AGE),
  "Excluded from GBA-PD: missing analysis age",
  GBA_PD_CANDIDATE == TRUE & (is.na(SEX) | SEX == ""),
  "Excluded from GBA-PD: missing sex",
  !is.na(ANALYSIS_GROUP),
  "Included in final analysis group",
  default = "Not selected for the three GBA contrasts"
)]

participant_audit <- participants[, .(
  PATNO,
  FINAL_GROUP,
  ANALYSIS_GROUP,
  ANALYSIS_GROUP_OVERLAP_N,
  IN_GBA_PD,
  IN_LRRK2_PD,
  IN_SPORADIC_PD,
  IN_HEALTHY_CONTROL,
  GBA_PD_CANDIDATE,
  EXCLUDED_MIXED_GBA,
  CURATED_SUBGROUP = CURATED_SUBGROUP_LOCKED,
  CURATED_COHORT_CODE = COHORT_LOCKED,
  CURATED_PRIMDIAG_CODE = PRIMDIAG_LOCKED,
  OFFICIAL_GBA = OFFICIAL_GBA_LOCKED,
  PURE_GBA = PURE_GBA_LOCKED,
  GBA_VARIANT = GBA_VARIANT_AUDIT,
  PRIMARY_SAMPLE_ELIGIBLE = PRIMARY_ELIGIBLE_LOCKED,
  CODE6_ANY = CODE6_LOCKED,
  CODE7_ANY = CODE7_LOCKED,
  ANALYSIS_AGE,
  AGE_COMPLETE = !is.na(ANALYSIS_AGE),
  SEX,
  SEX_COMPLETE = !is.na(SEX) & SEX != "",
  EXCLUSION_REASON
)]

cohort_audit <- participant_audit[
  !is.na(ANALYSIS_GROUP),
  .(
    N_rows = .N,
    N_unique_PATNO = uniqueN(PATNO),
    N_missing_age = sum(!AGE_COMPLETE),
    N_missing_sex = sum(!SEX_COMPLETE),
    N_CODE7_retained = sum(CODE7_ANY == TRUE, na.rm = TRUE),
    N_overlap = sum(ANALYSIS_GROUP_OVERLAP_N > 1L)
  ),
  by = ANALYSIS_GROUP
]
setorder(cohort_audit, ANALYSIS_GROUP)

if (cohort_audit[, any(N_rows != N_unique_PATNO)] ||
    cohort_audit[, any(N_missing_age > 0L | N_missing_sex > 0L)] ||
    cohort_audit[, any(N_overlap > 0L)]) {
  stop("Participant audit failed uniqueness, completeness, or overlap checks.")
}

participant_audit[, ANALYSIS_GROUP_FINAL_N :=
  cohort_audit$N_unique_PATNO[
    match(ANALYSIS_GROUP, cohort_audit$ANALYSIS_GROUP)
  ]
]

variant_counts <- participant_audit[
  IN_GBA_PD == TRUE,
  .(N = uniqueN(PATNO)),
  by = .(
    GBA_VARIANT = fifelse(
      is.na(GBA_VARIANT) | GBA_VARIANT == "",
      "Unknown/not available",
      GBA_VARIANT
    )
  )
]
setorder(variant_counts, -N, GBA_VARIANT)

mixed_gba_ids <- participant_audit[
  EXCLUDED_MIXED_GBA == TRUE,
  sort(unique(PATNO))
]

# ----------------------------
# DuckDB: analysis-ready values only
# ----------------------------

duckdb_temp <- file.path(
  input_dir,
  paste0("PROJECT314_GBA_DUCKDB_TEMP_", Sys.getpid())
)
if (dir.exists(duckdb_temp)) {
  stop("DuckDB temporary directory already exists: ", duckdb_temp)
}
dir.create(duckdb_temp, recursive = TRUE, showWarnings = FALSE)

con <- dbConnect(duckdb::duckdb(), dbdir = ":memory:")
on.exit({
  try(dbDisconnect(con, shutdown = TRUE), silent = TRUE)
  unlink(duckdb_temp, recursive = TRUE, force = TRUE)
}, add = TRUE)

dbExecute(con, "SET memory_limit = '1500MB'")
dbExecute(con, "SET max_temp_directory_size = '2GB'")
dbExecute(con, "SET threads = 2")
dbExecute(
  con,
  paste0(
    "SET temp_directory = '",
    gsub("'", "''", normalizePath(duckdb_temp), fixed = TRUE),
    "'"
  )
)

values_path_sql <- gsub(
  "'", "''", normalizePath(values_file), fixed = TRUE
)

value_columns <- dbGetQuery(
  con,
  paste0(
    "DESCRIBE SELECT * FROM read_parquet('",
    values_path_sql,
    "')"
  )
)$column_name

required_value_columns <- c(
  "PATNO", "OlinkID", "NPX_PRIMARY", "ABOVE_LOD_PRIMARY"
)
missing_value_columns <- setdiff(required_value_columns, value_columns)
if (length(missing_value_columns) > 0L) {
  stop(
    "Analysis-ready values file is missing column(s): ",
    paste(missing_value_columns, collapse = ", ")
  )
}

all_analysis_members <- participant_audit[
  !is.na(ANALYSIS_GROUP),
  .(PATNO, ANALYSIS_GROUP, ANALYSIS_AGE, SEX)
]
dbWriteTable(con, "all_analysis_members", all_analysis_members, overwrite = TRUE)

duplicate_key_check <- dbGetQuery(
  con,
  paste0(
    "SELECT COUNT(*) AS n_duplicate_keys FROM (",
    "SELECT CAST(v.PATNO AS VARCHAR) AS PATNO, ",
    "CAST(v.OlinkID AS VARCHAR) AS OlinkID, COUNT(*) AS n ",
    "FROM read_parquet('", values_path_sql, "') v ",
    "INNER JOIN all_analysis_members a ",
    "ON CAST(v.PATNO AS VARCHAR) = a.PATNO ",
    "GROUP BY v.PATNO, v.OlinkID HAVING COUNT(*) > 1",
    ") q"
  )
)$n_duplicate_keys[[1L]]

if (!identical(as.integer(duplicate_key_check), 0L)) {
  stop("Duplicated PATNO x OlinkID rows exist in the analysis-ready values.")
}

get_group <- function(group_name) {
  out <- participant_audit[
    ANALYSIS_GROUP == group_name,
    .(PATNO, ANALYSIS_AGE, SEX)
  ]
  if (nrow(out) != group_n[[group_name]]) {
    stop("Unexpected participant count for ", group_name, ".")
  }
  out
}

# ----------------------------
# One complete contrast
# ----------------------------

run_contrast <- function(spec) {
  group1 <- get_group(spec$group1)
  group0 <- get_group(spec$group0)
  group1[, ANALYSIS_GROUP := spec$group1]
  group0[, ANALYSIS_GROUP := spec$group0]
  cohort <- rbind(group1, group0, use.names = TRUE)

  if (anyDuplicated(cohort$PATNO)) {
    stop("Participant overlap in contrast: ", spec$label)
  }
  if (anyNA(cohort$ANALYSIS_AGE) || anyNA(cohort$SEX)) {
    stop("Missing age or sex in contrast: ", spec$label)
  }

  n1 <- uniqueN(group1$PATNO)
  n0 <- uniqueN(group0$PATNO)
  dbWriteTable(con, "cohort_current", cohort, overwrite = TRUE)

  detect_long <- as.data.table(dbGetQuery(
    con,
    paste0(
      "SELECT CAST(v.OlinkID AS VARCHAR) AS OlinkID, ",
      "c.ANALYSIS_GROUP, ",
      "COUNT(v.NPX_PRIMARY) AS N_nonmissing, ",
      "SUM(CASE WHEN v.NPX_PRIMARY IS NOT NULL ",
      "AND v.ABOVE_LOD_PRIMARY = TRUE THEN 1 ELSE 0 END) ",
      "AS N_above_LOD, ",
      "AVG(v.NPX_PRIMARY) AS mean_NPX, ",
      "STDDEV_SAMP(v.NPX_PRIMARY) AS sd_NPX ",
      "FROM read_parquet('", values_path_sql, "') v ",
      "INNER JOIN cohort_current c ",
      "ON CAST(v.PATNO AS VARCHAR) = c.PATNO ",
      "GROUP BY v.OlinkID, c.ANALYSIS_GROUP"
    )
  ))

  detect_wide <- dcast(
    detect_long,
    OlinkID ~ ANALYSIS_GROUP,
    value.var = c("N_nonmissing", "N_above_LOD", "mean_NPX", "sd_NPX")
  )

  metadata <- assays[, .(OlinkID, Assay, UniProt, Panel)]
  detect <- merge(
    metadata,
    detect_wide,
    by = "OlinkID",
    all.x = TRUE,
    sort = FALSE
  )

  n_nonmissing_1 <- paste0("N_nonmissing_", spec$group1)
  n_nonmissing_0 <- paste0("N_nonmissing_", spec$group0)
  n_above_1 <- paste0("N_above_LOD_", spec$group1)
  n_above_0 <- paste0("N_above_LOD_", spec$group0)
  mean_1 <- paste0("mean_NPX_", spec$group1)
  mean_0 <- paste0("mean_NPX_", spec$group0)
  sd_1 <- paste0("sd_NPX_", spec$group1)
  sd_0 <- paste0("sd_NPX_", spec$group0)

  expected_detect_columns <- c(
    n_nonmissing_1, n_nonmissing_0,
    n_above_1, n_above_0,
    mean_1, mean_0, sd_1, sd_0
  )
  missing_detect_columns <- setdiff(expected_detect_columns, names(detect))
  if (length(missing_detect_columns) > 0L) {
    stop(
      "Incomplete contrast-specific detectability table for ",
      spec$label, ": ",
      paste(missing_detect_columns, collapse = ", ")
    )
  }

  for (nm in c(n_nonmissing_1, n_nonmissing_0, n_above_1, n_above_0)) {
    set(detect, which(is.na(detect[[nm]])), nm, 0)
  }

  detect[, N_group_1 := as.integer(n1)]
  detect[, N_group_0 := as.integer(n0)]
  detect[, N_nonmissing_group_1 := as.integer(get(n_nonmissing_1))]
  detect[, N_nonmissing_group_0 := as.integer(get(n_nonmissing_0))]
  detect[, percent_nonmissing_group_1 :=
    100 * N_nonmissing_group_1 / N_group_1]
  detect[, percent_nonmissing_group_0 :=
    100 * N_nonmissing_group_0 / N_group_0]
  detect[, N_above_LOD_group_1 := as.integer(get(n_above_1))]
  detect[, N_above_LOD_group_0 := as.integer(get(n_above_0))]
  detect[, percent_above_LOD_group_1 :=
    100 * N_above_LOD_group_1 / N_group_1]
  detect[, percent_above_LOD_group_0 :=
    100 * N_above_LOD_group_0 / N_group_0]
  detect[, mean_NPX_group_1 := as.numeric(get(mean_1))]
  detect[, mean_NPX_group_0 := as.numeric(get(mean_0))]
  detect[, sd_NPX_group_1 := as.numeric(get(sd_1))]
  detect[, sd_NPX_group_0 := as.numeric(get(sd_0))]

  detect[, eligible :=
    percent_nonmissing_group_1 >= 80 &
      percent_nonmissing_group_0 >= 80 &
      (
        percent_above_LOD_group_1 >= 50 |
          percent_above_LOD_group_0 >= 50
      )
  ]

  eligibility_reason <- rep("", nrow(detect))
  eligibility_reason <- append_reason(
    eligibility_reason,
    detect$percent_nonmissing_group_1 < 80,
    "group_1_nonmissing_below_80pct"
  )
  eligibility_reason <- append_reason(
    eligibility_reason,
    detect$percent_nonmissing_group_0 < 80,
    "group_0_nonmissing_below_80pct"
  )
  eligibility_reason <- append_reason(
    eligibility_reason,
    detect$percent_above_LOD_group_1 < 50 &
      detect$percent_above_LOD_group_0 < 50,
    "both_groups_above_LOD_below_50pct"
  )
  eligibility_reason[detect$eligible == TRUE] <- "ELIGIBLE"
  detect[, assay_eligibility_status := eligibility_reason]

  detect <- detect[, .(
    OlinkID, Assay, UniProt, Panel,
    N_group_1, N_group_0,
    N_nonmissing_group_1, N_nonmissing_group_0,
    percent_nonmissing_group_1, percent_nonmissing_group_0,
    N_above_LOD_group_1, N_above_LOD_group_0,
    percent_above_LOD_group_1, percent_above_LOD_group_0,
    mean_NPX_group_1, sd_NPX_group_1,
    mean_NPX_group_0, sd_NPX_group_0,
    eligible,
    assay_eligibility_status
  )]

  eligible_ids <- detect[eligible == TRUE, OlinkID]
  if (length(eligible_ids) < 100L) {
    stop("Fewer than 100 eligible assays in ", spec$label, ".")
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
  npx_long[, OlinkID := clean_text(OlinkID)]
  npx_long[, NPX_PRIMARY := as.numeric(NPX_PRIMARY)]

  if (npx_long[, anyDuplicated(paste(PATNO, OlinkID, sep = "||"))] > 0L) {
    stop("PATNO x OlinkID is duplicated in ", spec$label, ".")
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
    stop("At least one eligible assay is absent from the model matrix.")
  }

  expression_matrix <- t(as.matrix(model_data[, ..assay_columns]))
  storage.mode(expression_matrix) <- "double"
  rownames(expression_matrix) <- assay_columns
  colnames(expression_matrix) <- model_data$PATNO

  model_data[, Group := factor(
    ANALYSIS_GROUP,
    levels = c(spec$group0, spec$group1)
  )]
  model_data[, SEX_MODEL := droplevels(factor(SEX))]

  if (nlevels(model_data$Group) != 2L ||
      nlevels(model_data$SEX_MODEL) < 2L) {
    stop("Group or sex factor has insufficient levels in ", spec$label, ".")
  }

  design <- model.matrix(
    ~ Group + ANALYSIS_AGE + SEX_MODEL,
    data = model_data
  )
  if (qr(design)$rank != ncol(design)) {
    stop("Model matrix is not full rank in ", spec$label, ".")
  }

  group_coef <- grep("^Group", colnames(design), value = TRUE)
  if (length(group_coef) != 1L) {
    stop("Cannot identify one group coefficient in ", spec$label, ".")
  }

  direction_valid <-
    all(design[model_data$ANALYSIS_GROUP == spec$group0, group_coef] == 0) &&
    all(design[model_data$ANALYSIS_GROUP == spec$group1, group_coef] == 1)
  if (!direction_valid) {
    stop("Group coefficient does not encode Group 1 minus Group 0.")
  }

  fit <- lmFit(expression_matrix, design)
  fit <- eBayes(fit, robust = TRUE)

  model_result <- as.data.table(topTable(
    fit,
    coef = group_coef,
    number = Inf,
    sort.by = "none",
    adjust.method = "none",
    confint = TRUE
  ), keep.rownames = "OlinkID")

  ci_columns <- grep("^CI\\.", names(model_result), value = TRUE)
  if (length(ci_columns) != 2L) {
    stop("95% confidence intervals were not returned for ", spec$label, ".")
  }

  setnames(
    model_result,
    c("logFC", "t", "P.Value", ci_columns),
    c(
      "log2FC", "moderated_t", "raw_P",
      "CI95_lower", "CI95_upper"
    )
  )
  if ("adj.P.Val" %in% names(model_result)) {
    model_result[, adj.P.Val := NULL]
  }

  moderated_se <- fit$stdev.unscaled[, group_coef] * sqrt(fit$s2.post)
  moderated_se <- setNames(as.numeric(moderated_se), rownames(fit$coefficients))
  model_result[, standard_error := moderated_se[OlinkID]]
  model_result[, BH_FDR := p.adjust(raw_P, method = "BH")]

  finite_columns <- c(
    "log2FC", "standard_error", "moderated_t", "raw_P",
    "BH_FDR", "CI95_lower", "CI95_upper"
  )
  if (model_result[, any(!is.finite(unlist(.SD))),
                   .SDcols = finite_columns]) {
    stop("A modeled assay returned a non-finite statistic in ", spec$label, ".")
  }
  if (!isTRUE(all.equal(
    model_result$BH_FDR,
    p.adjust(model_result$raw_P, method = "BH"),
    tolerance = 1e-12
  ))) {
    stop("Within-contrast BH-FDR validation failed in ", spec$label, ".")
  }

  complete_result <- merge(
    detect,
    model_result,
    by = "OlinkID",
    all.x = TRUE,
    sort = FALSE
  )
  complete_result[, contrast := spec$label]
  complete_result[, group_1 := spec$group1]
  complete_result[, group_0 := spec$group0]
  complete_result[, effect_definition := paste0(
    "Positive log2FC = higher adjusted NPX in ", spec$group1,
    " (", spec$group1, " minus ", spec$group0, ")"
  )]

  if (complete_result[eligible == TRUE, .N] != nrow(model_result) ||
      complete_result[eligible == FALSE, any(!is.na(raw_P))]) {
    stop("Eligible/non-eligible model merge failed in ", spec$label, ".")
  }

  complete_result[, raw_p_missing := is.na(raw_P)]
  setorder(complete_result, raw_p_missing, raw_P, BH_FDR, OlinkID)
  complete_result[, raw_p_missing := NULL]
  complete_result[, rank := NA_integer_]
  complete_result[eligible == TRUE, rank := seq_len(.N)]

  desired_order <- c(
    "contrast", "group_1", "group_0", "effect_definition",
    "OlinkID", "Assay", "UniProt", "Panel",
    "N_group_1", "N_group_0",
    "N_nonmissing_group_1", "N_nonmissing_group_0",
    "percent_nonmissing_group_1", "percent_nonmissing_group_0",
    "N_above_LOD_group_1", "N_above_LOD_group_0",
    "percent_above_LOD_group_1", "percent_above_LOD_group_0",
    "mean_NPX_group_1", "sd_NPX_group_1",
    "mean_NPX_group_0", "sd_NPX_group_0",
    "eligible", "assay_eligibility_status",
    "log2FC", "standard_error", "CI95_lower", "CI95_upper",
    "moderated_t", "raw_P", "BH_FDR", "AveExpr", "B", "rank"
  )
  setcolorder(
    complete_result,
    c(desired_order, setdiff(names(complete_result), desired_order))
  )

  list(
    specification = spec,
    cohort = cohort,
    complete_results = complete_result,
    modeled_results = complete_result[eligible == TRUE],
    eligible_assays = length(eligible_ids),
    design_rank = qr(design)$rank,
    design_columns = ncol(design),
    direction_valid = direction_valid,
    duplicate_keys = 0L
  )
}

# ----------------------------
# Run the three prespecified contrasts
# ----------------------------

analyses <- lapply(contrast_specs, run_contrast)

all_significant <- rbindlist(
  lapply(analyses, function(x) {
    x$modeled_results[BH_FDR < 0.05]
  }),
  use.names = TRUE,
  fill = TRUE
)
if (nrow(all_significant) > 0L) {
  setorder(all_significant, contrast, BH_FDR, raw_P, OlinkID)
}

# ----------------------------
# Descriptive LRRK2-vs-GBA effect-profile comparison
# ----------------------------

old_lrrk2 <- fread(
  previous_lrrk2_sporadic_file,
  na.strings = c("", "NA")
)
required_old_columns <- c(
  "OlinkID", "Assay", "UniProt", "log2FC", "raw_P", "BH_FDR",
  "contrast", "eligible"
)
missing_old_columns <- setdiff(required_old_columns, names(old_lrrk2))
if (length(missing_old_columns) > 0L) {
  stop(
    "Previous LRRK2-vs-sporadic table is missing column(s): ",
    paste(missing_old_columns, collapse = ", ")
  )
}
if (!all(old_lrrk2$contrast == "LRRK2_PD_vs_Sporadic_PD")) {
  stop("The previous comparison file contains an unexpected contrast.")
}

old_lrrk2[, OlinkID := clean_text(OlinkID)]
old_lrrk2[, eligible := as_flag(eligible)]
old_lrrk2 <- old_lrrk2[
  eligible == TRUE,
  .(
    OlinkID,
    Assay_LRRK2 = Assay,
    UniProt_LRRK2 = UniProt,
    LRRK2_log2FC = as.numeric(log2FC),
    LRRK2_raw_P = as.numeric(raw_P),
    LRRK2_BH_FDR = as.numeric(BH_FDR)
  )
]

new_gba <- analyses[[1L]]$modeled_results[, .(
  OlinkID,
  Assay_GBA = Assay,
  UniProt_GBA = UniProt,
  GBA_log2FC = log2FC,
  GBA_raw_P = raw_P,
  GBA_BH_FDR = BH_FDR
)]

effect_profile <- merge(
  old_lrrk2,
  new_gba,
  by = "OlinkID",
  all = FALSE,
  sort = FALSE
)
if (nrow(effect_profile) < 100L || anyDuplicated(effect_profile$OlinkID)) {
  stop("Aligned LRRK2/GBA effect-profile table is invalid.")
}

effect_profile[, Assay := fcoalesce(
  clean_text(Assay_GBA), clean_text(Assay_LRRK2)
)]
effect_profile[, UniProt := fcoalesce(
  clean_text(UniProt_GBA), clean_text(UniProt_LRRK2)
)]
effect_profile[, same_direction :=
  sign(LRRK2_log2FC) == sign(GBA_log2FC) &
    LRRK2_log2FC != 0 & GBA_log2FC != 0
]
effect_profile[, opposite_direction :=
  sign(LRRK2_log2FC) == -sign(GBA_log2FC) &
    LRRK2_log2FC != 0 & GBA_log2FC != 0
]
effect_profile[, zero_effect_present :=
  LRRK2_log2FC == 0 | GBA_log2FC == 0
]
effect_profile[, raw_P_lt_0_05_in_either :=
  LRRK2_raw_P < 0.05 | GBA_raw_P < 0.05
]
effect_profile[, effect_difference_GBA_minus_LRRK2 :=
  GBA_log2FC - LRRK2_log2FC]
effect_profile[, opposite_effect_magnitude := fifelse(
  opposite_direction,
  abs(LRRK2_log2FC) + abs(GBA_log2FC),
  NA_real_
)]
effect_profile[, opposite_direction_rank := NA_integer_]
effect_profile[
  opposite_direction == TRUE,
  opposite_direction_rank := frank(
    -opposite_effect_magnitude,
    ties.method = "first"
  )
]

common_n <- nrow(effect_profile)
profile_pearson <- safe_cor(
  effect_profile$LRRK2_log2FC,
  effect_profile$GBA_log2FC,
  "pearson"
)
profile_spearman <- safe_cor(
  effect_profile$LRRK2_log2FC,
  effect_profile$GBA_log2FC,
  "spearman"
)
profile_same_pct <- 100 * mean(effect_profile$same_direction)
profile_opposite_pct <- 100 * mean(effect_profile$opposite_direction)
profile_zero_pct <- 100 * mean(effect_profile$zero_effect_present)

profile_restricted <- effect_profile[raw_P_lt_0_05_in_either == TRUE]
restricted_n <- nrow(profile_restricted)
restricted_pearson <- safe_cor(
  profile_restricted$LRRK2_log2FC,
  profile_restricted$GBA_log2FC,
  "pearson"
)
restricted_spearman <- safe_cor(
  profile_restricted$LRRK2_log2FC,
  profile_restricted$GBA_log2FC,
  "spearman"
)

effect_profile[, opposite_sort := as.integer(opposite_direction)]
setorder(
  effect_profile,
  -opposite_sort,
  -opposite_effect_magnitude,
  GBA_raw_P,
  LRRK2_raw_P,
  OlinkID
)
effect_profile[, opposite_sort := NULL]

largest_opposite <- head(
  effect_profile[
    opposite_direction == TRUE
  ][order(-opposite_effect_magnitude)],
  20L
)

# ----------------------------
# Final validation before writing
# ----------------------------

validation_table <- rbindlist(lapply(analyses, function(x) {
  r <- x$modeled_results
  data.table(
    contrast = x$specification$label,
    N_group_1 = unique(r$N_group_1),
    N_group_0 = unique(r$N_group_0),
    eligible_assays = x$eligible_assays,
    duplicated_PATNO_OlinkID = x$duplicate_keys,
    design_rank = x$design_rank,
    design_columns = x$design_columns,
    full_rank = x$design_rank == x$design_columns,
    direction_valid = x$direction_valid,
    finite_model_statistics = all(
      is.finite(r$log2FC) &
        is.finite(r$standard_error) &
        is.finite(r$moderated_t) &
        is.finite(r$raw_P) &
        is.finite(r$BH_FDR)
    ),
    BH_separate_and_valid = isTRUE(all.equal(
      r$BH_FDR,
      p.adjust(r$raw_P, method = "BH"),
      tolerance = 1e-12
    ))
  )
}))

if (validation_table[, any(
  duplicated_PATNO_OlinkID != 0L |
    !full_rank |
    !direction_valid |
    !finite_model_statistics |
    !BH_separate_and_valid
)]) {
  stop("At least one final contrast validation failed.")
}

protected_md5_prewrite <- tools::md5sum(protected_files)
if (!identical(
  unname(protected_md5_before),
  unname(protected_md5_prewrite)
)) {
  stop("A locked input or previous result changed during computation.")
}

# ----------------------------
# Write only after all analyses and validations succeed
# ----------------------------

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

for (x in analyses) {
  atomic_fwrite(x$complete_results, x$specification$result_file)
}
atomic_fwrite(all_significant, significant_file)
atomic_fwrite(effect_profile, effect_profile_file)
atomic_fwrite(participant_audit, participant_audit_file)

# ----------------------------
# Markdown audit and scientific summary
# ----------------------------

summary_lines <- c(
  "# Project 314 CSF — Final baseline GBA analysis",
  "",
  paste0("Run tag: `", run_tag, "`"),
  paste0("Locked preprocessing/mapping tag: `", locked_run_tag, "`"),
  "",
  "## Analysis definition",
  "",
  "- Outcome: `NPX_PRIMARY`.",
  "- Model: `NPX_PRIMARY ~ GROUP + ANALYSIS_AGE + SEX`.",
  "- Method: limma `lmFit()` followed by `eBayes(robust = TRUE)`.",
  "- Positive effect: Group 1 minus Group 0.",
  "- BH-FDR was calculated separately within each contrast.",
  "- Code 6 was already excluded by locked primary eligibility.",
  "- Code 7 participants were retained; no code 7 sensitivity was run.",
  "- Values below LOD were retained after contrast-level assay eligibility.",
  "- No raw-file reconstruction, GSEA, ORA, figures, ML, SAA, longitudinal, medication, or signature analysis was performed.",
  "",
  "## Cohort definition and audit",
  "",
  "Pure GBA-PD required all of: `OFFICIAL_GBA1 == TRUE`, curated subgroup exactly `GBA`, curated cohort code 1, curated PRIMDIAG code 1, locked primary sample eligibility, and complete age and sex.",
  "The selected GBA participants were also required by validation to agree with `FINAL_GROUP == GBA_PD` and `PURE_GBA == TRUE`.",
  "`N_OFFICIAL_MONOGENIC_FLAGS` was not used.",
  ""
)

for (i in seq_len(nrow(cohort_audit))) {
  z <- cohort_audit[i]
  summary_lines <- c(
    summary_lines,
    paste0(
      "- ", z$ANALYSIS_GROUP,
      ": N rows=", z$N_rows,
      "; unique PATNO=", z$N_unique_PATNO,
      "; missing age=", z$N_missing_age,
      "; missing sex=", z$N_missing_sex,
      "; retained code 7=", z$N_CODE7_retained,
      "; overlap=", z$N_overlap
    )
  )
}

summary_lines <- c(
  summary_lines,
  paste0("- GBA-PD count was derived, not hard-coded: ", gba_n),
  paste0("- Mixed/non-GBA curated GBA candidates excluded: ",
         length(mixed_gba_ids)),
  paste0(
    "- Excluded mixed-status PATNO: ",
    if (length(mixed_gba_ids) == 0L) "None" else
      paste(mixed_gba_ids, collapse = ", ")
  ),
  "",
  "### GBA variants among included GBA-PD participants",
  ""
)

summary_lines <- c(
  summary_lines,
  vapply(seq_len(nrow(variant_counts)), function(i) {
    paste0("- ", variant_counts$GBA_VARIANT[[i]], ": ",
           variant_counts$N[[i]])
  }, character(1L)),
  "",
  "## Proteome-wide contrast results",
  ""
)

for (x in analyses) {
  r <- x$modeled_results
  s <- x$specification
  strongest <- r[1L]
  significant <- r[BH_FDR < 0.05][order(BH_FDR, raw_P)]

  summary_lines <- c(
    summary_lines,
    paste0("### ", s$label),
    "",
    paste0("- Group 1 N: ", unique(r$N_group_1)),
    paste0("- Group 0 N: ", unique(r$N_group_0)),
    paste0("- Eligible assays tested: ", nrow(r)),
    paste0("- raw P < 0.05: ", r[raw_P < 0.05, .N]),
    paste0("- BH-FDR < 0.10: ", r[BH_FDR < 0.10, .N]),
    paste0("- BH-FDR < 0.05: ", nrow(significant)),
    paste0("- Minimum BH-FDR: ", fmt(min(r$BH_FDR))),
    paste0(
      "- Strongest assay: ", strongest$Assay,
      " (OlinkID=", strongest$OlinkID,
      ", log2FC=", fmt(strongest$log2FC),
      ", SE=", fmt(strongest$standard_error),
      ", 95% CI [", fmt(strongest$CI95_lower),
      ", ", fmt(strongest$CI95_upper), "]",
      ", raw P=", fmt(strongest$raw_P),
      ", BH-FDR=", fmt(strongest$BH_FDR), ")"
    )
  )

  if (nrow(significant) == 0L) {
    summary_lines <- c(
      summary_lines,
      "- Formal FDR-significant proteins: None."
    )
  } else {
    summary_lines <- c(
      summary_lines,
      "- Top formal FDR-significant proteins:"
    )
    top_sig <- significant[seq_len(min(10L, .N))]
    summary_lines <- c(
      summary_lines,
      vapply(seq_len(nrow(top_sig)), function(i) {
        z <- top_sig[i]
        paste0(
          "  - ", z$Assay,
          ": log2FC=", fmt(z$log2FC),
          "; 95% CI [", fmt(z$CI95_lower),
          ", ", fmt(z$CI95_upper), "]",
          "; raw P=", fmt(z$raw_P),
          "; BH-FDR=", fmt(z$BH_FDR),
          "; direction=",
          ifelse(z$log2FC > 0, paste0("higher in ", s$group1),
                 paste0("lower in ", s$group1))
        )
      }, character(1L))
    )
  }
  summary_lines <- c(summary_lines, "")
}

summary_lines <- c(
  summary_lines,
  "## Descriptive LRRK2-vs-GBA effect-profile comparison",
  "",
  "The two profiles share Sporadic-PD as comparator; the following agreement statistics are descriptive and are not independent replication.",
  paste0("- Assays eligible in both contrasts: ", common_n),
  paste0("- Pearson correlation of log2FC: ", fmt(profile_pearson)),
  paste0("- Spearman correlation of log2FC: ", fmt(profile_spearman)),
  paste0("- Same effect direction: ", fmt(profile_same_pct), "%"),
  paste0("- Opposite effect direction: ", fmt(profile_opposite_pct), "%"),
  paste0("- Exact zero in at least one profile: ", fmt(profile_zero_pct), "%"),
  paste0("- Assays with raw P < 0.05 in at least one profile: ", restricted_n),
  paste0("- Restricted Pearson correlation: ", fmt(restricted_pearson)),
  paste0("- Restricted Spearman correlation: ", fmt(restricted_spearman)),
  "- The formal genetic-group comparison is the direct LRRK2_PD vs GBA_PD limma model above.",
  "",
  "### Largest opposite-direction effects",
  ""
)

if (nrow(largest_opposite) == 0L) {
  summary_lines <- c(summary_lines, "- None.")
} else {
  summary_lines <- c(
    summary_lines,
    vapply(seq_len(nrow(largest_opposite)), function(i) {
      z <- largest_opposite[i]
      paste0(
        "- ", z$Assay,
        " (", z$OlinkID, ")",
        ": LRRK2-vs-sporadic log2FC=", fmt(z$LRRK2_log2FC),
        "; GBA-vs-sporadic log2FC=", fmt(z$GBA_log2FC),
        "; combined opposite magnitude=", fmt(z$opposite_effect_magnitude)
      )
    }, character(1L))
  )
}

summary_lines <- c(
  summary_lines,
  "",
  "## Validation",
  "",
  "- PATNO is unique in the locked participant table.",
  "- OlinkID is unique in the locked assay table.",
  "- Every participant belongs to at most one analysis group.",
  "- Locked LRRK2-PD, Sporadic-PD and Healthy-Control counts reproduced 93, 458 and 117.",
  "- No duplicate PATNO x OlinkID rows were present among analysis participants.",
  "- All three design matrices were full rank.",
  "- Positive coefficients were validated as Group 1 minus Group 0.",
  "- All modeled assays returned finite coefficients, standard errors, moderated t-statistics, P values, FDR values and confidence intervals.",
  "- BH-FDR was recomputed and validated separately within each contrast.",
  "- Locked inputs, the previous five final contrasts and previous GSEA outputs were checksum-protected and unchanged.",
  "",
  "## Concise scientific interpretation",
  ""
)

for (x in analyses) {
  r <- x$modeled_results
  s <- x$specification
  n_sig <- r[BH_FDR < 0.05, .N]
  if (n_sig == 0L) {
    summary_lines <- c(
      summary_lines,
      paste0(
        "- ", s$label,
        ": no protein met BH-FDR < 0.05; any effect-direction pattern is descriptive."
      )
    )
  } else {
    sig_names <- r[BH_FDR < 0.05][order(BH_FDR),
                                  paste(Assay, collapse = ", ")]
    summary_lines <- c(
      summary_lines,
      paste0(
        "- ", s$label, ": ", n_sig,
        " proteins met BH-FDR < 0.05 (", sig_names, ")."
      )
    )
  }
}

summary_lines <- c(
  summary_lines,
  "- Correlation between LRRK2-vs-sporadic and GBA-vs-sporadic profiles is descriptive because the comparator is shared.",
  "- Direct LRRK2_PD vs GBA_PD results provide the formal test of differences between genetic groups.",
  "",
  "## Software",
  "",
  paste0("- ", R.version.string),
  paste0("- DBI: ", as.character(packageVersion("DBI"))),
  paste0("- duckdb: ", as.character(packageVersion("duckdb"))),
  paste0("- data.table: ", as.character(packageVersion("data.table"))),
  paste0("- limma: ", as.character(packageVersion("limma"))),
  "",
  "## Output files",
  "",
  paste0("- `", normalizePath(participant_audit_file, mustWork = FALSE), "`"),
  paste0("- `", normalizePath(significant_file, mustWork = FALSE), "`"),
  paste0("- `", normalizePath(effect_profile_file, mustWork = FALSE), "`"),
  vapply(contrast_specs, function(s) {
    paste0("- `", normalizePath(s$result_file, mustWork = FALSE), "`")
  }, character(1L)),
  paste0("- `", normalizePath(summary_file, mustWork = FALSE), "`")
)

atomic_write_lines(summary_lines, summary_file)

# Final read-back and checksum protection.
if (!all(file.exists(all_outputs))) {
  stop("At least one required output was not created.")
}

for (path in vapply(contrast_specs, `[[`, character(1L), "result_file")) {
  header <- fread(path, nrows = 0L)
  required_result_columns <- c(
    "OlinkID", "Assay", "UniProt", "Panel", "group_1", "group_0",
    "N_group_1", "N_group_0",
    "N_nonmissing_group_1", "N_nonmissing_group_0",
    "percent_nonmissing_group_1", "percent_nonmissing_group_0",
    "percent_above_LOD_group_1", "percent_above_LOD_group_0",
    "log2FC", "standard_error", "moderated_t", "raw_P", "BH_FDR",
    "CI95_lower", "CI95_upper",
    "mean_NPX_group_1", "sd_NPX_group_1",
    "mean_NPX_group_0", "sd_NPX_group_0",
    "eligible", "assay_eligibility_status"
  )
  if (!all(required_result_columns %in% names(header))) {
    stop("Read-back validation failed for: ", path)
  }
}

protected_md5_after <- tools::md5sum(protected_files)
if (!identical(
  unname(protected_md5_before),
  unname(protected_md5_after)
)) {
  stop("A locked input or previous final output changed during this run.")
}

cat("Project 314 final baseline CSF GBA analysis complete.\n")
cat(normalizePath(summary_file, mustWork = FALSE), "\n")
