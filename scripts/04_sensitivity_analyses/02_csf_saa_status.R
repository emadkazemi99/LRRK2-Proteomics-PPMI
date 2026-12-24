#!/usr/bin/env Rscript
# ============================================================
# PPMI Project 314 CSF
# Final focused SAA analyses
#
# Analysis 1 (secondary sensitivity):
#   LRRK2_PD vs Sporadic_PD, adjusted for baseline CSF SAA
#   NPX_PRIMARY ~ GROUP + SAA_STATUS + ANALYSIS_AGE + SEX
#   Uses the exact 926 assays from the locked M0 analysis.
#
# Analysis 2 (within LRRK2_PD):
#   SAA-positive vs SAA-negative
#   NPX_PRIMARY ~ SAA_STATUS + ANALYSIS_AGE + SEX
#   Recalculates 80%/50% assay eligibility within the 60/33 groups.
#
# CSFSAA 0 = negative; 1 = positive LBD-like.
# CSFSAA 2 (inconclusive) and 3 (positive MSA-like) are excluded.
# ============================================================

required_packages <- c(
  "arrow", "data.table", "dplyr", "limma", "readxl", "statmod"
)

missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1L), quietly = TRUE)
]

if (length(missing_packages) > 0L) {
  stop(
    "Missing required R package(s): ",
    paste(missing_packages, collapse = ", "),
    "\nInstall CRAN packages with install.packages() and limma with ",
    "BiocManager::install('limma')."
  )
}

suppressPackageStartupMessages({
  library(arrow)
  library(data.table)
  library(dplyr)
  library(limma)
  library(readxl)
})

# ------------------------------------------------------------
# 1. Inputs and outputs
# ------------------------------------------------------------

input_dir <- "work"

participants_file <- file.path(
  input_dir, "PROJECT314_CSF_BASELINE_PARTICIPANTS.csv"
)
assays_file <- file.path(
  input_dir, "PROJECT314_CSF_BASELINE_ASSAYS.csv"
)
values_file <- file.path(
  input_dir, "PROJECT314_CSF_BASELINE_VALUES.parquet"
)
curated_file <- file.path(
  input_dir, "PPMI_Curated_Data_Cut_Public_20260511.xlsx"
)
curated_sheet <- "20260511"
m0_file <- file.path(
  input_dir,
  "PROJECT314_LRRK2_PD_vs_Sporadic_PD_CURATED_GENETIC_20260920_ALL_RESULTS.csv"
)

output_dir <- file.path(
  input_dir, "PROJECT314_FINAL_LRRK2_SAA_ANALYSES_20260921"
)

adjusted_all_file <- file.path(
  output_dir,
  "PROJECT314_LRRK2_VS_SPORADIC_SAA_ADJUSTED_ALL_RESULTS.csv"
)
adjusted_fdr_file <- file.path(
  output_dir,
  "PROJECT314_LRRK2_VS_SPORADIC_SAA_ADJUSTED_FDR_LT_0_05.csv"
)
adjusted_comparison_file <- file.path(
  output_dir,
  "PROJECT314_LRRK2_VS_SPORADIC_M0_VS_SAA_ADJUSTED_COMPARISON.csv"
)
adjusted_markers_file <- file.path(
  output_dir,
  "PROJECT314_LRRK2_VS_SPORADIC_M0_VS_SAA_ADJUSTED_8_MARKERS.csv"
)
within_all_file <- file.path(
  output_dir,
  "PROJECT314_LRRK2_SAA_POSITIVE_VS_NEGATIVE_ALL_RESULTS.csv"
)
within_fdr_file <- file.path(
  output_dir,
  "PROJECT314_LRRK2_SAA_POSITIVE_VS_NEGATIVE_FDR_LT_0_05.csv"
)
within_detectability_file <- file.path(
  output_dir,
  "PROJECT314_LRRK2_SAA_POSITIVE_VS_NEGATIVE_DETECTABILITY.csv"
)
cohort_audit_file <- file.path(
  output_dir,
  "PROJECT314_LRRK2_SAA_COHORT_AUDIT.csv"
)
summary_file <- file.path(
  output_dir,
  "PROJECT314_LRRK2_SAA_ANALYSES_SUMMARY.md"
)

required_inputs <- c(
  participants_file, assays_file, values_file, curated_file, m0_file
)

if (!all(file.exists(required_inputs))) {
  stop(
    "Missing input file(s):\n",
    paste(required_inputs[!file.exists(required_inputs)], collapse = "\n")
  )
}

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

output_files <- c(
  adjusted_all_file,
  adjusted_fdr_file,
  adjusted_comparison_file,
  adjusted_markers_file,
  within_all_file,
  within_fdr_file,
  within_detectability_file,
  cohort_audit_file,
  summary_file
)

if (any(file.exists(output_files))) {
  stop(
    "Output file(s) already exist. Move or rename them before rerunning:\n",
    paste(output_files[file.exists(output_files)], collapse = "\n")
  )
}

# ------------------------------------------------------------
# 2. Helpers
# ------------------------------------------------------------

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

fmt <- function(x, digits = 4L) {
  ifelse(is.na(x), "NA", formatC(x, format = "g", digits = digits))
}

atomic_fwrite <- function(x, path) {
  temp_path <- paste0(path, ".tmp")
  on.exit(unlink(temp_path), add = TRUE)
  data.table::fwrite(x, temp_path, na = "")
  if (!file.rename(temp_path, path)) {
    stop("Could not finalize output: ", path)
  }
}

atomic_write_lines <- function(x, path) {
  temp_path <- paste0(path, ".tmp")
  on.exit(unlink(temp_path), add = TRUE)
  writeLines(x, temp_path, useBytes = TRUE)
  if (!file.rename(temp_path, path)) {
    stop("Could not finalize output: ", path)
  }
}

direction_label <- function(x, positive_label, negative_label) {
  data.table::fifelse(
    is.na(x),
    NA_character_,
    data.table::fifelse(
      x > 0,
      positive_label,
      data.table::fifelse(x < 0, negative_label, "No difference")
    )
  )
}

make_expression_data <- function(values_long, cohort, assay_ids) {
  x <- values_long[
    OlinkID %in% assay_ids & !is.na(NPX_PRIMARY),
    .(PATNO, OlinkID, NPX_PRIMARY)
  ]

  if (x[, anyDuplicated(paste(PATNO, OlinkID, sep = "||"))] > 0L) {
    stop("PATNO x OlinkID is duplicated in collected values.")
  }

  wide <- data.table::dcast(
    x,
    PATNO ~ OlinkID,
    value.var = "NPX_PRIMARY"
  )

  cohort_copy <- data.table::copy(cohort)
  cohort_copy[, locked_order := seq_len(.N)]

  model_data <- merge(
    cohort_copy,
    wide,
    by = "PATNO",
    all.x = TRUE,
    sort = FALSE
  )
  data.table::setorder(model_data, locked_order)

  missing_assays <- setdiff(assay_ids, names(model_data))
  if (length(missing_assays) > 0L) {
    stop(
      "Assay(s) absent from expression matrix: ",
      paste(missing_assays, collapse = ", ")
    )
  }

  expression_matrix <- t(as.matrix(model_data[, ..assay_ids]))
  storage.mode(expression_matrix) <- "double"
  rownames(expression_matrix) <- assay_ids
  colnames(expression_matrix) <- model_data$PATNO

  if (!identical(colnames(expression_matrix), model_data$PATNO)) {
    stop("Expression matrix is not aligned with model data.")
  }

  list(model_data = model_data, expression_matrix = expression_matrix)
}

fit_limma <- function(
  expression_matrix,
  design,
  coefficient,
  annotation,
  model_name,
  formula_text,
  contrast_name,
  group_1,
  group_0,
  n_group_1,
  n_group_0,
  positive_direction,
  negative_direction
) {
  if (qr(design)$rank != ncol(design)) {
    stop(model_name, " design matrix is not full rank.")
  }

  if (!coefficient %in% colnames(design)) {
    stop("Coefficient not found in ", model_name, ": ", coefficient)
  }

  fit <- limma::lmFit(expression_matrix, design)
  fit <- limma::eBayes(fit, robust = TRUE)

  result <- data.table::as.data.table(
    limma::topTable(
      fit,
      coef = coefficient,
      number = Inf,
      sort.by = "none",
      adjust.method = "none",
      confint = TRUE
    ),
    keep.rownames = "OlinkID"
  )

  required_limma_columns <- c(
    "logFC", "CI.L", "CI.R", "AveExpr", "t", "P.Value", "B"
  )
  if (!all(required_limma_columns %in% names(result))) {
    stop("Expected limma output columns are missing in ", model_name, ".")
  }

  data.table::setnames(
    result,
    c("logFC", "CI.L", "CI.R", "t", "P.Value"),
    c(
      "log2FC", "CI95_lower", "CI95_upper",
      "moderated_t", "raw_P"
    )
  )
  if ("adj.P.Val" %in% names(result)) result[, adj.P.Val := NULL]

  result[, BH_FDR := stats::p.adjust(raw_P, method = "BH")]
  result[, effect_direction := direction_label(
    log2FC,
    positive_direction,
    negative_direction
  )]
  result[, model := model_name]
  result[, model_formula := formula_text]
  result[, contrast := contrast_name]
  result[, group_1 := group_1]
  result[, group_0 := group_0]
  result[, N_group_1 := as.integer(n_group_1)]
  result[, N_group_0 := as.integer(n_group_0)]

  result <- merge(
    result,
    annotation,
    by = "OlinkID",
    all.x = TRUE,
    sort = FALSE
  )

  result[, abs_effect_order := abs(log2FC)]
  data.table::setorder(
    result, raw_P, BH_FDR, -abs_effect_order, OlinkID
  )
  result[, abs_effect_order := NULL]
  result[, rank := seq_len(.N)]

  if (anyNA(result$raw_P) || anyNA(result$BH_FDR)) {
    stop("Missing P value or FDR in ", model_name, ".")
  }
  if (!isTRUE(all.equal(
    result$BH_FDR,
    stats::p.adjust(result$raw_P, method = "BH"),
    tolerance = 1e-12
  ))) {
    stop("BH-FDR validation failed in ", model_name, ".")
  }

  result[]
}

select_result_columns <- function(x, prefix) {
  y <- x[, .(
    OlinkID,
    log2FC,
    CI95_lower,
    CI95_upper,
    moderated_t,
    raw_P,
    BH_FDR,
    effect_direction,
    rank
  )]
  old_names <- setdiff(names(y), "OlinkID")
  data.table::setnames(y, old_names, paste0(prefix, "_", old_names))
  y
}

# ------------------------------------------------------------
# 3. Locked participants and assay annotation
# ------------------------------------------------------------

participants <- data.table::fread(
  participants_file,
  na.strings = c("", "NA")
)

required_participant_columns <- c(
  "PATNO", "FINAL_GROUP", "ANALYSIS_AGE", "SEX",
  "PRIMARY_SAMPLE_ELIGIBLE"
)
if (!all(required_participant_columns %in% names(participants))) {
  stop(
    "Missing participant column(s): ",
    paste(
      setdiff(required_participant_columns, names(participants)),
      collapse = ", "
    )
  )
}

participants[, PATNO := normalize_patno(PATNO)]
participants[, FINAL_GROUP := trimws(as.character(FINAL_GROUP))]
participants[, ANALYSIS_AGE := suppressWarnings(as.numeric(ANALYSIS_AGE))]
participants[, SEX := trimws(as.character(SEX))]
participants[, PRIMARY_ELIGIBLE := as_flag(PRIMARY_SAMPLE_ELIGIBLE)]

if (anyNA(participants$PATNO) || anyDuplicated(participants$PATNO)) {
  stop("PATNO is missing or duplicated in participant mapping.")
}

locked_cohort <- participants[
  PRIMARY_ELIGIBLE == TRUE &
    FINAL_GROUP %in% c("LRRK2_PD", "Sporadic_PD") &
    !is.na(ANALYSIS_AGE) &
    !is.na(SEX) &
    SEX != "",
  .(PATNO, FINAL_GROUP, ANALYSIS_AGE, SEX)
]

if (
  locked_cohort[FINAL_GROUP == "LRRK2_PD", uniqueN(PATNO)] != 93L ||
  locked_cohort[FINAL_GROUP == "Sporadic_PD", uniqueN(PATNO)] != 458L ||
  anyDuplicated(locked_cohort$PATNO)
) {
  stop("Locked 93/458 participant counts were not reproduced.")
}

assays <- data.table::fread(assays_file, na.strings = c("", "NA"))
required_assay_columns <- c("OlinkID", "Assay", "UniProt", "Panel")
if (!all(required_assay_columns %in% names(assays))) {
  stop("Required assay annotation columns are missing.")
}

annotation <- unique(assays[, ..required_assay_columns])
annotation[, OlinkID := trimws(as.character(OlinkID))]
if (anyNA(annotation$OlinkID) || anyDuplicated(annotation$OlinkID)) {
  stop("OlinkID is missing or duplicated in assay annotation.")
}

# ------------------------------------------------------------
# 4. Baseline CSFSAA classification
# ------------------------------------------------------------

curated <- data.table::as.data.table(
  readxl::read_excel(
    curated_file,
    sheet = curated_sheet,
    na = c("", "NA")
  )
)

required_saa_columns <- c("PATNO", "EVENT_ID", "CSFSAA")
if (!all(required_saa_columns %in% names(curated))) {
  stop(
    "Missing curated SAA column(s): ",
    paste(setdiff(required_saa_columns, names(curated)), collapse = ", ")
  )
}

saa <- curated[
  trimws(as.character(EVENT_ID)) == "BL",
  .(
    PATNO = normalize_patno(PATNO),
    CSFSAA_code = trimws(as.character(CSFSAA))
  )
]
saa <- saa[PATNO %in% locked_cohort$PATNO]

if (anyDuplicated(saa$PATNO)) {
  stop("Duplicate baseline CSFSAA rows exist in the locked cohort.")
}

saa[, SAA_DETAILED := data.table::fcase(
  CSFSAA_code == "0", "SAA_negative",
  CSFSAA_code == "1", "SAA_positive_LBD_like",
  CSFSAA_code == "2", "SAA_inconclusive",
  CSFSAA_code == "3", "SAA_positive_MSA_like",
  default = "SAA_missing_or_unknown"
)]

saa[, SAA_STATUS := data.table::fcase(
  CSFSAA_code == "0", "SAA_negative",
  CSFSAA_code == "1", "SAA_positive",
  default = NA_character_
)]

cohort_saa <- merge(
  locked_cohort,
  saa,
  by = "PATNO",
  all.x = TRUE,
  sort = FALSE
)

if (nrow(cohort_saa) != 551L || anyDuplicated(cohort_saa$PATNO)) {
  stop("SAA join changed the locked participant set.")
}

cohort_audit <- cohort_saa[, .(
  N = .N,
  included_in_binary_SAA_analyses = !is.na(SAA_STATUS[[1L]])
), by = .(FINAL_GROUP, CSFSAA_code, SAA_DETAILED, SAA_STATUS)]
data.table::setorder(cohort_audit, FINAL_GROUP, CSFSAA_code)

expected_audit <- cohort_saa[, .N, by = .(FINAL_GROUP, CSFSAA_code)]
expected_counts <- data.table(
  FINAL_GROUP = c(
    "LRRK2_PD", "LRRK2_PD",
    "Sporadic_PD", "Sporadic_PD", "Sporadic_PD", "Sporadic_PD"
  ),
  CSFSAA_code = c("0", "1", "0", "1", "2", "3"),
  expected_N = c(33L, 60L, 55L, 393L, 6L, 4L)
)
expected_check <- merge(
  expected_counts,
  expected_audit,
  by = c("FINAL_GROUP", "CSFSAA_code"),
  all.x = TRUE
)

if (anyNA(expected_check$N) || any(expected_check$N != expected_check$expected_N)) {
  stop("Baseline CSFSAA counts do not match the locked audit.")
}

binary_cohort <- cohort_saa[!is.na(SAA_STATUS)]

if (
  binary_cohort[FINAL_GROUP == "LRRK2_PD", uniqueN(PATNO)] != 93L ||
  binary_cohort[FINAL_GROUP == "Sporadic_PD", uniqueN(PATNO)] != 448L
) {
  stop("Expected binary-SAA cohort counts 93/448 were not reproduced.")
}

lrrk2_saa_cohort <- binary_cohort[FINAL_GROUP == "LRRK2_PD"]
if (
  lrrk2_saa_cohort[SAA_STATUS == "SAA_positive", uniqueN(PATNO)] != 60L ||
  lrrk2_saa_cohort[SAA_STATUS == "SAA_negative", uniqueN(PATNO)] != 33L
) {
  stop("Expected within-LRRK2 SAA counts 60/33 were not reproduced.")
}

# ------------------------------------------------------------
# 5. Locked M0 result and its exact 926-assay set
# ------------------------------------------------------------

m0 <- data.table::fread(m0_file, na.strings = c("", "NA"))
required_m0_columns <- c(
  "OlinkID", "log2FC", "CI95_lower", "CI95_upper",
  "moderated_t", "raw_P", "BH_FDR", "contrast",
  "group_1", "group_0", "N_group_1", "N_group_0"
)
if (!all(required_m0_columns %in% names(m0))) {
  stop("Required locked M0 columns are missing.")
}

m0[, OlinkID := trimws(as.character(OlinkID))]
if (
  nrow(m0) != 926L ||
  anyNA(m0$OlinkID) ||
  anyDuplicated(m0$OlinkID) ||
  !all(m0$contrast == "LRRK2_PD_vs_Sporadic_PD") ||
  !all(m0$group_1 == "LRRK2_PD") ||
  !all(m0$group_0 == "Sporadic_PD") ||
  !all(m0$N_group_1 == 93L) ||
  !all(m0$N_group_0 == 458L)
) {
  stop("Selected M0 file is not the locked 93-vs-458, 926-assay result.")
}

if (!"rank" %in% names(m0)) {
  data.table::setorder(m0, raw_P, BH_FDR, OlinkID)
  m0[, rank := seq_len(.N)]
}

m0[, effect_direction := direction_label(
  log2FC,
  "Higher in LRRK2_PD",
  "Lower in LRRK2_PD"
)]
locked_assay_ids <- m0$OlinkID

# ------------------------------------------------------------
# 6. Analysis 1: group effect adjusted for binary SAA
# ------------------------------------------------------------

values_dataset <- arrow::open_dataset(values_file, format = "parquet")
required_value_columns <- c("PATNO", "OlinkID", "NPX_PRIMARY", "LOD")
if (!all(required_value_columns %in% names(values_dataset))) {
  stop("Required analysis-ready values columns are missing.")
}

adjusted_values <- values_dataset |>
  dplyr::filter(
    .data$PATNO %in% binary_cohort$PATNO,
    .data$OlinkID %in% locked_assay_ids
  ) |>
  dplyr::select(PATNO, OlinkID, NPX_PRIMARY) |>
  dplyr::collect() |>
  data.table::as.data.table()

adjusted_values[, PATNO := normalize_patno(PATNO)]
adjusted_values[, OlinkID := trimws(as.character(OlinkID))]
adjusted_values[, NPX_PRIMARY := suppressWarnings(as.numeric(NPX_PRIMARY))]

adjusted_matrix <- make_expression_data(
  adjusted_values,
  binary_cohort[, .(
    PATNO, FINAL_GROUP, SAA_STATUS, ANALYSIS_AGE, SEX
  )],
  locked_assay_ids
)

adjusted_model_data <- adjusted_matrix$model_data
adjusted_model_data[, GROUP := stats::relevel(
  factor(FINAL_GROUP), ref = "Sporadic_PD"
)]
adjusted_model_data[, SAA_MODEL := stats::relevel(
  factor(SAA_STATUS), ref = "SAA_negative"
)]
adjusted_model_data[, SEX_MODEL := droplevels(factor(SEX))]

adjusted_design <- stats::model.matrix(
  ~ GROUP + SAA_MODEL + ANALYSIS_AGE + SEX_MODEL,
  data = adjusted_model_data
)
adjusted_rank <- qr(adjusted_design)$rank
if (adjusted_rank != ncol(adjusted_design)) {
  stop("SAA-adjusted group design matrix is not full rank.")
}

adjusted_result <- fit_limma(
  expression_matrix = adjusted_matrix$expression_matrix,
  design = adjusted_design,
  coefficient = "GROUPLRRK2_PD",
  annotation = annotation,
  model_name = "SAA_adjusted_group_sensitivity",
  formula_text =
    "NPX_PRIMARY ~ GROUP + SAA_STATUS + ANALYSIS_AGE + SEX",
  contrast_name = "LRRK2_PD_vs_Sporadic_PD_SAA_adjusted",
  group_1 = "LRRK2_PD",
  group_0 = "Sporadic_PD",
  n_group_1 = 93L,
  n_group_0 = 448L,
  positive_direction = "Higher in LRRK2_PD",
  negative_direction = "Lower in LRRK2_PD"
)

if (
  nrow(adjusted_result) != 926L ||
  !setequal(adjusted_result$OlinkID, locked_assay_ids)
) {
  stop("SAA-adjusted analysis did not preserve the exact M0 assay set.")
}

m0_selected <- select_result_columns(m0, "M0")
adjusted_selected <- select_result_columns(adjusted_result, "SAA_adjusted")

adjusted_comparison <- merge(
  m0_selected,
  adjusted_selected,
  by = "OlinkID",
  all = FALSE,
  sort = FALSE
)
adjusted_comparison <- merge(
  adjusted_comparison,
  annotation,
  by = "OlinkID",
  all.x = TRUE,
  sort = FALSE
)

adjusted_comparison[, `:=`(
  log2FC_change = SAA_adjusted_log2FC - M0_log2FC,
  absolute_effect_change =
    abs(SAA_adjusted_log2FC) - abs(M0_log2FC),
  percent_absolute_attenuation = data.table::fifelse(
    abs(M0_log2FC) > 0,
    100 * (1 - abs(SAA_adjusted_log2FC) / abs(M0_log2FC)),
    NA_real_
  ),
  same_direction = sign(SAA_adjusted_log2FC) == sign(M0_log2FC),
  M0_FDR_lt_0_05 = M0_BH_FDR < 0.05,
  SAA_adjusted_FDR_lt_0_05 = SAA_adjusted_BH_FDR < 0.05,
  significant_in_both =
    M0_BH_FDR < 0.05 & SAA_adjusted_BH_FDR < 0.05
)]
data.table::setorder(adjusted_comparison, M0_rank, OlinkID)

focus_markers <- c(
  "ITGB2", "TLR3", "GPNMB", "GPX1",
  "TMEM106A", "OLR1", "PRL", "CHIT1"
)
adjusted_comparison[, Assay_key := toupper(trimws(as.character(Assay)))]
adjusted_markers <- adjusted_comparison[Assay_key %in% focus_markers]

missing_markers <- setdiff(focus_markers, unique(adjusted_markers$Assay_key))
if (length(missing_markers) > 0L) {
  stop(
    "Focused marker(s) absent from adjusted comparison: ",
    paste(missing_markers, collapse = ", ")
  )
}
adjusted_markers[, marker_order := match(Assay_key, focus_markers)]
data.table::setorder(adjusted_markers, marker_order, OlinkID)
adjusted_markers[, marker_order := NULL]
adjusted_markers[, Assay_key := NULL]
adjusted_comparison[, Assay_key := NULL]

# ------------------------------------------------------------
# 7. Analysis 2: proteome-wide SAA-positive vs SAA-negative
#    within the locked LRRK2_PD group
# ------------------------------------------------------------

within_values <- values_dataset |>
  dplyr::filter(.data$PATNO %in% lrrk2_saa_cohort$PATNO) |>
  dplyr::select(PATNO, OlinkID, NPX_PRIMARY, LOD) |>
  dplyr::collect() |>
  data.table::as.data.table()

within_values[, PATNO := normalize_patno(PATNO)]
within_values[, OlinkID := trimws(as.character(OlinkID))]
within_values[, NPX_PRIMARY := suppressWarnings(as.numeric(NPX_PRIMARY))]
within_values[, LOD := suppressWarnings(as.numeric(LOD))]

if (within_values[, anyDuplicated(paste(PATNO, OlinkID, sep = "||"))] > 0L) {
  stop("PATNO x OlinkID is duplicated in within-LRRK2 values.")
}

within_values <- merge(
  within_values,
  lrrk2_saa_cohort[, .(PATNO, SAA_STATUS)],
  by = "PATNO",
  all.x = TRUE,
  sort = FALSE
)

within_counts <- lrrk2_saa_cohort[, .(
  N_group_total = uniqueN(PATNO)
), by = SAA_STATUS]

within_detect_long <- within_values[, .(
  N_nonmissing = sum(!is.na(NPX_PRIMARY)),
  N_above_LOD = sum(
    !is.na(NPX_PRIMARY) & !is.na(LOD) & NPX_PRIMARY > LOD
  ),
  median_NPX = if (all(is.na(NPX_PRIMARY))) {
    NA_real_
  } else {
    stats::median(NPX_PRIMARY, na.rm = TRUE)
  }
), by = .(OlinkID, SAA_STATUS)]

within_detect_long <- merge(
  within_detect_long,
  within_counts,
  by = "SAA_STATUS",
  all.x = TRUE,
  sort = FALSE
)
within_detect_long[, percent_nonmissing :=
  100 * N_nonmissing / N_group_total]
within_detect_long[, percent_above_LOD :=
  100 * N_above_LOD / N_group_total]

within_detectability <- data.table::dcast(
  within_detect_long,
  OlinkID ~ SAA_STATUS,
  value.var = c(
    "N_group_total", "N_nonmissing", "percent_nonmissing",
    "N_above_LOD", "percent_above_LOD", "median_NPX"
  )
)

required_detectability_columns <- c(
  "percent_nonmissing_SAA_positive",
  "percent_nonmissing_SAA_negative",
  "percent_above_LOD_SAA_positive",
  "percent_above_LOD_SAA_negative"
)
if (!all(required_detectability_columns %in% names(within_detectability))) {
  stop("Within-LRRK2 detectability columns are incomplete.")
}

within_detectability[, eligible :=
  percent_nonmissing_SAA_positive >= 80 &
    percent_nonmissing_SAA_negative >= 80 &
    (
      percent_above_LOD_SAA_positive >= 50 |
        percent_above_LOD_SAA_negative >= 50
    )
]

within_detectability <- merge(
  within_detectability,
  annotation,
  by = "OlinkID",
  all.x = TRUE,
  sort = FALSE
)

within_assay_ids <- within_detectability[eligible == TRUE, OlinkID]
if (length(within_assay_ids) < 100L) {
  stop("Fewer than 100 assays are eligible within LRRK2_PD SAA groups.")
}

within_matrix <- make_expression_data(
  within_values,
  lrrk2_saa_cohort[, .(
    PATNO, SAA_STATUS, ANALYSIS_AGE, SEX
  )],
  within_assay_ids
)

within_model_data <- within_matrix$model_data
within_model_data[, SAA_MODEL := stats::relevel(
  factor(SAA_STATUS), ref = "SAA_negative"
)]
within_model_data[, SEX_MODEL := droplevels(factor(SEX))]

within_design <- stats::model.matrix(
  ~ SAA_MODEL + ANALYSIS_AGE + SEX_MODEL,
  data = within_model_data
)
within_rank <- qr(within_design)$rank
if (within_rank != ncol(within_design)) {
  stop("Within-LRRK2 SAA design matrix is not full rank.")
}

within_result <- fit_limma(
  expression_matrix = within_matrix$expression_matrix,
  design = within_design,
  coefficient = "SAA_MODELSAA_positive",
  annotation = annotation,
  model_name = "Within_LRRK2_PD_SAA_status",
  formula_text = "NPX_PRIMARY ~ SAA_STATUS + ANALYSIS_AGE + SEX",
  contrast_name = "LRRK2_PD_SAA_positive_vs_SAA_negative",
  group_1 = "SAA_positive",
  group_0 = "SAA_negative",
  n_group_1 = 60L,
  n_group_0 = 33L,
  positive_direction = "Higher in SAA-positive LRRK2_PD",
  negative_direction = "Lower in SAA-positive LRRK2_PD"
)

if (
  nrow(within_result) != length(within_assay_ids) ||
  !setequal(within_result$OlinkID, within_assay_ids)
) {
  stop("Within-LRRK2 result does not match its eligible assay set.")
}

# ------------------------------------------------------------
# 8. Compact summary
# ------------------------------------------------------------

effect_pearson <- stats::cor(
  adjusted_comparison$M0_log2FC,
  adjusted_comparison$SAA_adjusted_log2FC,
  method = "pearson"
)
effect_spearman <- stats::cor(
  adjusted_comparison$M0_log2FC,
  adjusted_comparison$SAA_adjusted_log2FC,
  method = "spearman"
)
same_direction_n <- adjusted_comparison[same_direction == TRUE, .N]

adjusted_strongest <- adjusted_result[1L]
within_strongest <- within_result[1L]

marker_lines <- vapply(
  seq_len(nrow(adjusted_markers)),
  function(i) {
    z <- adjusted_markers[i]
    paste0(
      "- ", z$Assay, ": M0 log2FC=", fmt(z$M0_log2FC),
      ", FDR=", fmt(z$M0_BH_FDR),
      "; SAA-adjusted log2FC=", fmt(z$SAA_adjusted_log2FC),
      ", 95% CI [", fmt(z$SAA_adjusted_CI95_lower),
      ", ", fmt(z$SAA_adjusted_CI95_upper), "]",
      ", P=", fmt(z$SAA_adjusted_raw_P),
      ", FDR=", fmt(z$SAA_adjusted_BH_FDR),
      ", attenuation=", fmt(z$percent_absolute_attenuation), "%",
      ", same direction=", z$same_direction
    )
  },
  character(1L)
)

summary_lines <- c(
  "# Project 314 CSF — Final LRRK2 SAA analyses",
  "",
  "## Baseline SAA audit",
  "",
  "- LRRK2_PD: 60 SAA-positive LBD-like; 33 SAA-negative.",
  paste0(
    "- Sporadic_PD: 393 SAA-positive LBD-like; 55 SAA-negative; ",
    "6 inconclusive and 4 positive MSA-like excluded."
  ),
  "- Binary-SAA adjusted comparison: 93 LRRK2_PD vs 448 Sporadic_PD.",
  "",
  "## Analysis 1: LRRK2_PD vs Sporadic_PD adjusted for SAA",
  "",
  "- This is a secondary sensitivity analysis and does not replace locked M0.",
  "- Exact locked M0 assay set retained: 926 assays.",
  paste0(
    "- Design rank: ", adjusted_rank, "/", ncol(adjusted_design),
    " (full rank)."
  ),
  paste0("- raw P<0.05: ", adjusted_result[raw_P < 0.05, .N]),
  paste0("- BH-FDR<0.05: ", adjusted_result[BH_FDR < 0.05, .N]),
  paste0("- BH-FDR<0.10: ", adjusted_result[BH_FDR < 0.10, .N]),
  paste0(
    "- Strongest assay: ", adjusted_strongest$Assay,
    " (log2FC=", fmt(adjusted_strongest$log2FC),
    ", 95% CI [", fmt(adjusted_strongest$CI95_lower),
    ", ", fmt(adjusted_strongest$CI95_upper), "]",
    ", P=", fmt(adjusted_strongest$raw_P),
    ", FDR=", fmt(adjusted_strongest$BH_FDR), ")."
  ),
  paste0("- M0/adjusted effect Pearson correlation: ", fmt(effect_pearson)),
  paste0("- M0/adjusted effect Spearman correlation: ", fmt(effect_spearman)),
  paste0(
    "- Same effect direction: ", same_direction_n,
    "/", nrow(adjusted_comparison), "."
  ),
  "",
  "### Eight prespecified markers",
  "",
  marker_lines,
  "",
  "## Analysis 2: SAA-positive vs SAA-negative within LRRK2_PD",
  "",
  "- SAA-positive: 60; SAA-negative: 33.",
  paste0("- Eligible assays tested: ", nrow(within_result), "."),
  paste0(
    "- Design rank: ", within_rank, "/", ncol(within_design),
    " (full rank)."
  ),
  paste0("- raw P<0.05: ", within_result[raw_P < 0.05, .N]),
  paste0("- BH-FDR<0.05: ", within_result[BH_FDR < 0.05, .N]),
  paste0("- BH-FDR<0.10: ", within_result[BH_FDR < 0.10, .N]),
  paste0(
    "- Strongest assay: ", within_strongest$Assay,
    " (log2FC=", fmt(within_strongest$log2FC),
    ", 95% CI [", fmt(within_strongest$CI95_lower),
    ", ", fmt(within_strongest$CI95_upper), "]",
    ", P=", fmt(within_strongest$raw_P),
    ", FDR=", fmt(within_strongest$BH_FDR), ")."
  ),
  "",
  "## Interpretation boundary",
  "",
  paste0(
    "The first model is a sensitivity analysis because SAA may represent part ",
    "of disease biology rather than a classical confounder. The second model ",
    "tests baseline cross-sectional proteomic heterogeneity within LRRK2_PD."
  ),
  paste0(
    "No causal inference, SAA conversion, longitudinal, pathway, ROC, ",
    "signature, subgroup, figure, or additional sensitivity analysis was performed."
  )
)

# ------------------------------------------------------------
# 9. Write outputs only after all analyses and validations pass
# ------------------------------------------------------------

atomic_fwrite(adjusted_result, adjusted_all_file)
atomic_fwrite(adjusted_result[BH_FDR < 0.05], adjusted_fdr_file)
atomic_fwrite(adjusted_comparison, adjusted_comparison_file)
atomic_fwrite(adjusted_markers, adjusted_markers_file)
atomic_fwrite(within_result, within_all_file)
atomic_fwrite(within_result[BH_FDR < 0.05], within_fdr_file)
atomic_fwrite(
  within_detectability[order(-eligible, OlinkID)],
  within_detectability_file
)
atomic_fwrite(cohort_audit, cohort_audit_file)
atomic_write_lines(summary_lines, summary_file)

cat("Project 314 final LRRK2 SAA analyses complete.\n")
cat(normalizePath(summary_file, mustWork = FALSE), "\n")
