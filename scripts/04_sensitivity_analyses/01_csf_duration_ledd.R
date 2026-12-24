#!/usr/bin/env Rscript
# ============================================================
# PPMI Project 314 CSF
# Sequential clinical-adjustment robustness analysis
# Locked comparison: LRRK2_PD vs Sporadic_PD
#
# M0 is read from the locked result and is NOT refitted.
# M1: NPX_PRIMARY ~ GROUP + ANALYSIS_AGE + SEX + duration_yrs
# M2: NPX_PRIMARY ~ GROUP + ANALYSIS_AGE + SEX + duration_yrs + LEDD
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
  input_dir,
  "PROJECT314_CSF_BASELINE_PARTICIPANTS.csv"
)

assays_file <- file.path(
  input_dir,
  "PROJECT314_CSF_BASELINE_ASSAYS.csv"
)

values_file <- file.path(
  input_dir,
  "PROJECT314_CSF_BASELINE_VALUES.parquet"
)

curated_file <- file.path(
  input_dir,
  "PPMI_Curated_Data_Cut_Public_20260511.xlsx"
)
curated_sheet <- "20260511"

# Locked M0 result. This file is read, validated and compared; M0 is not rerun.
m0_file <- file.path(
  input_dir,
  "PROJECT314_LRRK2_PD_vs_Sporadic_PD_CURATED_GENETIC_20260920_ALL_RESULTS.csv"
)

output_dir <- file.path(
  input_dir,
  "PROJECT314_FINAL_LRRK2_CLINICAL_ADJUSTMENT_20260921"
)

m1_file <- file.path(
  output_dir,
  "PROJECT314_LRRK2_PD_vs_SPORADIC_PD_M1_DURATION_ALL_RESULTS.csv"
)

m2_file <- file.path(
  output_dir,
  "PROJECT314_LRRK2_PD_vs_SPORADIC_PD_M2_DURATION_LEDD_ALL_RESULTS.csv"
)

comparison_file <- file.path(
  output_dir,
  "PROJECT314_LRRK2_PD_vs_SPORADIC_PD_M0_M1_M2_COMPARISON.csv"
)

marker_file <- file.path(
  output_dir,
  "PROJECT314_LRRK2_PD_vs_SPORADIC_PD_M0_M1_M2_8_MARKERS.csv"
)

summary_file <- file.path(
  output_dir,
  "PROJECT314_LRRK2_PD_vs_SPORADIC_PD_CLINICAL_ADJUSTMENT_SUMMARY.md"
)

required_inputs <- c(
  participants_file,
  assays_file,
  values_file,
  curated_file,
  m0_file
)

if (!all(file.exists(required_inputs))) {
  stop(
    "Missing input file(s):\n",
    paste(required_inputs[!file.exists(required_inputs)], collapse = "\n")
  )
}

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

output_files <- c(
  m1_file,
  m2_file,
  comparison_file,
  marker_file,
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

fmt <- function(x, digits = 4L) {
  ifelse(
    is.na(x),
    "NA",
    formatC(x, format = "g", digits = digits)
  )
}

direction_label <- function(x) {
  data.table::fifelse(
    is.na(x),
    NA_character_,
    data.table::fifelse(
      x > 0,
      "Higher in LRRK2_PD",
      data.table::fifelse(
        x < 0,
        "Lower in LRRK2_PD",
        "No difference"
      )
    )
  )
}

model_to_result <- function(
  expression_matrix,
  design,
  group_coef,
  model_name,
  formula_text,
  annotation,
  n_lrrk2,
  n_sporadic
) {
  fit <- limma::lmFit(expression_matrix, design)
  fit <- limma::eBayes(fit, robust = TRUE)

  result <- data.table::as.data.table(
    limma::topTable(
      fit,
      coef = group_coef,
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
    stop(
      "Expected limma columns are missing for ", model_name, ": ",
      paste(
        setdiff(required_limma_columns, names(result)),
        collapse = ", "
      )
    )
  }

  data.table::setnames(
    result,
    c("logFC", "CI.L", "CI.R", "t", "P.Value"),
    c(
      "log2FC", "CI95_lower", "CI95_upper",
      "moderated_t", "raw_P"
    )
  )

  if ("adj.P.Val" %in% names(result)) {
    result[, adj.P.Val := NULL]
  }

  result[, BH_FDR := stats::p.adjust(raw_P, method = "BH")]
  result[, effect_direction := direction_label(log2FC)]
  result[, model := model_name]
  result[, model_formula := formula_text]
  result[, contrast := "LRRK2_PD_vs_Sporadic_PD"]
  result[, group_1 := "LRRK2_PD"]
  result[, group_0 := "Sporadic_PD"]
  result[, N_group_1 := as.integer(n_lrrk2)]
  result[, N_group_0 := as.integer(n_sporadic)]
  result[, effect_definition :=
    "Positive log2FC = higher NPX_PRIMARY in LRRK2_PD"]

  result <- merge(
    result,
    annotation,
    by = "OlinkID",
    all.x = TRUE,
    sort = FALSE
  )

  result[, abs_effect_order := abs(log2FC)]
  data.table::setorder(
    result,
    raw_P,
    BH_FDR,
    -abs_effect_order,
    OlinkID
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
    stop("BH-FDR validation failed for ", model_name, ".")
  }

  result[]
}

select_model_columns <- function(x, prefix) {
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

  data.table::setnames(
    y,
    setdiff(names(y), "OlinkID"),
    paste0(prefix, "_", setdiff(names(y), "OlinkID"))
  )
  y
}

# ------------------------------------------------------------
# 3. Locked cohort
# ------------------------------------------------------------

participants <- data.table::fread(
  participants_file,
  na.strings = c("", "NA")
)

required_participant_columns <- c(
  "PATNO", "FINAL_GROUP", "ANALYSIS_AGE", "SEX",
  "PRIMARY_SAMPLE_ELIGIBLE"
)

missing_participant_columns <- setdiff(
  required_participant_columns,
  names(participants)
)

if (length(missing_participant_columns) > 0L) {
  stop(
    "Missing participant column(s): ",
    paste(missing_participant_columns, collapse = ", ")
  )
}

participants[, PATNO := normalize_patno(PATNO)]
participants[, FINAL_GROUP := trimws(as.character(FINAL_GROUP))]
participants[, ANALYSIS_AGE := suppressWarnings(as.numeric(ANALYSIS_AGE))]
participants[, SEX := trimws(as.character(SEX))]
participants[, PRIMARY_ELIGIBLE := as_flag(PRIMARY_SAMPLE_ELIGIBLE)]

if (anyNA(participants$PATNO) || anyDuplicated(participants$PATNO)) {
  stop("PATNO is missing or duplicated in the participant table.")
}

cohort <- participants[
  PRIMARY_ELIGIBLE == TRUE &
    FINAL_GROUP %in% c("LRRK2_PD", "Sporadic_PD") &
    !is.na(ANALYSIS_AGE) &
    !is.na(SEX) &
    SEX != "",
  .(
    PATNO,
    FINAL_GROUP,
    ANALYSIS_AGE,
    SEX
  )
]

cohort[, locked_order := seq_len(.N)]

locked_counts <- cohort[, .(N = uniqueN(PATNO)), by = FINAL_GROUP]
n_lrrk2 <- locked_counts[FINAL_GROUP == "LRRK2_PD", N]
n_sporadic <- locked_counts[FINAL_GROUP == "Sporadic_PD", N]

if (length(n_lrrk2) != 1L || n_lrrk2 != 93L) {
  stop("Locked LRRK2_PD count must be 93; observed: ", n_lrrk2)
}

if (length(n_sporadic) != 1L || n_sporadic != 458L) {
  stop("Locked Sporadic_PD count must be 458; observed: ", n_sporadic)
}

if (nrow(cohort) != 551L || anyDuplicated(cohort$PATNO)) {
  stop("The locked cohort must contain 551 unique participants.")
}

# ------------------------------------------------------------
# 4. Baseline duration and LEDD from the curated clinical file
# ------------------------------------------------------------

# read_excel() has no col_select argument. Read the sheet, then select.
clinical_raw <- data.table::as.data.table(
  readxl::read_excel(
    curated_file,
    sheet = curated_sheet,
    na = c("", "NA")
  )
)

required_clinical_columns <- c(
  "PATNO", "EVENT_ID", "duration_yrs", "LEDD"
)

missing_clinical_columns <- setdiff(
  required_clinical_columns,
  names(clinical_raw)
)

if (length(missing_clinical_columns) > 0L) {
  stop(
    "Missing curated clinical column(s): ",
    paste(missing_clinical_columns, collapse = ", ")
  )
}

clinical_baseline <- clinical_raw[
  trimws(as.character(EVENT_ID)) == "BL",
  .(
    PATNO = normalize_patno(PATNO),
    duration_yrs = suppressWarnings(as.numeric(duration_yrs)),
    LEDD = suppressWarnings(as.numeric(LEDD))
  )
]

clinical_baseline <- clinical_baseline[PATNO %in% cohort$PATNO]

if (anyNA(clinical_baseline$PATNO)) {
  stop("A baseline clinical PATNO is missing after normalization.")
}

if (anyDuplicated(clinical_baseline$PATNO)) {
  duplicated_patno <- unique(
    clinical_baseline[duplicated(PATNO) | duplicated(PATNO, fromLast = TRUE), PATNO]
  )
  stop(
    "Duplicate baseline curated rows for PATNO(s): ",
    paste(duplicated_patno, collapse = ", ")
  )
}

missing_baseline_patno <- setdiff(cohort$PATNO, clinical_baseline$PATNO)
if (length(missing_baseline_patno) > 0L) {
  stop(
    "No curated BL row for PATNO(s): ",
    paste(missing_baseline_patno, collapse = ", ")
  )
}

cohort <- merge(
  cohort,
  clinical_baseline,
  by = "PATNO",
  all.x = TRUE,
  sort = FALSE
)
data.table::setorder(cohort, locked_order)

# No complete-case subset is created. Missing/non-finite values stop the run.
if (any(!is.finite(cohort$duration_yrs))) {
  stop("duration_yrs is missing or non-finite in the locked cohort.")
}

if (any(!is.finite(cohort$LEDD))) {
  stop("LEDD is missing or non-finite in the locked cohort.")
}

if (nrow(cohort) != 551L || anyDuplicated(cohort$PATNO)) {
  stop("The clinical join changed the locked participant set.")
}

duration_ledd_pearson <- stats::cor(
  cohort$duration_yrs,
  cohort$LEDD,
  method = "pearson"
)

ledd_distribution <- cohort[, .(
  N = .N,
  N_LEDD_zero = sum(LEDD == 0),
  percent_LEDD_zero = 100 * mean(LEDD == 0),
  median_LEDD = stats::median(LEDD),
  IQR_LEDD = stats::IQR(LEDD),
  minimum_LEDD = min(LEDD),
  maximum_LEDD = max(LEDD)
), by = FINAL_GROUP]

# ------------------------------------------------------------
# 5. Locked M0 result and locked eligible assay set
# ------------------------------------------------------------

m0 <- data.table::fread(m0_file, na.strings = c("", "NA"))

required_m0_columns <- c(
  "OlinkID", "log2FC", "CI95_lower", "CI95_upper",
  "moderated_t", "raw_P", "BH_FDR", "contrast",
  "group_1", "group_0", "N_group_1", "N_group_0"
)

missing_m0_columns <- setdiff(required_m0_columns, names(m0))
if (length(missing_m0_columns) > 0L) {
  stop(
    "Missing locked M0 result column(s): ",
    paste(missing_m0_columns, collapse = ", ")
  )
}

m0[, OlinkID := trimws(as.character(OlinkID))]

if (anyNA(m0$OlinkID) || anyDuplicated(m0$OlinkID)) {
  stop("OlinkID is missing or duplicated in the locked M0 result.")
}

if (
  nrow(m0) != 926L ||
  !all(m0$contrast == "LRRK2_PD_vs_Sporadic_PD") ||
  !all(m0$group_1 == "LRRK2_PD") ||
  !all(m0$group_0 == "Sporadic_PD") ||
  !all(m0$N_group_1 == 93L) ||
  !all(m0$N_group_0 == 458L)
) {
  stop("The selected M0 file is not the locked 93-vs-458, 926-assay result.")
}

if (!isTRUE(all.equal(
  m0$BH_FDR,
  stats::p.adjust(m0$raw_P, method = "BH"),
  tolerance = 1e-12
))) {
  stop("Locked M0 BH-FDR validation failed.")
}

if (!"rank" %in% names(m0)) {
  data.table::setorder(m0, raw_P, BH_FDR, OlinkID)
  m0[, rank := seq_len(.N)]
}

m0[, effect_direction := direction_label(log2FC)]
eligible_ids <- m0$OlinkID

# ------------------------------------------------------------
# 6. Assay annotation and NPX_PRIMARY matrix
# ------------------------------------------------------------

assays <- data.table::fread(assays_file, na.strings = c("", "NA"))

required_assay_columns <- c("OlinkID", "Assay", "UniProt", "Panel")
missing_assay_columns <- setdiff(required_assay_columns, names(assays))

if (length(missing_assay_columns) > 0L) {
  stop(
    "Missing assay annotation column(s): ",
    paste(missing_assay_columns, collapse = ", ")
  )
}

annotation <- unique(assays[, ..required_assay_columns])
annotation[, OlinkID := trimws(as.character(OlinkID))]

if (anyNA(annotation$OlinkID) || anyDuplicated(annotation$OlinkID)) {
  stop("OlinkID is missing or duplicated in the assay annotation table.")
}

if (length(setdiff(eligible_ids, annotation$OlinkID)) > 0L) {
  stop("An M0 assay lacks annotation.")
}

values_dataset <- arrow::open_dataset(values_file, format = "parquet")

required_value_columns <- c("PATNO", "OlinkID", "NPX_PRIMARY")
missing_value_columns <- setdiff(
  required_value_columns,
  names(values_dataset)
)

if (length(missing_value_columns) > 0L) {
  stop(
    "Missing values-Parquet column(s): ",
    paste(missing_value_columns, collapse = ", ")
  )
}

values_long <- values_dataset |>
  dplyr::filter(
    .data$PATNO %in% cohort$PATNO,
    .data$OlinkID %in% eligible_ids,
    !is.na(.data$NPX_PRIMARY)
  ) |>
  dplyr::select(
    .data$PATNO,
    .data$OlinkID,
    .data$NPX_PRIMARY
  ) |>
  dplyr::collect() |>
  data.table::as.data.table()

values_long[, PATNO := normalize_patno(PATNO)]
values_long[, OlinkID := trimws(as.character(OlinkID))]
values_long[, NPX_PRIMARY := suppressWarnings(as.numeric(NPX_PRIMARY))]

if (values_long[, anyDuplicated(paste(PATNO, OlinkID, sep = "||"))] > 0L) {
  stop("PATNO x OlinkID is not unique in the analysis-ready values file.")
}

if (any(!is.finite(values_long$NPX_PRIMARY))) {
  stop("A collected non-missing NPX_PRIMARY value is non-finite.")
}

npx_wide <- data.table::dcast(
  values_long,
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
data.table::setorder(model_data, locked_order)

if (nrow(model_data) != 551L || anyDuplicated(model_data$PATNO)) {
  stop("The NPX join changed the locked participant set.")
}

missing_matrix_assays <- setdiff(eligible_ids, names(model_data))
if (length(missing_matrix_assays) > 0L) {
  stop(
    "Locked eligible assay(s) absent from the NPX matrix: ",
    paste(missing_matrix_assays, collapse = ", ")
  )
}

expression_matrix <- t(as.matrix(model_data[, ..eligible_ids]))
storage.mode(expression_matrix) <- "double"
rownames(expression_matrix) <- eligible_ids
colnames(expression_matrix) <- model_data$PATNO

if (!identical(colnames(expression_matrix), model_data$PATNO)) {
  stop("Expression-matrix columns are not aligned to model_data.")
}

if (!identical(rownames(expression_matrix), eligible_ids)) {
  stop("Expression-matrix rows are not aligned to locked M0 assays.")
}

# ------------------------------------------------------------
# 7. M1 and M2 design matrices
# ------------------------------------------------------------

model_data[, GROUP := stats::relevel(
  factor(FINAL_GROUP),
  ref = "Sporadic_PD"
)]
model_data[, SEX_MODEL := droplevels(factor(SEX))]

if (nlevels(model_data$GROUP) != 2L) {
  stop("GROUP must contain exactly two levels.")
}

if (nlevels(model_data$SEX_MODEL) < 2L) {
  stop("SEX must contain at least two levels.")
}

design_m1 <- stats::model.matrix(
  ~ GROUP + ANALYSIS_AGE + SEX_MODEL + duration_yrs,
  data = model_data
)

design_m2 <- stats::model.matrix(
  ~ GROUP + ANALYSIS_AGE + SEX_MODEL + duration_yrs + LEDD,
  data = model_data
)

rank_m1 <- qr(design_m1)$rank
rank_m2 <- qr(design_m2)$rank

if (rank_m1 != ncol(design_m1)) {
  stop(
    "M1 design matrix is not full rank: rank ",
    rank_m1,
    " of ",
    ncol(design_m1),
    "."
  )
}

if (rank_m2 != ncol(design_m2)) {
  stop(
    "M2 design matrix is not full rank: rank ",
    rank_m2,
    " of ",
    ncol(design_m2),
    "."
  )
}

group_coef_m1 <- grep("^GROUP", colnames(design_m1), value = TRUE)
group_coef_m2 <- grep("^GROUP", colnames(design_m2), value = TRUE)

if (length(group_coef_m1) != 1L || length(group_coef_m2) != 1L) {
  stop("Could not identify exactly one GROUP coefficient.")
}

if (
  group_coef_m1 != "GROUPLRRK2_PD" ||
  group_coef_m2 != "GROUPLRRK2_PD"
) {
  stop("Unexpected GROUP coefficient; Sporadic_PD may not be the reference.")
}

# ------------------------------------------------------------
# 8. Fit M1 and M2 only
# ------------------------------------------------------------

m1 <- model_to_result(
  expression_matrix = expression_matrix,
  design = design_m1,
  group_coef = group_coef_m1,
  model_name = "M1_duration_adjusted",
  formula_text =
    "NPX_PRIMARY ~ GROUP + ANALYSIS_AGE + SEX + duration_yrs",
  annotation = annotation,
  n_lrrk2 = n_lrrk2,
  n_sporadic = n_sporadic
)

m2 <- model_to_result(
  expression_matrix = expression_matrix,
  design = design_m2,
  group_coef = group_coef_m2,
  model_name = "M2_duration_LEDD_adjusted",
  formula_text = paste0(
    "NPX_PRIMARY ~ GROUP + ANALYSIS_AGE + SEX + ",
    "duration_yrs + LEDD"
  ),
  annotation = annotation,
  n_lrrk2 = n_lrrk2,
  n_sporadic = n_sporadic
)

if (
  nrow(m1) != nrow(m0) ||
  nrow(m2) != nrow(m0) ||
  !setequal(m1$OlinkID, eligible_ids) ||
  !setequal(m2$OlinkID, eligible_ids)
) {
  stop("M1/M2 did not retain the exact locked M0 eligible assay set.")
}

# ------------------------------------------------------------
# 9. M0-M1-M2 aligned comparison
# ------------------------------------------------------------

m0_selected <- m0[, .(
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

m0_selected <- select_model_columns(m0_selected, "M0")
m1_selected <- select_model_columns(m1, "M1")
m2_selected <- select_model_columns(m2, "M2")

comparison <- Reduce(
  function(x, y) merge(x, y, by = "OlinkID", all = FALSE, sort = FALSE),
  list(m0_selected, m1_selected, m2_selected)
)

comparison <- merge(
  comparison,
  annotation,
  by = "OlinkID",
  all.x = TRUE,
  sort = FALSE
)

comparison[, `:=`(
  M1_minus_M0_log2FC = M1_log2FC - M0_log2FC,
  M2_minus_M0_log2FC = M2_log2FC - M0_log2FC,
  M1_minus_M0_CI95_lower = M1_CI95_lower - M0_CI95_lower,
  M1_minus_M0_CI95_upper = M1_CI95_upper - M0_CI95_upper,
  M2_minus_M0_CI95_lower = M2_CI95_lower - M0_CI95_lower,
  M2_minus_M0_CI95_upper = M2_CI95_upper - M0_CI95_upper,
  M1_minus_M0_raw_P = M1_raw_P - M0_raw_P,
  M2_minus_M0_raw_P = M2_raw_P - M0_raw_P,
  M1_minus_M0_BH_FDR = M1_BH_FDR - M0_BH_FDR,
  M2_minus_M0_BH_FDR = M2_BH_FDR - M0_BH_FDR,
  M1_same_direction_as_M0 = sign(M1_log2FC) == sign(M0_log2FC),
  M2_same_direction_as_M0 = sign(M2_log2FC) == sign(M0_log2FC),
  M1_FDR_lt_0_05 = M1_BH_FDR < 0.05,
  M2_FDR_lt_0_05 = M2_BH_FDR < 0.05
)]

data.table::setorder(comparison, M0_rank, OlinkID)

if (
  nrow(comparison) != 926L ||
  anyDuplicated(comparison$OlinkID)
) {
  stop("The aligned M0-M1-M2 comparison is incomplete or duplicated.")
}

focus_markers <- c(
  "ITGB2", "TLR3", "GPNMB", "GPX1",
  "TMEM106A", "OLR1", "PRL", "CHIT1"
)

comparison[, Assay_key := toupper(trimws(as.character(Assay)))]

marker_comparison <- comparison[
  Assay_key %in% focus_markers
]

missing_focus_markers <- setdiff(
  focus_markers,
  unique(marker_comparison$Assay_key)
)

if (length(missing_focus_markers) > 0L) {
  stop(
    "Focused marker(s) absent from the locked eligible assay set: ",
    paste(missing_focus_markers, collapse = ", ")
  )
}

marker_comparison[, marker_order := match(Assay_key, focus_markers)]
data.table::setorder(marker_comparison, marker_order, OlinkID)
marker_comparison[, marker_order := NULL]
marker_comparison[, Assay_key := NULL]
comparison[, Assay_key := NULL]

# ------------------------------------------------------------
# 10. Write exactly the five requested outputs
# ------------------------------------------------------------

atomic_fwrite(m1, m1_file)
atomic_fwrite(m2, m2_file)
atomic_fwrite(comparison, comparison_file)
atomic_fwrite(marker_comparison, marker_file)

m1_strongest <- m1[1L]
m2_strongest <- m2[1L]

marker_summary_lines <- unlist(lapply(
  seq_len(nrow(marker_comparison)),
  function(i) {
    z <- marker_comparison[i]
    paste0(
      "- ", z$Assay, " (", z$OlinkID, "): ",
      "M0 log2FC=", fmt(z$M0_log2FC),
      ", FDR=", fmt(z$M0_BH_FDR),
      "; M1 log2FC=", fmt(z$M1_log2FC),
      ", 95% CI [", fmt(z$M1_CI95_lower),
      ", ", fmt(z$M1_CI95_upper), "]",
      ", P=", fmt(z$M1_raw_P),
      ", FDR=", fmt(z$M1_BH_FDR),
      "; M2 log2FC=", fmt(z$M2_log2FC),
      ", 95% CI [", fmt(z$M2_CI95_lower),
      ", ", fmt(z$M2_CI95_upper), "]",
      ", P=", fmt(z$M2_raw_P),
      ", FDR=", fmt(z$M2_BH_FDR),
      "; direction retained in M1=", z$M1_same_direction_as_M0,
      ", M2=", z$M2_same_direction_as_M0
    )
  }
))

ledd_lrrk2 <- ledd_distribution[FINAL_GROUP == "LRRK2_PD"]
ledd_sporadic <- ledd_distribution[FINAL_GROUP == "Sporadic_PD"]

summary_lines <- c(
  "# Project 314 CSF — Sequential clinical adjustment",
  "",
  "## Locked analysis set",
  "",
  paste0("- LRRK2_PD: ", n_lrrk2),
  paste0("- Sporadic_PD: ", n_sporadic),
  paste0("- Locked eligible assays: ", nrow(m0)),
  paste0("- Missing duration_yrs: ", sum(is.na(cohort$duration_yrs))),
  paste0("- Missing LEDD: ", sum(is.na(cohort$LEDD))),
  paste0(
    "- Clinical source: ", basename(curated_file),
    ", sheet ", curated_sheet,
    ", EVENT_ID=BL, columns duration_yrs and LEDD"
  ),
  "- M0 was loaded from the locked primary result and was not refitted.",
  "",
  "## Design checks",
  "",
  paste0(
    "- M1 design rank: ", rank_m1,
    " of ", ncol(design_m1), " columns (full rank)"
  ),
  paste0(
    "- M2 design rank: ", rank_m2,
    " of ", ncol(design_m2), " columns (full rank)"
  ),
  paste0(
    "- Pearson correlation of duration_yrs and LEDD: ",
    fmt(duration_ledd_pearson, 6L)
  ),
  paste0(
    "- LRRK2_PD LEDD=0: ", ledd_lrrk2$N_LEDD_zero,
    "/", ledd_lrrk2$N,
    " (", fmt(ledd_lrrk2$percent_LEDD_zero, 4L), "%)"
  ),
  paste0(
    "- Sporadic_PD LEDD=0: ", ledd_sporadic$N_LEDD_zero,
    "/", ledd_sporadic$N,
    " (", fmt(ledd_sporadic$percent_LEDD_zero, 4L), "%)"
  ),
  "",
  "## Proteome-wide results",
  "",
  paste0(
    "- M1: raw P<0.05 = ", m1[raw_P < 0.05, .N],
    "; BH-FDR<0.05 = ", m1[BH_FDR < 0.05, .N],
    "; BH-FDR<0.10 = ", m1[BH_FDR < 0.10, .N],
    "; minimum FDR = ", fmt(min(m1$BH_FDR))
  ),
  paste0(
    "- M1 strongest assay: ", m1_strongest$Assay,
    " (log2FC=", fmt(m1_strongest$log2FC),
    ", 95% CI [", fmt(m1_strongest$CI95_lower),
    ", ", fmt(m1_strongest$CI95_upper), "]",
    ", P=", fmt(m1_strongest$raw_P),
    ", FDR=", fmt(m1_strongest$BH_FDR), ")"
  ),
  paste0(
    "- M2: raw P<0.05 = ", m2[raw_P < 0.05, .N],
    "; BH-FDR<0.05 = ", m2[BH_FDR < 0.05, .N],
    "; BH-FDR<0.10 = ", m2[BH_FDR < 0.10, .N],
    "; minimum FDR = ", fmt(min(m2$BH_FDR))
  ),
  paste0(
    "- M2 strongest assay: ", m2_strongest$Assay,
    " (log2FC=", fmt(m2_strongest$log2FC),
    ", 95% CI [", fmt(m2_strongest$CI95_lower),
    ", ", fmt(m2_strongest$CI95_upper), "]",
    ", P=", fmt(m2_strongest$raw_P),
    ", FDR=", fmt(m2_strongest$BH_FDR), ")"
  ),
  "",
  "## Eight-marker comparison",
  "",
  marker_summary_lines,
  "",
  "## Interpretation boundary",
  "",
  paste0(
    "M1 and M2 are secondary robustness analyses. LEDD is highly ",
    "zero-inflated and strongly imbalanced between the two groups; ",
    "therefore M2 does not replace the locked primary M0 model."
  ),
  paste0(
    "No SAA, GSEA, subgroup, ROC, longitudinal, additional sensitivity, ",
    "or figure analysis was performed."
  )
)

atomic_write_lines(summary_lines, summary_file)

cat("Project 314 LRRK2 sequential clinical adjustment complete.\n")
cat(normalizePath(summary_file, mustWork = FALSE), "\n")
