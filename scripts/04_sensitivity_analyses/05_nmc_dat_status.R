#!/usr/bin/env Rscript

# PPMI Project 314
# Targeted baseline CSF comparison within non-manifesting LRRK2 carriers:
# DaT-deficit vs DaT-normal for 11 prioritized proteins.
#
# Positive log2FC means higher NPX in DaT-deficit participants.
# The locked baseline Stage_D classification is used as supplied; it is not
# recalculated or redefined in this script.

suppressPackageStartupMessages({
  library(arrow)
  library(data.table)
  library(dplyr)
  library(readxl)
  library(limma)
})

downloads_dir <- "work"

participants_file <- file.path(
  downloads_dir,
  "PROJECT314_CSF_BASELINE_PARTICIPANTS_CURATED_GENETIC_20260920.csv"
)
values_file <- file.path(
  downloads_dir,
  "PROJECT314_CSF_BASELINE_VALUES.parquet"
)
curated_file <- file.path(
  downloads_dir,
  "PPMI_Curated_Data_Cut_Public_20260511.xlsx"
)
curated_sheet <- "20260511"

output_base <- file.path(
  downloads_dir,
  "PROJECT314_NMC_LRRK2_DAT_STATUS_11PROTEIN_20261017"
)

next_available_dir <- function(path) {
  if (!dir.exists(path)) return(path)
  i <- 2L
  repeat {
    candidate <- paste0(path, "_v", i)
    if (!dir.exists(candidate)) return(candidate)
    i <- i + 1L
  }
}

patno <- function(x) sub("\\.0+$", "", trimws(as.character(x)))
num <- function(x) suppressWarnings(as.numeric(x))
as_flag <- function(x) {
  toupper(trimws(as.character(x))) %in% c("TRUE", "T", "1", "YES", "Y")
}

input_files <- c(participants_file, values_file, curated_file)
if (!all(file.exists(input_files))) {
  stop(
    "Missing required input(s):\n",
    paste(input_files[!file.exists(input_files)], collapse = "\n")
  )
}

markers <- data.table(
  Protein = c(
    "ITGB2", "TLR3", "GPNMB", "GPX1", "TMEM106A", "PRL",
    "CHIT1", "OLR1", "DDC", "IFI30", "MMP12"
  ),
  OlinkID = c(
    "OID45166", "OID44327", "OID44692", "OID44693", "OID44329",
    "OID44871", "OID45071", "OID44826", "OID44598", "OID43832",
    "OID43980"
  ),
  Display_order = seq_len(11L)
)
stopifnot(nrow(markers) == 11L, !anyDuplicated(markers$OlinkID))

# -----------------------------------------------------------------------------
# 1. Locked non-manifesting LRRK2 carrier cohort
# -----------------------------------------------------------------------------

participants <- fread(participants_file, na.strings = c("", "NA"))
participants[, PATNO := patno(PATNO)]

required_participant_columns <- c(
  "PATNO", "FINAL_GROUP", "PRIMARY_SAMPLE_ELIGIBLE", "ANALYSIS_AGE", "SEX"
)
missing_participant_columns <- setdiff(
  required_participant_columns,
  names(participants)
)
if (length(missing_participant_columns)) {
  stop(
    "Missing participant column(s): ",
    paste(missing_participant_columns, collapse = ", ")
  )
}

cohort <- participants[
  FINAL_GROUP == "LRRK2_Prodromal" & as_flag(PRIMARY_SAMPLE_ELIGIBLE),
  .(
    PATNO,
    BASELINE_AGE = num(ANALYSIS_AGE),
    SEX = trimws(as.character(SEX))
  )
]

if (nrow(cohort) != 121L || uniqueN(cohort$PATNO) != 121L) {
  stop(
    "Locked non-manifesting LRRK2 carrier count must be 121; observed ",
    uniqueN(cohort$PATNO), "."
  )
}
if (anyNA(cohort$PATNO) || anyDuplicated(cohort$PATNO)) {
  stop("PATNO is missing or duplicated in the locked NMC-LRRK2 cohort.")
}
if (anyNA(cohort$BASELINE_AGE) || anyNA(cohort$SEX) ||
    any(!nzchar(cohort$SEX))) {
  stop("Baseline age or sex is missing in the locked NMC-LRRK2 cohort.")
}

# -----------------------------------------------------------------------------
# 2. Locked baseline DaT status
# -----------------------------------------------------------------------------

curated_needed <- c(
  "PATNO", "EVENT_ID", "Stage_D", "MIA_LOWPUT_EXPECTED",
  "MIA_PUTAMEN_BILAT", "age_datscan", "age_LP"
)
curated_header <- names(read_excel(
  curated_file,
  sheet = curated_sheet,
  n_max = 0
))
missing_curated_columns <- setdiff(curated_needed, curated_header)
if (length(missing_curated_columns)) {
  stop(
    "Missing curated column(s): ",
    paste(missing_curated_columns, collapse = ", ")
  )
}

curated <- as.data.table(read_excel(
  curated_file,
  sheet = curated_sheet,
  na = c("", "NA")
))[, ..curated_needed]

curated[, `:=`(
  PATNO = patno(PATNO),
  EVENT_ID = trimws(as.character(EVENT_ID)),
  Stage_D = trimws(as.character(Stage_D)),
  MIA_LOWPUT_EXPECTED = num(MIA_LOWPUT_EXPECTED),
  MIA_PUTAMEN_BILAT = num(MIA_PUTAMEN_BILAT),
  age_datscan = num(age_datscan),
  age_LP = num(age_LP)
)]

dat_baseline <- curated[
  PATNO %chin% cohort$PATNO & EVENT_ID == "BL",
  .(
    PATNO,
    Stage_D,
    MIA_LOWPUT_EXPECTED,
    MIA_PUTAMEN_BILAT,
    age_datscan,
    age_LP
  )
]

if (nrow(dat_baseline) != 121L || anyDuplicated(dat_baseline$PATNO)) {
  stop("The curated BL table must contain one row for each of the 121 carriers.")
}

dat_baseline[, DAT_STATUS := fcase(
  Stage_D == "0", "DaT_normal",
  Stage_D == "1", "DaT_deficit",
  default = NA_character_
)]

dat_counts <- dat_baseline[, .N, by = DAT_STATUS]
n_normal <- dat_counts[DAT_STATUS == "DaT_normal", N]
n_deficit <- dat_counts[DAT_STATUS == "DaT_deficit", N]
n_missing <- dat_baseline[is.na(DAT_STATUS), .N]

if (!identical(n_normal, 93L) || !identical(n_deficit, 27L) ||
    !identical(n_missing, 1L)) {
  stop(
    "Locked baseline DaT-status counts were not reproduced. Observed: ",
    "DaT-normal=", n_normal, ", DaT-deficit=", n_deficit,
    ", missing=", n_missing, "; expected 93, 27, and 1."
  )
}

analysis_cohort <- merge(
  cohort,
  dat_baseline,
  by = "PATNO",
  all.x = TRUE,
  sort = FALSE
)[!is.na(DAT_STATUS)]

analysis_cohort[, DAT_STATUS := factor(
  DAT_STATUS,
  levels = c("DaT_normal", "DaT_deficit")
)]
analysis_cohort[, SEX := factor(SEX)]
analysis_cohort[, AGE_Z := as.numeric(scale(BASELINE_AGE))]

if (nrow(analysis_cohort) != 120L || anyDuplicated(analysis_cohort$PATNO)) {
  stop("The final DaT-status analysis cohort must contain 120 unique participants.")
}

# -----------------------------------------------------------------------------
# 3. Locked baseline CSF values for the 11 proteins
# -----------------------------------------------------------------------------

protein_values <- open_dataset(values_file, format = "parquet") |>
  dplyr::filter(
    .data$PATNO %in% analysis_cohort$PATNO,
    .data$OlinkID %in% markers$OlinkID
  ) |>
  dplyr::select(PATNO, OlinkID, NPX_PRIMARY) |>
  dplyr::collect() |>
  as.data.table()

protein_values[, `:=`(
  PATNO = patno(PATNO),
  OlinkID = trimws(as.character(OlinkID)),
  NPX_PRIMARY = num(NPX_PRIMARY)
)]

if (protein_values[, anyDuplicated(paste(PATNO, OlinkID, sep = "\r"))] > 0L) {
  stop("Duplicated PATNO x OlinkID rows in the locked baseline CSF values.")
}
if (!setequal(unique(protein_values$OlinkID), markers$OlinkID)) {
  stop("Not all 11 prespecified OlinkIDs were found in the locked CSF values.")
}

participant_order <- analysis_cohort$PATNO
protein_order <- markers$OlinkID

npx <- matrix(
  NA_real_,
  nrow = length(protein_order),
  ncol = length(participant_order),
  dimnames = list(protein_order, participant_order)
)

idx <- cbind(
  match(protein_values$OlinkID, protein_order),
  match(protein_values$PATNO, participant_order)
)
npx[idx] <- protein_values$NPX_PRIMARY

model_data <- analysis_cohort[match(participant_order, PATNO)]
if (!identical(model_data$PATNO, participant_order)) {
  stop("Participant order could not be aligned with the NPX matrix.")
}

# -----------------------------------------------------------------------------
# 4. Age- and sex-adjusted targeted limma models
# -----------------------------------------------------------------------------

design <- model.matrix(~ 0 + DAT_STATUS + AGE_Z + SEX, data = model_data)
colnames(design) <- make.names(colnames(design))

if (qr(design)$rank != ncol(design)) {
  stop("The age- and sex-adjusted design matrix is not full-rank.")
}

contrast_name <- "DaT_deficit_vs_DaT_normal"
contrast_matrix <- makeContrasts(
  DaT_deficit_vs_DaT_normal =
    DAT_STATUSDaT_deficit - DAT_STATUSDaT_normal,
  levels = design
)

fit <- lmFit(npx, design)
fit <- contrasts.fit(fit, contrast_matrix)
fit <- eBayes(fit, robust = TRUE)

tt <- as.data.table(
  topTable(
    fit,
    coef = contrast_name,
    number = Inf,
    sort.by = "none",
    confint = TRUE
  ),
  keep.rownames = "OlinkID"
)

results <- tt[, .(
  OlinkID,
  log2FC = logFC,
  CI_low = CI.L,
  CI_high = CI.R,
  moderated_t = t,
  raw_P = P.Value
)]
results[, BH_FDR := p.adjust(raw_P, method = "BH")]
results <- merge(results, markers, by = "OlinkID", all.x = TRUE, sort = FALSE)
results[, Direction := fifelse(
  log2FC > 0,
  "Higher_in_DaT_deficit",
  fifelse(log2FC < 0, "Lower_in_DaT_deficit", "No_difference")
)]

availability <- rbindlist(lapply(seq_len(nrow(markers)), function(i) {
  oid <- markers$OlinkID[i]
  x <- npx[oid, ]
  data.table(
    Protein = markers$Protein[i],
    OlinkID = oid,
    N_total_with_NPX = sum(is.finite(x)),
    N_DaT_normal_with_NPX = sum(
      is.finite(x) & model_data$DAT_STATUS == "DaT_normal"
    ),
    N_DaT_deficit_with_NPX = sum(
      is.finite(x) & model_data$DAT_STATUS == "DaT_deficit"
    ),
    N_missing_NPX = sum(!is.finite(x))
  )
}))

results <- merge(
  results,
  availability,
  by = c("Protein", "OlinkID"),
  all.x = TRUE,
  sort = FALSE
)
setorder(results, Display_order)
results[, Display_order := NULL]

if (any(results$N_DaT_deficit_with_NPX < 15L)) {
  stop("At least one protein has fewer than 15 DaT-deficit participants with NPX.")
}

# -----------------------------------------------------------------------------
# 5. Compact outputs
# -----------------------------------------------------------------------------

output_dir <- next_available_dir(output_base)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

results_file <- file.path(
  output_dir,
  "PROJECT314_NMC_LRRK2_DAT_STATUS_11PROTEIN_RESULTS.csv"
)
audit_file <- file.path(
  output_dir,
  "PROJECT314_NMC_LRRK2_DAT_STATUS_AUDIT.csv"
)
summary_file <- file.path(
  output_dir,
  "PROJECT314_NMC_LRRK2_DAT_STATUS_11PROTEIN_SUMMARY.md"
)

fwrite(results, results_file)

scan_interval <- analysis_cohort[
  is.finite(age_datscan) & is.finite(age_LP),
  (age_datscan - age_LP) * 365.25
]

audit <- data.table(
  Item = c(
    "Locked NMC-LRRK2 cohort",
    "DaT-normal with baseline status",
    "DaT-deficit with baseline status",
    "Missing baseline DaT status",
    "Participants analyzed",
    "Median DaTscan minus CSF interval, days",
    "Minimum DaTscan minus CSF interval, days",
    "Maximum DaTscan minus CSF interval, days",
    "Proteins tested",
    "FDR family"
  ),
  Value = c(
    "121",
    "93",
    "27",
    "1",
    "120",
    ifelse(length(scan_interval), sprintf("%.1f", median(scan_interval)), "NA"),
    ifelse(length(scan_interval), sprintf("%.1f", min(scan_interval)), "NA"),
    ifelse(length(scan_interval), sprintf("%.1f", max(scan_interval)), "NA"),
    "11 prioritized CSF proteins",
    "BH correction across the 11 protein tests"
  )
)
fwrite(audit, audit_file)

n_fdr <- results[BH_FDR < 0.05, .N]
n_nominal <- results[raw_P < 0.05, .N]

result_lines <- vapply(seq_len(nrow(results)), function(i) {
  r <- results[i]
  sprintf(
    "- %s: log2FC=%.3f; 95%% CI %.3f to %.3f; P=%.3g; BH-FDR=%.3g; n=%d (%d normal, %d deficit)",
    r$Protein,
    r$log2FC,
    r$CI_low,
    r$CI_high,
    r$raw_P,
    r$BH_FDR,
    r$N_total_with_NPX,
    r$N_DaT_normal_with_NPX,
    r$N_DaT_deficit_with_NPX
  )
}, character(1L))

summary_lines <- c(
  "# NMC-LRRK2 baseline CSF proteins by DaT status",
  "",
  "Positive log2FC indicates higher NPX in DaT-deficit carriers.",
  "",
  "## Cohort",
  "",
  "- Locked NMC-LRRK2 cohort: 121",
  "- DaT-normal: 93",
  "- DaT-deficit: 27",
  "- Missing baseline DaT status: 1",
  "",
  "## Model",
  "",
  "NPX_PRIMARY ~ baseline DaT status + baseline age + sex",
  "",
  "The 11 prespecified proteins were tested with limma and robust empirical Bayes moderation. BH-FDR was calculated across the 11 protein tests. No imputation was used.",
  "",
  "## Findings",
  "",
  sprintf("- Nominal P<0.05: %d of 11 proteins", n_nominal),
  sprintf("- BH-FDR<0.05: %d of 11 proteins", n_fdr),
  "",
  result_lines,
  "",
  "These are cross-sectional associations with baseline DaT status and must not be interpreted as prediction of phenoconversion."
)
writeLines(summary_lines, summary_file, useBytes = TRUE)

cat("Project 314 NMC-LRRK2 DaT-status analysis complete.\n")
cat(normalizePath(output_dir), "\n")
cat(normalizePath(results_file), "\n")
