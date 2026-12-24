#!/usr/bin/env Rscript

# PPMI Project 314
# Baseline CSF: Sporadic-PD vs Healthy Control
# Uses the locked CURATED_GENETIC_20260920 analysis-ready files.
# Positive log2FC means higher NPX in Sporadic-PD.

suppressPackageStartupMessages({
  library(arrow)
  library(data.table)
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
assays_file <- file.path(
  downloads_dir,
  "PROJECT314_CSF_BASELINE_ASSAYS.csv"
)

output_base <- file.path(
  downloads_dir,
  "PROJECT314_CSF_SPORADIC_PD_VS_HEALTHY_CONTROL_20261017_v5"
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

output_dir <- next_available_dir(output_base)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

stopifnot(
  file.exists(participants_file),
  file.exists(values_file),
  file.exists(assays_file)
)

expected_counts <- c(Healthy_Control = 117L, Sporadic_PD = 458L)
groups_keep <- names(expected_counts)

participants <- fread(participants_file)
participants[, PATNO := as.character(PATNO)]

required_participant_columns <- c(
  "PATNO", "FINAL_GROUP", "PRIMARY_ELIGIBLE", "ANALYSIS_AGE", "SEX"
)
missing_columns <- setdiff(required_participant_columns, names(participants))
if (length(missing_columns)) {
  stop("Missing participant column(s): ", paste(missing_columns, collapse = ", "))
}

participants <- participants[
  FINAL_GROUP %chin% groups_keep & PRIMARY_ELIGIBLE == TRUE,
  .(
    PATNO,
    GROUP = FINAL_GROUP,
    AGE = as.numeric(ANALYSIS_AGE),
    SEX = as.character(SEX)
  )
]

if (participants[, anyDuplicated(PATNO)] > 0L) {
  stop("Duplicated PATNO in the locked participant table.")
}
if (participants[, anyNA(AGE)] || participants[, anyNA(SEX)] ||
    participants[, any(!nzchar(SEX))]) {
  stop("Baseline age or sex is missing in the analysis cohort.")
}

observed_counts <- participants[, .N, by = GROUP]
observed_named <- setNames(observed_counts$N, observed_counts$GROUP)
observed_named <- observed_named[groups_keep]
if (!identical(as.integer(observed_named), as.integer(expected_counts))) {
  stop(
    "Locked cohort counts were not reproduced. Observed: ",
    paste(names(observed_named), observed_named, sep = "=", collapse = ", "),
    "; expected: ",
    paste(names(expected_counts), expected_counts, sep = "=", collapse = ", ")
  )
}

assays <- fread(assays_file, select = c("OlinkID", "Assay"))
assays[, OlinkID := trimws(as.character(OlinkID))]
assays[, Assay := trimws(as.character(Assay))]
if (assays[, anyDuplicated(OlinkID)] > 0L) {
  stop("Duplicated OlinkID in the locked assay table.")
}

values <- as.data.table(
  arrow::open_dataset(values_file) |>
    dplyr::filter(PATNO %in% participants$PATNO) |>
    dplyr::select(PATNO, OlinkID, NPX_PRIMARY, ABOVE_LOD_PRIMARY) |>
    dplyr::collect()
)

values[, PATNO := as.character(PATNO)]
values[, OlinkID := trimws(as.character(OlinkID))]
values[, NPX_PRIMARY := as.numeric(NPX_PRIMARY)]
values[, ABOVE_LOD_PRIMARY := as.logical(ABOVE_LOD_PRIMARY)]

if (values[, anyDuplicated(paste(PATNO, OlinkID, sep = "\r"))] > 0L) {
  stop("Duplicated PATNO x OlinkID rows in the locked values file.")
}

values <- merge(
  values,
  participants[, .(PATNO, GROUP)],
  by = "PATNO",
  all.x = TRUE,
  sort = FALSE
)

# Contrast-specific eligibility:
#   1) at least 80% non-missing NPX in each group;
#   2) at least 50% above LOD in at least one group.
eligibility_by_group <- values[, .(
  N_GROUP = .N,
  N_NONMISSING = sum(!is.na(NPX_PRIMARY)),
  PROP_NONMISSING = mean(!is.na(NPX_PRIMARY)),
  N_ABOVE_LOD = sum(!is.na(NPX_PRIMARY) & ABOVE_LOD_PRIMARY %in% TRUE),
  PROP_ABOVE_LOD = mean(!is.na(NPX_PRIMARY) & ABOVE_LOD_PRIMARY %in% TRUE)
), by = .(OlinkID, GROUP)]

eligibility <- dcast(
  eligibility_by_group,
  OlinkID ~ GROUP,
  value.var = c(
    "N_GROUP", "N_NONMISSING", "PROP_NONMISSING",
    "N_ABOVE_LOD", "PROP_ABOVE_LOD"
  )
)

required_eligibility_columns <- c(
  "PROP_NONMISSING_Healthy_Control",
  "PROP_NONMISSING_Sporadic_PD",
  "PROP_ABOVE_LOD_Healthy_Control",
  "PROP_ABOVE_LOD_Sporadic_PD"
)
missing_eligibility_columns <- setdiff(
  required_eligibility_columns,
  names(eligibility)
)
if (length(missing_eligibility_columns)) {
  stop(
    "Could not construct eligibility column(s): ",
    paste(missing_eligibility_columns, collapse = ", ")
  )
}

eligibility[, ELIGIBLE :=
  PROP_NONMISSING_Healthy_Control >= 0.80 &
  PROP_NONMISSING_Sporadic_PD >= 0.80 &
  (
    PROP_ABOVE_LOD_Healthy_Control >= 0.50 |
    PROP_ABOVE_LOD_Sporadic_PD >= 0.50
  )
]

eligible_olinkids <- eligibility[ELIGIBLE == TRUE, OlinkID]
if (!length(eligible_olinkids)) stop("No assay passed contrast-specific eligibility.")

participant_order <- participants$PATNO
protein_order <- sort(eligible_olinkids)

npx <- matrix(
  NA_real_,
  nrow = length(protein_order),
  ncol = length(participant_order),
  dimnames = list(protein_order, participant_order)
)

z <- values[OlinkID %chin% protein_order]
idx <- cbind(match(z$OlinkID, protein_order), match(z$PATNO, participant_order))
npx[idx] <- z$NPX_PRIMARY

model_data <- copy(participants)
model_data <- model_data[match(participant_order, PATNO)]
if (!identical(model_data$PATNO, participant_order)) {
  stop("Participant order could not be aligned with the NPX matrix.")
}
model_data[, GROUP := factor(GROUP, levels = c("Healthy_Control", "Sporadic_PD"))]
model_data[, SEX := factor(SEX)]
model_data[, AGE_Z := as.numeric(scale(AGE))]

design <- model.matrix(~ 0 + GROUP + AGE_Z + SEX, data = model_data)
colnames(design) <- make.names(colnames(design))

if (qr(design)$rank != ncol(design)) {
  stop("The age- and sex-adjusted design matrix is not full-rank.")
}

contrast_name <- "Sporadic_PD_vs_Healthy_Control"
contrast_matrix <- makeContrasts(
  Sporadic_PD_vs_Healthy_Control =
    GROUPSporadic_PD - GROUPHealthy_Control,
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
  AveExpr,
  moderated_t = t,
  raw_P = P.Value
)]
results[, BH_FDR := p.adjust(raw_P, method = "BH")]
results <- merge(results, assays, by = "OlinkID", all.x = TRUE, sort = FALSE)
results <- merge(results, eligibility, by = "OlinkID", all.x = TRUE, sort = FALSE)
results[, Direction := fifelse(
  log2FC > 0,
  "Higher_in_Sporadic_PD",
  fifelse(log2FC < 0, "Lower_in_Sporadic_PD", "No_difference")
)]
setcolorder(results, c(
  "Assay", "OlinkID", "log2FC", "CI_low", "CI_high",
  "raw_P", "BH_FDR", "Direction", "moderated_t", "AveExpr",
  setdiff(names(results), c(
    "Assay", "OlinkID", "log2FC", "CI_low", "CI_high",
    "raw_P", "BH_FDR", "Direction", "moderated_t", "AveExpr"
  ))
))
setorder(results, BH_FDR, raw_P)

ddc <- results[OlinkID == "OID44598"]
if (nrow(ddc) != 1L || !identical(ddc$Assay, "DDC")) {
  stop("DDC/OID44598 was not uniquely identified among eligible assays.")
}

all_results_file <- file.path(
  output_dir,
  "PROJECT314_CSF_SPORADIC_PD_VS_HEALTHY_CONTROL_ALL_RESULTS.csv"
)
ddc_file <- file.path(
  output_dir,
  "PROJECT314_CSF_SPORADIC_PD_VS_HEALTHY_CONTROL_DDC.csv"
)
eligibility_file <- file.path(
  output_dir,
  "PROJECT314_CSF_SPORADIC_PD_VS_HEALTHY_CONTROL_ELIGIBILITY.csv"
)
summary_file <- file.path(
  output_dir,
  "PROJECT314_CSF_SPORADIC_PD_VS_HEALTHY_CONTROL_SUMMARY.md"
)

fwrite(results, all_results_file)
fwrite(ddc, ddc_file)
fwrite(eligibility, eligibility_file)

n_raw <- results[raw_P < 0.05, .N]
n_fdr <- results[BH_FDR < 0.05, .N]
n_up <- results[BH_FDR < 0.05 & log2FC > 0, .N]
n_down <- results[BH_FDR < 0.05 & log2FC < 0, .N]

summary_lines <- c(
  "# Project 314 baseline CSF: Sporadic-PD vs Healthy Control",
  "",
  "Positive log2FC indicates higher NPX in Sporadic-PD.",
  "",
  sprintf("- Healthy Control: %d", expected_counts[["Healthy_Control"]]),
  sprintf("- Sporadic-PD: %d", expected_counts[["Sporadic_PD"]]),
  sprintf("- Eligible assays tested: %d", nrow(results)),
  sprintf("- Raw P < 0.05: %d", n_raw),
  sprintf("- BH-FDR < 0.05: %d (%d higher; %d lower in Sporadic-PD)",
          n_fdr, n_up, n_down),
  "",
  "## DDC (OID44598)",
  "",
  sprintf("- log2FC: %.6f", ddc$log2FC),
  sprintf("- 95%% CI: %.6f to %.6f", ddc$CI_low, ddc$CI_high),
  sprintf("- Raw P: %.6g", ddc$raw_P),
  sprintf("- BH-FDR: %.6g", ddc$BH_FDR),
  sprintf("- Direction: %s", ddc$Direction),
  "",
  "Model: NPX_PRIMARY ~ group + baseline age + sex; limma with robust empirical Bayes moderation.",
  "Assay eligibility and BH-FDR correction were applied separately within this contrast."
)
writeLines(summary_lines, summary_file, useBytes = TRUE)

cat("Project 314 CSF Sporadic-PD vs Healthy Control analysis complete.\n")
cat(normalizePath(output_dir), "\n")
cat(normalizePath(ddc_file), "\n")
