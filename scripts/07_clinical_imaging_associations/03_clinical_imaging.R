#!/usr/bin/env Rscript

# =============================================================================
# PPMI Project 314 — locked LRRK2-PD clinical analyses
#
# Three prespecified analysis families:
#   1) Age- and sex-adjusted partial Spearman correlations at baseline
#   2) Adjusted baseline linear regressions
#   3) Longitudinal clinical-progression mixed-effects models
#
# Eleven baseline CSF proteins x four outcomes:
#   MDS-UPDRS Part III OFF, MoCA, SCOPA-AUT, and
#   MIAKAT bilateral putamen SBR.
#
# DaTscan baseline analysis uses only EVENT_ID == "BL".
# DaTscan progression uses every valid scan and actual elapsed time from
# baseline lumbar puncture: age_datscan - baseline age_LP.
#
# This script does not rebuild cohorts or protein QC and performs no imputation.
# =============================================================================

suppressPackageStartupMessages({
  library(arrow)
  library(data.table)
  library(dplyr)
  library(readxl)
  library(lme4)
  library(lmerTest)
})

# -----------------------------------------------------------------------------
# 1. Locked inputs and compact outputs
# -----------------------------------------------------------------------------

downloads <- "work"

participants_file <- file.path(
  downloads,
  "PROJECT314_CSF_BASELINE_PARTICIPANTS_CURATED_GENETIC_20260920.csv"
)
values_file <- file.path(
  downloads,
  "PROJECT314_CSF_BASELINE_VALUES.parquet"
)
curated_file <- file.path(
  downloads,
  "PPMI_Curated_Data_Cut_Public_20260511.xlsx"
)
curated_sheet <- "20260511"

next_available_dir <- function(path) {
  if (!dir.exists(path)) return(path)
  i <- 2L
  repeat {
    candidate <- paste0(path, "_v", i)
    if (!dir.exists(candidate)) return(candidate)
    i <- i + 1L
  }
}

output_dir <- next_available_dir(file.path(
  downloads,
  "PROJECT314_LRRK2_PD_11PROTEIN_CLINICAL_ANALYSES_20261005"
))
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

partial_file <- file.path(
  output_dir,
  "PROJECT314_11PROTEIN_PARTIAL_SPEARMAN_RESULTS.csv"
)
baseline_file <- file.path(
  output_dir,
  "PROJECT314_11PROTEIN_BASELINE_CLINICAL_RESULTS.csv"
)
progression_file <- file.path(
  output_dir,
  "PROJECT314_11PROTEIN_CLINICAL_PROGRESSION_RESULTS.csv"
)
summary_file <- file.path(
  output_dir,
  "PROJECT314_11PROTEIN_CLINICAL_ANALYSES_SUMMARY.md"
)

inputs <- c(participants_file, values_file, curated_file)
if (!all(file.exists(inputs))) {
  stop("Missing required input(s):\n", paste(inputs[!file.exists(inputs)], collapse = "\n"))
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
  )
)
stopifnot(nrow(markers) == 11L, !anyDuplicated(markers$OlinkID))

patno <- function(x) sub("\\.0+$", "", trimws(as.character(x)))
num <- function(x) suppressWarnings(as.numeric(x))
as_flag <- function(x) {
  toupper(trimws(as.character(x))) %in% c("TRUE", "T", "1", "YES", "Y")
}
fmt <- function(x, digits = 3L) {
  ifelse(
    is.na(x), "NA",
    ifelse(
      abs(x) < 0.001 & x != 0,
      formatC(x, format = "e", digits = 2),
      formatC(x, format = "f", digits = digits)
    )
  )
}

# -----------------------------------------------------------------------------
# 2. Locked LRRK2-PD cohort
# -----------------------------------------------------------------------------

participants <- fread(participants_file, na.strings = c("", "NA"))
participants[, PATNO := patno(PATNO)]

if (anyNA(participants$PATNO) || anyDuplicated(participants$PATNO)) {
  stop("PATNO is missing or duplicated in the locked participant table.")
}

age_column <- intersect(c("ANALYSIS_AGE", "BASELINE_AGE"), names(participants))[1L]
if (is.na(age_column) || !"SEX" %in% names(participants)) {
  stop("Locked baseline age or sex is unavailable.")
}

cohort <- participants[
  FINAL_GROUP == "LRRK2_PD" & as_flag(PRIMARY_SAMPLE_ELIGIBLE),
  .(
    PATNO,
    LOCKED_BASELINE_AGE = num(get(age_column)),
    SEX = trimws(as.character(SEX))
  )
]

if (nrow(cohort) != 93L || uniqueN(cohort$PATNO) != 93L) {
  stop("Locked LRRK2-PD count must be 93; observed ", uniqueN(cohort$PATNO), ".")
}
if (anyNA(cohort$LOCKED_BASELINE_AGE) || anyNA(cohort$SEX)) {
  stop("Locked baseline age or sex is missing.")
}

# -----------------------------------------------------------------------------
# 3. Locked baseline CSF protein values
# -----------------------------------------------------------------------------

protein <- open_dataset(values_file, format = "parquet") |>
  dplyr::filter(.data$OlinkID %in% markers$OlinkID) |>
  dplyr::select(PATNO, OlinkID, NPX_PRIMARY) |>
  dplyr::collect() |>
  as.data.table()

protein[, `:=`(
  PATNO = patno(PATNO),
  OlinkID = trimws(as.character(OlinkID)),
  NPX_PRIMARY = num(NPX_PRIMARY)
)]
protein <- protein[PATNO %in% cohort$PATNO]

if (uniqueN(protein, by = c("PATNO", "OlinkID")) != nrow(protein)) {
  stop("Duplicated PATNO x OlinkID values in the locked baseline file.")
}

protein <- merge(protein, markers, by = "OlinkID", all.x = TRUE, sort = FALSE)
if (uniqueN(protein$OlinkID) != 11L) {
  stop("Not all 11 locked OlinkIDs were found in the baseline values file.")
}

protein[, BASELINE_PROTEIN_Z := {
  ok <- is.finite(NPX_PRIMARY)
  s <- sd(NPX_PRIMARY[ok])
  if (sum(ok) < 2L || !is.finite(s) || s == 0) {
    rep(NA_real_, .N)
  } else {
    as.numeric(scale(NPX_PRIMARY))
  }
}, by = OlinkID]

# -----------------------------------------------------------------------------
# 4. Latest curated clinical and DaTscan data
# -----------------------------------------------------------------------------

needed_curated <- c(
  "PATNO", "EVENT_ID", "YEAR", "age_LP", "age_datscan",
  "updrs3_score", "moca", "scopa", "duration_yrs", "EDUCYRS",
  "MIA_PUTAMEN_BILAT"
)
header <- names(read_excel(curated_file, sheet = curated_sheet, n_max = 0))
missing_curated <- setdiff(needed_curated, header)
if (length(missing_curated)) {
  stop("Missing curated variable(s): ", paste(missing_curated, collapse = ", "))
}

curated <- as.data.table(read_excel(
  curated_file,
  sheet = curated_sheet,
  na = c("", "NA")
))[, ..needed_curated]

curated[, `:=`(
  PATNO = patno(PATNO),
  EVENT_ID = trimws(as.character(EVENT_ID)),
  YEAR = num(YEAR),
  age_LP = num(age_LP),
  age_datscan = num(age_datscan),
  updrs3_score = num(updrs3_score),
  moca = num(moca),
  scopa = num(scopa),
  duration_yrs = num(duration_yrs),
  EDUCYRS = num(EDUCYRS),
  MIA_PUTAMEN_BILAT = num(MIA_PUTAMEN_BILAT)
)]
curated <- curated[PATNO %in% cohort$PATNO]

if (uniqueN(curated, by = c("PATNO", "EVENT_ID")) != nrow(curated)) {
  stop("Duplicated PATNO x EVENT_ID rows in the curated table.")
}

# Baseline clinical data and covariates.
baseline_clinical <- curated[EVENT_ID == "BL", .(
  PATNO,
  BASELINE_LP_AGE = age_LP,
  BASELINE_DURATION = duration_yrs,
  BASELINE_EDUCATION = EDUCYRS,
  MDS_UPDRS_III_OFF = updrs3_score,
  MOCA = moca,
  SCOPA_AUT_TOTAL = scopa
)]

if (nrow(baseline_clinical) != 93L || anyDuplicated(baseline_clinical$PATNO)) {
  stop("The curated BL table does not contain exactly one row for each locked participant.")
}

baseline_clinical <- merge(
  cohort,
  baseline_clinical,
  by = "PATNO",
  all.x = TRUE,
  sort = FALSE
)

if (anyNA(baseline_clinical$BASELINE_LP_AGE)) {
  stop("Baseline lumbar-puncture age is missing for at least one participant.")
}

# Primary cross-sectional DaTscan analysis: same BL study visit only.
baseline_dat <- curated[
  EVENT_ID == "BL" & is.finite(age_datscan) & is.finite(MIA_PUTAMEN_BILAT),
  .(
    PATNO,
    DATSCAN_AGE = age_datscan,
    BILATERAL_PUTAMEN_SBR = MIA_PUTAMEN_BILAT
  )
]
if (anyDuplicated(baseline_dat$PATNO)) {
  stop("More than one BL DaTscan exists for at least one participant.")
}
if (uniqueN(baseline_dat$PATNO) != 90L) {
  stop(
    "Expected 90 locked LRRK2-PD participants with a same-visit BL DaTscan; observed ",
    uniqueN(baseline_dat$PATNO), "."
  )
}

baseline_analysis <- merge(
  baseline_clinical,
  baseline_dat,
  by = "PATNO",
  all.x = TRUE,
  sort = FALSE
)

# Four baseline outcomes. Partial Spearman always adjusts for age and sex.
# Baseline regression retains the previously locked outcome-specific covariates.
baseline_specs <- data.table(
  Outcome = c(
    "MDS_UPDRS_III_OFF", "MOCA", "SCOPA_AUT_TOTAL",
    "BILATERAL_PUTAMEN_SBR"
  ),
  Label = c(
    "MDS-UPDRS Part III OFF", "MoCA", "SCOPA-AUT total",
    "MIAKAT bilateral putamen SBR"
  ),
  Age_variable = c(
    "LOCKED_BASELINE_AGE", "LOCKED_BASELINE_AGE", "LOCKED_BASELINE_AGE",
    "DATSCAN_AGE"
  ),
  Baseline_covariates = c(
    "LOCKED_BASELINE_AGE + SEX + BASELINE_DURATION",
    "LOCKED_BASELINE_AGE + SEX + BASELINE_EDUCATION + BASELINE_DURATION",
    "LOCKED_BASELINE_AGE + SEX + BASELINE_DURATION",
    "DATSCAN_AGE + SEX"
  )
)

# -----------------------------------------------------------------------------
# 5. Analysis family 1: age- and sex-adjusted partial Spearman correlations
# -----------------------------------------------------------------------------

# Partial Spearman is implemented by rank-transforming protein and outcome,
# residualizing both ranked variables against age and sex, and correlating the
# residuals. P values account for the rank of the covariate design matrix.
fit_partial_spearman <- function(outcome, age_variable, protein_name, olink_id) {
  z <- merge(
    baseline_analysis,
    protein[OlinkID == olink_id, .(PATNO, NPX_PRIMARY)],
    by = "PATNO",
    all = FALSE,
    sort = FALSE
  )

  required <- c(outcome, "NPX_PRIMARY", age_variable, "SEX")
  z <- z[complete.cases(z[, ..required])]
  z[, SEX := droplevels(factor(SEX))]

  if (nrow(z) < 10L || nlevels(z$SEX) < 2L) {
    stop("Insufficient complete cases for partial Spearman: ", outcome, " x ", protein_name)
  }

  z[, AGE_FOR_MODEL := get(age_variable)]
  X <- model.matrix(~ AGE_FOR_MODEL + SEX, data = z)
  rank_x <- rank(z$NPX_PRIMARY, ties.method = "average")
  rank_y <- rank(z[[outcome]], ties.method = "average")

  if (qr(X)$rank != ncol(X)) {
    stop("Non-full-rank partial-correlation design: ", outcome, " x ", protein_name)
  }

  residual_x <- lm.fit(X, rank_x)$residuals
  residual_y <- lm.fit(X, rank_y)$residuals
  r <- cor(residual_x, residual_y, method = "pearson")

  covariate_rank <- qr(X)$rank
  df <- nrow(z) - covariate_rank - 1L
  if (!is.finite(r) || df <= 0L || abs(r) >= 1) {
    stop("Invalid partial Spearman estimate: ", outcome, " x ", protein_name)
  }

  t_value <- r * sqrt(df / (1 - r^2))
  p_value <- 2 * pt(-abs(t_value), df = df)

  # Approximate Fisher-z CI for a partial correlation controlling k covariates.
  k_covariates <- covariate_rank - 1L
  fisher_se <- 1 / sqrt(nrow(z) - k_covariates - 3L)
  fisher_ci <- tanh(atanh(r) + c(-1, 1) * qnorm(0.975) * fisher_se)

  data.table(
    Outcome = outcome,
    Protein = protein_name,
    OlinkID = olink_id,
    N = nrow(z),
    Partial_Spearman_r = r,
    CI95_low = fisher_ci[1L],
    CI95_high = fisher_ci[2L],
    Raw_P = p_value,
    Residual_df = df,
    Covariates = paste(age_variable, "+ SEX"),
    Full_rank = TRUE
  )
}

partial_results <- rbindlist(lapply(seq_len(nrow(baseline_specs)), function(i) {
  rbindlist(lapply(seq_len(nrow(markers)), function(j) {
    fit_partial_spearman(
      baseline_specs$Outcome[i],
      baseline_specs$Age_variable[i],
      markers$Protein[j],
      markers$OlinkID[j]
    )
  }))
}))

partial_results[, BH_FDR := p.adjust(Raw_P, method = "BH"), by = Outcome]
partial_results <- merge(
  partial_results,
  baseline_specs[, .(Outcome, Outcome_label = Label)],
  by = "Outcome",
  all.x = TRUE,
  sort = FALSE
)

# -----------------------------------------------------------------------------
# 6. Analysis family 2: adjusted baseline linear regressions
# -----------------------------------------------------------------------------

fit_baseline_regression <- function(outcome, covariates, protein_name, olink_id) {
  z <- merge(
    baseline_analysis,
    protein[OlinkID == olink_id, .(PATNO, BASELINE_PROTEIN_Z)],
    by = "PATNO",
    all = FALSE,
    sort = FALSE
  )

  formula_text <- paste0(outcome, " ~ BASELINE_PROTEIN_Z + ", covariates)
  model_formula <- as.formula(formula_text)
  model_variables <- all.vars(model_formula)
  z <- z[complete.cases(z[, ..model_variables])]
  z[, SEX := droplevels(factor(SEX))]

  if (nrow(z) < 10L || nlevels(z$SEX) < 2L) {
    stop("Insufficient complete cases for baseline model: ", outcome, " x ", protein_name)
  }

  design <- model.matrix(model_formula, data = z)
  full_rank <- qr(design)$rank == ncol(design)
  if (!full_rank) {
    stop("Non-full-rank baseline model: ", outcome, " x ", protein_name)
  }

  fit <- lm(model_formula, data = z)
  co <- summary(fit)$coefficients
  ci <- confint(fit, "BASELINE_PROTEIN_Z", level = 0.95)

  data.table(
    Outcome = outcome,
    Protein = protein_name,
    OlinkID = olink_id,
    N = nobs(fit),
    Protein_beta_per_SD = unname(coef(fit)["BASELINE_PROTEIN_Z"]),
    Standard_error = co["BASELINE_PROTEIN_Z", "Std. Error"],
    CI95_low = ci[1L],
    CI95_high = ci[2L],
    Raw_P = co["BASELINE_PROTEIN_Z", "Pr(>|t|)"],
    Model_R2 = summary(fit)$r.squared,
    Formula = formula_text,
    Design_rank = qr(design)$rank,
    Design_columns = ncol(design),
    Full_rank = full_rank
  )
}

baseline_results <- rbindlist(lapply(seq_len(nrow(baseline_specs)), function(i) {
  rbindlist(lapply(seq_len(nrow(markers)), function(j) {
    fit_baseline_regression(
      baseline_specs$Outcome[i],
      baseline_specs$Baseline_covariates[i],
      markers$Protein[j],
      markers$OlinkID[j]
    )
  }))
}))

baseline_results[, BH_FDR := p.adjust(Raw_P, method = "BH"), by = Outcome]
baseline_results <- merge(
  baseline_results,
  baseline_specs[, .(Outcome, Outcome_label = Label)],
  by = "Outcome",
  all.x = TRUE,
  sort = FALSE
)

# -----------------------------------------------------------------------------
# 7. Longitudinal datasets for the four progression outcomes
# -----------------------------------------------------------------------------

validated_time_map <- c(BL = 0, V08 = 3, V10 = 4, V12 = 5, V14 = 7, V16 = 9, V18 = 11)

clinical_long <- curated[
  is.finite(YEAR) & YEAR >= 0,
  .(
    PATNO,
    EVENT_ID,
    TIME = YEAR,
    MDS_UPDRS_III_OFF = updrs3_score,
    MOCA = moca,
    SCOPA_AUT_TOTAL = scopa
  )
]

known_visits <- clinical_long[EVENT_ID %in% names(validated_time_map)]
if (any(known_visits$TIME != unname(validated_time_map[known_visits$EVENT_ID]))) {
  stop("Curated YEAR disagrees with the validated clinical visit-time mapping.")
}

clinical_long <- merge(
  clinical_long,
  baseline_clinical[, .(
    PATNO, LOCKED_BASELINE_AGE, SEX, BASELINE_DURATION, BASELINE_EDUCATION
  )],
  by = "PATNO",
  all.x = TRUE,
  sort = FALSE
)

# DaTscan progression: retain every valid scan and use actual elapsed time from
# the participant's baseline CSF lumbar puncture rather than nominal visit YEAR.
dat_long <- curated[
  is.finite(age_datscan) & is.finite(MIA_PUTAMEN_BILAT),
  .(
    PATNO,
    EVENT_ID,
    age_datscan,
    BILATERAL_PUTAMEN_SBR = MIA_PUTAMEN_BILAT
  )
]
dat_long <- merge(
  dat_long,
  baseline_clinical[, .(
    PATNO,
    BASELINE_LP_AGE,
    SEX,
    BASELINE_DURATION
  )],
  by = "PATNO",
  all.x = TRUE,
  sort = FALSE
)
dat_long[, TIME := age_datscan - BASELINE_LP_AGE]

if (nrow(dat_long) != 222L || uniqueN(dat_long$PATNO) != 92L) {
  stop(
    "Expected 222 valid DaTscan observations from 92 participants; observed ",
    nrow(dat_long), " observations from ", uniqueN(dat_long$PATNO), " participants."
  )
}
if (uniqueN(dat_long, by = c("PATNO", "EVENT_ID")) != nrow(dat_long)) {
  stop("Duplicated PATNO x EVENT_ID DaTscan observations.")
}

progression_specs <- data.table(
  Outcome = c(
    "MDS_UPDRS_III_OFF", "MOCA", "SCOPA_AUT_TOTAL",
    "BILATERAL_PUTAMEN_SBR"
  ),
  Label = c(
    "MDS-UPDRS Part III OFF", "MoCA", "SCOPA-AUT total",
    "MIAKAT bilateral putamen SBR"
  ),
  Dataset = c("clinical", "clinical", "clinical", "datscan"),
  Progression_covariates = c(
    "LOCKED_BASELINE_AGE + SEX + BASELINE_DURATION",
    "LOCKED_BASELINE_AGE + SEX + BASELINE_EDUCATION + BASELINE_DURATION",
    "LOCKED_BASELINE_AGE + SEX + BASELINE_DURATION",
    "BASELINE_LP_AGE + SEX + BASELINE_DURATION"
  )
)

# -----------------------------------------------------------------------------
# 8. Analysis family 3: longitudinal clinical-progression mixed models
# -----------------------------------------------------------------------------

has_convergence_message <- function(fit) {
  !is.null(fit@optinfo$conv$lme4$messages)
}

fit_progression <- function(
  source_data, outcome, covariates, protein_name, olink_id
) {
  z <- merge(
    source_data,
    protein[OlinkID == olink_id, .(PATNO, BASELINE_PROTEIN_Z)],
    by = "PATNO",
    all = FALSE,
    sort = FALSE
  )

  fixed_text <- paste0(
    outcome,
    " ~ TIME * BASELINE_PROTEIN_Z + ",
    covariates
  )
  fixed_formula <- as.formula(fixed_text)
  required <- unique(c(all.vars(fixed_formula), "PATNO"))
  z <- z[complete.cases(z[, ..required])]
  z[, SEX := droplevels(factor(SEX))]

  if (uniqueN(z$PATNO) < 15L || nrow(z) < 30L || nlevels(z$SEX) < 2L) {
    stop("Insufficient longitudinal data: ", outcome, " x ", protein_name)
  }

  fixed_design <- model.matrix(fixed_formula, data = z)
  if (qr(fixed_design)$rank != ncol(fixed_design)) {
    stop("Non-full-rank progression fixed effects: ", outcome, " x ", protein_name)
  }

  control <- lme4::lmerControl(
    optimizer = "bobyqa",
    optCtrl = list(maxfun = 200000)
  )

  slope_formula <- as.formula(paste0(
    fixed_text,
    " + (1 + TIME | PATNO)"
  ))

  slope_fit <- try(
    lmerTest::lmer(
      slope_formula,
      data = z,
      REML = TRUE,
      control = control
    ),
    silent = TRUE
  )

  slope_problem <- inherits(slope_fit, "try-error")
  if (!slope_problem) {
    slope_problem <- has_convergence_message(slope_fit) ||
      lme4::isSingular(slope_fit, tol = 1e-4)
  }

  if (slope_problem) {
    final_fit <- lmerTest::lmer(
      as.formula(paste0(fixed_text, " + (1 | PATNO)")),
      data = z,
      REML = TRUE,
      control = control
    )
    random_structure <- "random_intercept_refit"
  } else {
    final_fit <- slope_fit
    random_structure <- "random_intercept_plus_time_slope"
  }

  final_converged <- !has_convergence_message(final_fit)
  if (!final_converged) {
    stop("Final mixed model did not converge: ", outcome, " x ", protein_name)
  }

  co <- as.data.frame(summary(final_fit)$coefficients)
  interaction_name <- "TIME:BASELINE_PROTEIN_Z"
  if (!interaction_name %in% rownames(co)) {
    stop("Protein-by-time interaction missing: ", outcome, " x ", protein_name)
  }

  interaction <- co[interaction_name, , drop = FALSE]
  protein_main <- co["BASELINE_PROTEIN_Z", , drop = FALSE]
  time_main <- co["TIME", , drop = FALSE]
  q <- qt(0.975, df = interaction[["df"]])

  participant_followup <- z[, .(
    FOLLOWUP = max(TIME, na.rm = TRUE) - min(TIME, na.rm = TRUE)
  ), by = PATNO]

  data.table(
    Outcome = outcome,
    Protein = protein_name,
    OlinkID = olink_id,
    N_participants = uniqueN(z$PATNO),
    N_observations = nrow(z),
    Median_participant_followup_years = median(participant_followup$FOLLOWUP),
    Maximum_participant_followup_years = max(participant_followup$FOLLOWUP),
    Baseline_protein_beta = protein_main[["Estimate"]],
    Baseline_protein_P = protein_main[["Pr(>|t|)"]],
    Annual_time_beta = time_main[["Estimate"]],
    Annual_time_P = time_main[["Pr(>|t|)"]],
    Protein_by_time_beta = interaction[["Estimate"]],
    Protein_by_time_SE = interaction[["Std. Error"]],
    CI95_low = interaction[["Estimate"]] - q * interaction[["Std. Error"]],
    CI95_high = interaction[["Estimate"]] + q * interaction[["Std. Error"]],
    Raw_P = interaction[["Pr(>|t|)"]],
    Initial_random_slope_problem = slope_problem,
    Final_random_structure = random_structure,
    Final_model_converged = final_converged,
    Fixed_formula = fixed_text,
    Fixed_design_rank = qr(fixed_design)$rank,
    Fixed_design_columns = ncol(fixed_design),
    Fixed_design_full_rank = TRUE
  )
}

progression_results <- rbindlist(lapply(seq_len(nrow(progression_specs)), function(i) {
  source_data <- if (progression_specs$Dataset[i] == "clinical") {
    clinical_long
  } else {
    dat_long
  }

  rbindlist(lapply(seq_len(nrow(markers)), function(j) {
    fit_progression(
      source_data,
      progression_specs$Outcome[i],
      progression_specs$Progression_covariates[i],
      markers$Protein[j],
      markers$OlinkID[j]
    )
  }))
}))

progression_results[, BH_FDR := p.adjust(Raw_P, method = "BH"), by = Outcome]
progression_results <- merge(
  progression_results,
  progression_specs[, .(Outcome, Outcome_label = Label)],
  by = "Outcome",
  all.x = TRUE,
  sort = FALSE
)

# -----------------------------------------------------------------------------
# 9. Validation and compact outputs
# -----------------------------------------------------------------------------

stopifnot(
  nrow(partial_results) == 44L,
  nrow(baseline_results) == 44L,
  nrow(progression_results) == 44L,
  all(partial_results$Full_rank),
  all(baseline_results$Full_rank),
  all(progression_results$Fixed_design_full_rank),
  all(progression_results$Final_model_converged),
  all(partial_results$BH_FDR >= 0 & partial_results$BH_FDR <= 1),
  all(baseline_results$BH_FDR >= 0 & baseline_results$BH_FDR <= 1),
  all(progression_results$BH_FDR >= 0 & progression_results$BH_FDR <= 1)
)

outcome_order <- baseline_specs$Outcome
protein_order <- markers$Protein

partial_results[, `:=`(
  OUTCOME_ORDER = match(Outcome, outcome_order),
  PROTEIN_ORDER = match(Protein, protein_order)
)]
setorder(partial_results, OUTCOME_ORDER, PROTEIN_ORDER)
partial_results[, c("OUTCOME_ORDER", "PROTEIN_ORDER") := NULL]

baseline_results[, `:=`(
  OUTCOME_ORDER = match(Outcome, outcome_order),
  PROTEIN_ORDER = match(Protein, protein_order)
)]
setorder(baseline_results, OUTCOME_ORDER, PROTEIN_ORDER)
baseline_results[, c("OUTCOME_ORDER", "PROTEIN_ORDER") := NULL]

progression_results[, `:=`(
  OUTCOME_ORDER = match(Outcome, outcome_order),
  PROTEIN_ORDER = match(Protein, protein_order)
)]
setorder(progression_results, OUTCOME_ORDER, PROTEIN_ORDER)
progression_results[, c("OUTCOME_ORDER", "PROTEIN_ORDER") := NULL]

fwrite(partial_results, partial_file, na = "")
fwrite(baseline_results, baseline_file, na = "")
fwrite(progression_results, progression_file, na = "")

significant_line <- function(x, effect_column) {
  hits <- x[BH_FDR < 0.05]
  if (!nrow(hits)) return("None")
  paste0(
    hits$Protein, " (effect=", fmt(hits[[effect_column]]),
    ", P=", fmt(hits$Raw_P), ", FDR=", fmt(hits$BH_FDR), ")",
    collapse = "; "
  )
}

summary_lines <- c(
  "# Project 314: 11-protein clinical analyses in locked LRRK2-PD",
  "",
  "## Validation",
  "",
  "- Locked LRRK2-PD cohort: 93 participants.",
  "- Baseline CSF protein exposure: locked NPX_PRIMARY, standardized within LRRK2-PD.",
  "- Same-visit baseline DaTscan availability: 90 participants.",
  "- Longitudinal DaTscan availability: 222 observations from 92 participants.",
  "- No imputation was performed; every analysis used outcome-specific complete cases.",
  "- Exact locked OlinkIDs were used for all 11 proteins.",
  "- BH-FDR was applied separately across 11 proteins within each outcome and analysis family.",
  "- DaTscan progression time was actual elapsed time from baseline CSF lumbar puncture.",
  "",
  "## FDR-significant partial Spearman associations",
  ""
)

for (o in outcome_order) {
  label <- baseline_specs[Outcome == o, Label]
  summary_lines <- c(
    summary_lines,
    paste0("- ", label, ": ", significant_line(
      partial_results[Outcome == o], "Partial_Spearman_r"
    ))
  )
}

summary_lines <- c(summary_lines, "", "## FDR-significant baseline regression associations", "")
for (o in outcome_order) {
  label <- baseline_specs[Outcome == o, Label]
  summary_lines <- c(
    summary_lines,
    paste0("- ", label, ": ", significant_line(
      baseline_results[Outcome == o], "Protein_beta_per_SD"
    ))
  )
}

summary_lines <- c(summary_lines, "", "## FDR-significant protein-by-time interactions", "")
for (o in outcome_order) {
  label <- progression_specs[Outcome == o, Label]
  summary_lines <- c(
    summary_lines,
    paste0("- ", label, ": ", significant_line(
      progression_results[Outcome == o], "Protein_by_time_beta"
    ))
  )
}

summary_lines <- c(
  summary_lines,
  "",
  "Partial Spearman and baseline-regression results are cross-sectional associations.",
  "Protein-by-time interactions represent associations between baseline protein levels and subsequent outcome trajectories.",
  "No result should be interpreted as causal or as individual-level prediction."
)

writeLines(summary_lines, summary_file, useBytes = TRUE)

cat("Project 314 11-protein clinical analyses complete.\n")
cat(normalizePath(partial_file, mustWork = FALSE), "\n")
cat(normalizePath(baseline_file, mustWork = FALSE), "\n")
cat(normalizePath(progression_file, mustWork = FALSE), "\n")
cat(normalizePath(summary_file, mustWork = FALSE), "\n")
