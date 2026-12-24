#!/usr/bin/env Rscript

# =============================================================================
# PPMI Project 314
# Participant-level baseline CSF-plasma correlations for the nine predecessor assays
#
# Prespecified proteins: ITGB2, TLR3, GPNMB, GPX1, TMEM106A, PRL, CHIT1,
#                       OLR1, DDC
#
# This script uses the locked baseline analysis-ready files and exact locked
# OlinkID mappings. It does not rerun QC, differential abundance, pathways, or
# any full-proteome analysis.
# =============================================================================

suppressPackageStartupMessages({
  library(arrow)
  library(data.table)
  library(dplyr)
})

# ----------------------------- Locked inputs ---------------------------------

downloads_dir <- "work"

mapping_file <- file.path(
  downloads_dir,
  "PROJECT314_CSF_BASELINE_PARTICIPANTS_CURATED_GENETIC_20260920.csv"
)
csf_participants_file <- mapping_file
csf_assays_file <- file.path(
  downloads_dir, "PROJECT314_CSF_BASELINE_ASSAYS.csv"
)
csf_values_file <- file.path(
  downloads_dir, "PROJECT314_CSF_BASELINE_VALUES.parquet"
)

plasma_dir <- file.path(
  downloads_dir, "PROJECT314_PLASMA_BASELINE_ANALYSIS_READY_20260922_v3"
)
plasma_participants_file <- file.path(
  plasma_dir, "PROJECT314_PLASMA_BASELINE_PARTICIPANTS.csv"
)
plasma_assays_file <- file.path(
  plasma_dir, "PROJECT314_PLASMA_BASELINE_ASSAYS.csv"
)
plasma_values_file <- file.path(
  plasma_dir, "PROJECT314_PLASMA_BASELINE_VALUES.parquet"
)

# Full-proteome output from the matched-cohort analysis.
locked_correlation_file <- file.path(
  downloads_dir,
  "PROJECT314_PRIMARY_CSF_PLASMA_CONCORDANCE_20260923_v3",
  "PROJECT314_PAIRED_CSF_PLASMA_PROTEIN_CORRELATIONS.csv"
)

base_output_dir <- file.path(
  downloads_dir,
  "PROJECT314_FOCUSED_CSF_PLASMA_PARTIAL_CORRELATIONS_20261003"
)

required_inputs <- c(
  mapping_file, csf_participants_file, csf_assays_file, csf_values_file,
  plasma_participants_file, plasma_assays_file, plasma_values_file,
  locked_correlation_file
)
if (!all(file.exists(required_inputs))) {
  stop(
    "Missing required locked input(s):\n",
    paste(required_inputs[!file.exists(required_inputs)], collapse = "\n")
  )
}

# Exact OlinkIDs from the locked cross-fluid analysis.
targets <- data.table(
  Protein = c(
    "ITGB2", "TLR3", "GPNMB", "GPX1", "TMEM106A", "PRL",
    "CHIT1", "OLR1", "DDC"
  ),
  OlinkID = c(
    "OID45166", "OID44327", "OID44692", "OID44693", "OID44329",
    "OID44871", "OID45071", "OID44826", "OID44598"
  )
)
stopifnot(nrow(targets) == 9L, !anyDuplicated(targets$Protein),
          !anyDuplicated(targets$OlinkID))

target_groups <- c(
  "Healthy_Control", "Sporadic_PD", "LRRK2_Prodromal", "LRRK2_PD"
)
expected_matched_counts <- data.table(
  FINAL_GROUP = target_groups,
  Expected_N = c(71L, 351L, 113L, 52L)
)

# ------------------------------ Helpers --------------------------------------

normalize_patno <- function(x) {
  x <- trimws(as.character(x))
  x[x %in% c("", "NA", "NaN", "NULL")] <- NA_character_
  x <- sub("\\.0+$", "", x)
  x
}

normalize_group <- function(x) {
  z <- toupper(gsub("[^A-Za-z0-9]+", "_", trimws(as.character(x))))
  z <- gsub("^_+|_+$", "", z)
  out <- rep(NA_character_, length(z))
  out[z %in% c("HEALTHY_CONTROL", "HEALTHY_CONTROLS", "HC")] <-
    "Healthy_Control"
  out[z %in% c("SPORADIC_PD", "SPD")] <- "Sporadic_PD"
  out[z %in% c("LRRK2_PD", "LRRK2PD")] <- "LRRK2_PD"
  out[z %in% c("LRRK2_PRODROMAL", "PRODROMAL_LRRK2")] <-
    "LRRK2_Prodromal"
  out
}

as_flag <- function(x) {
  if (is.logical(x)) return(replace(x, is.na(x), FALSE))
  z <- toupper(trimws(as.character(x)))
  !is.na(z) & z %in% c("TRUE", "T", "1", "YES", "Y")
}

assert_columns <- function(x, required, label) {
  missing <- setdiff(required, names(x))
  if (length(missing)) {
    stop(label, " lacks required column(s): ", paste(missing, collapse = ", "))
  }
}

first_existing_column <- function(x, candidates, label) {
  hit <- candidates[candidates %in% names(x)]
  if (!length(hit)) {
    stop("Could not find ", label, ". Tried: ", paste(candidates, collapse = ", "))
  }
  hit[1L]
}

next_available_dir <- function(path) {
  if (!dir.exists(path)) return(path)
  i <- 2L
  repeat {
    candidate <- paste0(path, "_v", i)
    if (!dir.exists(candidate)) return(candidate)
    i <- i + 1L
  }
}

atomic_fwrite <- function(x, path) {
  tmp <- paste0(path, ".tmp")
  fwrite(x, tmp, na = "")
  if (!file.rename(tmp, path)) stop("Could not publish: ", path)
}

atomic_write_lines <- function(x, path) {
  tmp <- paste0(path, ".tmp")
  writeLines(x, tmp, useBytes = TRUE)
  if (!file.rename(tmp, path)) stop("Could not publish: ", path)
}

md_table <- function(x, digits = 4L) {
  y <- copy(as.data.table(x))
  for (j in names(y)) {
    if (is.numeric(y[[j]])) y[, (j) := formatC(get(j), digits = digits, format = "fg")]
  }
  y[is.na(y)] <- ""
  header <- paste0("| ", paste(names(y), collapse = " | "), " |")
  rule <- paste0("| ", paste(rep("---", ncol(y)), collapse = " | "), " |")
  rows <- apply(y, 1L, function(z) paste0("| ", paste(z, collapse = " | "), " |"))
  c(header, rule, rows)
}

load_target_values <- function(path, fluid, target_oids, allowed_patnos) {
  ds <- open_dataset(path, format = "parquet")
  required <- c("PATNO", "OlinkID", "NPX_PRIMARY")
  missing <- setdiff(required, names(ds))
  if (length(missing)) {
    stop(fluid, " values lack: ", paste(missing, collapse = ", "))
  }

  z <- ds |>
    dplyr::filter(OlinkID %in% target_oids) |>
    dplyr::select(PATNO, OlinkID, NPX_PRIMARY) |>
    dplyr::collect() |>
    as.data.table()

  z[, PATNO := normalize_patno(PATNO)]
  z[, OlinkID := trimws(as.character(OlinkID))]
  z[, NPX_PRIMARY := as.numeric(NPX_PRIMARY)]
  z <- z[PATNO %in% allowed_patnos & OlinkID %in% target_oids]

  if (uniqueN(z, by = c("PATNO", "OlinkID")) != nrow(z)) {
    dup <- z[, .N, by = .(PATNO, OlinkID)][N > 1L]
    stop(
      fluid, " contains duplicated baseline PATNO x OlinkID rows. First duplicates:\n",
      paste(capture.output(print(head(dup, 20L))), collapse = "\n")
    )
  }

  setnames(z, "NPX_PRIMARY", paste0(fluid, "_NPX"))
  z[]
}

# Partial Pearson correlation after separate residualization of both fluids.
# With rank(X) including the intercept, the partial-correlation test uses
# df = N - rank(X) - 1. The Fisher-z CI uses the corresponding effective SE,
# 1/sqrt(df - 1); both reduce to their ordinary Pearson forms when no additional
# covariates are included.
partial_correlation <- function(d, covariate_formula, population, protein, oid) {
  needed <- unique(c(
    "CSF_NPX", "Plasma_NPX",
    all.vars(covariate_formula)
  ))
  cc <- complete.cases(d[, ..needed])
  z <- d[cc]
  n_total <- nrow(d)
  n <- nrow(z)
  if (n < 10L) stop(population, " / ", protein, ": fewer than 10 complete pairs.")

  X <- model.matrix(covariate_formula, data = z)
  design_rank <- qr(X)$rank
  design_columns <- ncol(X)
  full_rank <- identical(design_rank, design_columns)
  if (!full_rank) {
    stop(population, " / ", protein, ": covariate design matrix is not full rank.")
  }

  residual_df <- n - design_rank - 1L
  if (residual_df <= 2L) {
    stop(population, " / ", protein, ": insufficient residual degrees of freedom.")
  }

  csf_resid <- lm.fit(X, z$CSF_NPX)$residuals
  plasma_resid <- lm.fit(X, z$Plasma_NPX)$residuals
  if (!is.finite(sd(csf_resid)) || !is.finite(sd(plasma_resid)) ||
      sd(csf_resid) == 0 || sd(plasma_resid) == 0) {
    stop(population, " / ", protein, ": zero residual variance.")
  }

  r <- unname(cor(csf_resid, plasma_resid, method = "pearson"))
  r_for_math <- max(min(r, 1 - 1e-12), -1 + 1e-12)
  t_stat <- r_for_math * sqrt(residual_df / (1 - r_for_math^2))
  p_value <- 2 * pt(-abs(t_stat), df = residual_df)

  fisher_z <- atanh(r_for_math)
  fisher_se <- 1 / sqrt(residual_df - 1)
  ci <- tanh(fisher_z + c(-1, 1) * qnorm(0.975) * fisher_se)

  list(
    result = data.table(
      Analysis_population = population,
      Protein = protein,
      OlinkID = oid,
      Paired_N = n,
      Missing_pairs = n_total - n,
      Design_rank = design_rank,
      Design_columns = design_columns,
      Residual_df = residual_df,
      Partial_r = r,
      CI95_low = ci[1L],
      CI95_high = ci[2L],
      Raw_P = p_value
    ),
    audit = data.table(
      Section = "Analysis_availability",
      Analysis_population = population,
      Group = NA_character_,
      Protein = protein,
      OlinkID = oid,
      Metric = "paired_complete_case_and_design",
      Value = as.character(n),
      Details = paste0(
        "eligible participants=", n_total,
        "; missing pair/covariate=", n_total - n,
        "; design rank=", design_rank, "/", design_columns,
        "; residual df=", residual_df,
        "; full rank=TRUE; imputation=none"
      )
    )
  )
}

# --------------------------- Participant audit -------------------------------

mapping <- fread(mapping_file)
csf_participants <- fread(csf_participants_file)
plasma_participants <- fread(plasma_participants_file)

assert_columns(mapping, c("PATNO", "FINAL_GROUP", "PRIMARY_SAMPLE_ELIGIBLE"),
               "Locked mapping")
assert_columns(csf_participants,
               c("PATNO", "FINAL_GROUP", "PRIMARY_SAMPLE_ELIGIBLE"),
               "CSF participant table")
assert_columns(plasma_participants,
               c("PATNO", "FINAL_GROUP", "PRIMARY_SAMPLE_ELIGIBLE"),
               "Plasma participant table")

age_col <- first_existing_column(
  mapping, c("ANALYSIS_AGE", "BASELINE_AGE", "AGE_AT_BASELINE"), "baseline age"
)
sex_col <- first_existing_column(mapping, c("SEX", "GENDER"), "sex")

prepare_participants <- function(x) {
  x <- copy(x)
  x[, PATNO := normalize_patno(PATNO)]
  x[, FINAL_GROUP := normalize_group(FINAL_GROUP)]
  x[, PRIMARY_SAMPLE_ELIGIBLE := as_flag(PRIMARY_SAMPLE_ELIGIBLE)]
  x
}

mapping <- prepare_participants(mapping)
csf_participants <- prepare_participants(csf_participants)
plasma_participants <- prepare_participants(plasma_participants)

if (anyNA(mapping$PATNO) || anyDuplicated(mapping$PATNO)) {
  stop("PATNO is missing or duplicated in the locked mapping.")
}
if (anyNA(csf_participants$PATNO) || anyDuplicated(csf_participants$PATNO)) {
  stop("PATNO is missing or duplicated in the CSF participant table.")
}
if (anyNA(plasma_participants$PATNO) || anyDuplicated(plasma_participants$PATNO)) {
  stop("PATNO is missing or duplicated in the plasma participant table.")
}

mapping[, ANALYSIS_AGE := as.numeric(get(age_col))]
mapping[, SEX_ANALYSIS := trimws(as.character(get(sex_col)))]
mapping[SEX_ANALYSIS %in% c("", "NA", "NaN", "NULL"), SEX_ANALYSIS := NA_character_]

eligible_csf_ids <- csf_participants[
  PRIMARY_SAMPLE_ELIGIBLE & FINAL_GROUP %in% target_groups, unique(PATNO)
]
eligible_plasma_ids <- plasma_participants[
  PRIMARY_SAMPLE_ELIGIBLE & FINAL_GROUP %in% target_groups, unique(PATNO)
]

participants <- mapping[
  PRIMARY_SAMPLE_ELIGIBLE &
    FINAL_GROUP %in% target_groups &
    PATNO %in% eligible_csf_ids &
    PATNO %in% eligible_plasma_ids,
  .(PATNO, FINAL_GROUP, ANALYSIS_AGE, SEX = SEX_ANALYSIS)
]
participants[, FINAL_GROUP := factor(FINAL_GROUP, levels = target_groups)]
participants[, SEX := factor(SEX)]

if (anyNA(participants[, .(PATNO, FINAL_GROUP, ANALYSIS_AGE, SEX)])) {
  stop("Matched participants have missing PATNO, group, age, or sex.")
}
if (anyDuplicated(participants$PATNO)) stop("Matched PATNOs are duplicated.")

observed_counts <- participants[, .(Observed_N = uniqueN(PATNO)), by = FINAL_GROUP]
observed_counts[, FINAL_GROUP := as.character(FINAL_GROUP)]
count_check <- merge(expected_matched_counts, observed_counts,
                     by = "FINAL_GROUP", all = TRUE)
count_check[is.na(Expected_N), Expected_N := 0L]
count_check[is.na(Observed_N), Observed_N := 0L]
if (any(count_check$Expected_N != count_check$Observed_N)) {
  stop(
    "Locked matched group counts were not reproduced:\n",
    paste(capture.output(print(count_check)), collapse = "\n")
  )
}

audit_parts <- list()
audit_id <- 0L
for (i in seq_len(nrow(count_check))) {
  audit_id <- audit_id + 1L
  audit_parts[[audit_id]] <- data.table(
    Section = "Participant_counts",
    Analysis_population = "Overall_matched_cohort",
    Group = count_check$FINAL_GROUP[i],
    Protein = NA_character_,
    OlinkID = NA_character_,
    Metric = "locked_matched_participants",
    Value = as.character(count_check$Observed_N[i]),
    Details = paste0("expected=", count_check$Expected_N[i], "; reproduced=TRUE")
  )
}

# ----------------------------- Assay audit -----------------------------------

csf_assays <- fread(csf_assays_file)
plasma_assays <- fread(plasma_assays_file)
assert_columns(csf_assays, "OlinkID", "CSF assay table")
assert_columns(plasma_assays, "OlinkID", "Plasma assay table")

assay_symbol_col_csf <- first_existing_column(
  csf_assays, c("Assay", "ASSAY", "Protein", "PROTEIN"), "CSF assay symbol"
)
assay_symbol_col_plasma <- first_existing_column(
  plasma_assays, c("Assay", "ASSAY", "Protein", "PROTEIN"), "plasma assay symbol"
)

csf_assays[, OlinkID := trimws(as.character(OlinkID))]
plasma_assays[, OlinkID := trimws(as.character(OlinkID))]
csf_assays[, Assay_symbol := toupper(trimws(as.character(get(assay_symbol_col_csf))))]
plasma_assays[, Assay_symbol := toupper(trimws(as.character(get(assay_symbol_col_plasma))))]

for (i in seq_len(nrow(targets))) {
  protein <- targets$Protein[i]
  oid <- targets$OlinkID[i]
  csf_exact <- csf_assays[OlinkID == oid]
  plasma_exact <- plasma_assays[OlinkID == oid]
  if (nrow(csf_exact) != 1L || nrow(plasma_exact) != 1L) {
    stop(protein, ": locked OlinkID must occur exactly once in each assay table: ", oid)
  }

  csf_symbol_oids <- unique(csf_assays[Assay_symbol == protein, OlinkID])
  plasma_symbol_oids <- unique(plasma_assays[Assay_symbol == protein, OlinkID])
  ambiguity <- length(union(csf_symbol_oids, plasma_symbol_oids)) > 1L

  audit_id <- audit_id + 1L
  audit_parts[[audit_id]] <- data.table(
    Section = "Assay_mapping",
    Analysis_population = "All",
    Group = NA_character_,
    Protein = protein,
    OlinkID = oid,
    Metric = "exact_locked_OlinkID",
    Value = "confirmed",
    Details = paste0(
      "CSF exact rows=1; plasma exact rows=1; symbol-level ambiguity=",
      ambiguity,
      "; CSF symbol OlinkIDs=", paste(csf_symbol_oids, collapse = "|"),
      "; plasma symbol OlinkIDs=", paste(plasma_symbol_oids, collapse = "|")
    )
  )
}

# --------------------------- Paired target values -----------------------------

csf_values <- load_target_values(
  csf_values_file, "CSF", targets$OlinkID, participants$PATNO
)
plasma_values <- load_target_values(
  plasma_values_file, "Plasma", targets$OlinkID, participants$PATNO
)

paired <- merge(
  csf_values, plasma_values,
  by = c("PATNO", "OlinkID"), all = TRUE, sort = FALSE
)
paired <- merge(paired, targets, by = "OlinkID", all.x = TRUE, sort = FALSE)
paired <- merge(paired, participants, by = "PATNO", all.x = TRUE, sort = FALSE)

if (anyNA(paired$Protein) || anyNA(paired$FINAL_GROUP)) {
  stop("An assay or participant failed exact locked matching.")
}
if (uniqueN(paired, by = c("PATNO", "OlinkID")) != nrow(paired)) {
  stop("Paired table contains duplicated PATNO x OlinkID rows.")
}

# Original LRRK2-PD subgroup correlations used for the final 11-protein update.
participant_subset <- participants[FINAL_GROUP == "LRRK2_PD"]
results <- rbindlist(lapply(seq_len(nrow(targets)), function(i) {
  oid <- targets$OlinkID[i]
  z <- paired[OlinkID == oid & PATNO %in% participant_subset$PATNO,
              .(PATNO, CSF_NPX, Plasma_NPX)]
  z <- merge(participant_subset[, .(PATNO, FINAL_GROUP, ANALYSIS_AGE, SEX)],
             z, by="PATNO", all.x=TRUE, sort=FALSE)
  partial_correlation(z, ~ ANALYSIS_AGE + SEX, "LRRK2_PD",
                      targets$Protein[i], oid)$result
}))
dir.create(base_output_dir, recursive=TRUE, showWarnings=FALSE)
fwrite(results, file.path(base_output_dir, "PROJECT314_CSF_PLASMA_PARTIAL_CORRELATIONS_11_PROTEINS.csv"))
