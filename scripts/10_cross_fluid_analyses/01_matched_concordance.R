#!/usr/bin/env Rscript
# ============================================================
# PPMI Project 314
# Primary baseline CSF-plasma concordance analysis
#
# This script uses locked analysis-ready data only. It does not
# rebuild cohorts, repeat QC, or modify source files.
# ============================================================

required_packages <- c(
  "arrow", "data.table", "limma", "statmod", "fgsea", "msigdbr",
  "AnnotationDbi", "org.Hs.eg.db"
)

missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1L), quietly = TRUE)
]

if (length(missing_packages)) {
  stop(
    "Missing required R package(s): ",
    paste(missing_packages, collapse = ", "),
    "\nInstall CRAN packages with install.packages() and Bioconductor packages with BiocManager::install()."
  )
}

suppressPackageStartupMessages({
  library(arrow)
  library(data.table)
  library(limma)
  library(fgsea)
  library(msigdbr)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
})

options(stringsAsFactors = FALSE)

# ------------------------------------------------------------
# 1. Locked files and output directory
# ------------------------------------------------------------

downloads_dir <- "work"

mapping_file <- file.path(
  downloads_dir,
  "01_PROJECT314_BASELINE_GROUP_MAPPING_CURATED_GENETIC_20260920.csv"
)

csf_participants_file <- file.path(
  downloads_dir,
  "PROJECT314_CSF_BASELINE_PARTICIPANTS_CURATED_GENETIC_20260920.csv"
)
csf_assays_file <- file.path(downloads_dir, "PROJECT314_CSF_BASELINE_ASSAYS.csv")
csf_values_file <- file.path(downloads_dir, "PROJECT314_CSF_BASELINE_VALUES.parquet")

plasma_dir <- file.path(
  downloads_dir,
  "PROJECT314_PLASMA_BASELINE_ANALYSIS_READY_20260922_v3"
)
plasma_participants_file <- file.path(
  plasma_dir, "PROJECT314_PLASMA_BASELINE_PARTICIPANTS.csv"
)
plasma_assays_file <- file.path(plasma_dir, "PROJECT314_PLASMA_BASELINE_ASSAYS.csv")
plasma_values_file <- file.path(plasma_dir, "PROJECT314_PLASMA_BASELINE_VALUES.parquet")

input_files <- c(
  mapping_file, csf_participants_file, csf_assays_file, csf_values_file,
  plasma_participants_file, plasma_assays_file, plasma_values_file
)

if (!all(file.exists(input_files))) {
  stop(
    "Missing required input file(s):\n",
    paste(input_files[!file.exists(input_files)], collapse = "\n")
  )
}

base_output_dir <- file.path(
  downloads_dir,
  "PROJECT314_PRIMARY_CSF_PLASMA_CONCORDANCE_20260923_v3"
)

next_available_dir <- function(path) {
  if (!dir.exists(path) && !dir.exists(paste0(path, "_INCOMPLETE"))) return(path)
  i <- 2L
  repeat {
    candidate <- paste0(path, "_v", i)
    if (!dir.exists(candidate) && !dir.exists(paste0(candidate, "_INCOMPLETE"))) {
      return(candidate)
    }
    i <- i + 1L
  }
}

output_dir <- next_available_dir(base_output_dir)
work_dir <- paste0(output_dir, "_INCOMPLETE")

if (dir.exists(work_dir)) {
  stop("Incomplete work directory already exists: ", work_dir)
}
dir.create(work_dir, recursive = TRUE, showWarnings = FALSE)

script_source <- "scripts/10_cross_fluid_analyses/01_matched_concordance.R"

# ------------------------------------------------------------
# 2. Helpers
# ------------------------------------------------------------

normalize_patno <- function(x) {
  y <- trimws(as.character(x))
  y <- sub("\\.0+$", "", y)
  y[y %in% c("", "NA", "NaN", "NULL")] <- NA_character_
  y
}

as_flag <- function(x) {
  if (is.logical(x)) return(replace(x, is.na(x), FALSE))
  y <- toupper(trimws(as.character(x)))
  y %in% c("TRUE", "T", "1", "YES", "Y")
}

assert_columns <- function(x, columns, label) {
  missing <- setdiff(columns, names(x))
  if (length(missing)) {
    stop(label, " is missing column(s): ", paste(missing, collapse = ", "))
  }
}

safe_p_adjust <- function(p) {
  out <- rep(NA_real_, length(p))
  ok <- is.finite(p)
  out[ok] <- p.adjust(p[ok], method = "BH")
  out
}

collapse_names <- function(x) {
  x <- unique(as.character(x[!is.na(x) & nzchar(x)]))
  if (!length(x)) "None" else paste(x, collapse = "; ")
}

md_table <- function(x, digits = 4L) {
  x <- as.data.table(copy(x))
  if (!nrow(x)) return("No rows.")
  for (j in names(x)) {
    if (is.numeric(x[[j]])) {
      x[[j]] <- ifelse(
        is.na(x[[j]]), "",
        format(signif(x[[j]], digits), scientific = FALSE, trim = TRUE)
      )
    } else {
      x[[j]] <- gsub("\\|", "/", as.character(x[[j]]))
      x[[j]][is.na(x[[j]])] <- ""
    }
  }
  header <- paste0("| ", paste(names(x), collapse = " | "), " |")
  divider <- paste0("| ", paste(rep("---", ncol(x)), collapse = " | "), " |")
  rows <- apply(x, 1L, function(z) paste0("| ", paste(z, collapse = " | "), " |"))
  paste(c(header, divider, rows), collapse = "\n")
}

prefix_columns <- function(x, prefix, except = "OlinkID") {
  x <- copy(x)
  old <- setdiff(names(x), except)
  setnames(x, old, paste0(prefix, old))
  x
}

# ------------------------------------------------------------
# 3. Locked matched participants
# ------------------------------------------------------------

target_groups <- c(
  "Healthy_Control", "Sporadic_PD", "LRRK2_PD", "LRRK2_Prodromal"
)

expected_matched_counts <- data.table(
  FINAL_GROUP = target_groups,
  expected_N = c(71L, 351L, 52L, 113L)
)

mapping <- fread(mapping_file)
csf_participants <- fread(csf_participants_file)
plasma_participants <- fread(plasma_participants_file)

assert_columns(
  mapping,
  c("PATNO", "FINAL_GROUP", "ANALYSIS_AGE", "SEX", "PRIMARY_SAMPLE_ELIGIBLE"),
  "Locked mapping"
)
assert_columns(
  csf_participants,
  c("PATNO", "FINAL_GROUP", "PRIMARY_SAMPLE_ELIGIBLE"),
  "CSF participant table"
)
assert_columns(
  plasma_participants,
  c("PATNO", "FINAL_GROUP", "PRIMARY_SAMPLE_ELIGIBLE"),
  "Plasma participant table"
)

for (x in list(mapping, csf_participants, plasma_participants)) {
  if (anyNA(normalize_patno(x$PATNO))) stop("Missing PATNO in a participant table.")
}

mapping[, PATNO := normalize_patno(PATNO)]
csf_participants[, PATNO := normalize_patno(PATNO)]
plasma_participants[, PATNO := normalize_patno(PATNO)]

if (anyDuplicated(mapping$PATNO)) stop("Duplicated PATNO in locked mapping.")
if (anyDuplicated(csf_participants$PATNO)) stop("Duplicated PATNO in CSF participants.")
if (anyDuplicated(plasma_participants$PATNO)) stop("Duplicated PATNO in plasma participants.")

mapping[, PRIMARY_SAMPLE_ELIGIBLE := as_flag(PRIMARY_SAMPLE_ELIGIBLE)]
csf_participants[, PRIMARY_SAMPLE_ELIGIBLE := as_flag(PRIMARY_SAMPLE_ELIGIBLE)]
plasma_participants[, PRIMARY_SAMPLE_ELIGIBLE := as_flag(PRIMARY_SAMPLE_ELIGIBLE)]

eligible_csf_ids <- csf_participants[
  PRIMARY_SAMPLE_ELIGIBLE & FINAL_GROUP %chin% target_groups,
  PATNO
]
eligible_plasma_ids <- plasma_participants[
  PRIMARY_SAMPLE_ELIGIBLE & FINAL_GROUP %chin% target_groups,
  PATNO
]

matched_participants <- mapping[
  PRIMARY_SAMPLE_ELIGIBLE &
    FINAL_GROUP %chin% target_groups &
    PATNO %chin% eligible_csf_ids &
    PATNO %chin% eligible_plasma_ids,
  .(
    PATNO,
    FINAL_GROUP,
    ANALYSIS_AGE = as.numeric(ANALYSIS_AGE),
    SEX = as.character(SEX)
  )
]

if (anyNA(matched_participants$ANALYSIS_AGE) || anyNA(matched_participants$SEX)) {
  stop("Matched participants have missing baseline age or sex.")
}

if (anyDuplicated(matched_participants$PATNO)) {
  stop("Matched cohort contains duplicated PATNO.")
}

group_overlap_check <- matched_participants[, uniqueN(FINAL_GROUP), by = PATNO]
if (any(group_overlap_check$V1 != 1L)) stop("Matched groups are not mutually exclusive.")

matched_counts <- matched_participants[, .(matched_N = uniqueN(PATNO)), by = FINAL_GROUP]
matched_counts <- merge(
  expected_matched_counts,
  matched_counts,
  by = "FINAL_GROUP",
  all.x = TRUE,
  sort = FALSE
)
matched_counts[is.na(matched_N), matched_N := 0L]

if (any(matched_counts$matched_N != matched_counts$expected_N)) {
  stop(
    "Matched participant counts do not reproduce expectations:\n",
    paste(capture.output(print(matched_counts)), collapse = "\n")
  )
}

setorder(matched_participants, PATNO)
matched_ids <- matched_participants$PATNO

# ------------------------------------------------------------
# 4. Exact shared OlinkIDs and compact matrices
# ------------------------------------------------------------

csf_assays <- fread(csf_assays_file)
plasma_assays <- fread(plasma_assays_file)

assert_columns(csf_assays, c("OlinkID", "Assay", "UniProt", "Panel"), "CSF assays")
assert_columns(plasma_assays, c("OlinkID", "Assay", "UniProt", "Panel"), "Plasma assays")

csf_assays[, OlinkID := trimws(as.character(OlinkID))]
plasma_assays[, OlinkID := trimws(as.character(OlinkID))]

if (anyDuplicated(csf_assays$OlinkID)) stop("Duplicated OlinkID in CSF assay table.")
if (anyDuplicated(plasma_assays$OlinkID)) stop("Duplicated OlinkID in plasma assay table.")

shared_olinkids <- sort(intersect(csf_assays$OlinkID, plasma_assays$OlinkID))
if (!length(shared_olinkids)) stop("No exact shared OlinkIDs between CSF and plasma.")

assay_metadata <- merge(
  csf_assays[, .(
    OlinkID,
    Assay_CSF = as.character(Assay),
    UniProt_CSF = as.character(UniProt),
    Panel_CSF = as.character(Panel)
  )],
  plasma_assays[, .(
    OlinkID,
    Assay_Plasma = as.character(Assay),
    UniProt_Plasma = as.character(UniProt),
    Panel_Plasma = as.character(Panel)
  )],
  by = "OlinkID",
  all = FALSE,
  sort = FALSE
)

assay_metadata[, Assay := fifelse(
  !is.na(Assay_CSF) & nzchar(Assay_CSF), Assay_CSF, Assay_Plasma
)]
assay_metadata[, UniProt := fifelse(
  !is.na(UniProt_CSF) & nzchar(UniProt_CSF), UniProt_CSF, UniProt_Plasma
)]

load_fluid_matrices <- function(values_file, fluid_label) {
  ds <- open_dataset(values_file, format = "parquet")
  required <- c("PATNO", "OlinkID", "NPX_PRIMARY", "ABOVE_LOD_PRIMARY")
  missing <- setdiff(required, names(ds))
  if (length(missing)) {
    stop(fluid_label, " values are missing: ", paste(missing, collapse = ", "))
  }

  z <- ds |>
    dplyr::filter(PATNO %in% matched_ids, OlinkID %in% shared_olinkids) |>
    dplyr::select(PATNO, OlinkID, NPX_PRIMARY, ABOVE_LOD_PRIMARY) |>
    dplyr::collect() |>
    as.data.table()

  z[, PATNO := normalize_patno(PATNO)]
  z[, OlinkID := trimws(as.character(OlinkID))]
  z[, NPX_PRIMARY := as.numeric(NPX_PRIMARY)]
  z[, ABOVE_LOD_PRIMARY := as_flag(ABOVE_LOD_PRIMARY)]

  if (uniqueN(z, by = c("PATNO", "OlinkID")) != nrow(z)) {
    stop("Duplicated PATNO x OlinkID rows in ", fluid_label, " values.")
  }

  missing_participants <- setdiff(matched_ids, unique(z$PATNO))
  if (length(missing_participants)) {
    stop(fluid_label, " lacks values for matched participant(s).")
  }

  npX <- matrix(
    NA_real_,
    nrow = length(shared_olinkids),
    ncol = length(matched_ids),
    dimnames = list(shared_olinkids, matched_ids)
  )
  above <- matrix(
    FALSE,
    nrow = length(shared_olinkids),
    ncol = length(matched_ids),
    dimnames = list(shared_olinkids, matched_ids)
  )

  idx <- cbind(match(z$OlinkID, shared_olinkids), match(z$PATNO, matched_ids))
  npX[idx] <- z$NPX_PRIMARY
  above[idx] <- z$ABOVE_LOD_PRIMARY

  rm(z, idx)
  invisible(gc())

  list(NPX = npX, ABOVE_LOD = above)
}

csf_matrix <- load_fluid_matrices(csf_values_file, "CSF")
plasma_matrix <- load_fluid_matrices(plasma_values_file, "Plasma")

if (!identical(dimnames(csf_matrix$NPX), dimnames(plasma_matrix$NPX))) {
  stop("CSF and plasma matrices are not aligned by exact PATNO and OlinkID.")
}

# Some OlinkIDs can exist in both assay manifests but have no usable
# NPX_PRIMARY value among the matched participants in one fluid. They cannot
# pass contrast-level eligibility and are removed here without removing any
# participant.
usable_in_both_fluids <-
  rowSums(!is.na(csf_matrix$NPX)) > 0L &
  rowSums(!is.na(plasma_matrix$NPX)) > 0L

if (!any(usable_in_both_fluids)) {
  stop("No exact shared OlinkID has usable NPX_PRIMARY data in both fluids.")
}

dropped_no_usable_value <- rownames(csf_matrix$NPX)[!usable_in_both_fluids]

csf_matrix$NPX <- csf_matrix$NPX[usable_in_both_fluids, , drop = FALSE]
csf_matrix$ABOVE_LOD <- csf_matrix$ABOVE_LOD[usable_in_both_fluids, , drop = FALSE]
plasma_matrix$NPX <- plasma_matrix$NPX[usable_in_both_fluids, , drop = FALSE]
plasma_matrix$ABOVE_LOD <- plasma_matrix$ABOVE_LOD[usable_in_both_fluids, , drop = FALSE]

shared_olinkids <- rownames(csf_matrix$NPX)
assay_metadata <- assay_metadata[OlinkID %chin% shared_olinkids]

# ------------------------------------------------------------
# 5. Matched differential models
# ------------------------------------------------------------

contrast_definitions <- list(
  LRRK2_PD_vs_Healthy_Control = c("LRRK2_PD", "Healthy_Control"),
  LRRK2_PD_vs_Sporadic_PD = c("LRRK2_PD", "Sporadic_PD"),
  LRRK2_Prodromal_vs_Healthy_Control = c("LRRK2_Prodromal", "Healthy_Control"),
  LRRK2_Prodromal_vs_LRRK2_PD = c("LRRK2_Prodromal", "LRRK2_PD")
)

calculate_eligibility <- function(NPX, ABOVE_LOD, test_ids, ref_ids) {
  nn_test <- rowMeans(!is.na(NPX[, test_ids, drop = FALSE]))
  nn_ref <- rowMeans(!is.na(NPX[, ref_ids, drop = FALSE]))
  lod_test <- rowSums(ABOVE_LOD[, test_ids, drop = FALSE] == TRUE, na.rm = TRUE) /
    length(test_ids)
  lod_ref <- rowSums(ABOVE_LOD[, ref_ids, drop = FALSE] == TRUE, na.rm = TRUE) /
    length(ref_ids)

  data.table(
    OlinkID = rownames(NPX),
    percent_nonmissing_test = 100 * nn_test,
    percent_nonmissing_ref = 100 * nn_ref,
    percent_above_LOD_test = 100 * lod_test,
    percent_above_LOD_ref = 100 * lod_ref,
    eligible = nn_test >= 0.80 & nn_ref >= 0.80 &
      (lod_test >= 0.50 | lod_ref >= 0.50)
  )
}

run_limma_fluid <- function(
  NPX, eligibility, common_eligible, cohort, contrast_name,
  group_1, group_0, fluid
) {
  cohort <- copy(cohort)
  cohort <- cohort[match(c(
    cohort[FINAL_GROUP == group_0, PATNO],
    cohort[FINAL_GROUP == group_1, PATNO]
  ), PATNO)]

  cohort[, GROUP := factor(FINAL_GROUP, levels = c(group_0, group_1))]
  cohort[, SEX := factor(SEX)]

  if (anyNA(cohort[, .(ANALYSIS_AGE, SEX)])) {
    stop("Missing covariate in ", contrast_name)
  }

  design <- model.matrix(~ GROUP + ANALYSIS_AGE + SEX, data = cohort)
  if (qr(design)$rank != ncol(design)) {
    stop("Non-full-rank design for ", fluid, " / ", contrast_name)
  }

  coefficient <- grep("^GROUP", colnames(design), value = TRUE)
  if (length(coefficient) != 1L) stop("Group coefficient could not be identified.")

  expression <- NPX[common_eligible, cohort$PATNO, drop = FALSE]
  fit <- eBayes(lmFit(expression, design), robust = TRUE)

  result <- as.data.table(
    topTable(
      fit,
      coef = coefficient,
      number = Inf,
      sort.by = "none",
      adjust.method = "none",
      confint = TRUE
    ),
    keep.rownames = "OlinkID"
  )

  setnames(
    result,
    old = c("logFC", "CI.L", "CI.R", "AveExpr", "t", "P.Value", "B"),
    new = c(
      "log2FC", "CI95_low", "CI95_high", "average_NPX",
      "moderated_t", "raw_P", "B_statistic"
    ),
    skip_absent = TRUE
  )
  result[, adj.P.Val := NULL]
  result[, BH_FDR := p.adjust(raw_P, method = "BH")]

  quality <- eligibility[OlinkID %chin% common_eligible]
  result <- merge(result, quality, by = "OlinkID", all.x = TRUE, sort = FALSE)
  result[, `:=`(
    contrast = contrast_name,
    fluid = fluid,
    group_1 = group_1,
    group_0 = group_0,
    N_group_1 = cohort[FINAL_GROUP == group_1, uniqueN(PATNO)],
    N_group_0 = cohort[FINAL_GROUP == group_0, uniqueN(PATNO)],
    effect_definition = paste(group_1, "minus", group_0),
    direction = fifelse(
      log2FC > 0,
      paste0("Higher_in_", group_1),
      fifelse(log2FC < 0, paste0("Higher_in_", group_0), "No_direction")
    )
  )]
  setorder(result, BH_FDR, raw_P)
  result[, rank_within_fluid_contrast := seq_len(.N)]
  result
}

all_differential <- list()
effect_concordance <- list()

target_proteins <- data.table(
  Assay_target = c(
    "ITGB2", "TLR3", "GPNMB", "GPX1", "TMEM106A", "PRL",
    "CHIT1", "OLR1", "DDC", "AOC3", "AGER"
  ),
  OlinkID = c(
    "OID45166", "OID44327", "OID44692", "OID44693", "OID44329",
    "OID44871", "OID45071", "OID44826", "OID44598", "OID45308",
    "OID44451"
  )
)

for (contrast_name in names(contrast_definitions)) {
  group_1 <- contrast_definitions[[contrast_name]][[1L]]
  group_0 <- contrast_definitions[[contrast_name]][[2L]]

  cohort <- matched_participants[FINAL_GROUP %chin% c(group_1, group_0)]
  test_ids <- cohort[FINAL_GROUP == group_1, PATNO]
  ref_ids <- cohort[FINAL_GROUP == group_0, PATNO]

  if (length(intersect(test_ids, ref_ids))) stop("Overlapping contrast groups.")

  csf_eligibility <- calculate_eligibility(
    csf_matrix$NPX, csf_matrix$ABOVE_LOD, test_ids, ref_ids
  )
  plasma_eligibility <- calculate_eligibility(
    plasma_matrix$NPX, plasma_matrix$ABOVE_LOD, test_ids, ref_ids
  )

  common_eligible <- intersect(
    csf_eligibility[eligible == TRUE, OlinkID],
    plasma_eligibility[eligible == TRUE, OlinkID]
  )

  if (!length(common_eligible)) stop("No common eligible assay in ", contrast_name)

  csf_result <- run_limma_fluid(
    csf_matrix$NPX, csf_eligibility, common_eligible, cohort,
    contrast_name, group_1, group_0, "CSF"
  )
  plasma_result <- run_limma_fluid(
    plasma_matrix$NPX, plasma_eligibility, common_eligible, cohort,
    contrast_name, group_1, group_0, "Plasma"
  )

  if (!setequal(csf_result$OlinkID, plasma_result$OlinkID)) {
    stop("CSF and plasma tested-assay sets differ in ", contrast_name)
  }

  all_differential[[paste0(contrast_name, "__CSF")]] <- csf_result
  all_differential[[paste0(contrast_name, "__Plasma")]] <- plasma_result

  combined <- merge(
    prefix_columns(csf_result, "CSF_"),
    prefix_columns(plasma_result, "Plasma_"),
    by = "OlinkID",
    all = FALSE,
    sort = FALSE
  )
  combined <- merge(combined, assay_metadata, by = "OlinkID", all.x = TRUE, sort = FALSE)
  combined <- merge(combined, target_proteins, by = "OlinkID", all.x = TRUE, sort = FALSE)

  combined[, same_direction :=
    sign(CSF_log2FC) == sign(Plasma_log2FC) & sign(CSF_log2FC) != 0]
  combined[, replication_class := fcase(
    CSF_BH_FDR < 0.05 & Plasma_BH_FDR < 0.05 & same_direction,
    "FDR_both_directionally_concordant",
    CSF_BH_FDR < 0.05 & Plasma_BH_FDR < 0.05 & !same_direction,
    "FDR_both_directionally_discordant",
    CSF_BH_FDR < 0.05 & Plasma_BH_FDR >= 0.05 &
      Plasma_raw_P < 0.05 & same_direction,
    "CSF_FDR_only_Plasma_nominal_concordant",
    Plasma_BH_FDR < 0.05 & CSF_BH_FDR >= 0.05 &
      CSF_raw_P < 0.05 & same_direction,
    "Plasma_FDR_only_CSF_nominal_concordant",
    default = "Other"
  )]

  combined[, contrast := contrast_name]
  all_differential[[paste0(contrast_name, "__Combined")]] <- combined

  pearson_test <- cor.test(combined$CSF_log2FC, combined$Plasma_log2FC, method = "pearson")
  spearman_test <- suppressWarnings(
    cor.test(combined$CSF_log2FC, combined$Plasma_log2FC, method = "spearman", exact = FALSE)
  )

  effect_concordance[[contrast_name]] <- data.table(
    contrast = contrast_name,
    group_1 = group_1,
    group_0 = group_0,
    N_group_1 = length(test_ids),
    N_group_0 = length(ref_ids),
    common_eligible_assays = nrow(combined),
    Pearson_log2FC = unname(pearson_test$estimate),
    Pearson_P = pearson_test$p.value,
    Spearman_log2FC = unname(spearman_test$estimate),
    Spearman_P = spearman_test$p.value,
    same_direction_N = sum(combined$same_direction),
    same_direction_percent = 100 * mean(combined$same_direction),
    FDR_both_concordant = sum(
      combined$replication_class == "FDR_both_directionally_concordant"
    ),
    FDR_both_discordant = sum(
      combined$replication_class == "FDR_both_directionally_discordant"
    ),
    proteins_FDR_both_concordant = collapse_names(
      combined[replication_class == "FDR_both_directionally_concordant", Assay]
    ),
    proteins_FDR_both_discordant = collapse_names(
      combined[replication_class == "FDR_both_directionally_discordant", Assay]
    ),
    proteins_CSF_FDR_Plasma_nominal = collapse_names(
      combined[replication_class == "CSF_FDR_only_Plasma_nominal_concordant", Assay]
    ),
    proteins_Plasma_FDR_CSF_nominal = collapse_names(
      combined[replication_class == "Plasma_FDR_only_CSF_nominal_concordant", Assay]
    )
  )
}

differential_all <- rbindlist(
  all_differential[grepl("__Combined$", names(all_differential))],
  use.names = TRUE,
  fill = TRUE
)
effect_profile_summary <- rbindlist(effect_concordance, use.names = TRUE, fill = TRUE)

# ------------------------------------------------------------
# 6. Paired participant-level residual correlations
# ------------------------------------------------------------

correlation_statistics <- function(x, y) {
  n <- length(x)
  if (n < 4L || sd(x) == 0 || sd(y) == 0) {
    return(list(r = NA_real_, low = NA_real_, high = NA_real_, p = NA_real_))
  }
  r <- cor(x, y, method = "pearson")
  if (!is.finite(r)) {
    return(list(r = NA_real_, low = NA_real_, high = NA_real_, p = NA_real_))
  }
  r_for_ci <- max(min(r, 0.999999), -0.999999)
  z <- atanh(r_for_ci)
  se <- 1 / sqrt(n - 3)
  ci <- tanh(z + c(-1, 1) * qnorm(0.975) * se)
  t_value <- r * sqrt((n - 2) / max(1 - r^2, .Machine$double.eps))
  p <- 2 * pt(-abs(t_value), df = n - 2)
  list(r = r, low = ci[[1L]], high = ci[[2L]], p = p)
}

residual_correlation <- function(
  csf_values, plasma_values, participant_data,
  include_group = TRUE, minimum_pairs = 30L
) {
  ok <- is.finite(csf_values) & is.finite(plasma_values) &
    complete.cases(participant_data[, .(ANALYSIS_AGE, SEX, FINAL_GROUP)])

  d <- participant_data[ok]
  x <- csf_values[ok]
  y <- plasma_values[ok]

  if (length(x) < minimum_pairs) {
    return(data.table(
      N_complete_pairs = length(x), Pearson_r = NA_real_,
      Pearson_CI_low = NA_real_, Pearson_CI_high = NA_real_,
      Pearson_P = NA_real_, Spearman_rho = NA_real_, Spearman_P = NA_real_,
      model_full_rank = FALSE
    ))
  }

  d[, SEX := factor(SEX)]
  if (include_group) d[, FINAL_GROUP := factor(FINAL_GROUP)]
  design <- if (include_group) {
    model.matrix(~ ANALYSIS_AGE + SEX + FINAL_GROUP, data = d)
  } else {
    model.matrix(~ ANALYSIS_AGE + SEX, data = d)
  }

  if (qr(design)$rank != ncol(design)) {
    return(data.table(
      N_complete_pairs = length(x), Pearson_r = NA_real_,
      Pearson_CI_low = NA_real_, Pearson_CI_high = NA_real_,
      Pearson_P = NA_real_, Spearman_rho = NA_real_, Spearman_P = NA_real_,
      model_full_rank = FALSE
    ))
  }

  csf_residual <- lm.fit(design, x)$residuals
  plasma_residual <- lm.fit(design, y)$residuals
  pearson <- correlation_statistics(csf_residual, plasma_residual)
  spearman <- suppressWarnings(
    cor.test(csf_residual, plasma_residual, method = "spearman", exact = FALSE)
  )

  data.table(
    N_complete_pairs = length(x),
    Pearson_r = pearson$r,
    Pearson_CI_low = pearson$low,
    Pearson_CI_high = pearson$high,
    Pearson_P = pearson$p,
    Spearman_rho = unname(spearman$estimate),
    Spearman_P = spearman$p.value,
    model_full_rank = TRUE
  )
}

participant_order <- matched_participants[match(matched_ids, PATNO)]

all_assay_correlations <- rbindlist(lapply(shared_olinkids, function(oid) {
  z <- residual_correlation(
    csf_matrix$NPX[oid, ],
    plasma_matrix$NPX[oid, ],
    participant_order,
    include_group = TRUE,
    minimum_pairs = 30L
  )
  z[, `:=`(
    OlinkID = oid,
    correlation_family = "All_matched_groups_age_sex_group_residualized",
    prespecified = oid %chin% target_proteins$OlinkID
  )]
  z
}), use.names = TRUE, fill = TRUE)

all_assay_correlations[, BH_FDR_all_assays_Pearson := safe_p_adjust(Pearson_P)]
all_assay_correlations[, BH_FDR_all_assays_Spearman := safe_p_adjust(Spearman_P)]
all_assay_correlations[, `:=`(
  BH_FDR_prespecified_Pearson = NA_real_,
  BH_FDR_prespecified_Spearman = NA_real_
)]

target_index <- which(all_assay_correlations$prespecified)
all_assay_correlations[target_index, BH_FDR_prespecified_Pearson :=
  safe_p_adjust(Pearson_P)]
all_assay_correlations[target_index, BH_FDR_prespecified_Spearman :=
  safe_p_adjust(Spearman_P)]

group_target_correlations <- rbindlist(lapply(target_groups, function(group_name) {
  group_ids <- participant_order[FINAL_GROUP == group_name, PATNO]
  group_columns <- match(group_ids, matched_ids)
  group_participants <- participant_order[match(group_ids, PATNO)]

  rbindlist(lapply(target_proteins$OlinkID, function(oid) {
    z <- residual_correlation(
      csf_matrix$NPX[oid, group_columns],
      plasma_matrix$NPX[oid, group_columns],
      group_participants,
      include_group = FALSE,
      minimum_pairs = 15L
    )
    z[, `:=`(
      OlinkID = oid,
      correlation_family = paste0(group_name, "_age_sex_residualized"),
      prespecified = TRUE,
      BH_FDR_all_assays_Pearson = NA_real_,
      BH_FDR_all_assays_Spearman = NA_real_
    )]
    z
  }), use.names = TRUE, fill = TRUE)
}), use.names = TRUE, fill = TRUE)

group_target_correlations[, BH_FDR_prespecified_Pearson :=
  safe_p_adjust(Pearson_P), by = correlation_family]
group_target_correlations[, BH_FDR_prespecified_Spearman :=
  safe_p_adjust(Spearman_P), by = correlation_family]

paired_correlations <- rbindlist(
  list(all_assay_correlations, group_target_correlations),
  use.names = TRUE,
  fill = TRUE
)
paired_correlations <- merge(
  paired_correlations,
  assay_metadata[, .(OlinkID, Assay, Assay_CSF, Assay_Plasma, UniProt)],
  by = "OlinkID",
  all.x = TRUE,
  sort = FALSE
)
paired_correlations <- merge(
  paired_correlations,
  target_proteins,
  by = "OlinkID",
  all.x = TRUE,
  sort = FALSE
)

# ------------------------------------------------------------
# 7. GSEA mapping
# ------------------------------------------------------------

split_uniprot <- function(x) {
  if (is.na(x) || !nzchar(trimws(x))) return(character())
  y <- trimws(unlist(strsplit(x, "[;,[:space:]]+")))
  y <- sub("-\\d+$", "", y)
  unique(y[nzchar(y)])
}

used_assays <- unique(
  assay_metadata[OlinkID %chin% unique(differential_all$OlinkID),
                 .(OlinkID, Assay, UniProt)]
)

all_uniprot <- unique(unlist(lapply(used_assays$UniProt, split_uniprot)))
uniprot_map <- suppressMessages(as.data.table(AnnotationDbi::select(
  org.Hs.eg.db::org.Hs.eg.db,
  keys = all_uniprot,
  keytype = "UNIPROT",
  columns = c("ENTREZID", "SYMBOL")
)))
uniprot_map <- unique(uniprot_map[
  !is.na(ENTREZID) & !is.na(SYMBOL),
  .(
    UNIPROT = as.character(UNIPROT),
    ENTREZID = as.character(ENTREZID),
    SYMBOL = toupper(as.character(SYMBOL))
  )
])

assay_symbols <- unique(toupper(trimws(used_assays$Assay)))
assay_symbols <- assay_symbols[!is.na(assay_symbols) & nzchar(assay_symbols)]
symbol_map <- suppressMessages(as.data.table(AnnotationDbi::select(
  org.Hs.eg.db::org.Hs.eg.db,
  keys = assay_symbols,
  keytype = "SYMBOL",
  columns = c("ENTREZID", "SYMBOL")
)))
symbol_map <- unique(symbol_map[
  !is.na(ENTREZID) & !is.na(SYMBOL),
  .(
    QUERY_SYMBOL = toupper(as.character(SYMBOL)),
    ENTREZID = as.character(ENTREZID),
    SYMBOL = toupper(as.character(SYMBOL))
  )
])

map_one_assay <- function(oid, assay, uniprot) {
  assay_key <- toupper(trimws(assay))
  tokens <- split_uniprot(uniprot)
  candidates <- unique(uniprot_map[UNIPROT %chin% tokens, .(ENTREZID, SYMBOL)])

  if (nrow(candidates) == 1L) {
    return(data.table(
      OlinkID = oid,
      ENTREZID = candidates$ENTREZID,
      GENE_SYMBOL = candidates$SYMBOL,
      mapping_status = "mapped_uniprot"
    ))
  }
  if (nrow(candidates) > 1L) {
    matched <- candidates[SYMBOL == assay_key]
    if (nrow(matched) == 1L) {
      return(data.table(
        OlinkID = oid,
        ENTREZID = matched$ENTREZID,
        GENE_SYMBOL = matched$SYMBOL,
        mapping_status = "mapped_uniprot_assay_resolved"
      ))
    }
    return(data.table(
      OlinkID = oid, ENTREZID = NA_character_, GENE_SYMBOL = NA_character_,
      mapping_status = "ambiguous_uniprot"
    ))
  }

  fallback <- unique(symbol_map[QUERY_SYMBOL == assay_key, .(ENTREZID, SYMBOL)])
  if (nrow(fallback) == 1L) {
    return(data.table(
      OlinkID = oid,
      ENTREZID = fallback$ENTREZID,
      GENE_SYMBOL = fallback$SYMBOL,
      mapping_status = "mapped_assay_symbol"
    ))
  }

  data.table(
    OlinkID = oid,
    ENTREZID = NA_character_,
    GENE_SYMBOL = NA_character_,
    mapping_status = ifelse(nrow(fallback) > 1L, "ambiguous_assay_symbol", "unmapped")
  )
}

gsea_mapping <- rbindlist(lapply(seq_len(nrow(used_assays)), function(i) {
  map_one_assay(
    used_assays$OlinkID[[i]],
    used_assays$Assay[[i]],
    used_assays$UniProt[[i]]
  )
}))

make_rank <- function(result) {
  z <- merge(
    result[, .(OlinkID, moderated_t)],
    gsea_mapping,
    by = "OlinkID",
    all.x = TRUE,
    sort = FALSE
  )
  z <- z[
    grepl("^mapped_", mapping_status) &
      !is.na(ENTREZID) &
      is.finite(moderated_t)
  ]

  ranked <- z[, .(
    GENE_SYMBOL = GENE_SYMBOL[[1L]],
    moderated_t = median(moderated_t, na.rm = TRUE),
    contributing_assays = uniqueN(OlinkID)
  ), by = ENTREZID]

  if (anyNA(ranked$moderated_t) || anyDuplicated(ranked$ENTREZID)) {
    stop("Invalid gene-level GSEA ranking.")
  }

  statistics <- ranked$moderated_t
  names(statistics) <- ranked$ENTREZID

  list(
    statistics = sort(statistics, decreasing = TRUE),
    symbols = setNames(ranked$GENE_SYMBOL, ranked$ENTREZID)
  )
}

get_msigdb <- function(collection, subcollection) {
  msig_formals <- names(formals(msigdbr::msigdbr))
  if ("collection" %in% msig_formals) {
    x <- msigdbr::msigdbr(
      db_species = "HS",
      species = "Homo sapiens",
      collection = collection,
      subcollection = subcollection
    )
  } else {
    x <- msigdbr::msigdbr(
      species = "Homo sapiens",
      category = collection,
      subcategory = subcollection
    )
  }
  as.data.table(x)
}

make_pathways <- function(msig_data) {
  gene_column <- if ("ncbi_gene" %in% names(msig_data)) {
    "ncbi_gene"
  } else if ("entrez_gene" %in% names(msig_data)) {
    "entrez_gene"
  } else {
    stop("No Entrez gene column found in msigdbr data.")
  }
  split(as.character(msig_data[[gene_column]]), msig_data$gs_name)
}

pathway_databases <- list(
  Reactome = make_pathways(get_msigdb("C2", "CP:REACTOME")),
  GO_BP = make_pathways(get_msigdb("C5", "GO:BP"))
)

run_gsea <- function(result, contrast_name, fluid, database_name, pathways) {
  ranking <- make_rank(result)
  set.seed(1355489862L)
  fg <- as.data.table(fgseaMultilevel(
    pathways = pathways,
    stats = ranking$statistics,
    minSize = 10L,
    maxSize = 500L,
    eps = 0,
    nPermSimple = 10000L,
    nproc = 1L
  ))

  if (!nrow(fg)) stop("No GSEA result for ", contrast_name, " / ", fluid)
  fg[, BH_FDR := safe_p_adjust(pval)]
  fg[, leading_edge_genes := vapply(leadingEdge, function(x) {
    y <- unname(ranking$symbols[as.character(x)])
    paste(unique(y[!is.na(y) & nzchar(y)]), collapse = ";")
  }, character(1L))]
  fg[, leadingEdge := NULL]
  setnames(
    fg,
    c("pathway", "ES", "pval", "size"),
    c("pathway_name", "enrichment_score", "nominal_P", "pathway_size")
  )
  fg[, `:=`(
    contrast = contrast_name,
    fluid = fluid,
    database = database_name,
    ranked_genes = length(ranking$statistics)
  )]
  fg
}

# ------------------------------------------------------------
# 8. Pathway concordance
# ------------------------------------------------------------

all_pathway_concordance <- list()
pathway_summary_list <- list()

for (contrast_name in names(contrast_definitions)) {
  csf_result <- all_differential[[paste0(contrast_name, "__CSF")]]
  plasma_result <- all_differential[[paste0(contrast_name, "__Plasma")]]

  for (database_name in names(pathway_databases)) {
    csf_gsea <- run_gsea(
      csf_result, contrast_name, "CSF", database_name,
      pathway_databases[[database_name]]
    )
    plasma_gsea <- run_gsea(
      plasma_result, contrast_name, "Plasma", database_name,
      pathway_databases[[database_name]]
    )

    csf_gsea <- prefix_columns(csf_gsea, "CSF_", except = "pathway_name")
    plasma_gsea <- prefix_columns(plasma_gsea, "Plasma_", except = "pathway_name")

    joined <- merge(
      csf_gsea,
      plasma_gsea,
      by = "pathway_name",
      all = TRUE,
      sort = FALSE
    )
    joined[, `:=`(
      contrast = contrast_name,
      database = database_name,
      valid_both = is.finite(CSF_NES) & is.finite(Plasma_NES) &
        is.finite(CSF_nominal_P) & is.finite(Plasma_nominal_P)
    )]
    joined[, same_NES_direction := valid_both &
      sign(CSF_NES) == sign(Plasma_NES) & sign(CSF_NES) != 0]
    joined[, pathway_class := fcase(
      !valid_both, "Invalid_or_missing_P",
      CSF_BH_FDR < 0.05 & Plasma_BH_FDR < 0.05 & same_NES_direction,
      "FDR_both_directionally_concordant",
      CSF_BH_FDR < 0.05 & Plasma_BH_FDR < 0.05 & !same_NES_direction,
      "FDR_both_directionally_discordant",
      CSF_BH_FDR < 0.05 & !(Plasma_BH_FDR < 0.05), "CSF_FDR_only",
      Plasma_BH_FDR < 0.05 & !(CSF_BH_FDR < 0.05), "Plasma_FDR_only",
      default = "Neither_FDR"
    )]

    valid <- joined[valid_both == TRUE]
    pearson <- cor.test(valid$CSF_NES, valid$Plasma_NES, method = "pearson")
    spearman <- suppressWarnings(
      cor.test(valid$CSF_NES, valid$Plasma_NES, method = "spearman", exact = FALSE)
    )

    joined[, `:=`(
      NES_Pearson_across_pathways = unname(pearson$estimate),
      NES_Pearson_P = pearson$p.value,
      NES_Spearman_across_pathways = unname(spearman$estimate),
      NES_Spearman_P = spearman$p.value
    )]

    key <- paste(contrast_name, database_name, sep = "__")
    all_pathway_concordance[[key]] <- joined
    pathway_summary_list[[key]] <- data.table(
      contrast = contrast_name,
      database = database_name,
      pathways_compared = nrow(valid),
      invalid_or_missing = nrow(joined) - nrow(valid),
      Pearson_NES = unname(pearson$estimate),
      Pearson_P = pearson$p.value,
      Spearman_NES = unname(spearman$estimate),
      Spearman_P = spearman$p.value,
      FDR_both_concordant = joined[
        pathway_class == "FDR_both_directionally_concordant", .N
      ],
      FDR_both_discordant = joined[
        pathway_class == "FDR_both_directionally_discordant", .N
      ],
      CSF_FDR_only = joined[pathway_class == "CSF_FDR_only", .N],
      Plasma_FDR_only = joined[pathway_class == "Plasma_FDR_only", .N],
      shared_concordant_pathways = collapse_names(
        joined[pathway_class == "FDR_both_directionally_concordant", pathway_name]
      )
    )
  }
}

pathway_concordance <- rbindlist(
  all_pathway_concordance,
  use.names = TRUE,
  fill = TRUE
)
pathway_summary <- rbindlist(pathway_summary_list, use.names = TRUE, fill = TRUE)

# ------------------------------------------------------------
# 9. Validation and concise outputs
# ------------------------------------------------------------

if (anyDuplicated(differential_all, by = c("contrast", "OlinkID"))) {
  stop("Duplicated contrast x OlinkID in differential output.")
}
if (!all(differential_all$CSF_group_1 == differential_all$Plasma_group_1) ||
    !all(differential_all$CSF_group_0 == differential_all$Plasma_group_0)) {
  stop("Fluid-specific contrast directions are inconsistent.")
}

differential_counts <- rbindlist(lapply(names(contrast_definitions), function(x) {
  z <- differential_all[contrast == x]
  data.table(
    contrast = x,
    common_assays_tested = nrow(z),
    CSF_FDR_lt_0_05 = sum(z$CSF_BH_FDR < 0.05, na.rm = TRUE),
    Plasma_FDR_lt_0_05 = sum(z$Plasma_BH_FDR < 0.05, na.rm = TRUE),
    replicated_FDR_same_direction = sum(
      z$replication_class == "FDR_both_directionally_concordant"
    )
  )
}))

overall_correlations <- paired_correlations[
  correlation_family == "All_matched_groups_age_sex_group_residualized" &
    is.finite(Pearson_r)
]

correlation_distribution <- data.table(
  assays_tested = nrow(overall_correlations),
  minimum_r = min(overall_correlations$Pearson_r),
  Q1_r = quantile(overall_correlations$Pearson_r, 0.25),
  median_r = median(overall_correlations$Pearson_r),
  Q3_r = quantile(overall_correlations$Pearson_r, 0.75),
  maximum_r = max(overall_correlations$Pearson_r),
  FDR_lt_0_05 = sum(
    overall_correlations$BH_FDR_all_assays_Pearson < 0.05,
    na.rm = TRUE
  )
)

strongest_positive <- overall_correlations[
  order(-Pearson_r),
  .(Assay, OlinkID, N_complete_pairs, Pearson_r, Pearson_P,
    BH_FDR_all_assays_Pearson)
][1:min(10L, .N)]

strongest_negative <- overall_correlations[
  order(Pearson_r),
  .(Assay, OlinkID, N_complete_pairs, Pearson_r, Pearson_P,
    BH_FDR_all_assays_Pearson)
][1:min(10L, .N)]

target_correlation_summary <- paired_correlations[
  prespecified == TRUE,
  .(
    correlation_family, Assay = fifelse(
      !is.na(Assay_target), Assay_target, Assay
    ),
    OlinkID, N_complete_pairs, Pearson_r, Pearson_CI_low,
    Pearson_CI_high, Pearson_P, BH_FDR_prespecified_Pearson,
    Spearman_rho, Spearman_P, BH_FDR_prespecified_Spearman
  )
]

summary_lines <- c(
  "# Project 314 Primary Baseline CSF-Plasma Concordance",
  "",
  paste0("- Run date: ", Sys.Date()),
  "- Locked analysis-ready CSF and plasma files were used without rebuilding QC.",
  "- Participants were paired at the baseline visit; same-day collection was not assumed.",
  "- All assay matching used exact OlinkID.",
  "- Positive differential effects represent higher NPX in the first-named group.",
  "- Correlations are cross-fluid associations and do not imply causation or transport.",
  "",
  "## Matched participants",
  "",
  md_table(matched_counts),
  "",
  "## Matched differential analyses",
  "",
  md_table(differential_counts),
  "",
  "## Effect-profile concordance",
  "",
  md_table(effect_profile_summary),
  "",
  "## Paired residual-correlation distribution",
  "",
  md_table(correlation_distribution),
  "",
  "### Strongest positive paired correlations",
  "",
  md_table(strongest_positive),
  "",
  "### Strongest negative paired correlations",
  "",
  md_table(strongest_negative),
  "",
  "### Prespecified proteins",
  "",
  md_table(target_correlation_summary),
  "",
  "## Pathway-level concordance",
  "",
  md_table(pathway_summary),
  "",
  "## Validation",
  "",
  paste0("- Exact shared OlinkIDs available before contrast eligibility: ", length(shared_olinkids)),
  paste0(
    "- Shared manifest OlinkIDs removed because one fluid had no usable matched NPX_PRIMARY: ",
    length(dropped_no_usable_value)
  ),
  "- CSF and plasma participant composition was identical within every contrast.",
  "- No duplicated participant-assay records were detected.",
  "- No imputation was used in differential or correlation analyses.",
  "- Eligibility was recalculated in each contrast and required passage in both fluids.",
  "- BH-FDR was calculated separately by fluid and contrast for differential models.",
  "- GSEA used complete moderated-t rankings, Reactome and GO-BP, nPermSimple=10000,",
  "  and separate BH-FDR by fluid, contrast and database.",
  "- Pathways with invalid or missing P values were excluded from interpretation."
)

fwrite(
  differential_all,
  file.path(work_dir, "PROJECT314_MATCHED_CSF_PLASMA_DIFFERENTIAL_RESULTS.csv"),
  na = ""
)
fwrite(
  effect_profile_summary,
  file.path(work_dir, "PROJECT314_EFFECT_PROFILE_CONCORDANCE.csv"),
  na = ""
)
fwrite(
  paired_correlations,
  file.path(work_dir, "PROJECT314_PAIRED_CSF_PLASMA_PROTEIN_CORRELATIONS.csv"),
  na = ""
)
fwrite(
  pathway_concordance,
  file.path(work_dir, "PROJECT314_CSF_PLASMA_PATHWAY_CONCORDANCE.csv"),
  na = ""
)
writeLines(
  summary_lines,
  file.path(work_dir, "PROJECT314_PRIMARY_CSF_PLASMA_CONCORDANCE_SUMMARY.md")
)

if (file.exists(script_source)) {
  copied <- file.copy(
    script_source,
    file.path(work_dir, "PROJECT314_PRIMARY_CSF_PLASMA_CONCORDANCE.R"),
    overwrite = FALSE
  )
  if (!copied) stop("Analysis completed, but the R script could not be copied.")
} else {
  warning("Analysis completed, but script_source was not found for copying.")
}

if (!file.rename(work_dir, output_dir)) {
  stop("Outputs were created but could not be published from the incomplete directory.")
}

cat("Project 314 primary CSF-plasma concordance analysis complete.\n")
cat(normalizePath(output_dir), "\n")
