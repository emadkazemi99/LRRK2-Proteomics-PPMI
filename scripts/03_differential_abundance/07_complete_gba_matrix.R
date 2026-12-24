#!/usr/bin/env Rscript
# =============================================================================
# PPMI Project 314
# Complete baseline GBA-PD differential-proteomic comparison matrix
# across locked CSF and plasma analysis-ready datasets
#
# IMPORTANT
# - Cohorts, NPX_PRIMARY, QC handling, and 5-MAD processing are already locked.
# - This script does not reconstruct cohorts or repeat preprocessing/QC.
# - Existing CSF contrasts are loaded and validated, never refitted:
#     GBA_PD vs Sporadic_PD
#     LRRK2_PD vs GBA_PD
# - Only these new contrasts are fitted:
#     CSF:    GBA_PD vs Healthy_Control
#     Plasma: GBA_PD vs Healthy_Control
#             GBA_PD vs Sporadic_PD
#             LRRK2_PD vs GBA_PD
# - Positive log2FC always means higher NPX in the first-named group.
# =============================================================================

required_packages <- c("arrow", "data.table", "dplyr", "limma")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages)) {
  stop(
    "Missing required package(s): ", paste(missing_packages, collapse = ", "),
    "\nInstall limma with BiocManager::install('limma')."
  )
}

suppressPackageStartupMessages({
  library(arrow)
  library(data.table)
  library(dplyr)
  library(limma)
})

run_project314_complete_gba_matrix <- function() {

  # ---------------------------------------------------------------------------
  # 1. Locked paths
  # ---------------------------------------------------------------------------
  downloads <- "work"

  script_source <- paste0(
    "scripts/03_differential_abundance/",
    "07_complete_gba_matrix.R"
  )

  csf_participants_file <- file.path(
    downloads,
    "PROJECT314_CSF_BASELINE_PARTICIPANTS_CURATED_GENETIC_20260920.csv"
  )
  csf_assays_file <- file.path(downloads, "PROJECT314_CSF_BASELINE_ASSAYS.csv")
  csf_values_file <- file.path(downloads, "PROJECT314_CSF_BASELINE_VALUES.parquet")

  plasma_dir <- file.path(
    downloads,
    "PROJECT314_PLASMA_BASELINE_ANALYSIS_READY_20260922_v3"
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

  locked_csf_dir <- file.path(
    downloads,
    "PROJECT314_FINAL_BASELINE_CSF_GBA_CURATED_GENETIC_GBA_20260920"
  )
  locked_csf_gba_vs_sporadic <- file.path(
    locked_csf_dir,
    "PROJECT314_GBA_PD_vs_Sporadic_PD_CURATED_GENETIC_GBA_20260920_ALL_RESULTS.csv"
  )
  locked_csf_lrrk2_vs_gba <- file.path(
    locked_csf_dir,
    "PROJECT314_LRRK2_PD_vs_GBA_PD_CURATED_GENETIC_GBA_20260920_ALL_RESULTS.csv"
  )
  locked_gba_participant_audit <- file.path(
    locked_csf_dir,
    "PROJECT314_FINAL_GBA_CURATED_GENETIC_GBA_20260920_PARTICIPANT_AUDIT.csv"
  )

  output_dir <- Sys.getenv(
    "PROJECT314_GBA_OUTPUT_DIR",
    unset = file.path(downloads, "PROJECT314_COMPLETE_GBA_MATRIX_20260927")
  )

  required_files <- c(
    script_source,
    csf_participants_file, csf_assays_file, csf_values_file,
    plasma_participants_file, plasma_assays_file, plasma_values_file,
    locked_csf_gba_vs_sporadic, locked_csf_lrrk2_vs_gba,
    locked_gba_participant_audit
  )
  if (!all(file.exists(required_files))) {
    stop(
      "Missing required locked input(s):\n",
      paste(required_files[!file.exists(required_files)], collapse = "\n")
    )
  }
  if (dir.exists(output_dir)) {
    stop("Output directory already exists; refusing to overwrite: ", output_dir)
  }

  work_dir <- tempfile("PROJECT314_GBA_MATRIX_", tmpdir = tempdir())
  dir.create(work_dir, recursive = TRUE, showWarnings = FALSE)
  on.exit({
    if (dir.exists(work_dir)) unlink(work_dir, recursive = TRUE, force = TRUE)
  }, add = TRUE)

  # ---------------------------------------------------------------------------
  # 2. Helpers
  # ---------------------------------------------------------------------------
  normalize_patno <- function(x) sub("\\.0+$", "", trimws(as.character(x)))

  as_flag <- function(x) {
    z <- toupper(trimws(as.character(x)))
    fifelse(
      z %chin% c("TRUE", "T", "1", "YES", "Y"), TRUE,
      fifelse(z %chin% c("FALSE", "F", "0", "NO", "N"), FALSE, NA)
    )
  }

  md_table <- function(x, digits = 6L) {
    x <- as.data.frame(x, stringsAsFactors = FALSE)
    if (!nrow(x)) return("No rows.")
    x[] <- lapply(x, function(v) {
      if (is.numeric(v)) {
        out <- formatC(v, digits = digits, format = "fg", flag = "#")
        out[is.na(v)] <- ""
      } else {
        out <- ifelse(is.na(v), "", as.character(v))
      }
      gsub("\\|", "\\\\|", out)
    })
    c(
      paste0("| ", paste(names(x), collapse = " | "), " |"),
      paste0("| ", paste(rep("---", ncol(x)), collapse = " | "), " |"),
      apply(x, 1L, function(r) paste0("| ", paste(r, collapse = " | "), " |"))
    )
  }

  require_columns <- function(x, required, context) {
    available <- if (is.character(x)) x else names(x)
    missing <- setdiff(required, available)
    if (length(missing)) {
      stop(context, " lacks required columns: ", paste(missing, collapse = ", "))
    }
  }

  canonical_direction <- function(log2fc, group_1, group_0) {
    fifelse(
      is.na(log2fc), NA_character_,
      fifelse(
        log2fc > 0, paste0("Higher_in_", group_1),
        fifelse(log2fc < 0, paste0("Higher_in_", group_0), "No_difference")
      )
    )
  }

  # ---------------------------------------------------------------------------
  # 3. Load locked participant, assay and variant tables
  # ---------------------------------------------------------------------------
  load_participants <- function(file, fluid) {
    x <- fread(file, na.strings = c("", "NA", "N/A"), check.names = FALSE)
    require_columns(
      x,
      c("PATNO", "FINAL_GROUP", "ANALYSIS_AGE", "SEX", "PRIMARY_SAMPLE_ELIGIBLE"),
      paste(fluid, "participant table")
    )
    x[, `:=`(
      PATNO = normalize_patno(PATNO),
      FINAL_GROUP = trimws(as.character(FINAL_GROUP)),
      ANALYSIS_AGE = suppressWarnings(as.numeric(ANALYSIS_AGE)),
      SEX = trimws(as.character(SEX)),
      PRIMARY_SAMPLE_ELIGIBLE = as_flag(PRIMARY_SAMPLE_ELIGIBLE)
    )]
    if (anyNA(x$PATNO) || anyDuplicated(x$PATNO)) {
      stop(fluid, ": PATNO is missing or duplicated.")
    }
    x
  }

  load_assays <- function(file, fluid) {
    x <- fread(file, na.strings = c("", "NA", "N/A"), check.names = FALSE)
    require_columns(x, c("OlinkID", "Assay", "UniProt", "Panel"), paste(fluid, "assays"))
    x[, OlinkID := as.character(OlinkID)]
    x <- unique(x[, .(OlinkID, Assay, UniProt, Panel)], by = "OlinkID")
    if (anyNA(x$OlinkID) || anyDuplicated(x$OlinkID)) {
      stop(fluid, ": OlinkID is missing or duplicated in assay metadata.")
    }
    x
  }

  csf_participants <- load_participants(csf_participants_file, "CSF")
  plasma_participants <- load_participants(plasma_participants_file, "Plasma")
  csf_assays <- load_assays(csf_assays_file, "CSF")
  plasma_assays <- load_assays(plasma_assays_file, "Plasma")

  gba_audit <- fread(
    locked_gba_participant_audit,
    na.strings = c("", "NA", "N/A"),
    check.names = FALSE
  )
  require_columns(
    gba_audit,
    c(
      "PATNO", "ANALYSIS_GROUP", "IN_GBA_PD", "PURE_GBA", "GBA_VARIANT",
      "PRIMARY_SAMPLE_ELIGIBLE"
    ),
    "Locked GBA participant audit"
  )
  gba_audit[, `:=`(
    PATNO = normalize_patno(PATNO),
    IN_GBA_PD = as_flag(IN_GBA_PD),
    PURE_GBA = as_flag(PURE_GBA),
    PRIMARY_SAMPLE_ELIGIBLE = as_flag(PRIMARY_SAMPLE_ELIGIBLE),
    GBA_VARIANT = trimws(as.character(GBA_VARIANT))
  )]
  if (anyDuplicated(gba_audit$PATNO)) stop("Duplicated PATNO in locked GBA audit.")

  # Validate that locked GBA-PD is pure GBA and contains no confirmed LRRK2 overlap.
  require_columns(
    csf_participants,
    c("PURE_GBA", "CONSENSUS_LRRK2_POSITIVE"),
    "CSF participant table"
  )
  csf_participants[, `:=`(
    PURE_GBA = as_flag(PURE_GBA),
    CONSENSUS_LRRK2_POSITIVE = as_flag(CONSENSUS_LRRK2_POSITIVE)
  )]
  locked_gba_map <- csf_participants[
    FINAL_GROUP == "GBA_PD",
    .(PATNO, PURE_GBA, CONSENSUS_LRRK2_POSITIVE)
  ]
  if (
    !nrow(locked_gba_map) ||
      any(locked_gba_map$PURE_GBA %in% FALSE | is.na(locked_gba_map$PURE_GBA)) ||
      any(locked_gba_map$CONSENSUS_LRRK2_POSITIVE %in% TRUE, na.rm = TRUE)
  ) {
    stop("Locked GBA_PD contains a non-pure GBA participant or confirmed LRRK2 overlap.")
  }

  # Plasma GBA-PD must agree with the same locked curated-genetic mapping.
  plasma_gba_validation <- merge(
    plasma_participants[FINAL_GROUP == "GBA_PD", .(PATNO, PRIMARY_SAMPLE_ELIGIBLE)],
    locked_gba_map,
    by = "PATNO",
    all.x = TRUE
  )
  if (
    anyNA(plasma_gba_validation$PURE_GBA) ||
      any(plasma_gba_validation$PURE_GBA %in% FALSE) ||
      any(plasma_gba_validation$CONSENSUS_LRRK2_POSITIVE %in% TRUE, na.rm = TRUE)
  ) {
    stop("Plasma GBA_PD disagrees with locked pure-GBA/no-LRRK2-overlap mapping.")
  }

  # ---------------------------------------------------------------------------
  # 4. Locked cohort counts and confirmed GBA-variant distributions
  # ---------------------------------------------------------------------------
  analysis_groups <- c("GBA_PD", "Healthy_Control", "Sporadic_PD", "LRRK2_PD")

  cohort_for_fluid <- function(participants, fluid) {
    out <- participants[
      PRIMARY_SAMPLE_ELIGIBLE == TRUE &
        FINAL_GROUP %chin% analysis_groups &
        !is.na(ANALYSIS_AGE) & is.finite(ANALYSIS_AGE) &
        !is.na(SEX) & SEX != "",
      .(
        PATNO,
        FINAL_GROUP,
        age = ANALYSIS_AGE,
        sex = SEX
      )
    ]
    if (anyDuplicated(out$PATNO)) stop(fluid, ": duplicate PATNO in analysis cohort.")
    if (out[, uniqueN(FINAL_GROUP), by = PATNO][, any(V1 > 1L)]) {
      stop(fluid, ": groups are not mutually exclusive.")
    }
    out
  }

  csf_cohort_all <- cohort_for_fluid(csf_participants, "CSF")
  plasma_cohort_all <- cohort_for_fluid(plasma_participants, "Plasma")

  group_counts <- rbindlist(list(
    csf_cohort_all[, .(fluid = "CSF", N = .N), by = FINAL_GROUP],
    plasma_cohort_all[, .(fluid = "Plasma", N = .N), by = FINAL_GROUP]
  ), use.names = TRUE)
  setcolorder(group_counts, c("fluid", "FINAL_GROUP", "N"))
  group_counts[, group_order := match(FINAL_GROUP, analysis_groups)]
  setorder(group_counts, fluid, group_order)
  group_counts[, group_order := NULL]

  expected_counts <- data.table(
    fluid = rep(c("CSF", "Plasma"), each = 4L),
    FINAL_GROUP = rep(analysis_groups, times = 2L),
    expected_N = c(55L, 117L, 458L, 93L, 44L, 74L, 362L, 54L)
  )
  count_check <- merge(expected_counts, group_counts, by = c("fluid", "FINAL_GROUP"), all.x = TRUE)
  if (anyNA(count_check$N) || any(count_check$N != count_check$expected_N)) {
    stop(
      "Locked group counts changed: ",
      paste0(
        count_check$fluid, "/", count_check$FINAL_GROUP, "=", count_check$N,
        " (expected ", count_check$expected_N, ")",
        collapse = "; "
      )
    )
  }

  variant_distribution_for <- function(cohort, fluid) {
    ids <- cohort[FINAL_GROUP == "GBA_PD", PATNO]
    z <- gba_audit[PATNO %chin% ids]
    csf_membership_invalid <- fluid == "CSF" && any(!z$IN_GBA_PD)
    if (
      nrow(z) != length(ids) || csf_membership_invalid ||
        any(!z$PURE_GBA) || anyNA(z$GBA_VARIANT) || any(z$GBA_VARIANT == "")
    ) {
      stop(fluid, ": incomplete or inconsistent locked GBA variant mapping.")
    }
    z[, .(N = .N), by = .(GBA_VARIANT)][
      , `:=`(fluid = fluid, percent = 100 * N / sum(N))
    ][order(-N, GBA_VARIANT)]
  }

  variant_distribution <- rbindlist(list(
    variant_distribution_for(csf_cohort_all, "CSF"),
    variant_distribution_for(plasma_cohort_all, "Plasma")
  ), use.names = TRUE)
  setcolorder(variant_distribution, c("fluid", "GBA_VARIANT", "N", "percent"))
  if (!any(grepl("N409S", variant_distribution$GBA_VARIANT, fixed = TRUE))) {
    stop("N409S was not found in the locked GBA variant distribution.")
  }

  # ---------------------------------------------------------------------------
  # 5. Open locked NPX_PRIMARY datasets
  # ---------------------------------------------------------------------------
  csf_values_ds <- arrow::open_dataset(csf_values_file, format = "parquet")
  plasma_values_ds <- arrow::open_dataset(plasma_values_file, format = "parquet")
  value_columns <- c("PATNO", "OlinkID", "NPX_PRIMARY", "LOD", "ABOVE_LOD_PRIMARY")
  require_columns(names(csf_values_ds), value_columns, "CSF values dataset")
  require_columns(names(plasma_values_ds), value_columns, "Plasma values dataset")

  # ---------------------------------------------------------------------------
  # 6. Fit one NEW contrast from locked analysis-ready inputs
  # ---------------------------------------------------------------------------
  fit_new_contrast <- function(
    fluid,
    participants,
    assays,
    values_ds,
    group_1,
    group_0
  ) {
    contrast_name <- paste0(group_1, "_vs_", group_0)

    cohort <- participants[
      FINAL_GROUP %chin% c(group_1, group_0)
    ]
    setorder(cohort, FINAL_GROUP, PATNO)
    if (
      anyDuplicated(cohort$PATNO) ||
        !setequal(unique(cohort$FINAL_GROUP), c(group_1, group_0))
    ) {
      stop(fluid, " ", contrast_name, ": invalid locked cohort.")
    }
    group_n <- cohort[, .(N = .N), by = FINAL_GROUP]
    n_1 <- group_n[FINAL_GROUP == group_1, N]
    n_0 <- group_n[FINAL_GROUP == group_0, N]

    values <- values_ds |>
      dplyr::filter(PATNO %in% cohort$PATNO) |>
      dplyr::select(PATNO, OlinkID, NPX_PRIMARY, LOD, ABOVE_LOD_PRIMARY) |>
      dplyr::collect() |>
      as.data.table()

    values[, `:=`(
      PATNO = normalize_patno(PATNO),
      OlinkID = as.character(OlinkID),
      NPX_PRIMARY = suppressWarnings(as.numeric(NPX_PRIMARY)),
      LOD = suppressWarnings(as.numeric(LOD)),
      ABOVE_LOD_PRIMARY = as_flag(ABOVE_LOD_PRIMARY)
    )]
    values <- merge(
      values,
      cohort[, .(PATNO, FINAL_GROUP)],
      by = "PATNO",
      all.x = TRUE,
      sort = FALSE
    )
    if (anyNA(values$FINAL_GROUP)) stop(fluid, " ", contrast_name, ": unmapped value row.")
    if (anyDuplicated(values, by = c("PATNO", "OlinkID"))) {
      stop(fluid, " ", contrast_name, ": duplicate PATNO x OlinkID.")
    }

    detect_long <- values[, .(
      N_nonmissing = sum(!is.na(NPX_PRIMARY)),
      N_above_LOD = sum(ABOVE_LOD_PRIMARY %in% TRUE, na.rm = TRUE),
      mean_NPX = mean(NPX_PRIMARY, na.rm = TRUE),
      sd_NPX = sd(NPX_PRIMARY, na.rm = TRUE)
    ), by = .(OlinkID, FINAL_GROUP)]
    detect_long <- merge(detect_long, group_n, by = "FINAL_GROUP", all.x = TRUE)
    detect_long[, `:=`(
      percent_nonmissing = 100 * N_nonmissing / N,
      percent_above_LOD = 100 * N_above_LOD / N
    )]
    detect_long[!is.finite(mean_NPX), mean_NPX := NA_real_]
    detect_long[!is.finite(sd_NPX), sd_NPX := NA_real_]

    detect_wide <- dcast(
      detect_long,
      OlinkID ~ FINAL_GROUP,
      value.var = c(
        "N_nonmissing", "percent_nonmissing", "N_above_LOD",
        "percent_above_LOD", "mean_NPX", "sd_NPX"
      ),
      sep = "__"
    )

    required_detect_columns <- c(
      paste0("percent_nonmissing__", group_1),
      paste0("percent_nonmissing__", group_0),
      paste0("percent_above_LOD__", group_1),
      paste0("percent_above_LOD__", group_0)
    )
    require_columns(
      detect_wide,
      required_detect_columns,
      paste(fluid, contrast_name, "detectability")
    )

    detect_wide[, eligible :=
      get(paste0("percent_nonmissing__", group_1)) >= 80 &
        get(paste0("percent_nonmissing__", group_0)) >= 80 &
        pmax(
          get(paste0("percent_above_LOD__", group_1)),
          get(paste0("percent_above_LOD__", group_0)),
          na.rm = TRUE
        ) >= 50
    ]
    detect_wide[is.na(eligible), eligible := FALSE]
    detect_wide[, assay_eligibility_status := fifelse(
      eligible,
      "Eligible: >=80% nonmissing in both groups and >=50% above LOD in at least one group",
      "Ineligible by locked fluid-specific contrast rule"
    )]
    eligible_ids <- detect_wide[eligible == TRUE, OlinkID]
    if (!length(eligible_ids)) stop(fluid, " ", contrast_name, ": no eligible assays.")

    model_long <- values[OlinkID %chin% eligible_ids, .(PATNO, OlinkID, NPX_PRIMARY)]
    expression_wide <- dcast(model_long, PATNO ~ OlinkID, value.var = "NPX_PRIMARY")
    expression_wide <- merge(
      cohort[, .(PATNO)],
      expression_wide,
      by = "PATNO",
      all.x = TRUE,
      sort = FALSE
    )
    expression_wide <- expression_wide[match(cohort$PATNO, PATNO)]
    if (!identical(expression_wide$PATNO, cohort$PATNO)) {
      stop(fluid, " ", contrast_name, ": participant order mismatch.")
    }
    if (length(setdiff(eligible_ids, names(expression_wide)))) {
      stop(fluid, " ", contrast_name, ": eligible assays missing from matrix.")
    }

    expression_matrix <- t(as.matrix(expression_wide[, ..eligible_ids]))
    storage.mode(expression_matrix) <- "double"
    rownames(expression_matrix) <- eligible_ids
    colnames(expression_matrix) <- cohort$PATNO

    cohort[, group := factor(FINAL_GROUP, levels = c(group_0, group_1))]
    cohort[, sex_factor := factor(sex)]
    design <- model.matrix(~ 0 + group + age + sex_factor, data = cohort)
    group_columns <- grep("^group", colnames(design))
    colnames(design)[group_columns] <- sub("^group", "", colnames(design)[group_columns])
    design_rank <- qr(design)$rank
    if (design_rank != ncol(design)) {
      stop(fluid, " ", contrast_name, ": design matrix is not full rank.")
    }

    contrast_matrix <- makeContrasts(
      contrasts = paste0(group_1, " - ", group_0),
      levels = design
    )
    if (
      contrast_matrix[group_1, 1L] != 1 ||
        contrast_matrix[group_0, 1L] != -1
    ) {
      stop(fluid, " ", contrast_name, ": contrast direction is incorrect.")
    }

    fit <- lmFit(expression_matrix, design)
    fit <- contrasts.fit(fit, contrast_matrix)
    fit <- eBayes(fit, robust = TRUE)

    stats <- as.data.table(
      topTable(
        fit,
        coef = 1L,
        number = Inf,
        sort.by = "none",
        adjust.method = "BH",
        confint = 0.95
      ),
      keep.rownames = "OlinkID"
    )
    setnames(
      stats,
      c("logFC", "CI.L", "CI.R", "AveExpr", "t", "P.Value", "adj.P.Val", "B"),
      c(
        "log2FC", "CI95_low", "CI95_high", "average_NPX", "moderated_t",
        "raw_P", "BH_FDR", "B_statistic"
      )
    )
    moderated_se <- fit$stdev.unscaled[, 1L] * sqrt(fit$s2.post)
    stats[, standard_error := as.numeric(moderated_se[match(OlinkID, names(moderated_se))])]
    stats[, BH_FDR := p.adjust(raw_P, method = "BH")]
    if (anyNA(stats$standard_error) || any(stats$standard_error <= 0)) {
      stop(fluid, " ", contrast_name, ": invalid moderated standard error.")
    }

    complete <- merge(assays, detect_wide, by = "OlinkID", all.x = TRUE, sort = FALSE)
    complete[is.na(eligible), `:=`(
      eligible = FALSE,
      assay_eligibility_status = "Ineligible: no usable contrast-level detectability record"
    )]
    complete <- merge(complete, stats, by = "OlinkID", all.x = TRUE, sort = FALSE)
    complete[, `:=`(
      fluid = fluid,
      source = "New_fit",
      contrast = contrast_name,
      group_1 = group_1,
      group_0 = group_0,
      effect_definition = paste0(group_1, " minus ", group_0),
      N_group_1 = as.integer(n_1),
      N_group_0 = as.integer(n_0),
      design_rank = as.integer(design_rank),
      design_columns = as.integer(ncol(design)),
      direction = canonical_direction(log2FC, group_1, group_0)
    )]
    # Stable sequential rank among eligible assays only. Using order() avoids
    # data.table::frank() interpreting the second vector as a column selector.
    complete[, rank_within_contrast := NA_integer_]
    eligible_rows <- which(complete$eligible %in% TRUE)
    eligible_order <- order(
      complete$BH_FDR[eligible_rows],
      complete$raw_P[eligible_rows],
      complete$OlinkID[eligible_rows],
      na.last = TRUE
    )
    eligible_rank <- integer(length(eligible_rows))
    eligible_rank[eligible_order] <- seq_along(eligible_order)
    complete[eligible_rows, rank_within_contrast := eligible_rank]

    if (
      complete[eligible == TRUE, .N] != length(eligible_ids) ||
        complete[eligible == TRUE, anyNA(log2FC)] ||
        complete[eligible == TRUE, anyNA(raw_P)] ||
        complete[eligible == TRUE, anyNA(BH_FDR)]
    ) {
      stop(fluid, " ", contrast_name, ": incomplete fitted results.")
    }

    preferred_order <- c(
      "fluid", "source", "contrast", "group_1", "group_0", "effect_definition",
      "OlinkID", "Assay", "UniProt", "Panel", "N_group_1", "N_group_0",
      "eligible", "assay_eligibility_status", "log2FC", "standard_error",
      "CI95_low", "CI95_high", "moderated_t", "raw_P", "BH_FDR",
      "average_NPX", "B_statistic", "direction", "rank_within_contrast",
      "design_rank", "design_columns"
    )
    setcolorder(complete, c(preferred_order, setdiff(names(complete), preferred_order)))
    setorder(complete, -eligible, BH_FDR, raw_P, OlinkID, na.last = TRUE)

    complete
  }

  # ---------------------------------------------------------------------------
  # 7. Load and validate one EXISTING locked CSF contrast without refitting
  # ---------------------------------------------------------------------------
  load_locked_csf_contrast <- function(file, group_1, group_0) {
    contrast_name <- paste0(group_1, "_vs_", group_0)
    x <- fread(file, na.strings = c("", "NA", "N/A"), check.names = FALSE)
    require_columns(
      x,
      c(
        "contrast", "group_1", "group_0", "OlinkID", "Assay", "UniProt", "Panel",
        "N_group_1", "N_group_0", "eligible", "log2FC", "standard_error",
        "CI95_lower", "CI95_upper", "moderated_t", "raw_P", "BH_FDR"
      ),
      paste("Locked CSF", contrast_name)
    )
    if (
      !all(x$contrast == contrast_name) ||
        !all(x$group_1 == group_1) ||
        !all(x$group_0 == group_0)
    ) {
      stop("Locked CSF contrast identity/direction mismatch: ", contrast_name)
    }
    x[, `:=`(
      OlinkID = as.character(OlinkID),
      eligible = as_flag(eligible)
    )]
    if (anyDuplicated(x$OlinkID)) stop("Duplicated OlinkID in locked ", contrast_name)

    eligible_x <- x[eligible == TRUE]
    if (!nrow(eligible_x) || eligible_x[, anyNA(raw_P)] || eligible_x[, anyNA(BH_FDR)]) {
      stop("Missing eligible statistics in locked ", contrast_name)
    }
    recalculated_fdr <- p.adjust(eligible_x$raw_P, method = "BH")
    if (!isTRUE(all.equal(recalculated_fdr, eligible_x$BH_FDR, tolerance = 1e-12))) {
      stop("Locked BH-FDR validation failed for ", contrast_name)
    }
    if (any(sign(eligible_x$log2FC) != sign(eligible_x$moderated_t))) {
      stop("Locked coefficient/t-statistic direction mismatch for ", contrast_name)
    }

    # Validate the corresponding locked age/sex design is full rank, without fitting.
    cohort <- csf_cohort_all[FINAL_GROUP %chin% c(group_1, group_0)]
    cohort[, group := factor(FINAL_GROUP, levels = c(group_0, group_1))]
    cohort[, sex_factor := factor(sex)]
    design <- model.matrix(~ 0 + group + age + sex_factor, data = cohort)
    design_rank <- qr(design)$rank
    if (design_rank != ncol(design)) {
      stop("Locked design is no longer full rank for ", contrast_name)
    }

    setnames(x, c("CI95_lower", "CI95_upper"), c("CI95_low", "CI95_high"))
    if ("AveExpr" %in% names(x)) setnames(x, "AveExpr", "average_NPX")
    if ("B" %in% names(x)) setnames(x, "B", "B_statistic")
    if ("rank" %in% names(x)) setnames(x, "rank", "rank_within_contrast")
    if (!"assay_eligibility_status" %in% names(x)) {
      x[, assay_eligibility_status := fifelse(
        eligible,
        "Eligible in locked existing contrast",
        "Ineligible in locked existing contrast"
      )]
    }
    x[, `:=`(
      fluid = "CSF",
      source = "Locked_existing",
      design_rank = as.integer(design_rank),
      design_columns = as.integer(ncol(design)),
      direction = canonical_direction(log2FC, group_1, group_0)
    )]
    if (!"effect_definition" %in% names(x)) {
      x[, effect_definition := paste0(group_1, " minus ", group_0)]
    }

    preferred_order <- c(
      "fluid", "source", "contrast", "group_1", "group_0", "effect_definition",
      "OlinkID", "Assay", "UniProt", "Panel", "N_group_1", "N_group_0",
      "eligible", "assay_eligibility_status", "log2FC", "standard_error",
      "CI95_low", "CI95_high", "moderated_t", "raw_P", "BH_FDR",
      "average_NPX", "B_statistic", "direction", "rank_within_contrast",
      "design_rank", "design_columns"
    )
    setcolorder(x, c(preferred_order, setdiff(names(x), preferred_order)))
    x
  }

  # ---------------------------------------------------------------------------
  # 8. Execute exactly the requested matrix
  # ---------------------------------------------------------------------------
  # Existing locked CSF results: load/validate only.
  csf_gba_vs_sporadic <- load_locked_csf_contrast(
    locked_csf_gba_vs_sporadic, "GBA_PD", "Sporadic_PD"
  )
  csf_lrrk2_vs_gba <- load_locked_csf_contrast(
    locked_csf_lrrk2_vs_gba, "LRRK2_PD", "GBA_PD"
  )

  # New CSF contrast: fit only this comparison.
  csf_gba_vs_hc <- fit_new_contrast(
    fluid = "CSF",
    participants = csf_cohort_all,
    assays = csf_assays,
    values_ds = csf_values_ds,
    group_1 = "GBA_PD",
    group_0 = "Healthy_Control"
  )

  # New plasma contrasts: fit only these three comparisons.
  plasma_gba_vs_hc <- fit_new_contrast(
    fluid = "Plasma",
    participants = plasma_cohort_all,
    assays = plasma_assays,
    values_ds = plasma_values_ds,
    group_1 = "GBA_PD",
    group_0 = "Healthy_Control"
  )
  plasma_gba_vs_sporadic <- fit_new_contrast(
    fluid = "Plasma",
    participants = plasma_cohort_all,
    assays = plasma_assays,
    values_ds = plasma_values_ds,
    group_1 = "GBA_PD",
    group_0 = "Sporadic_PD"
  )
  plasma_lrrk2_vs_gba <- fit_new_contrast(
    fluid = "Plasma",
    participants = plasma_cohort_all,
    assays = plasma_assays,
    values_ds = plasma_values_ds,
    group_1 = "LRRK2_PD",
    group_0 = "GBA_PD"
  )

  all_results <- rbindlist(
    list(
      csf_gba_vs_hc,
      csf_gba_vs_sporadic,
      csf_lrrk2_vs_gba,
      plasma_gba_vs_hc,
      plasma_gba_vs_sporadic,
      plasma_lrrk2_vs_gba
    ),
    use.names = TRUE,
    fill = TRUE
  )
  expected_contrasts <- c(
    "GBA_PD_vs_Healthy_Control",
    "GBA_PD_vs_Sporadic_PD",
    "LRRK2_PD_vs_GBA_PD"
  )
  matrix_check <- all_results[, .N, by = .(fluid, contrast)]
  if (
    nrow(matrix_check) != 6L ||
      !setequal(matrix_check$fluid, c("CSF", "Plasma")) ||
      !setequal(matrix_check$contrast, expected_contrasts)
  ) {
    stop("The final 2-fluid x 3-contrast matrix is incomplete.")
  }

  # ---------------------------------------------------------------------------
  # 9. Reporting tables
  # ---------------------------------------------------------------------------
  contrast_summary <- all_results[, {
    z <- .SD[eligible == TRUE]
    sig <- z[BH_FDR < 0.05]
    .(
      group_1 = unique(group_1),
      group_0 = unique(group_0),
      N_group_1 = unique(N_group_1),
      N_group_0 = unique(N_group_0),
      eligible_assays = nrow(z),
      raw_P_lt_0_05 = sum(z$raw_P < 0.05, na.rm = TRUE),
      FDR_lt_0_05 = nrow(sig),
      FDR_higher_in_group_1 = sum(sig$log2FC > 0, na.rm = TRUE),
      FDR_lower_in_group_1 = sum(sig$log2FC < 0, na.rm = TRUE),
      minimum_FDR = if (nrow(z)) min(z$BH_FDR, na.rm = TRUE) else NA_real_,
      design_full_rank = all(z$design_rank == z$design_columns)
    )
  }, by = .(fluid, source, contrast)]
  contrast_summary[, contrast_order := match(contrast, expected_contrasts)]
  setorder(contrast_summary, contrast_order, fluid)
  contrast_summary[, contrast_order := NULL]

  significant_results <- all_results[
    eligible == TRUE & BH_FDR < 0.05,
    .(
      fluid, source, contrast, group_1, group_0,
      N_group_1, N_group_0,
      Assay, OlinkID, log2FC, standard_error,
      CI95_low, CI95_high, moderated_t, raw_P, BH_FDR, direction
    )
  ]
  setorder(significant_results, contrast, fluid, BH_FDR, raw_P)

  target_proteins <- c(
    "ITGB2", "DDC", "GPX1", "PRL", "AOC3", "AGER",
    "TLR3", "GPNMB", "TMEM106A", "CHIT1", "OLR1"
  )
  targeted_results <- all_results[
    toupper(Assay) %chin% target_proteins,
    .(
      fluid, source, contrast, group_1, group_0,
      N_group_1, N_group_0,
      Assay, OlinkID, eligible,
      log2FC, standard_error, CI95_low, CI95_high,
      moderated_t, raw_P, BH_FDR, direction
    )
  ]
  targeted_results[, protein_order := match(toupper(Assay), target_proteins)]
  setorder(targeted_results, contrast, protein_order, fluid)
  targeted_results[, protein_order := NULL]

  # Guarantee a row for every requested protein/fluid/contrast combination.
  target_grid <- CJ(
    contrast = expected_contrasts,
    protein = target_proteins,
    fluid = c("CSF", "Plasma"),
    unique = TRUE
  )
  targeted_for_merge <- copy(targeted_results)
  targeted_for_merge[, protein := toupper(Assay)]
  if (targeted_for_merge[, anyDuplicated(paste(fluid, contrast, protein))]) {
    stop("A targeted protein maps to more than one assay within a fluid/contrast.")
  }
  targeted_complete <- merge(
    target_grid,
    targeted_for_merge,
    by = c("fluid", "contrast", "protein"),
    all.x = TRUE,
    sort = FALSE
  )
  targeted_complete[, protein_order := match(protein, target_proteins)]
  targeted_complete[, contrast_order := match(contrast, expected_contrasts)]
  setorder(targeted_complete, contrast_order, protein_order, fluid)
  targeted_complete[, c("protein_order", "contrast_order") := NULL]

  cross_fluid <- dcast(
    targeted_complete,
    contrast + protein ~ fluid,
    value.var = c("OlinkID", "eligible", "log2FC", "BH_FDR", "direction"),
    sep = "_"
  )
  cross_fluid[, direction_agrees := fifelse(
    is.na(log2FC_CSF) | is.na(log2FC_Plasma),
    "Not_evaluable",
    fifelse(
      sign(log2FC_CSF) == sign(log2FC_Plasma),
      "Yes",
      "No"
    )
  )]
  cross_fluid[, `:=`(
    CSF_effect_direction = fifelse(
      is.na(log2FC_CSF), NA_character_,
      fifelse(log2FC_CSF > 0, "Higher_in_first_named_group",
              fifelse(log2FC_CSF < 0, "Lower_in_first_named_group", "No_difference"))
    ),
    Plasma_effect_direction = fifelse(
      is.na(log2FC_Plasma), NA_character_,
      fifelse(log2FC_Plasma > 0, "Higher_in_first_named_group",
              fifelse(log2FC_Plasma < 0, "Lower_in_first_named_group", "No_difference"))
    )
  )]
  setcolorder(
    cross_fluid,
    c(
      "contrast", "protein",
      "OlinkID_CSF", "eligible_CSF", "log2FC_CSF", "BH_FDR_CSF",
      "CSF_effect_direction",
      "OlinkID_Plasma", "eligible_Plasma", "log2FC_Plasma", "BH_FDR_Plasma",
      "Plasma_effect_direction", "direction_agrees"
    )
  )
  cross_fluid[, contrast_order := match(contrast, expected_contrasts)]
  cross_fluid[, protein_order := match(protein, target_proteins)]
  setorder(cross_fluid, contrast_order, protein_order)
  cross_fluid[, c("contrast_order", "protein_order") := NULL]

  # ---------------------------------------------------------------------------
  # 10. Save only script, complete result tables and concise Markdown summary
  # ---------------------------------------------------------------------------
  files <- list(
    group_counts = file.path(work_dir, "01_GROUP_COUNTS.csv"),
    variants = file.path(work_dir, "02_GBA_VARIANT_DISTRIBUTION.csv"),
    contrast_summary = file.path(work_dir, "03_CONTRAST_SUMMARY.csv"),
    all_results = file.path(work_dir, "04_ALL_SIX_CONTRAST_RESULTS.csv"),
    significant = file.path(work_dir, "05_ALL_FDR_SIGNIFICANT_PROTEINS.csv"),
    targeted = file.path(work_dir, "06_TARGETED_PROTEIN_RESULTS.csv"),
    cross_fluid = file.path(work_dir, "07_TARGETED_CROSS_FLUID_COMPARISON.csv"),
    summary = file.path(work_dir, "PROJECT314_COMPLETE_GBA_MATRIX_SUMMARY.md"),
    script = file.path(work_dir, basename(script_source))
  )

  fwrite(group_counts, files$group_counts, na = "")
  fwrite(variant_distribution, files$variants, na = "")
  fwrite(contrast_summary, files$contrast_summary, na = "")
  fwrite(all_results, files$all_results, na = "")
  fwrite(significant_results, files$significant, na = "")
  fwrite(targeted_complete, files$targeted, na = "")
  fwrite(cross_fluid, files$cross_fluid, na = "")

  summary_lines <- c(
    "# Project 314 baseline GBA-PD differential-proteomic matrix", "",
    "## Locked analysis", "",
    "- Outcome: baseline `NPX_PRIMARY` from the locked CSF and plasma analysis-ready datasets.",
    "- Model for new contrasts: `NPX_PRIMARY ~ group + age + sex`.",
    "- Estimation: limma with empirical Bayes (`eBayes(robust = TRUE)`).",
    "- Positive log2FC: higher NPX in the first-named group.",
    "- Assay eligibility and BH-FDR were evaluated independently within each contrast.",
    "- Existing CSF `GBA_PD_vs_Sporadic_PD` and `LRRK2_PD_vs_GBA_PD` results were loaded and validated, not refitted.",
    "- No cohort reconstruction, protein QC, 5-MAD processing, GSEA, ML, longitudinal, progression, SAA, ROC or sensitivity analysis was performed.",
    "", "## Exact group counts", "", md_table(group_counts),
    "", "## Confirmed GBA variants among pure GBA-PD", "", md_table(variant_distribution),
    "", "## Contrast-level results", "", md_table(contrast_summary),
    "", "## Complete FDR-significant protein list", "", md_table(significant_results),
    "", "## Output tables", "",
    "- `04_ALL_SIX_CONTRAST_RESULTS.csv`: complete eligible and ineligible assay-level results.",
    "- `05_ALL_FDR_SIGNIFICANT_PROTEINS.csv`: complete BH-FDR <0.05 list.",
    "- `06_TARGETED_PROTEIN_RESULTS.csv`: requested targeted proteins regardless of significance/eligibility.",
    "- `07_TARGETED_CROSS_FLUID_COMPARISON.csv`: compact CSF/plasma comparison for all three GBA-related contrasts.",
    "", "## Validation", "",
    "- Pure GBA-PD was confirmed against the locked curated-genetic mapping and contained no confirmed pathogenic LRRK2 overlap.",
    "- All six age/sex design matrices were full rank.",
    "- Direction was explicitly validated as first-named minus second-named group.",
    "- BH-FDR in both loaded CSF contrasts was independently reproduced from the locked raw P values.",
    "- N409S-containing variants were explicitly retained in the reported variant distribution."
  )
  writeLines(summary_lines, files$summary, useBytes = TRUE)

  if (!file.copy(script_source, files$script, overwrite = FALSE)) {
    stop("Could not copy the final R script into the output bundle.")
  }

  dir.create(output_dir, recursive = FALSE, showWarnings = FALSE)
  publish_ok <- file.copy(unlist(files, use.names = FALSE), output_dir, overwrite = FALSE)
  if (!all(publish_ok)) stop("Could not publish one or more final output files.")

  cat("Project 314 complete GBA-PD cross-fluid matrix finished.\n")
  cat(normalizePath(output_dir), "\n")
}

run_project314_complete_gba_matrix()
