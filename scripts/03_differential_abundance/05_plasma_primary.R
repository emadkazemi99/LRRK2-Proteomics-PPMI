#!/usr/bin/env Rscript
# ============================================================
# PPMI Project 314 plasma — final baseline primary analysis
# Contrasts:
#   1) LRRK2_PD vs Sporadic_PD
#   2) LRRK2_PD vs Healthy_Control
#
# Uses only the finalized plasma analysis-ready files.
# Does not run sensitivity, pathway, longitudinal, SAA, ML, or figure analyses.
# ============================================================

required_packages <- c("arrow", "data.table", "dplyr", "limma")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages)) {
  stop(
    "Missing required package(s): ", paste(missing_packages, collapse = ", "),
    "\nInstall CRAN packages with install.packages() and limma with BiocManager::install('limma')."
  )
}

suppressPackageStartupMessages({
  library(arrow)
  library(data.table)
  library(limma)
})

run_project314_final_plasma_lrrk2 <- function() {

  # ----------------------------------------------------------
  # 1. Locked inputs and outputs
  # ----------------------------------------------------------
  input_dir <- "work/PROJECT314_PLASMA_BASELINE_ANALYSIS_READY_20260922_v3"
  participants_file <- file.path(input_dir, "PROJECT314_PLASMA_BASELINE_PARTICIPANTS.csv")
  assays_file <- file.path(input_dir, "PROJECT314_PLASMA_BASELINE_ASSAYS.csv")
  values_file <- file.path(input_dir, "PROJECT314_PLASMA_BASELINE_VALUES.parquet")

  output_dir <- "work/PROJECT314_FINAL_PLASMA_LRRK2_PRIMARY_20260922"
  script_source <- "scripts/03_differential_abundance/05_plasma_primary.R"

  inputs <- c(participants_file, assays_file, values_file)
  if (!all(file.exists(inputs))) {
    stop("Missing required input(s):\n", paste(inputs[!file.exists(inputs)], collapse = "\n"))
  }
  if (dir.exists(output_dir)) {
    stop("Output directory already exists; refusing to overwrite: ", output_dir)
  }

  work_dir <- tempfile("PROJECT314_PLASMA_PRIMARY_WORK_", tmpdir = "work")
  dir.create(work_dir, recursive = TRUE, showWarnings = FALSE)
  on.exit(if (dir.exists(work_dir)) unlink(work_dir, recursive = TRUE, force = TRUE), add = TRUE)

  normalize_patno <- function(x) sub("\\.0+$", "", trimws(as.character(x)))
  as_flag <- function(x) {
    z <- toupper(trimws(as.character(x)))
    ifelse(z %in% c("TRUE", "T", "1", "YES", "Y"), TRUE,
           ifelse(z %in% c("FALSE", "F", "0", "NO", "N"), FALSE, NA))
  }
  safe_name <- function(x) gsub("[^A-Za-z0-9_]+", "_", x)
  md_table <- function(x) {
    x <- as.data.frame(x, stringsAsFactors = FALSE)
    if (!nrow(x)) return("No rows.")
    x[] <- lapply(x, function(v) gsub("\\|", "\\\\|", ifelse(is.na(v), "", as.character(v))))
    c(
      paste0("| ", paste(names(x), collapse = " | "), " |"),
      paste0("| ", paste(rep("---", ncol(x)), collapse = " | "), " |"),
      apply(x, 1L, function(r) paste0("| ", paste(r, collapse = " | "), " |"))
    )
  }

  # ----------------------------------------------------------
  # 2. Participant and assay tables
  # ----------------------------------------------------------
  participants <- fread(participants_file, na.strings = c("", "NA", "N/A"), check.names = FALSE)
  assays <- fread(assays_file, na.strings = c("", "NA", "N/A"), check.names = FALSE)

  required_participant_columns <- c(
    "PATNO", "FINAL_GROUP", "ANALYSIS_AGE", "SEX", "PRIMARY_SAMPLE_ELIGIBLE"
  )
  required_assay_columns <- c("OlinkID", "Assay", "UniProt", "Panel")
  if (!all(required_participant_columns %in% names(participants))) {
    stop("Participant table lacks: ", paste(setdiff(required_participant_columns, names(participants)), collapse = ", "))
  }
  if (!all(required_assay_columns %in% names(assays))) {
    stop("Assay table lacks: ", paste(setdiff(required_assay_columns, names(assays)), collapse = ", "))
  }

  participants[, PATNO := normalize_patno(PATNO)]
  participants[, FINAL_GROUP := trimws(as.character(FINAL_GROUP))]
  participants[, ANALYSIS_AGE := suppressWarnings(as.numeric(ANALYSIS_AGE))]
  participants[, SEX := trimws(as.character(SEX))]
  participants[, PRIMARY_SAMPLE_ELIGIBLE := as_flag(PRIMARY_SAMPLE_ELIGIBLE)]
  assays[, OlinkID := as.character(OlinkID)]

  if (anyNA(participants$PATNO) || anyDuplicated(participants$PATNO)) {
    stop("PATNO is missing or duplicated in participants.")
  }
  if (anyNA(assays$OlinkID) || anyDuplicated(assays$OlinkID)) {
    stop("OlinkID is missing or duplicated in assays.")
  }

  assay_metadata <- unique(assays[, .(OlinkID, Assay, UniProt, Panel)], by = "OlinkID")

  expected_counts <- data.table(
    FINAL_GROUP = c("LRRK2_PD", "Sporadic_PD", "Healthy_Control"),
    EXPECTED_N = c(54L, 362L, 74L)
  )
  actual_counts <- participants[
    PRIMARY_SAMPLE_ELIGIBLE == TRUE &
      FINAL_GROUP %chin% expected_counts$FINAL_GROUP &
      !is.na(ANALYSIS_AGE) & !is.na(SEX) & SEX != "",
    .(ACTUAL_N = .N), by = FINAL_GROUP
  ]
  count_check <- merge(expected_counts, actual_counts, by = "FINAL_GROUP", all.x = TRUE)
  count_check[is.na(ACTUAL_N), ACTUAL_N := 0L]
  if (any(count_check$EXPECTED_N != count_check$ACTUAL_N)) {
    stop(
      "Locked plasma cohort counts changed: ",
      paste0(count_check$FINAL_GROUP, "=", count_check$ACTUAL_N,
             " (expected ", count_check$EXPECTED_N, ")", collapse = "; ")
    )
  }

  values_ds <- arrow::open_dataset(values_file, format = "parquet")
  required_value_columns <- c("PATNO", "OlinkID", "NPX_PRIMARY", "LOD", "ABOVE_LOD_PRIMARY")
  if (!all(required_value_columns %in% names(values_ds))) {
    stop("Values table lacks: ", paste(setdiff(required_value_columns, names(values_ds)), collapse = ", "))
  }

  # ----------------------------------------------------------
  # 3. One fully independent contrast
  # ----------------------------------------------------------
  run_one_contrast <- function(comparator_group) {
    target_group <- "LRRK2_PD"
    contrast_name <- paste0(target_group, "_vs_", comparator_group)

    cohort <- participants[
      PRIMARY_SAMPLE_ELIGIBLE == TRUE &
        FINAL_GROUP %chin% c(target_group, comparator_group) &
        !is.na(ANALYSIS_AGE) & !is.na(SEX) & SEX != "",
      .(
        PATNO,
        FINAL_GROUP,
        age = ANALYSIS_AGE,
        sex = SEX
      )
    ]
    setorder(cohort, FINAL_GROUP, PATNO)
    if (anyDuplicated(cohort$PATNO) || !all(c(target_group, comparator_group) %in% cohort$FINAL_GROUP)) {
      stop("Invalid cohort for ", contrast_name)
    }

    group_n <- cohort[, .(GROUP_N = .N), by = FINAL_GROUP]
    n_target <- group_n[FINAL_GROUP == target_group, GROUP_N]
    n_comparator <- group_n[FINAL_GROUP == comparator_group, GROUP_N]

    # Arrow filters before collect; only the two requested groups are loaded.
    values <- values_ds |>
      dplyr::filter(PATNO %in% cohort$PATNO) |>
      dplyr::select(PATNO, OlinkID, NPX_PRIMARY, LOD, ABOVE_LOD_PRIMARY) |>
      dplyr::collect() |>
      as.data.table()

    values[, PATNO := normalize_patno(PATNO)]
    values[, OlinkID := as.character(OlinkID)]
    values[, NPX_PRIMARY := suppressWarnings(as.numeric(NPX_PRIMARY))]
    values[, LOD := suppressWarnings(as.numeric(LOD))]
    values[, ABOVE_LOD_PRIMARY := as_flag(ABOVE_LOD_PRIMARY)]
    values <- merge(values, cohort[, .(PATNO, FINAL_GROUP)], by = "PATNO", all.x = TRUE, sort = FALSE)

    if (anyNA(values$FINAL_GROUP)) stop("A collected plasma value lacks its cohort group.")
    if (anyDuplicated(values, by = c("PATNO", "OlinkID"))) {
      stop("Duplicate PATNO x OlinkID values reached ", contrast_name)
    }

    detectability <- values[, .(
      N_measured = uniqueN(PATNO),
      N_nonmissing_NPX = sum(!is.na(NPX_PRIMARY)),
      N_above_LOD = sum(ABOVE_LOD_PRIMARY %in% TRUE, na.rm = TRUE),
      median_NPX = median(NPX_PRIMARY, na.rm = TRUE)
    ), by = .(OlinkID, FINAL_GROUP)]
    detectability <- merge(detectability, group_n, by = "FINAL_GROUP", all.x = TRUE)
    detectability[, `:=`(
      percent_nonmissing_NPX = 100 * N_nonmissing_NPX / GROUP_N,
      percent_above_LOD = 100 * N_above_LOD / GROUP_N
    )]
    detectability[!is.finite(median_NPX), median_NPX := NA_real_]

    detectability_wide <- dcast(
      detectability,
      OlinkID ~ FINAL_GROUP,
      value.var = c(
        "N_measured", "N_nonmissing_NPX", "percent_nonmissing_NPX",
        "N_above_LOD", "percent_above_LOD", "median_NPX"
      ),
      sep = "__",
      fill = 0
    )

    target_nonmissing <- paste0("percent_nonmissing_NPX__", target_group)
    comparator_nonmissing <- paste0("percent_nonmissing_NPX__", comparator_group)
    target_above <- paste0("percent_above_LOD__", target_group)
    comparator_above <- paste0("percent_above_LOD__", comparator_group)
    needed_detectability <- c(
      target_nonmissing, comparator_nonmissing, target_above, comparator_above
    )
    if (!all(needed_detectability %in% names(detectability_wide))) {
      stop("Incomplete detectability table for ", contrast_name)
    }

    eligible_assays <- detectability_wide[
      get(target_nonmissing) >= 80 &
        get(comparator_nonmissing) >= 80 &
        pmax(get(target_above), get(comparator_above), na.rm = TRUE) >= 50,
      OlinkID
    ]
    if (!length(eligible_assays)) stop("No eligible assays for ", contrast_name)

    model_long <- values[OlinkID %chin% eligible_assays, .(PATNO, OlinkID, NPX_PRIMARY)]
    expression_wide <- dcast(model_long, PATNO ~ OlinkID, value.var = "NPX_PRIMARY")
    expression_wide <- merge(
      cohort[, .(PATNO)], expression_wide, by = "PATNO", all.x = TRUE, sort = FALSE
    )
    expression_wide <- expression_wide[match(cohort$PATNO, PATNO)]
    if (!identical(expression_wide$PATNO, cohort$PATNO)) {
      stop("Participant order mismatch for ", contrast_name)
    }
    missing_assays <- setdiff(eligible_assays, names(expression_wide))
    if (length(missing_assays)) stop("Eligible assays absent from model matrix.")

    expression_matrix <- t(as.matrix(expression_wide[, ..eligible_assays]))
    storage.mode(expression_matrix) <- "double"
    rownames(expression_matrix) <- eligible_assays
    colnames(expression_matrix) <- cohort$PATNO

    cohort[, group := factor(FINAL_GROUP, levels = c(comparator_group, target_group))]
    cohort[, sex := factor(sex)]
    design <- model.matrix(~ 0 + group + age + sex, data = cohort)
    group_columns <- grep("^group", colnames(design))
    colnames(design)[group_columns] <- sub("^group", "", colnames(design)[group_columns])
    if (qr(design)$rank != ncol(design)) stop("Design is not full rank for ", contrast_name)

    contrast_matrix <- makeContrasts(
      contrasts = paste0(target_group, " - ", comparator_group),
      levels = design
    )
    stopifnot(
      contrast_matrix[target_group, 1L] == 1,
      contrast_matrix[comparator_group, 1L] == -1
    )

    fit <- lmFit(expression_matrix, design)
    fit <- contrasts.fit(fit, contrast_matrix)
    fit <- eBayes(fit, robust = TRUE)
    result <- as.data.table(
      topTable(
        fit, coef = 1L, number = Inf, sort.by = "none",
        adjust.method = "BH", confint = TRUE
      ),
      keep.rownames = "OlinkID"
    )
    setnames(
      result,
      c("logFC", "CI.L", "CI.R", "AveExpr", "t", "P.Value", "adj.P.Val", "B"),
      c("log2FC", "CI95_low", "CI95_high", "average_NPX", "moderated_t",
        "raw_P", "BH_FDR", "B_statistic")
    )
    result[, BH_FDR := p.adjust(raw_P, method = "BH")]
    result <- merge(result, assay_metadata, by = "OlinkID", all.x = TRUE, sort = FALSE)
    result <- merge(result, detectability_wide, by = "OlinkID", all.x = TRUE, sort = FALSE)
    result[, `:=`(
      contrast = contrast_name,
      group_1 = target_group,
      group_0 = comparator_group,
      effect_definition = paste0(target_group, " minus ", comparator_group),
      N_group_1 = as.integer(n_target),
      N_group_0 = as.integer(n_comparator),
      direction = fifelse(
        log2FC > 0, "Higher_in_LRRK2_PD",
        fifelse(log2FC < 0, paste0("Higher_in_", comparator_group), "No_difference")
      )
    )]
    result[, ABS_LOG2FC_ORDER := abs(log2FC)]
    setorder(result, BH_FDR, raw_P, -ABS_LOG2FC_ORDER)
    result[, ABS_LOG2FC_ORDER := NULL]
    result[, rank_within_contrast := seq_len(.N)]

    detectability[, `:=`(
      contrast = contrast_name,
      eligible_assay = OlinkID %chin% eligible_assays
    )]
    detectability <- merge(detectability, assay_metadata, by = "OlinkID", all.x = TRUE)

    audit <- data.table(
      contrast = contrast_name,
      group_1 = target_group,
      group_0 = comparator_group,
      N_group_1 = as.integer(n_target),
      N_group_0 = as.integer(n_comparator),
      assays_tested = nrow(result),
      raw_P_lt_0_05 = sum(result$raw_P < 0.05, na.rm = TRUE),
      FDR_lt_0_05 = sum(result$BH_FDR < 0.05, na.rm = TRUE),
      FDR_lt_0_10 = sum(result$BH_FDR < 0.10, na.rm = TRUE),
      minimum_FDR = min(result$BH_FDR, na.rm = TRUE),
      strongest_protein = result$Assay[which.min(result$BH_FDR)]
    )

    stopifnot(
      nrow(result) == length(eligible_assays),
      all(is.finite(result$log2FC)),
      all(is.finite(result$raw_P)),
      all(is.finite(result$BH_FDR)),
      all(result$BH_FDR >= 0 & result$BH_FDR <= 1)
    )

    rm(values, model_long, expression_wide, expression_matrix, design, fit)
    invisible(gc())
    list(result = result, detectability = detectability, audit = audit)
  }

  # ----------------------------------------------------------
  # 4. Run exactly the two requested contrasts
  # ----------------------------------------------------------
  run_sporadic <- run_one_contrast("Sporadic_PD")
  run_healthy <- run_one_contrast("Healthy_Control")
  runs <- list(run_sporadic, run_healthy)

  all_results <- rbindlist(lapply(runs, `[[`, "result"), use.names = TRUE, fill = TRUE)
  all_detectability <- rbindlist(lapply(runs, `[[`, "detectability"), use.names = TRUE, fill = TRUE)
  audit <- rbindlist(lapply(runs, `[[`, "audit"), use.names = TRUE, fill = TRUE)

  stopifnot(
    nrow(audit) == 2L,
    all(all_results$group_1 == "LRRK2_PD"),
    all(sort(unique(all_results$contrast)) == sort(c(
      "LRRK2_PD_vs_Sporadic_PD", "LRRK2_PD_vs_Healthy_Control"
    )))
  )

  # ----------------------------------------------------------
  # 5. Save validated outputs only
  # ----------------------------------------------------------
  all_results_file <- file.path(work_dir, "PROJECT314_PLASMA_LRRK2_PRIMARY_ALL_RESULTS.csv")
  significant_file <- file.path(work_dir, "PROJECT314_PLASMA_LRRK2_PRIMARY_FDR_LT_0_05.csv")
  detectability_file <- file.path(work_dir, "PROJECT314_PLASMA_LRRK2_PRIMARY_DETECTABILITY.csv")
  counts_file <- file.path(work_dir, "PROJECT314_PLASMA_LRRK2_PRIMARY_COUNTS.csv")
  summary_file <- file.path(work_dir, "PROJECT314_PLASMA_LRRK2_PRIMARY_SUMMARY.md")
  script_copy <- file.path(work_dir, basename(script_source))

  fwrite(all_results, all_results_file, na = "")
  fwrite(all_results[BH_FDR < 0.05], significant_file, na = "")
  fwrite(all_detectability, detectability_file, na = "")
  fwrite(audit, counts_file, na = "")

  signal_names <- c("ITGB2", "TLR3", "GPNMB", "GPX1", "TMEM106A", "PRL", "CHIT1", "OLR1", "DDC")
  signal_table <- all_results[toupper(Assay) %chin% signal_names,
    .(contrast, Assay, OlinkID, log2FC, CI95_low, CI95_high, raw_P, BH_FDR, direction)]
  setorder(signal_table, contrast, BH_FDR)

  summary_lines <- c(
    "# Project 314 plasma primary LRRK2 analysis", "",
    "## Locked method",
    "- Input: plasma baseline NPX_PRIMARY",
    "- Model: NPX_PRIMARY ~ group + ANALYSIS_AGE + SEX",
    "- Effect: LRRK2_PD minus comparator",
    "- limma with eBayes(robust = TRUE)",
    "- Eligibility recalculated separately per contrast: >=80% non-missing in both groups and >=50% above LOD in at least one group",
    "- BH-FDR calculated separately within each contrast", "",
    "## Results", md_table(audit), "",
    "## Prespecified CSF-prioritized proteins in plasma", md_table(signal_table), "",
    "## Validation",
    "- Locked plasma cohort counts reproduced.",
    "- Positive log2FC means higher plasma NPX in LRRK2_PD.",
    "- Both design matrices were full rank.",
    "- Only the two requested contrasts were run."
  )
  writeLines(summary_lines, summary_file, useBytes = TRUE)

  if (!file.copy(script_source, script_copy, overwrite = FALSE)) {
    stop("Validated results exist in the temporary directory, but the R script could not be copied.")
  }

  dir.create(output_dir, recursive = FALSE, showWarnings = FALSE)
  publish_files <- c(
    all_results_file, significant_file, detectability_file,
    counts_file, summary_file, script_copy
  )
  publish_ok <- file.copy(publish_files, output_dir, overwrite = FALSE)
  if (!all(publish_ok)) stop("Could not publish one or more validated outputs.")

  cat("Project 314 plasma LRRK2 primary analysis complete.\n")
  cat(normalizePath(file.path(output_dir, basename(summary_file))), "\n")
}

run_project314_final_plasma_lrrk2()
