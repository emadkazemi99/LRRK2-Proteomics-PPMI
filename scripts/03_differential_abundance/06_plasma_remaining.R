#!/usr/bin/env Rscript
# ============================================================
# PPMI Project 314 plasma — lock remaining manuscript analyses
#
# Uses finalized plasma analysis-ready data and locked primary results.
# Does NOT rebuild QC, technical collapse, or 5-MAD.
# Does NOT refit the two locked primary M0 contrasts.
# No CSF-plasma, ROC, ML, longitudinal, progression, or figures.
# reactome.db is intentionally NOT used.
# ============================================================

required_packages <- c(
  "arrow", "data.table", "dplyr", "readxl", "limma", "statmod",
  "sandwich", "fgsea", "msigdbr", "AnnotationDbi", "org.Hs.eg.db"
)
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1L), quietly = TRUE)
]
if (length(missing_packages)) {
  stop(
    "Missing required R package(s): ", paste(missing_packages, collapse = ", "),
    "\nCRAN: install.packages(c('arrow','data.table','dplyr','readxl','sandwich','msigdbr'))",
    "\nBioconductor: BiocManager::install(c('limma','statmod','fgsea','AnnotationDbi','org.Hs.eg.db'))",
    "\nreactome.db is not required."
  )
}

suppressPackageStartupMessages({
  library(arrow)
  library(data.table)
  library(dplyr)
  library(readxl)
  library(limma)
  library(sandwich)
  library(fgsea)
  library(msigdbr)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
})

run_project314_plasma_remaining <- function() {
  options(width = 180, scipen = 999)
  seed_used <- 1355489862L
  set.seed(seed_used)

  # ----------------------------------------------------------
  # 1. Locked files
  # ----------------------------------------------------------
  download_dir <- "work"
  plasma_dir <- file.path(download_dir, "PROJECT314_PLASMA_BASELINE_ANALYSIS_READY_20260922_v3")
  participants_file <- file.path(plasma_dir, "PROJECT314_PLASMA_BASELINE_PARTICIPANTS.csv")
  assays_file <- file.path(plasma_dir, "PROJECT314_PLASMA_BASELINE_ASSAYS.csv")
  values_file <- file.path(plasma_dir, "PROJECT314_PLASMA_BASELINE_VALUES.parquet")
  mapping_file <- file.path(download_dir, "01_PROJECT314_BASELINE_GROUP_MAPPING_CURATED_GENETIC_20260920.csv")
  curated_file <- file.path(download_dir, "PPMI_Curated_Data_Cut_Public_20260511.xlsx")
  curated_sheet <- "20260511"
  locked_primary_file <- file.path(
    download_dir, "PROJECT314_FINAL_PLASMA_LRRK2_PRIMARY_20260922",
    "PROJECT314_PLASMA_LRRK2_PRIMARY_ALL_RESULTS.csv"
  )
  script_source <- "scripts/03_differential_abundance/06_plasma_remaining.R"
  output_dir <- file.path(download_dir, "PROJECT314_FINAL_PLASMA_LRRK2_SECTION_20260922")

  required_inputs <- c(
    participants_file, assays_file, values_file, mapping_file,
    curated_file, locked_primary_file, script_source
  )
  if (!all(file.exists(required_inputs))) {
    stop("Missing required input(s):\n", paste(required_inputs[!file.exists(required_inputs)], collapse = "\n"))
  }
  if (dir.exists(output_dir)) stop("Output directory already exists; refusing to overwrite: ", output_dir)

  work_dir <- tempfile("PROJECT314_PLASMA_SECTION_WORK_", tmpdir = download_dir)
  dir.create(work_dir, recursive = TRUE, showWarnings = FALSE)
  on.exit(if (dir.exists(work_dir)) unlink(work_dir, recursive = TRUE, force = TRUE), add = TRUE)

  # ----------------------------------------------------------
  # 2. Helpers
  # ----------------------------------------------------------
  normalize_patno <- function(x) {
    y <- trimws(as.character(x)); y <- sub("\\.0+$", "", y)
    y[y %in% c("", "NA", "N/A")] <- NA_character_; y
  }
  as_flag <- function(x) {
    z <- toupper(trimws(as.character(x)))
    ifelse(z %in% c("TRUE", "T", "1", "1.0", "YES", "Y"), TRUE,
           ifelse(z %in% c("FALSE", "F", "0", "0.0", "NO", "N"), FALSE, NA))
  }
  to_num <- function(x) suppressWarnings(as.numeric(as.character(x)))
  safe_name <- function(x) gsub("[^A-Za-z0-9_]+", "_", x)
  require_columns <- function(x, columns, label) {
    missing <- setdiff(columns, names(x))
    if (length(missing)) stop(label, " lacks: ", paste(missing, collapse = ", "))
  }
  md_table <- function(x) {
    x <- as.data.frame(x, stringsAsFactors = FALSE)
    if (!nrow(x)) return("_None._")
    x[] <- lapply(x, function(v) gsub("\\|", "/", ifelse(is.na(v), "", as.character(v))))
    c(
      paste0("| ", paste(names(x), collapse = " | "), " |"),
      paste0("| ", paste(rep("---", ncol(x)), collapse = " | "), " |"),
      apply(x, 1L, function(r) paste0("| ", paste(r, collapse = " | "), " |"))
    )
  }
  atomic_fwrite <- function(x, filename) {
    path <- file.path(work_dir, filename); tmp <- paste0(path, ".tmp")
    fwrite(x, tmp, na = ""); if (!file.rename(tmp, path)) stop("Cannot finalize ", filename)
  }
  atomic_write <- function(x, filename) {
    path <- file.path(work_dir, filename); tmp <- paste0(path, ".tmp")
    writeLines(x, tmp, useBytes = TRUE); if (!file.rename(tmp, path)) stop("Cannot finalize ", filename)
  }

  # ----------------------------------------------------------
  # 3. Final mapping, plasma eligibility, curated covariates
  # ----------------------------------------------------------
  participants <- fread(participants_file, na.strings = c("", "NA", "N/A"), check.names = FALSE)
  mapping <- fread(mapping_file, na.strings = c("", "NA", "N/A"), check.names = FALSE)
  assays <- fread(assays_file, na.strings = c("", "NA", "N/A"), check.names = FALSE)

  require_columns(participants, c("PATNO", "PRIMARY_SAMPLE_ELIGIBLE", "ANALYSIS_AGE", "SEX"), "Plasma participants")
  require_columns(mapping, c("PATNO", "FINAL_GROUP", "G2019S_ONLY_SENSITIVITY_FLAG"), "Final mapping")
  require_columns(assays, c("OlinkID", "Assay", "UniProt", "Panel"), "Plasma assays")

  participants[, PATNO := normalize_patno(PATNO)]
  mapping[, PATNO := normalize_patno(PATNO)]
  assays[, OlinkID := trimws(as.character(OlinkID))]
  if (anyNA(participants$PATNO) || anyDuplicated(participants$PATNO)) stop("Invalid PATNO in plasma participants.")
  if (anyNA(mapping$PATNO) || anyDuplicated(mapping$PATNO)) stop("Invalid PATNO in final mapping.")
  if (anyNA(assays$OlinkID) || anyDuplicated(assays$OlinkID)) stop("Invalid OlinkID in plasma assays.")

  map_small <- mapping[, .(
    PATNO,
    FINAL_GROUP_MAP = trimws(as.character(FINAL_GROUP)),
    G2019S = as_flag(G2019S_ONLY_SENSITIVITY_FLAG)
  )]
  participants <- merge(participants, map_small, by = "PATNO", all.x = TRUE, sort = FALSE)
  participants[, PRIMARY_SAMPLE_ELIGIBLE := as_flag(PRIMARY_SAMPLE_ELIGIBLE)]
  participants[, ANALYSIS_AGE := to_num(ANALYSIS_AGE)]
  participants[, SEX := trimws(as.character(SEX))]

  copied_group_conflicts <- if ("FINAL_GROUP" %in% names(participants)) {
    participants[
      !is.na(FINAL_GROUP_MAP) & !is.na(FINAL_GROUP) &
        trimws(as.character(FINAL_GROUP)) != FINAL_GROUP_MAP,
      .N
    ]
  } else 0L
  participants[, FINAL_GROUP := FINAL_GROUP_MAP]

  groups <- c("Healthy_Control", "Sporadic_PD", "LRRK2_PD", "LRRK2_Prodromal")
  participants[, ELIGIBLE4 :=
    PRIMARY_SAMPLE_ELIGIBLE == TRUE & FINAL_GROUP %chin% groups &
      !is.na(ANALYSIS_AGE) & !is.na(SEX) & SEX != ""]

  expected_counts <- data.table(
    FINAL_GROUP = groups,
    EXPECTED_N = c(74L, 362L, 54L, 122L)
  )
  observed_counts <- participants[ELIGIBLE4 == TRUE, .(OBSERVED_N = .N), by = FINAL_GROUP]
  count_check <- merge(expected_counts, observed_counts, by = "FINAL_GROUP", all.x = TRUE)
  count_check[is.na(OBSERVED_N), OBSERVED_N := 0L]
  if (any(count_check$EXPECTED_N != count_check$OBSERVED_N)) {
    stop("Plasma locked counts changed: ", paste0(
      count_check$FINAL_GROUP, "=", count_check$OBSERVED_N,
      " expected ", count_check$EXPECTED_N, collapse = "; "))
  }

  curated <- as.data.table(read_excel(curated_file, sheet = curated_sheet, na = c("", "NA")))
  require_columns(curated, c("PATNO", "EVENT_ID", "duration_yrs", "LEDD", "CSFSAA"), "Curated data")
  curated[, PATNO := normalize_patno(PATNO)]
  curated[, EVENT_ID := trimws(as.character(EVENT_ID))]
  clinical <- curated[EVENT_ID == "BL", .(
    PATNO,
    duration_yrs = to_num(duration_yrs),
    LEDD = to_num(LEDD),
    CSFSAA = trimws(as.character(CSFSAA))
  )]
  if (anyNA(clinical$PATNO) || anyDuplicated(clinical$PATNO)) stop("Curated BL has missing or duplicated PATNO.")
  clinical[, SAA_STATUS := fifelse(
    CSFSAA == "1", "Positive",
    fifelse(CSFSAA == "0", "Negative",
      fifelse(CSFSAA == "2", "Inconclusive",
        fifelse(CSFSAA == "3", "MSA_like", "Missing")))
  )]
  participants <- merge(
    participants,
    clinical[, .(PATNO, duration_yrs, LEDD, SAA_STATUS)],
    by = "PATNO", all.x = TRUE, sort = FALSE
  )
  participants[is.na(SAA_STATUS), SAA_STATUS := "Missing"]

  # ----------------------------------------------------------
  # 4. Compact plasma matrix for eligible four-group participants
  # ----------------------------------------------------------
  cohort_ids <- participants[ELIGIBLE4 == TRUE, PATNO]
  values_ds <- open_dataset(values_file, format = "parquet")
  require_columns(values_ds, c("PATNO", "OlinkID", "NPX_PRIMARY", "ABOVE_LOD_PRIMARY"), "Plasma values")
  values <- values_ds |>
    dplyr::filter(PATNO %in% cohort_ids) |>
    dplyr::select(PATNO, OlinkID, NPX_PRIMARY, ABOVE_LOD_PRIMARY) |>
    dplyr::collect() |>
    as.data.table()
  values[, PATNO := normalize_patno(PATNO)]
  values[, OlinkID := trimws(as.character(OlinkID))]
  values[, NPX_PRIMARY := to_num(NPX_PRIMARY)]
  values[, ABOVE_LOD_PRIMARY := as_flag(ABOVE_LOD_PRIMARY)]
  if (anyDuplicated(values, by = c("PATNO", "OlinkID"))) stop("Duplicate PATNO x OlinkID in plasma values.")
  if (!setequal(unique(values$PATNO), cohort_ids)) stop("At least one eligible plasma participant is absent from values.")

  olink_ids <- sort(unique(values$OlinkID))
  patient_ids <- sort(unique(values$PATNO))
  idx <- cbind(match(values$OlinkID, olink_ids), match(values$PATNO, patient_ids))
  NPX <- matrix(NA_real_, length(olink_ids), length(patient_ids), dimnames = list(olink_ids, patient_ids))
  ABV <- matrix(NA, length(olink_ids), length(patient_ids), dimnames = list(olink_ids, patient_ids))
  NPX[idx] <- values$NPX_PRIMARY
  ABV[idx] <- values$ABOVE_LOD_PRIMARY
  rm(values, idx); invisible(gc())

  assay_metadata <- unique(assays[, .(
    OlinkID,
    Assay = trimws(as.character(Assay)),
    UniProt = trimws(as.character(UniProt)),
    Panel = trimws(as.character(Panel))
  )], by = "OlinkID")

  # ----------------------------------------------------------
  # 5. Limma engine; eligibility recalculated per comparison
  # ----------------------------------------------------------
  calculate_eligibility <- function(test_ids, ref_ids) {
    test_ids <- intersect(test_ids, colnames(NPX)); ref_ids <- intersect(ref_ids, colnames(NPX))
    if (!length(test_ids) || !length(ref_ids)) stop("Empty comparison group.")
    nn_test <- rowMeans(!is.na(NPX[, test_ids, drop = FALSE]))
    nn_ref <- rowMeans(!is.na(NPX[, ref_ids, drop = FALSE]))
    # Locked CSF/plasma rule: denominator is every participant in that group.
    lod_test <- rowSums(ABV[, test_ids, drop = FALSE] == TRUE, na.rm = TRUE) / length(test_ids)
    lod_ref <- rowSums(ABV[, ref_ids, drop = FALSE] == TRUE, na.rm = TRUE) / length(ref_ids)
    data.table(
      OlinkID = rownames(NPX),
      percent_nonmissing_test = 100 * nn_test,
      percent_nonmissing_ref = 100 * nn_ref,
      percent_above_LOD_test = 100 * lod_test,
      percent_above_LOD_ref = 100 * lod_ref,
      eligible = nn_test >= 0.80 & nn_ref >= 0.80 & (lod_test >= 0.50 | lod_ref >= 0.50)
    )
  }

  run_limma <- function(
    contrast, test_label, ref_label, test_ids, ref_ids,
    extra_covariates = character(), assay_override = NULL
  ) {
    test_ids <- intersect(test_ids, colnames(NPX)); ref_ids <- intersect(ref_ids, colnames(NPX))
    if (length(intersect(test_ids, ref_ids))) stop("Groups overlap in ", contrast)
    cohort <- participants[match(c(test_ids, ref_ids), PATNO)]
    cohort[, GROUP := factor(
      ifelse(PATNO %chin% test_ids, "TEST", "REF"), levels = c("REF", "TEST"))]
    model_vars <- c("ANALYSIS_AGE", "SEX", extra_covariates)
    complete <- complete.cases(cohort[, ..model_vars])
    dropped_test <- sum(!complete & cohort$GROUP == "TEST")
    dropped_ref <- sum(!complete & cohort$GROUP == "REF")
    cohort <- cohort[complete]
    cohort[, SEX := factor(SEX)]
    if ("SAA_STATUS" %in% extra_covariates) {
      cohort[, SAA_STATUS := factor(SAA_STATUS, levels = c("Negative", "Positive"))]
    }
    test_used <- cohort[GROUP == "TEST", PATNO]; ref_used <- cohort[GROUP == "REF", PATNO]
    if (length(test_used) < 3L || length(ref_used) < 3L) stop("Too few participants in ", contrast)

    eligibility <- calculate_eligibility(test_used, ref_used)
    eligible <- eligibility[eligible == TRUE, OlinkID]
    if (!is.null(assay_override)) eligible <- intersect(eligible, assay_override)
    if (!length(eligible)) stop("No eligible assays in ", contrast)

    expression <- NPX[eligible, cohort$PATNO, drop = FALSE]
    formula_text <- paste("~ GROUP +", paste(model_vars, collapse = " + "))
    design <- model.matrix(as.formula(formula_text), data = cohort)
    if (qr(design)$rank != ncol(design)) stop("Design not full rank in ", contrast)
    if (!"GROUPTEST" %in% colnames(design)) stop("GROUPTEST coefficient absent in ", contrast)

    fit <- eBayes(lmFit(expression, design), robust = TRUE)
    result <- as.data.table(topTable(
      fit, coef = "GROUPTEST", number = Inf, sort.by = "none",
      adjust.method = "none", confint = TRUE
    ), keep.rownames = "OlinkID")
    setnames(
      result,
      c("logFC", "CI.L", "CI.R", "AveExpr", "t", "P.Value", "B"),
      c("log2FC", "CI95_low", "CI95_high", "average_NPX", "moderated_t", "raw_P", "B_statistic")
    )
    result[, BH_FDR := p.adjust(raw_P, "BH")]
    result <- merge(result, assay_metadata, by = "OlinkID", all.x = TRUE, sort = FALSE)
    result <- merge(result, eligibility, by = "OlinkID", all.x = TRUE, sort = FALSE)
    result[, `:=`(
      contrast = contrast,
      group_1 = test_label,
      group_0 = ref_label,
      N_group_1 = length(test_used),
      N_group_0 = length(ref_used),
      covariates = paste(model_vars, collapse = " + "),
      direction = fifelse(log2FC > 0, paste0("Higher_in_", test_label),
                          fifelse(log2FC < 0, paste0("Higher_in_", ref_label), "No_difference"))
    )]
    result[, ABS_EFFECT_ORDER := abs(log2FC)]
    setorder(result, BH_FDR, raw_P, -ABS_EFFECT_ORDER)
    result[, `:=`(rank_within_contrast = seq_len(.N), ABS_EFFECT_ORDER = NULL)]

    metadata <- data.table(
      contrast = contrast, group_1 = test_label, group_0 = ref_label,
      N_group_1 = length(test_used), N_group_0 = length(ref_used),
      dropped_group_1 = dropped_test, dropped_group_0 = dropped_ref,
      covariates = paste(model_vars, collapse = " + "),
      assays_tested = nrow(result),
      raw_P_lt_0_05 = sum(result$raw_P < 0.05),
      FDR_lt_0_05 = sum(result$BH_FDR < 0.05),
      increased_FDR = sum(result$BH_FDR < 0.05 & result$log2FC > 0),
      decreased_FDR = sum(result$BH_FDR < 0.05 & result$log2FC < 0)
    )
    list(result = result, metadata = metadata, eligibility = eligibility)
  }

  group_ids <- function(group) participants[ELIGIBLE4 == TRUE & FINAL_GROUP == group, PATNO]
  HC <- group_ids("Healthy_Control")
  SPD <- group_ids("Sporadic_PD")
  LPD <- group_ids("LRRK2_PD")
  PRO <- group_ids("LRRK2_Prodromal")
  G2019 <- participants[ELIGIBLE4 == TRUE & FINAL_GROUP == "LRRK2_PD" & G2019S == TRUE, PATNO]

  # ----------------------------------------------------------
  # 6. Read and validate locked M0; never refit it
  # ----------------------------------------------------------
  locked_all <- fread(locked_primary_file, na.strings = c("", "NA"), check.names = FALSE)
  require_columns(
    locked_all,
    c("contrast", "OlinkID", "Assay", "UniProt", "log2FC", "CI95_low", "CI95_high",
      "moderated_t", "raw_P", "BH_FDR", "N_group_1", "N_group_0"),
    "Locked primary results"
  )
  locked_specs <- data.table(
    contrast = c("LRRK2_PD_vs_Sporadic_PD", "LRRK2_PD_vs_Healthy_Control"),
    N_group_1_expected = c(54L, 54L),
    N_group_0_expected = c(362L, 74L),
    assays_expected = c(2301L, 2308L)
  )
  locked_validation <- locked_all[, .(
    N_group_1 = unique(N_group_1), N_group_0 = unique(N_group_0),
    assays = .N, unique_assays = uniqueN(OlinkID),
    missing_statistics = sum(!is.finite(log2FC) | !is.finite(moderated_t) | !is.finite(raw_P) | !is.finite(BH_FDR))
  ), by = contrast]
  locked_validation <- merge(locked_specs, locked_validation, by = "contrast", all.x = TRUE)
  locked_validation[, valid :=
    N_group_1 == N_group_1_expected & N_group_0 == N_group_0_expected &
      assays == assays_expected & unique_assays == assays_expected & missing_statistics == 0]
  if (anyNA(locked_validation$valid) || !all(locked_validation$valid)) stop("Locked primary validation failed.")
  M0_SPD <- locked_all[contrast == "LRRK2_PD_vs_Sporadic_PD"]
  M0_HC <- locked_all[contrast == "LRRK2_PD_vs_Healthy_Control"]
  primary_metadata <- locked_all[, .(
    group_1 = unique(group_1), group_0 = unique(group_0),
    N_group_1 = unique(N_group_1), N_group_0 = unique(N_group_0),
    dropped_group_1 = 0L, dropped_group_0 = 0L,
    covariates = "ANALYSIS_AGE + SEX (locked M0)",
    assays_tested = .N,
    raw_P_lt_0_05 = sum(raw_P < 0.05),
    FDR_lt_0_05 = sum(BH_FDR < 0.05),
    increased_FDR = sum(BH_FDR < 0.05 & log2FC > 0),
    decreased_FDR = sum(BH_FDR < 0.05 & log2FC < 0)
  ), by = contrast]

  # ----------------------------------------------------------
  # 7. New discovery and genetic-restriction contrasts
  # ----------------------------------------------------------
  R_PRO_HC <- run_limma(
    "LRRK2_Prodromal_vs_Healthy_Control", "LRRK2_Prodromal", "Healthy_Control", PRO, HC)
  R_PRO_LPD <- run_limma(
    "LRRK2_Prodromal_vs_LRRK2_PD", "LRRK2_Prodromal", "LRRK2_PD", PRO, LPD)
  R_G_HC <- run_limma(
    "G2019S_PD_vs_Healthy_Control", "G2019S_PD", "Healthy_Control", G2019, HC)
  R_G_SPD <- run_limma(
    "G2019S_PD_vs_Sporadic_PD", "G2019S_PD", "Sporadic_PD", G2019, SPD)

  # ----------------------------------------------------------
  # 8. M1/M2 robustness on identical complete-case participants
  # ----------------------------------------------------------
  sensitivity_ids <- participants[
    ELIGIBLE4 == TRUE & FINAL_GROUP %chin% c("LRRK2_PD", "Sporadic_PD") &
      !is.na(duration_yrs) & !is.na(LEDD), PATNO]
  sens_lpd <- intersect(LPD, sensitivity_ids); sens_spd <- intersect(SPD, sensitivity_ids)
  m0_assays <- M0_SPD$OlinkID
  R_M1 <- run_limma(
    "LRRK2_PD_vs_Sporadic_PD_M1_duration", "LRRK2_PD", "Sporadic_PD",
    sens_lpd, sens_spd, "duration_yrs", m0_assays)
  R_M2 <- run_limma(
    "LRRK2_PD_vs_Sporadic_PD_M2_duration_LEDD", "LRRK2_PD", "Sporadic_PD",
    sens_lpd, sens_spd, c("duration_yrs", "LEDD"), m0_assays)
  if (!setequal(R_M1$result$OlinkID, R_M2$result$OlinkID)) stop("M1 and M2 tested different assays.")

  principal_ids <- unique(c(M0_SPD[BH_FDR < 0.05, OlinkID],
                            assay_metadata[toupper(Assay) %chin% c("DDC", "AOC3", "AGER"), OlinkID]))
  m0m1m2 <- Reduce(function(x, y) merge(x, y, by = "OlinkID", all = TRUE), list(
    M0_SPD[OlinkID %chin% principal_ids, .(OlinkID, Assay, M0_log2FC = log2FC, M0_CI_low = CI95_low,
      M0_CI_high = CI95_high, M0_P = raw_P, M0_FDR = BH_FDR)],
    R_M1$result[OlinkID %chin% principal_ids, .(OlinkID, M1_log2FC = log2FC, M1_CI_low = CI95_low,
      M1_CI_high = CI95_high, M1_P = raw_P, M1_FDR = BH_FDR)],
    R_M2$result[OlinkID %chin% principal_ids, .(OlinkID, M2_log2FC = log2FC, M2_CI_low = CI95_low,
      M2_CI_high = CI95_high, M2_P = raw_P, M2_FDR = BH_FDR)]
  ))
  m0m1m2[, `:=`(
    M1_same_direction = sign(M1_log2FC) == sign(M0_log2FC),
    M2_same_direction = sign(M2_log2FC) == sign(M0_log2FC),
    M1_over_M0 = M1_log2FC / M0_log2FC,
    M2_over_M0 = M2_log2FC / M0_log2FC
  )]

  # ----------------------------------------------------------
  # 9. Targeted DDC/PRL LEDD associations with HC3 SE
  # ----------------------------------------------------------
  targeted_names <- c("DDC", "PRL")
  targeted_ids <- lapply(targeted_names, function(p) assay_metadata[toupper(Assay) == p, unique(OlinkID)])
  if (any(lengths(targeted_ids) != 1L)) stop("DDC or PRL does not map to exactly one plasma OlinkID.")
  targeted_ledd <- rbindlist(lapply(seq_along(targeted_names), function(i) {
    protein <- targeted_names[[i]]; oid <- targeted_ids[[i]]
    d <- copy(participants[PATNO %chin% LPD, .(PATNO, ANALYSIS_AGE, SEX, duration_yrs, LEDD)])
    d[, NPX_PRIMARY := NPX[oid, match(PATNO, colnames(NPX))]]
    d <- d[complete.cases(d)]
    d[, `:=`(LEDD_per_100mg = LEDD / 100, SEX = factor(SEX))]
    fit <- lm(NPX_PRIMARY ~ LEDD_per_100mg + duration_yrs + ANALYSIS_AGE + SEX, data = d)
    robust_vcov <- sandwich::vcovHC(fit, type = "HC3")
    beta <- coef(fit); robust_se <- sqrt(diag(robust_vcov)); df <- df.residual(fit)
    p_value <- 2 * pt(abs(beta / robust_se), df = df, lower.tail = FALSE)
    crit <- qt(0.975, df = df)
    data.table(
      Protein = protein, OlinkID = oid, N = nrow(d), N_LEDD_zero = sum(d$LEDD == 0),
      LEDD_beta_per_100mg = beta[["LEDD_per_100mg"]],
      LEDD_HC3_SE = robust_se[["LEDD_per_100mg"]],
      LEDD_CI95_low = beta[["LEDD_per_100mg"]] - crit * robust_se[["LEDD_per_100mg"]],
      LEDD_CI95_high = beta[["LEDD_per_100mg"]] + crit * robust_se[["LEDD_per_100mg"]],
      LEDD_raw_P = p_value[["LEDD_per_100mg"]],
      duration_beta = beta[["duration_yrs"]],
      duration_raw_P = p_value[["duration_yrs"]],
      model_R2 = summary(fit)$r.squared
    )
  }))
  targeted_ledd[, LEDD_BH_FDR_2 := p.adjust(LEDD_raw_P, "BH")]

  # ----------------------------------------------------------
  # 10. SAA robustness
  # ----------------------------------------------------------
  saa_counts <- participants[
    ELIGIBLE4 == TRUE & FINAL_GROUP %chin% c("LRRK2_PD", "Sporadic_PD"),
    .(N = .N), by = .(FINAL_GROUP, SAA_STATUS)
  ][order(FINAL_GROUP, SAA_STATUS)]
  saa_supported <- participants[SAA_STATUS %chin% c("Positive", "Negative"), PATNO]
  R_SAA_ADJ <- run_limma(
    "LRRK2_PD_vs_Sporadic_PD_SAA_adjusted", "LRRK2_PD", "Sporadic_PD",
    intersect(LPD, saa_supported), intersect(SPD, saa_supported), "SAA_STATUS")
  lpd_pos <- participants[ELIGIBLE4 == TRUE & FINAL_GROUP == "LRRK2_PD" & SAA_STATUS == "Positive", PATNO]
  lpd_neg <- participants[ELIGIBLE4 == TRUE & FINAL_GROUP == "LRRK2_PD" & SAA_STATUS == "Negative", PATNO]
  R_SAA_WITHIN <- NULL
  if (length(lpd_pos) >= 10L && length(lpd_neg) >= 10L) {
    R_SAA_WITHIN <- run_limma(
      "LRRK2_PD_SAA_positive_vs_negative", "LRRK2_PD_SAA_positive", "LRRK2_PD_SAA_negative",
      lpd_pos, lpd_neg)
  }

  # ----------------------------------------------------------
  # 11. Target proteins across relevant results
  # ----------------------------------------------------------
  target_proteins <- c("ITGB2", "TLR3", "GPNMB", "GPX1", "TMEM106A", "PRL", "CHIT1", "DDC", "AOC3", "AGER")
  new_runs <- list(R_PRO_HC, R_PRO_LPD, R_G_HC, R_G_SPD, R_M1, R_M2, R_SAA_ADJ)
  if (!is.null(R_SAA_WITHIN)) new_runs <- c(new_runs, list(R_SAA_WITHIN))
  new_results <- rbindlist(lapply(new_runs, `[[`, "result"), use.names = TRUE, fill = TRUE)
  new_metadata <- rbindlist(lapply(new_runs, `[[`, "metadata"), use.names = TRUE, fill = TRUE)
  target_results <- rbindlist(list(M0_SPD, M0_HC, new_results), use.names = TRUE, fill = TRUE)[
    toupper(Assay) %chin% target_proteins,
    .(contrast, Assay, OlinkID, log2FC, CI95_low, CI95_high, raw_P, BH_FDR, direction)
  ][order(contrast, BH_FDR)]

  # ----------------------------------------------------------
  # 12. Assay-to-gene mapping used by the corrected plasma GSEA
  # ----------------------------------------------------------
  gsea_inputs <- list(
    LRRK2_PD_vs_Sporadic_PD = M0_SPD,
    LRRK2_PD_vs_Healthy_Control = M0_HC,
    LRRK2_Prodromal_vs_Healthy_Control = R_PRO_HC$result,
    LRRK2_Prodromal_vs_LRRK2_PD = R_PRO_LPD$result
  )
  used_assays <- unique(rbindlist(gsea_inputs, use.names = TRUE, fill = TRUE)[, .(OlinkID, Assay, UniProt)])
  split_uniprot <- function(x) {
    if (is.na(x) || !nzchar(trimws(x))) return(character())
    y <- trimws(unlist(strsplit(x, "[;,[:space:]]+"))); y <- sub("-\\d+$", "", y)
    unique(y[nzchar(y)])
  }
  all_uniprot <- unique(unlist(lapply(used_assays$UniProt, split_uniprot)))
  uniprot_map <- suppressMessages(as.data.table(AnnotationDbi::select(
    org.Hs.eg.db::org.Hs.eg.db, keys = all_uniprot, keytype = "UNIPROT",
    columns = c("ENTREZID", "SYMBOL")
  )))
  uniprot_map <- unique(uniprot_map[!is.na(ENTREZID) & !is.na(SYMBOL), .(
    UNIPROT = as.character(UNIPROT), ENTREZID = as.character(ENTREZID),
    SYMBOL = toupper(as.character(SYMBOL)))])
  assay_symbols <- unique(toupper(used_assays$Assay))
  assay_symbols <- assay_symbols[!is.na(assay_symbols) & nzchar(assay_symbols)]
  symbol_map <- suppressMessages(as.data.table(AnnotationDbi::select(
    org.Hs.eg.db::org.Hs.eg.db, keys = assay_symbols, keytype = "SYMBOL",
    columns = c("ENTREZID", "SYMBOL")
  )))
  symbol_map <- unique(symbol_map[!is.na(ENTREZID) & !is.na(SYMBOL), .(
    QUERY_SYMBOL = toupper(as.character(SYMBOL)), ENTREZID = as.character(ENTREZID),
    SYMBOL = toupper(as.character(SYMBOL)))])

  map_one_assay <- function(oid, assay, uniprot) {
    assay_key <- toupper(trimws(assay)); tokens <- split_uniprot(uniprot)
    candidates <- unique(uniprot_map[UNIPROT %chin% tokens, .(ENTREZID, SYMBOL)])
    if (nrow(candidates) == 1L) return(data.table(OlinkID = oid, ENTREZID = candidates$ENTREZID,
      GENE_SYMBOL = candidates$SYMBOL, mapping_status = "mapped_uniprot"))
    if (nrow(candidates) > 1L) {
      matched <- candidates[SYMBOL == assay_key]
      if (nrow(matched) == 1L) return(data.table(OlinkID = oid, ENTREZID = matched$ENTREZID,
        GENE_SYMBOL = matched$SYMBOL, mapping_status = "mapped_uniprot_assay_resolved"))
      return(data.table(OlinkID = oid, ENTREZID = NA_character_, GENE_SYMBOL = NA_character_,
        mapping_status = "ambiguous_uniprot"))
    }
    fallback <- unique(symbol_map[QUERY_SYMBOL == assay_key, .(ENTREZID, SYMBOL)])
    if (nrow(fallback) == 1L) return(data.table(OlinkID = oid, ENTREZID = fallback$ENTREZID,
      GENE_SYMBOL = fallback$SYMBOL, mapping_status = "mapped_assay_symbol"))
    data.table(OlinkID = oid, ENTREZID = NA_character_, GENE_SYMBOL = NA_character_,
      mapping_status = ifelse(nrow(fallback) > 1L, "ambiguous_assay_symbol", "unmapped"))
  }
  mapping_details <- rbindlist(lapply(seq_len(nrow(used_assays)), function(i) {
    map_one_assay(used_assays$OlinkID[[i]], used_assays$Assay[[i]], used_assays$UniProt[[i]])
  }))

  # ----------------------------------------------------------
  # 13. Validated compact outputs and final Markdown
  # ----------------------------------------------------------
  atomic_fwrite(locked_validation, "LOCKED_PRIMARY_VALIDATION.csv")
  atomic_fwrite(count_check, "PLASMA_COHORT_COUNTS.csv")
  analysis_counts <- rbindlist(list(primary_metadata, new_metadata), use.names = TRUE, fill = TRUE)
  atomic_fwrite(analysis_counts, "ANALYSIS_COUNTS.csv")
  atomic_fwrite(new_results, "NEW_LIMMA_ALL_RESULTS.csv")
  atomic_fwrite(new_results[BH_FDR < 0.05], "NEW_LIMMA_FDR_SIGNIFICANT.csv")
  atomic_fwrite(target_results, "TARGET_PROTEINS_ALL_RELEVANT_CONTRASTS.csv")
  atomic_fwrite(m0m1m2, "M0_M1_M2_PRINCIPAL_FINDINGS.csv")
  atomic_fwrite(targeted_ledd, "TARGETED_LEDD_DDC_PRL_HC3.csv")
  atomic_fwrite(saa_counts, "SAA_COUNTS.csv")
  atomic_fwrite(mapping_details, "GSEA_ASSAY_GENE_MAPPING.csv")

  significant_list <- new_results[
    contrast %chin% c(
      "LRRK2_Prodromal_vs_Healthy_Control", "LRRK2_Prodromal_vs_LRRK2_PD",
      "G2019S_PD_vs_Healthy_Control", "G2019S_PD_vs_Sporadic_PD") & BH_FDR < 0.05,
    .(contrast, Assay, OlinkID, log2FC, CI95_low, CI95_high, raw_P, BH_FDR, direction)
  ][order(contrast, BH_FDR)]

  summary_lines <- c(
    "# Project 314 plasma proteomic alterations in LRRK2", "",
    "## Locked inputs and method",
    "- Plasma input: finalized NPX_PRIMARY analysis-ready resource.",
    "- Code 6 and explicit SampleQC failures excluded; Code 7 retained.",
    "- Below-LOD quantitative NPX retained.",
    "- Eligibility recalculated per contrast: >=80% non-missing in both groups and >=50% above LOD in at least one group; denominator = all participants in that group.",
    "- limma eBayes(robust=TRUE); BH-FDR separately within each contrast.",
    "- Locked primary M0 results were read and validated, not refitted.",
    "- Gene mapping is saved for the corrected plasma GSEA in scripts/05_pathway_enrichment.",
    paste0("- Copied plasma FINAL_GROUP conflicts with latest mapping: ", copied_group_conflicts, ". Latest mapping used."), "",
    "## Plasma cohort counts", md_table(count_check), "",
    "## Locked primary validation", md_table(locked_validation), "",
    "## Analysis counts", md_table(analysis_counts), "",
    "## Complete FDR-significant prodromal and G2019S findings", md_table(significant_list), "",
    "## Primary CSF proteins plus DDC, AOC3 and AGER", md_table(target_results), "",
    "## M0/M1/M2 comparison", md_table(m0m1m2), "",
    "## Targeted LEDD associations with HC3 robust SE", md_table(targeted_ledd), "",
    "## SAA counts", md_table(saa_counts), "",
    "## Interpretation boundary",
    "G2019S, clinical-adjustment and SAA models are secondary robustness analyses and do not replace the locked primary age- and sex-adjusted M0 results. No cross-biofluid analysis was performed."
  )
  atomic_write(summary_lines, "PROJECT314_FINAL_PLASMA_LRRK2_SECTION_SUMMARY.md")
  atomic_write(capture.output(sessionInfo()), "sessionInfo.txt")
  if (!file.copy(script_source, file.path(work_dir, basename(script_source)), overwrite = FALSE)) {
    stop("Could not copy the analysis script into the validated output directory.")
  }

  # Publish only after all analyses and outputs succeed.
  if (!file.rename(work_dir, output_dir)) stop("Could not publish validated output directory.")
  cat("Project 314 final plasma remaining analyses complete.\n")
  cat(normalizePath(file.path(output_dir, "PROJECT314_FINAL_PLASMA_LRRK2_SECTION_SUMMARY.md")), "\n")
}

run_project314_plasma_remaining()
