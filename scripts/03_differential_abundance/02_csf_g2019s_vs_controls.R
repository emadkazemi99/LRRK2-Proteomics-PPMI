#!/usr/bin/env Rscript
# ============================================================
# PPMI Project 314 CSF
# Final baseline G2019S-PD vs Healthy Control
# Locked curated-genetic mapping: CURATED_GENETIC_20260920
# ============================================================

suppressPackageStartupMessages({
  library(arrow)
  library(data.table)
  library(dplyr)
  library(limma)
})

# ---- Locked inputs -------------------------------------------------------
input_dir <- "work"
participants_file <- file.path(
  input_dir, "PROJECT314_CSF_BASELINE_PARTICIPANTS_CURATED_GENETIC_20260920.csv"
)
assays_file <- file.path(input_dir, "PROJECT314_CSF_BASELINE_ASSAYS.csv")
values_file <- file.path(input_dir, "PROJECT314_CSF_BASELINE_VALUES.parquet")

output_dir <- file.path(
  input_dir, "PROJECT314_G2019S_PD_VS_HEALTHY_CONTROL_CURATED_GENETIC_20260920"
)

stopifnot(
  file.exists(participants_file), file.exists(assays_file), file.exists(values_file)
)
if (dir.exists(output_dir)) {
  stop("Output directory already exists; refusing to overwrite: ", output_dir)
}
dir.create(output_dir, recursive = TRUE)

as_flag <- function(x) {
  z <- toupper(trimws(as.character(x)))
  z %in% c("TRUE", "T", "1", "YES", "Y")
}

fmt_p <- function(x) formatC(x, format = "g", digits = 4)
fmt_n <- function(x) formatC(x, format = "f", digits = 4)

# ---- Locked cohort -------------------------------------------------------
participants <- fread(participants_file, na.strings = c("", "NA"))
required_participant_columns <- c(
  "PATNO", "FINAL_GROUP", "G2019S_ONLY_SENSITIVITY_FLAG",
  "PRIMARY_SAMPLE_ELIGIBLE", "ANALYSIS_AGE", "SEX"
)
stopifnot(all(required_participant_columns %in% names(participants)))

participants[, PATNO := trimws(as.character(PATNO))]
participants[, PRIMARY_ELIGIBLE := as_flag(PRIMARY_SAMPLE_ELIGIBLE)]
participants[, G2019S_FLAG := as_flag(G2019S_ONLY_SENSITIVITY_FLAG)]
participants[, ANALYSIS_AGE := as.numeric(ANALYSIS_AGE)]
participants[, SEX := trimws(as.character(SEX))]

stopifnot(!anyNA(participants$PATNO), !anyDuplicated(participants$PATNO))

cohort <- participants[
  PRIMARY_ELIGIBLE & !is.na(ANALYSIS_AGE) & !is.na(SEX) & SEX != "" &
    ((FINAL_GROUP == "LRRK2_PD" & G2019S_FLAG) |
       FINAL_GROUP == "Healthy_Control"),
  .(PATNO, FINAL_GROUP, ANALYSIS_AGE, SEX)
]
cohort[, GROUP := fifelse(FINAL_GROUP == "LRRK2_PD", "G2019S_PD", "Healthy_Control")]

stopifnot(!anyDuplicated(cohort$PATNO))
cohort_counts <- cohort[, .(N = .N), by = GROUP]
stopifnot(
  cohort_counts[GROUP == "G2019S_PD", N] == 84L,
  cohort_counts[GROUP == "Healthy_Control", N] == 117L
)

# ---- Extract only selected analysis-ready baseline values ----------------
values_ds <- arrow::open_dataset(values_file, format = "parquet")
values <- values_ds |>
  dplyr::filter(.data$PATNO %in% cohort$PATNO) |>
  dplyr::select(
    .data$PATNO, .data$OlinkID, .data$NPX_PRIMARY, .data$LOD
  ) |>
  dplyr::collect() |>
  as.data.table()

values[, PATNO := trimws(as.character(PATNO))]
values[, OlinkID := trimws(as.character(OlinkID))]
stopifnot(!anyDuplicated(values, by = c("PATNO", "OlinkID")))

model_data <- merge(values, cohort, by = "PATNO", all = FALSE)
stopifnot(
  uniqueN(model_data[GROUP == "G2019S_PD", PATNO]) == 84L,
  uniqueN(model_data[GROUP == "Healthy_Control", PATNO]) == 117L
)

# ---- Contrast-specific eligibility on participant-level values -----------
detectability_long <- model_data[, .(
  N_group = .N,
  N_nonmissing = sum(!is.na(NPX_PRIMARY)),
  percent_nonmissing = 100 * mean(!is.na(NPX_PRIMARY)),
  N_above_LOD = sum(!is.na(NPX_PRIMARY) & !is.na(LOD) & NPX_PRIMARY > LOD),
  percent_above_LOD = 100 * mean(!is.na(NPX_PRIMARY) & !is.na(LOD) & NPX_PRIMARY > LOD)
), by = .(OlinkID, GROUP)]

detectability <- dcast(
  detectability_long,
  OlinkID ~ GROUP,
  value.var = c("N_group", "N_nonmissing", "percent_nonmissing", "N_above_LOD", "percent_above_LOD")
)

for (needed in c("Healthy_Control", "G2019S_PD")) {
  stopifnot(paste0("N_group_", needed) %in% names(detectability))
}

detectability[, eligible :=
  percent_nonmissing_G2019S_PD >= 80 &
  percent_nonmissing_Healthy_Control >= 80 &
  (percent_above_LOD_G2019S_PD >= 50 | percent_above_LOD_Healthy_Control >= 50)
]

assays <- fread(assays_file, na.strings = c("", "NA"))
stopifnot("OlinkID" %in% names(assays), !anyDuplicated(assays$OlinkID))
assays[, OlinkID := trimws(as.character(OlinkID))]
annotation_columns <- intersect(c("OlinkID", "Assay", "UniProt", "Panel"), names(assays))
detectability <- merge(
  detectability, assays[, ..annotation_columns], by = "OlinkID", all.x = TRUE
)
setorder(detectability, OlinkID)
fwrite(detectability, file.path(output_dir, "G2019S_PD_vs_Healthy_Control_DETECTABILITY.csv"), na = "")

eligible_ids <- detectability[eligible == TRUE, OlinkID]
stopifnot(length(eligible_ids) > 0L)

# ---- limma: positive coefficient = higher NPX in G2019S-PD --------------
wide <- dcast(
  model_data[OlinkID %in% eligible_ids],
  OlinkID ~ PATNO,
  value.var = "NPX_PRIMARY"
)
setkey(cohort, PATNO)
sample_ids <- setdiff(names(wide), "OlinkID")
stopifnot(setequal(sample_ids, cohort$PATNO))
setcolorder(wide, c("OlinkID", cohort$PATNO))

expression_matrix <- as.matrix(wide[, -"OlinkID"])
rownames(expression_matrix) <- wide$OlinkID
storage.mode(expression_matrix) <- "double"

pheno <- cohort[match(colnames(expression_matrix), PATNO)]
pheno[, GROUP := factor(GROUP, levels = c("Healthy_Control", "G2019S_PD"))]
pheno[, SEX := factor(SEX)]
stopifnot(!anyNA(pheno$GROUP), !anyNA(pheno$ANALYSIS_AGE), !anyNA(pheno$SEX))

design <- model.matrix(~ GROUP + ANALYSIS_AGE + SEX, data = pheno)
stopifnot(qr(design)$rank == ncol(design))
group_coefficient <- "GROUPG2019S_PD"
stopifnot(group_coefficient %in% colnames(design))

fit <- limma::lmFit(expression_matrix, design)
fit <- limma::eBayes(fit, robust = TRUE)
results <- as.data.table(
  limma::topTable(fit, coef = group_coefficient, number = Inf, sort.by = "P", confint = TRUE),
  keep.rownames = "OlinkID"
)
setnames(results, c("logFC", "P.Value", "adj.P.Val", "CI.L", "CI.R"),
         c("log2FC", "raw_P", "BH_FDR", "CI95_lower", "CI95_upper"), skip_absent = TRUE)
results[, contrast := "G2019S_PD_vs_Healthy_Control"]
results[, group_1 := "G2019S_PD"]
results[, group_0 := "Healthy_Control"]
results[, N_group_1 := 84L]
results[, N_group_0 := 117L]
results[, effect_definition := "Positive log2FC = higher NPX in G2019S_PD"]
results <- merge(results, detectability, by = "OlinkID", all.x = TRUE)
setorder(results, raw_P, OlinkID)
results[, rank := seq_len(.N)]

fwrite(results, file.path(output_dir, "G2019S_PD_vs_Healthy_Control_ALL_RESULTS.csv"), na = "")
fwrite(results[BH_FDR < 0.05], file.path(output_dir, "G2019S_PD_vs_Healthy_Control_FDR_LT_0_05.csv"), na = "")
fwrite(head(results, 30L), file.path(output_dir, "G2019S_PD_vs_Healthy_Control_TOP30.csv"), na = "")

primary_assays <- c("ITGB2", "TLR3", "GPNMB", "GPX1", "TMEM106A", "PRL", "CHIT1")
primary_results <- results[match(primary_assays, Assay)]
stopifnot(!anyNA(primary_results$OlinkID))
fwrite(primary_results, file.path(output_dir, "G2019S_PD_vs_Healthy_Control_7_PRIMARY_PROTEINS.csv"), na = "")

# ---- Minimal summary ------------------------------------------------------
n_fdr <- results[BH_FDR < 0.05, .N]
n_up <- results[BH_FDR < 0.05 & log2FC > 0, .N]
n_down <- results[BH_FDR < 0.05 & log2FC < 0, .N]
summary_lines <- c(
  "# Project 314 final G2019S-PD vs Healthy Control",
  "",
  "- Mapping tag: CURATED_GENETIC_20260920.",
  "- Input: locked baseline analysis-ready NPX_PRIMARY values.",
  "- Model: NPX_PRIMARY ~ group + ANALYSIS_AGE + SEX; limma eBayes(robust = TRUE).",
  "- Effect: G2019S-PD minus Healthy Control.",
  paste0("- N G2019S-PD: ", 84L, "; N Healthy Control: ", 117L, "."),
  paste0("- Eligible assays tested: ", nrow(results), "."),
  paste0("- Raw P < 0.05: ", sum(results$raw_P < 0.05), "."),
  paste0("- BH-FDR < 0.05: ", n_fdr, " (higher: ", n_up, "; lower: ", n_down, ")."),
  "",
  "## FDR-significant proteins",
  ""
)
if (n_fdr == 0L) {
  summary_lines <- c(summary_lines, "None.")
} else {
  sig <- results[BH_FDR < 0.05]
  summary_lines <- c(
    summary_lines,
    "| Assay | OlinkID | log2FC | 95% CI | raw P | BH-FDR | Direction |",
    "|---|---|---:|---|---:|---:|---|",
    vapply(seq_len(nrow(sig)), function(i) {
      r <- sig[i]
      paste0(
        "| ", r$Assay, " | ", r$OlinkID, " | ", fmt_n(r$log2FC),
        " | ", fmt_n(r$CI95_lower), " to ", fmt_n(r$CI95_upper),
        " | ", fmt_p(r$raw_P), " | ", fmt_p(r$BH_FDR),
        " | ", ifelse(r$log2FC > 0, "Higher in G2019S-PD", "Lower in G2019S-PD"), " |"
      )
    }, character(1))
  )
}
writeLines(summary_lines, file.path(output_dir, "PROJECT314_G2019S_PD_vs_Healthy_Control_SUMMARY.md"))

cat("Project 314 final G2019S-PD vs Healthy Control complete.\n")
cat(normalizePath(output_dir), "\n")
