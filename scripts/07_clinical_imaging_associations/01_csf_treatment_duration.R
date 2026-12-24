#!/usr/bin/env Rscript

# Project 314: baseline CSF LEDD and disease-duration associations.
# Final eleven-protein HC3 regression and BH families.

pkgs <- c(
  "arrow", "data.table", "dplyr", "readxl", "lmerTest", "emmeans",
  "lmtest", "sandwich"
)
missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Install missing package(s): ", paste(missing, collapse = ", "))
suppressPackageStartupMessages({
  library(arrow); library(data.table); library(dplyr); library(readxl)
  library(lmerTest); library(emmeans); library(lmtest); library(sandwich)
})

d <- "work"
participants_file <- file.path(
  d, "PROJECT314_CSF_BASELINE_PARTICIPANTS_CURATED_GENETIC_20260920.csv"
)
baseline_values_file <- file.path(d, "PROJECT314_CSF_BASELINE_VALUES.parquet")
curated_file <- file.path(d, "PPMI_Curated_Data_Cut_Public_20260511.xlsx")

next_dir <- function(path) {
  if (!dir.exists(path)) return(path)
  i <- 2L
  repeat {
    z <- paste0(path, "_v", i)
    if (!dir.exists(z)) return(z)
    i <- i + 1L
  }
}
output_dir <- next_dir(file.path(d, "PROJECT314_UPDATED_11_PROTEIN_DOWNSTREAM_20261005"))
dir.create(output_dir, recursive = TRUE)
duration_csv <- file.path(output_dir, "PROJECT314_11PROTEIN_DURATION_LEDD_RESULTS.csv")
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
yes <- function(x) toupper(trimws(as.character(x))) %in% c("TRUE", "T", "1", "YES", "Y")
participants <- fread(participants_file, na.strings = c("", "NA"))
participants[, PATNO := patno(PATNO)]
cohort <- participants[
  yes(PRIMARY_SAMPLE_ELIGIBLE) &
    FINAL_GROUP %in% c("LRRK2_PD", "Sporadic_PD", "LRRK2_Prodromal"),
  .(PATNO, GROUP = FINAL_GROUP, BASELINE_AGE = num(ANALYSIS_AGE), SEX = as.character(SEX))
]
stopifnot(!anyDuplicated(cohort$PATNO), complete.cases(cohort))
counts <- cohort[, .(N = uniqueN(PATNO)), by = GROUP]
stopifnot(
  counts[GROUP == "LRRK2_PD", N] == 93L,
  counts[GROUP == "Sporadic_PD", N] == 458L,
  counts[GROUP == "LRRK2_Prodromal", N] == 121L
)
# Part 2: baseline LEDD and disease-duration associations in LRRK2-PD
# =============================================================================

lr <- cohort[GROUP == "LRRK2_PD",
  .(PATNO, BASELINE_AGE, SEX = factor(SEX))]
clinical <- as.data.table(read_excel(
  curated_file, sheet = "20260511", na = c("", "NA")
))[, .(
  PATNO = patno(PATNO), EVENT_ID = trimws(as.character(EVENT_ID)),
  Disease_duration_years = num(duration_yrs), LEDD_mg_day = num(LEDD)
)]
clinical <- clinical[
  EVENT_ID == "BL" & PATNO %in% lr$PATNO,
  .(PATNO, Disease_duration_years, LEDD_mg_day)
]
clinical[, LEDD_per_100mg := LEDD_mg_day / 100]
lr <- merge(lr, clinical, by = "PATNO", all.x = TRUE)

protein_values <- open_dataset(baseline_values_file, format = "parquet") |>
  filter(.data$OlinkID %in% markers$OlinkID) |>
  select(PATNO, OlinkID, NPX_PRIMARY) |>
  collect() |>
  as.data.table()
protein_values[, `:=`(
  PATNO = patno(PATNO), OlinkID = trimws(as.character(OlinkID)),
  NPX_PRIMARY = num(NPX_PRIMARY)
)]
protein_values <- protein_values[PATNO %in% lr$PATNO]
stopifnot(!anyDuplicated(protein_values[, .(PATNO, OlinkID)]))
protein_values <- merge(protein_values, markers, by = "OlinkID", all.x = TRUE)
analysis_data <- merge(protein_values, lr, by = "PATNO", all.x = TRUE)

model_formula <- NPX_PRIMARY ~ LEDD_per_100mg + Disease_duration_years +
  BASELINE_AGE + SEX

vif_values <- function(mm) {
  z <- mm[, colnames(mm) != "(Intercept)", drop = FALSE]
  setNames(vapply(seq_len(ncol(z)), function(j) {
    r2 <- summary(lm(z[, j] ~ z[, -j, drop = FALSE]))$r.squared
    1 / (1 - r2)
  }, numeric(1)), colnames(z))
}

duration_results <- rbindlist(lapply(seq_len(nrow(markers)), function(i) {
  z <- copy(analysis_data[OlinkID == markers$OlinkID[i]])
  z <- z[complete.cases(
    NPX_PRIMARY, LEDD_per_100mg, Disease_duration_years, BASELINE_AGE, SEX
  )]
  z[, SEX := droplevels(factor(SEX))]
  design <- model.matrix(model_formula, data = z)
  if (qr(design)$rank != ncol(design)) stop("Non-full-rank baseline model: ", markers$Protein[i])
  vif <- vif_values(design)
  fit <- lm(model_formula, data = z)
  robust <- lmtest::coeftest(fit, vcov. = sandwich::vcovHC(fit, type = "HC3"))
  q <- qt(0.975, df.residual(fit))
  rbindlist(lapply(c("LEDD_per_100mg", "Disease_duration_years"), function(term) {
    est <- robust[term, "Estimate"]
    se <- robust[term, "Std. Error"]
    data.table(
      Protein = markers$Protein[i], OlinkID = markers$OlinkID[i], Term = term,
      N = nobs(fit), Estimate = est, HC3_standard_error = se,
      CI95_low = est - q * se, CI95_high = est + q * se,
      Raw_P = robust[term, "Pr(>|t|)"],
      Pearson_r_LEDD_duration = cor(z$LEDD_per_100mg, z$Disease_duration_years),
      VIF_LEDD = unname(vif["LEDD_per_100mg"]),
      VIF_duration = unname(vif["Disease_duration_years"])
    )
  }))
}))
duration_results[, BH_FDR := p.adjust(Raw_P, method = "BH"), by = Term]
duration_results[, Protein_order := match(Protein, markers$Protein)]
duration_results[, Term_order := match(Term, c("LEDD_per_100mg", "Disease_duration_years"))]
setorder(duration_results, Term_order, Protein_order)
duration_results[, c("Protein_order", "Term_order") := NULL]
fwrite(duration_results, duration_csv, na = "")
