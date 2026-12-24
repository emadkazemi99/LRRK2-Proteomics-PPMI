#!/usr/bin/env Rscript
# Project 314: four-year longitudinal trajectories, 11 locked proteins.
# Identical QC, cohort definitions and mixed models; visits BL, V08 and V10.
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
raw_file <- file.path(d, "project314.parquet")
participants_file <- file.path(
  d, "PROJECT314_CSF_BASELINE_PARTICIPANTS_CURATED_GENETIC_20260920.csv"
)
assays_file <- file.path(d, "PROJECT314_CSF_BASELINE_ASSAYS.csv")
baseline_values_file <- file.path(d, "PROJECT314_CSF_BASELINE_VALUES.parquet")
curated_file <- file.path(d, "PPMI_Curated_Data_Cut_Public_20260511.xlsx")

old_long_dir <- file.path(d, "PROJECT314_TARGETED_LONGITUDINAL_CSF_20260921")
old_long_values_file <- file.path(old_long_dir, "PROJECT314_TARGETED_LONGITUDINAL_CSF_VALUES.csv")
inputs <- c(
  raw_file, participants_file, assays_file, baseline_values_file, curated_file,
  old_long_values_file
)
if (!all(file.exists(inputs))) {
  stop("Missing input(s):\n", paste(inputs[!file.exists(inputs)], collapse = "\n"))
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
old_proteins <- markers$Protein[1:9]
new_markers <- markers[Protein %in% c("IFI30", "MMP12")]
stopifnot(nrow(markers) == 11L, !anyDuplicated(markers$OlinkID))

patno <- function(x) sub("\\.0+$", "", trimws(as.character(x)))
num <- function(x) suppressWarnings(as.numeric(x))
yes <- function(x) toupper(trimws(as.character(x))) %in% c("TRUE", "T", "1", "YES", "Y")
has_code <- function(x, code) {
  grepl(paste0("(^|\\|)", code, "(\\||$)"), gsub("\\s+", "", as.character(x)))
}
is_fail <- function(x) toupper(trimws(as.character(x))) %in% c("FAIL", "FAILED")
first_num <- function(x) if (length(x)) as.numeric(x[1]) else NA_real_
fmt <- function(x, digits = 3L) {
  ifelse(is.na(x), "NA", ifelse(abs(x) < 0.001 & x != 0,
    formatC(x, format = "e", digits = 2), formatC(x, format = "f", digits = digits)))
}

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

# =============================================================================
# Part 1: longitudinal trajectories
# Reuse locked values for the original nine proteins; build only IFI30/MMP12.
# =============================================================================

long_old <- fread(old_long_values_file, na.strings = c("", "NA"))
long_old[, PATNO := patno(PATNO)]
long_old <- long_old[Protein %in% old_proteins & EVENT_ID %in% c("BL", "V08", "V10")]

thresholds <- fread(assays_file)[
  OlinkID %in% new_markers$OlinkID,
  .(OlinkID, LOWER_5MAD = num(LOWER_5MAD), UPPER_5MAD = num(UPPER_5MAD))
]
stopifnot(nrow(thresholds) == 2L, complete.cases(thresholds))

time_map <- c(BL = 0, V08 = 3, V10 = 4)
ds <- open_dataset(raw_file, format = "parquet")
patno_numeric <- as.numeric(cohort$PATNO)

flags <- ds |>
  filter(
    .data$PATNO %in% patno_numeric,
    .data$SampleType == "SAMPLE",
    .data$AssayType == "assay",
    .data$EVENT_ID %in% names(time_map)
  ) |>
  select(PATNO, EVENT_ID, LAB_QC_FLAG) |>
  distinct() |>
  collect() |>
  as.data.table()
flags[, `:=`(PATNO = patno(PATNO), EVENT_ID = trimws(as.character(EVENT_ID)))]
flags <- flags[, .(
  CODE6_ANY = any(has_code(LAB_QC_FLAG, "6"), na.rm = TRUE),
  CODE7_ANY = any(has_code(LAB_QC_FLAG, "7"), na.rm = TRUE)
), by = .(PATNO, EVENT_ID)]

x <- ds |>
  filter(
    .data$PATNO %in% patno_numeric,
    .data$SampleType == "SAMPLE",
    .data$AssayType == "assay",
    .data$EVENT_ID %in% names(time_map),
    .data$OlinkID %in% new_markers$OlinkID
  ) |>
  select(
    PATNO, EVENT_ID, OlinkID, NPX, LOD, SampleQC, AssayQC,
    Normalization, SampleBlockQCFail, BlockQCFail
  ) |>
  collect() |>
  as.data.table()
x[, `:=`(
  PATNO = patno(PATNO), EVENT_ID = trimws(as.character(EVENT_ID)),
  NPX = num(NPX), LOD = num(LOD)
)]
x <- merge(x, cohort, by = "PATNO", all.x = TRUE, sort = FALSE)
x <- merge(x, flags, by = c("PATNO", "EVENT_ID"), all.x = TRUE, sort = FALSE)
x[is.na(CODE6_ANY), CODE6_ANY := FALSE]
x[is.na(CODE7_ANY), CODE7_ANY := FALSE]
x[, technical_valid :=
  !is.na(SampleQC) & toupper(trimws(as.character(SampleQC))) == "PASS" &
  !is.na(Normalization) & toupper(trimws(as.character(Normalization))) != "EXCLUDED" &
  !is_fail(AssayQC) &
  (is.na(SampleBlockQCFail) | num(SampleBlockQCFail) <= 1) &
  (is.na(BlockQCFail) | num(BlockQCFail) <= 1) &
  !CODE6_ANY
]

long_new <- x[, .(
  NPX_QC_NOMAD = if (any(technical_valid & !is.na(NPX)))
    median(NPX[technical_valid & !is.na(NPX)]) else NA_real_,
  LOD = if (any(technical_valid & !is.na(LOD)))
    median(LOD[technical_valid & !is.na(LOD)]) else NA_real_,
  CODE6_ANY = any(CODE6_ANY),
  CODE7_ANY = any(CODE7_ANY)
), by = .(PATNO, EVENT_ID, GROUP, BASELINE_AGE, SEX, OlinkID)]
long_new <- merge(long_new, new_markers, by = "OlinkID", all.x = TRUE)
long_new <- merge(long_new, thresholds, by = "OlinkID", all.x = TRUE)
long_new[, YEARS_FROM_BL := unname(time_map[EVENT_ID])]
long_new[, NPX_LONGITUDINAL_PRIMARY := fifelse(
  !is.na(NPX_QC_NOMAD) & NPX_QC_NOMAD >= LOWER_5MAD & NPX_QC_NOMAD <= UPPER_5MAD,
  NPX_QC_NOMAD, NA_real_
)]
stopifnot(!anyDuplicated(long_new[, .(PATNO, EVENT_ID, OlinkID)]))

# Baseline must agree exactly with locked NPX_PRIMARY for the two added proteins.
locked_new <- open_dataset(baseline_values_file, format = "parquet") |>
  filter(.data$OlinkID %in% new_markers$OlinkID) |>
  select(PATNO, OlinkID, NPX_PRIMARY) |>
  collect() |>
  as.data.table()
locked_new[, PATNO := patno(PATNO)]
locked_new <- locked_new[PATNO %in% cohort$PATNO]
baseline_check <- merge(
  long_new[EVENT_ID == "BL", .(PATNO, OlinkID, NPX_LONGITUDINAL_PRIMARY)],
  locked_new, by = c("PATNO", "OlinkID"), all = TRUE
)
ok <- (is.na(baseline_check$NPX_LONGITUDINAL_PRIMARY) & is.na(baseline_check$NPX_PRIMARY)) |
  (!is.na(baseline_check$NPX_LONGITUDINAL_PRIMARY) & !is.na(baseline_check$NPX_PRIMARY) &
     abs(baseline_check$NPX_LONGITUDINAL_PRIMARY - baseline_check$NPX_PRIMARY) < 1e-10)
if (any(!ok)) stop("Baseline validation failed for IFI30/MMP12.")

keep_long <- c(
  "PATNO", "EVENT_ID", "GROUP", "BASELINE_AGE", "SEX", "OlinkID",
  "Protein", "YEARS_FROM_BL", "NPX_LONGITUDINAL_PRIMARY"
)
long11 <- rbindlist(list(
  long_old[, ..keep_long], long_new[, ..keep_long]
), use.names = TRUE)
stopifnot(!anyDuplicated(long11[, .(PATNO, EVENT_ID, OlinkID)]))


# Restrict every analysis to the first four years, including both new assays.
stopifnot(all(long11$YEARS_FROM_BL %in% c(0,3,4)))
clinical <- as.data.table(readxl::read_excel(curated_file, sheet="20260511", range=readxl::cell_cols("A:AW")))
clinical <- clinical[,.(PATNO=patno(PATNO), EVENT_ID=trimws(as.character(EVENT_ID)), LEDD=num(LEDD))]
clinical <- clinical[PATNO %chin% cohort$PATNO & EVENT_ID %chin% names(time_map)]
stopifnot(!anyDuplicated(clinical, by=c("PATNO","EVENT_ID")))
long11 <- merge(long11,clinical,by=c("PATNO","EVENT_ID"),all.x=TRUE,sort=FALSE)
long11[, LEDD_per_100mg:=LEDD/100]
stopifnot(!anyDuplicated(long11[,.(PATNO,EVENT_ID,OlinkID)]), !any(long11$LEDD<0,na.rm=TRUE))
visit_audit <- unique(long11[!is.na(NPX_LONGITUDINAL_PRIMARY),.(PATNO,GROUP,EVENT_ID,YEARS_FROM_BL,LEDD)])[
  ,.(N_participants=uniqueN(PATNO),N_missing_LEDD=sum(!is.finite(LEDD))),by=.(GROUP,EVENT_ID,YEARS_FROM_BL)]

fit_longitudinal <- function(id, group1, group0, adjust_ledd=FALSE) {
  z <- copy(long11[
    OlinkID == id & GROUP %in% c(group1, group0) &
      !is.na(NPX_LONGITUDINAL_PRIMARY)
  ])
  if (adjust_ledd) z <- z[is.finite(LEDD_per_100mg)]
  stopifnot(all(z$YEARS_FROM_BL %in% c(0,3,4)))
  z[, GROUP := factor(GROUP, levels = c(group0, group1))]
  z[, SEX := factor(SEX)]
  fixed <- NPX_LONGITUDINAL_PRIMARY ~ GROUP * YEARS_FROM_BL + BASELINE_AGE + SEX
  if (adjust_ledd) fixed <- update(fixed, . ~ . + LEDD_per_100mg)
  design <- model.matrix(fixed, data = z)
  if (qr(design)$rank != ncol(design)) stop("Non-full-rank longitudinal model: ", id)
  fit <- lmerTest::lmer(update(fixed, . ~ . + (1 | PATNO)), data = z, REML = TRUE)
  if (!is.null(fit@optinfo$conv$lme4$messages)) stop("Non-converged longitudinal model: ", id)

  co <- as.data.frame(summary(fit)$coefficients)
  interaction_name <- grep("^GROUP.*:YEARS_FROM_BL$", rownames(co), value = TRUE)
  interaction <- co[interaction_name, , drop = FALSE]
  q <- qt(0.975, interaction[["df"]])
  trends <- as.data.table(summary(
    emtrends(fit, ~ GROUP, var = "YEARS_FROM_BL"), infer = c(TRUE, TRUE)
  ))
  at0 <- as.data.table(summary(contrast(
    emmeans(fit, ~ GROUP, at = list(YEARS_FROM_BL = 0)), "revpairwise"
  ), infer = c(TRUE, TRUE)))
  at4 <- as.data.table(summary(contrast(
    emmeans(fit, ~ GROUP, at = list(YEARS_FROM_BL = 4)), "revpairwise"
  ), infer = c(TRUE, TRUE)))
  a <- trends[GROUP == group1]
  b <- trends[GROUP == group0]

  data.table(
    Model = if (adjust_ledd) "Age_sex_LEDD" else "Age_sex",
    comparison = paste(group1, "vs", group0), group_1 = group1, group_0 = group0,
    Protein = markers[OlinkID == id, Protein], OlinkID = id,
    N_group_1_participants = uniqueN(z[GROUP == group1, PATNO]),
    N_group_1_observations = z[GROUP == group1, .N],
    N_group_0_participants = uniqueN(z[GROUP == group0, PATNO]),
    N_group_0_observations = z[GROUP == group0, .N],
    slope_group_1 = first_num(a[["YEARS_FROM_BL.trend"]]),
    slope_group_1_lower = first_num(a[["lower.CL"]]),
    slope_group_1_upper = first_num(a[["upper.CL"]]),
    slope_group_1_P = first_num(a[["p.value"]]),
    slope_group_0 = first_num(b[["YEARS_FROM_BL.trend"]]),
    slope_group_0_lower = first_num(b[["lower.CL"]]),
    slope_group_0_upper = first_num(b[["upper.CL"]]),
    slope_group_0_P = first_num(b[["p.value"]]),
    interaction_group1_minus_group0 = interaction[["Estimate"]],
    interaction_lower = interaction[["Estimate"]] - q * interaction[["Std. Error"]],
    interaction_upper = interaction[["Estimate"]] + q * interaction[["Std. Error"]],
    interaction_P = interaction[["Pr(>|t|)"]],
    difference_at_BL_group1_minus_group0 = first_num(at0[["estimate"]]),
    difference_at_BL_lower = first_num(at0[["lower.CL"]]),
    difference_at_BL_upper = first_num(at0[["upper.CL"]]),
    difference_at_BL_P = first_num(at0[["p.value"]]),
    difference_at_year4_group1_minus_group0 = first_num(at4[["estimate"]]),
    difference_at_year4_lower = first_num(at4[["lower.CL"]]),
    difference_at_year4_upper = first_num(at4[["upper.CL"]]),
    difference_at_year4_P = first_num(at4[["p.value"]])
  )
}

# Separate BH families of 11 interaction tests and 11 year-four differences,
# matching the original article. Raw p-values and 95% CIs remain available.
run_longitudinal <- function(group1,group0,adjust_ledd) {
  x <- rbindlist(lapply(markers$OlinkID,fit_longitudinal,group1=group1,group0=group0,adjust_ledd=adjust_ledd))
  x[, interaction_BH_FDR:=p.adjust(interaction_P,"BH")]
  x[, year4_BH_FDR:=p.adjust(difference_at_year4_P,"BH")]
  x
}
results <- rbindlist(list(
  run_longitudinal("LRRK2_PD","Sporadic_PD",FALSE),
  run_longitudinal("LRRK2_Prodromal","LRRK2_PD",FALSE),
  run_longitudinal("LRRK2_PD","Sporadic_PD",TRUE),
  run_longitudinal("LRRK2_Prodromal","LRRK2_PD",TRUE)
))
stopifnot(nrow(results)==44L,all(results[, .N, by=.(Model,comparison)]$N==11L),
          all(is.finite(results$interaction_P)),all(is.finite(results$difference_at_year4_P)))
a <- results[Model=="Age_sex"]
b <- results[Model=="Age_sex_LEDD"]
keys <- c("comparison","Protein","OlinkID")
prefix <- function(x,p) {
  x <- copy(x)
  cols <- setdiff(names(x),keys)
  setnames(x,cols,paste0(p,cols))
  x
}
comparison <- merge(prefix(a,"Primary_"),prefix(b,"LEDD_"),by=keys)
stopifnot(nrow(comparison)==22L)
out <- file.path(d,"PROJECT314_11PROTEIN_LONGITUDINAL_0_TO_4_YEARS")
if(dir.exists(out)) stop("Output folder already exists: ",out)
dir.create(out,recursive=TRUE)
fwrite(results,file.path(out,"LONGITUDINAL_0_TO_4_YEARS_ALL_RESULTS.csv"))
fwrite(comparison,file.path(out,"LONGITUDINAL_0_TO_4_YEARS_LEDD_COMPARISON.csv"))
fwrite(visit_audit,file.path(out,"VISIT_COUNTS.csv"))
print(results[,.(Model,comparison,Protein,interaction_group1_minus_group0,interaction_P,interaction_BH_FDR,
  difference_at_year4_group1_minus_group0,difference_at_year4_P,year4_BH_FDR)])
cat("Completed: ",out,"\n",sep="")
