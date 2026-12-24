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

clinical <- as.data.table(readxl::read_excel(curated_file, sheet="20260511", na=c("", "NA")))
clinical[, `:=`(PATNO=patno(PATNO), EVENT_ID=trimws(as.character(EVENT_ID)), LEDD=num(LEDD))]
out <- file.path("work", "outputs", "PROJECT314_11PROTEIN_LEDD_SENSITIVITY")
dir.create(out, recursive=TRUE, showWarnings=FALSE)
bl_ledd <- clinical[EVENT_ID=="BL", .(PATNO, LEDD_per_100mg=LEDD/100)]
stopifnot(!anyDuplicated(bl_ledd$PATNO))
baseline_analysis <- merge(baseline_analysis,bl_ledd,by="PATNO",all.x=TRUE,sort=FALSE)

dat_one <- function(id, symbol) {
  z <- merge(baseline_analysis,protein[OlinkID==id,
    .(PATNO,NPX_PRIMARY,BASELINE_PROTEIN_Z)],by="PATNO",sort=FALSE)
  need <- c("BILATERAL_PUTAMEN_SBR","NPX_PRIMARY","BASELINE_PROTEIN_Z",
            "DATSCAN_AGE","SEX","LEDD_per_100mg")
  z <- z[complete.cases(z[,..need])]
  z[, SEX:=droplevels(factor(SEX))]
  X <- model.matrix(~ DATSCAN_AGE + SEX + LEDD_per_100mg,data=z)
  if(qr(X)$rank!=ncol(X)) stop("Non-full-rank DaT design: ",symbol)
  rx <- lm.fit(X,rank(z$NPX_PRIMARY,ties.method="average"))$residuals
  ry <- lm.fit(X,rank(z$BILATERAL_PUTAMEN_SBR,ties.method="average"))$residuals
  rho <- cor(rx,ry)
  df <- nrow(z)-qr(X)$rank-1L
  p_rho <- 2*pt(-abs(rho*sqrt(df/(1-rho^2))),df)
  se_z <- 1/sqrt(nrow(z)-(qr(X)$rank-1L)-3L)
  ci_rho <- tanh(atanh(rho)+c(-1,1)*qnorm(.975)*se_z)
  fit <- lm(BILATERAL_PUTAMEN_SBR ~ BASELINE_PROTEIN_Z + DATSCAN_AGE + SEX + LEDD_per_100mg,data=z)
  b <- summary(fit)$coefficients["BASELINE_PROTEIN_Z",]
  ci_b <- confint(fit,"BASELINE_PROTEIN_Z")
  data.table(Protein=symbol,OlinkID=id,N=nrow(z),rho=rho,rho_low=ci_rho[1],
    rho_high=ci_rho[2],rho_P=p_rho,beta=b["Estimate"],beta_low=ci_b[1],
    beta_high=ci_b[2],beta_P=b["Pr(>|t|)"])
}
new_dat <- rbindlist(lapply(seq_len(nrow(markers)),function(i)
  dat_one(markers$OlinkID[i],markers$Protein[i])))
new_dat[, `:=`(rho_FDR=p.adjust(rho_P,"BH"),beta_FDR=p.adjust(beta_P,"BH"))]
old_rho <- fread("work/PROJECT314_LRRK2_PD_11PROTEIN_CLINICAL_ANALYSES_20261005/PROJECT314_11PROTEIN_PARTIAL_SPEARMAN_RESULTS.csv")
old_beta <- fread("work/PROJECT314_LRRK2_PD_11PROTEIN_CLINICAL_ANALYSES_20261005/PROJECT314_11PROTEIN_BASELINE_CLINICAL_RESULTS.csv")
old_rho <- old_rho[Outcome=="BILATERAL_PUTAMEN_SBR",.(Protein,old_rho=Partial_Spearman_r,old_rho_P=Raw_P,old_rho_FDR=BH_FDR)]
old_beta <- old_beta[Outcome=="BILATERAL_PUTAMEN_SBR",.(Protein,old_beta=Protein_beta_per_SD,old_beta_P=Raw_P,old_beta_FDR=BH_FDR)]
dat_compare <- merge(merge(new_dat,old_rho,by="Protein"),old_beta,by="Protein")
stopifnot(nrow(dat_compare)==11L)
fwrite(dat_compare,file.path(out,"DAT_LEDD_comparison.csv"))
cat("Completed.\n",out,"\n")
