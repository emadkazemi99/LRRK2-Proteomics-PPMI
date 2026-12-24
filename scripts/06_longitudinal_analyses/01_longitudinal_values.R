#!/usr/bin/env Rscript
# PPMI Project 314: targeted 9-marker longitudinal CSF analysis
# Prepare historical nine-protein longitudinal QC-passed values, including all sampling visits.

pkgs <- c("arrow", "data.table", "dplyr", "lmerTest", "emmeans")
missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Install: ", paste(missing, collapse = ", "))
suppressPackageStartupMessages({
  library(arrow); library(data.table); library(dplyr)
  library(lmerTest); library(emmeans)
})

input_dir <- "work"
raw_file <- file.path(input_dir, "project314.parquet")
participant_file <- file.path(input_dir, "PROJECT314_CSF_BASELINE_PARTICIPANTS.csv")
assay_file <- file.path(input_dir, "PROJECT314_CSF_BASELINE_ASSAYS.csv")
baseline_file <- file.path(input_dir, "PROJECT314_CSF_BASELINE_VALUES.parquet")
output_dir <- file.path(input_dir, "PROJECT314_TARGETED_LONGITUDINAL_CSF_20260921")
stopifnot(file.exists(raw_file), file.exists(participant_file), file.exists(assay_file), file.exists(baseline_file))
if (dir.exists(output_dir)) stop("Output folder already exists; refusing to overwrite: ", output_dir)
dir.create(output_dir)

norm_patno <- function(x) sub("\\.0+$", "", trimws(as.character(x)))
is_true <- function(x) toupper(trimws(as.character(x))) %in% c("TRUE", "T", "1")
has_code <- function(x, code) grepl(paste0("(^|\\|)", code, "(\\||$)"), gsub("\\s+", "", as.character(x)))
is_fail <- function(x) toupper(trimws(as.character(x))) %in% c("FAIL", "FAILED")
first_num <- function(x) if (length(x)) as.numeric(x[1]) else NA_real_

markers <- data.table(
  Protein = c("ITGB2", "TLR3", "GPNMB", "GPX1", "TMEM106A", "OLR1", "PRL", "CHIT1", "DDC"),
  OlinkID = c("OID45166", "OID44327", "OID44692", "OID44693", "OID44329", "OID44826", "OID44871", "OID45071", "OID44598"),
  Marker_class = c(rep("Primary", 5), "Secondary", "Primary", "Secondary", "Secondary")
)
time_map <- c(BL = 0, V08 = 3, V10 = 4, V12 = 5, V14 = 7, V16 = 9, V18 = 11)
analysis_groups <- c("LRRK2_PD", "Sporadic_PD", "LRRK2_Prodromal")

p <- fread(participant_file, na.strings = c("", "NA"))
p$PATNO <- norm_patno(p$PATNO)
cohort <- p[
  is_true(PRIMARY_SAMPLE_ELIGIBLE) & FINAL_GROUP %in% analysis_groups,
  .(PATNO, GROUP = FINAL_GROUP, BASELINE_AGE = as.numeric(ANALYSIS_AGE), SEX = as.character(SEX))
]
stopifnot(!anyDuplicated(cohort$PATNO), !anyNA(cohort$BASELINE_AGE), !anyNA(cohort$SEX))
n_locked <- cohort[, .(N = uniqueN(PATNO)), by = GROUP]
stopifnot(
  n_locked[GROUP == "LRRK2_PD", N] == 93L,
  n_locked[GROUP == "Sporadic_PD", N] == 458L,
  n_locked[GROUP == "LRRK2_Prodromal", N] == 121L
)

thresholds <- fread(assay_file)[OlinkID %in% markers$OlinkID, .(OlinkID, LOWER_5MAD, UPPER_5MAD)]
stopifnot(nrow(thresholds) == 9L, !anyNA(thresholds$LOWER_5MAD), !anyNA(thresholds$UPPER_5MAD))

ds <- open_dataset(raw_file, format = "parquet")
patno_numeric <- as.numeric(cohort$PATNO)

# Code 6 is a participant-visit exclusion. Code 7 is retained.
flags <- ds |>
  filter(.data$PATNO %in% patno_numeric, .data$SampleType == "SAMPLE", .data$AssayType == "assay") |>
  select(PATNO, EVENT_ID, LAB_QC_FLAG) |> distinct() |> collect() |> as.data.table()
flags$PATNO <- norm_patno(flags$PATNO)
flags$EVENT_ID <- trimws(as.character(flags$EVENT_ID))
flags <- flags[, .(
  CODE6_ANY = any(has_code(LAB_QC_FLAG, "6"), na.rm = TRUE),
  CODE7_ANY = any(has_code(LAB_QC_FLAG, "7"), na.rm = TRUE)
), by = .(PATNO, EVENT_ID)]

# Read only the nine required proteins, then apply primary QC and median-collapse.
x <- ds |>
  filter(
    .data$PATNO %in% patno_numeric,
    .data$SampleType == "SAMPLE",
    .data$AssayType == "assay",
    .data$OlinkID %in% markers$OlinkID
  ) |>
  select(PATNO, EVENT_ID, OlinkID, NPX, LOD, SampleQC, AssayQC,
         Normalization, SampleBlockQCFail, BlockQCFail) |>
  collect() |> as.data.table()

x$PATNO <- norm_patno(x$PATNO)
x$EVENT_ID <- trimws(as.character(x$EVENT_ID))
x$NPX <- as.numeric(x$NPX)
x$LOD <- as.numeric(x$LOD)
x <- x[EVENT_ID %in% names(time_map)]
x <- merge(x, cohort, by = "PATNO", all.x = TRUE, sort = FALSE)
x <- merge(x, flags, by = c("PATNO", "EVENT_ID"), all.x = TRUE, sort = FALSE)
x$technical_valid <-
  toupper(trimws(as.character(x$SampleQC))) == "PASS" &
  toupper(trimws(as.character(x$Normalization))) != "EXCLUDED" &
  !is_fail(x$AssayQC) &
  (is.na(x$SampleBlockQCFail) | x$SampleBlockQCFail <= 1L) &
  (is.na(x$BlockQCFail) | x$BlockQCFail <= 1L) &
  !x$CODE6_ANY

long <- x[, .(
  NPX_QC_NOMAD = if (any(technical_valid & !is.na(NPX))) median(NPX[technical_valid & !is.na(NPX)]) else NA_real_,
  LOD = if (any(technical_valid & !is.na(LOD))) median(LOD[technical_valid & !is.na(LOD)]) else NA_real_,
  CODE6_ANY = any(CODE6_ANY),
  CODE7_ANY = any(CODE7_ANY),
  SAMPLE_QC_FAILURE_ANY = any(is_fail(SampleQC)),
  ASSAY_OR_BLOCK_FAILURE_ANY = any(!technical_valid & !CODE6_ANY)
), by = .(PATNO, EVENT_ID, GROUP, BASELINE_AGE, SEX, OlinkID)]

long <- merge(long, markers, by = "OlinkID", all.x = TRUE, sort = FALSE)
long <- merge(long, thresholds, by = "OlinkID", all.x = TRUE, sort = FALSE)
long$YEARS_FROM_BL <- unname(time_map[long$EVENT_ID])
long$NPX_LONGITUDINAL_PRIMARY <- ifelse(
  !is.na(long$NPX_QC_NOMAD) &
    long$NPX_QC_NOMAD >= long$LOWER_5MAD &
    long$NPX_QC_NOMAD <= long$UPPER_5MAD,
  long$NPX_QC_NOMAD, NA_real_
)
long$ABOVE_LOD <- !is.na(long$NPX_LONGITUDINAL_PRIMARY) &
  !is.na(long$LOD) &
  long$NPX_LONGITUDINAL_PRIMARY > long$LOD
setorder(long, PATNO, EVENT_ID, OlinkID)
stopifnot(!anyDuplicated(long[, .(PATNO, EVENT_ID, OlinkID)]))

# Mandatory baseline validation against locked NPX_PRIMARY.
locked <- open_dataset(baseline_file, format = "parquet") |>
  filter(.data$OlinkID %in% markers$OlinkID) |>
  select(PATNO, OlinkID, NPX_PRIMARY) |> collect() |> as.data.table()
locked$PATNO <- norm_patno(locked$PATNO)
locked <- locked[PATNO %in% cohort$PATNO]
check <- merge(
  long[EVENT_ID == "BL", .(PATNO, OlinkID, NPX_LONGITUDINAL_PRIMARY)],
  locked,
  by = c("PATNO", "OlinkID"),
  all = TRUE
)
baseline_agrees <- (is.na(check$NPX_LONGITUDINAL_PRIMARY) & is.na(check$NPX_PRIMARY)) |
  (!is.na(check$NPX_LONGITUDINAL_PRIMARY) & !is.na(check$NPX_PRIMARY) &
     abs(check$NPX_LONGITUDINAL_PRIMARY - check$NPX_PRIMARY) < 1e-10)
if (any(!baseline_agrees)) stop("Baseline validation failed: NPX values disagree with locked NPX_PRIMARY.")

fwrite(long, file.path(output_dir, "PROJECT314_TARGETED_LONGITUDINAL_CSF_VALUES.csv"), na = "")
