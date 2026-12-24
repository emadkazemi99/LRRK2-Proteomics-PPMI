#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(readxl)
  library(arrow)
  library(dplyr)
  library(limma)
})

input <- "work"
output <- "work/outputs"
dir.create(output, recursive=TRUE, showWarnings=FALSE)
markers <- data.table(
  Protein = c("ITGB2", "TLR3", "GPNMB", "GPX1", "TMEM106A", "PRL", "CHIT1", "OLR1", "DDC", "IFI30", "MMP12"),
  OlinkID = c("OID45166", "OID44327", "OID44692", "OID44693", "OID44329", "OID44871", "OID45071", "OID44826", "OID44598", "OID43832", "OID43980")
)
patno <- function(x) sub("\\.0+$", "", trimws(as.character(x)))
num <- function(x) suppressWarnings(as.numeric(x))
flag <- function(x) toupper(trimws(as.character(x))) %in% c("TRUE", "T", "1", "YES", "Y")
has_code <- function(x, code) grepl(paste0("(^|\\|)", code, "(\\||$)"), gsub("\\s+", "", as.character(x)))
is_fail <- function(x) toupper(trimws(as.character(x))) %in% c("FAIL", "FAILED")

participants <- fread(file.path(input, "PROJECT314_CSF_BASELINE_PARTICIPANTS_CURATED_GENETIC_20260920.csv"))
participants[, PATNO := patno(PATNO)]
cohort <- participants[flag(PRIMARY_SAMPLE_ELIGIBLE) & FINAL_GROUP %chin% c("LRRK2_PD", "Sporadic_PD"),
                       .(PATNO, GROUP = FINAL_GROUP, SEX = as.character(SEX))]
stopifnot(!anyDuplicated(cohort$PATNO), cohort[GROUP == "LRRK2_PD", .N] == 93L,
          cohort[GROUP == "Sporadic_PD", .N] == 458L)

# Reuse the same nine-protein longitudinal analysis-ready values as the manuscript.
old <- fread(file.path(input, "PROJECT314_TARGETED_LONGITUDINAL_CSF_20260921",
                       "PROJECT314_TARGETED_LONGITUDINAL_CSF_VALUES.csv"))
old[, PATNO := patno(PATNO)]
old <- old[EVENT_ID == "V10" & PATNO %chin% cohort$PATNO & OlinkID %chin% markers$OlinkID]
visits <- unique(old[is.finite(NPX_LONGITUDINAL_PRIMARY), .(PATNO, GROUP)])
stopifnot(!anyDuplicated(visits$PATNO), visits[GROUP == "LRRK2_PD", .N] == 26L,
          visits[GROUP == "Sporadic_PD", .N] == 23L,
          all(visits$GROUP == cohort$GROUP[match(visits$PATNO, cohort$PATNO)]))
cohort <- cohort[PATNO %chin% visits$PATNO]

# IFI30 and MMP12 were processed with these identical QC rules in the 11-protein
# longitudinal update; only the V10 samples for these two assays are recovered here.
add_ids <- markers[Protein %chin% c("IFI30", "MMP12"), OlinkID]
assays <- fread(file.path(input, "PROJECT314_CSF_BASELINE_ASSAYS.csv"))
stopifnot(identical(assays$Assay[match(markers$OlinkID, assays$OlinkID)], markers$Protein))
thresholds <- assays[OlinkID %chin% add_ids, .(OlinkID, LOWER_5MAD, UPPER_5MAD)]
stopifnot(nrow(thresholds) == 2L, all(complete.cases(thresholds)))
ids <- as.numeric(cohort$PATNO)
ds <- open_dataset(file.path(input, "project314.parquet"))
selected <- ds |> filter(.data$PATNO %in% ids, .data$EVENT_ID == "V10",
                         .data$SampleType == "SAMPLE", .data$AssayType == "assay")
flags <- selected |> select(PATNO, EVENT_ID, LAB_QC_FLAG) |> distinct() |> collect() |> as.data.table()
flags[, PATNO := patno(PATNO)]
flags <- flags[, .(CODE6_ANY = any(has_code(LAB_QC_FLAG, "6"), na.rm = TRUE)), by = PATNO]
new <- selected |> filter(.data$OlinkID %in% add_ids) |>
  select(PATNO, OlinkID, NPX, LOD, SampleQC, AssayQC, Normalization, SampleBlockQCFail, BlockQCFail) |>
  collect() |> as.data.table()
new[, `:=`(PATNO = patno(PATNO), NPX = num(NPX), LOD = num(LOD))]
new <- merge(new, flags, by = "PATNO", all.x = TRUE)
stopifnot(!anyNA(new$CODE6_ANY))
new[, technical_valid := !is.na(SampleQC) & toupper(trimws(as.character(SampleQC))) == "PASS" &
      !is.na(Normalization) & toupper(trimws(as.character(Normalization))) != "EXCLUDED" &
      !is_fail(AssayQC) & (is.na(SampleBlockQCFail) | num(SampleBlockQCFail) <= 1) &
      (is.na(BlockQCFail) | num(BlockQCFail) <= 1) & !CODE6_ANY]
new <- new[, .(NPX_QC_NOMAD = if (any(technical_valid & !is.na(NPX))) median(NPX[technical_valid & !is.na(NPX)]) else NA_real_,
               LOD = if (any(technical_valid & !is.na(LOD))) median(LOD[technical_valid & !is.na(LOD)]) else NA_real_),
           by = .(PATNO, OlinkID)]
new <- merge(new, thresholds, by = "OlinkID")
new[, NPX_LONGITUDINAL_PRIMARY := fifelse(!is.na(NPX_QC_NOMAD) & NPX_QC_NOMAD >= LOWER_5MAD &
                                          NPX_QC_NOMAD <= UPPER_5MAD, NPX_QC_NOMAD, NA_real_)]
new[, ABOVE_LOD := !is.na(NPX_LONGITUDINAL_PRIMARY) & !is.na(LOD) & NPX_LONGITUDINAL_PRIMARY > LOD]
keep <- c("PATNO", "OlinkID", "NPX_LONGITUDINAL_PRIMARY", "ABOVE_LOD")
values <- rbindlist(list(old[PATNO %chin% cohort$PATNO, ..keep], new[, ..keep]), use.names = TRUE)
stopifnot(!anyDuplicated(values, by = c("PATNO", "OlinkID")))

# The curated dictionary defines duration_yrs at enrollment. Add the locked
# nominal follow-up time (four years), and use age and LEDD at V10.
clinical <- as.data.table(read_excel(file.path(input, "PPMI_Curated_Data_Cut_Public_20260511.xlsx"),
                                     sheet = "20260511", range = cell_cols("A:AW")))
clinical[, PATNO := patno(PATNO)]
clinical <- clinical[PATNO %chin% cohort$PATNO & EVENT_ID %chin% c("BL", "V10")]
stopifnot(!anyDuplicated(clinical, by = c("PATNO", "EVENT_ID")))
bl <- clinical[EVENT_ID == "BL", .(PATNO, BASELINE_DURATION = num(duration_yrs))]
v10 <- clinical[EVENT_ID == "V10", .(PATNO, AGE = num(age_at_visit), LEDD = num(LEDD),
                                     PDTRTMNT = num(PDTRTMNT), YEAR = num(YEAR),
                                     DURATION_RECORDED = num(duration_yrs), PRIMDIAG = num(PRIMDIAG))]
cohort <- merge(merge(cohort, bl, by = "PATNO", all.x = TRUE), v10, by = "PATNO", all.x = TRUE)
stopifnot(nrow(cohort) == 49L, all(cohort$YEAR == 4),
          all(cohort$BASELINE_DURATION == cohort$DURATION_RECORDED),
          all(complete.cases(cohort[, .(AGE, SEX, BASELINE_DURATION, LEDD)])))
cohort[, DURATION := BASELINE_DURATION + YEAR]
cohort[, `:=`(GROUP = factor(GROUP, levels = c("Sporadic_PD", "LRRK2_PD")), SEX = factor(SEX))]
design <- model.matrix(~ GROUP + AGE + SEX + DURATION + LEDD, data = cohort)
stopifnot(qr(design)$rank == ncol(design), "GROUPLRRK2_PD" %in% colnames(design))

# Same limma model and robust empirical Bayes as the primary robustness analysis.
# For the prespecified targeted panel, moderation and BH use these 11 assays.
npx <- matrix(NA_real_, nrow = nrow(markers), ncol = nrow(cohort),
              dimnames = list(markers$OlinkID, cohort$PATNO))
npx[cbind(match(values$OlinkID, markers$OlinkID), match(values$PATNO, cohort$PATNO))] <- values$NPX_LONGITUDINAL_PRIMARY
for (i in seq_len(nrow(npx))) {
  ok <- is.finite(npx[i, ])
  stopifnot(qr(design[ok, , drop = FALSE])$rank == ncol(design))
}
fit <- eBayes(lmFit(npx, design), robust = TRUE)
result <- as.data.table(topTable(fit, coef = "GROUPLRRK2_PD", number = Inf, sort.by = "none",
                                 adjust.method = "none", confint = TRUE), keep.rownames = "OlinkID")
setnames(result, c("logFC", "CI.L", "CI.R", "P.Value"), c("log2FC", "CI_low", "CI_high", "Raw_P"))
stopifnot(nrow(result) == 11L, all(is.finite(result$Raw_P)))
result[, BH_FDR := p.adjust(Raw_P, method = "BH", n = 11L)]
result <- merge(markers, result, by = "OlinkID", sort = FALSE)
result[, N_LRRK2_PD := rowSums(is.finite(npx[OlinkID, cohort$GROUP == "LRRK2_PD", drop = FALSE]))]
result[, N_Sporadic_PD := rowSums(is.finite(npx[OlinkID, cohort$GROUP == "Sporadic_PD", drop = FALSE]))]
values[, GROUP := cohort$GROUP[match(PATNO, cohort$PATNO)]]
lod <- values[, .(N_above_LOD = sum(ABOVE_LOD %in% TRUE)), by = .(OlinkID, GROUP)]
lod <- dcast(lod, OlinkID ~ GROUP, value.var = "N_above_LOD", fill = 0L)
setnames(lod, c("Sporadic_PD", "LRRK2_PD"), c("N_above_LOD_Sporadic", "N_above_LOD_LRRK2"))
result <- merge(result, lod, by = "OlinkID", sort = FALSE)
result[, Eligibility_at_V10 := N_LRRK2_PD / 26 >= .8 & N_Sporadic_PD / 23 >= .8 &
         pmax(N_above_LOD_LRRK2 / 26, N_above_LOD_Sporadic / 23) >= .5]
result <- result[match(markers$OlinkID, OlinkID), .(Protein, OlinkID, N_LRRK2_PD, N_Sporadic_PD,
                   log2FC, CI_low, CI_high, Raw_P, BH_FDR, N_above_LOD_LRRK2, N_above_LOD_Sporadic, Eligibility_at_V10)]
cat("Full-rank design:", qr(design)$rank, "/", ncol(design), "\n")
print(cohort[, .(N = .N, Median_age = median(AGE), Sex_counts = paste(table(SEX), collapse = "/"),
                 Median_duration = median(DURATION), Median_LEDD = median(LEDD),
                 Positive_LEDD = sum(LEDD > 0)), by = GROUP])
print(cohort[, .N, by = .(GROUP, PRIMDIAG)])
print(result, digits = 8)
cat("Nominal P<0.05:", sum(result$Raw_P < .05), "BH-FDR<0.05:", sum(result$BH_FDR < .05), "\n")
fwrite(result, file.path(output, "PROJECT314_CSF_YEAR4_11PROTEIN_SENSITIVITY_RESULTS.csv"))
