#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(arrow)
  library(data.table)
  library(dplyr)
})

d <- "work"
mapping_file <- file.path(d, "PROJECT314_CSF_BASELINE_PARTICIPANTS_CURATED_GENETIC_20260920.csv")
csf_values_file <- file.path(d, "PROJECT314_CSF_BASELINE_VALUES.parquet")
plasma_dir <- file.path(d, "PROJECT314_PLASMA_BASELINE_ANALYSIS_READY_20260922_v3")
plasma_participants_file <- file.path(plasma_dir, "PROJECT314_PLASMA_BASELINE_PARTICIPANTS.csv")
plasma_values_file <- file.path(plasma_dir, "PROJECT314_PLASMA_BASELINE_VALUES.parquet")
previous_results_file <- file.path(
  d, "PROJECT314_FOCUSED_CSF_PLASMA_PARTIAL_CORRELATIONS_20261003",
  "PROJECT314_CSF_PLASMA_PARTIAL_CORRELATIONS_11_PROTEINS.csv"
)
output_file <- file.path(d, "PROJECT314_LRRK2_PD_CROSSFLUID_PARTIAL_CORRELATIONS_FINAL_11.csv")

stopifnot(file.exists(mapping_file), file.exists(csf_values_file),
          file.exists(plasma_participants_file), file.exists(plasma_values_file),
          file.exists(previous_results_file))

patno <- function(x) sub("\\.0+$", "", trimws(as.character(x)))
flag <- function(x) toupper(trimws(as.character(x))) %in% c("TRUE", "T", "1", "YES", "Y")
group_key <- function(x) {
  z <- toupper(gsub("[^A-Za-z0-9]+", "_", trimws(as.character(x))))
  z <- gsub("^_+|_+$", "", z)
  z[z %in% c("LRRK2PD", "LRRK2_PD")] <- "LRRK2_PD"
  z
}

final_targets <- data.table(
  Protein = c("ITGB2", "TLR3", "GPNMB", "GPX1", "TMEM106A", "PRL",
              "CHIT1", "OLR1", "DDC", "IFI30", "MMP12"),
  OlinkID = c("OID45166", "OID44327", "OID44692", "OID44693", "OID44329",
              "OID44871", "OID45071", "OID44826", "OID44598", "OID43832",
              "OID43980")
)
old_nine <- final_targets[1:9]
new_two <- final_targets[10:11]

mapping <- fread(mapping_file)
mapping[, `:=`(
  PATNO = patno(PATNO),
  FINAL_GROUP = group_key(FINAL_GROUP),
  PRIMARY_SAMPLE_ELIGIBLE = flag(PRIMARY_SAMPLE_ELIGIBLE),
  AGE = as.numeric(ANALYSIS_AGE),
  SEX = factor(trimws(as.character(SEX)))
)]
plasma_participants <- fread(plasma_participants_file)
plasma_participants[, `:=`(
  PATNO = patno(PATNO),
  FINAL_GROUP = group_key(FINAL_GROUP),
  PRIMARY_SAMPLE_ELIGIBLE = flag(PRIMARY_SAMPLE_ELIGIBLE)
)]

plasma_ids <- plasma_participants[
  FINAL_GROUP == "LRRK2_PD" & PRIMARY_SAMPLE_ELIGIBLE, unique(PATNO)
]
participants <- mapping[
  FINAL_GROUP == "LRRK2_PD" & PRIMARY_SAMPLE_ELIGIBLE & PATNO %in% plasma_ids,
  .(PATNO, AGE, SEX)
]
participants[, SEX := droplevels(factor(SEX))]
stopifnot(nrow(participants) == 52L, uniqueN(participants$PATNO) == 52L,
          !anyNA(participants[, .(AGE, SEX)]))

load_two <- function(path, value_name) {
  z <- open_dataset(path, format = "parquet") |>
    filter(.data$OlinkID %in% new_two$OlinkID) |>
    select(PATNO, OlinkID, NPX_PRIMARY) |>
    collect() |>
    as.data.table()
  z[, `:=`(PATNO = patno(PATNO), OlinkID = trimws(as.character(OlinkID)),
           NPX_PRIMARY = as.numeric(NPX_PRIMARY))]
  z <- z[PATNO %in% participants$PATNO]
  stopifnot(uniqueN(z, by = c("PATNO", "OlinkID")) == nrow(z))
  setnames(z, "NPX_PRIMARY", value_name)
  z
}

csf <- load_two(csf_values_file, "CSF_NPX")
plasma <- load_two(plasma_values_file, "Plasma_NPX")
paired <- merge(csf, plasma, by = c("PATNO", "OlinkID"), all = TRUE)
paired <- merge(paired, participants, by = "PATNO", all.x = TRUE)

fit_one <- function(protein, oid) {
  z <- merge(
    participants,
    paired[OlinkID == oid, .(PATNO, CSF_NPX, Plasma_NPX)],
    by = "PATNO", all.x = TRUE, sort = FALSE
  )
  z <- z[complete.cases(z[, .(CSF_NPX, Plasma_NPX, AGE, SEX)])]
  z[, SEX := droplevels(factor(SEX))]
  X <- model.matrix(~ AGE + SEX, data = z)
  stopifnot(qr(X)$rank == ncol(X))
  xr <- lm.fit(X, z$CSF_NPX)$residuals
  yr <- lm.fit(X, z$Plasma_NPX)$residuals
  r <- cor(xr, yr)
  df <- nrow(z) - qr(X)$rank - 1L
  t <- r * sqrt(df / (1 - r^2))
  p <- 2 * pt(-abs(t), df = df)
  ci <- tanh(atanh(r) + c(-1, 1) * qnorm(0.975) / sqrt(df - 1))
  data.table(
    Analysis_population = "LRRK2_PD", Protein = protein, OlinkID = oid,
    Paired_N = nrow(z), Missing_pairs = nrow(participants) - nrow(z),
    Design_rank = qr(X)$rank, Design_columns = ncol(X), Residual_df = df,
    Partial_r = r, CI95_low = ci[1], CI95_high = ci[2], Raw_P = p
  )
}

added <- rbindlist(lapply(seq_len(nrow(new_two)), function(i) {
  fit_one(new_two$Protein[i], new_two$OlinkID[i])
}))

previous <- fread(previous_results_file)[
  Analysis_population == "LRRK2_PD" & Protein %in% old_nine$Protein
]
stopifnot(nrow(previous) == 9L)
if ("BH_FDR" %in% names(previous)) previous[, BH_FDR := NULL]

final <- rbindlist(list(previous, added), use.names = TRUE, fill = TRUE)
final[, BH_FDR := p.adjust(Raw_P, method = "BH")]
final[, Protein_order := match(Protein, final_targets$Protein)]
setorder(final, Protein_order)
final[, Protein_order := NULL]
stopifnot(nrow(final) == 11L, !anyDuplicated(final$Protein),
          all(final$Design_rank == final$Design_columns))

fwrite(final, output_file)
print(final[, .(Protein, OlinkID, Paired_N, Partial_r, CI95_low, CI95_high,
                Raw_P, BH_FDR)])
cat("Saved:", normalizePath(output_file), "\n")
