#!/usr/bin/env Rscript
# ============================================================
# PPMI Project 314 CSF
# Rebuild the baseline participant mapping using:
#   Clinical status: curated baseline 20260511
#   Genetics: IU genetic consensus 20Sep2026
#   Proteomic eligibility/QC: existing Project 314 participant table
#
# This script does NOT rebuild VALUES.parquet or ASSAYS.csv.
# The local staging participant file is replaced after validation; a backup is retained.
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(readxl)
})

# ----------------------------
# Locked input and output paths
# ----------------------------

download_dir <- "work"
trash_dir <- file.path(download_dir, "legacy_mapping_backup")
dir.create(trash_dir, recursive = TRUE, showWarnings = FALSE)

old_participants_file <- file.path(
  download_dir, "PROJECT314_CSF_BASELINE_PARTICIPANTS.csv"
)
old_stage2_mapping_file <- file.path(
  download_dir, "01_PROJECT314_BASELINE_GROUP_MAPPING.csv"
)
curated_file <- file.path(
  download_dir, "PPMI_Curated_Data_Cut_Public_20260511.xlsx"
)
curated_sheet <- "20260511"
genetic_file <- file.path(
  download_dir, "iu_genetic_consensus_20251025_20Sep2026.csv"
)

corrected_participants_file <- file.path(
  download_dir,
  "PROJECT314_CSF_BASELINE_PARTICIPANTS_CURATED_GENETIC_20260920.csv"
)
canonical_participants_file <- old_participants_file
corrected_mapping_file <- file.path(
  download_dir,
  "01_PROJECT314_BASELINE_GROUP_MAPPING_CURATED_GENETIC_20260920.csv"
)
audit_file <- file.path(
  download_dir,
  "PROJECT314_GROUP_MAPPING_CURATED_GENETIC_20260920_AUDIT.csv"
)
discordance_file <- file.path(
  download_dir,
  "PROJECT314_GROUP_MAPPING_CURATED_GENETIC_20260920_DISCORDANCES.csv"
)
summary_file <- file.path(
  download_dir,
  "PROJECT314_GROUP_MAPPING_CURATED_GENETIC_20260920_SUMMARY.md"
)

required_inputs <- c(
  old_participants_file,
  old_stage2_mapping_file,
  curated_file,
  genetic_file
)

if (!all(file.exists(required_inputs))) {
  stop(
    "Missing input file(s):\n",
    paste(required_inputs[!file.exists(required_inputs)], collapse = "\n")
  )
}

new_outputs <- c(
  corrected_participants_file,
  corrected_mapping_file,
  audit_file,
  discordance_file,
  summary_file
)

if (any(file.exists(new_outputs))) {
  stop(
    "New output file(s) already exist. Move them before rerunning:\n",
    paste(new_outputs[file.exists(new_outputs)], collapse = "\n")
  )
}

if (!dir.exists(trash_dir)) {
  stop("Local mapping backup directory not found: ", trash_dir)
}

# ----------------------------
# Helpers
# ----------------------------

normalize_patno <- function(x) {
  y <- trimws(as.character(x))
  y <- sub("\\.0+$", "", y)
  y[y == ""] <- NA_character_
  y
}

as_flag <- function(x) {
  y <- toupper(trimws(as.character(x)))
  out <- rep(NA, length(y))
  out[y %in% c("TRUE", "T", "1", "YES", "Y")] <- TRUE
  out[y %in% c("FALSE", "F", "0", "NO", "N")] <- FALSE
  out
}

group_key <- function(x) {
  y <- toupper(trimws(as.character(x)))
  y <- gsub("[^A-Z0-9]+", "_", y)
  gsub("^_|_$", "", y)
}

gene_positive <- function(x) {
  y <- toupper(trimws(as.character(x)))
  !is.na(y) & !y %in% c("", "0", "-", "NA")
}

atomic_fwrite <- function(x, path) {
  temp <- paste0(path, ".tmp")
  on.exit(unlink(temp), add = TRUE)
  fwrite(x, temp, na = "")
  if (!file.rename(temp, path)) stop("Cannot finalize: ", path)
}

move_to_backup <- function(path, label) {
  if (!file.exists(path)) return(invisible(NULL))

  stamp <- format(Sys.time(), "%Y%m%d_%H%M%S")
  extension <- tools::file_ext(path)
  base <- tools::file_path_sans_ext(basename(path))
  destination <- file.path(
    trash_dir,
    paste0(base, "_", label, "_", stamp, ".", extension)
  )

  if (file.exists(destination)) {
    stop("Trash destination already exists: ", destination)
  }
  if (!file.rename(path, destination)) {
    stop("Could not move old file to the local backup: ", path)
  }
  destination
}

# ----------------------------
# Read the three sources
# ----------------------------

legacy <- fread(
  old_participants_file,
  na.strings = c("", "NA")
)

genetic <- fread(
  genetic_file,
  na.strings = c("", "NA")
)

curated <- as.data.table(read_excel(
  curated_file,
  sheet = curated_sheet,
  range = cell_cols("A:W"),
  na = c("", "NA")
))

required_legacy <- c(
  "PATNO", "FINAL_GROUP", "PRIMARY_SAMPLE_ELIGIBLE",
  "BASELINE_SOURCE_PRESENT"
)
required_curated <- c(
  "PATNO", "COHORT", "subgroup", "Clinical_Stage", "PRIMDIAG",
  "EVENT_ID", "age", "age_at_visit", "SEX"
)
required_genetic <- c(
  "PATNO", "PATHVAR_COUNT", "VAR_GENE",
  "LRRK2", "GBA", "VPS35", "SNCA", "PRKN", "PARK7", "PINK1"
)

for (check in list(
  list(data = legacy, required = required_legacy, label = "legacy"),
  list(data = curated, required = required_curated, label = "curated"),
  list(data = genetic, required = required_genetic, label = "genetic")
)) {
  missing <- setdiff(check$required, names(check$data))
  if (length(missing) > 0L) {
    stop(
      "Missing ", check$label, " column(s): ",
      paste(missing, collapse = ", ")
    )
  }
}

legacy[, PATNO := normalize_patno(PATNO)]
curated[, PATNO := normalize_patno(PATNO)]
genetic[, PATNO := normalize_patno(PATNO)]

if (anyNA(legacy$PATNO) || anyDuplicated(legacy$PATNO)) {
  stop("Legacy participant PATNO is missing or duplicated.")
}
if (anyNA(genetic$PATNO) || anyDuplicated(genetic$PATNO)) {
  stop("Genetic consensus PATNO is missing or duplicated.")
}

# ----------------------------
# Curated clinical status at baseline only
# ----------------------------

curated[, EVENT_ID := trimws(as.character(EVENT_ID))]

curated_bl <- curated[
  EVENT_ID == "BL",
  .(
    PATNO,
    CURATED_COHORT = trimws(as.character(COHORT)),
    CURATED_SUBGROUP = trimws(as.character(subgroup)),
    CURATED_CLINICAL_STAGE = suppressWarnings(
      as.numeric(Clinical_Stage)
    ),
    CURATED_PRIMDIAG = trimws(as.character(PRIMDIAG)),
    CURATED_AGE = fcoalesce(
      suppressWarnings(as.numeric(age_at_visit)),
      suppressWarnings(as.numeric(age))
    ),
    CURATED_SEX = trimws(as.character(SEX))
  )
]

if (anyNA(curated_bl$PATNO) || anyDuplicated(curated_bl$PATNO)) {
  stop("Curated baseline PATNO is missing or duplicated.")
}

curated_bl[, CURATED_COHORT_CODE := suppressWarnings(
  as.integer(CURATED_COHORT)
)]
curated_bl[, CURATED_PRIMDIAG_CODE := suppressWarnings(
  as.integer(CURATED_PRIMDIAG)
)]
curated_bl[, CURATED_SUBGROUP_KEY := group_key(CURATED_SUBGROUP)]

# ----------------------------
# Latest genetic consensus
# ----------------------------

genetic_small <- genetic[, .(
  PATNO,
  CONSENSUS_PATHVAR_COUNT = suppressWarnings(as.integer(PATHVAR_COUNT)),
  CONSENSUS_VAR_GENE = trimws(as.character(VAR_GENE)),
  CONSENSUS_LRRK2 = trimws(as.character(LRRK2)),
  CONSENSUS_GBA = trimws(as.character(GBA)),
  CONSENSUS_VPS35 = trimws(as.character(VPS35)),
  CONSENSUS_SNCA = trimws(as.character(SNCA)),
  CONSENSUS_PRKN = trimws(as.character(PRKN)),
  CONSENSUS_PARK7 = trimws(as.character(PARK7)),
  CONSENSUS_PINK1 = trimws(as.character(PINK1))
)]

genetic_small[, CONSENSUS_VAR_GENE_KEY := toupper(
  trimws(CONSENSUS_VAR_GENE)
)]
genetic_small[, CONSENSUS_AVAILABLE :=
  !is.na(CONSENSUS_PATHVAR_COUNT)]

genetic_small[, CONSENSUS_LRRK2_POSITIVE := gene_positive(CONSENSUS_LRRK2)]
genetic_small[, CONSENSUS_GBA_POSITIVE := gene_positive(CONSENSUS_GBA)]
genetic_small[, CONSENSUS_VPS35_POSITIVE := gene_positive(CONSENSUS_VPS35)]
genetic_small[, CONSENSUS_SNCA_POSITIVE := gene_positive(CONSENSUS_SNCA)]
genetic_small[, CONSENSUS_PRKN_POSITIVE := gene_positive(CONSENSUS_PRKN)]
genetic_small[, CONSENSUS_PARK7_POSITIVE := gene_positive(CONSENSUS_PARK7)]
genetic_small[, CONSENSUS_PINK1_POSITIVE := gene_positive(CONSENSUS_PINK1)]

# ----------------------------
# Join and rebuild classification
# ----------------------------

mapping <- merge(
  legacy,
  curated_bl,
  by = "PATNO",
  all.x = TRUE,
  sort = FALSE
)
mapping <- merge(
  mapping,
  genetic_small,
  by = "PATNO",
  all.x = TRUE,
  sort = FALSE
)

mapping[, FINAL_GROUP_LEGACY := as.character(FINAL_GROUP)]
mapping[, LEGACY_G2019S_FLAG := if (
  "G2019S_ONLY_SENSITIVITY_FLAG" %in% names(mapping)
) as_flag(G2019S_ONLY_SENSITIVITY_FLAG) else NA]

mapping[, PURE_LRRK2 := CONSENSUS_VAR_GENE_KEY == "LRRK2"]
mapping[, PURE_GBA := CONSENSUS_VAR_GENE_KEY == "GBA"]
mapping[, PURE_SNCA := CONSENSUS_VAR_GENE_KEY == "SNCA"]
mapping[, PURE_PRKN := CONSENSUS_VAR_GENE_KEY == "PRKN"]
mapping[, PURE_PINK1 := CONSENSUS_VAR_GENE_KEY == "PINK1"]
mapping[, PURE_PARK7 := CONSENSUS_VAR_GENE_KEY == "PARK7"]
mapping[, PURE_VPS35 := CONSENSUS_VAR_GENE_KEY == "VPS35"]

mapping[, FINAL_GROUP := fcase(
  CURATED_COHORT_CODE == 2L &
    CURATED_PRIMDIAG_CODE == 17L &
    CURATED_SUBGROUP_KEY == "HEALTHY_CONTROL",
  "Healthy_Control",

  CURATED_COHORT_CODE == 1L &
    CURATED_PRIMDIAG_CODE == 1L & PURE_LRRK2 %in% TRUE,
  "LRRK2_PD",

  CURATED_COHORT_CODE == 1L &
    CURATED_PRIMDIAG_CODE == 1L & PURE_GBA %in% TRUE,
  "GBA_PD",

  CURATED_COHORT_CODE == 1L &
    CURATED_PRIMDIAG_CODE == 1L & PURE_SNCA %in% TRUE,
  "SNCA_PD",

  CURATED_COHORT_CODE == 1L &
    CURATED_PRIMDIAG_CODE == 1L &
    (
      PURE_PRKN %in% TRUE | PURE_PINK1 %in% TRUE |
        PURE_PARK7 %in% TRUE | PURE_VPS35 %in% TRUE |
        CONSENSUS_PATHVAR_COUNT > 1L
    ),
  "Other_Monogenic_PD",

  CURATED_COHORT_CODE == 1L &
    CURATED_PRIMDIAG_CODE == 1L &
    CONSENSUS_PATHVAR_COUNT == 0L,
  "Sporadic_PD",

  CURATED_COHORT_CODE == 1L & CURATED_PRIMDIAG_CODE == 1L,
  "Unresolved_PD",

  CURATED_COHORT_CODE == 4L &
    CURATED_PRIMDIAG_CODE %in% c(17L, 23L, 24L, 25L) &
    PURE_LRRK2 %in% TRUE,
  "LRRK2_Prodromal",

  default = "Other/Unclassified"
)]

# Replace clinical covariates with the locked curated baseline values.
mapping[, EVENT_ID := "BL"]
mapping[, ANALYSIS_AGE := CURATED_AGE]
mapping[, SEX := CURATED_SEX]
mapping[, COHORT_DEFINITION := fcase(
  CURATED_COHORT_CODE == 1L, "Parkinson's Disease",
  CURATED_COHORT_CODE == 2L, "Healthy Control",
  CURATED_COHORT_CODE == 3L, "SWEDD",
  CURATED_COHORT_CODE == 4L, "Prodromal",
  default = NA_character_
)]

# Replace genetic flags with the latest consensus-derived flags.
mapping[, OFFICIAL_LRRK2 := CONSENSUS_LRRK2_POSITIVE]
mapping[, OFFICIAL_GBA1 := CONSENSUS_GBA_POSITIVE]
mapping[, OFFICIAL_SNCA := CONSENSUS_SNCA_POSITIVE]
mapping[, OFFICIAL_PRKN := CONSENSUS_PRKN_POSITIVE]
mapping[, OFFICIAL_PINK1 := CONSENSUS_PINK1_POSITIVE]
mapping[, OFFICIAL_OTHER_MONOGENIC :=
  CONSENSUS_PARK7_POSITIVE | CONSENSUS_VPS35_POSITIVE]
mapping[, OFFICIAL_SPORADIC_PD := FINAL_GROUP == "Sporadic_PD"]
mapping[, OFFICIAL_HEALTHY_CONTROL := FINAL_GROUP == "Healthy_Control"]
mapping[, OFFICIAL_PD := FINAL_GROUP %in% c(
  "LRRK2_PD", "GBA_PD", "SNCA_PD",
  "Other_Monogenic_PD", "Sporadic_PD", "Unresolved_PD"
)]

mapping[, N_OFFICIAL_MONOGENIC_FLAGS := rowSums(cbind(
  OFFICIAL_LRRK2 %in% TRUE,
  OFFICIAL_GBA1 %in% TRUE,
  OFFICIAL_SNCA %in% TRUE,
  OFFICIAL_PRKN %in% TRUE,
  OFFICIAL_PINK1 %in% TRUE,
  OFFICIAL_OTHER_MONOGENIC %in% TRUE
))]

mapping[, LRRK2_SUBTYPE := CONSENSUS_LRRK2]
mapping[, LRRK2_test_codes := CONSENSUS_LRRK2]
mapping[, GBA1_test_codes := CONSENSUS_GBA]
mapping[, SNCA_test_codes := CONSENSUS_SNCA]
mapping[, G2019S_ONLY_SENSITIVITY_FLAG :=
  PURE_LRRK2 %in% TRUE &
    CONSENSUS_LRRK2 %in% c("G2019S", "G2019S/G2019S")]
mapping[, LRRK2_PRODROMAL_FROM_EXISTING_MAPPING :=
  FINAL_GROUP == "LRRK2_Prodromal"]
mapping[, MAPPED_TO_PARTICIPANT_STATUS :=
  !FINAL_GROUP %in% c("Other/Unclassified", "Unresolved_PD")]

# ----------------------------
# Audit and validation
# ----------------------------

mapping[, PRIMARY_ELIGIBLE := as_flag(PRIMARY_SAMPLE_ELIGIBLE)]
mapping[, BASELINE_PRESENT := as_flag(BASELINE_SOURCE_PRESENT)]
mapping[, GROUP_CHANGED := FINAL_GROUP != FINAL_GROUP_LEGACY]

mapping[, MAPPING_REASON := fcase(
  FINAL_GROUP == "Healthy_Control",
  "Curated BL HC; PRIMDIAG 17; curated subgroup Healthy Control",
  FINAL_GROUP == "LRRK2_PD",
  "Curated BL PD; PRIMDIAG 1; pure LRRK2 in latest consensus",
  FINAL_GROUP == "GBA_PD",
  "Curated BL PD; PRIMDIAG 1; pure GBA in latest consensus",
  FINAL_GROUP == "SNCA_PD",
  "Curated BL PD; PRIMDIAG 1; pure SNCA in latest consensus",
  FINAL_GROUP == "Other_Monogenic_PD",
  "Curated BL PD; PRIMDIAG 1; other/multiple consensus variant",
  FINAL_GROUP == "Sporadic_PD",
  "Curated BL PD; PRIMDIAG 1; PATHVAR_COUNT 0",
  FINAL_GROUP == "LRRK2_Prodromal",
  "Curated BL prodromal/non-PD; pure LRRK2 in latest consensus",
  FINAL_GROUP == "Unresolved_PD",
  "Curated BL PD but consensus classification unresolved",
  default = "Not in a prespecified analysis group"
)]

analysis_groups <- c(
  "LRRK2_PD", "Sporadic_PD", "Healthy_Control", "LRRK2_Prodromal"
)

primary_mapping <- mapping[
  PRIMARY_ELIGIBLE == TRUE &
    BASELINE_PRESENT == TRUE &
    FINAL_GROUP %in% analysis_groups &
    !is.na(ANALYSIS_AGE) &
    !is.na(SEX) & SEX != ""
]

group_counts <- primary_mapping[, .(N = uniqueN(PATNO)), by = FINAL_GROUP]
setorder(group_counts, FINAL_GROUP)

expected_counts <- data.table(
  FINAL_GROUP = c(
    "Healthy_Control", "LRRK2_PD", "LRRK2_Prodromal", "Sporadic_PD"
  ),
  EXPECTED_N = c(117L, 93L, 121L, 458L)
)

count_check <- merge(
  expected_counts,
  group_counts,
  by = "FINAL_GROUP",
  all.x = TRUE,
  sort = FALSE
)

if (anyNA(count_check$N) || any(count_check$N != count_check$EXPECTED_N)) {
  stop(
    "Final group counts differ from the locked audit:\n",
    paste(
      paste0(
        count_check$FINAL_GROUP,
        ": expected ", count_check$EXPECTED_N,
        ", observed ", count_check$N
      ),
      collapse = "\n"
    )
  )
}

if (anyNA(mapping$PATNO) || anyDuplicated(mapping$PATNO)) {
  stop("Corrected mapping PATNO is missing or duplicated.")
}
if (anyNA(primary_mapping$ANALYSIS_AGE) || anyNA(primary_mapping$SEX)) {
  stop("Age or sex is missing in a primary analysis group.")
}
if (primary_mapping[FINAL_GROUP == "LRRK2_PD", any(!PURE_LRRK2)]) {
  stop("Non-pure LRRK2 participant entered LRRK2_PD.")
}
if (primary_mapping[FINAL_GROUP == "Sporadic_PD",
                    any(CONSENSUS_PATHVAR_COUNT != 0L)]) {
  stop("Variant-positive participant entered Sporadic_PD.")
}
if (primary_mapping[FINAL_GROUP == "LRRK2_Prodromal",
                    any(!PURE_LRRK2)]) {
  stop("Non-pure LRRK2 participant entered LRRK2_Prodromal.")
}

g2019s_pd_n <- primary_mapping[
  FINAL_GROUP == "LRRK2_PD" &
    G2019S_ONLY_SENSITIVITY_FLAG == TRUE,
  uniqueN(PATNO)
]

if (g2019s_pd_n != 84L) {
  stop("Expected 84 primary-eligible G2019S-PD participants; found ",
       g2019s_pd_n, ".")
}

audit <- mapping[, .(
  PATNO,
  FINAL_GROUP_LEGACY,
  FINAL_GROUP,
  GROUP_CHANGED,
  MAPPING_REASON,
  CURATED_COHORT,
  CURATED_SUBGROUP,
  CURATED_CLINICAL_STAGE,
  CURATED_PRIMDIAG,
  CONSENSUS_PATHVAR_COUNT,
  CONSENSUS_VAR_GENE,
  CONSENSUS_LRRK2,
  CONSENSUS_GBA,
  CONSENSUS_PRKN,
  PRIMARY_ELIGIBLE,
  ANALYSIS_AGE,
  SEX
)]

discordances <- audit[GROUP_CHANGED == TRUE]

mapping_columns <- c(
  "PATNO", "EVENT_ID", "FINAL_GROUP", "FINAL_GROUP_LEGACY",
  "COHORT_DEFINITION", "MAPPED_TO_PARTICIPANT_STATUS",
  "ANALYSIS_AGE", "SEX",
  "CURATED_COHORT", "CURATED_SUBGROUP", "CURATED_CLINICAL_STAGE",
  "CURATED_PRIMDIAG", "CONSENSUS_PATHVAR_COUNT", "CONSENSUS_VAR_GENE",
  "CONSENSUS_LRRK2", "CONSENSUS_GBA", "CONSENSUS_PRKN",
  "OFFICIAL_PD", "OFFICIAL_HEALTHY_CONTROL", "OFFICIAL_SPORADIC_PD",
  "OFFICIAL_LRRK2", "OFFICIAL_GBA1", "OFFICIAL_SNCA",
  "OFFICIAL_PRKN", "OFFICIAL_PINK1", "OFFICIAL_OTHER_MONOGENIC",
  "N_OFFICIAL_MONOGENIC_FLAGS", "LRRK2_SUBTYPE",
  "G2019S_ONLY_SENSITIVITY_FLAG",
  "LRRK2_PRODROMAL_FROM_EXISTING_MAPPING",
  "PRIMARY_SAMPLE_ELIGIBLE", "PROJECT314_SAMPLEQC_FAIL",
  "PROJECT314_SAMPLEQC_WARN", "CODE6_ANY", "CODE7_ANY",
  "SAMPLEQC_FAIL_ANY", "SAMPLEQC_WARN_ANY",
  "BASELINE_SOURCE_PRESENT"
)

mapping_columns <- intersect(mapping_columns, names(mapping))
corrected_mapping <- mapping[, ..mapping_columns]

# ----------------------------
# Write and verify new files before retiring old mappings
# ----------------------------

atomic_fwrite(mapping, corrected_participants_file)
atomic_fwrite(corrected_mapping, corrected_mapping_file)
atomic_fwrite(audit, audit_file)
atomic_fwrite(discordances, discordance_file)

summary_lines <- c(
  "# Project 314 baseline participant mapping",
  "",
  paste0("Clinical source: ", basename(curated_file), " / ", curated_sheet),
  paste0("Genetic source: ", basename(genetic_file)),
  "Proteomic QC source: legacy Project 314 participant table",
  "",
  "## Primary-eligible baseline groups",
  "",
  paste0("- Healthy_Control: ",
         group_counts[FINAL_GROUP == "Healthy_Control", N]),
  paste0("- LRRK2_PD: ", group_counts[FINAL_GROUP == "LRRK2_PD", N]),
  paste0("- G2019S_PD: ", g2019s_pd_n),
  paste0("- LRRK2_Prodromal: ",
         group_counts[FINAL_GROUP == "LRRK2_Prodromal", N]),
  paste0("- Sporadic_PD: ",
         group_counts[FINAL_GROUP == "Sporadic_PD", N]),
  "",
  paste0("Participants whose group changed: ", nrow(discordances)),
  "",
  "VALUES.parquet and ASSAYS.csv were not modified."
)

writeLines(summary_lines, summary_file, useBytes = TRUE)

# Read-back verification before replacing/retiring anything.
verified <- fread(corrected_participants_file, nrows = 0L)
if (!all(c("PATNO", "FINAL_GROUP", "CONSENSUS_VAR_GENE") %in%
         names(verified))) {
  stop("Read-back verification of the corrected participant file failed.")
}

# ----------------------------
# Retire incorrect mapping files only after successful validation
# ----------------------------

trashed_participants <- move_to_backup(
  old_participants_file,
  "LEGACY_MAPPING"
)
trashed_stage2 <- move_to_backup(
  old_stage2_mapping_file,
  "LEGACY_MAPPING"
)

# Restore the canonical filename with the corrected mapping so existing
# analysis scripts can continue to use the standard participant path.
if (!file.copy(
  corrected_participants_file,
  canonical_participants_file,
  overwrite = FALSE
)) {
  stop(
    "Corrected mapping was created, but the canonical copy failed. ",
    "The legacy file remains recoverable from: ", trashed_participants
  )
}

cat("Project 314 participant mapping rebuild complete.\n")
cat(normalizePath(summary_file, mustWork = FALSE), "\n")
cat("Legacy participant mapping moved to: ", trashed_participants, "\n")
cat("Legacy Stage 2 mapping moved to: ", trashed_stage2, "\n")
