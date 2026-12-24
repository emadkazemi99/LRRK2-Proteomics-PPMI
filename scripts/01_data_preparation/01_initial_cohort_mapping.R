#!/usr/bin/env Rscript
# PPMI Project 314 CSF — Stage 2 cohort mapping only
# Run from the repository root.

required_packages <- c("arrow", "dplyr", "data.table", "tibble", "stringr", "readxl")

missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) stop("Install required packages: ", paste(missing_packages, collapse = ", "))

suppressPackageStartupMessages({
  library(arrow)
  library(dplyr)
  library(data.table)
  library(tibble)
  library(stringr)
  library(readxl)
})

# ==================================================
# INPUT PATHS
# ==================================================

project314_file <- "work/project314.parquet"

# Latest official files currently present in Downloads.
participant_status_file <- "work/Participant_Status_15May2026.csv"
genetic_file <- "work/Genetic_Testing_Results_08Jul2026.csv"
curated_file <- "work/PPMI_Curated_Data_Cut_Public_20260511.xlsx"

output_dir <- dirname(project314_file)

group_mapping_file <- file.path(output_dir, "01_PROJECT314_BASELINE_GROUP_MAPPING.csv")
variant_counts_file <- file.path(output_dir, "02_PROJECT314_GENETIC_VARIANT_COUNTS.csv")
cohort_flow_file <- file.path(output_dir, "03_PROJECT314_COHORT_FLOW.csv")
summary_file <- file.path(output_dir, "PROJECT314_CSF_STAGE2_GROUP_COUNTS.md")

stopifnot(file.exists(project314_file))
stopifnot(file.exists(participant_status_file))
stopifnot(file.exists(genetic_file))

write_csv_safe <- function(x, path) {
  data.table::fwrite(data.table::as.data.table(x), path, na = "")
}

normalise_patno <- function(x) {
  trimws(as.character(x))
}

find_columns <- function(columns, terms) {
  columns[
    str_detect(
      columns,
      regex(paste(terms, collapse = "|"), ignore_case = TRUE)
    )
  ]
}

# ==================================================
# A. PROJECT 314 BASELINE PARTICIPANT LIST
# ==================================================

proteomics_dataset <- arrow::open_dataset(project314_file, format = "parquet")

baseline_qc <- proteomics_dataset %>%
  filter(
    EVENT_ID == "BL",
    SampleType == "SAMPLE",
    AssayType == "assay"
  ) %>%
  select(PATNO, EVENT_ID, SampleQC) %>%
  distinct() %>%
  collect() %>%
  as.data.frame() %>%
  mutate(
    PATNO = normalise_patno(PATNO),
    SampleQC = as.character(SampleQC)
  )

baseline_participants <- baseline_qc %>%
  group_by(PATNO, EVENT_ID) %>%
  summarise(
    PROJECT314_SAMPLEQC_FAIL = any(
      toupper(SampleQC) %in% c("FAIL", "FAILED"),
      na.rm = TRUE
    ),
    PROJECT314_SAMPLEQC_WARN = any(
      str_detect(SampleQC, regex("^warn$|^warning$", ignore_case = TRUE)),
      na.rm = TRUE
    ),
    PROJECT314_SampleQC_raw_values = paste(
      sort(unique(ifelse(is.na(SampleQC), "<NA>", SampleQC))),
      collapse = " | "
    ),
    .groups = "drop"
  )

stopifnot(nrow(baseline_participants) == 1506)

# ==================================================
# B. OFFICIAL PPMI FILE SCHEMA AUDIT
# ==================================================

participant_status <- data.table::fread(
  participant_status_file,
  na.strings = c("", "NA", "N/A"),
  data.table = FALSE
)

genetic_testing <- data.table::fread(
  genetic_file,
  na.strings = c("", "NA", "N/A"),
  data.table = FALSE
)

participant_status$PATNO <- normalise_patno(participant_status$PATNO)
genetic_testing$PATNO <- normalise_patno(genetic_testing$PATNO)

search_terms <- c(
  "PATNO", "COHORT", "CONCOHORT", "ENROLL_CAT", "DIAGNOSIS",
  "PD", "HC", "CONTROL", "LRRK2", "GBA", "GBA1", "SNCA",
  "MUTATION", "GENETIC", "GENOTYPE", "SEX", "AGE"
)

cat("\nParticipant Status relevant columns:\n")
print(find_columns(names(participant_status), search_terms))

cat("\nGenetic Testing relevant columns:\n")
print(find_columns(names(genetic_testing), search_terms))

cat("\nParticipant Status schema:\n")
print(names(participant_status))

cat("\nGenetic Testing schema:\n")
print(names(genetic_testing))

# Confirmed source variables in Participant_Status_15May2026.csv:
# PATNO
# COHORT_DEFINITION
# ENROLL_AGE
# ENRLLRRK2
# ENRLGBA
# ENRLSNCA
# ENRLPINK1
# ENRLPRKN
# ENRLOTHGV
# ENRLSRDC
#
# Confirmed source variables in Genetic_Testing_Results_08Jul2026.csv:
# PATNO
# GENECAT
# MUTRSLT
# LRRKCD
# GBACD
# SNCACD
# PRKNCD
# PINK1CD
# PARK7CD
# PSAPCD
# RAB32CD
# VPS35CD

required_status_columns <- c(
  "PATNO",
  "COHORT_DEFINITION",
  "ENROLL_AGE",
  "ENRLLRRK2",
  "ENRLGBA",
  "ENRLSNCA",
  "ENRLPINK1",
  "ENRLPRKN",
  "ENRLOTHGV",
  "ENRLSRDC"
)

missing_status_columns <- setdiff(required_status_columns, names(participant_status))

if (length(missing_status_columns) > 0) {
  stop(
    paste(
      "Missing expected Participant Status columns:",
      paste(missing_status_columns, collapse = ", ")
    )
  )
}

# One official participant-status row per PATNO.
participant_status_compact <- participant_status %>%
  select(all_of(required_status_columns)) %>%
  distinct(PATNO, .keep_all = TRUE) %>%
  mutate(
    across(
      c(
        COHORT_DEFINITION,
        ENRLLRRK2,
        ENRLGBA,
        ENRLSNCA,
        ENRLPINK1,
        ENRLPRKN,
        ENRLOTHGV,
        ENRLSRDC
      ),
      as.character
    )
  )

# ==================================================
# OPTIONAL CURATED FILE: SEX / AGE EXTRACTION
# ==================================================

curated_demographics <- tibble(PATNO = character())

if (file.exists(curated_file)) {
  curated_sheets <- readxl::excel_sheets(curated_file)

  curated_headers <- lapply(
    curated_sheets,
    function(sheet_name) {
      names(
        readxl::read_excel(
          curated_file,
          sheet = sheet_name,
          n_max = 0
        )
      )
    }
  )

  names(curated_headers) <- curated_sheets

  curated_data_sheet_candidates <- names(curated_headers)[
    vapply(
      curated_headers,
      function(x) "PATNO" %in% x,
      logical(1)
    )
  ]

  if (length(curated_data_sheet_candidates) > 0) {
    curated_data_sheet <- curated_data_sheet_candidates[[1]]

    curated_data <- readxl::read_excel(
      curated_file,
      sheet = curated_data_sheet
    ) %>%
      as.data.frame()

    curated_data$PATNO <- normalise_patno(curated_data$PATNO)

    sex_candidates <- names(curated_data)[
      str_detect(
        names(curated_data),
        regex("^SEX$|^GENDER$|SEX|GENDER", ignore_case = TRUE)
      )
    ]

    age_candidates <- names(curated_data)[
      str_detect(
        names(curated_data),
        regex("^AGE$|ENROLL_AGE|BASELINE_AGE", ignore_case = TRUE)
      )
    ]

    curated_demographics <- curated_data %>%
      select(
        PATNO,
        any_of(c(
          if (length(sex_candidates) > 0) sex_candidates[[1]] else character(0),
          if (length(age_candidates) > 0) age_candidates[[1]] else character(0)
        ))
      ) %>%
      distinct(PATNO, .keep_all = TRUE)

    if (length(sex_candidates) > 0) {
      names(curated_demographics)[
        names(curated_demographics) == sex_candidates[[1]]
      ] <- "SEX"
    }

    if (length(age_candidates) > 0) {
      names(curated_demographics)[
        names(curated_demographics) == age_candidates[[1]]
      ] <- "CURATED_AGE"
    }
  }
}

# ==================================================
# C. OFFICIAL GENETIC STATUS
# ==================================================

# PPMI Genetic Testing Results documentation:
# MUTRSLT == 1 = positive genetic match.
# GENECAT == 1 = LRRK2, 2 = SNCA, 3 = GBA.
# LRRKCD == 1 = G2019S.
#
# Participant Status enrollment flags:
# value 1 = confirmed enrollment genetic subgroup.
# missing values indicate genetic information unavailable.
# value 0 alone is not treated as proof of a fully negative genetic screen.

genetic_testing_clean <- genetic_testing %>%
  mutate(
    GENECAT = as.character(GENECAT),
    MUTRSLT = as.character(MUTRSLT),
    LRRKCD = as.character(LRRKCD),
    GBACD = as.character(GBACD),
    SNCACD = as.character(SNCACD),
    PRKNCD = as.character(PRKNCD),
    PINK1CD = as.character(PINK1CD),
    PARK7CD = as.character(PARK7CD),
    PSAPCD = as.character(PSAPCD),
    RAB32CD = as.character(RAB32CD),
    VPS35CD = as.character(VPS35CD)
  )

genetic_variant_counts <- genetic_testing_clean %>%
  filter(MUTRSLT == "1") %>%
  mutate(
    gene = case_when(
      GENECAT == "1" ~ "LRRK2",
      GENECAT == "2" ~ "SNCA",
      GENECAT == "3" ~ "GBA1",
      TRUE ~ paste0("GENECAT_", GENECAT)
    ),
    variant_label = case_when(
      gene == "LRRK2" ~ ifelse(is.na(LRRKCD), "<missing LRRKCD>", LRRKCD),
      gene == "GBA1" ~ ifelse(is.na(GBACD), "<missing GBACD>", GBACD),
      gene == "SNCA" ~ ifelse(is.na(SNCACD), "<missing SNCACD>", SNCACD),
      TRUE ~ "<not available>"
    )
  ) %>%
  group_by(gene, variant_label) %>%
  summarise(
    n_PPMI_participants = n_distinct(PATNO),
    genetic_test_records = n(),
    .groups = "drop"
  ) %>%
  arrange(gene, variant_label)

write_csv_safe(genetic_variant_counts, variant_counts_file)

genetic_test_summary <- genetic_testing_clean %>%
  filter(MUTRSLT == "1") %>%
  group_by(PATNO) %>%
  summarise(
    GENETIC_TEST_LRRK2_POSITIVE = any(GENECAT == "1"),
    GENETIC_TEST_GBA1_POSITIVE = any(GENECAT == "3"),
    GENETIC_TEST_SNCA_POSITIVE = any(GENECAT == "2"),
    LRRK2_test_codes = paste(
      sort(unique(LRRKCD[GENECAT == "1" & !is.na(LRRKCD)])),
      collapse = " | "
    ),
    GBA1_test_codes = paste(
      sort(unique(GBACD[GENECAT == "3" & !is.na(GBACD)])),
      collapse = " | "
    ),
    SNCA_test_codes = paste(
      sort(unique(SNCACD[GENECAT == "2" & !is.na(SNCACD)])),
      collapse = " | "
    ),
    .groups = "drop"
  )

# ==================================================
# D–F. MUTUALLY EXCLUSIVE DISEASE / GENETIC GROUPS
# ==================================================

group_mapping <- baseline_participants %>%
  left_join(participant_status_compact, by = "PATNO") %>%
  left_join(genetic_test_summary, by = "PATNO") %>%
  left_join(curated_demographics, by = "PATNO") %>%
  mutate(
    SEX = if ("SEX" %in% names(.)) as.character(SEX) else NA_character_,
    ANALYSIS_AGE = case_when(
      "CURATED_AGE" %in% names(.) & !is.na(CURATED_AGE) ~ as.numeric(CURATED_AGE),
      TRUE ~ as.numeric(ENROLL_AGE)
    ),
    MAPPED_TO_PARTICIPANT_STATUS = !is.na(COHORT_DEFINITION),
    OFFICIAL_PD = COHORT_DEFINITION == "Parkinson's Disease",
    OFFICIAL_HEALTHY_CONTROL = COHORT_DEFINITION == "Healthy Control",
    OFFICIAL_LRRK2 = ENRLLRRK2 == "1",
    OFFICIAL_GBA1 = ENRLGBA == "1",
    OFFICIAL_SNCA = ENRLSNCA == "1",
    OFFICIAL_PINK1 = ENRLPINK1 == "1",
    OFFICIAL_PRKN = ENRLPRKN == "1",
    OFFICIAL_OTHER_MONOGENIC = ENRLOTHGV == "1",
    OFFICIAL_SPORADIC_PD = ENRLSRDC == "1",
    N_OFFICIAL_MONOGENIC_FLAGS =
      as.integer(OFFICIAL_LRRK2) +
      as.integer(OFFICIAL_GBA1) +
      as.integer(OFFICIAL_SNCA) +
      as.integer(OFFICIAL_PINK1) +
      as.integer(OFFICIAL_PRKN) +
      as.integer(OFFICIAL_OTHER_MONOGENIC),
    LRRK2_SUBTYPE = case_when(
      OFFICIAL_LRRK2 & str_detect(LRRK2_test_codes, "(^|\\| )1($| \\|)") ~ "G2019S",
      OFFICIAL_LRRK2 & !is.na(LRRK2_test_codes) & LRRK2_test_codes != "" ~ "Other_LRRK2_code",
      OFFICIAL_LRRK2 ~ "LRRK2_variant_code_not_available",
      TRUE ~ NA_character_
    ),
    G2019S_ONLY_SENSITIVITY_FLAG = LRRK2_SUBTYPE == "G2019S",
    GBA1_VARIANT_LABELS = case_when(
      OFFICIAL_GBA1 & !is.na(GBA1_test_codes) & GBA1_test_codes != "" ~ GBA1_test_codes,
      OFFICIAL_GBA1 ~ "GBA1_variant_code_not_available",
      TRUE ~ NA_character_
    ),
    FINAL_GROUP = case_when(
      !MAPPED_TO_PARTICIPANT_STATUS ~ "Other/Unclassified",
      OFFICIAL_PD & N_OFFICIAL_MONOGENIC_FLAGS > 1 ~ "Multiple_Genetic",
      OFFICIAL_PD & OFFICIAL_LRRK2 ~ "LRRK2_PD",
      OFFICIAL_PD & OFFICIAL_GBA1 ~ "GBA_PD",
      OFFICIAL_PD & OFFICIAL_SNCA ~ "SNCA_PD",
      OFFICIAL_PD & (OFFICIAL_PINK1 | OFFICIAL_PRKN | OFFICIAL_OTHER_MONOGENIC) ~
        "Other_Monogenic_PD",
      OFFICIAL_PD & OFFICIAL_SPORADIC_PD & N_OFFICIAL_MONOGENIC_FLAGS == 0 ~
        "Sporadic_PD",
      OFFICIAL_PD ~ "Unresolved_PD",
      OFFICIAL_HEALTHY_CONTROL ~ "Healthy_Control",
      TRUE ~ "Other/Unclassified"
    )
  ) %>%
  select(
    PATNO,
    EVENT_ID,
    FINAL_GROUP,
    MAPPED_TO_PARTICIPANT_STATUS,
    COHORT_DEFINITION,
    OFFICIAL_PD,
    OFFICIAL_HEALTHY_CONTROL,
    OFFICIAL_SPORADIC_PD,
    OFFICIAL_LRRK2,
    OFFICIAL_GBA1,
    OFFICIAL_SNCA,
    OFFICIAL_PINK1,
    OFFICIAL_PRKN,
    OFFICIAL_OTHER_MONOGENIC,
    N_OFFICIAL_MONOGENIC_FLAGS,
    LRRK2_SUBTYPE,
    G2019S_ONLY_SENSITIVITY_FLAG,
    GBA1_VARIANT_LABELS,
    LRRK2_test_codes,
    GBA1_test_codes,
    SNCA_test_codes,
    PROJECT314_SAMPLEQC_FAIL,
    PROJECT314_SAMPLEQC_WARN,
    PROJECT314_SampleQC_raw_values,
    SEX,
    ANALYSIS_AGE
  ) %>%
  arrange(FINAL_GROUP, PATNO)

write_csv_safe(group_mapping, group_mapping_file)

# ==================================================
# G–H. COHORT COUNTS AND FLOW
# ==================================================

group_order <- c(
  "LRRK2_PD",
  "GBA_PD",
  "Sporadic_PD",
  "Healthy_Control",
  "SNCA_PD",
  "Other_Monogenic_PD",
  "Multiple_Genetic",
  "Unresolved_PD",
  "Other/Unclassified"
)

group_counts <- group_mapping %>%
  mutate(
    FINAL_GROUP = factor(FINAL_GROUP, levels = group_order)
  ) %>%
  group_by(FINAL_GROUP) %>%
  summarise(
    N_participants = n(),
    N_male = sum(toupper(SEX) %in% c("M", "MALE", "1"), na.rm = TRUE),
    N_female = sum(toupper(SEX) %in% c("F", "FEMALE", "2"), na.rm = TRUE),
    mean_age = mean(ANALYSIS_AGE, na.rm = TRUE),
    median_age = median(ANALYSIS_AGE, na.rm = TRUE),
    SampleQC_FAIL = sum(PROJECT314_SAMPLEQC_FAIL, na.rm = TRUE),
    SampleQC_WARN = sum(PROJECT314_SAMPLEQC_WARN, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    mean_age = ifelse(is.nan(mean_age), NA_real_, mean_age),
    median_age = ifelse(is.na(median_age), NA_real_, median_age)
  )

lrrk2_subtype_counts <- group_mapping %>%
  filter(FINAL_GROUP == "LRRK2_PD") %>%
  count(LRRK2_SUBTYPE, name = "N_LRRK2_PD") %>%
  arrange(desc(N_LRRK2_PD))

gba_subtype_counts <- group_mapping %>%
  filter(FINAL_GROUP == "GBA_PD") %>%
  count(GBA1_VARIANT_LABELS, name = "N_GBA_PD") %>%
  arrange(desc(N_GBA_PD))

cohort_flow <- tibble(
  step = c(
    "Project 314 baseline PATNO",
    "Successfully mapped to official Participant Status",
    "Official Parkinson's disease",
    "Official healthy control",
    "Official PD with genetic information / subgroup designation",
    "Final primary groups: LRRK2_PD + GBA_PD + Sporadic_PD + Healthy_Control",
    "Final unresolved or excluded descriptive groups"
  ),
  N_participants = c(
    nrow(group_mapping),
    sum(group_mapping$MAPPED_TO_PARTICIPANT_STATUS, na.rm = TRUE),
    sum(group_mapping$OFFICIAL_PD, na.rm = TRUE),
    sum(group_mapping$OFFICIAL_HEALTHY_CONTROL, na.rm = TRUE),
    sum(
      group_mapping$OFFICIAL_PD &
        (
          group_mapping$OFFICIAL_LRRK2 |
            group_mapping$OFFICIAL_GBA1 |
            group_mapping$OFFICIAL_SNCA |
            group_mapping$OFFICIAL_PINK1 |
            group_mapping$OFFICIAL_PRKN |
            group_mapping$OFFICIAL_OTHER_MONOGENIC |
            group_mapping$OFFICIAL_SPORADIC_PD
        ),
      na.rm = TRUE
    ),
    sum(
      group_mapping$FINAL_GROUP %in%
        c("LRRK2_PD", "GBA_PD", "Sporadic_PD", "Healthy_Control"),
      na.rm = TRUE
    ),
    sum(
      group_mapping$FINAL_GROUP %in%
        c(
          "SNCA_PD",
          "Other_Monogenic_PD",
          "Multiple_Genetic",
          "Unresolved_PD",
          "Other/Unclassified"
        ),
      na.rm = TRUE
    )
  )
)

write_csv_safe(cohort_flow, cohort_flow_file)

# ==================================================
# I. SHORT MARKDOWN SUMMARY
# ==================================================

get_group_n <- function(group_name) {
  value <- group_counts$N_participants[
    as.character(group_counts$FINAL_GROUP) == group_name
  ]

  if (length(value) == 0) 0 else value[[1]]
}

get_group_qc <- function(group_name, qc_column) {
  value <- group_counts[[qc_column]][
    as.character(group_counts$FINAL_GROUP) == group_name
  ]

  if (length(value) == 0) 0 else value[[1]]
}

g2019s_n <- sum(
  group_mapping$FINAL_GROUP == "LRRK2_PD" &
    group_mapping$G2019S_ONLY_SENSITIVITY_FLAG,
  na.rm = TRUE
)

r1441g_n <- sum(
  group_mapping$FINAL_GROUP == "LRRK2_PD" &
    str_detect(group_mapping$LRRK2_test_codes, regex("R1441G", ignore_case = TRUE)),
  na.rm = TRUE
)

qc_by_group_text <- paste(
  paste0(
    as.character(group_counts$FINAL_GROUP),
    ": FAIL=",
    group_counts$SampleQC_FAIL,
    ", WARN=",
    group_counts$SampleQC_WARN
  ),
  collapse = "; "
)

writeLines(
  c(
    "# Project 314 CSF Stage 2 Group Counts",
    "",
    paste0("1. Project 314 baseline N: ", nrow(group_mapping)),
    paste0(
      "2. Successfully mapped to official PPMI cohort data: ",
      sum(group_mapping$MAPPED_TO_PARTICIPANT_STATUS, na.rm = TRUE)
    ),
    paste0("3. LRRK2-PD N: ", get_group_n("LRRK2_PD")),
    paste0("4. G2019S N: ", g2019s_n),
    paste0("5. R1441G N: ", r1441g_n),
    paste0("6. GBA-PD N: ", get_group_n("GBA_PD")),
    paste0("7. Sporadic-PD N: ", get_group_n("Sporadic_PD")),
    paste0("8. Healthy-Control N: ", get_group_n("Healthy_Control")),
    paste0(
      "9. SNCA/other monogenic N: ",
      get_group_n("SNCA_PD") + get_group_n("Other_Monogenic_PD")
    ),
    paste0("10. Multiple-genetic N: ", get_group_n("Multiple_Genetic")),
    paste0("11. Unresolved-PD N: ", get_group_n("Unresolved_PD")),
    paste0("12. SampleQC FAIL/WARN counts by group: ", qc_by_group_text),
    paste0(
      "13. Disease-status source variable: Participant_Status_15May2026.csv / COHORT_DEFINITION."
    ),
    paste0(
      "14. Mutation-status source variables: Participant_Status_15May2026.csv / ",
      "ENRLLRRK2, ENRLGBA, ENRLSNCA, ENRLPINK1, ENRLPRKN, ENRLOTHGV, ENRLSRDC; ",
      "Genetic_Testing_Results_08Jul2026.csv / GENECAT, MUTRSLT, LRRKCD, GBACD, SNCACD."
    ),
    "",
    "Notes:",
    "- LRRKCD == 1 is reported as G2019S according to PPMI Genetic Testing Results documentation.",
    "- R1441G is reported only when its exact label appears in the supplied genetic file.",
    "- Participants lacking an official sporadic or monogenic designation remain Unresolved_PD.",
    "- No differential proteomics, pathway analysis, or sample exclusion was performed."
  ),
  summary_file
)

cat("Project 314 Stage 2 group mapping complete.\n")
