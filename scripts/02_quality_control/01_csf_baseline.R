#!/usr/bin/env Rscript
# ============================================================
# PPMI Project 314 CSF
# Memory- and disk-bounded baseline analysis-ready build
#
# OUTPUT DESIGN
#   1) one row per participant
#   2) one row per assay
#   3) one compact PATNO x OlinkID Parquet values table
#   4) one build/validation audit
#
# This script does not run differential proteomics or any other
# downstream analysis. The 13.8-million-row source is partitioned once,
# collapsed in small buckets, and never materialized as one wide table.
# ============================================================

required_packages <- c("DBI", "duckdb", "data.table")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_packages) > 0L) {
  stop(
    "Install required packages first: install.packages(c(",
    paste(sprintf("'%s'", missing_packages), collapse = ", "),
    "))"
  )
}

suppressPackageStartupMessages({
  library(DBI)
  library(duckdb)
  library(data.table)
})

build_project314_relational_baseline <- function() {

  # ----------------------------------------------------------
  # 1. Locked paths and resource limits
  # ----------------------------------------------------------

  env_or_default <- function(name, default) {
    value <- Sys.getenv(name, unset = "")
    if (nzchar(value)) value else default
  }

  # Defaults are locked to the real Project 314 files. Environment overrides
  # exist only for reproducible validation/testing and are not needed normally.
  input_parquet <- env_or_default(
    "PROJECT314_INPUT_PARQUET",
    "work/project314.parquet"
  )
  mapping_file <- env_or_default(
    "PROJECT314_MAPPING_FILE",
    "work/01_PROJECT314_BASELINE_GROUP_MAPPING.csv"
  )
  methods_file <- env_or_default(
    "PROJECT314_METHODS_FILE",
    "work/PPMI_Project_314_Methods_20260710.pdf"
  )
  output_dir <- env_or_default(
    "PROJECT314_OUTPUT_DIR",
    "work"
  )

  participants_file <- file.path(
    output_dir,
    "PROJECT314_CSF_BASELINE_PARTICIPANTS.csv"
  )
  assays_file <- file.path(
    output_dir,
    "PROJECT314_CSF_BASELINE_ASSAYS.csv"
  )
  values_file <- file.path(
    output_dir,
    "PROJECT314_CSF_BASELINE_VALUES.parquet"
  )
  audit_file <- file.path(
    output_dir,
    "PROJECT314_CSF_BASELINE_BUILD_AUDIT.md"
  )

  final_outputs <- c(
    participants_file,
    assays_file,
    values_file,
    audit_file
  )

  stopifnot(
    file.exists(input_parquet),
    file.exists(mapping_file),
    file.exists(methods_file),
    dir.exists(output_dir)
  )

  existing_outputs <- final_outputs[file.exists(final_outputs)]
  if (length(existing_outputs) > 0L) {
    stop(
      "Output file(s) already exist. Move or rename them before rebuilding:\n",
      paste(existing_outputs, collapse = "\n")
    )
  }

  stale_work <- list.files(
    output_dir,
    pattern = "^\\.PROJECT314_RELATIONAL_WORK_",
    full.names = TRUE,
    all.files = TRUE
  )
  if (length(stale_work) > 0L) {
    stop(
      "A work directory from an earlier interrupted relational build exists. ",
      "Do not start another build until it is reviewed/removed:\n",
      paste(stale_work, collapse = "\n")
    )
  }

  # Refuse to begin when free space is already low. This is only a safety
  # floor; the bucketed build normally uses far less than this amount.
  df_output <- system2("df", c("-Pk", output_dir), stdout = TRUE)
  df_fields <- strsplit(trimws(tail(df_output, 1L)), "[[:space:]]+")[[1L]]
  available_gb <- suppressWarnings(as.numeric(df_fields[[4L]]) / 1024^2)
  if (is.finite(available_gb) && available_gb < 8) {
    stop(
      sprintf(
        "Only %.1f GB is free. Free at least 8 GB before starting this build.",
        available_gb
      )
    )
  }

  # 32 buckets keeps each median-collapse job small on an 8-GB Mac.
  bucket_count <- 32L
  duckdb_memory_limit <- "2GB"
  duckdb_temp_limit <- "4GB"

  run_tag <- paste0(Sys.getpid(), "_", format(Sys.time(), "%Y%m%d%H%M%S"))
  work_root <- file.path(output_dir, paste0(".PROJECT314_RELATIONAL_WORK_", run_tag))
  raw_bucket_root <- file.path(work_root, "raw_buckets")
  collapsed_root <- file.path(work_root, "collapsed_buckets")
  duckdb_spill <- file.path(work_root, "duckdb_spill")

  dir.create(work_root, recursive = TRUE, showWarnings = FALSE)
  dir.create(collapsed_root, recursive = TRUE, showWarnings = FALSE)
  dir.create(duckdb_spill, recursive = TRUE, showWarnings = FALSE)

  safe_unlink_work <- function(path) {
    work_abs <- normalizePath(work_root, mustWork = FALSE)
    path_abs <- normalizePath(path, mustWork = FALSE)
    if (!startsWith(paste0(path_abs, "/"), paste0(work_abs, "/"))) {
      stop("Refusing to delete a path outside the unique Project 314 work directory.")
    }
    unlink(path, recursive = TRUE, force = TRUE)
  }

  con <- NULL
  on.exit({
    if (!is.null(con)) {
      try(DBI::dbDisconnect(con, shutdown = TRUE), silent = TRUE)
    }
    if (dir.exists(work_root)) {
      safe_unlink_work(work_root)
    }
  }, add = TRUE)

  input_info_before <- file.info(c(input_parquet, mapping_file, methods_file))

  # ----------------------------------------------------------
  # 2. Stage 2 participant mapping
  # ----------------------------------------------------------

  normalise_patno <- function(x) {
    x <- trimws(as.character(x))
    sub("\\.0+$", "", x)
  }

  as_logical_flag <- function(x) {
    z <- toupper(trimws(as.character(x)))
    ifelse(
      z %in% c("TRUE", "T", "1", "YES"), TRUE,
      ifelse(z %in% c("FALSE", "F", "0", "NO"), FALSE, NA)
    )
  }

  mapping <- data.table::fread(
    mapping_file,
    na.strings = c("", "NA", "N/A"),
    data.table = TRUE,
    check.names = FALSE
  )

  if (!"PATNO" %in% names(mapping)) {
    stop("Stage 2 mapping does not contain PATNO.")
  }

  mapping[, PATNO := normalise_patno(PATNO)]

  if (anyNA(mapping$PATNO) || any(mapping$PATNO == "")) {
    stop("Stage 2 mapping contains missing PATNO values.")
  }
  if (anyDuplicated(mapping$PATNO)) {
    stop("PATNO is not unique in the Stage 2 mapping.")
  }

  prodromal_required <- c("OFFICIAL_LRRK2", "OFFICIAL_PD", "COHORT_DEFINITION")
  prodromal_mapping_available <- all(prodromal_required %in% names(mapping))

  if (prodromal_mapping_available) {
    mapping[, LRRK2_PRODROMAL_FROM_EXISTING_MAPPING :=
      as_logical_flag(OFFICIAL_LRRK2) == TRUE &
      as_logical_flag(OFFICIAL_PD) == FALSE &
      toupper(trimws(as.character(COHORT_DEFINITION))) == "PRODROMAL"
    ]
    mapping[
      is.na(LRRK2_PRODROMAL_FROM_EXISTING_MAPPING),
      LRRK2_PRODROMAL_FROM_EXISTING_MAPPING := FALSE
    ]
    prodromal_note <- paste0(
      "A transparent LRRK2_PRODROMAL_FROM_EXISTING_MAPPING flag was derived ",
      "only from existing official Stage 2 fields. FINAL_GROUP was not changed."
    )
  } else {
    mapping[, LRRK2_PRODROMAL_FROM_EXISTING_MAPPING := FALSE]
    prodromal_note <- paste0(
      "Prodromal LRRK2 classification remains unresolved because Stage 2 lacks: ",
      paste(setdiff(prodromal_required, names(mapping)), collapse = ", "),
      ". No classification was fabricated."
    )
  }

  # ----------------------------------------------------------
  # 3. Bounded DuckDB session
  # ----------------------------------------------------------

  con <- DBI::dbConnect(duckdb::duckdb(), dbdir = ":memory:")
  DBI::dbExecute(con, "SET threads=2")
  DBI::dbExecute(con, paste0("SET memory_limit='", duckdb_memory_limit, "'"))
  DBI::dbExecute(con, paste0("SET max_temp_directory_size='", duckdb_temp_limit, "'"))
  DBI::dbExecute(con, "SET preserve_insertion_order=false")
  DBI::dbExecute(
    con,
    paste0("SET temp_directory=", DBI::dbQuoteString(con, duckdb_spill))
  )

  DBI::dbWriteTable(
    con,
    "stage2_mapping",
    as.data.frame(mapping),
    overwrite = TRUE,
    temporary = TRUE
  )

  source_sql <- as.character(DBI::dbQuoteString(con, input_parquet))

  required_source_columns <- c(
    "PATNO", "EVENT_ID", "SampleType", "AssayType", "OlinkID",
    "Assay", "UniProt", "Panel", "NPX", "LOD", "LAB_QC_FLAG",
    "SampleQC", "AssayQC", "Normalization", "SampleBlockQCFail",
    "BlockQCFail"
  )

  source_columns <- DBI::dbGetQuery(
    con,
    paste0("DESCRIBE SELECT * FROM read_parquet(", source_sql, ")")
  )$column_name

  missing_source_columns <- setdiff(required_source_columns, source_columns)
  if (length(missing_source_columns) > 0L) {
    stop(
      "Source Parquet is missing required column(s): ",
      paste(missing_source_columns, collapse = ", ")
    )
  }

  # Exact-token parsing is performed by surrounding the normalized token
  # string with pipes. Thus code 6 does not match 16, while 2|6 matches 6.
  DBI::dbExecute(
    con,
    paste0(
      "CREATE TEMP VIEW baseline_flagged AS\n",
      "SELECT\n",
      "  CAST(CAST(PATNO AS BIGINT) AS VARCHAR) AS PATNO,\n",
      "  CAST(OlinkID AS VARCHAR) AS OlinkID,\n",
      "  CAST(Assay AS VARCHAR) AS Assay,\n",
      "  CAST(UniProt AS VARCHAR) AS UniProt,\n",
      "  CAST(Panel AS VARCHAR) AS Panel,\n",
      "  CAST(NPX AS DOUBLE) AS NPX,\n",
      "  CAST(LOD AS DOUBLE) AS LOD,\n",
      "  CAST(LAB_QC_FLAG AS VARCHAR) AS LAB_QC_FLAG,\n",
      "  CAST(SampleQC AS VARCHAR) AS SampleQC,\n",
      "  CAST(AssayQC AS VARCHAR) AS AssayQC,\n",
      "  CAST(Normalization AS VARCHAR) AS Normalization,\n",
      "  strpos('|' || regexp_replace(coalesce(CAST(LAB_QC_FLAG AS VARCHAR), ''), '[[:space:]]+', '', 'g') || '|', '|2|') > 0 AS LAB_CODE2_ROW,\n",
      "  strpos('|' || regexp_replace(coalesce(CAST(LAB_QC_FLAG AS VARCHAR), ''), '[[:space:]]+', '', 'g') || '|', '|6|') > 0 AS LAB_CODE6_ROW,\n",
      "  strpos('|' || regexp_replace(coalesce(CAST(LAB_QC_FLAG AS VARCHAR), ''), '[[:space:]]+', '', 'g') || '|', '|7|') > 0 AS LAB_CODE7_ROW,\n",
      "  upper(trim(coalesce(CAST(SampleQC AS VARCHAR), ''))) IN ('FAIL', 'FAILED') AS SAMPLEQC_FAIL_ROW,\n",
      "  upper(trim(coalesce(CAST(SampleQC AS VARCHAR), ''))) IN ('WARN', 'WARNING') AS SAMPLEQC_WARN_ROW,\n",
      "  upper(trim(coalesce(CAST(AssayQC AS VARCHAR), ''))) IN ('FAIL', 'FAILED') AS ASSAYQC_FAIL_ROW,\n",
      "  upper(trim(coalesce(CAST(AssayQC AS VARCHAR), ''))) IN ('WARN', 'WARNING') AS ASSAYQC_WARN_ROW,\n",
      "  upper(trim(coalesce(CAST(Normalization AS VARCHAR), ''))) = 'EXCLUDED' AS NORMALIZATION_EXCLUDED_ROW,\n",
      "  coalesce(CAST(SampleBlockQCFail AS DOUBLE), 0) > 1 AS SAMPLEBLOCK_FAIL_ROW,\n",
      "  coalesce(CAST(BlockQCFail AS DOUBLE), 0) > 1 AS BLOCK_FAIL_ROW,\n",
      "  NOT (\n",
      "    upper(trim(coalesce(CAST(AssayQC AS VARCHAR), ''))) IN ('FAIL', 'FAILED') OR\n",
      "    upper(trim(coalesce(CAST(Normalization AS VARCHAR), ''))) = 'EXCLUDED' OR\n",
      "    coalesce(CAST(SampleBlockQCFail AS DOUBLE), 0) > 1 OR\n",
      "    coalesce(CAST(BlockQCFail AS DOUBLE), 0) > 1\n",
      "  ) AS TECHNICAL_ROW_VALID\n",
      "FROM read_parquet(", source_sql, ")\n",
      "WHERE EVENT_ID = 'BL'\n",
      "  AND SampleType = 'SAMPLE'\n",
      "  AND AssayType = 'assay'\n",
      "  AND PATNO IS NOT NULL\n",
      "  AND OlinkID IS NOT NULL"
    )
  )

  # ----------------------------------------------------------
  # 4. Participant QC and early validation
  # ----------------------------------------------------------

  DBI::dbExecute(
    con,
    paste0(
      "CREATE TEMP TABLE participant_qc AS\n",
      "SELECT\n",
      "  PATNO,\n",
      "  bool_or(LAB_CODE6_ROW) AS CODE6_ANY,\n",
      "  bool_or(LAB_CODE7_ROW) AS CODE7_ANY,\n",
      "  bool_or(SAMPLEQC_FAIL_ROW) AS SAMPLEQC_FAIL_ANY,\n",
      "  bool_or(SAMPLEQC_WARN_ROW) AS SAMPLEQC_WARN_ANY,\n",
      "  string_agg(DISTINCT nullif(trim(LAB_QC_FLAG), ''), ' | ') AS LAB_QC_FLAG_RAW_VALUES,\n",
      "  string_agg(DISTINCT nullif(trim(SampleQC), ''), ' | ') AS SAMPLEQC_RAW_VALUES,\n",
      "  count(*) AS N_BASELINE_RAW_ASSAY_ROWS,\n",
      "  count(DISTINCT OlinkID) AS N_BASELINE_OLINKID,\n",
      "  NOT (bool_or(LAB_CODE6_ROW) OR bool_or(SAMPLEQC_FAIL_ROW)) AS PRIMARY_SAMPLE_ELIGIBLE\n",
      "FROM baseline_flagged\n",
      "GROUP BY PATNO"
    )
  )

  unmatched <- DBI::dbGetQuery(
    con,
    paste0(
      "SELECT q.PATNO\n",
      "FROM participant_qc q\n",
      "LEFT JOIN stage2_mapping m USING (PATNO)\n",
      "WHERE m.PATNO IS NULL\n",
      "ORDER BY q.PATNO"
    )
  )

  if (nrow(unmatched) > 0L) {
    error_file <- file.path(
      output_dir,
      paste0("PROJECT314_CSF_BASELINE_UNMATCHED_PATNO_", run_tag, ".csv")
    )
    data.table::fwrite(unmatched, error_file, na = "")
    stop(
      nrow(unmatched),
      " baseline participant(s) are absent from Stage 2 mapping. See: ",
      error_file
    )
  }

  participant_qc <- data.table::as.data.table(
    DBI::dbGetQuery(con, "SELECT * FROM participant_qc ORDER BY PATNO")
  )

  participants <- merge(
    mapping,
    participant_qc,
    by = "PATNO",
    all = FALSE,
    sort = FALSE
  )
  participants[, BASELINE_SOURCE_PRESENT := TRUE]
  data.table::setorder(participants, PATNO)

  if (anyDuplicated(participants$PATNO)) {
    stop("Participant output is not unique by PATNO.")
  }

  expected_primary_counts <- data.table::data.table(
    FINAL_GROUP = c("LRRK2_PD", "Sporadic_PD", "Healthy_Control"),
    EXPECTED_N = c(88L, 459L, 120L)
  )

  actual_primary_counts <- participants[
    PRIMARY_SAMPLE_ELIGIBLE == TRUE &
      FINAL_GROUP %chin% expected_primary_counts$FINAL_GROUP,
    .(ACTUAL_N = .N),
    by = FINAL_GROUP
  ]

  count_validation <- merge(
    expected_primary_counts,
    actual_primary_counts,
    by = "FINAL_GROUP",
    all.x = TRUE
  )
  count_validation[is.na(ACTUAL_N), ACTUAL_N := 0L]

  if (any(count_validation$EXPECTED_N != count_validation$ACTUAL_N)) {
    error_file <- file.path(
      output_dir,
      paste0("PROJECT314_CSF_BASELINE_COUNT_VALIDATION_", run_tag, ".csv")
    )
    data.table::fwrite(
      participants[
        FINAL_GROUP %chin% expected_primary_counts$FINAL_GROUP,
        .(
          PATNO, FINAL_GROUP, CODE6_ANY, CODE7_ANY,
          SAMPLEQC_FAIL_ANY, SAMPLEQC_WARN_ANY,
          PRIMARY_SAMPLE_ELIGIBLE,
          LAB_QC_FLAG_RAW_VALUES, SAMPLEQC_RAW_VALUES
        )
      ],
      error_file,
      na = ""
    )
    stop(
      "Principal-group counts differ from validation targets: ",
      paste0(
        count_validation$FINAL_GROUP,
        "=", count_validation$ACTUAL_N,
        " (expected ", count_validation$EXPECTED_N, ")",
        collapse = "; "
      ),
      ". See: ", error_file
    )
  }

  DBI::dbWriteTable(
    con,
    "participants",
    as.data.frame(participants),
    overwrite = TRUE,
    temporary = TRUE
  )

  cat("Participant QC validated. Creating 32 bounded raw partitions...\n")

  # ----------------------------------------------------------
  # 5. One streaming pass: compact raw rows into 32 partitions
  # ----------------------------------------------------------

  raw_root_sql <- as.character(DBI::dbQuoteString(con, raw_bucket_root))

  DBI::dbExecute(
    con,
    paste0(
      "COPY (\n",
      "  SELECT\n",
      "    PATNO, OlinkID, Assay, UniProt, Panel, NPX, LOD,\n",
      "    AssayQC, Normalization,\n",
      "    LAB_CODE2_ROW, LAB_CODE7_ROW,\n",
      "    ASSAYQC_FAIL_ROW, ASSAYQC_WARN_ROW,\n",
      "    NORMALIZATION_EXCLUDED_ROW,\n",
      "    SAMPLEBLOCK_FAIL_ROW, BLOCK_FAIL_ROW,\n",
      "    TECHNICAL_ROW_VALID,\n",
      "    CAST(hash(PATNO) % ", bucket_count, " AS INTEGER) AS BUCKET\n",
      "  FROM baseline_flagged\n",
      ") TO ", raw_root_sql, " (\n",
      "  FORMAT PARQUET,\n",
      "  PARTITION_BY (BUCKET),\n",
      "  COMPRESSION ZSTD,\n",
      "  ROW_GROUP_SIZE 100000\n",
      ")"
    )
  )

  raw_glob <- file.path(raw_bucket_root, "**", "*.parquet")
  raw_glob_sql <- as.character(DBI::dbQuoteString(con, raw_glob))

  raw_counts <- DBI::dbGetQuery(
    con,
    paste0(
      "SELECT count(*) AS N_BASELINE_RAW_ROWS,\n",
      "       count(DISTINCT PATNO) AS N_BASELINE_PARTICIPANTS\n",
      "FROM read_parquet(", raw_glob_sql, ", hive_partitioning = true)"
    )
  )

  DBI::dbExecute(
    con,
    paste0(
      "CREATE TEMP TABLE assay_metadata AS\n",
      "SELECT\n",
      "  OlinkID,\n",
      "  string_agg(DISTINCT nullif(trim(Assay), ''), ' | ') AS Assay,\n",
      "  string_agg(DISTINCT nullif(trim(UniProt), ''), ' | ') AS UniProt,\n",
      "  string_agg(DISTINCT nullif(trim(Panel), ''), ' | ') AS Panel,\n",
      "  string_agg(DISTINCT nullif(trim(AssayQC), ''), ' | ') AS ASSAYQC_RAW_VALUES,\n",
      "  string_agg(DISTINCT nullif(trim(Normalization), ''), ' | ') AS NORMALIZATION_RAW_VALUES,\n",
      "  count(*) AS N_RAW_TECHNICAL_ROWS,\n",
      "  count(DISTINCT PATNO) AS N_PARTICIPANTS_RAW,\n",
      "  sum(CASE WHEN LAB_CODE2_ROW THEN 1 ELSE 0 END) AS N_RAW_CODE2_ROWS,\n",
      "  sum(CASE WHEN LAB_CODE7_ROW THEN 1 ELSE 0 END) AS N_RAW_CODE7_ROWS,\n",
      "  sum(CASE WHEN NOT TECHNICAL_ROW_VALID THEN 1 ELSE 0 END) AS N_RAW_TECHNICALLY_INVALID_ROWS,\n",
      "  sum(CASE WHEN ASSAYQC_FAIL_ROW THEN 1 ELSE 0 END) AS N_RAW_ASSAYQC_FAIL_ROWS,\n",
      "  sum(CASE WHEN ASSAYQC_WARN_ROW THEN 1 ELSE 0 END) AS N_RAW_ASSAYQC_WARN_ROWS\n",
      "FROM read_parquet(", raw_glob_sql, ", hive_partitioning = true)\n",
      "GROUP BY OlinkID"
    )
  )

  # ----------------------------------------------------------
  # 6. Median collapse one small bucket at a time
  # ----------------------------------------------------------

  duplicates_after <- 0

  for (bucket in seq.int(0L, bucket_count - 1L)) {
    bucket_dir <- file.path(raw_bucket_root, paste0("BUCKET=", bucket))
    if (!dir.exists(bucket_dir)) {
      next
    }

    bucket_glob <- file.path(bucket_dir, "*.parquet")
    bucket_glob_sql <- as.character(DBI::dbQuoteString(con, bucket_glob))
    collapsed_file <- file.path(
      collapsed_root,
      sprintf("collapsed_%02d.parquet", bucket)
    )
    collapsed_file_sql <- as.character(DBI::dbQuoteString(con, collapsed_file))

    cat(sprintf("Collapsing bucket %02d/%02d...\n", bucket + 1L, bucket_count))

    DBI::dbExecute(
      con,
      paste0(
        "COPY (\n",
        "  SELECT\n",
        "    PATNO, OlinkID,\n",
        "    median(NPX) AS NPX_RAW,\n",
        "    median(CASE WHEN TECHNICAL_ROW_VALID THEN NPX ELSE NULL END) AS NPX_QC_NOMAD,\n",
        "    median(LOD) AS LOD,\n",
        "    count(*) AS TECHNICAL_ROWS_COLLAPSED,\n",
        "    sum(CASE WHEN TECHNICAL_ROW_VALID THEN 1 ELSE 0 END) AS TECHNICALLY_VALID_ROWS,\n",
        "    count(CASE WHEN TECHNICAL_ROW_VALID THEN NPX ELSE NULL END) AS TECHNICALLY_VALID_NPX_ROWS,\n",
        "    count(DISTINCT LOD) AS LOD_DISTINCT_NONMISSING,\n",
        "    bool_or(LAB_CODE2_ROW) AS LAB_CODE2_ANY_ROW,\n",
        "    bool_or(LAB_CODE7_ROW) AS LAB_CODE7_ANY_ROW,\n",
        "    bool_or(NOT TECHNICAL_ROW_VALID) AS TECHNICAL_QC_INVALID_ANY,\n",
        "    bool_or(ASSAYQC_FAIL_ROW) AS ASSAYQC_FAIL_ANY_ROW,\n",
        "    bool_or(ASSAYQC_WARN_ROW) AS ASSAYQC_WARN_ANY_ROW,\n",
        "    bool_or(NORMALIZATION_EXCLUDED_ROW) AS NORMALIZATION_EXCLUDED_ANY_ROW,\n",
        "    bool_or(SAMPLEBLOCK_FAIL_ROW) AS SAMPLEBLOCK_FAIL_ANY_ROW,\n",
        "    bool_or(BLOCK_FAIL_ROW) AS BLOCK_FAIL_ANY_ROW\n",
        "  FROM read_parquet(", bucket_glob_sql, ")\n",
        "  GROUP BY PATNO, OlinkID\n",
        ") TO ", collapsed_file_sql, " (\n",
        "  FORMAT PARQUET, COMPRESSION ZSTD, ROW_GROUP_SIZE 100000\n",
        ")"
      )
    )

    # Validate uniqueness inside the bounded bucket. Because every PATNO is
    # deterministically assigned to one bucket, the sum is also the global
    # post-collapse duplicate count without a large all-data GROUP BY.
    collapsed_file_read_sql <- as.character(
      DBI::dbQuoteString(con, collapsed_file)
    )
    bucket_duplicates <- DBI::dbGetQuery(
      con,
      paste0(
        "SELECT count(*) AS N_DUPLICATE_KEYS FROM (\n",
        "  SELECT PATNO, OlinkID\n",
        "  FROM read_parquet(", collapsed_file_read_sql, ")\n",
        "  GROUP BY PATNO, OlinkID\n",
        "  HAVING count(*) > 1\n",
        ") x"
      )
    )$N_DUPLICATE_KEYS[[1]]
    duplicates_after <- duplicates_after + bucket_duplicates

    # The raw bucket is no longer needed after its collapsed file exists.
    safe_unlink_work(bucket_dir)
  }

  if (dir.exists(raw_bucket_root)) {
    safe_unlink_work(raw_bucket_root)
  }

  collapsed_glob <- file.path(collapsed_root, "*.parquet")
  collapsed_glob_sql <- as.character(DBI::dbQuoteString(con, collapsed_glob))

  collapsed_file_count <- length(Sys.glob(collapsed_glob))
  if (collapsed_file_count < 1L) {
    stop("No collapsed bucket files were produced.")
  }

  # ----------------------------------------------------------
  # 7. One global assay-specific 5-MAD threshold
  # ----------------------------------------------------------

  cat("Calculating global assay-specific 5-MAD thresholds...\n")

  DBI::dbExecute(
    con,
    paste0(
      "CREATE TEMP TABLE assay_centers AS\n",
      "SELECT\n",
      "  v.OlinkID,\n",
      "  count(v.NPX_QC_NOMAD) AS N_VALUES_FOR_THRESHOLD,\n",
      "  median(v.NPX_QC_NOMAD) AS ASSAY_MEDIAN_NPX\n",
      "FROM read_parquet(", collapsed_glob_sql, ") v\n",
      "INNER JOIN participants p USING (PATNO)\n",
      "WHERE p.PRIMARY_SAMPLE_ELIGIBLE = TRUE\n",
      "  AND v.NPX_QC_NOMAD IS NOT NULL\n",
      "GROUP BY v.OlinkID"
    )
  )

  DBI::dbExecute(
    con,
    paste0(
      "CREATE TEMP TABLE assay_mad_base AS\n",
      "SELECT\n",
      "  c.OlinkID, c.N_VALUES_FOR_THRESHOLD, c.ASSAY_MEDIAN_NPX,\n",
      "  1.4826 * median(abs(v.NPX_QC_NOMAD - c.ASSAY_MEDIAN_NPX)) AS SCALED_MAD\n",
      "FROM assay_centers c\n",
      "INNER JOIN read_parquet(", collapsed_glob_sql, ") v USING (OlinkID)\n",
      "INNER JOIN participants p USING (PATNO)\n",
      "WHERE p.PRIMARY_SAMPLE_ELIGIBLE = TRUE\n",
      "  AND v.NPX_QC_NOMAD IS NOT NULL\n",
      "GROUP BY c.OlinkID, c.N_VALUES_FOR_THRESHOLD, c.ASSAY_MEDIAN_NPX"
    )
  )

  DBI::dbExecute(
    con,
    paste0(
      "CREATE TEMP TABLE assay_thresholds AS\n",
      "SELECT\n",
      "  *,\n",
      "  CASE\n",
      "    WHEN N_VALUES_FOR_THRESHOLD < 3 THEN FALSE\n",
      "    WHEN SCALED_MAD IS NULL OR NOT isfinite(SCALED_MAD) THEN FALSE\n",
      "    WHEN SCALED_MAD = 0 THEN FALSE\n",
      "    ELSE TRUE\n",
      "  END AS MAD_RELIABLE,\n",
      "  CASE\n",
      "    WHEN N_VALUES_FOR_THRESHOLD < 3 THEN 'N_LT_3'\n",
      "    WHEN SCALED_MAD IS NULL OR NOT isfinite(SCALED_MAD) THEN 'MAD_NOT_ESTIMABLE'\n",
      "    WHEN SCALED_MAD = 0 THEN 'MAD_ZERO'\n",
      "    ELSE 'OK'\n",
      "  END AS MAD_STATUS,\n",
      "  CASE WHEN N_VALUES_FOR_THRESHOLD >= 3 AND SCALED_MAD > 0\n",
      "       THEN ASSAY_MEDIAN_NPX - 5 * SCALED_MAD ELSE NULL END AS LOWER_5MAD,\n",
      "  CASE WHEN N_VALUES_FOR_THRESHOLD >= 3 AND SCALED_MAD > 0\n",
      "       THEN ASSAY_MEDIAN_NPX + 5 * SCALED_MAD ELSE NULL END AS UPPER_5MAD\n",
      "FROM assay_mad_base"
    )
  )

  # ----------------------------------------------------------
  # 8. Stream the compact final values Parquet
  # ----------------------------------------------------------

  temp_values <- file.path(work_root, basename(values_file))
  temp_values_sql <- as.character(DBI::dbQuoteString(con, temp_values))

  cat("Writing compact PATNO x OlinkID values Parquet...\n")

  DBI::dbExecute(
    con,
    paste0(
      "COPY (\n",
      "  WITH joined AS (\n",
      "    SELECT\n",
      "      v.*, p.PRIMARY_SAMPLE_ELIGIBLE,\n",
      "      t.MAD_RELIABLE, t.LOWER_5MAD, t.UPPER_5MAD\n",
      "    FROM read_parquet(", collapsed_glob_sql, ") v\n",
      "    INNER JOIN participants p USING (PATNO)\n",
      "    LEFT JOIN assay_thresholds t USING (OlinkID)\n",
      "  ), flagged AS (\n",
      "    SELECT *,\n",
      "      CASE\n",
      "        WHEN PRIMARY_SAMPLE_ELIGIBLE = FALSE THEN FALSE\n",
      "        WHEN NPX_QC_NOMAD IS NULL THEN FALSE\n",
      "        WHEN coalesce(MAD_RELIABLE, FALSE) = FALSE THEN FALSE\n",
      "        ELSE NPX_QC_NOMAD < LOWER_5MAD OR NPX_QC_NOMAD > UPPER_5MAD\n",
      "      END AS OUTLIER_5MAD\n",
      "    FROM joined\n",
      "  ), cleaned AS (\n",
      "    SELECT *,\n",
      "      CASE\n",
      "        WHEN PRIMARY_SAMPLE_ELIGIBLE = FALSE THEN NULL\n",
      "        WHEN OUTLIER_5MAD THEN NULL\n",
      "        ELSE NPX_QC_NOMAD\n",
      "      END AS NPX_PRIMARY\n",
      "    FROM flagged\n",
      "  )\n",
      "  SELECT\n",
      "    PATNO, OlinkID,\n",
      "    NPX_RAW, NPX_QC_NOMAD, NPX_PRIMARY, LOD,\n",
      "    CASE WHEN NPX_RAW IS NULL OR LOD IS NULL THEN NULL ELSE NPX_RAW > LOD END AS ABOVE_LOD_RAW,\n",
      "    CASE WHEN NPX_PRIMARY IS NULL OR LOD IS NULL THEN NULL ELSE NPX_PRIMARY > LOD END AS ABOVE_LOD_PRIMARY,\n",
      "    OUTLIER_5MAD,\n",
      "    LAB_CODE2_ANY_ROW, LAB_CODE7_ANY_ROW,\n",
      "    TECHNICAL_QC_INVALID_ANY,\n",
      "    ASSAYQC_FAIL_ANY_ROW, ASSAYQC_WARN_ANY_ROW,\n",
      "    NORMALIZATION_EXCLUDED_ANY_ROW,\n",
      "    SAMPLEBLOCK_FAIL_ANY_ROW, BLOCK_FAIL_ANY_ROW,\n",
      "    TECHNICAL_ROWS_COLLAPSED,\n",
      "    TECHNICALLY_VALID_ROWS, TECHNICALLY_VALID_NPX_ROWS,\n",
      "    LOD_DISTINCT_NONMISSING\n",
      "  FROM cleaned\n",
      ") TO ", temp_values_sql, " (\n",
      "  FORMAT PARQUET, COMPRESSION ZSTD, ROW_GROUP_SIZE 100000\n",
      ")"
    )
  )

  # ----------------------------------------------------------
  # 9. Final validations
  # ----------------------------------------------------------

  values_sql <- as.character(DBI::dbQuoteString(con, temp_values))

  value_counts <- DBI::dbGetQuery(
    con,
    paste0(
      "SELECT\n",
      "  count(*) AS N_PARTICIPANT_ASSAY_ROWS,\n",
      "  count(NPX_RAW) AS N_NONMISSING_NPX_RAW,\n",
      "  count(NPX_QC_NOMAD) AS N_NONMISSING_NPX_QC_NOMAD,\n",
      "  count(NPX_PRIMARY) AS N_NONMISSING_NPX_PRIMARY,\n",
      "  sum(CASE WHEN OUTLIER_5MAD THEN 1 ELSE 0 END) AS N_OUTLIER_5MAD,\n",
      "  sum(CASE WHEN TECHNICAL_ROWS_COLLAPSED > 1 THEN 1 ELSE 0 END) AS N_DUPLICATE_KEYS_BEFORE_COLLAPSE,\n",
      "  sum(CASE WHEN TECHNICAL_ROWS_COLLAPSED > 1 THEN TECHNICAL_ROWS_COLLAPSED - 1 ELSE 0 END) AS N_EXTRA_TECHNICAL_ROWS_COLLAPSED\n",
      "FROM read_parquet(", values_sql, ")"
    )
  )

  critical_checks <- DBI::dbGetQuery(
    con,
    paste0(
      "SELECT\n",
      "  sum(CASE WHEN p.PRIMARY_SAMPLE_ELIGIBLE = FALSE AND v.NPX_PRIMARY IS NOT NULL THEN 1 ELSE 0 END) AS INELIGIBLE_PRIMARY_VALUE_ERRORS,\n",
      "  sum(CASE WHEN p.CODE6_ANY = TRUE AND v.NPX_PRIMARY IS NOT NULL THEN 1 ELSE 0 END) AS CODE6_PRIMARY_VALUE_ERRORS,\n",
      "  sum(CASE WHEN p.CODE7_ANY = TRUE AND p.PRIMARY_SAMPLE_ELIGIBLE = TRUE AND v.NPX_PRIMARY IS NOT NULL THEN 1 ELSE 0 END) AS CODE7_PRIMARY_VALUES_RETAINED\n",
      "FROM read_parquet(", values_sql, ") v\n",
      "INNER JOIN participants p USING (PATNO)"
    )
  )

  stopifnot(
    duplicates_after == 0,
    critical_checks$INELIGIBLE_PRIMARY_VALUE_ERRORS[[1]] == 0,
    critical_checks$CODE6_PRIMARY_VALUE_ERRORS[[1]] == 0,
    critical_checks$CODE7_PRIMARY_VALUES_RETAINED[[1]] > 0,
    value_counts$N_NONMISSING_NPX_RAW[[1]] >=
      value_counts$N_NONMISSING_NPX_QC_NOMAD[[1]],
    value_counts$N_NONMISSING_NPX_QC_NOMAD[[1]] >=
      value_counts$N_NONMISSING_NPX_PRIMARY[[1]]
  )

  outlier_by_group <- DBI::dbGetQuery(
    con,
    paste0(
      "SELECT coalesce(CAST(p.FINAL_GROUP AS VARCHAR), 'NA') AS FINAL_GROUP,\n",
      "       sum(CASE WHEN v.OUTLIER_5MAD THEN 1 ELSE 0 END) AS N_OUTLIER_5MAD\n",
      "FROM read_parquet(", values_sql, ") v\n",
      "INNER JOIN participants p USING (PATNO)\n",
      "GROUP BY p.FINAL_GROUP\n",
      "ORDER BY p.FINAL_GROUP"
    )
  )

  outlier_by_assay <- DBI::dbGetQuery(
    con,
    paste0(
      "SELECT OlinkID,\n",
      "       sum(CASE WHEN OUTLIER_5MAD THEN 1 ELSE 0 END) AS N_OUTLIER_5MAD\n",
      "FROM read_parquet(", values_sql, ")\n",
      "GROUP BY OlinkID"
    )
  )

  # ----------------------------------------------------------
  # 10. Participant and assay tables
  # ----------------------------------------------------------

  assay_metadata <- data.table::as.data.table(
    DBI::dbGetQuery(con, "SELECT * FROM assay_metadata ORDER BY OlinkID")
  )
  assay_thresholds <- data.table::as.data.table(
    DBI::dbGetQuery(con, "SELECT * FROM assay_thresholds ORDER BY OlinkID")
  )
  outlier_by_assay <- data.table::as.data.table(outlier_by_assay)

  assays <- merge(
    assay_metadata,
    assay_thresholds,
    by = "OlinkID",
    all.x = TRUE,
    sort = FALSE
  )
  assays <- merge(
    assays,
    outlier_by_assay,
    by = "OlinkID",
    all.x = TRUE,
    sort = FALSE
  )

  assays[is.na(N_VALUES_FOR_THRESHOLD), N_VALUES_FOR_THRESHOLD := 0]
  assays[is.na(MAD_RELIABLE), MAD_RELIABLE := FALSE]
  assays[is.na(MAD_STATUS), MAD_STATUS := "NO_ELIGIBLE_VALUES"]
  assays[is.na(N_OUTLIER_5MAD), N_OUTLIER_5MAD := 0]
  data.table::setorder(assays, OlinkID)

  if (anyDuplicated(assays$OlinkID)) {
    stop("Assay output is not unique by OlinkID.")
  }

  temp_participants <- file.path(work_root, basename(participants_file))
  temp_assays <- file.path(work_root, basename(assays_file))
  temp_audit <- file.path(work_root, basename(audit_file))

  data.table::fwrite(participants, temp_participants, na = "")
  data.table::fwrite(assays, temp_assays, na = "")

  # ----------------------------------------------------------
  # 11. Audit report
  # ----------------------------------------------------------

  group_counts <- participants[
    , .(
      N_TOTAL = .N,
      N_PRIMARY_ELIGIBLE = sum(PRIMARY_SAMPLE_ELIGIBLE == TRUE, na.rm = TRUE)
    ),
    by = FINAL_GROUP
  ][order(FINAL_GROUP)]

  code6_by_group <- participants[
    CODE6_ANY == TRUE,
    .(N_CODE6 = .N),
    by = FINAL_GROUP
  ][order(FINAL_GROUP)]

  code7_by_group <- participants[
    CODE7_ANY == TRUE,
    .(N_CODE7 = .N),
    by = FINAL_GROUP
  ][order(FINAL_GROUP)]

  mad_status_counts <- assays[, .(N_ASSAYS = .N), by = MAD_STATUS][order(MAD_STATUS)]

  md_table <- function(x) {
    x <- as.data.frame(x, stringsAsFactors = FALSE)
    x[] <- lapply(x, function(v) {
      v <- ifelse(is.na(v), "", as.character(v))
      gsub("\\|", "\\\\|", v)
    })
    header <- paste0("| ", paste(names(x), collapse = " | "), " |")
    divider <- paste0("| ", paste(rep("---", ncol(x)), collapse = " | "), " |")
    rows <- apply(x, 1L, function(r) paste0("| ", paste(r, collapse = " | "), " |"))
    c(header, divider, rows)
  }

  mapped_n <- nrow(participants)
  source_participant_n <- nrow(participant_qc)
  mapping_pct <- if (source_participant_n > 0L) {
    100 * mapped_n / source_participant_n
  } else {
    NA_real_
  }

  audit_lines <- c(
    "# Project 314 CSF Baseline Relational Analysis-Ready Build Audit",
    "",
    "## Design",
    "The analysis-ready data are stored as three normalized tables: participants, assays, and compact participant-assay values. Participant attributes are not repeated across millions of protein rows.",
    "",
    "## Inputs",
    paste0("- Source Parquet: `", input_parquet, "`"),
    paste0("- Stage 2 mapping: `", mapping_file, "`"),
    paste0("- Official Methods: `", methods_file, "`"),
    "",
    "## Locked source restriction",
    "`EVENT_ID == 'BL' & SampleType == 'SAMPLE' & AssayType == 'assay'`",
    "",
    "## Mapping",
    paste0("- Baseline source participants: ", source_participant_n),
    paste0("- Successfully mapped participants: ", mapped_n),
    paste0("- Mapping percentage: ", sprintf("%.2f", mapping_pct), "%"),
    paste0("- Unmatched participants: ", nrow(unmatched)),
    "",
    "### Participant counts by FINAL_GROUP",
    md_table(group_counts),
    "",
    "## Participant-level QC",
    paste0("- Code 6 participants: ", sum(participants$CODE6_ANY == TRUE, na.rm = TRUE)),
    paste0("- Code 7 participants: ", sum(participants$CODE7_ANY == TRUE, na.rm = TRUE)),
    paste0("- Literal SampleQC FAIL/FAILED participants: ", sum(participants$SAMPLEQC_FAIL_ANY == TRUE, na.rm = TRUE)),
    paste0("- SampleQC WARN/WARNING participants: ", sum(participants$SAMPLEQC_WARN_ANY == TRUE, na.rm = TRUE)),
    paste0("- Primary-sample-eligible participants: ", sum(participants$PRIMARY_SAMPLE_ELIGIBLE == TRUE, na.rm = TRUE)),
    "",
    "### Code 6 by FINAL_GROUP",
    md_table(code6_by_group),
    "",
    "### Code 7 by FINAL_GROUP",
    md_table(code7_by_group),
    "",
    "## Technical collapse",
    paste0("- Raw baseline assay rows: ", raw_counts$N_BASELINE_RAW_ROWS[[1]]),
    paste0("- Final PATNO x OlinkID rows: ", value_counts$N_PARTICIPANT_ASSAY_ROWS[[1]]),
    paste0("- Duplicate keys before collapse: ", value_counts$N_DUPLICATE_KEYS_BEFORE_COLLAPSE[[1]]),
    paste0("- Extra technical rows collapsed: ", value_counts$N_EXTRA_TECHNICAL_ROWS_COLLAPSED[[1]]),
    paste0("- Duplicate keys after collapse: ", duplicates_after),
    "",
    "## NPX definitions and counts",
    "- NPX_RAW: median of all non-missing raw technical NPX rows for each PATNO x OlinkID.",
    "- NPX_QC_NOMAD: median of technically valid rows only, before 5-MAD. Participant-level code 6/sample failure values remain here for audit but never enter threshold estimation or NPX_PRIMARY.",
    "- NPX_PRIMARY: NPX_QC_NOMAD after participant eligibility and individual protein-level 5-MAD removal.",
    paste0("- Non-missing NPX_RAW: ", value_counts$N_NONMISSING_NPX_RAW[[1]]),
    paste0("- Non-missing NPX_QC_NOMAD: ", value_counts$N_NONMISSING_NPX_QC_NOMAD[[1]]),
    paste0("- Non-missing NPX_PRIMARY: ", value_counts$N_NONMISSING_NPX_PRIMARY[[1]]),
    "",
    "## Global 5-MAD",
    "Thresholds were calculated per OlinkID across all technically valid, primary-sample-eligible baseline participants, irrespective of diagnostic group. Code 7 was retained.",
    paste0("- Individual protein values removed: ", value_counts$N_OUTLIER_5MAD[[1]]),
    "",
    "### 5-MAD removals by FINAL_GROUP",
    md_table(outlier_by_group),
    "",
    "### MAD threshold status",
    md_table(mad_status_counts),
    "",
    "Per-assay thresholds and removal counts are stored in `PROJECT314_CSF_BASELINE_ASSAYS.csv`.",
    "",
    "## Validation statements",
    "- PATNO is unique in the participant table.",
    "- OlinkID is unique in the assay table.",
    "- PATNO x OlinkID is unique in the values Parquet.",
    "- Code 6 and literal SampleQC failure participants are retained for audit but have no non-missing NPX_PRIMARY values.",
    "- Code 7 alone does not cause exclusion and eligible code 7 values remain in NPX_PRIMARY.",
    "- Code 2 and below-LOD quantitative NPX values were retained without imputation.",
    "- 5-MAD removed only the affected participant-protein value, not the participant.",
    "- No assay was removed using detectability.",
    "",
    "## Prodromal mapping",
    prodromal_note,
    "",
    "## Future analysis joins and filters",
    "Join `PROJECT314_CSF_BASELINE_VALUES.parquet` to `PROJECT314_CSF_BASELINE_PARTICIPANTS.csv` by PATNO and to `PROJECT314_CSF_BASELINE_ASSAYS.csv` by OlinkID.",
    "",
    "Primary analysis filter:",
    "`PRIMARY_SAMPLE_ELIGIBLE == TRUE & !is.na(NPX_PRIMARY)`",
    "",
    "Code 7 sensitivity filter:",
    "`PRIMARY_SAMPLE_ELIGIBLE == TRUE & CODE7_ANY == FALSE & !is.na(NPX_PRIMARY)`",
    "",
    "Detectability must be recalculated inside each future contrast: at least 80% non-missing NPX_PRIMARY in both groups and at least 50% above LOD in at least one group.",
    "",
    "## Resource safeguards",
    paste0("- Buckets: ", bucket_count),
    paste0("- DuckDB memory limit: ", duckdb_memory_limit),
    paste0("- DuckDB spill hard limit: ", duckdb_temp_limit),
    "- Raw work buckets were deleted immediately after their collapsed replacements were written.",
    "",
    "## Final status",
    "All required validation checks passed before final output names were published."
  )

  writeLines(audit_lines, temp_audit, useBytes = TRUE)

  # Confirm input files were not modified during the build.
  input_info_after <- file.info(c(input_parquet, mapping_file, methods_file))
  inputs_unchanged <-
    identical(input_info_before$size, input_info_after$size) &&
    identical(as.numeric(input_info_before$mtime), as.numeric(input_info_after$mtime))

  if (!inputs_unchanged) {
    stop("An input file changed during the build; final outputs were not published.")
  }

  # Close DuckDB before atomically publishing the four validated outputs.
  DBI::dbDisconnect(con, shutdown = TRUE)
  con <- NULL

  publish_from <- c(temp_participants, temp_assays, temp_values, temp_audit)
  publish_to <- c(participants_file, assays_file, values_file, audit_file)

  if (!all(file.exists(publish_from))) {
    stop("One or more validated temporary outputs are missing.")
  }

  rename_ok <- mapply(
    file.rename,
    from = publish_from,
    to = publish_to,
    USE.NAMES = FALSE
  )

  if (!all(rename_ok)) {
    stop("One or more validated outputs could not be moved to final paths.")
  }

  cat("Project 314 baseline relational analysis-ready build complete.\n")
  cat(normalizePath(participants_file, mustWork = FALSE), "\n")
  cat(normalizePath(assays_file, mustWork = FALSE), "\n")
  cat(normalizePath(values_file, mustWork = FALSE), "\n")
  cat(normalizePath(audit_file, mustWork = FALSE), "\n")
}

build_project314_relational_baseline()
