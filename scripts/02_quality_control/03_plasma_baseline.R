#!/usr/bin/env Rscript
# ============================================================
# PPMI Project 314 plasma: baseline analysis-ready build
# Locked mapping: CURATED_GENETIC_20260920
# This script builds normalized participants, assays, and values tables.
# It does not run any biological or statistical analysis.
# ============================================================

required_packages <- c("DBI", "duckdb", "data.table", "readxl")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages)) {
  stop("Install missing R package(s): ", paste(missing_packages, collapse = ", "))
}

suppressPackageStartupMessages({
  library(DBI)
  library(duckdb)
  library(data.table)
  library(readxl)
})

build_project314_plasma_baseline <- function() {

  # ---- Locked sources and outputs ---------------------------------------
  download_dir <- "work"
  source_parquet <- file.path(
    download_dir, "ppmi_proj314_plasma_screened_extended_npx_20260522-2.parquet"
  )
  mapping_file <- file.path(
    download_dir, "01_PROJECT314_BASELINE_GROUP_MAPPING_CURATED_GENETIC_20260920.csv"
  )
  curated_file <- file.path(
    download_dir, "PPMI_Curated_Data_Cut_Public_20260511.xlsx"
  )
  curated_sheet <- "20260511"
  plasma_qc_document <- file.path(
    download_dir, "PPMI_Project_314_Olink_Explore_HT_Plasma_QC_20260630-2.pdf"
  )
  methods_document <- file.path(
    download_dir, "PPMI_Project_314_Methods_20260710-2.pdf"
  )
  script_source <- "scripts/02_quality_control/03_plasma_baseline.R"

  output_dir <- file.path(
    download_dir, "PROJECT314_PLASMA_BASELINE_ANALYSIS_READY_20260922_v3"
  )
  participants_file <- file.path(output_dir, "PROJECT314_PLASMA_BASELINE_PARTICIPANTS.csv")
  assays_file <- file.path(output_dir, "PROJECT314_PLASMA_BASELINE_ASSAYS.csv")
  values_file <- file.path(output_dir, "PROJECT314_PLASMA_BASELINE_VALUES.parquet")
  audit_file <- file.path(output_dir, "PROJECT314_PLASMA_BASELINE_BUILD_AUDIT.md")
  unmatched_file <- file.path(output_dir, "PROJECT314_PLASMA_UNMAPPED_PATNO.csv")
  copied_script_file <- file.path(output_dir, "PROJECT314_BUILD_PLASMA_BASELINE_ANALYSIS_READY.R")

  # The two PDFs document Project 314 but are not read by this build.  They
  # must never block a reproducible build when they were not retained locally.
  required_inputs <- c(source_parquet, mapping_file, curated_file)
  if (!all(file.exists(required_inputs))) {
    stop("Missing required input(s):\n", paste(required_inputs[!file.exists(required_inputs)], collapse = "\n"))
  }
  if (!file.exists(script_source)) stop("Cannot locate this build script: ", script_source)
  if (dir.exists(output_dir)) stop("Output directory already exists; refusing to overwrite: ", output_dir)

  # A bucketed build is deliberately bounded for an 8-GB Mac.
  free_line <- tail(system2("df", c("-Pk", download_dir), stdout = TRUE), 1L)
  free_fields <- strsplit(trimws(free_line), "[[:space:]]+")[[1L]]
  free_gb <- suppressWarnings(as.numeric(free_fields[[4L]]) / 1024^2)
  if (is.finite(free_gb) && free_gb < 10) {
    stop(sprintf("Only %.1f GB free; free at least 10 GB before building plasma tables.", free_gb))
  }

  dir.create(output_dir, recursive = TRUE)
  run_tag <- paste0(Sys.getpid(), "_", format(Sys.time(), "%Y%m%d%H%M%S"))
  work_dir <- file.path(output_dir, paste0(".PLASMA_BUILD_WORK_", run_tag))
  raw_bucket_dir <- file.path(work_dir, "raw_buckets")
  collapsed_dir <- file.path(work_dir, "collapsed_buckets")
  duckdb_temp_dir <- file.path(work_dir, "duckdb_temp")
  dir.create(raw_bucket_dir, recursive = TRUE)
  dir.create(collapsed_dir, recursive = TRUE)
  dir.create(duckdb_temp_dir, recursive = TRUE)

  safe_remove_work <- function(path) {
    root <- paste0(normalizePath(work_dir, mustWork = FALSE), "/")
    target <- normalizePath(path, mustWork = FALSE)
    if (!startsWith(paste0(target, "/"), root)) stop("Refusing to delete outside plasma work directory.")
    unlink(path, recursive = TRUE, force = TRUE)
  }
  con <- NULL
  on.exit({
    if (!is.null(con)) try(dbDisconnect(con, shutdown = TRUE), silent = TRUE)
    if (dir.exists(work_dir)) safe_remove_work(work_dir)
  }, add = TRUE)

  input_info_before <- file.info(required_inputs)

  # ---- Helpers shared with the locked CSF build -------------------------
  normalize_patno <- function(x) {
    x <- trimws(as.character(x))
    x <- sub("\\.0+$", "", x)
    x[x == ""] <- NA_character_
    x
  }
  as_flag <- function(x) {
    z <- toupper(trimws(as.character(x)))
    ifelse(z %in% c("TRUE", "T", "1", "YES", "Y"), TRUE,
           ifelse(z %in% c("FALSE", "F", "0", "NO", "N"), FALSE, NA))
  }
  atomic_fwrite <- function(x, path) {
    temp <- paste0(path, ".tmp")
    on.exit(unlink(temp), add = TRUE)
    fwrite(x, temp, na = "")
    if (!file.rename(temp, path)) stop("Could not finalize: ", path)
  }
  md_table <- function(x) {
    x <- as.data.frame(x, stringsAsFactors = FALSE)
    if (!nrow(x)) return("No rows.")
    x[] <- lapply(x, function(v) gsub("\\|", "\\\\|", ifelse(is.na(v), "", as.character(v))))
    c(
      paste0("| ", paste(names(x), collapse = " | "), " |"),
      paste0("| ", paste(rep("---", ncol(x)), collapse = " | "), " |"),
      apply(x, 1L, function(r) paste0("| ", paste(r, collapse = " | "), " |"))
    )
  }

  # ---- Final curated-genetic mapping; no reconstruction is performed ----
  mapping <- fread(mapping_file, na.strings = c("", "NA", "N/A"), check.names = FALSE)
  if (!"PATNO" %in% names(mapping)) stop("Locked mapping lacks PATNO.")
  mapping[, PATNO := normalize_patno(PATNO)]
  if (anyNA(mapping$PATNO) || anyDuplicated(mapping$PATNO)) {
    stop("Locked curated-genetic mapping has missing or duplicated PATNO.")
  }

  # Preserve any old CSF QC fields without confusing them with newly derived
  # plasma QC fields.
  old_qc <- intersect(
    c("CODE6_ANY", "CODE7_ANY", "SAMPLEQC_FAIL_ANY", "SAMPLEQC_WARN_ANY",
      "PRIMARY_SAMPLE_ELIGIBLE", "BASELINE_SOURCE_PRESENT"), names(mapping)
  )
  if (length(old_qc)) setnames(mapping, old_qc, paste0("CSF_", old_qc))

  curated <- as.data.table(read_excel(
    curated_file, sheet = curated_sheet, range = cell_cols("A:W"), na = c("", "NA")
  ))
  needed_clinical <- c("PATNO", "EVENT_ID", "age", "age_at_visit", "SEX")
  if (!all(needed_clinical %in% names(curated))) {
    stop("Curated baseline source lacks: ", paste(setdiff(needed_clinical, names(curated)), collapse = ", "))
  }
  curated[, PATNO := normalize_patno(PATNO)]
  curated[, EVENT_ID := trimws(as.character(EVENT_ID))]
  clinical_bl <- curated[EVENT_ID == "BL", .(
    PATNO,
    CURATED_ANALYSIS_AGE = fcoalesce(as.numeric(age_at_visit), as.numeric(age)),
    CURATED_SEX = trimws(as.character(SEX))
  )]
  if (anyNA(clinical_bl$PATNO) || anyDuplicated(clinical_bl$PATNO)) {
    stop("Curated baseline data has missing or duplicated PATNO.")
  }
  # This is an independent plasma resource.  The locked CSF mapping is used
  # only as optional annotation; it must never determine who is retained.
  mapping_annotation <- copy(mapping)
  annotation_cols_to_drop <- intersect(c("ANALYSIS_AGE", "SEX"), names(mapping_annotation))
  if (length(annotation_cols_to_drop)) mapping_annotation[, (annotation_cols_to_drop) := NULL]

  # ---- Bounded DuckDB session and source schema -------------------------
  con <- dbConnect(duckdb(), dbdir = ":memory:")
  dbExecute(con, "SET threads=2")
  dbExecute(con, "SET memory_limit='1GB'")
  dbExecute(con, "SET max_temp_directory_size='4GB'")
  dbExecute(con, "SET preserve_insertion_order=false")
  dbExecute(con, paste0("SET temp_directory=", dbQuoteString(con, duckdb_temp_dir)))

  source_sql <- as.character(dbQuoteString(con, source_parquet))
  source_schema <- as.data.table(dbGetQuery(
    con, paste0("DESCRIBE SELECT * FROM read_parquet(", source_sql, ")")
  ))
  required_source <- c(
    "CONTROL_ID", "PATNO", "EVENT_ID", "SampleType", "AssayType", "OlinkID",
    "Assay", "UniProt", "Panel", "NPX", "LOD", "LAB_QC_FLAG", "SampleQC",
    "AssayQC", "AssayQCWarn", "Normalization", "SampleBlockQCWarn", "SampleBlockQCFail", "BlockQCFail",
    "PlateID", "WellID", "DataAnalysisRefID"
  )
  if (!all(required_source %in% source_schema$column_name)) {
    stop("Plasma source lacks required column(s): ", paste(setdiff(required_source, source_schema$column_name), collapse = ", "))
  }

  # The analysed release contained no rows needing this source-ID correction.
  # A restricted correction may be supplied locally if required for a different file.
  correction_from <- Sys.getenv("PROJECT314_PLASMA_ID_FROM", unset = "")
  correction_to <- Sys.getenv("PROJECT314_PLASMA_ID_TO", unset = "")
  if (nzchar(correction_from) != nzchar(correction_to)) stop("Supply both local ID correction values.")
  if (nzchar(correction_to) && !grepl("^[0-9]+$", correction_to)) stop("Invalid local target ID.")
  correction_sql <- if (nzchar(correction_from)) {
    paste0("CASE WHEN trim(CAST(PATNO AS VARCHAR)) = ",
           as.character(dbQuoteString(con, correction_from)), " THEN ",
           correction_to, " ELSE try_cast(PATNO AS BIGINT) END")
  } else "try_cast(PATNO AS BIGINT)"
  dbExecute(con, paste0(
    "CREATE TEMP VIEW plasma_baseline AS\n",
    "SELECT\n",
    "  CAST(", correction_sql, " AS VARCHAR) AS PATNO,\n",
    "  trim(CAST(PATNO AS VARCHAR)) AS PATNO_SOURCE,\n",
    "  CAST(CONTROL_ID AS VARCHAR) AS CONTROL_ID, CAST(PlateID AS VARCHAR) AS PlateID,\n",
    "  CAST(WellID AS VARCHAR) AS WellID, CAST(DataAnalysisRefID AS VARCHAR) AS DataAnalysisRefID,\n",
    "  CAST(OlinkID AS VARCHAR) AS OlinkID, CAST(Assay AS VARCHAR) AS Assay,\n",
    "  CAST(UniProt AS VARCHAR) AS UniProt, CAST(Panel AS VARCHAR) AS Panel,\n",
    "  CAST(NPX AS DOUBLE) AS NPX, CAST(LOD AS DOUBLE) AS LOD,\n",
    "  CAST(LAB_QC_FLAG AS VARCHAR) AS LAB_QC_FLAG, CAST(SampleQC AS VARCHAR) AS SampleQC,\n",
    "  CAST(AssayQC AS VARCHAR) AS AssayQC, CAST(Normalization AS VARCHAR) AS Normalization,\n",
    "  CAST(SampleBlockQCWarn AS DOUBLE) AS SampleBlockQCWarn,\n",
    "  CAST(SampleBlockQCFail AS DOUBLE) AS SampleBlockQCFail,\n",
    "  CAST(BlockQCFail AS DOUBLE) AS BlockQCFail,\n",
    "  strpos('|' || regexp_replace(coalesce(CAST(LAB_QC_FLAG AS VARCHAR), ''), '[[:space:]]+', '', 'g') || '|', '|2|') > 0 AS LAB_CODE2_ROW,\n",
    "  strpos('|' || regexp_replace(coalesce(CAST(LAB_QC_FLAG AS VARCHAR), ''), '[[:space:]]+', '', 'g') || '|', '|6|') > 0 AS LAB_CODE6_ROW,\n",
    "  strpos('|' || regexp_replace(coalesce(CAST(LAB_QC_FLAG AS VARCHAR), ''), '[[:space:]]+', '', 'g') || '|', '|7|') > 0 AS LAB_CODE7_ROW,\n",
    "  upper(trim(coalesce(CAST(SampleQC AS VARCHAR), ''))) IN ('FAIL', 'FAILED') AS SAMPLEQC_FAIL_ROW,\n",
    "  upper(trim(coalesce(CAST(SampleQC AS VARCHAR), ''))) IN ('WARN', 'WARNING') AS SAMPLEQC_WARN_ROW,\n",
    "  upper(trim(coalesce(CAST(AssayQC AS VARCHAR), ''))) IN ('FAIL', 'FAILED') AS ASSAYQC_FAIL_ROW,\n",
    "  upper(trim(coalesce(CAST(AssayQC AS VARCHAR), ''))) IN ('WARN', 'WARNING') OR coalesce(CAST(AssayQCWarn AS DOUBLE), 0) > 0 AS ASSAYQC_WARN_ROW,\n",
    "  upper(trim(coalesce(CAST(Normalization AS VARCHAR), ''))) = 'EXCLUDED' AS NORMALIZATION_EXCLUDED_ROW,\n",
    "  coalesce(CAST(SampleBlockQCWarn AS DOUBLE), 0) > 0 AS SAMPLEBLOCK_WARN_ROW,\n",
    "  coalesce(CAST(SampleBlockQCFail AS DOUBLE), 0) > 1 AS SAMPLEBLOCK_FAIL_ROW,\n",
    "  coalesce(CAST(BlockQCFail AS DOUBLE), 0) > 1 AS BLOCK_FAIL_ROW,\n",
    "  isfinite(CAST(NPX AS DOUBLE)) AS NPX_FINITE,\n",
    "  isfinite(CAST(LOD AS DOUBLE)) AS LOD_FINITE,\n",
    "  (isfinite(CAST(NPX AS DOUBLE))\n",
    "    AND NOT upper(trim(coalesce(CAST(AssayQC AS VARCHAR), ''))) IN ('FAIL', 'FAILED')\n",
    "    AND upper(trim(coalesce(CAST(Normalization AS VARCHAR), ''))) <> 'EXCLUDED'\n",
    "    AND coalesce(CAST(SampleBlockQCFail AS DOUBLE), 0) <= 1\n",
    "    AND coalesce(CAST(BlockQCFail AS DOUBLE), 0) <= 1) AS TECHNICAL_ROW_VALID\n",
    "FROM read_parquet(", source_sql, ")\n",
    "WHERE EVENT_ID = 'BL' AND SampleType = 'SAMPLE' AND AssayType = 'assay'\n",
    "  AND PATNO IS NOT NULL AND OlinkID IS NOT NULL"
  ))

  invalid_patno <- dbGetQuery(con, "SELECT count(*) AS N FROM plasma_baseline WHERE PATNO IS NULL")$N[[1]]
  if (invalid_patno > 0L) stop("Baseline plasma has PATNO values that cannot be normalized.")

  # Do not silently collapse potentially distinct biological samples. CONTROL_ID
  # is the only non-technical candidate identifier in this source schema.
  biological_conflicts <- as.data.table(dbGetQuery(con, paste0(
    "SELECT PATNO, OlinkID, count(*) AS N_ROWS, count(DISTINCT nullif(trim(CONTROL_ID), '')) AS N_CONTROL_IDS\n",
    "FROM plasma_baseline GROUP BY PATNO, OlinkID\n",
    "HAVING count(*) > 1 AND count(DISTINCT nullif(trim(CONTROL_ID), '')) > 1"
  )))
  if (nrow(biological_conflicts)) {
    diagnostic <- file.path(output_dir, "PROJECT314_PLASMA_POTENTIAL_BIOLOGICAL_DUPLICATES.csv")
    fwrite(biological_conflicts, diagnostic)
    stop("Potentially distinct biological samples were found; no collapse was performed. See: ", diagnostic)
  }

  # ---- Plasma-specific participant QC ------------------------------------
  dbExecute(con, paste0(
    "CREATE TEMP TABLE plasma_participant_qc AS\n",
    "SELECT PATNO,\n",
    "  bool_or(LAB_CODE6_ROW) AS CODE6_ANY,\n",
    "  bool_or(LAB_CODE7_ROW OR SAMPLEBLOCK_WARN_ROW) AS CODE7_ANY,\n",
    "  bool_or(LAB_CODE7_ROW) AS SAMPLE_CODE7_ANY,\n",
    "  bool_or(SAMPLEBLOCK_WARN_ROW) AS BLOCK_CODE7_ANY,\n",
    "  bool_or(SAMPLEQC_FAIL_ROW) AS SAMPLEQC_FAIL_ANY,\n",
    "  bool_or(SAMPLEQC_WARN_ROW) AS SAMPLEQC_WARN_ANY,\n",
    "  string_agg(DISTINCT nullif(trim(LAB_QC_FLAG), ''), ' | ') AS LAB_QC_FLAG_RAW_VALUES,\n",
    "  string_agg(DISTINCT nullif(trim(SampleQC), ''), ' | ') AS SAMPLEQC_RAW_VALUES,\n",
    "  count(*) AS N_BASELINE_RAW_ASSAY_ROWS, count(DISTINCT OlinkID) AS N_BASELINE_OLINKID\n",
    "FROM plasma_baseline GROUP BY PATNO"
  ))
  plasma_participants <- as.data.table(dbGetQuery(con, "SELECT * FROM plasma_participant_qc"))
  unmatched <- plasma_participants[!PATNO %in% mapping_annotation$PATNO, .(PATNO)]
  if (nrow(unmatched)) {
    # Retain every plasma participant.  This CSV merely records which ones
    # lack a pre-existing CSF locked-cohort annotation.
    fwrite(unmatched, unmatched_file)
  }

  participants <- merge(plasma_participants, mapping_annotation, by = "PATNO", all.x = TRUE, sort = FALSE)
  participants <- merge(participants, clinical_bl, by = "PATNO", all.x = TRUE, sort = FALSE)
  participants[, ANALYSIS_AGE := CURATED_ANALYSIS_AGE]
  participants[, SEX := CURATED_SEX]
  participants[, c("CURATED_ANALYSIS_AGE", "CURATED_SEX") := NULL]
  participants[, LOCKED_CSF_MAPPING_AVAILABLE := !is.na(FINAL_GROUP)]
  participants[is.na(FINAL_GROUP), FINAL_GROUP := "UNMAPPED_TO_CSF_LOCKED_COHORT"]
  participants[, PRIMARY_SAMPLE_ELIGIBLE := !(CODE6_ANY | SAMPLEQC_FAIL_ANY)]
  participants[, PLASMA_BASELINE_AVAILABLE := TRUE]
  setorder(participants, PATNO)
  if (anyDuplicated(participants$PATNO)) stop("Plasma participant table is not unique by PATNO.")

  dbWriteTable(con, "participants", as.data.frame(participants), overwrite = TRUE, temporary = TRUE)
  correction_count <- if (nzchar(correction_from)) dbGetQuery(con, paste0("SELECT count(*) AS N FROM plasma_baseline WHERE PATNO_SOURCE = ", as.character(dbQuoteString(con, correction_from))))$N[[1]] else 0L

  # ---- Bounded technical collapse ----------------------------------------
  bucket_count <- 64L
  raw_root_sql <- as.character(dbQuoteString(con, raw_bucket_dir))
  dbExecute(con, paste0(
    "COPY (SELECT PATNO, OlinkID, Assay, UniProt, Panel, NPX, LOD, CONTROL_ID, PlateID, WellID, DataAnalysisRefID,\n",
    " LAB_CODE2_ROW, LAB_CODE6_ROW, LAB_CODE7_ROW, SAMPLEBLOCK_WARN_ROW, ASSAYQC_FAIL_ROW, ASSAYQC_WARN_ROW,\n",
    " NORMALIZATION_EXCLUDED_ROW, SAMPLEBLOCK_FAIL_ROW, BLOCK_FAIL_ROW, TECHNICAL_ROW_VALID, NPX_FINITE, LOD_FINITE,\n",
    " CAST(hash(PATNO) % ", bucket_count, " AS INTEGER) AS BUCKET FROM plasma_baseline)\n",
    "TO ", raw_root_sql, " (FORMAT PARQUET, PARTITION_BY (BUCKET), COMPRESSION ZSTD, ROW_GROUP_SIZE 100000)"
  ))

  raw_glob <- as.character(dbQuoteString(con, file.path(raw_bucket_dir, "**", "*.parquet")))
  raw_counts <- dbGetQuery(con, paste0(
    "SELECT count(*) AS N_RAW_ROWS, count(DISTINCT PATNO) AS N_RAW_PARTICIPANTS,\n",
    " sum(CASE WHEN LAB_CODE2_ROW THEN 1 ELSE 0 END) AS N_CODE2_ROWS,\n",
    " sum(CASE WHEN LAB_CODE6_ROW THEN 1 ELSE 0 END) AS N_CODE6_ROWS,\n",
    " sum(CASE WHEN LAB_CODE7_ROW THEN 1 ELSE 0 END) AS N_LAB_CODE7_ROWS,\n",
    " sum(CASE WHEN SAMPLEBLOCK_WARN_ROW THEN 1 ELSE 0 END) AS N_BLOCK_CODE7_ROWS,\n",
    " sum(CASE WHEN NOT TECHNICAL_ROW_VALID THEN 1 ELSE 0 END) AS N_TECHNICALLY_INVALID_ROWS\n",
    "FROM read_parquet(", raw_glob, ", hive_partitioning=true)"
  ))

  metadata_check <- as.data.table(dbGetQuery(con, paste0(
    "SELECT OlinkID, count(DISTINCT nullif(trim(Assay), '')) AS N_ASSAY,\n",
    " count(DISTINCT nullif(trim(UniProt), '')) AS N_UNIPROT, count(DISTINCT nullif(trim(Panel), '')) AS N_PANEL\n",
    "FROM read_parquet(", raw_glob, ", hive_partitioning=true) GROUP BY OlinkID"
  )))
  if (nrow(metadata_check[N_ASSAY > 1 | N_UNIPROT > 1 | N_PANEL > 1])) {
    diagnostic <- file.path(output_dir, "PROJECT314_PLASMA_INCONSISTENT_ASSAY_METADATA.csv")
    fwrite(metadata_check[N_ASSAY > 1 | N_UNIPROT > 1 | N_PANEL > 1], diagnostic)
    stop("Inconsistent metadata for at least one OlinkID. See: ", diagnostic)
  }

  assay_metadata <- as.data.table(dbGetQuery(con, paste0(
    "SELECT OlinkID, any_value(Assay) AS Assay, any_value(UniProt) AS UniProt, any_value(Panel) AS Panel,\n",
    " count(*) AS N_RAW_TECHNICAL_ROWS, count(DISTINCT PATNO) AS N_PARTICIPANTS_RAW,\n",
    " sum(CASE WHEN LAB_CODE2_ROW THEN 1 ELSE 0 END) AS N_RAW_CODE2_ROWS,\n",
    " sum(CASE WHEN LAB_CODE7_ROW THEN 1 ELSE 0 END) AS N_RAW_CODE7_ROWS,\n",
    " sum(CASE WHEN SAMPLEBLOCK_WARN_ROW THEN 1 ELSE 0 END) AS N_RAW_BLOCK_CODE7_ROWS,\n",
    " sum(CASE WHEN NOT TECHNICAL_ROW_VALID THEN 1 ELSE 0 END) AS N_RAW_TECHNICALLY_INVALID_ROWS\n",
    "FROM read_parquet(", raw_glob, ", hive_partitioning=true) GROUP BY OlinkID"
  )))

  duplicates_after <- 0L
  for (bucket in 0:(bucket_count - 1L)) {
    bucket_path <- file.path(raw_bucket_dir, paste0("BUCKET=", bucket))
    if (!dir.exists(bucket_path)) next
    source_bucket <- as.character(dbQuoteString(con, file.path(bucket_path, "*.parquet")))
    collapsed_file <- file.path(collapsed_dir, sprintf("collapsed_%02d.parquet", bucket))
    collapsed_sql <- as.character(dbQuoteString(con, collapsed_file))
    dbExecute(con, paste0(
      "COPY (SELECT PATNO, OlinkID,\n",
      " median(CASE WHEN NPX_FINITE THEN NPX ELSE NULL END) AS NPX_RAW,\n",
      " median(CASE WHEN TECHNICAL_ROW_VALID THEN NPX ELSE NULL END) AS NPX_QC_NOMAD,\n",
      " median(CASE WHEN LOD_FINITE THEN LOD ELSE NULL END) AS LOD,\n",
      " count(*) AS TECHNICAL_ROWS_COLLAPSED,\n",
      " sum(CASE WHEN TECHNICAL_ROW_VALID THEN 1 ELSE 0 END) AS TECHNICALLY_VALID_ROWS,\n",
      " bool_or(LAB_CODE2_ROW) AS LAB_CODE2_ANY_ROW, bool_or(LAB_CODE7_ROW) AS LAB_CODE7_ANY_ROW,\n",
      " bool_or(SAMPLEBLOCK_WARN_ROW) AS BLOCK_CODE7_ANY_ROW,\n",
      " bool_or(NOT TECHNICAL_ROW_VALID) AS TECHNICAL_QC_INVALID_ANY\n",
      " FROM read_parquet(", source_bucket, ") GROUP BY PATNO, OlinkID)\n",
      "TO ", collapsed_sql, " (FORMAT PARQUET, COMPRESSION ZSTD, ROW_GROUP_SIZE 100000)"
    ))
    dups <- dbGetQuery(con, paste0(
      "SELECT count(*) AS N FROM (SELECT PATNO,OlinkID FROM read_parquet(", collapsed_sql,
      ") GROUP BY PATNO,OlinkID HAVING count(*) > 1)"
    ))$N[[1]]
    duplicates_after <- duplicates_after + dups
    safe_remove_work(bucket_path)
  }
  if (dir.exists(raw_bucket_dir)) safe_remove_work(raw_bucket_dir)
  collapsed_glob <- as.character(dbQuoteString(con, file.path(collapsed_dir, "*.parquet")))
  if (!length(Sys.glob(file.path(collapsed_dir, "*.parquet")))) stop("No collapsed plasma bucket files were written.")

  # ---- Plasma-specific 5-MAD thresholds ---------------------------------
  dbExecute(con, paste0(
    "CREATE TEMP TABLE assay_centers AS\n",
    "SELECT v.OlinkID, count(v.NPX_QC_NOMAD) AS N_VALUES_FOR_THRESHOLD, median(v.NPX_QC_NOMAD) AS ASSAY_MEDIAN_NPX\n",
    "FROM read_parquet(", collapsed_glob, ") v INNER JOIN participants p USING (PATNO)\n",
    "WHERE p.PRIMARY_SAMPLE_ELIGIBLE = TRUE AND v.NPX_QC_NOMAD IS NOT NULL GROUP BY v.OlinkID"
  ))
  dbExecute(con, paste0(
    "CREATE TEMP TABLE assay_thresholds AS\n",
    "SELECT c.OlinkID, c.N_VALUES_FOR_THRESHOLD, c.ASSAY_MEDIAN_NPX,\n",
    " 1.4826 * median(abs(v.NPX_QC_NOMAD - c.ASSAY_MEDIAN_NPX)) AS SCALED_MAD\n",
    "FROM assay_centers c INNER JOIN read_parquet(", collapsed_glob, ") v USING (OlinkID)\n",
    "INNER JOIN participants p USING (PATNO)\n",
    "WHERE p.PRIMARY_SAMPLE_ELIGIBLE = TRUE AND v.NPX_QC_NOMAD IS NOT NULL\n",
    "GROUP BY c.OlinkID, c.N_VALUES_FOR_THRESHOLD, c.ASSAY_MEDIAN_NPX"
  ))
  dbExecute(con, "ALTER TABLE assay_thresholds ADD COLUMN MAD_RELIABLE BOOLEAN")
  dbExecute(con, "ALTER TABLE assay_thresholds ADD COLUMN MAD_STATUS VARCHAR")
  dbExecute(con, "ALTER TABLE assay_thresholds ADD COLUMN LOWER_5MAD DOUBLE")
  dbExecute(con, "ALTER TABLE assay_thresholds ADD COLUMN UPPER_5MAD DOUBLE")
  dbExecute(con, paste0(
    "UPDATE assay_thresholds SET\n",
    " MAD_RELIABLE = N_VALUES_FOR_THRESHOLD >= 3 AND SCALED_MAD IS NOT NULL AND isfinite(SCALED_MAD) AND SCALED_MAD > 0,\n",
    " MAD_STATUS = CASE WHEN N_VALUES_FOR_THRESHOLD < 3 THEN 'N_LT_3'\n",
    "                   WHEN SCALED_MAD IS NULL OR NOT isfinite(SCALED_MAD) THEN 'MAD_NOT_ESTIMABLE'\n",
    "                   WHEN SCALED_MAD = 0 THEN 'MAD_ZERO' ELSE 'OK' END,\n",
    " LOWER_5MAD = CASE WHEN N_VALUES_FOR_THRESHOLD >= 3 AND SCALED_MAD > 0 THEN ASSAY_MEDIAN_NPX - 5 * SCALED_MAD END,\n",
    " UPPER_5MAD = CASE WHEN N_VALUES_FOR_THRESHOLD >= 3 AND SCALED_MAD > 0 THEN ASSAY_MEDIAN_NPX + 5 * SCALED_MAD END"
  ))

  # ---- Compact final values ----------------------------------------------
  temp_values <- file.path(work_dir, basename(values_file))
  temp_values_sql <- as.character(dbQuoteString(con, temp_values))
  dbExecute(con, paste0(
    "COPY (WITH j AS (SELECT v.*, p.PRIMARY_SAMPLE_ELIGIBLE, t.MAD_RELIABLE, t.LOWER_5MAD, t.UPPER_5MAD\n",
    "  FROM read_parquet(", collapsed_glob, ") v INNER JOIN participants p USING (PATNO)\n",
    "  LEFT JOIN assay_thresholds t USING (OlinkID)),\n",
    "f AS (SELECT *, CASE WHEN PRIMARY_SAMPLE_ELIGIBLE = FALSE OR NPX_QC_NOMAD IS NULL OR coalesce(MAD_RELIABLE,FALSE)=FALSE THEN FALSE\n",
    "                    ELSE NPX_QC_NOMAD < LOWER_5MAD OR NPX_QC_NOMAD > UPPER_5MAD END AS OUTLIER_5MAD FROM j)\n",
    "SELECT PATNO, OlinkID, NPX_RAW, NPX_QC_NOMAD,\n",
    " CASE WHEN PRIMARY_SAMPLE_ELIGIBLE = FALSE OR OUTLIER_5MAD THEN NULL ELSE NPX_QC_NOMAD END AS NPX_PRIMARY,\n",
    " LOD, CASE WHEN NPX_RAW IS NULL OR LOD IS NULL THEN NULL ELSE NPX_RAW > LOD END AS ABOVE_LOD_RAW,\n",
    " CASE WHEN PRIMARY_SAMPLE_ELIGIBLE = FALSE OR OUTLIER_5MAD OR NPX_QC_NOMAD IS NULL OR LOD IS NULL THEN NULL\n",
    "      ELSE NPX_QC_NOMAD > LOD END AS ABOVE_LOD_PRIMARY,\n",
    " OUTLIER_5MAD, LAB_CODE2_ANY_ROW, LAB_CODE7_ANY_ROW, BLOCK_CODE7_ANY_ROW,\n",
    " TECHNICAL_QC_INVALID_ANY, TECHNICAL_ROWS_COLLAPSED, TECHNICALLY_VALID_ROWS\n",
    "FROM f) TO ", temp_values_sql, " (FORMAT PARQUET, COMPRESSION ZSTD, ROW_GROUP_SIZE 100000)"
  ))

  # ---- Validation and compact outputs ------------------------------------
  values_sql <- as.character(dbQuoteString(con, temp_values))
  validation <- dbGetQuery(con, paste0(
    "SELECT count(*) AS N_VALUES, count(DISTINCT PATNO) AS N_VALUES_PARTICIPANTS,\n",
    " sum(CASE WHEN NPX_PRIMARY IS NOT NULL THEN 1 ELSE 0 END) AS N_PRIMARY_VALUES,\n",
    " sum(CASE WHEN OUTLIER_5MAD THEN 1 ELSE 0 END) AS N_OUTLIERS,\n",
    " sum(CASE WHEN TECHNICAL_ROWS_COLLAPSED > 1 THEN 1 ELSE 0 END) AS N_DUPLICATE_KEYS_BEFORE_COLLAPSE,\n",
    " sum(CASE WHEN TECHNICAL_ROWS_COLLAPSED > 1 THEN TECHNICAL_ROWS_COLLAPSED - 1 ELSE 0 END) AS N_EXTRA_TECH_ROWS,\n",
    " sum(CASE WHEN LAB_CODE2_ANY_ROW AND NPX_RAW IS NOT NULL THEN 1 ELSE 0 END) AS N_CODE2_RETAINED_RAW,\n",
    " sum(CASE WHEN p.CODE6_ANY AND v.NPX_PRIMARY IS NOT NULL THEN 1 ELSE 0 END) AS N_CODE6_PRIMARY_ERRORS,\n",
    " sum(CASE WHEN p.CODE7_ANY AND p.PRIMARY_SAMPLE_ELIGIBLE AND v.NPX_PRIMARY IS NOT NULL THEN 1 ELSE 0 END) AS N_CODE7_RETAINED_PRIMARY,\n",
    " sum(CASE WHEN v.NPX_PRIMARY IS NOT NULL AND t.MAD_RELIABLE AND (v.NPX_PRIMARY < t.LOWER_5MAD OR v.NPX_PRIMARY > t.UPPER_5MAD) THEN 1 ELSE 0 END) AS N_PRIMARY_OUTSIDE_LIMITS\n",
    "FROM read_parquet(", values_sql, ") v INNER JOIN participants p USING (PATNO) LEFT JOIN assay_thresholds t USING (OlinkID)"
  ))
  post_dups <- dbGetQuery(con, paste0(
    "SELECT count(*) AS N FROM (SELECT PATNO,OlinkID FROM read_parquet(", values_sql,
    ") GROUP BY PATNO,OlinkID HAVING count(*) > 1)"
  ))$N[[1]]
  stopifnot(
    duplicates_after == 0L, post_dups == 0L,
    validation$N_CODE6_PRIMARY_ERRORS[[1]] == 0L,
    validation$N_PRIMARY_OUTSIDE_LIMITS[[1]] == 0L
  )

  assays <- merge(
    assay_metadata,
    as.data.table(dbGetQuery(con, "SELECT * FROM assay_thresholds")),
    by = "OlinkID", all.x = TRUE, sort = FALSE
  )
  assays[is.na(N_VALUES_FOR_THRESHOLD), N_VALUES_FOR_THRESHOLD := 0L]
  assays[is.na(MAD_RELIABLE), MAD_RELIABLE := FALSE]
  assays[is.na(MAD_STATUS), MAD_STATUS := "NO_PRIMARY_VALUES"]
  assays <- merge(
    assays,
    as.data.table(dbGetQuery(con, paste0(
      "SELECT OlinkID, sum(CASE WHEN OUTLIER_5MAD THEN 1 ELSE 0 END) AS N_OUTLIER_5MAD\n",
      "FROM read_parquet(", values_sql, ") GROUP BY OlinkID"
    ))), by = "OlinkID", all.x = TRUE, sort = FALSE
  )
  assays[is.na(N_OUTLIER_5MAD), N_OUTLIER_5MAD := 0L]
  setorder(assays, OlinkID)
  if (anyDuplicated(assays$OlinkID)) stop("Assay output is not unique by OlinkID.")

  group_counts <- participants[, .(
    N_PLASMA_BASELINE = .N,
    N_PRIMARY_ELIGIBLE = sum(PRIMARY_SAMPLE_ELIGIBLE)
  ), by = FINAL_GROUP][order(FINAL_GROUP)]
  mad_counts <- assays[, .(N_ASSAYS = .N), by = MAD_STATUS][order(MAD_STATUS)]
  qc_counts <- participants[, .(
    CODE6_PARTICIPANTS = sum(CODE6_ANY), CODE7_PARTICIPANTS = sum(CODE7_ANY),
    SAMPLE_CODE7_PARTICIPANTS = sum(SAMPLE_CODE7_ANY), BLOCK_CODE7_PARTICIPANTS = sum(BLOCK_CODE7_ANY),
    SAMPLEQC_FAIL_PARTICIPANTS = sum(SAMPLEQC_FAIL_ANY), SAMPLEQC_WARN_PARTICIPANTS = sum(SAMPLEQC_WARN_ANY)
  )]

  audit_lines <- c(
    "# Project 314 plasma baseline analysis-ready build audit", "",
    "## Inputs", paste0("- Source Parquet: `", source_parquet, "`"),
    paste0("- Locked mapping: `", mapping_file, "`"),
    paste0("- Curated clinical source: `", basename(curated_file), "` / `", curated_sheet, "`"),
    paste0("- Plasma QC documentation: `", basename(plasma_qc_document), "`"),
    paste0("- Methods documentation: `", basename(methods_document), "`"), "",
    "## Raw source schema", md_table(source_schema[, .(column_name, column_type)]), "",
    "## Restriction", "`EVENT_ID == 'BL' & SampleType == 'SAMPLE' & AssayType == 'assay'`", "",
    "## Counts", paste0("- Raw baseline plasma rows: ", raw_counts$N_RAW_ROWS[[1]]),
    paste0("- Raw baseline plasma participants: ", raw_counts$N_RAW_PARTICIPANTS[[1]]),
    paste0("- Mapped baseline plasma participants: ", nrow(participants)),
    paste0("- Plasma participants without a locked-CSF annotation (retained): ", nrow(unmatched)),
    paste0("- Local source-ID correction applied to raw rows: ", correction_count),
    paste0("- Missing baseline age: ", sum(is.na(participants$ANALYSIS_AGE))),
    paste0("- Missing baseline sex: ", sum(is.na(participants$SEX) | participants$SEX == "")), "",
    "### Final group counts", md_table(group_counts), "",
    "## QC", paste0("- Code 2 rows: ", raw_counts$N_CODE2_ROWS[[1]]),
    paste0("- Code 2 values retained in NPX_RAW: ", validation$N_CODE2_RETAINED_RAW[[1]]),
    paste0("- Code 6 rows: ", raw_counts$N_CODE6_ROWS[[1]]),
    paste0("- LAB Code 7 rows: ", raw_counts$N_LAB_CODE7_ROWS[[1]]),
    paste0("- Sample-block warning rows: ", raw_counts$N_BLOCK_CODE7_ROWS[[1]]),
    paste0("- Vendor technical-invalid rows: ", raw_counts$N_TECHNICALLY_INVALID_ROWS[[1]]),
    md_table(qc_counts), "",
    "## Collapse and 5-MAD", paste0("- Assays: ", nrow(assays)),
    paste0("- Final PATNO x OlinkID rows: ", validation$N_VALUES[[1]]),
    paste0("- Duplicate keys before collapse: ", validation$N_DUPLICATE_KEYS_BEFORE_COLLAPSE[[1]]),
    paste0("- Extra technical rows collapsed: ", validation$N_EXTRA_TECH_ROWS[[1]]),
    paste0("- Duplicate keys after collapse: ", post_dups),
    paste0("- Computable 5-MAD thresholds: ", sum(assays$MAD_RELIABLE)),
    paste0("- 5-MAD outliers removed from NPX_PRIMARY: ", validation$N_OUTLIERS[[1]]),
    md_table(mad_counts), "",
    "## Validation", "- PASS: only baseline SAMPLE/assay records were used.",
    "- PASS: PATNO is unique in participants; OlinkID is unique in assays; PATNO x OlinkID is unique in values.",
    "- PASS: Code 6 and SampleQC FAIL participants have no NPX_PRIMARY values.",
    "- PASS: Code 7 is retained and explicitly flagged.",
    "- PASS: Code 2 and below-LOD quantitative NPX values are retained.",
    "- PASS: all non-missing NPX_PRIMARY values are within reliable assay-specific 5-MAD limits.",
    "- PASS: source Parquet was not modified.",
    "- Reproducible joins: values-to-participants by PATNO; values-to-assays by OlinkID.", "",
    "## Outputs", paste0("- `", basename(participants_file), "`"), paste0("- `", basename(assays_file), "`"),
    paste0("- `", basename(values_file), "`"), paste0("- `", basename(audit_file), "`"), "",
    "## Software", paste0("- ", R.version.string),
    paste0("- DBI ", as.character(packageVersion("DBI"))), paste0("- duckdb ", as.character(packageVersion("duckdb"))),
    paste0("- data.table ", as.character(packageVersion("data.table"))), paste0("- readxl ", as.character(packageVersion("readxl")))
  )

  temp_participants <- file.path(work_dir, basename(participants_file))
  temp_assays <- file.path(work_dir, basename(assays_file))
  temp_audit <- file.path(work_dir, basename(audit_file))
  atomic_fwrite(participants, temp_participants)
  atomic_fwrite(assays, temp_assays)
  writeLines(audit_lines, temp_audit, useBytes = TRUE)

  input_info_after <- file.info(required_inputs)
  unchanged <- identical(input_info_before$size, input_info_after$size) &&
    identical(as.numeric(input_info_before$mtime), as.numeric(input_info_after$mtime))
  if (!unchanged) stop("An input changed during the build; outputs were not published.")

  dbDisconnect(con, shutdown = TRUE)
  con <- NULL
  publish_ok <- file.rename(c(temp_participants, temp_assays, temp_values, temp_audit),
                            c(participants_file, assays_file, values_file, audit_file))
  if (!all(publish_ok)) stop("Could not publish one or more validated outputs.")
  if (!file.copy(script_source, copied_script_file, overwrite = FALSE)) {
    stop("Tables were built but this script could not be copied into output_dir.")
  }

  cat("Project 314 plasma baseline analysis-ready build complete.\n")
  cat(normalizePath(participants_file), "\n")
  cat(normalizePath(assays_file), "\n")
  cat(normalizePath(values_file), "\n")
  cat(normalizePath(audit_file), "\n")
}

build_project314_plasma_baseline()
