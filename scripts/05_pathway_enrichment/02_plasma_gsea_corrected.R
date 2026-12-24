#!/usr/bin/env Rscript
# ============================================================
# Project 314 plasma: corrected GSEA-only rerun
# Uses existing locked limma results; no proteomic model is refit.
# ============================================================

required_packages <- c("data.table", "fgsea", "msigdbr")

missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_packages) > 0L) {
  stop("Missing package(s): ", paste(missing_packages, collapse = ", "))
}

suppressPackageStartupMessages({
  library(data.table)
  library(fgsea)
  library(msigdbr)
})

# -----------------------------
# 1. Paths
# -----------------------------

downloads_dir <- "work"

primary_file <- file.path(
  downloads_dir,
  "PROJECT314_FINAL_PLASMA_LRRK2_PRIMARY_20260922",
  "PROJECT314_PLASMA_LRRK2_PRIMARY_ALL_RESULTS.csv"
)

remaining_dir <- file.path(
  downloads_dir,
  "PROJECT314_FINAL_PLASMA_LRRK2_SECTION_20260922"
)

new_results_file <- file.path(
  remaining_dir,
  "NEW_LIMMA_ALL_RESULTS.csv"
)

mapping_file <- file.path(
  remaining_dir,
  "GSEA_ASSAY_GENE_MAPPING.csv"
)

stopifnot(
  file.exists(primary_file),
  file.exists(new_results_file),
  file.exists(mapping_file)
)

base_output_dir <- file.path(
  downloads_dir,
  "PROJECT314_FINAL_PLASMA_GSEA_CORRECTED_20260922"
)

output_dir <- base_output_dir
version_number <- 2L

while (dir.exists(output_dir)) {
  output_dir <- paste0(base_output_dir, "_v", version_number)
  version_number <- version_number + 1L
}

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# -----------------------------
# 2. Read locked results
# -----------------------------

primary_results <- fread(primary_file)
new_results <- fread(new_results_file)
gene_mapping <- fread(mapping_file)

required_result_columns <- c(
  "contrast", "OlinkID", "Assay", "moderated_t"
)

if (!all(required_result_columns %in% names(primary_results))) {
  stop("Required columns are missing from the locked primary results.")
}

if (!all(required_result_columns %in% names(new_results))) {
  stop("Required columns are missing from NEW_LIMMA_ALL_RESULTS.csv.")
}

if (!all(c(
  "OlinkID", "ENTREZID", "GENE_SYMBOL", "mapping_status"
) %in% names(gene_mapping))) {
  stop("Required columns are missing from the saved GSEA mapping.")
}

target_contrasts <- c(
  "LRRK2_PD_vs_Sporadic_PD",
  "LRRK2_PD_vs_Healthy_Control",
  "LRRK2_Prodromal_vs_Healthy_Control",
  "LRRK2_Prodromal_vs_LRRK2_PD"
)

gsea_results <- rbindlist(
  list(
    primary_results[
      contrast %chin% c(
        "LRRK2_PD_vs_Sporadic_PD",
        "LRRK2_PD_vs_Healthy_Control"
      )
    ],
    new_results[
      contrast %chin% c(
        "LRRK2_Prodromal_vs_Healthy_Control",
        "LRRK2_Prodromal_vs_LRRK2_PD"
      )
    ]
  ),
  use.names = TRUE,
  fill = TRUE
)

found_contrasts <- sort(unique(gsea_results$contrast))
missing_contrasts <- setdiff(target_contrasts, found_contrasts)

if (length(missing_contrasts) > 0L) {
  stop(
    "Missing locked contrast(s): ",
    paste(missing_contrasts, collapse = ", ")
  )
}

# -----------------------------
# 3. Create complete gene ranks
# -----------------------------

make_rank <- function(contrast_results) {

  ranked_data <- merge(
    contrast_results,
    gene_mapping,
    by = "OlinkID",
    all.x = TRUE,
    sort = FALSE
  )

  ranked_data <- ranked_data[
    grepl("^mapped_", mapping_status) &
      !is.na(ENTREZID) &
      is.finite(moderated_t)
  ]

  if (nrow(ranked_data) == 0L) {
    stop("No mapped genes remained for one contrast.")
  }

  # If multiple Olink assays map to one gene, use the median moderated t.
  gene_rank <- ranked_data[
    ,
    .(
      GENE_SYMBOL = GENE_SYMBOL[[1L]],
      moderated_t = median(moderated_t, na.rm = TRUE),
      contributing_assays = uniqueN(OlinkID)
    ),
    by = ENTREZID
  ]

  if (
    anyNA(gene_rank$moderated_t) ||
    anyDuplicated(gene_rank$ENTREZID)
  ) {
    stop("Invalid or duplicated gene-level GSEA ranking.")
  }

  statistics <- gene_rank$moderated_t
  names(statistics) <- as.character(gene_rank$ENTREZID)
  statistics <- sort(statistics, decreasing = TRUE)

  gene_symbols <- setNames(
    gene_rank$GENE_SYMBOL,
    as.character(gene_rank$ENTREZID)
  )

  list(
    statistics = statistics,
    gene_symbols = gene_symbols,
    mapping = gene_rank
  )
}

# -----------------------------
# 4. Obtain Reactome and GO-BP
# -----------------------------

get_msigdb <- function(collection, subcollection) {

  msig_formals <- names(formals(msigdbr::msigdbr))

  if ("collection" %in% msig_formals) {
    x <- msigdbr::msigdbr(
      db_species = "HS",
      species = "Homo sapiens",
      collection = collection,
      subcollection = subcollection
    )
  } else {
    x <- msigdbr::msigdbr(
      species = "Homo sapiens",
      category = collection,
      subcategory = subcollection
    )
  }

  as.data.table(x)
}

reactome_data <- get_msigdb("C2", "CP:REACTOME")
gobp_data <- get_msigdb("C5", "GO:BP")

make_pathways <- function(msig_data) {

  gene_column <- if ("ncbi_gene" %in% names(msig_data)) {
    "ncbi_gene"
  } else if ("entrez_gene" %in% names(msig_data)) {
    "entrez_gene"
  } else {
    stop("No Entrez gene column was found in the msigdbr data.")
  }

  split(
    as.character(msig_data[[gene_column]]),
    msig_data$gs_name
  )
}

pathway_databases <- list(
  Reactome = make_pathways(reactome_data),
  GO_BP = make_pathways(gobp_data)
)

# -----------------------------
# 5. Corrected fgseaMultilevel
# -----------------------------

set.seed(1355489862L)

all_gsea_results <- list()
pathway_counts <- list()
rank_counts <- list()

for (contrast_name in target_contrasts) {

  contrast_data <- gsea_results[contrast == contrast_name]
  ranking <- make_rank(contrast_data)

  rank_counts[[contrast_name]] <- data.table(
    contrast = contrast_name,
    assays_tested = uniqueN(contrast_data$OlinkID),
    mapped_ranked_genes = length(ranking$statistics)
  )

  for (database_name in names(pathway_databases)) {

    set.seed(1355489862L)

    fg <- as.data.table(
      fgseaMultilevel(
        pathways = pathway_databases[[database_name]],
        stats = ranking$statistics,
        minSize = 10L,
        maxSize = 500L,
        eps = 0,
        nPermSimple = 10000L,
        nproc = 1L
      )
    )

    if (nrow(fg) == 0L) {
      stop(
        "No GSEA results for ",
        contrast_name,
        " / ",
        database_name
      )
    }

    # BH correction is separate within each contrast and database.
    fg[, BH_FDR := p.adjust(pval, method = "BH")]

    fg[, leading_edge_entrez := vapply(
      leadingEdge,
      function(x) paste(as.character(x), collapse = ";"),
      character(1)
    )]

    fg[, leading_edge_genes := vapply(
      leadingEdge,
      function(x) {
        symbols <- unname(
          ranking$gene_symbols[as.character(x)]
        )
        paste(
          unique(symbols[!is.na(symbols) & nzchar(symbols)]),
          collapse = ";"
        )
      },
      character(1)
    )]

    fg[, leadingEdge := NULL]

    setnames(
      fg,
      old = c("pathway", "ES", "pval", "size"),
      new = c(
        "pathway_name",
        "enrichment_score",
        "nominal_P",
        "pathway_size"
      )
    )

    fg[, `:=`(
      contrast = contrast_name,
      database = database_name,
      direction = fifelse(
        NES > 0,
        "Positive_in_first_named_group",
        "Negative_in_first_named_group"
      )
    )]

    fg[, ABS_NES_ORDER := abs(NES)]

    setorder(
      fg,
      BH_FDR,
      nominal_P,
      -ABS_NES_ORDER,
      pathway_name,
      na.last = TRUE
    )

    fg[, ABS_NES_ORDER := NULL]

    key <- paste(contrast_name, database_name, sep = "__")
    all_gsea_results[[key]] <- fg

    pathway_counts[[key]] <- data.table(
      contrast = contrast_name,
      database = database_name,
      pathways_tested = nrow(fg),
      pathways_with_valid_P = sum(!is.na(fg$nominal_P)),
      pathways_with_NA_P = sum(is.na(fg$nominal_P)),
      positive_FDR_lt_0_05 = sum(
        fg$BH_FDR < 0.05 & fg$NES > 0,
        na.rm = TRUE
      ),
      negative_FDR_lt_0_05 = sum(
        fg$BH_FDR < 0.05 & fg$NES < 0,
        na.rm = TRUE
      ),
      total_FDR_lt_0_05 = sum(
        fg$BH_FDR < 0.05,
        na.rm = TRUE
      )
    )
  }
}

gsea_all <- rbindlist(
  all_gsea_results,
  use.names = TRUE,
  fill = TRUE
)

gsea_counts <- rbindlist(
  pathway_counts,
  use.names = TRUE,
  fill = TRUE
)

ranking_counts <- rbindlist(
  rank_counts,
  use.names = TRUE,
  fill = TRUE
)

gsea_significant <- gsea_all[
  !is.na(BH_FDR) & BH_FDR < 0.05
]

# -----------------------------
# 6. Save corrected GSEA outputs
# -----------------------------

fwrite(
  gsea_all,
  file.path(output_dir, "GSEA_ALL_RESULTS_CORRECTED.csv"),
  na = ""
)

fwrite(
  gsea_significant,
  file.path(output_dir, "GSEA_FDR_SIGNIFICANT_CORRECTED.csv"),
  na = ""
)

fwrite(
  gsea_counts,
  file.path(output_dir, "GSEA_PATHWAY_COUNTS_CORRECTED.csv"),
  na = ""
)

fwrite(
  ranking_counts,
  file.path(output_dir, "GSEA_RANKING_COUNTS_CORRECTED.csv"),
  na = ""
)

# -----------------------------
# 7. Concise summary
# -----------------------------

summary_lines <- c(
  "# Project 314 Plasma Corrected GSEA",
  "",
  paste0("- Run date: ", Sys.Date()),
  "- Existing locked limma results were used; no protein model was refitted.",
  "- Rankings used the complete moderated t statistics for tested assays.",
  "- Databases: Reactome and GO Biological Process.",
  "- BH correction was applied separately within each contrast and database.",
  "- fgseaMultilevel used nPermSimple = 10000.",
  "",
  "## Ranking counts",
  "",
  paste(capture.output(print(ranking_counts)), collapse = "\n"),
  "",
  "## Pathway counts",
  "",
  paste(capture.output(print(gsea_counts)), collapse = "\n")
)

writeLines(
  summary_lines,
  file.path(output_dir, "PROJECT314_PLASMA_GSEA_CORRECTED_SUMMARY.md")
)

cat("Project 314 corrected plasma GSEA complete.\n")
cat(normalizePath(output_dir), "\n")
