#!/usr/bin/env Rscript
# ============================================================
# PPMI Project 314 CSF
# Final preranked GSEA from five curated/genetic limma contrasts
# This script does not recalculate differential protein models.
# ============================================================

required_packages <- c(
  "data.table", "fgsea", "msigdbr", "AnnotationDbi",
  "org.Hs.eg.db", "digest", "BiocParallel"
)

missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1L), quietly = TRUE)
]

if (length(missing_packages) > 0L) {
  stop(
    "Missing required R package(s): ",
    paste(missing_packages, collapse = ", "),
    "\nInstall CRAN packages with install.packages() and Bioconductor ",
    "packages with:\n",
    "BiocManager::install(c('fgsea','AnnotationDbi','org.Hs.eg.db'))"
  )
}

suppressPackageStartupMessages({
  library(data.table)
  library(fgsea)
  library(msigdbr)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
})

# ----------------------------
# Locked paths and settings
# ----------------------------

input_dir <- "work"
run_tag <- "CURATED_GENETIC_20260920"

results_file <- file.path(
  input_dir,
  "PROJECT314_FINAL_5_CSF_CONTRASTS_CURATED_GENETIC_20260920_ALL_RESULTS.csv"
)
assays_file <- file.path(
  input_dir,
  "PROJECT314_CSF_BASELINE_ASSAYS.csv"
)
participants_file <- file.path(
  input_dir,
  "PROJECT314_CSF_BASELINE_PARTICIPANTS.csv"
)

output_dir <- file.path(
  input_dir,
  "PROJECT314_FINAL_CSF_GSEA_CURATED_GENETIC_20260920"
)

audit_file <- file.path(
  output_dir, "PROJECT314_FINAL_CSF_GSEA_AUDIT.md"
)
summary_file <- file.path(
  output_dir, "PROJECT314_FINAL_CSF_GSEA_SUMMARY.md"
)

requested_seed <- 31420260920
seed_used <- 1355489862L
min_size <- 10L
max_size <- 500L

expected <- data.table(
  contrast = c(
    "LRRK2_PD_vs_Sporadic_PD",
    "LRRK2_PD_vs_Healthy_Control",
    "G2019S_PD_vs_Sporadic_PD",
    "LRRK2_Prodromal_vs_Healthy_Control",
    "LRRK2_Prodromal_vs_LRRK2_PD"
  ),
  group_1 = c(
    "LRRK2_PD", "LRRK2_PD", "G2019S_PD",
    "LRRK2_Prodromal", "LRRK2_Prodromal"
  ),
  group_0 = c(
    "Sporadic_PD", "Healthy_Control", "Sporadic_PD",
    "Healthy_Control", "LRRK2_PD"
  ),
  N_group_1 = c(93L, 93L, 84L, 121L, 121L),
  N_group_0 = c(458L, 117L, 458L, 117L, 93L),
  expected_assays = c(926L, 927L, 923L, 910L, 929L)
)

focus_input_files <- c(results_file, assays_file, participants_file)
if (!all(file.exists(focus_input_files))) {
  stop(
    "Missing input file(s):\n",
    paste(focus_input_files[!file.exists(focus_input_files)], collapse = "\n")
  )
}

if (dir.exists(output_dir) && length(list.files(output_dir, all.files = TRUE,
                                                no.. = TRUE)) > 0L) {
  stop("Output directory already exists and is not empty: ", output_dir)
}
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

atomic_fwrite <- function(x, path) {
  temp <- paste0(path, ".tmp")
  on.exit(unlink(temp), add = TRUE)
  fwrite(x, temp, na = "")
  if (!file.rename(temp, path)) stop("Cannot finalize: ", path)
}

atomic_write_lines <- function(x, path) {
  temp <- paste0(path, ".tmp")
  on.exit(unlink(temp), add = TRUE)
  writeLines(x, temp, useBytes = TRUE)
  if (!file.rename(temp, path)) stop("Cannot finalize: ", path)
}

safe_name <- function(x) {
  gsub("[^A-Za-z0-9_]+", "_", x)
}

fmt <- function(x, digits = 4L) {
  ifelse(is.na(x), "NA", formatC(x, format = "g", digits = digits))
}

# ----------------------------
# Validate final limma results
# ----------------------------

results <- fread(results_file, na.strings = c("", "NA"))
assays <- fread(assays_file, na.strings = c("", "NA"))
participants <- fread(participants_file, na.strings = c("", "NA"))

required_result_columns <- c(
  "contrast", "group_1", "group_0", "N_group_1", "N_group_0",
  "OlinkID", "Assay", "UniProt", "log2FC", "moderated_t",
  "raw_P", "BH_FDR"
)
missing_result_columns <- setdiff(required_result_columns, names(results))
if (length(missing_result_columns) > 0L) {
  stop(
    "Missing final-result column(s): ",
    paste(missing_result_columns, collapse = ", ")
  )
}

if (!all(c("OlinkID", "Assay", "UniProt") %in% names(assays))) {
  stop("Final assay metadata must contain OlinkID, Assay, and UniProt.")
}
if (!"CONSENSUS_VAR_GENE" %in% names(participants)) {
  stop("The active participant mapping is not the curated/genetic version.")
}

results[, OlinkID := trimws(as.character(OlinkID))]
results[, Assay := trimws(as.character(Assay))]
results[, UniProt := trimws(as.character(UniProt))]
assays[, OlinkID := trimws(as.character(OlinkID))]

if (anyDuplicated(assays$OlinkID)) {
  stop("OlinkID is duplicated in final assay metadata.")
}

assay_metadata <- unique(assays[, .(
  OlinkID,
  Assay_metadata = trimws(as.character(Assay)),
  UniProt_metadata = trimws(as.character(UniProt))
)])

results <- merge(
  results,
  assay_metadata,
  by = "OlinkID",
  all.x = TRUE,
  sort = FALSE
)
results[is.na(Assay) | Assay == "", Assay := Assay_metadata]
results[is.na(UniProt) | UniProt == "", UniProt := UniProt_metadata]
results[, c("Assay_metadata", "UniProt_metadata") := NULL]

observed <- results[, .(
  assay_count = .N,
  unique_olinkid = uniqueN(OlinkID),
  group_1_observed = unique(group_1),
  group_0_observed = unique(group_0),
  N_group_1_observed = unique(N_group_1),
  N_group_0_observed = unique(N_group_0)
), by = contrast]

validation <- merge(expected, observed, by = "contrast", all.x = TRUE)

if (anyNA(validation$assay_count) ||
    any(validation$assay_count != validation$expected_assays) ||
    any(validation$unique_olinkid != validation$expected_assays) ||
    any(validation$group_1 != validation$group_1_observed) ||
    any(validation$group_0 != validation$group_0_observed) ||
    any(validation$N_group_1 != validation$N_group_1_observed) ||
    any(validation$N_group_0 != validation$N_group_0_observed)) {
  stop("Final contrast validation failed. Inspect the validation table.")
}

if (anyNA(results$moderated_t) || anyNA(results$log2FC) ||
    anyNA(results$raw_P) || anyNA(results$BH_FDR)) {
  stop("Missing ranking or protein-level statistics exist.")
}

nonzero <- results$moderated_t != 0 | results$log2FC != 0
if (any(sign(results$moderated_t[nonzero]) !=
        sign(results$log2FC[nonzero]))) {
  stop("The sign of moderated t does not agree with log2FC.")
}

if (anyDuplicated(results, by = c("contrast", "OlinkID"))) {
  stop("OlinkID is duplicated within at least one contrast.")
}

# ----------------------------
# Map Olink assays to Entrez genes
# ----------------------------

used_assays <- unique(results[, .(OlinkID, Assay, UniProt)])

split_uniprot <- function(x) {
  if (is.na(x) || trimws(x) == "") return(character())
  y <- unlist(strsplit(x, "[;,[:space:]]+"))
  y <- trimws(y)
  y <- sub("-\\d+$", "", y)
  unique(y[y != ""])
}

all_uniprot <- unique(unlist(lapply(used_assays$UniProt, split_uniprot)))

uniprot_map <- if (length(all_uniprot) > 0L) {
  suppressMessages(as.data.table(AnnotationDbi::select(
    org.Hs.eg.db::org.Hs.eg.db,
    keys = all_uniprot,
    keytype = "UNIPROT",
    columns = c("ENTREZID", "SYMBOL")
  )))
} else {
  data.table(UNIPROT = character(), ENTREZID = character(), SYMBOL = character())
}

uniprot_map <- unique(uniprot_map[
  !is.na(ENTREZID) & !is.na(SYMBOL),
  .(
    UNIPROT = as.character(UNIPROT),
    ENTREZID = as.character(ENTREZID),
    SYMBOL = toupper(as.character(SYMBOL))
  )
])

assay_symbols <- unique(toupper(trimws(as.character(used_assays$Assay))))
assay_symbols <- assay_symbols[!is.na(assay_symbols) & nzchar(assay_symbols)]
symbol_map <- suppressMessages(as.data.table(AnnotationDbi::select(
  org.Hs.eg.db::org.Hs.eg.db,
  keys = assay_symbols,
  keytype = "SYMBOL",
  columns = c("ENTREZID", "SYMBOL")
)))
symbol_map <- unique(symbol_map[
  !is.na(ENTREZID) & !is.na(SYMBOL),
  .(
    QUERY_SYMBOL = toupper(as.character(SYMBOL)),
    ENTREZID = as.character(ENTREZID),
    SYMBOL = toupper(as.character(SYMBOL))
  )
])

map_one_assay <- function(olinkid, assay, uniprot) {
  assay_key <- toupper(trimws(assay))
  tokens <- split_uniprot(uniprot)
  candidates <- unique(uniprot_map[UNIPROT %in% tokens, .(ENTREZID, SYMBOL)])

  if (nrow(candidates) == 1L) {
    return(data.table(
      OlinkID = olinkid,
      ENTREZID = candidates$ENTREZID,
      GENE_SYMBOL = candidates$SYMBOL,
      mapping_status = "mapped_uniprot",
      mapping_candidate_count = 1L
    ))
  }

  if (nrow(candidates) > 1L) {
    matched <- candidates[SYMBOL == assay_key]
    if (nrow(matched) == 1L) {
      return(data.table(
        OlinkID = olinkid,
        ENTREZID = matched$ENTREZID,
        GENE_SYMBOL = matched$SYMBOL,
        mapping_status = "mapped_uniprot_assay_resolved",
        mapping_candidate_count = nrow(candidates)
      ))
    }
    return(data.table(
      OlinkID = olinkid,
      ENTREZID = NA_character_,
      GENE_SYMBOL = NA_character_,
      mapping_status = "ambiguous_uniprot",
      mapping_candidate_count = nrow(candidates)
    ))
  }

  fallback <- unique(symbol_map[
    QUERY_SYMBOL == assay_key,
    .(ENTREZID, SYMBOL)
  ])

  if (nrow(fallback) == 1L) {
    return(data.table(
      OlinkID = olinkid,
      ENTREZID = fallback$ENTREZID,
      GENE_SYMBOL = fallback$SYMBOL,
      mapping_status = "mapped_assay_symbol",
      mapping_candidate_count = 1L
    ))
  }

  data.table(
    OlinkID = olinkid,
    ENTREZID = NA_character_,
    GENE_SYMBOL = NA_character_,
    mapping_status = ifelse(
      nrow(fallback) > 1L,
      "ambiguous_assay_symbol",
      "unmapped"
    ),
    mapping_candidate_count = nrow(fallback)
  )
}

mapping_details <- rbindlist(lapply(seq_len(nrow(used_assays)), function(i) {
  map_one_assay(
    used_assays$OlinkID[[i]],
    used_assays$Assay[[i]],
    used_assays$UniProt[[i]]
  )
}))

mapping_details <- merge(
  used_assays,
  mapping_details,
  by = "OlinkID",
  all.x = TRUE,
  sort = FALSE
)

atomic_fwrite(
  mapping_details,
  file.path(output_dir, "PROJECT314_FINAL_CSF_GSEA_ASSAY_MAPPING_DETAILS.csv")
)

# ----------------------------
# Resolve duplicated genes without selecting by effect size
# ----------------------------

collapse_gene <- function(g) {
  median_or_na <- function(x) {
    x <- x[is.finite(x)]
    if (length(x) == 0L) NA_real_ else median(x)
  }

  n_assays <- nrow(g)

  if (n_assays == 1L) {
    z <- g[1L]
    return(z[, .(
      gene_symbol = GENE_SYMBOL,
      entrez_id = ENTREZID,
      OlinkID,
      Assay,
      moderated_t,
      log2FC,
      raw_P,
      protein_BH_FDR = BH_FDR,
      completeness_quality,
      detectability_quality,
      mapping_status,
      contributing_assays = 1L,
      duplicate_resolution = "unique_gene"
    )])
  }

  candidates <- g

  data.table(
    gene_symbol = candidates$GENE_SYMBOL[[1L]],
    entrez_id = candidates$ENTREZID[[1L]],
    OlinkID = paste(sort(unique(candidates$OlinkID)), collapse = ";"),
    Assay = paste(sort(unique(candidates$Assay)), collapse = ";"),
    moderated_t = median_or_na(candidates$moderated_t),
    log2FC = median_or_na(candidates$log2FC),
    raw_P = median_or_na(candidates$raw_P),
    protein_BH_FDR = median_or_na(candidates$BH_FDR),
    completeness_quality = median_or_na(candidates$completeness_quality),
    detectability_quality = median_or_na(candidates$detectability_quality),
    mapping_status = paste(
      sort(unique(candidates$mapping_status)), collapse = ";"
    ),
    contributing_assays = n_assays,
    duplicate_resolution = "median_moderated_t"
  )
}

ranked_lists <- list()
mapping_audit <- list()

for (contrast_name in expected$contrast) {
  z <- copy(results[contrast == contrast_name])
  spec <- expected[contrast == contrast_name]

  nonmissing_columns <- paste0(
    "percent_nonmissing_", c(spec$group_1, spec$group_0)
  )
  detectability_columns <- paste0(
    "percent_above_LOD_", c(spec$group_1, spec$group_0)
  )

  if (!all(c(nonmissing_columns, detectability_columns) %in% names(z))) {
    stop("Missing quality columns for duplicate resolution: ", contrast_name)
  }

  z[, completeness_quality := pmin(
    get(nonmissing_columns[[1L]]),
    get(nonmissing_columns[[2L]]),
    na.rm = FALSE
  )]
  z[, detectability_quality := pmax(
    get(detectability_columns[[1L]]),
    get(detectability_columns[[2L]]),
    na.rm = FALSE
  )]

  z <- merge(z, mapping_details[, .(
    OlinkID, ENTREZID, GENE_SYMBOL,
    mapping_status, mapping_candidate_count
  )], by = "OlinkID", all.x = TRUE, sort = FALSE)

  mapped <- z[grepl("^mapped_", mapping_status) & !is.na(ENTREZID) & is.finite(moderated_t)]
  duplicated_genes <- mapped[, .N, by = ENTREZID][N > 1L]

  ranked <- rbindlist(lapply(
    split(mapped, mapped$ENTREZID),
    collapse_gene
  ), use.names = TRUE, fill = TRUE)

  ranked[, contrast := contrast_name]
  ranked[, rank := frank(-moderated_t, ties.method = "first")]
  setorder(ranked, -moderated_t, gene_symbol)
  setcolorder(ranked, c(
    "contrast", "rank", "gene_symbol", "entrez_id",
    "OlinkID", "Assay", "moderated_t", "log2FC", "raw_P",
    "protein_BH_FDR", "completeness_quality", "detectability_quality",
    "mapping_status", "contributing_assays", "duplicate_resolution"
  ))

  if (anyNA(ranked$moderated_t) || anyDuplicated(ranked$entrez_id)) {
    stop("Invalid final ranked gene list: ", contrast_name)
  }

  ranked_lists[[contrast_name]] <- ranked

  mapping_audit[[contrast_name]] <- data.table(
    contrast = contrast_name,
    initial_eligible_assay_count = nrow(z),
    mapped_assay_count = nrow(mapped),
    successfully_mapped_gene_count = uniqueN(mapped$ENTREZID),
    unmapped_assay_count = z[mapping_status == "unmapped", .N],
    ambiguous_mapping_count = z[grepl("^ambiguous_", mapping_status), .N],
    duplicate_gene_count = nrow(duplicated_genes),
    redundant_mapped_assay_count = sum(pmax(duplicated_genes$N - 1L, 0L)),
    final_ranked_gene_count = nrow(ranked),
    duplicate_resolution_method = "median moderated t across mapped assays"
  )

  atomic_fwrite(
    ranked,
    file.path(
      output_dir,
      paste0("RANKED_GENES_", safe_name(contrast_name), ".csv")
    )
  )
}

mapping_audit_table <- rbindlist(mapping_audit)
atomic_fwrite(
  mapping_audit_table,
  file.path(output_dir, "PROJECT314_FINAL_CSF_GSEA_MAPPING_AUDIT.csv")
)

# ----------------------------
# MSigDB gene sets
# ----------------------------

collections <- msigdbr::msigdbr_collections()
required_collections <- data.table(
  gs_collection = c("C2", "C5"),
  gs_subcollection = c("CP:REACTOME", "GO:BP")
)

for (i in seq_len(nrow(required_collections))) {
  present <- collections$gs_collection == required_collections$gs_collection[[i]] &
    collections$gs_subcollection == required_collections$gs_subcollection[[i]]
  if (!any(present)) {
    stop(
      "Required MSigDB collection is absent: ",
      required_collections$gs_collection[[i]], "/",
      required_collections$gs_subcollection[[i]]
    )
  }
}

reactome_db <- as.data.table(msigdbr::msigdbr(
  db_species = "HS",
  species = "Homo sapiens",
  collection = "C2",
  subcollection = "CP:REACTOME"
))
gobp_db <- as.data.table(msigdbr::msigdbr(
  db_species = "HS",
  species = "Homo sapiens",
  collection = "C5",
  subcollection = "GO:BP"
))

msigdb_versions <- unique(c(
  as.character(reactome_db$db_version),
  as.character(gobp_db$db_version)
))

stopifnot(identical(msigdb_versions, "2026.1.Hs"))

make_pathways <- function(db) {
  gene_column <- if ("ncbi_gene" %in% names(db)) "ncbi_gene" else "entrez_gene"
  split(as.character(db[[gene_column]]), db$gs_name)
}

pathway_databases <- list(
  Reactome = make_pathways(reactome_db),
  GO_BP = make_pathways(gobp_db)
)

# ----------------------------
# Preranked fgseaMultilevel
# ----------------------------

gsea_results <- list()
pathway_counts <- list()

for (contrast_name in expected$contrast) {
  ranked <- ranked_lists[[contrast_name]]
  spec <- expected[contrast == contrast_name]

  stats <- ranked$moderated_t
  names(stats) <- ranked$entrez_id
  stats <- sort(stats, decreasing = TRUE)

  if (anyNA(stats) || anyDuplicated(names(stats))) {
    stop("Invalid fgsea ranking vector: ", contrast_name)
  }

  symbol_lookup <- setNames(ranked$gene_symbol, ranked$entrez_id)

  for (database_name in names(pathway_databases)) {
    set.seed(seed_used)

    fg <- as.data.table(fgsea::fgseaMultilevel(
      pathways = pathway_databases[[database_name]],
      stats = stats,
      minSize = min_size,
      maxSize = max_size,
      eps = 0,
      nPermSimple = 10000L,
      nproc = 1L,
      BPPARAM = BiocParallel::SerialParam()
    ))

    if (nrow(fg) == 0L) {
      stop("No pathways were tested: ", contrast_name, " / ", database_name)
    }

    fg[, BH_FDR := p.adjust(pval, method = "BH")]
    fg[, leading_edge_entrez := vapply(
      leadingEdge,
      function(x) paste(as.character(x), collapse = ";"),
      character(1L)
    )]
    fg[, leading_edge_genes := vapply(
      leadingEdge,
      function(x) {
        genes <- unname(symbol_lookup[as.character(x)])
        genes <- genes[!is.na(genes) & nzchar(genes)]
        paste(unique(genes), collapse = ";")
      },
      character(1L)
    )]
    fg[, leadingEdge := NULL]
    fg[, contrast := contrast_name]
    fg[, database := database_name]
    fg[, group_1 := spec$group_1]
    fg[, group_0 := spec$group_0]
    fg[, direction := fifelse(
      NES > 0,
      paste0("Higher_in_", spec$group_1),
      paste0("Higher_in_", spec$group_0)
    )]

    setnames(
      fg,
      old = c("pathway", "ES", "NES", "pval", "size"),
      new = c(
        "pathway_name", "enrichment_score", "NES",
        "nominal_P", "pathway_size"
      )
    )

    fg <- fg[, .(
      contrast,
      database,
      group_1,
      group_0,
      pathway_name,
      enrichment_score,
      NES,
      nominal_P,
      BH_FDR,
      pathway_size,
      direction,
      leading_edge_genes,
      leading_edge_entrez,
      log2err
    )]
    fg[, abs_NES_for_order := abs(NES)]
    setorder(fg, BH_FDR, nominal_P, -abs_NES_for_order, pathway_name)
    fg[, abs_NES_for_order := NULL]

    key <- paste(contrast_name, database_name, sep = "__")
    gsea_results[[key]] <- fg

    pathway_counts[[key]] <- data.table(
      contrast = contrast_name,
      database = database_name,
      pathways_tested = nrow(fg),
      significant_positive = fg[BH_FDR < 0.05 & NES > 0, .N],
      significant_negative = fg[BH_FDR < 0.05 & NES < 0, .N],
      FDR_lt_0_10 = fg[BH_FDR < 0.10, .N]
    )

    stem <- paste0(
      safe_name(contrast_name), "__", safe_name(database_name)
    )
    atomic_fwrite(
      fg,
      file.path(output_dir, paste0("GSEA_COMPLETE_", stem, ".csv"))
    )
    atomic_fwrite(
      fg[BH_FDR < 0.05],
      file.path(output_dir, paste0("GSEA_SIGNIFICANT_", stem, ".csv"))
    )
  }
}

complete_gsea <- rbindlist(gsea_results, use.names = TRUE)
pathway_count_table <- rbindlist(pathway_counts, use.names = TRUE)

atomic_fwrite(
  complete_gsea,
  file.path(output_dir, "PROJECT314_FINAL_CSF_GSEA_ALL_RESULTS.csv")
)
atomic_fwrite(
  pathway_count_table,
  file.path(output_dir, "PROJECT314_FINAL_CSF_GSEA_PATHWAY_COUNTS.csv")
)

combined_pathways <- dcast(
  complete_gsea,
  database + pathway_name ~ contrast,
  value.var = c("NES", "nominal_P", "BH_FDR")
)
atomic_fwrite(
  combined_pathways,
  file.path(output_dir, "PROJECT314_FINAL_CSF_GSEA_COMBINED_PATHWAYS.csv")
)

# ----------------------------
# Descriptive cross-contrast agreement
# ----------------------------

cross_compare <- function(source_contrast, target_contrast, label) {
  source <- complete_gsea[
    contrast == source_contrast & BH_FDR < 0.05,
    .(
      database,
      pathway_name,
      source_NES = NES,
      source_FDR = BH_FDR
    )
  ]
  target <- complete_gsea[
    contrast == target_contrast,
    .(
      database,
      pathway_name,
      target_NES = NES,
      target_FDR = BH_FDR
    )
  ]
  out <- merge(
    source,
    target,
    by = c("database", "pathway_name"),
    all.x = TRUE,
    sort = FALSE
  )
  out[, comparison := label]
  out[, same_direction := sign(source_NES) == sign(target_NES)]
  setcolorder(out, c(
    "comparison", "database", "pathway_name",
    "source_NES", "source_FDR", "target_NES", "target_FDR",
    "same_direction"
  ))
  out
}

cross_contrast <- rbindlist(list(
  cross_compare(
    "LRRK2_PD_vs_Sporadic_PD",
    "G2019S_PD_vs_Sporadic_PD",
    "Primary_LRRK2_to_G2019S"
  ),
  cross_compare(
    "LRRK2_Prodromal_vs_Healthy_Control",
    "LRRK2_Prodromal_vs_LRRK2_PD",
    "Prodromal_HC_to_Prodromal_PD"
  )
), use.names = TRUE, fill = TRUE)

atomic_fwrite(
  cross_contrast,
  file.path(output_dir, "PROJECT314_FINAL_CSF_GSEA_CROSS_CONTRAST.csv")
)

# ----------------------------
# Scientific summary
# ----------------------------

top_pathway_lines <- function(contrast_name, database_name, positive = TRUE) {
  z <- complete_gsea[
    contrast == contrast_name &
      database == database_name &
      BH_FDR < 0.05
  ]
  z <- if (positive) z[NES > 0] else z[NES < 0]

  if (nrow(z) == 0L) {
    return(paste0(
      "- ", ifelse(positive, "Positive", "Negative"),
      ": none at BH-FDR < 0.05"
    ))
  }

  if (positive) setorder(z, -NES, BH_FDR) else setorder(z, NES, BH_FDR)
  z <- z[seq_len(min(5L, .N))]

  vapply(seq_len(nrow(z)), function(i) {
    paste0(
      "- ", ifelse(positive, "Positive", "Negative"), ": ",
      z$pathway_name[[i]],
      "; NES=", fmt(z$NES[[i]]),
      "; FDR=", fmt(z$BH_FDR[[i]]),
      "; size=", z$pathway_size[[i]],
      "; leading edge=", z$leading_edge_genes[[i]]
    )
  }, character(1L))
}

summary_lines <- c(
  "# Project 314 final CSF preranked GSEA",
  "",
  paste0("Run tag: ", run_tag),
  paste0("MSigDB snapshot: ", paste(msigdb_versions, collapse = ", ")),
  "Ranking statistic: final limma moderated t-statistic (median for multiple assays per gene)",
  "fgseaMultilevel: nPermSimple=10000, matching final plasma GSEA",
  ""
)

for (contrast_name in expected$contrast) {
  ma <- mapping_audit_table[contrast == contrast_name]
  pc <- pathway_count_table[contrast == contrast_name]

  summary_lines <- c(
    summary_lines,
    paste0("## ", contrast_name),
    "",
    paste0("- Initially eligible assays: ",
           ma$initial_eligible_assay_count),
    paste0("- Unique mapped genes used: ", ma$final_ranked_gene_count),
    paste0("- Significant Reactome pathways: ",
           pc[database == "Reactome", significant_positive + significant_negative]),
    paste0("- Significant GO BP pathways: ",
           pc[database == "GO_BP", significant_positive + significant_negative]),
    "",
    "### Reactome",
    "",
    top_pathway_lines(contrast_name, "Reactome", TRUE),
    top_pathway_lines(contrast_name, "Reactome", FALSE),
    "",
    "### GO Biological Process",
    "",
    top_pathway_lines(contrast_name, "GO_BP", TRUE),
    top_pathway_lines(contrast_name, "GO_BP", FALSE),
    ""
  )
}

agreement_summary <- cross_contrast[, .(
  pathways = .N,
  available_in_target = sum(!is.na(target_NES)),
  same_direction = sum(same_direction %in% TRUE, na.rm = TRUE)
), by = comparison]

summary_lines <- c(
  summary_lines,
  "## Cross-contrast descriptive agreement",
  "",
  vapply(seq_len(nrow(agreement_summary)), function(i) {
    paste0(
      "- ", agreement_summary$comparison[[i]],
      ": ", agreement_summary$same_direction[[i]],
      " of ", agreement_summary$available_in_target[[i]],
      " available significant-source pathways had the same NES direction."
    )
  }, character(1L)),
  "",
  "Cross-contrast agreement is descriptive because participants overlap.",
  "Absence of pathway significance is not evidence that a pathway is unchanged."
)

atomic_write_lines(summary_lines, summary_file)

# ----------------------------
# Reproducibility audit
# ----------------------------

input_checksums <- tools::md5sum(focus_input_files)
package_versions <- vapply(
  required_packages,
  function(x) as.character(utils::packageVersion(x)),
  character(1L)
)

audit_lines <- c(
  "# Project 314 final CSF GSEA audit",
  "",
  paste0("Run tag confirmed: ", run_tag),
  "Previous cohort results or rankings used: No",
  "Complete final limma results used: Yes",
  "Moderated t-statistic used directly: Yes",
  "Direction agreement between moderated t and log2FC: Passed",
  "Expected assay and participant counts: Passed",
  "",
  "## Input files and MD5 checksums",
  "",
  paste0("- ", basename(names(input_checksums)), ": ", input_checksums),
  "",
  "## Final contrast validation",
  "",
  vapply(seq_len(nrow(validation)), function(i) {
    paste0(
      "- ", validation$contrast[[i]],
      ": N=", validation$N_group_1[[i]],
      " vs ", validation$N_group_0[[i]],
      "; assays=", validation$assay_count[[i]]
    )
  }, character(1L)),
  "",
  "## Mapping audit",
  "",
  vapply(seq_len(nrow(mapping_audit_table)), function(i) {
    z <- mapping_audit_table[i]
    paste0(
      "- ", z$contrast,
      ": initial assays=", z$initial_eligible_assay_count,
      "; mapped assays=", z$mapped_assay_count,
      "; unmapped=", z$unmapped_assay_count,
      "; ambiguous=", z$ambiguous_mapping_count,
      "; duplicated genes=", z$duplicate_gene_count,
      "; final ranked genes=", z$final_ranked_gene_count,
      "; resolution=", z$duplicate_resolution_method
    )
  }, character(1L)),
  "",
  "## Pathway testing",
  "",
  vapply(seq_len(nrow(pathway_count_table)), function(i) {
    z <- pathway_count_table[i]
    paste0(
      "- ", z$contrast, " / ", z$database,
      ": tested=", z$pathways_tested,
      "; significant positive=", z$significant_positive,
      "; significant negative=", z$significant_negative,
      "; FDR<0.10=", z$FDR_lt_0_10
    )
  }, character(1L)),
  "",
  "## Reproducibility",
  "",
  paste0("- Requested seed: ", format(requested_seed, scientific = FALSE)),
  paste0("- Valid R seed used: ", seed_used),
  paste0("- minSize: ", min_size),
  paste0("- maxSize: ", max_size),
  "- eps: 0",
  "- nPermSimple: 10000",
  "- fgsea workers: 1 (SerialParam)",
  paste0("- R version: ", R.version.string),
  paste0("- MSigDB snapshot: ", paste(msigdb_versions, collapse = ", ")),
  "",
  "## Package versions",
  "",
  paste0("- ", names(package_versions), ": ", package_versions),
  "",
  "No ORA, machine learning, signature score, SAA, longitudinal analysis,",
  "5-MAD recalculation, differential-model recalculation, or figures were performed."
)

atomic_write_lines(audit_lines, audit_file)

cat("Project 314 final CSF preranked GSEA complete.\n")
cat(normalizePath(summary_file, mustWork = FALSE), "\n")
cat(normalizePath(audit_file, mustWork = FALSE), "\n")
