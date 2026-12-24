#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(arrow)
  library(data.table)
  library(dplyr)
  library(emmeans)
  library(ggplot2)
  library(patchwork)
  library(readxl)
})

# ============================================================================
# Plotting-only script
# - Reads locked baseline analysis-ready data and locked limma results.
# - Fits small age/sex-adjusted models only to visualize marginal means.
# - Does not rerun QC or any proteome-wide differential analysis.
# - Saves one high-resolution PNG only.
# ============================================================================

downloads <- "work"

csf_participants_file <- file.path(
  downloads,
  "PROJECT314_CSF_BASELINE_PARTICIPANTS_CURATED_GENETIC_20260920.csv"
)
csf_values_file <- file.path(
  downloads,
  "PROJECT314_CSF_BASELINE_VALUES.parquet"
)
csf_assays_file <- file.path(
  downloads,
  "PROJECT314_CSF_BASELINE_ASSAYS.csv"
)
csf_results_file <- file.path(
  downloads,
  "PROJECT314_FINAL_5_CSF_CONTRASTS_CURATED_GENETIC_20260920_ALL_RESULTS.csv"
)

plasma_dir <- file.path(
  downloads,
  "PROJECT314_PLASMA_BASELINE_ANALYSIS_READY_20260922_v3"
)
plasma_participants_file <- file.path(
  plasma_dir,
  "PROJECT314_PLASMA_BASELINE_PARTICIPANTS.csv"
)
plasma_values_file <- file.path(
  plasma_dir,
  "PROJECT314_PLASMA_BASELINE_VALUES.parquet"
)
plasma_assays_file <- file.path(
  plasma_dir,
  "PROJECT314_PLASMA_BASELINE_ASSAYS.csv"
)
plasma_primary_results_file <- file.path(
  downloads,
  "PROJECT314_FINAL_PLASMA_LRRK2_PRIMARY_20260922",
  "PROJECT314_PLASMA_LRRK2_PRIMARY_ALL_RESULTS.csv"
)
plasma_remaining_results_file <- file.path(
  downloads,
  "PROJECT314_FINAL_PLASMA_LRRK2_SECTION_20260922",
  "NEW_LIMMA_ALL_RESULTS.csv"
)

output_png <- "work/PROJECT314_CSF_PLASMA_ITGB2_DDC_GROUP_PATTERNS_REVISED.png"
supplement_file <- "work/outputs/project314_revision/PROJECT314_LRRK2_SUPPLEMENTARY_TABLES_REVISED_FINAL.xlsx"

required_files <- c(
  csf_participants_file,
  csf_values_file,
  csf_assays_file,
  csf_results_file,
  plasma_participants_file,
  plasma_values_file,
  plasma_assays_file,
  plasma_primary_results_file,
  plasma_remaining_results_file,
  supplement_file
)

if (!all(file.exists(required_files))) {
  stop(
    "Missing required locked input(s):\n",
    paste(required_files[!file.exists(required_files)], collapse = "\n")
  )
}

markers <- data.table(
  Protein = c("ITGB2", "DDC"),
  OlinkID = c("OID45166", "OID44598")
)

group_levels <- c(
  "Healthy_Control",
  "LRRK2_Prodromal",
  "LRRK2_PD",
  "GBA_PD",
  "Sporadic_PD"
)

group_labels <- c(
  Healthy_Control = "Healthy\ncontrol",
  LRRK2_Prodromal = "NMC-\nLRRK2",
  LRRK2_PD = "LRRK2-PD",
  GBA_PD = "GBA-PD",
  Sporadic_PD = "Sporadic\nPD"
)

group_positions <- c(
  Healthy_Control = 1,
  LRRK2_Prodromal = 2,
  LRRK2_PD = 3,
  GBA_PD = 4,
  Sporadic_PD = 5
)

group_colours <- c(
  Healthy_Control = "#BDBDBD",
  LRRK2_Prodromal = "#009E73",
  LRRK2_PD = "#D55E00",
  GBA_PD = "#8C6BB1",
  Sporadic_PD = "#0072B2"
)

expected_counts <- list(
  CSF = c(
    Healthy_Control = 117L,
    LRRK2_Prodromal = 121L,
    LRRK2_PD = 93L,
    GBA_PD = 55L,
    Sporadic_PD = 458L
  ),
  Plasma = c(
    Healthy_Control = 74L,
    LRRK2_Prodromal = 122L,
    LRRK2_PD = 54L,
    GBA_PD = 44L,
    Sporadic_PD = 362L
  )
)

contrast_pairs <- data.table(
  contrast = c(
    "LRRK2_Prodromal_vs_Healthy_Control",
    "LRRK2_PD_vs_Healthy_Control",
    "LRRK2_Prodromal_vs_LRRK2_PD",
    "GBA_PD_vs_Healthy_Control",
    "LRRK2_PD_vs_GBA_PD",
    "LRRK2_PD_vs_Sporadic_PD",
    "GBA_PD_vs_Sporadic_PD"
  ),
  group_1 = c(
    "LRRK2_Prodromal",
    "LRRK2_PD",
    "LRRK2_Prodromal",
    "GBA_PD",
    "LRRK2_PD",
    "LRRK2_PD",
    "GBA_PD"
  ),
  group_0 = c(
    "Healthy_Control",
    "Healthy_Control",
    "LRRK2_PD",
    "Healthy_Control",
    "GBA_PD",
    "Sporadic_PD",
    "Sporadic_PD"
  ),
  x_start = c(1.08, 1.08, 2.08, 1.08, 3.08, 3.08, 4.08),
  x_end = c(1.92, 2.92, 2.92, 3.92, 3.92, 4.92, 4.92),
  bracket_level = c(1, 2, 1, 3, 1, 2, 1)
)

normalize_patno <- function(x) {
  x <- trimws(as.character(x))
  sub("\\.0+$", "", x)
}

normalize_group <- function(x) {
  key <- toupper(trimws(as.character(x)))
  key <- gsub("[^A-Z0-9]+", "_", key)
  key <- gsub("^_|_$", "", key)

  out <- key
  out[key == "HEALTHY_CONTROL"] <- "Healthy_Control"
  out[key == "LRRK2_PRODROMAL"] <- "LRRK2_Prodromal"
  out[key == "LRRK2_PD"] <- "LRRK2_PD"
  out[key == "GBA_PD"] <- "GBA_PD"
  out[key == "SPORADIC_PD"] <- "Sporadic_PD"
  out
}

as_flag <- function(x) {
  toupper(trimws(as.character(x))) %in% c("TRUE", "T", "1", "YES", "Y")
}

first_existing <- function(columns, candidates, context) {
  hit <- candidates[candidates %in% columns]
  if (!length(hit)) {
    stop(
      context,
      ": none of these columns was found: ",
      paste(candidates, collapse = ", ")
    )
  }
  hit[1]
}

fdr_symbol <- function(x) {
  fifelse(
    is.na(x), NA_character_,
    fifelse(
      x < 0.0001, "****",
      fifelse(
        x < 0.001, "***",
        fifelse(x < 0.01, "**", fifelse(x < 0.05, "*", "ns"))
      )
    )
  )
}

load_fluid_data <- function(
  fluid,
  participants_file,
  values_file,
  assays_file
) {
  participants <- fread(participants_file)

  patno_column <- first_existing(
    names(participants), c("PATNO", "patno"), fluid
  )
  group_column <- first_existing(
    names(participants), c("FINAL_GROUP", "GROUP"), fluid
  )
  age_column <- first_existing(
    names(participants),
    c("ANALYSIS_AGE", "BASELINE_AGE", "AGE", "age"),
    fluid
  )
  sex_column <- first_existing(
    names(participants),
    c("SEX", "ANALYSIS_SEX", "BASELINE_SEX", "sex"),
    fluid
  )
  eligibility_column <- first_existing(
    names(participants),
    c("PRIMARY_SAMPLE_ELIGIBLE", "PRIMARY_ELIGIBLE"),
    fluid
  )

  participants <- participants[
    ,
    .(
      PATNO = normalize_patno(get(patno_column)),
      GROUP = normalize_group(get(group_column)),
      BASELINE_AGE = suppressWarnings(as.numeric(get(age_column))),
      SEX = trimws(as.character(get(sex_column))),
      PRIMARY_ELIGIBLE = as_flag(get(eligibility_column))
    )
  ][
    PRIMARY_ELIGIBLE == TRUE & GROUP %in% group_levels
  ]

  if (participants[, anyDuplicated(PATNO)] > 0L) {
    stop(fluid, ": duplicated PATNO in participant table.")
  }
  if (participants[, anyNA(BASELINE_AGE)] || participants[, anyNA(SEX)]) {
    stop(fluid, ": missing baseline age or sex.")
  }

  observed_counts <- participants[, uniqueN(PATNO), by = GROUP]
  observed <- setNames(observed_counts$V1, observed_counts$GROUP)
  expected <- expected_counts[[fluid]]

  if (!identical(
    as.integer(observed[names(expected)]),
    as.integer(expected)
  )) {
    stop(
      fluid,
      " locked cohort counts do not match expectations. Observed: ",
      paste(
        names(observed), observed,
        sep = "=", collapse = ", "
      )
    )
  }

  assays <- fread(assays_file)
  assays[, OlinkID := trimws(as.character(OlinkID))]
  assays[, Assay := trimws(as.character(Assay))]

  assay_check <- merge(
    markers,
    unique(assays[, .(OlinkID, Assay)]),
    by = "OlinkID",
    all.x = TRUE
  )

  if (
    anyNA(assay_check$Assay) ||
      any(toupper(assay_check$Protein) != toupper(assay_check$Assay))
  ) {
    stop(fluid, ": ITGB2/DDC assay identity validation failed.")
  }

  values <- open_dataset(values_file, format = "parquet") |>
    filter(OlinkID %in% markers$OlinkID) |>
    select(PATNO, OlinkID, NPX_PRIMARY) |>
    collect() |>
    as.data.table()

  values[, PATNO := normalize_patno(PATNO)]
  values[, OlinkID := trimws(as.character(OlinkID))]
  values[, NPX_PRIMARY := suppressWarnings(as.numeric(NPX_PRIMARY))]

  if (values[, anyDuplicated(paste(PATNO, OlinkID))] > 0L) {
    stop(fluid, ": duplicated baseline PATNO × OlinkID rows.")
  }

  values <- merge(
    values,
    participants[, .(PATNO, GROUP, BASELINE_AGE, SEX)],
    by = "PATNO",
    all = FALSE
  )

  values <- merge(values, markers, by = "OlinkID", all.x = TRUE)
  values <- values[!is.na(NPX_PRIMARY)]
  values[, GROUP := factor(GROUP, levels = group_levels)]
  values[, SEX := factor(SEX)]
  values[, x_position := unname(group_positions[as.character(GROUP)])]

  values
}

load_locked_results <- function() {
  map <- c(
    "LRRK2-PD vs Healthy controls" = "LRRK2_PD_vs_Healthy_Control",
    "LRRK2-PD vs Sporadic PD" = "LRRK2_PD_vs_Sporadic_PD",
    "NMC-LRRK2 vs Healthy controls" = "LRRK2_Prodromal_vs_Healthy_Control",
    "NMC-LRRK2 vs LRRK2-PD" = "LRRK2_Prodromal_vs_LRRK2_PD",
    "GBA-PD vs Healthy controls" = "GBA_PD_vs_Healthy_Control",
    "LRRK2-PD vs GBA-PD" = "LRRK2_PD_vs_GBA_PD",
    "GBA-PD vs Sporadic PD" = "GBA_PD_vs_Sporadic_PD"
  )
  csf <- as.data.table(read_excel(supplement_file, sheet = "S5_CSF_DA"))
  plasma <- as.data.table(read_excel(supplement_file, sheet = "S6_Plasma_DA"))
  csf[, Fluid := "CSF"]
  plasma[, Fluid := "Plasma"]
  out <- rbindlist(list(csf, plasma), use.names = TRUE, fill = TRUE)
  out[, contrast := unname(map[as.character(Contrast)])]
  out[, OlinkID := trimws(as.character(OlinkID))]
  out[, BH_FDR := suppressWarnings(as.numeric(BH_FDR))]
  out[, log2FC := suppressWarnings(as.numeric(log2FC))]

  out <- out[
    OlinkID %in% markers$OlinkID &
      contrast %in% contrast_pairs$contrast,
    .(Fluid, contrast, OlinkID, BH_FDR, log2FC)
  ]

  if (out[, anyDuplicated(paste(Fluid, contrast, OlinkID))] > 0L) {
    stop("Duplicated locked Fluid × contrast × OlinkID results.")
  }

  merge(out, markers, by = "OlinkID", all.x = TRUE)
}

get_adjusted_means <- function(data, fluid, protein) {
  z <- copy(data[Protein == protein])

  if (!all(group_levels %in% as.character(unique(z$GROUP)))) {
    stop(fluid, " ", protein, ": one or more required groups are absent.")
  }

  model <- lm(
    NPX_PRIMARY ~ GROUP + BASELINE_AGE + SEX,
    data = z
  )

  emm <- as.data.table(
    summary(
      emmeans(model, ~ GROUP),
      infer = c(TRUE, FALSE),
      level = 0.95
    )
  )

  setnames(
    emm,
    old = c("emmean", "lower.CL", "upper.CL"),
    new = c("Adjusted_mean", "CI_low", "CI_high")
  )

  emm[, GROUP := as.character(GROUP)]
  emm[, x_position := unname(group_positions[GROUP])]
  emm[, Fluid := fluid]
  emm[, Protein := protein]

  sample_sizes <- z[, .(N = uniqueN(PATNO)), by = GROUP]
  sample_sizes[, GROUP := as.character(GROUP)]
  emm <- merge(emm, sample_sizes, by = "GROUP", all.x = TRUE)

  if (emm[, any(!is.finite(Adjusted_mean))] ||
      emm[, any(!is.finite(CI_low))] ||
      emm[, any(!is.finite(CI_high))]) {
    stop(fluid, " ", protein, ": non-finite adjusted mean or CI.")
  }

  emm
}

build_annotations <- function(
  locked_results,
  adjusted_means,
  fluid,
  protein,
  panel_top,
  panel_range
) {
  oid <- markers[Protein == protein, OlinkID]

  annotations <- merge(
    contrast_pairs,
    locked_results[
      Fluid == fluid & OlinkID == oid,
      .(contrast, BH_FDR, log2FC)
    ],
    by = "contrast",
    all.x = TRUE
  )

  if (anyNA(annotations$BH_FDR)) {
    missing <- annotations[is.na(BH_FDR), contrast]
    message(
      fluid, " ", protein,
      ": omitted missing locked annotation(s): ",
      paste(missing, collapse = ", ")
    )
    annotations <- annotations[!is.na(BH_FDR)]
  }

  annotations[, label := fdr_symbol(BH_FDR)]

  # Validate direction against adjusted marginal means.
  mean_lookup <- setNames(
    adjusted_means$Adjusted_mean,
    adjusted_means$GROUP
  )

  annotations[
    ,
    plotted_difference :=
      mean_lookup[group_1] - mean_lookup[group_0]
  ]

  direction_mismatch <- annotations[
    BH_FDR < 0.05 & is.finite(log2FC) &
      abs(log2FC) > 1e-10 &
      abs(plotted_difference) > 1e-10 &
      sign(log2FC) != sign(plotted_difference)
  ]

  if (nrow(direction_mismatch)) {
    stop(
      fluid, " ", protein,
      ": adjusted-mean direction disagrees with locked result for: ",
      paste(direction_mismatch$contrast, collapse = ", ")
    )
  }

  # If no ITGB2 comparison in plasma is significant, replace four overlapping
  # ns brackets with one unobtrusive statement.
  if (
    fluid == "Plasma" &&
      protein == "ITGB2" &&
      nrow(annotations) &&
      all(annotations$BH_FDR >= 0.05)
  ) {
    return(list(
      brackets = annotations[0],
      note = "All displayed contrasts: FDR \u2265 0.05"
    ))
  }

  step <- max(panel_range * 0.095, 0.08)
  annotations[, y := panel_top + step * bracket_level]
  annotations[, tip := step * 0.34]

  list(brackets = annotations, note = NULL)
}

make_panel <- function(
  raw_data,
  adjusted_means,
  locked_results,
  fluid,
  protein
) {
  z <- copy(raw_data[Protein == protein])
  means <- copy(adjusted_means)

  raw_min <- min(z$NPX_PRIMARY, na.rm = TRUE)
  raw_max <- max(z$NPX_PRIMARY, na.rm = TRUE)
  ci_min <- min(means$CI_low, na.rm = TRUE)
  ci_max <- max(means$CI_high, na.rm = TRUE)
  panel_min <- min(raw_min, ci_min)
  panel_top <- max(raw_max, ci_max)
  panel_range <- max(panel_top - panel_min, 0.5)

  ann <- build_annotations(
    locked_results = locked_results,
    adjusted_means = means,
    fluid = fluid,
    protein = protein,
    panel_top = panel_top,
    panel_range = panel_range
  )

  brackets <- ann$brackets
  final_top <- if (nrow(brackets)) {
    max(brackets$y) + panel_range * 0.08
  } else {
    panel_top + panel_range * 0.16
  }

  set.seed(314)

  p <- ggplot(
    z,
    aes(
      x = x_position,
      y = NPX_PRIMARY,
      colour = GROUP,
      fill = GROUP
    )
  ) +
    # Horizontal end caps for the boxplot whiskers. The whisker limits are
    # calculated by ggplot2 using the standard 1.5 x IQR rule.
    stat_boxplot(
      aes(group = GROUP),
      geom = "errorbar",
      width = 0.18,
      linewidth = 0.45,
      colour = "#5F5F5F"
    ) +
    geom_boxplot(
      aes(group = GROUP),
      width = 0.34,
      outlier.shape = NA,
      linewidth = 0.45,
      alpha = 0.12,
      colour = "#5F5F5F"
    ) +
    geom_jitter(
      data = z[GROUP != "Sporadic_PD"],
      width = 0.13,
      height = 0,
      size = 1.15,
      alpha = 0.28,
      stroke = 0
    ) +
    geom_jitter(
      data = z[GROUP == "Sporadic_PD"],
      width = 0.13,
      height = 0,
      size = 1.15,
      alpha = 0.18,
      stroke = 0
    ) +
    geom_linerange(
      data = means,
      aes(
        x = x_position,
        ymin = CI_low,
        ymax = CI_high,
        colour = GROUP
      ),
      inherit.aes = FALSE,
      linewidth = 0.9
    ) +
    geom_point(
      data = means,
      aes(
        x = x_position,
        y = Adjusted_mean,
        fill = GROUP
      ),
      inherit.aes = FALSE,
      shape = 23,
      size = 4.0,
      stroke = 0.8,
      colour = "black"
    ) +
    scale_colour_manual(values = group_colours, drop = FALSE) +
    scale_fill_manual(values = group_colours, drop = FALSE) +
    scale_x_continuous(
      breaks = unname(group_positions),
      labels = unname(group_labels[group_levels]),
      limits = c(0.65, 5.35)
    ) +
    coord_cartesian(
      ylim = c(panel_min - panel_range * 0.05, final_top),
      clip = "off"
    ) +
    labs(
      title = paste(fluid, protein),
      x = NULL,
      y = "NPX (log2 scale)"
    ) +
    theme_classic(base_size = 11, base_family = "Arial") +
    theme(
      plot.title = element_text(face = "bold", size = 13),
      axis.title.y = element_text(size = 11),
      axis.text.x = element_text(size = 9.4, colour = "black"),
      axis.text.y = element_text(size = 9.3, colour = "black"),
      axis.line = element_line(linewidth = 0.55, colour = "black"),
      axis.ticks = element_line(linewidth = 0.45, colour = "black"),
      legend.position = "none",
      plot.margin = margin(14, 12, 9, 9)
    )

  if (nrow(brackets)) {
    for (i in seq_len(nrow(brackets))) {
      b <- brackets[i]

      p <- p +
        annotate(
          "segment",
          x = b$x_start,
          xend = b$x_end,
          y = b$y,
          yend = b$y,
          linewidth = 0.55,
          colour = "black"
        ) +
        annotate(
          "segment",
          x = b$x_start,
          xend = b$x_start,
          y = b$y,
          yend = b$y - b$tip,
          linewidth = 0.55,
          colour = "black"
        ) +
        annotate(
          "segment",
          x = b$x_end,
          xend = b$x_end,
          y = b$y,
          yend = b$y - b$tip,
          linewidth = 0.55,
          colour = "black"
        ) +
        annotate(
          "text",
          x = (b$x_start + b$x_end) / 2,
          y = b$y + b$tip * 0.30,
          label = b$label,
          size = 3.5,
          fontface = "bold",
          vjust = 0
        )
    }
  }

  if (!is.null(ann$note)) {
    p <- p + annotate(
      "text",
      x = 3.0,
      y = panel_top + panel_range * 0.09,
      label = ann$note,
      size = 3.0,
      colour = "#444444"
    )
  }

  p
}

# ============================================================================
# Load and validate locked data
# ============================================================================

csf_data <- load_fluid_data(
  fluid = "CSF",
  participants_file = csf_participants_file,
  values_file = csf_values_file,
  assays_file = csf_assays_file
)

plasma_data <- load_fluid_data(
  fluid = "Plasma",
  participants_file = plasma_participants_file,
  values_file = plasma_values_file,
  assays_file = plasma_assays_file
)

locked_results <- load_locked_results()

csf_itgb2_means <- get_adjusted_means(csf_data, "CSF", "ITGB2")
plasma_itgb2_means <- get_adjusted_means(plasma_data, "Plasma", "ITGB2")
csf_ddc_means <- get_adjusted_means(csf_data, "CSF", "DDC")
plasma_ddc_means <- get_adjusted_means(plasma_data, "Plasma", "DDC")

# ============================================================================
# Create 2 x 2 figure
# ============================================================================

panel_a <- make_panel(
  csf_data, csf_itgb2_means, locked_results, "CSF", "ITGB2"
)
panel_b <- make_panel(
  plasma_data, plasma_itgb2_means, locked_results, "Plasma", "ITGB2"
)
panel_c <- make_panel(
  csf_data, csf_ddc_means, locked_results, "CSF", "DDC"
)
panel_d <- make_panel(
  plasma_data, plasma_ddc_means, locked_results, "Plasma", "DDC"
)

final_figure <- (
  (panel_a | panel_b) /
    (panel_c | panel_d)
) +
  plot_annotation(
    tag_levels = "A",
    theme = theme(
      plot.tag = element_text(
        family = "Arial",
        face = "bold",
        size = 14
      )
    )
  )

ggsave(
  filename = output_png,
  plot = final_figure,
  width = 11.2,
  height = 8.6,
  units = "in",
  dpi = 300,
  bg = "white"
)

cat("Project 314 CSF/plasma ITGB2 and DDC figure complete.\n")
cat(normalizePath(output_png, mustWork = FALSE), "\n")
