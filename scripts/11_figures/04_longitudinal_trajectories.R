#!/usr/bin/env Rscript
# ============================================================
# Project 314: targeted longitudinal CSF figure
# ITGB2 and DDC only; plotting/reconstruction of locked models
# No new inferential analysis is performed.
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(lme4)
  library(emmeans)
  library(ggplot2)
  library(patchwork)
})

input_file <- "work/PROJECT314_TARGETED_LONGITUDINAL_CSF_20260921/PROJECT314_TARGETED_LONGITUDINAL_CSF_VALUES.csv"
locked_11_file <- "work/PROJECT314_11PROTEIN_LONGITUDINAL_0_TO_4_YEARS/LONGITUDINAL_0_TO_4_YEARS_ALL_RESULTS.csv"
output_png <- "work/PROJECT314_FIGURE4_LONGITUDINAL_0_TO_4_YEARS.png"

stopifnot(file.exists(input_file), file.exists(locked_11_file))

markers <- data.table(
  TARGET_PROTEIN = c("ITGB2", "DDC"),
  OlinkID = c("OID45166", "OID44598")
)

group_levels <- c("LRRK2_Prodromal", "LRRK2_PD", "Sporadic_PD")
group_labels <- c(
  LRRK2_Prodromal = "NMC-LRRK2",
  LRRK2_PD = "LRRK2-PD",
  Sporadic_PD = "Sporadic-PD"
)
group_colours <- c(
  LRRK2_Prodromal = "#009E73",
  LRRK2_PD = "#D55E00",
  Sporadic_PD = "#0072B2"
)

comparison_specs <- list(
  list(
    label = "LRRK2-PD vs\nSporadic-PD",
    locked_comparison = "LRRK2_PD vs Sporadic_PD",
    groups = c("LRRK2_PD", "Sporadic_PD")
  ),
  list(
    label = "LRRK2-PD vs\nNMC-LRRK2",
    locked_comparison = "LRRK2_Prodromal vs LRRK2_PD",
    groups = c("LRRK2_PD", "LRRK2_Prodromal")
  )
)

d <- fread(input_file, na.strings = c("", "NA"))
locked_11 <- fread(locked_11_file, na.strings = c("", "NA"))[Model == "Age_sex"]

required_columns <- c(
  "PATNO", "EVENT_ID", "GROUP", "BASELINE_AGE", "SEX",
  "OlinkID", "YEARS_FROM_BL", "NPX_LONGITUDINAL_PRIMARY"
)
missing_columns <- setdiff(required_columns, names(d))
if (length(missing_columns)) {
  stop("Missing required column(s): ", paste(missing_columns, collapse = ", "))
}

d[, `:=`(
  PATNO = trimws(as.character(PATNO)),
  EVENT_ID = trimws(as.character(EVENT_ID)),
  GROUP = trimws(as.character(GROUP)),
  SEX = factor(trimws(as.character(SEX))),
  OlinkID = trimws(as.character(OlinkID)),
  BASELINE_AGE = as.numeric(BASELINE_AGE),
  YEARS_FROM_BL = as.numeric(YEARS_FROM_BL),
  NPX_LONGITUDINAL_PRIMARY = as.numeric(NPX_LONGITUDINAL_PRIMARY)
)]

# Validate the locked baseline cohort represented in the longitudinal file.
baseline_counts <- unique(
  d[EVENT_ID == "BL" & GROUP %in% group_levels, .(PATNO, GROUP)]
)[, .N, by = GROUP]
expected_counts <- c(
  LRRK2_Prodromal = 121L,
  LRRK2_PD = 93L,
  Sporadic_PD = 458L
)
observed_counts <- setNames(baseline_counts$N, baseline_counts$GROUP)
if (!all(names(expected_counts) %in% names(observed_counts)) ||
    !all(observed_counts[names(expected_counts)] == expected_counts)) {
  stop(
    "Locked baseline counts were not reproduced. Observed: ",
    paste(names(observed_counts), observed_counts, sep = "=", collapse = ", ")
  )
}

# The locked file must contain no duplicated participant-visit-assay records.
if (uniqueN(d, by = c("PATNO", "EVENT_ID", "OlinkID")) != nrow(d)) {
  stop("Duplicated PATNO x EVENT_ID x OlinkID records were found.")
}

plot_data <- merge(
  d[
    OlinkID %in% markers$OlinkID &
      GROUP %in% group_levels &
      is.finite(YEARS_FROM_BL) &
      YEARS_FROM_BL %in% c(0, 3, 4) &
      is.finite(NPX_LONGITUDINAL_PRIMARY) &
      is.finite(BASELINE_AGE) & !is.na(SEX)
  ][, Protein := NULL],
  markers,
  by = "OlinkID",
  all.x = TRUE,
  sort = FALSE
)
setnames(plot_data, "TARGET_PROTEIN", "Protein")

if (uniqueN(plot_data$OlinkID) != 2L) {
  stop("Both ITGB2 and DDC were not found in the locked longitudinal data.")
}

raw_parts <- list()
prediction_parts <- list()
part_id <- 0L

for (protein_name in markers$TARGET_PROTEIN) {
  for (spec in comparison_specs) {
    part_id <- part_id + 1L
    z <- copy(plot_data[Protein == protein_name & GROUP %in% spec$groups])

    if (uniqueN(z$GROUP) != 2L || uniqueN(z$PATNO) < 2L) {
      stop("Insufficient locked observations for ", protein_name, ": ", spec$label)
    }

    z[, GROUP_MODEL := factor(GROUP, levels = rev(strsplit(spec$locked_comparison, " vs ", fixed=TRUE)[[1]]))]

    # Same random-intercept model used for the locked targeted trajectories.
    # emmeans is used only to reconstruct adjusted population trajectories.
    fit <- lmer(
      NPX_LONGITUDINAL_PRIMARY ~
        GROUP_MODEL * YEARS_FROM_BL + BASELINE_AGE + SEX + (1 | PATNO),
      data = z,
      REML = TRUE
    )

    # Confirm that the plotted model reproduces the locked 11-protein slopes.
    locked_row <- locked_11[
      comparison == spec$locked_comparison & Protein == protein_name
    ]
    if (nrow(locked_row) != 1L) {
      stop("Locked 11-protein result not found uniquely for ", protein_name,
           ": ", spec$locked_comparison)
    }
    stopifnot(nrow(z[GROUP==locked_row$group_1])==locked_row$N_group_1_observations,
              nrow(z[GROUP==locked_row$group_0])==locked_row$N_group_0_observations)
    trend <- as.data.table(
      emtrends(fit, ~ GROUP_MODEL, var = "YEARS_FROM_BL",
               lmer.df = "asymptotic")
    )
    trend_name <- grep("\\.trend$", names(trend), value = TRUE)[1]
    observed_slopes <- setNames(trend[[trend_name]], as.character(trend$GROUP_MODEL))
    expected_slopes <- c(
      setNames(locked_row$slope_group_1, locked_row$group_1),
      setNames(locked_row$slope_group_0, locked_row$group_0)
    )
    if (max(abs(observed_slopes[names(expected_slopes)] - expected_slopes)) > 1e-6) {
      stop("Plotted slopes do not reproduce the locked 11-protein result for ",
           protein_name, ": ", spec$locked_comparison,
           ". Observed: ",
           paste(names(observed_slopes), signif(observed_slopes, 8), collapse = ", "),
           "; locked: ",
           paste(names(expected_slopes), signif(expected_slopes, 8), collapse = ", "))
    }

    prediction_years <- seq(0, 4, by = 0.05)
    emm <- emmeans(
      fit,
      ~ GROUP_MODEL | YEARS_FROM_BL,
      at = list(YEARS_FROM_BL = prediction_years),
      weights = "proportional",
      lmer.df = "asymptotic"
    )
    pred <- as.data.table(confint(emm, level = 0.95))

    lower_name <- intersect(c("lower.CL", "asymp.LCL"), names(pred))[1]
    upper_name <- intersect(c("upper.CL", "asymp.UCL"), names(pred))[1]
    if (is.na(lower_name) || is.na(upper_name)) {
      stop("Could not identify confidence-interval columns from emmeans.")
    }

    setnames(
      pred,
      old = c("GROUP_MODEL", "emmean", lower_name, upper_name),
      new = c("GROUP", "Adjusted_NPX", "CI_low", "CI_high")
    )
    pred[, `:=`(
      GROUP = as.character(GROUP),
      Protein = protein_name,
      Comparison = spec$label
    )]

    z[, `:=`(
      Protein = protein_name,
      Comparison = spec$label
    )]

    prediction_parts[[part_id]] <- pred[, .(
      Protein, Comparison, GROUP, YEARS_FROM_BL,
      Adjusted_NPX, CI_low, CI_high
    )]
    raw_parts[[part_id]] <- z[, .(
      Protein, Comparison, GROUP, PATNO, EVENT_ID,
      YEARS_FROM_BL, NPX_LONGITUDINAL_PRIMARY
    )]
  }
}

predictions <- rbindlist(prediction_parts)
raw_points <- rbindlist(raw_parts)

protein_levels <- c("ITGB2", "DDC")
comparison_levels <- vapply(comparison_specs, `[[`, character(1), "label")

for (x in list(predictions, raw_points)) {
  x[, Protein := factor(Protein, levels = protein_levels)]
  x[, Comparison := factor(Comparison, levels = comparison_levels)]
  x[, GROUP := factor(GROUP, levels = group_levels)]
}

if (any(!is.finite(predictions$Adjusted_NPX)) ||
    any(!is.finite(predictions$CI_low)) ||
    any(!is.finite(predictions$CI_high))) {
  stop("Non-finite adjusted estimates or confidence intervals were produced.")
}

legend_levels <- c("LRRK2_PD", "LRRK2_Prodromal", "Sporadic_PD")
group_linetypes <- c(
  LRRK2_PD = "solid",
  LRRK2_Prodromal = "dashed",
  Sporadic_PD = "dotted"
)

# Use one common y-axis range for the two panels of each protein.
protein_y_limits <- lapply(protein_levels, function(protein_name) {
  z <- predictions[as.character(Protein) == protein_name]
  lim <- range(c(z$CI_low, z$CI_high), finite = TRUE)
  pad <- max(diff(lim) * 0.10, 0.04)
  lim + c(-pad, pad)
})
names(protein_y_limits) <- protein_levels

make_panel <- function(protein_name, comparison_label, panel_tag,
                       show_x_title = FALSE, show_y_title = FALSE) {
  z <- predictions[
    as.character(Protein) == protein_name &
      as.character(Comparison) == comparison_label
  ]
  y_limits <- protein_y_limits[[protein_name]]

  ggplot(
    z,
    aes(
      x = YEARS_FROM_BL,
      y = Adjusted_NPX,
      colour = GROUP,
      linetype = GROUP,
      group = GROUP
    )
  ) +
    geom_ribbon(
      aes(ymin = CI_low, ymax = CI_high, fill = GROUP),
      alpha = 0.13,
      colour = NA,
      show.legend = FALSE
    ) +
    geom_line(linewidth = 1.05, lineend = "round") +
    facet_wrap(vars(Comparison), nrow = 1) +
    scale_colour_manual(
      values = group_colours,
      breaks = legend_levels,
      labels = group_labels[legend_levels],
      drop = FALSE,
      name = NULL
    ) +
    scale_linetype_manual(
      values = group_linetypes,
      breaks = legend_levels,
      labels = group_labels[legend_levels],
      drop = FALSE,
      name = NULL,
      guide = "none"
    ) +
    scale_fill_manual(values = group_colours, guide = "none") +
    scale_x_continuous(
      breaks = c(0, 2, 4),
      limits = c(-0.08, 4.08),
      expand = expansion(mult = c(0.01, 0.01))
    ) +
    coord_cartesian(ylim = y_limits) +
    labs(
      tag = panel_tag,
      x = if (show_x_title) "Years from baseline" else NULL,
      y = if (show_y_title) "Adjusted NPX" else NULL
    ) +
    guides(
      colour = guide_legend(
        override.aes = list(
          linewidth = 1.35,
          alpha = 1,
          linetype = unname(group_linetypes[legend_levels])
        ),
        nrow = 1
      )
    ) +
    theme_classic(base_family = "Arial", base_size = 10) +
    theme(
      panel.border = element_rect(
        colour = "#B8B8B8", fill = NA, linewidth = 0.45
      ),
      axis.line = element_blank(),
      axis.ticks = element_line(colour = "#5A5A5A", linewidth = 0.35),
      axis.text = element_text(colour = "#222222", size = 9),
      axis.title = element_text(colour = "#111111", size = 10.5),
      strip.background = element_rect(
        fill = "#F4F4F4", colour = "#C8C8C8", linewidth = 0.45
      ),
      strip.text = element_text(face = "bold", size = 9.3, lineheight = 0.92),
      plot.tag = element_text(face = "bold", size = 13),
      plot.tag.position = c(0.01, 0.995),
      legend.position = "none",
      legend.direction = "horizontal",
      legend.key.width = grid::unit(1.25, "cm"),
      legend.spacing.x = grid::unit(0.18, "cm"),
      plot.margin = margin(10, 8, 5, 10)
    )
}

panel_a <- make_panel(
  "ITGB2", comparison_levels[1], "A",
  show_x_title = FALSE, show_y_title = TRUE
)
panel_b <- make_panel(
  "ITGB2", comparison_levels[2], "B",
  show_x_title = FALSE, show_y_title = FALSE
)
panel_c <- make_panel(
  "DDC", comparison_levels[1], "C",
  show_x_title = TRUE, show_y_title = TRUE
)
panel_d <- make_panel(
  "DDC", comparison_levels[2], "D",
  show_x_title = TRUE, show_y_title = FALSE
)

protein_header <- function(label) {
  wrap_elements(
    full = grid::textGrob(
      label,
      gp = grid::gpar(fontfamily = "Arial", fontface = "bold", fontsize = 12)
    )
  )
}

legend_data <- data.table(
  GROUP = factor(legend_levels, levels = legend_levels),
  x = c(0.55, 2.05, 3.55),
  xend = c(0.92, 2.42, 3.92),
  label_x = c(1.02, 2.52, 4.02),
  label = unname(group_labels[legend_levels])
)

legend_plot <- ggplot(legend_data) +
  geom_segment(
    aes(x = x, xend = xend, y = 1, yend = 1,
        colour = GROUP, linetype = GROUP),
    linewidth = 1.2,
    lineend = "round"
  ) +
  geom_text(
    aes(x = label_x, y = 1, label = label),
    family = "Arial", size = 3.8, hjust = 0, colour = "#222222"
  ) +
  scale_colour_manual(values = group_colours, guide = "none") +
  scale_linetype_manual(values = group_linetypes, guide = "none") +
  coord_cartesian(xlim = c(0.45, 5.0), ylim = c(0.85, 1.15), clip = "off") +
  theme_void() +
  theme(plot.margin = margin(0, 10, 0, 10))

p <- protein_header("ITGB2") /
  (panel_a | panel_b) /
  protein_header("DDC") /
  (panel_c | panel_d) /
  legend_plot +
  plot_layout(
    heights = c(0.055, 1, 0.055, 1, 0.12)
  )

ggsave(
  filename = output_png,
  plot = p,
  width = 190,
  height = 132,
  units = "mm",
  dpi = 300,
  bg = "white"
)

cat("Figure created:\n", normalizePath(output_png, mustWork = FALSE), "\n", sep = "")
