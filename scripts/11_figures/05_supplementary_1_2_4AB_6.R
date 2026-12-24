#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
  library(scales)
  library(ragg)
  library(arrow)
  library(dplyr)
})

set.seed(314)

root <- "work"
downloads <- "work"
outdir <- file.path(root, "PROJECT314_FINAL_SUPPLEMENTARY_FIGURES_20261021")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

files <- list(
  csf_gsea = file.path(downloads, "PROJECT314_FINAL_CSF_GSEA_CURATED_GENETIC_20260920", "PROJECT314_FINAL_CSF_GSEA_ALL_RESULTS.csv"),
  plasma_gsea = file.path(downloads, "PROJECT314_FINAL_PLASMA_GSEA_CORRECTED_20260922", "GSEA_ALL_RESULTS_CORRECTED.csv"),
  ledd = file.path(downloads, "PROJECT314_UPDATED_11_PROTEIN_DOWNSTREAM_20261005", "PROJECT314_11PROTEIN_DURATION_LEDD_RESULTS.csv"),
  clinical = file.path(downloads, "PROJECT314_LRRK2_PD_11PROTEIN_CLINICAL_ANALYSES_20261005", "PROJECT314_11PROTEIN_PARTIAL_SPEARMAN_RESULTS.csv"),
  crossfluid = file.path(downloads, "PROJECT314_PRIMARY_CSF_PLASMA_CONCORDANCE_20260923_v3", "PROJECT314_MATCHED_CSF_PLASMA_DIFFERENTIAL_RESULTS.csv"),
  crossfluid_summary = file.path(downloads, "PROJECT314_PRIMARY_CSF_PLASMA_CONCORDANCE_20260923_v3", "PROJECT314_EFFECT_PROFILE_CONCORDANCE.csv")
)
stopifnot(all(file.exists(unlist(files))))

font_family <- "Arial"
col_high <- "#D55E00"
col_low <- "#0072B2"
col_ns <- "#BDBDBD"
protein_cols <- c(ITGB2 = "#009E73", DDC = "#D55E00")
group_cols <- c(
  "Healthy controls" = "#BDBDBD", "Sporadic PD" = "#1F4E79",
  "NMC-LRRK2" = "#009E73", "LRRK2-PD" = "#D55E00", "GBA-PD" = "#7E57C2"
)

theme_pub <- function(base_size = 9) {
  theme_classic(base_size = base_size, base_family = font_family) +
    theme(
      plot.background = element_rect(fill = "white", colour = NA),
      panel.background = element_rect(fill = "white", colour = NA),
      plot.title = element_text(face = "bold", size = base_size + 1, hjust = 0),
      plot.tag = element_text(face = "bold", size = base_size + 3),
      axis.title = element_text(colour = "black"),
      axis.text = element_text(colour = "black"),
      strip.background = element_rect(fill = "#F2F2F2", colour = "#D0D0D0", linewidth = 0.35),
      strip.text = element_text(face = "bold", colour = "black"),
      legend.key = element_blank()
    )
}

save_png <- function(plot, filename, width_mm = 180, height_mm = 120) {
  ragg::agg_png(file.path(outdir, filename), width = width_mm, height = height_mm,
                units = "mm", res = 300, background = "white", scaling = 1)
  print(plot)
  dev.off()
}

contrast_levels <- c(
  "LRRK2_PD_vs_Healthy_Control",
  "LRRK2_PD_vs_Sporadic_PD",
  "LRRK2_Prodromal_vs_Healthy_Control",
  "LRRK2_Prodromal_vs_LRRK2_PD"
)
contrast_labels <- c(
  "LRRK2-PD vs\nHealthy controls",
  "LRRK2-PD vs\nSporadic PD",
  "NMC-LRRK2 vs\nHealthy controls",
  "NMC-LRRK2 vs\nLRRK2-PD"
)

# Supplementary Figure 1 -------------------------------------------------------
cohort <- data.table(
  Group = factor(c("Healthy controls", "Sporadic PD", "NMC-LRRK2", "LRRK2-PD", "GBA-PD"),
                 levels = rev(c("Healthy controls", "Sporadic PD", "NMC-LRRK2", "LRRK2-PD", "GBA-PD"))),
  CSF = c(117, 458, 121, 93, 55), Plasma = c(74, 362, 122, 54, 44), Paired = c(71, 351, 113, 52, 41)
)
cohort_long <- melt(cohort, id.vars = "Group", variable.name = "Biofluid", value.name = "N")
cohort_long[, Biofluid := factor(Biofluid, levels = c("CSF", "Plasma", "Paired"))]
p1a <- ggplot(cohort_long, aes(Biofluid, Group)) +
  geom_tile(aes(fill = Group), colour = "white", linewidth = 1.0, width = .94, height = .88, show.legend = FALSE) +
  geom_text(aes(label = N), size = 4.1, family = font_family, fontface = "bold") +
  scale_fill_manual(values = alpha(group_cols, .23)) +
  labs(x = NULL, y = NULL, subtitle = "GBA-PD: secondary genetic comparator") +
  theme_pub(10) +
  theme(axis.line = element_blank(), axis.ticks = element_blank(),
        axis.text.x = element_text(face = "bold", size = 7.6),
        axis.text.y = element_text(face = "bold", size = 9),
        plot.subtitle = element_text(size = 8, colour = "#555555", hjust = 0))

funnel <- data.table(
  Contrast = rep(c("LRRK2-PD vs Healthy controls", "LRRK2-PD vs Sporadic PD"), each = 3),
  Stage = rep(1:3, 2), N = c(5416, 5364, 927, 5416, 5367, 926)
)
funnel[, Contrast := factor(Contrast, levels = rev(c("LRRK2-PD vs Healthy controls", "LRRK2-PD vs Sporadic PD")))]
stage_labs <- c("Available in\nProject 314", "≥80% non-missing\nin both groups", "≥50% above LOD\n(final eligible)")
p1b <- ggplot(funnel, aes(Stage, Contrast)) +
  geom_segment(data = unique(funnel[, .(Contrast)]), aes(x = 1.36, xend = 2.64, y = Contrast, yend = Contrast),
               inherit.aes = FALSE, colour = "#BFC8CE", linewidth = .55,
               arrow = arrow(length = unit(1.5, "mm"), type = "closed")) +
  geom_tile(width = .72, height = .58, fill = "#E8EEF3", colour = "#7890A3", linewidth = .5) +
  geom_text(aes(label = comma(N)), size = 4.1, family = font_family, fontface = "bold") +
  scale_x_continuous(breaks = 1:3, labels = stage_labs, expand = expansion(mult = c(.04, .04))) +
  labs(x = NULL, y = NULL, subtitle = "Low CSF detectability accounted for most assay exclusions") +
  theme_pub(9) +
  theme(axis.line = element_blank(), axis.ticks = element_blank(),
        axis.text.x = element_text(size = 6.1, face = "bold", lineheight = .88),
        axis.text.y = element_text(size = 8.2, face = "bold"),
        plot.subtitle = element_text(size = 6.8, colour = "#555555", hjust = .5),
        panel.grid = element_blank())

fig1 <- p1a + p1b + plot_layout(widths = c(.92, 1.55)) + plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", family = font_family, size = 13))
save_png(fig1, "Supplementary_Figure_1_Cohort_and_assay_eligibility.png", 180, 95)

# Supplementary Figure 2 -------------------------------------------------------
python <- Sys.getenv("PROJECT314_PYTHON", "python3")
renderer <- file.path("scripts", "11_figures", "05_render_supplementary_figure_2.py")
figure2 <- file.path(outdir, "Supplementary_Figure_2_GSEA_CSF_and_plasma.png")
status <- system2(python, shQuote(c(renderer, files$csf_gsea, files$plasma_gsea, figure2)))
if (status != 0L) stop("Supplementary Figure 2 renderer failed with exit status ", status)

# Supplementary Figure 4 -------------------------------------------------------
protein_order <- c("ITGB2", "TLR3", "GPNMB", "GPX1", "TMEM106A", "PRL", "CHIT1", "OLR1", "DDC", "IFI30", "MMP12")
ledd <- fread(files$ledd)[Term == "LEDD_per_100mg"]
ledd[, Protein := factor(Protein, levels = rev(protein_order))]
ledd[, Significant := BH_FDR < .05]
p4a <- ggplot(ledd, aes(Estimate, Protein)) +
  geom_vline(xintercept = 0, colour = "#999999", linewidth = .45) +
  geom_errorbarh(aes(xmin = CI95_low, xmax = CI95_high), height = .18, colour = "#355C7D", linewidth = .65) +
  geom_point(aes(fill = Significant), shape = 21, size = 2.7, colour = "#355C7D", stroke = .75) +
  scale_fill_manual(values = c(`TRUE` = "#355C7D", `FALSE` = "white"), guide = "none") +
  labs(title = "LEDD associations", subtitle = "Adjusted for disease duration, age and sex",
       x = expression(beta~"NPX per 100 mg/day higher LEDD"), y = NULL) +
  theme_pub(9) + theme(plot.subtitle = element_text(size = 7.8, colour = "#555555"))

clin <- fread(files$clinical)
clin[, Protein := factor(Protein, levels = rev(protein_order))]
out_levels <- c("MDS-UPDRS\nIII OFF", "MoCA", "SCOPA-\nAUT", "Putamen\nSBR")
clin[, Outcome_plot := factor(Outcome, levels = c("MDS_UPDRS_III_OFF", "MOCA", "SCOPA_AUT_TOTAL", "BILATERAL_PUTAMEN_SBR"), labels = out_levels)]
clin[, Cell := sprintf("%.2f%s", Partial_Spearman_r, ifelse(BH_FDR < .05, "*", ""))]
p4b <- ggplot(clin, aes(Outcome_plot, Protein, fill = Partial_Spearman_r)) +
  geom_tile(colour = "white", linewidth = 1) +
  geom_text(aes(label = Cell), size = 3.0, family = font_family,
            colour = ifelse(abs(clin$Partial_Spearman_r) > .5, "white", "#202020")) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0,
                       limits = c(-1, 1), oob = squish, name = "Partial\nSpearman rho") +
  labs(title = "Clinical and imaging correlations", subtitle = "Age- and sex-adjusted; * BH-FDR < 0.05", x = NULL, y = NULL) +
  theme_pub(9) +
  theme(axis.line = element_blank(), axis.ticks = element_blank(), axis.text.x = element_text(face = "bold"),
        legend.position = "bottom", plot.subtitle = element_text(size = 7.8, colour = "#555555"))

fig4 <- p4a + p4b + plot_layout(widths = c(.78, 1.45)) + plot_annotation(tag_levels = "A")
save_png(fig4, "Supplementary_Figure_4_Treatment_clinical_imaging_associations.png", 180, 112)

# Supplementary Figure 6 -------------------------------------------------------
cf <- fread(files$crossfluid)
cfs <- fread(files$crossfluid_summary)
cf[, Contrast := factor(contrast, levels = contrast_levels, labels = contrast_labels)]
cf[, CSF_sig := is.finite(CSF_BH_FDR) & CSF_BH_FDR < .05]
cf[, Plasma_sig := is.finite(Plasma_BH_FDR) & Plasma_BH_FDR < .05]
cf[, Class := fifelse(!CSF_sig & !Plasma_sig, "Neither fluid",
               fifelse(CSF_sig & !Plasma_sig, "CSF only",
               fifelse(!CSF_sig & Plasma_sig, "Plasma only",
               fifelse(sign(CSF_log2FC) == sign(Plasma_log2FC), "Both, concordant", "Both, discordant"))))]
cf_cols <- c("Neither fluid" = "#D0D0D0", "CSF only" = "#0072B2", "Plasma only" = "#E69F00",
             "Both, concordant" = "#6A3D9A", "Both, discordant" = "#D55E00")
cf[, Class := factor(Class, levels = names(cf_cols))]
lim <- ceiling(max(abs(c(cf$CSF_log2FC, cf$Plasma_log2FC)), na.rm = TRUE) * 10) / 10
principal <- c("DDC", "PRL", "ITGB2", "RBP4", "AMBP")

cross_one <- function(ct) {
  d <- cf[contrast == ct]
  sm <- cfs[contrast == ct]
  lab <- d[Assay %chin% principal & (CSF_sig | Plasma_sig)]
  note <- sprintf("%s assays\nr = %.3f\n%.1f%% direction concordant", comma(sm$common_eligible_assays), sm$Pearson_log2FC, sm$same_direction_percent)
  nudges <- ifelse(lab$Assay == "DDC" & ct == "LRRK2_PD_vs_Sporadic_PD", -.12, 0)
  ggplot(d, aes(CSF_log2FC, Plasma_log2FC)) +
    geom_abline(slope = 1, intercept = 0, colour = "#B8B8B8", linewidth = .55) +
    geom_hline(yintercept = 0, linetype = "dotted", colour = "#888888", linewidth = .45) +
    geom_vline(xintercept = 0, linetype = "dotted", colour = "#888888", linewidth = .45) +
    geom_point(aes(fill = Class), shape = 21, colour = "white", stroke = .2, size = 1.8, alpha = .9) +
    annotate("label", x = -lim + .07 * 2 * lim, y = lim - .05 * 2 * lim, label = note,
             hjust = 0, vjust = 1, size = 2.35, family = font_family,
             fill = alpha("white", .88), colour = "#333333") +
    geom_text_repel(data = lab, aes(label = Assay), seed = 314, size = 2.7, family = font_family,
                    nudge_y = nudges, min.segment.length = 0, box.padding = .25, point.padding = .15, max.overlaps = Inf) +
    scale_fill_manual(values = cf_cols, breaks = names(cf_cols), limits = names(cf_cols), drop = FALSE, name = NULL) +
    coord_fixed(xlim = c(-lim, lim), ylim = c(-lim, lim), expand = FALSE) +
    labs(title = contrast_labels[match(ct, contrast_levels)], x = expression("CSF effect, "~log[2]~"fold change"),
         y = expression("Plasma effect, "~log[2]~"fold change")) + theme_pub(8) +
    theme(legend.position = "bottom", plot.title = element_text(hjust = .5, size = 8.4))
}

plots6 <- Map(function(z, tg) {
  cross_one(z) + labs(tag = tg) +
    theme(legend.position = "none", plot.tag = element_text(face = "bold", size = 11),
          plot.tag.position = c(-.08, 1.04))
}, contrast_levels, LETTERS[1:4])
main6 <- wrap_plots(plots6, ncol = 2)
legend6 <- data.table(Class = factor(names(cf_cols), levels = names(cf_cols)), x = 1:5, y = 1)
legend6[, Label := c("Neither fluid", "CSF only", "Plasma only", "Both, concordant", "Both, discordant")]
legend_plot6 <- ggplot(legend6, aes(x, y)) +
  geom_point(aes(fill = Class), shape = 21, size = 2.3, colour = "white", stroke = .2) +
  geom_text(aes(label = Label), nudge_x = .11, hjust = 0, size = 2.8, family = font_family) +
  scale_fill_manual(values = cf_cols, guide = "none") +
  scale_x_continuous(limits = c(.9, 5.85)) + coord_cartesian(ylim = c(.7, 1.3), clip = "off") +
  theme_void(base_family = font_family) + theme(plot.background = element_rect(fill = "white", colour = NA))
fig6 <- main6 / wrap_elements(legend_plot6) + plot_layout(heights = c(1, .055)) +
  plot_annotation(title = "Cross-fluid concordance of LRRK2-associated proteomic effects",
                  theme = theme(plot.title = element_text(face = "bold", hjust = .5,
                                                          family = font_family, size = 11)))
save_png(fig6, "Supplementary_Figure_6_Crossfluid_effect_concordance.png", 180, 174)
