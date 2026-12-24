#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
  library(ragg)
})

set.seed(314)
root <- "work"
input_file <- "work/PROJECT314_COMPLETE_GBA_MATRIX_20260927/04_ALL_SIX_CONTRAST_RESULTS.csv"
output_file <- file.path(root, "PROJECT314_FINAL_SUPPLEMENTARY_FIGURES_20261021",
                         "Supplementary_Figure_3_GBA_volcano_plots.png")

dir.create(dirname(output_file), recursive=TRUE, showWarnings=FALSE)

font_family <- "Arial"
col_high <- "#D55E00"
col_low <- "#0072B2"
col_ns <- "#BDBDBD"

gba <- fread(input_file)[as.logical(eligible) & is.finite(log2FC) & is.finite(raw_P)]
gba[, Status := fifelse(BH_FDR < .05 & log2FC > 0, "Higher",
                        fifelse(BH_FDR < .05 & log2FC < 0, "Lower", "Not significant"))]
gba[, neglogP := -log10(pmax(raw_P, .Machine$double.xmin))]

gba_titles <- c(
  "CSF|GBA_PD_vs_Healthy_Control" = "CSF: GBA-PD vs Healthy controls",
  "CSF|GBA_PD_vs_Sporadic_PD" = "CSF: GBA-PD vs Sporadic PD",
  "CSF|LRRK2_PD_vs_GBA_PD" = "CSF: LRRK2-PD vs GBA-PD",
  "Plasma|GBA_PD_vs_Healthy_Control" = "Plasma: GBA-PD vs Healthy controls",
  "Plasma|GBA_PD_vs_Sporadic_PD" = "Plasma: GBA-PD vs Sporadic PD",
  "Plasma|LRRK2_PD_vs_GBA_PD" = "Plasma: LRRK2-PD vs GBA-PD"
)
xmax <- ceiling(max(abs(gba$log2FC), na.rm = TRUE) * 10) / 10

volcano_one <- function(fl, ct) {
  d <- gba[fluid == fl & contrast == ct]
  sig <- d[BH_FDR < .05][order(BH_FDR, -abs(log2FC))]
  labs <- if (nrow(sig) <= 8) sig else sig[1:8]
  forced <- d[BH_FDR < .05 & Assay %chin% c("DDC", "ITGB2", "GPX1")]
  labs <- unique(rbind(labs, forced), by = "OlinkID")
  if (nrow(labs) > 8) {
    keep_forced <- labs[Assay %chin% c("DDC", "ITGB2", "GPX1")]
    labs <- unique(rbind(keep_forced,
                         labs[!OlinkID %chin% keep_forced$OlinkID][1:max(0, 8 - nrow(keep_forced))]),
                   by = "OlinkID")
  }

  ggplot() +
    geom_point(data = d[Status == "Not significant"], aes(log2FC, neglogP, colour = Status),
               size = 1.6, alpha = .75) +
    geom_point(data = d[Status != "Not significant"], aes(log2FC, neglogP, colour = Status),
               size = 1.6, alpha = .75) +
    geom_vline(xintercept = 0, linetype = "dotted", colour = "#A8A8A8", linewidth = .45) +
    geom_text_repel(data = labs, aes(log2FC, neglogP, label = Assay), seed = 314,
                    size = 2.7, family = font_family, box.padding = .18,
                    point.padding = .12, min.segment.length = Inf,
                    segment.color = NA, max.overlaps = Inf, force = 1,
                    max.iter = 5000, direction = "both") +
    scale_colour_manual(values = c("Higher" = col_high, "Lower" = col_low,
                                   "Not significant" = col_ns), guide = "none") +
    scale_x_continuous(limits = c(-xmax, xmax), expand = expansion(mult = c(.02, .02))) +
    scale_y_continuous(expand = expansion(mult = c(.01, .12))) +
    labs(title = gba_titles[paste(fl, ct, sep = "|")],
         x = expression(log[2]~fold~change), y = expression(-log[10](italic(P)))) +
    theme_classic(base_size = 8.5, base_family = font_family) +
    theme(
      plot.background = element_rect(fill = "white", colour = NA),
      panel.background = element_rect(fill = "white", colour = NA),
      plot.title = element_text(face = "bold", size = 8.8, hjust = 0),
      axis.title = element_text(colour = "black"),
      axis.text = element_text(colour = "black"),
      legend.position = "none",
      plot.margin = margin(24, 7, 6, 10)
    )
}

plots <- list(
  volcano_one("CSF", "GBA_PD_vs_Healthy_Control"),
  volcano_one("CSF", "GBA_PD_vs_Sporadic_PD"),
  volcano_one("CSF", "LRRK2_PD_vs_GBA_PD"),
  volcano_one("Plasma", "GBA_PD_vs_Healthy_Control"),
  volcano_one("Plasma", "GBA_PD_vs_Sporadic_PD"),
  volcano_one("Plasma", "LRRK2_PD_vs_GBA_PD")
)

plots <- Map(function(p, tag) {
  p + labs(tag = tag) +
    theme(plot.tag = element_text(face = "bold", size = 11, family = font_family),
          plot.tag.position = c(.005, 1.115))
}, plots, LETTERS[1:6])

top_row <- wrap_plots(plots[1:3], ncol = 3)
bottom_row <- wrap_plots(plots[4:6], ncol = 3)
figure <- top_row / plot_spacer() / bottom_row + plot_layout(heights = c(1, .12, 1))

ragg::agg_png(output_file, width = 180, height = 132, units = "mm",
              res = 300, background = "white")
print(figure)
dev.off()
cat(output_file, "\n")
