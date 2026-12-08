# Figures from the simulation results: Fig. 1 (figure_2x2.png), Fig. S1
# (beast_figs_supplemental.png) and Fig. S2 (figCombined_supp.png).
#
# Usage: Rscript makePanelFigure.R [RESULTS_DIR] [OUT_DIR]
#
# RESULTS_DIR (default ./tree_conf) holds one directory per condition, each the SIM_DIR of a
# run (or a link to it):
#   mid        configs/paper_mid.conf      single sample, age 0.001  (Fig. 1A/B, S1A/B, S2 F-J)
#   old        configs/paper_old.conf      single sample, age 0.01   (S2 P-T)
#   young      configs/paper_young.conf    single sample, age 0.0001 (S2 A-E; 10,000 reads)
#   mid_multi  configs/paper_mixed.conf    mixed sample (three lineages), age 0.001
#              (+ paper_mixed_beast.conf)  (Fig. 1C/D, S1C, S2 K-O)
# e.g.  mkdir tree_conf && ln -s ../results/tree_conf_mid/125000/param_1 tree_conf/mid
#
# Needs: ggplot2, patchwork, dplyr, tidyr, ggtext.

args <- commandArgs(trailingOnly = TRUE)
results_dir <- if (length(args) >= 1) args[1] else "./tree_conf"
out_dir     <- if (length(args) >= 2) args[2] else "."
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

library(ggplot2)
library(patchwork)
library(dplyr)
library(tidyr)
library(ggtext)

# make_panel() builds a single histogram panel ready for patchwork assembly.
#
# Parameters:
#   data_path   - path to CSV file
#   panel_label - letter for top-left corner (e.g. "A", "B")
#   is_beast    - if TRUE, converts age via: age * -1 * clock.rate
#   true_age    - reference age for vertical line and RMSE calculation
#   x_label     - x-axis label (default "Age")
#   n_sig       - significant figures for Mean/RMSE display (default 4)
#   xlim_range      - optional c(min, max) to control x-axis; NULL = auto
#   stats_box_width - width of the Mean/RMSE box as a fraction of plot width (default 0.32)
#   bins            - number of histogram bins; bin width is based on the full data
#                      range regardless of xlim_range, so raise this if bars look
#                      chunky after zooming (default 30). Ignored if bin_width is set.
#   bin_width       - optional explicit bin width in data units, anchored to a
#                      multiple-of-bin_width grid starting at 0. Pass the same
#                      bin_width to multiple panels to make their bars line up
#                      and match in width (e.g. across two rows of a figure).
make_panel <- function(data_path,
                       panel_label,
                       is_beast,
                       true_age,
                       x_label         = "Age",
                       n_sig           = 4,
                       xlim_range      = NULL,
                       stats_box_width = 0.32,
                       bins            = 30,
                       bin_width       = NULL) {

  data <- read.csv(data_path, header = TRUE)

  if (is_beast) {
    data$age_val <- as.numeric(data$age * -1 * data$clock.rate)
  } else {
    data$age_val <- as.numeric(data$age)
  }

  mean_val  <- mean(data$age_val, na.rm = TRUE)
  data_rmse <- sqrt(mean((true_age - data$age_val)^2, na.rm = TRUE))
  stats_label <- paste0("Mean: ", signif(mean_val, n_sig),
                        "<br>RMSE: ", signif(data_rmse, n_sig))

  # Precompute bins and drop empty ones so no flat zero-count line is drawn
  # across gaps (geom_histogram always renders every bin in its range, even
  # zero-height ones, whose top/bottom border edges overlap into a visible line).
  rng <- range(data$age_val, na.rm = TRUE)
  if (is.null(bin_width)) {
    breaks    <- seq(rng[1], rng[2], length.out = bins + 1)
    bin_width <- diff(breaks)[1]
  } else {
    # Anchor to a grid of multiples of bin_width from 0 so panels sharing the
    # same bin_width have aligned bin edges, not just matching widths.
    breaks <- seq(floor(rng[1] / bin_width) * bin_width,
                  ceiling(rng[2] / bin_width) * bin_width,
                  by = bin_width)
  }
  h       <- hist(data$age_val, breaks = breaks, plot = FALSE, include.lowest = TRUE)
  hist_df <- data.frame(x = h$mids, count = h$counts)
  hist_df <- hist_df[hist_df$count > 0, ]

  p <- ggplot(hist_df, aes(x = x, y = count)) +
    geom_col(color = "#56B4E9", fill = "#56B4E9", width = bin_width) +
    theme_classic() +
    geom_vline(xintercept = true_age, linetype = "dotted",
               color = "#D55E00", linewidth = 2) +
    # Panel letter — top-left inside plot area
    annotate("text",
             x = -Inf, y = Inf,
             label = panel_label,
             hjust = -0.3, vjust = 1.5,
             size = 7, fontface = "bold") +
    # Mean/RMSE box — top-right inside plot area
    # halign=0 left-justifies text within the box; hjust=1 anchors box to right edge
    geom_textbox(
      data = data.frame(x = Inf, y = Inf, label = stats_label),
      aes(x = x, y = y, label = label),
      hjust = 1, vjust = 1, halign = 0,
      size = 4.5, fontface = "bold",
      fill = "white", box.colour = "black", box.size = 0.6,
      box.padding = unit(0.4, "lines"),
      width = unit(stats_box_width, "npc"),
      inherit.aes = FALSE) +
    theme(
      axis.text  = element_text(size = 12),
      axis.title = element_text(size = 14, face = "bold")
    ) +
    xlab(x_label) +
    ylab("Count")

  # Zooms the view without dropping/rebinning data (unlike xlim(), which
  # filters rows before stats are computed and triggers "Removed N rows").
  p <- p + coord_cartesian(xlim = xlim_range)

  return(p)
}

# make_panel_separate() builds a multi-sample overlaid histogram panel.
# Each age column is converted via age * -1 * clock.rate (beast conversion).
#
# Parameters:
#   data_path     - path to CSV file
#   panel_label   - letter for top-left corner (e.g. "E")
#   true_age      - reference age for vertical line and RMSE calculation
#   age_cols      - character vector of raw age column names, e.g. c("age_0", "age_1", "age_21")
#   sample_labels - display labels for legend, same length as age_cols
#   x_label       - x-axis label (default "Age")
#   n_sig         - significant figures for stats display (default 4)
#   xlim_range      - optional c(min, max) to control x-axis; NULL = auto
#   stats_box_width - width of the Mean/RMSE box as a fraction of plot width (default 0.58)
#   bins            - number of histogram bins; bin width is based on the full data
#                      range regardless of xlim_range, so raise this if bars look
#                      chunky after zooming (default 30). Ignored if bin_width is set.
#   bin_width       - optional explicit bin width in data units, anchored to a
#                      multiple-of-bin_width grid starting at 0. Pass the same
#                      bin_width to multiple panels to make their bars line up
#                      and match in width (e.g. across two rows of a figure).
make_panel_separate <- function(data_path,
                                panel_label,
                                true_age,
                                age_cols,
                                sample_labels,
                                x_label         = "Age",
                                n_sig           = 4,
                                xlim_range      = NULL,
                                stats_box_width = 0.58,
                                bins            = 30,
                                bin_width       = NULL) {
  data <- read.csv(data_path, header = TRUE)
  # Convert each age column and compute stats
  stats_lines <- mapply(function(col, lbl) {
    vals <- as.numeric(data[[col]] * -1 * data$clock.rate)
    m    <- mean(vals, na.rm = TRUE)
    r    <- sqrt(mean((true_age - vals)^2, na.rm = TRUE))
    paste0(lbl, ": Mean ", signif(m, n_sig), ", RMSE ", signif(r, n_sig))
  }, age_cols, sample_labels, SIMPLIFY = TRUE)
  stats_label <- paste(stats_lines, collapse = "<br>")
  # Reshape to long format for plotting
  convert_cols <- paste0(age_cols, "_val")
  for (i in seq_along(age_cols)) {
    data[[convert_cols[i]]] <- as.numeric(data[[age_cols[i]]] * -1 * data$clock.rate)
  }
  data_long <- data %>%
    select(all_of(convert_cols)) %>%
    pivot_longer(cols = everything(), names_to = "sample", values_to = "age_val") %>%
    mutate(sample = factor(sample,
                           levels = convert_cols,
                           labels = sample_labels))
  # Okabe-Ito: sky-blue / bluish-green / reddish-purple (CVD-safe categorical set)
  panel_colors <- c("#56B4E9", "#009E73", "#CC79A7")
  names(panel_colors) <- sample_labels
  # Precompute bins per sample on shared breaks. Zero-count bins are KEPT so the
  # step outline returns to baseline and does not connect diagonally across gaps.
  rng <- range(data_long$age_val, na.rm = TRUE)
  if (is.null(bin_width)) {
    breaks    <- seq(rng[1], rng[2], length.out = bins + 1)
    bin_width <- diff(breaks)[1]
  } else {
    # Anchor to a grid of multiples of bin_width from 0 so panels sharing the
    # same bin_width have aligned bin edges, not just matching widths.
    breaks <- seq(floor(rng[1] / bin_width) * bin_width,
                  ceiling(rng[2] / bin_width) * bin_width,
                  by = bin_width)
  }
  hist_df <- data_long %>%
    group_by(sample) %>%
    group_modify(~ {
      h <- hist(.x$age_val, breaks = breaks, plot = FALSE, include.lowest = TRUE)
      data.frame(x = h$mids, count = h$counts)
    }) %>%
    ungroup()
  p <- ggplot(hist_df, aes(x = x, y = count, colour = sample)) +
    # Outlined (step) histograms: transitions fall at bin edges (midpoints
    # between bin centres), so each sample reads as a traced silhouette that
    # overlaps cleanly instead of muddy translucent fills.
    geom_step(direction = "mid", linewidth = 0.9) +
    scale_colour_manual(values = panel_colors) +
    theme_classic() +
    geom_vline(xintercept = true_age, linetype = "dotted",
               color = "#D55E00", linewidth = 2) +
    # Panel letter — top-left inside plot area
    annotate("text",
             x = -Inf, y = Inf,
             label = panel_label,
             hjust = -0.3, vjust = 1.5,
             size = 7, fontface = "bold") +
    # Per-sample Mean/RMSE box — top-right inside plot area
    geom_textbox(
      data = data.frame(x = Inf, y = Inf, label = stats_label),
      aes(x = x, y = y, label = label),
      hjust = 1, vjust = 1, halign = 0,
      size = 3.5, fontface = "bold",
      fill = "white", box.colour = "black", box.size = 0.6,
      box.padding = unit(0.4, "lines"),
      width = unit(stats_box_width, "npc"),
      inherit.aes = FALSE) +
    theme(
      axis.text        = element_text(size = 16),
      axis.title       = element_text(size = 16, face = "bold"),
      legend.title     = element_text(size = 14, face = "bold"),
      legend.text      = element_text(size = 12)
    ) +
    xlab(x_label) +
    ylab("Count") +
    labs(colour = "Sample")
  p <- p + coord_cartesian(xlim = xlim_range)
  return(p)
}

# ---------------------------------------------------------------------------
# 2x2 figure
# ---------------------------------------------------------------------------

pA <- make_panel(
  data_path   = file.path(results_dir, "mid/beast/deamin_mask_15_seqError.csv"),
  panel_label = "A",
  is_beast    = TRUE,
  true_age    = 0.001,
  stats_box_width = 0.265,
  xlim_range = c(0, 0.00197),
bin_width = 0.000075
)

pB <- make_panel(
  data_path   = file.path(results_dir, "mid/age_estimates_50_1000_tronko_deamin_seqError_errorCorrection_mask_15.txt"),
  panel_label = "B",
  is_beast    = FALSE,
  true_age    = 0.001,
stats_box_width = 0.265,
  xlim_range = c(0, 0.00197),
bin_width = 0.000075
)

pC <- make_panel(
  data_path   = file.path(results_dir, "mid_multi/beast_deamin_mask_15_seqError.csv"),
  panel_label = "C",
  is_beast    = TRUE,
  true_age    = 0.001,
stats_box_width = 0.235,
  xlim_range = c(0, 0.019),
bin_width = 0.00025
)

pD <- make_panel(
  data_path   = file.path(results_dir, "mid_multi/age_estimates_50_1000_tronko_deamin_seqError_errorCorrection_mask_15.txt"),
  panel_label = "D",
  is_beast    = FALSE,
  true_age    = 0.001,
stats_box_width = 0.265,
  xlim_range = c(0, 0.018),
bin_width = 0.00025
)

fig_2x2 <- (pA | pB) / (pC | pD)
ggsave(file.path(out_dir, "figure_2x2.png"), fig_2x2, width = 14, height = 10)

# BEAST supplemental figs
pBFull <- make_panel(file.path(results_dir, "mid/beast/fullLength.csv"), panel_label = "A", is_beast = TRUE, true_age = 0.001, stats_box_width = 0.275)
pBFull_Fra <- make_panel(file.path(results_dir, "mid/beast/trueSequence.csv"), panel_label = "B", is_beast = TRUE, true_age = 0.001, stats_box_width = 0.275)
pB_sep <- make_panel_separate(
  data_path     = file.path(results_dir, "mid_multi/deamin_mask_15_seqError_separate.csv"),
  panel_label   = "C",
  true_age      = 0.001,
  age_cols      = c("age_0", "age_1", "age_21"),
  sample_labels = c("Sample 1", "Sample 2", "Sample 3"),
  stats_box_width = 0.53
  # xlim_range  = c(0, 0.002)
)

fig_beast_supp <- (pBFull | pBFull_Fra | pB_sep)
ggsave(file.path(out_dir, "beast_figs_supplemental.png"), fig_beast_supp, width = 21, height = 7)

# 0.001 Supplemental
pA_full <- make_panel(
  data_path   = file.path(results_dir, "mid/age_estimates_full.txt"),
  panel_label = "F",
  is_beast    = FALSE,
  true_age    = 0.001,
  stats_box_width = 0.29
  # xlim_range = c(0, 0.002)
)

pA_short <-  make_panel(
  data_path   = file.path(results_dir, "mid/age_estimates_50_1000_noReassign.txt"),
  panel_label = "G",
  is_beast    = FALSE,
  true_age    = 0.001,
  stats_box_width = 0.29
  # xlim_range = c(0, 0.002)
)

pA_tronko <- make_panel(
  data_path   = file.path(results_dir, "mid/age_estimates_50_1000_tronko.txt"),
  panel_label = "H",
  is_beast    = FALSE,
  true_age    = 0.001,
  stats_box_width = 0.29
  # xlim_range = c(0, 0.002)
)


pA_damageNoCorrection <- make_panel(
  data_path   = file.path(results_dir, "mid/age_estimates_50_1000_tronko_deamin_seqError_errorCorrection_noMask.txt"),
  panel_label = "I",
  is_beast    = FALSE,
  true_age    = 0.001,
  stats_box_width = 0.29,
  bin_width = 0.00003
  # xlim_range = c(0, 0.002)
)

pA_damage_Mask <- make_panel(
  data_path   = file.path(results_dir, "mid/age_estimates_50_1000_tronko_deamin_seqError_errorCorrection_mask_15.txt"),
  panel_label = "J",
  is_beast    = FALSE,
  true_age    = 0.001,
stats_box_width = 0.29
  # xlim_range = c(0, 0.002)
)

# 0.01 Supplemental
pB_full <-     make_panel(
   data_path   = file.path(results_dir, "old/age_estimates_full.txt"),
   panel_label = "P",
   is_beast    = FALSE,
   true_age    = 0.01,
   stats_box_width = 0.29
   # xlim_range = c(0, 0.002)
 )

pB_short <-  make_panel(
  data_path   = file.path(results_dir, "old/age_estimates_50_1000_noReassign.txt"),
  panel_label = "Q",
  is_beast    = FALSE,
  true_age    = 0.01,
  stats_box_width = 0.29
  # xlim_range = c(0, 0.002)
)

pB_tronko <- make_panel(
  data_path   = file.path(results_dir, "old/age_estimates_50_1000_tronko.txt"),
  panel_label = "R",
  is_beast    = FALSE,
  true_age    = 0.01,
  stats_box_width = 0.29
  # xlim_range = c(0, 0.002)
)


pB_damageNoCorrection <- make_panel(
  data_path   = file.path(results_dir, "old/age_estimates_50_1000_tronko_deamin_seqError_errorCorrection_noMask.txt"),
  panel_label = "S",
  is_beast    = FALSE,
  true_age    = 0.01,
  stats_box_width = 0.29,
  bin_width = 0.0003
  # xlim_range = c(0, 0.002)
)

pB_damage_Mask <- make_panel(
  data_path   = file.path(results_dir, "old/age_estimates_50_1000_tronko_deamin_seqError_errorCorrection_mask_15.txt"),
  panel_label = "T",
  is_beast    = FALSE,
  true_age    = 0.01,
stats_box_width = 0.29
  # xlim_range = c(0, 0.002)
)

# 0.0001 Supplemental
pC_full <-      make_panel(
   data_path   = file.path(results_dir, "young/age_estimates_full.txt"),
   panel_label = "A",
   is_beast    = FALSE,
   true_age    = 0.0001,
   stats_box_width = 0.29
   # xlim_range = c(0, 0.002)
 )

pC_short <-  make_panel(
  data_path   = file.path(results_dir, "young/age_estimates_50_10000_noReassign.txt"),
  panel_label = "B",
  is_beast    = FALSE,
  true_age    = 0.0001,
  stats_box_width = 0.29
  # xlim_range = c(0, 0.002)
)

pC_tronko <- make_panel(
  data_path   = file.path(results_dir, "young/age_estimates_50_10000_tronko.txt"),
  panel_label = "C",
  is_beast    = FALSE,
  true_age    = 0.0001,
  stats_box_width = 0.29
  # xlim_range = c(0, 0.002)
)


pC_damageNoCorrection <- make_panel(
  data_path   = file.path(results_dir, "young/age_estimates_50_10000_tronko_deamin_seqError_errorCorrection_noMask.txt"),
  panel_label = "D",
  is_beast    = FALSE,
  true_age    = 0.0001,
  stats_box_width = 0.29,
  bin_width = 0.000003
  # xlim_range = c(0, 0.002)
)

pC_damage_Mask <- make_panel(
  data_path   = file.path(results_dir, "young/age_estimates_50_10000_tronko_deamin_seqError_errorCorrection_mask_15.txt"),
  panel_label = "E",
  is_beast    = FALSE,
  true_age    = 0.0001,
stats_box_width = 0.29
  # xlim_range = c(0, 0.002)
)

# 0.001 Mixed Supplemental
pD_full <- make_panel(
   data_path   = file.path(results_dir, "mid_multi/age_estimates_full.txt"),
   panel_label = "K",
   is_beast    = FALSE,
   true_age    = 0.001,
   stats_box_width = 0.29
   # xlim_range = c(0, 0.002)
 )

pD_short <-  make_panel(
  data_path   = file.path(results_dir, "mid_multi/age_estimates_50_1000_noReassign.txt"),
  panel_label = "L",
  is_beast    = FALSE,
  true_age    = 0.001,
  stats_box_width = 0.29
  # xlim_range = c(0, 0.002)
)

pD_tronko <- make_panel(
  data_path   = file.path(results_dir, "mid_multi/age_estimates_50_1000_tronko.txt"),
  panel_label = "M",
  is_beast    = FALSE,
  true_age    = 0.001,
  stats_box_width = 0.29
  # xlim_range = c(0, 0.002)
)


pD_damageNoCorrection <- make_panel(
  data_path   = file.path(results_dir, "mid_multi/age_estimates_50_1000_tronko_deamin_seqError_errorCorrection_noMask.txt"),
  panel_label = "N",
  is_beast    = FALSE,
  true_age    = 0.001,
  stats_box_width = 0.29,
  bin_width = 0.00003
  # xlim_range = c(0, 0.002)
)

pD_damage_Mask <- make_panel(
  data_path   = file.path(results_dir, "mid_multi/age_estimates_50_1000_tronko_deamin_seqError_errorCorrection_mask_15.txt"),
  panel_label = "O",
  is_beast    = FALSE,
  true_age    = 0.001,
stats_box_width = 0.29
  # xlim_range = c(0, 0.002)
)


figCombined_supp <- (pC_full | pC_short | pC_tronko | pC_damageNoCorrection | pC_damage_Mask) / (pA_full | pA_short | pA_tronko | pA_damageNoCorrection | pA_damage_Mask) / (pD_full | pD_short | pD_tronko | pD_damageNoCorrection | pD_damage_Mask) / (pB_full | pB_short | pB_tronko | pB_damageNoCorrection | pB_damage_Mask)

# figCombined_supp

ggsave(file.path(out_dir, "figCombined_supp.png"), figCombined_supp, width = 21, height = 14)
