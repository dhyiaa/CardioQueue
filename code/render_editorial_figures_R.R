#!/usr/bin/env Rscript
# Render Main Figures 1-6 for the CardioQueue editorial candidate in R (ggplot2 + patchwork).
# Strictly reads frozen TSVs in main_cardioqueue/tables/; no titles or footnotes on plots (AGENTS.md).

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(grid)
  library(ragg)
  library(svglite)
})

ROOT <- normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1])), ".."))
TDIR <- file.path(ROOT, "tables")
FDIR <- file.path(ROOT, "revision_review", "editorial", "figures")
dir.create(FDIR, recursive = TRUE, showWarnings = FALSE)

# Muted human-curated journal palette (no default ggplot2/matplotlib colors)
COL_CQ   <- "#1f3548"  # deep slate navy
COL_CF   <- "#a65a17"  # burnt ochre
COL_GCF  <- "#1d7874"  # muted teal
COL_PLP  <- "#b84a27"  # terracotta
COL_BLB  <- "#3f6f97"  # steel blue
COL_VUS  <- "#dcd7ce"  # warm stone
COL_OTH  <- "#a8a298"  # muted taupe
COL_ROB  <- "#5d4a75"  # muted plum
COL_GRID <- "#e6e8eb"

theme_cq <- function(base_size = 8.5) {
  theme_classic(base_size = base_size, base_family = "Helvetica") +
    theme(
      axis.line = element_line(colour = "#2c343c", linewidth = 0.45),
      axis.ticks = element_line(colour = "#2c343c", linewidth = 0.4),
      axis.text = element_text(colour = "#1f252b", size = base_size - 0.5),
      axis.title = element_text(colour = "#1f252b", size = base_size),
      panel.grid.major = element_line(colour = COL_GRID, linewidth = 0.3),
      panel.grid.minor = element_blank(),
      legend.background = element_blank(),
      legend.key = element_blank(),
      legend.text = element_text(size = base_size - 0.5, colour = "#1f252b"),
      legend.title = element_blank(),
      plot.margin = margin(4, 6, 4, 4)
    )
}

save_fig <- function(plot_obj, stem, w_mm, h_mm) {
  w_in <- w_mm / 25.4
  h_in <- h_mm / 25.4
  # PDF (vector)
  ggsave(file.path(FDIR, paste0(stem, ".pdf")), plot_obj, width = w_in, height = h_in, device = pdf, useDingbats = FALSE)
  # SVG (editable vector)
  ggsave(file.path(FDIR, paste0(stem, ".svg")), plot_obj, width = w_in, height = h_in, device = svglite::svglite)
  # PNG (600 dpi)
  ggsave(file.path(FDIR, paste0(stem, ".png")), plot_obj, width = w_in, height = h_in, dpi = 600, device = ragg::agg_png, bg = "white")
  cat(sprintf("Saved %s (%.0f x %.0f mm)\n", stem, w_mm, h_mm))
}

# ==============================================================================
# FIGURE 1: Methodology & Eligibility Schematic
# ==============================================================================
build_fig1 <- function() {
  elig <- read.delim(file.path(TDIR, "Table_S76_eligibility_flow.tsv"))
  lanes <- data.frame(
    xmin = c(0.3, 0.3, 0.3, 0.3),
    xmax = c(99.7, 99.7, 99.7, 99.7),
    ymin = c(75.5, 42.0, 21.5, 1.5),
    ymax = c(98.5, 65.5, 40.0, 19.5),
    fill = c("#f4f6f8", "#edf3f7", "#f5f1ea", "#f3f4f5"),
    col  = c("#cfd6de", "#b9cad8", "#d8ccb8", "#d2d5d9")
  )
  lane_labels <- data.frame(
    x = c(1.6, 1.6, 1.6, 1.6),
    y = c(96.0, 63.0, 37.5, 17.0),
    label = c(
      "ELIGIBILITY: January 2020 ClinVar panel VUS",
      "PATHWAY A (Leading): 2020 -> 2026 retrospective reassessment",
      "PATHWAY B (Supporting): 775-allele classified benchmark",
      "PATHWAY C (Supporting): Frozen January 2024 queue"
    ),
    col = c("#3b4956", COL_CQ, "#6e471b", "#4e565e")
  )
  boxes <- data.frame(
    xmin = c( 2, 27, 52, 77,   18,    2, 31, 61,   2, 31, 61,   2, 31, 61),
    xmax = c(23, 48, 73, 98,   82,   26, 56, 98,  26, 56, 98,  26, 56, 98),
    ymin = c(78, 78, 78, 78,  67.5,  45, 45, 45,  24, 24, 24,   4,  4,  4),
    ymax = c(93, 93, 93, 93,  73.5,  60, 60, 60,  35, 35, 35,  14.5, 14.5, 14.5),
    fill = c(rep("white", 4), "#f9fafb", rep("white", 9)),
    border = c(rep("#4a5866", 4), "#7b8794", rep(COL_CQ, 3), rep("#8c5e2a", 3), rep("#656e77", 3)),
    label = c(
      sprintf("%s\nPanel VUS", format(elig$remaining[1], big.mark=",")),
      sprintf("%s\nCoordinate link\n(%s excluded)", format(elig$remaining[3], big.mark=","), format(elig$excluded[3], big.mark=",")),
      sprintf("%s\nLater matrix\n(%s excluded)", format(elig$remaining[4], big.mark=","), format(elig$excluded[4], big.mark=",")),
      sprintf("%s\nIncluded queue\n(%s excluded)", format(elig$remaining[6], big.mark=","), format(elig$excluded[6], big.mark=",")),
      "226 later-generated annotations (consequence, frequency, conservation, context, AlphaGenome)",
      "January 2020\nB/LB & P/LP labels\n(equal weights)",
      "2020-label fit\nTrain: 9,559\nVal: 1,688",
      "Complete queue: 7,699 (170 P/LP, 279 B/LB,\n6,934 still VUS, 316 other/unavailable)\nResolved subset: 449 binary resolutions",
      "Classified alleles\n(1,233 quarantined)",
      "Benchmark fit\nTrain: 35,796\nVal: 6,317",
      "775 benchmark alleles (436 P/LP, 339 B/LB)\nInformed 226-input architecture selection",
      "January 2024\nB/LB & P/LP labels\n(weighted)",
      "Frozen 2024 fit\nTrain: 23,851\nVal: 4,210",
      "25,481 baseline VUS\n146 P/LP, 309 B/LB, 24,879 still VUS, 147 other"
    )
  )
  arrows_df <- data.frame(
    x    = c(23.2, 48.2, 73.2,  26.2, 56.2,  26.2, 56.2,  26.2, 56.2),
    xend = c(26.8, 51.8, 76.8,  30.8, 60.8,  30.8, 60.8,  30.8, 60.8),
    y    = c(85.5, 85.5, 85.5,  52.5, 52.5,  29.5, 29.5,   9.25, 9.25),
    yend = c(85.5, 85.5, 85.5,  52.5, 52.5,  29.5, 29.5,   9.25, 9.25)
  )
  p <- ggplot() +
    geom_rect(data = lanes, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
              fill = lanes$fill, colour = lanes$col, linewidth = 0.35) +
    geom_text(data = lane_labels, aes(x = x, y = y, label = label),
              hjust = 0, vjust = 1, size = 2.65, fontface = "bold", colour = lane_labels$col, family = "Helvetica") +
    geom_rect(data = boxes, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
              fill = boxes$fill, colour = boxes$border, linewidth = 0.5) +
    geom_text(data = boxes, aes(x = (xmin + xmax) / 2, y = (ymin + ymax) / 2, label = label),
              size = 2.45, lineheight = 1.12, colour = "#1a2026", family = "Helvetica") +
    geom_segment(data = arrows_df, aes(x = x, y = y, xend = xend, yend = yend),
                 arrow = arrow(length = unit(1.5, "mm"), type = "closed"),
                 colour = "#3b4956", linewidth = 0.45) +
    coord_cartesian(xlim = c(0, 100), ylim = c(0, 100), expand = FALSE) +
    theme_void() +
    theme(plot.margin = margin(2, 2, 2, 2))
  save_fig(p, "Figure_1_design_and_eligibility", 170, 155)
}

# ==============================================================================
# FIGURE 2: Complete 2020->2026 Queue Recovery
# ==============================================================================
build_fig2 <- function() {
  df <- read.delim(file.path(TDIR, "Table_S42_complete_comparator_curves.tsv"))
  df <- df[df$cohort == "historical_2020", ]
  df$method_label <- factor(
    df$method,
    levels = c("CardioQueue", "logistic_consequence_frequency", "logistic_gene_consequence_frequency"),
    labels = c("CardioQueue", "Consequence + frequency", "Gene + consequence + frequency")
  )
  df$pct_q <- df$queue_fraction * 100
  df$pct_r <- df$recovery * 100

  make_panel <- function(targ, max_x, anchor_x_pct, anchor_lbl, vjust_nudge, ylab_txt) {
    sub <- df[df$target == targ & df$pct_q <= max_x + 0.05, ]
    cq_pt <- sub[sub$method == "CardioQueue", ]
    ax_pt <- cq_pt[which.min(abs(cq_pt$pct_q - anchor_x_pct)), ]
    pts <- sub[ave(abs(sub$pct_q - anchor_x_pct), sub$method_label, FUN = min) == abs(sub$pct_q - anchor_x_pct), ]
    pts <- pts[!duplicated(pts$method_label), ]

    ggplot(sub, aes(x = pct_q, y = pct_r, colour = method_label, linetype = method_label)) +
      geom_segment(aes(x = 0, y = 0, xend = max_x, yend = max_x), inherit.aes = FALSE,
                   colour = "#8c96a0", linetype = "dotted", linewidth = 0.55) +
      geom_vline(xintercept = anchor_x_pct, colour = "#9aa3ad", linetype = "dashed", linewidth = 0.45) +
      geom_line(linewidth = 0.75) +
      geom_point(data = pts, shape = 21, fill = "white", size = 1.9, stroke = 0.85, show.legend = FALSE) +
      annotate("text", x = ax_pt$pct_q + ifelse(vjust_nudge > 0, -0.5, ifelse(max_x == 20, 0.7, -4.5)),
               y = ax_pt$pct_r + vjust_nudge,
               label = anchor_lbl, size = 2.6, fontface = "bold", colour = COL_CQ,
               hjust = ifelse(vjust_nudge < 0 & max_x == 20, 0, 1), family = "Helvetica") +
      scale_colour_manual(values = c("CardioQueue" = COL_CQ, "Consequence + frequency" = COL_CF, "Gene + consequence + frequency" = COL_GCF)) +
      scale_linetype_manual(values = c("CardioQueue" = "solid", "Consequence + frequency" = "dashed", "Gene + consequence + frequency" = "dotdash")) +
      coord_cartesian(xlim = c(0, max_x), ylim = c(0, 102), expand = FALSE) +
      labs(x = "Queue examined (%)", y = ylab_txt) +
      theme_cq(8.5)
  }

  pA <- make_panel("P", 20, 500 / 7699 * 100, "62/170", 13.0, "Later P/LP recovered (%)")
  pB <- make_panel("P", 100, 5000 / 7699 * 100, "166/170", -18.0, "Later P/LP recovered (%)")
  pC <- make_panel("B", 20, 500 / 7699 * 100, "177/279", -12.0, "Later B/LB recovered (%)")
  pD <- make_panel("B", 100, 5000 / 7699 * 100, "275/279", -12.0, "Later B/LB recovered (%)")

  comb <- (pA + pB) / (pC + pD) +
    plot_layout(guides = "collect") +
    plot_annotation(tag_levels = "A") &
    theme(legend.position = "top", legend.direction = "horizontal",
          plot.tag = element_text(face = "bold", size = 10, family = "Helvetica"))
  save_fig(comb, "Figure_2_complete_recovery", 170, 135)
}

# ==============================================================================
# FIGURE 3: Selected-List Composition, Yield & Molecular Breadth
# ==============================================================================
build_fig3 <- function() {
  comp <- read.delim(file.path(TDIR, "Table_S18_detailed_queue_composition.tsv"))
  comp <- subset(comp, method == "CardioQueue 226" & budget %in% c(500, 5000))
  comp$bar <- factor(
    paste0(ifelse(comp$direction == "high", "High score: ", "Low score: "),
           trimws(format(comp$budget, big.mark = ",", trim = TRUE))),
    levels = rev(c("High score: 500", "High score: 5,000", "Low score: 500", "Low score: 5,000"))
  )
  comp$outcome_lbl <- factor(
    comp$outcome,
    levels = rev(c("later_plp", "later_blb", "still_vus", "other_or_unavailable")),
    labels = rev(c("Later P/LP", "Later B/LB", "Still VUS", "Other / unavailable"))
  )

  pA <- ggplot(comp, aes(x = selected_pct, y = bar, fill = outcome_lbl)) +
    geom_col(width = 0.62, colour = "white", linewidth = 0.25) +
    scale_fill_manual(values = c("Later P/LP" = COL_PLP, "Later B/LB" = COL_BLB,
                                 "Still VUS" = COL_VUS, "Other / unavailable" = COL_OTH),
                      breaks = c("Later P/LP", "Later B/LB", "Still VUS", "Other / unavailable")) +
    coord_cartesian(xlim = c(0, 100), expand = FALSE) +
    labs(x = "Share of selected records (%)", y = NULL) +
    theme_cq(8.5) +
    theme(legend.position = "top", legend.direction = "horizontal", panel.grid.major.y = element_blank())

  # Panel B: P/LP yield curve
  crv <- read.delim(file.path(TDIR, "Table_S42_complete_comparator_curves.tsv"))
  crv <- crv[crv$cohort == "historical_2020" & crv$method == "CardioQueue" & crv$target == "P" & crv$queue_fraction > 0, ]
  crv$pct_q <- crv$queue_fraction * 100
  crv$yield_pct <- (crv$recovery * crv$target_total) / (crv$queue_fraction * crv$n) * 100
  pt500 <- crv[which.min(abs(crv$pct_q - 500 / 7699 * 100)), ]
  pt5000 <- crv[which.min(abs(crv$pct_q - 5000 / 7699 * 100)), ]
  base_rate <- 170 / 7699 * 100

  pB <- ggplot(crv, aes(x = pct_q, y = yield_pct)) +
    geom_hline(yintercept = base_rate, linetype = "dotted", colour = "#8c96a0", linewidth = 0.55) +
    geom_line(colour = COL_CQ, linewidth = 0.8) +
    geom_point(data = rbind(pt500, pt5000), shape = 21, fill = "white", colour = COL_CQ, size = 2.0, stroke = 0.9) +
    annotate("text", x = pt500$pct_q + 3, y = pt500$yield_pct + 0.8, label = "62/500", size = 2.5, hjust = 0, colour = COL_CQ) +
    annotate("text", x = pt5000$pct_q + 2, y = pt5000$yield_pct + 1.1, label = "166/5,000", size = 2.5, hjust = 0, colour = COL_CQ) +
    coord_cartesian(xlim = c(0, 100), ylim = c(0, 26), expand = FALSE) +
    labs(x = "Queue examined (%)", y = "Later P/LP / selected (%)") +
    theme_cq(8.5)

  # Panel C: Molecular breadth at 5,000
  subg <- read.delim(file.path(TDIR, "Table_S44_subgroup_metrics.tsv"))
  subg <- subset(subg, cohort == "historical_2020" & partition == "consequence_family" &
                   method == "CardioQueue" & target == "P")
  keep_groups <- c("missense", "frameshift_start_stop", "inframe_other_protein",
                   "canonical_splice", "noncoding", "synonymous_other_coding", "splice_region")
  nice_names <- c("Missense", "Frameshift / start / stop", "In-frame / other protein",
                  "Canonical splice", "Noncoding", "Synonymous / other coding", "Splice region")
  subg <- subg[match(keep_groups, subg$group), ]
  subg$label <- factor(nice_names, levels = rev(nice_names))
  subg$cnt_lbl <- paste0(subg$cq_global5000_contribution, "/", subg$target_total)

  pC <- ggplot(subg, aes(x = cq_global5000_contribution, y = label)) +
    geom_col(fill = COL_PLP, width = 0.6) +
    geom_text(aes(label = cnt_lbl), hjust = -0.15, size = 2.45, colour = "#1f252b") +
    scale_x_continuous(expand = c(0, 0), limits = c(0, 158)) +
    labs(x = "Later P/LP recovered at 5,000", y = NULL) +
    theme_cq(8.5) +
    theme(panel.grid.major.y = element_blank())

  comb <- pA / (pB + pC) +
    plot_layout(heights = c(1.0, 1.15)) +
    plot_annotation(tag_levels = "A") &
    theme(plot.tag = element_text(face = "bold", size = 10, family = "Helvetica"))
  save_fig(comb, "Figure_3_yield_and_breadth", 170, 145)
}

# ==============================================================================
# FIGURE 4: Paired Incremental Performance (Overall Main Message)
# ==============================================================================
build_fig4 <- function() {
  fam <- read.delim(file.path(TDIR, "Table_S50_simultaneous_families.tsv"))
  fam <- subset(fam, target %in% c("resolved", "P"))
  fam$comp_lbl <- factor(
    fam$comparator,
    levels = c("logistic_gene_consequence_frequency", "logistic_consequence_frequency"),
    labels = c("Gene + consequence\n+ frequency", "Consequence +\nfrequency")
  )
  fam$col <- ifelse(fam$comparator == "logistic_consequence_frequency", COL_CF, COL_GCF)

  make_forest <- function(sub, xlab_txt, fmt_fn, x_expand = 0.42) {
    sub$lbl <- fmt_fn(sub)
    xr <- max(sub$joint95_high) - min(c(0, sub$joint95_low))
    ggplot(sub, aes(x = difference, y = comp_lbl, colour = comparator, shape = comparator)) +
      geom_vline(xintercept = 0, colour = "#7a848e", linewidth = 0.5) +
      geom_errorbarh(aes(xmin = joint95_low, xmax = joint95_high), height = 0.18, linewidth = 0.7) +
      geom_point(size = 2.6) +
      geom_text(aes(x = max(joint95_high) + 0.08 * xr, label = lbl),
                hjust = 0, size = 2.5, colour = "#1f252b", lineheight = 1.08, show.legend = FALSE) +
      scale_colour_manual(values = c("logistic_consequence_frequency" = COL_CF,
                                     "logistic_gene_consequence_frequency" = COL_GCF)) +
      scale_shape_manual(values = c("logistic_consequence_frequency" = 16,
                                    "logistic_gene_consequence_frequency" = 15)) +
      scale_x_continuous(expand = expansion(mult = c(0.05, x_expand))) +
      labs(x = xlab_txt, y = NULL) +
      theme_cq(8.5) +
      theme(legend.position = "none", panel.grid.major.y = element_blank())
  }

  s1 <- subset(fam, family == "AUROC_two")
  pA <- make_forest(s1, "AUROC difference (CardioQueue - baseline)",
                    function(d) sprintf("%+.4f [%+.4f, %+.4f]\n0.9906 vs %.4f",
                                        d$difference, d$joint95_low, d$joint95_high, 0.9906 - d$difference), 0.58)

  s2 <- subset(fam, family == "mean_recovery_four" & target == "P")
  s2[, c("difference", "joint95_low", "joint95_high")] <- s2[, c("difference", "joint95_low", "joint95_high")] * 100
  pB <- make_forest(s2, "Mean P/LP recovery difference, 0-20% (pp)",
                    function(d) sprintf("%+.2f [%+.2f, %+.2f]\n45.33%% vs %.2f%%",
                                        d$difference, d$joint95_low, d$joint95_high, 45.33 - d$difference), 0.58)

  s3 <- subset(fam, family == "required_records_twelve" & endpoint == "records_to_50pct" & target == "P")
  pC <- make_forest(s3, "Records difference to 50% P/LP (fewer with CardioQueue <-)",
                    function(d) sprintf("%.0f [%.0f, %+.0f]\n771 vs %s",
                                        d$difference, d$joint95_low, d$joint95_high,
                                        format(round(771 - d$difference), big.mark = ",")), 0.58)

  comb <- pA / pB / pC + plot_annotation(tag_levels = "A") &
    theme(plot.tag = element_text(face = "bold", size = 10, family = "Helvetica"))
  save_fig(comb, "Figure_4_incremental_performance", 170, 145)
}

# ==============================================================================
# FIGURE 5: Labelled Discrimination & Score-Side Context
# ==============================================================================
build_fig5 <- function() {
  res <- read.delim(file.path(TDIR, "Table_S17_resolved_vus_binary_test.tsv"))[1, ]
  ben <- read.delim(file.path(TDIR, "Table_2_benchmark_and_ablation.tsv"))[1, ]

  make_cm <- function(tp, fn, fp, tn, r1, r2) {
    df <- data.frame(
      col = factor(c("Score >= 0.5", "Score < 0.5", "Score >= 0.5", "Score < 0.5"),
                   levels = c("Score >= 0.5", "Score < 0.5")),
      row = factor(c(r1, r1, r2, r2), levels = c(r2, r1)),
      cnt = c(tp, fn, fp, tn),
      pct = c(tp / (tp + fn), fn / (tp + fn), fp / (fp + tn), tn / (fp + tn)) * 100,
      fill = c(COL_PLP, "#faf4f1", "#eef3f7", COL_BLB),
      tcol = c("white", "#1f252b", "#1f252b", "white")
    )
    df$lbl <- sprintf("%d\n%.1f%%", df$cnt, df$pct)
    ggplot(df, aes(x = col, y = row)) +
      geom_tile(fill = df$fill, colour = "white", linewidth = 1.2) +
      geom_text(aes(label = lbl), colour = df$tcol, size = 2.8, fontface = "bold", lineheight = 1.15) +
      scale_x_discrete(position = "top") +
      labs(x = NULL, y = NULL) +
      theme_cq(8.5) +
      theme(axis.line = element_blank(), axis.ticks = element_blank(), panel.grid = element_blank())
  }

  pA <- make_cm(res$tp, res$fn, res$fp, res$tn, "Later P/LP\n(n = 170)", "Later B/LB\n(n = 279)")
  pB <- make_cm(ben$tp, ben$fn, ben$fp, ben$tn, "P/LP\n(n = 436)", "B/LB\n(n = 339)")

  # Panel C: Zoomed 0.90-1.00 Source-membership AUROC
  src <- read.delim(file.path(TDIR, "Table_S3_source_memberships.tsv"))
  src <- src[src$source_membership != "Pooled exact-allele benchmark", ]
  src$lbl <- factor(src$source_membership, levels = rev(src$source_membership))
  src$au_lbl <- sprintf("%.3f (n=%d)", src$auroc, src$n)

  pC <- ggplot(src, aes(x = auroc, y = lbl)) +
    geom_segment(aes(x = 0.90, xend = auroc, y = lbl, yend = lbl), colour = "#cfd6de", linewidth = 0.5) +
    geom_point(colour = COL_CQ, size = 2.5) +
    geom_text(aes(label = au_lbl), hjust = -0.10, size = 2.4, colour = "#1f252b") +
    scale_x_continuous(limits = c(0.90, 1.052), breaks = c(0.90, 0.95, 1.00)) +
    labs(x = "Source-membership AUROC (zoomed 0.90-1.00)", y = NULL) +
    theme_cq(8.5) +
    theme(panel.grid.major.y = element_blank())

  # Panel D: Score-side composition
  s30 <- read.delim(file.path(TDIR, "Table_S30_full_queue_score_sides.tsv"))
  s30 <- subset(s30, abs(cutoff - 0.5) < 1e-6 & grepl("CardioQueue", model))
  s30$side_lbl <- factor(
    ifelse(s30$score_side == "score_at_or_above_cutoff", ">=0.5 (n = 6,283)", "<0.5 (n = 1,416)"),
    levels = c("<0.5 (n = 1,416)", ">=0.5 (n = 6,283)")
  )
  s30$cls_lbl <- factor(
    s30$observed_2026_class,
    levels = rev(c("later_plp", "later_blb", "still_vus", "other_or_unavailable")),
    labels = rev(c("Later P/LP", "Later B/LB", "Still VUS", "Other / unavailable"))
  )
  s30$pct <- s30$fraction_of_score_side * 100

  pD <- ggplot(s30, aes(x = pct, y = side_lbl, fill = cls_lbl)) +
    geom_col(width = 0.55, colour = "white", linewidth = 0.25) +
    scale_fill_manual(values = c("Later P/LP" = COL_PLP, "Later B/LB" = COL_BLB,
                                 "Still VUS" = COL_VUS, "Other / unavailable" = COL_OTH)) +
    coord_cartesian(xlim = c(0, 100), expand = FALSE) +
    labs(x = "Observed score-side composition (%)", y = NULL) +
    theme_cq(8.5) +
    theme(legend.position = "none", panel.grid.major.y = element_blank())

  comb <- (pA + pB) / (pC + pD) +
    plot_annotation(tag_levels = "A") &
    theme(plot.tag = element_text(face = "bold", size = 10, family = "Helvetica"))
  save_fig(comb, "Figure_5_labelled_discrimination", 170, 145)
}

# ==============================================================================
# FIGURE 6: Robustness (Conditional Nulls + Leakage Sensitivities)
# ==============================================================================
build_fig6 <- function() {
  cn <- read.delim(file.path(TDIR, "Table_S39_conditional_nulls.tsv"))
  cn <- cn[cn$cohort == "historical_2020", ]
  cn$cond_lbl <- factor(ifelse(cn$conditioning == "gene", "Gene", "Gene x consequence"),
                        levels = c("Gene x consequence", "Gene"))

  make_null <- function(targ, xlab_txt) {
    sub <- cn[cn$target == targ, ]
    ggplot(sub, aes(y = cond_lbl)) +
      geom_segment(aes(x = null95_low, xend = null95_high, yend = cond_lbl),
                   colour = "#d2d7dd", linewidth = 4.5) +
      geom_point(aes(x = exact_null_mean), shape = 124, size = 3.5, colour = "#2c343c") +
      geom_point(aes(x = observed), shape = 18, size = 3.3, colour = COL_CQ) +
      labs(x = xlab_txt, y = NULL) +
      theme_cq(8.5) +
      theme(panel.grid.major.y = element_blank())
  }
  pA <- make_null("P", "Later P/LP in first 500")
  pB <- make_null("B", "Later B/LB in first 500")

  b5 <- read.delim(file.path(TDIR, "Table_S61_benchmark_leakage_sensitivities.tsv"))
  b5 <- b5[b5$subset == "all_775" & b5$analysis %in% c("no_id_212", "residue_pm10_226", "residue_pm25_226"), ]
  b5$lbl <- factor(b5$analysis,
                   levels = rev(c("no_id_212", "residue_pm10_226", "residue_pm25_226")),
                   labels = rev(c("No identifiers (212)", "Residue ±10 (226)", "Residue ±25 (226)")))
  pC <- ggplot(b5, aes(x = diff_vs_orig226, y = lbl)) +
    geom_vline(xintercept = 0, colour = "#7a848e", linewidth = 0.5) +
    geom_errorbarh(aes(xmin = ci95_low, xmax = ci95_high), height = 0.18, linewidth = 0.7, colour = COL_ROB) +
    geom_point(colour = COL_ROB, size = 2.5) +
    labs(x = "Benchmark AUROC difference (refit - original)", y = NULL) +
    theme_cq(8.5) +
    theme(panel.grid.major.y = element_blank())

  h5 <- read.delim(file.path(TDIR, "Table_S63_historical_2020_leakage_sensitivities.tsv"))
  h5 <- h5[h5$analysis %in% c("no_id_212", "gene_disjoint_5fold_226", "gene_disjoint_5fold_212"), ]
  h5$lbl <- factor(h5$analysis,
                   levels = rev(c("no_id_212", "gene_disjoint_5fold_226", "gene_disjoint_5fold_212")),
                   labels = rev(c("No identifiers (212)", "Gene-disjoint (226)", "Gene-disjoint (212)")))
  pD <- ggplot(h5, aes(x = auroc_diff_vs_orig226, y = lbl)) +
    geom_vline(xintercept = 0, colour = "#7a848e", linewidth = 0.5) +
    geom_errorbarh(aes(xmin = auroc_ci_low_vs_orig226, xmax = auroc_ci_high_vs_orig226),
                   height = 0.18, linewidth = 0.7, colour = COL_ROB) +
    geom_point(colour = COL_ROB, size = 2.5) +
    labs(x = "2020 resolved AUROC difference", y = NULL) +
    theme_cq(8.5) +
    theme(panel.grid.major.y = element_blank(), plot.margin = margin(4, 14, 4, 4))

  comb <- (pA + pB) / (pC + pD) +
    plot_annotation(tag_levels = "A") &
    theme(plot.tag = element_text(face = "bold", size = 10, family = "Helvetica"))
  save_fig(comb, "Figure_6_robustness", 170, 145)
}

build_fig1()
build_fig2()
build_fig3()
build_fig4()
build_fig5()
build_fig6()
cat("All 6 editorial main figures rendered with R!\n")
