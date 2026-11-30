# Figure 3 (round 9): the C. difficile cohort (PRJEB26165, assembly pipeline, s8 leave-one-study-out scores; 56 cases, 14 controls).
#   a  one case and one control, each feature against its reference range, on exactly the heatmap rows of b (same order),
#      their percentiles side by side, and each sample's calls over all scored features
#   b  the whole cohort: percentile heatmaps (controls | cases, same rows), samples ordered by checkGM-WI
#   c  checkGM-FO and checkGM-WI, cases vs controls (box + strip), AUROC as a note
# Data: figures/final/data/fig3_*.csv from scripts/viz_final/prep_fig3.py (round-9 tables: fig3_rows9, fig3_report_rows9*,
# fig3_heat9, fig3_calls_all, fig3_pairs, fig3_numbers9).
# Usage: Rscript fig3.R [round-tag]   (a round tag also writes variants/fig3_<tag>.png)
source("/home/classes/bios/270/khoa/meta2/project/scripts/viz_final/common.R")
args <- commandArgs(TRUE); ROUND <- if (length(args)) args[1] else NA

rd <- function(f, ...) read_csv(file.path(D_FIN, f), show_col_types = FALSE, guess_max = 1e5, col_types = cols(feature_id = "c", ...))
smp <- rd("fig3_samples.csv") %>% mutate(wi = -dev_score)          # checkGM-WI = -(deviation score)
calls <- rd("fig3_calls_all.csv"); pairs <- rd("fig3_pairs.csv"); rows9 <- rd("fig3_rows9.csv")
num <- read_csv(file.path(D_FIN, "fig3_numbers9.csv"), show_col_types = FALSE) %>% { setNames(.$value, .[[1]]) }
BT3 <- read_csv(file.path(D_FIN, "box_tests.csv"), show_col_types = FALSE) %>% filter(figure == "fig3") %>% { setNames(.$p, .$metric) }   # Mann-Whitney, prep_tests.py
fmt_p <- function(p) ifelse(p < 0.001, "p < 0.001", sprintf("p = %s", formatC(signif(p, 2), format = "fg", digits = 2)))
N_CASE <- sum(smp$group == "case"); N_CTRL <- sum(smp$group == "control")
stopifnot(N_CASE == 56, N_CTRL == 14, nrow(rows9) == 21)   # litrows variant: 15 selected + 6 literature genera

C6 <- c("missing", "below", "within", "above")
BLK <- c("taxonomy", "gene families")
BLK_LAB <- c(taxonomy = "taxonomy (genera)", "gene families" = "gene families (KEGG orthologs, KO)")
GCOL <- c(case = COL_FOCUS, control = COL_COMP)
fmt1 <- function(x) gsub("-", MINUS, sprintf("%.1f", x))
log2_lab <- function(b) ifelse(b == 0, "1", ifelse(b > 0, paste0(2^b, "×"), paste0("1/", 2^-b)))
# row labels with their type: "genus *Dialister*", "KO K02203 phosphoserine / homoserine…"
row_lab <- function(d) feat_lab(d$type, d$label_name, d$ko_id)

hdr <- function(tag, title) wrap_elements(full = grid::gTree(children = grid::gList(
  grid::textGrob(tag, x = unit(0, "mm"), y = unit(1, "npc"), hjust = 0, vjust = 1, gp = grid::gpar(fontfamily = FONT, fontsize = FTAG, fontface = "bold", col = INK)),
  grid::textGrob(title, x = unit(TAG_IND_MM, "mm"), y = unit(1, "npc") - unit(0.3, "mm"), hjust = 0, vjust = 1, gp = grid::gpar(fontfamily = FONT, fontsize = FT, fontface = "bold", col = INK))))) &
  theme(plot.margin = margin(2, 3, 0, 3))

# ------------------------------------------------------------------ a: report column for one sample
# x: log2 ratio to the reference median (CLR difference for taxonomy, copies per genome for gene families); band
# 2.5-97.5, darker middle half, median line (the set-wide range glyph)
XLIM <- list(taxonomy = c(-15, 12.5), "gene families" = c(-7, 5))
# axis break on the family axis, drawn // : below BRK_AT the scale is compressed tenfold (the one sample there: Bacteroidaceae
# of the case, x = -17; the lowest range limit is -10.75); nothing is drawn clamped to the axis edge
BRK_AT <- -11.5; BRK_X <- c(-12.05, -11.7)
brk <- function(v) ifelse(!is.na(v) & v < BRK_AT, -12.6 + 0.1 * (v + 17), v)
pt_layers <- function(d) list(   # the call marks of a report column (missing / absent in the lane at the left edge)
  geom_point(data = filter(d, call == "within"), aes(x = xs), shape = 21, fill = C_WITHIN, colour = INK2, size = 1.6, stroke = 0.3),
  geom_point(data = filter(d, call %in% c("below", "above")), aes(x = xs, shape = call, fill = call), colour = INK2, size = 2.1, stroke = 0.3),
  geom_point(data = filter(d, call == "missing"), aes(x = xs), shape = 21, fill = C_MISS, colour = "white", size = 2.0, stroke = 0.3),
  geom_point(data = filter(d, call == "absent"), aes(x = xs), shape = 22, fill = C_ABS, colour = MUTED, size = 1.5, stroke = 0.3),
  geom_point(data = filter(d, call == "not_assessable"), aes(x = xs), shape = 4, colour = MUTED, size = 1.3, stroke = 0.4))
report_block <- function(rep, role_, blk, labels = TRUE, xtitle = TRUE) {
  d <- rep %>% filter(role == role_, block == blk) %>% arrange(rank)
  xl <- XLIM[[blk]]; cl <- function(v) pmin(pmax(v, xl[1]), xl[2])
  n <- nrow(d)
  if (blk == "taxonomy") d <- d %>% mutate(x = brk(x))
  stopifnot(all(is.na(d$x) | (d$x >= xl[1] + 1.5 & d$x <= xl[2])))   # on the axis, clear of the lane for undetected features
  d <- d %>% mutate(y = n + 1 - rank, across(c(lo, q1, q3, hi), cl), fade = call %in% c("missing", "absent"),
                    xs = ifelse(call %in% c("missing", "absent", "not_assessable"), xl[1] + 0.75,
                                x))
  ylabs <- row_lab(d %>% arrange(y))
  ax_brk <- if (blk == "taxonomy") {
    sl <- expand.grid(x0 = BRK_X, y0 = c(0.45, n + 0.55))
    annotate("segment", x = sl$x0 - 0.2, xend = sl$x0 + 0.2, y = sl$y0 - 0.2, yend = sl$y0 + 0.2, colour = INK2, linewidth = 0.4)
  }
  ggplot(d, aes(y = y)) +
    # the range is faded where the sample is not compared with it (missing / absent, as in reference): background only
    geom_rect(aes(xmin = lo, xmax = hi, ymin = y - 0.34, ymax = y + 0.34, alpha = ifelse(fade, RANGE_FADE, 1)), fill = BAND) +
    geom_rect(aes(xmin = q1, xmax = q3, ymin = y - 0.34, ymax = y + 0.34, alpha = ifelse(fade, RANGE_FADE, 1)), fill = IQR_C) +
    geom_segment(aes(x = 0, xend = 0, y = y - 0.42, yend = y + 0.42, alpha = ifelse(fade, RANGE_FADE, 1)), colour = MED, linewidth = MED_LW) +
    scale_alpha_identity() +
    ax_brk +
    pt_layers(d) +
    scale_shape_manual(values = c(below = 25, above = 24), guide = "none") +
    scale_fill_manual(values = CALLS, guide = "none") +
    scale_y_continuous(breaks = seq_len(n), labels = if (labels) ylabs else NULL, expand = c(0, 0)) +
    scale_x_continuous(breaks = if (blk == "taxonomy") c(brk(-16), -8, -4, 0, 4, 8) else c(-4, 0, 4),
                       labels = if (blk == "taxonomy") c("1/65536", log2_lab(c(-8, -4, 0, 4, 8))) else log2_lab, expand = c(0, 0)) +
    coord_cartesian(xlim = xl, ylim = c(0.45, n + 0.55), clip = "off") +
    labs(x = if (xtitle) (if (blk == "taxonomy") "relative to reference median (centred log-ratio)" else "relative to reference median (copies per genome)") else NULL, y = NULL) +
    theme(panel.grid.major.y = element_blank(), panel.grid.major.x = element_line(colour = GRID, linewidth = 0.25),
          axis.ticks.y = element_blank(), axis.text.y = element_text(size = F6, colour = INK, margin = margin(r = 2)),
          axis.title.x = element_text(size = F6, colour = INK, margin = margin(t = 1)), plot.margin = margin(1, 4, 2, 2))
}

# the sample's calls over every scored feature of the layer, one bar per layer
callbar_sample <- function(s, labels = TRUE) {
  d <- calls %>% filter(sample == s) %>% mutate(call = factor(call, rev(C6)), block = factor(block, rev(BLK)))
  ggplot(d, aes(y = block, x = 100 * share_called, fill = call)) +
    geom_col(width = 0.62, colour = "white", linewidth = 0.15) +
    scale_fill_manual(values = CALLS, guide = "none") +
    scale_x_continuous(breaks = seq(0, 100, 25), expand = c(0, 0)) +
    scale_y_discrete(labels = if (labels) c(taxonomy = "taxonomy (genera)", "gene families" = "gene families (KO)") else NULL) +
    coord_cartesian(xlim = c(0, 100), clip = "off") +
    labs(x = "calls (% of scored features)", y = NULL) +
    theme(panel.grid.major.y = element_blank(), axis.ticks.y = element_blank(),
          axis.text.y = element_text(size = F6, colour = INK, margin = margin(r = 2)),
          axis.title.x = element_text(size = F6, margin = margin(t = 1)), plot.margin = margin(5, 9, 1, 4))
}

# the two percentiles of each feature on one 0-100 axis, aligned with the report rows (no labels needed)
pair_block <- function(rep, blk, xtitle = TRUE) {
  d <- rep %>% filter(block == blk) %>% mutate(v = ifelse(call %in% c("missing", "absent") | is.na(pct), 0, pct))
  n <- n_distinct(d$feature_id); d <- d %>% mutate(y = n + 1 - rank)
  w <- d %>% select(feature_id, y, role, v) %>% pivot_wider(names_from = role, values_from = v)
  ggplot(d, aes(v, y)) +
    annotate("rect", xmin = 2.5, xmax = 97.5, ymin = 0.45, ymax = n + 0.55, fill = BAND) +
    annotate("rect", xmin = 25, xmax = 75, ymin = 0.45, ymax = n + 0.55, fill = IQR_C) +
    annotate("segment", x = 50, xend = 50, y = 0.45, yend = n + 0.55, colour = MED, linewidth = MED_LW) +
    geom_segment(data = w, aes(x = case, xend = control, y = y, yend = y), colour = INK2, linewidth = 0.35) +
    geom_point(aes(fill = role, shape = role), colour = "white", size = 1.9, stroke = 0.35) +
    scale_fill_manual(values = GCOL, guide = "none") + scale_shape_manual(values = c(case = 21, control = 22), guide = "none") +
    scale_x_continuous(breaks = c(0, 25, 50, 75, 100), expand = c(0, 0)) +
    scale_y_continuous(breaks = NULL, expand = c(0, 0)) +
    coord_cartesian(xlim = c(-3, 103), ylim = c(0.45, n + 0.55), clip = "off") +
    labs(x = if (xtitle) "percentile of reference" else NULL, y = NULL) +
    theme(panel.grid.major.y = element_blank(), panel.grid.major.x = element_blank(), axis.title.x = element_text(size = F6, margin = margin(t = 1)),
          plot.margin = margin(1, 4, 2, 4))
}

WIP <- read_csv(file.path(P, "results/s20/wi_percentile_samples_assembly.csv"), show_col_types = FALSE)   # scripts/s20_wi_reference.py: against the other studies
fmt_pc <- function(p) if (p < 1) sprintf("%.1f", p) else sprintf("%.0f", p)
samp_title <- function(s, role_) {
  r <- smp %>% filter(sample == s); med <- median(smp$wi[smp$group == role_])
  ttl <- if (role_ == "case") bquote(bolditalic("C. difficile") * bold(" case " * .(s))) else paste("control", s)
  labs(title = ttl, subtitle = sprintf("%s %s (%s median %s)\n%s %.1f%% of genera\nhigher %s than %s%% of healthy and control samples", WI, fmt1(r$wi), if (role_ == "case") "cases'" else "controls'", fmt1(med),
                                       FO, 100 * r$frac_outside_genus, WI, fmt_pc(WIP$p[WIP$analysis_id == s])))
}
TT <- function(role_) theme(plot.title = element_text(size = F7, face = "bold", colour = GCOL[[role_]], hjust = 0, margin = margin(0, 0, 1, 0)),
                            plot.subtitle = element_text(size = F6, colour = INK2, hjust = 0, lineheight = 0.95, margin = margin(0, 0, 2, 0)))
BT <- theme(plot.title = element_text(size = F6, face = "bold", colour = INK2, hjust = 0, margin = margin(2, 0, 1, 0)))

panel_a <- function(file_tag = "rows9", pair_tag = "rows9") {
  rep <- rd(sprintf("fig3_report_%s.csv", file_tag))
  pr <- pairs %>% filter(pair == pair_tag); ca <- pr$case; co <- pr$control
  ntx <- n_distinct(rep$feature_id[rep$block == "taxonomy"]); ngn <- n_distinct(rep$feature_id[rep$block == "gene families"])
  # control on the left, case on the right
  t1 <- report_block(rep, "control", "taxonomy", TRUE) + samp_title(co, "control") + TT("control")
  t2 <- report_block(rep, "case", "taxonomy", FALSE) + samp_title(ca, "case") + TT("case")
  s1 <- pair_block(rep, "taxonomy", xtitle = FALSE) + labs(title = "both percentiles", subtitle = "circle: case; square: control") +
    theme(plot.title = element_text(size = F7, face = "bold", colour = INK, margin = margin(0, 0, 1, 0)),
          plot.subtitle = element_text(size = F6, colour = INK2, margin = margin(0, 0, 2, 0)))
  g1 <- report_block(rep, "control", "gene families", TRUE) + labs(title = BLK_LAB[["gene families"]]) + BT
  g2 <- report_block(rep, "case", "gene families", FALSE) + labs(title = " ") + BT
  s2 <- pair_block(rep, "gene families") + labs(title = " ") + BT
  b1 <- callbar_sample(co, TRUE); b2 <- callbar_sample(ca, FALSE)
  # heights of the three stacked blocks of a report column. The +0.5 (was +1.1) pays for the gene-family block's
  # extra title line only: at +1.1 its five rows were drawn 22 % taller than the ten taxonomy rows above them.
  hh <- c(ntx, ngn + 0.5, 2.4)
  list(col1 = t1 / g1 / b1 + plot_layout(heights = hh), col2 = t2 / g2 / b2 + plot_layout(heights = hh),
       col3 = s1 / s2 / plot_spacer() + plot_layout(heights = hh), nrow = ntx + ngn, ca = ca, co = co)
}

# ------------------------------------------------------------------ b: cohort heatmap
glab_expr <- function(g) ifelse(g == "case", sprintf("atop(bold(italic('C. difficile')*' cases (n = %d)'), '')", N_CASE), sprintf("atop(bold('controls'), bold('(n = %d)'))", N_CTRL))
# within each group, samples are clustered on the heatmap rows (Ward linkage, Euclidean distance on percentiles; every
# undetected feature, missing or absent, counts as the 0th percentile, as in checkGM-WI, so the missing rule cannot move it), and the dendrogram is rotated so healthier samples lean left
clust_order <- function(g) {
  m <- rd("fig3_heat9.csv") %>% filter(group == g) %>% mutate(v = ifelse(is.na(percentile), 0, percentile), k = paste(block, feature_id)) %>%
    select(sample, k, v) %>% pivot_wider(names_from = k, values_from = v, values_fill = 0)
  x <- as.matrix(m[, -1]); rownames(x) <- m$sample
  hc <- hclust(dist(x), method = "ward.D2")
  w <- smp$wi[match(rownames(x), smp$sample)]
  rownames(x)[order.dendrogram(reorder(as.dendrogram(hc), -w, agglo.FUN = mean))]
}
ORD <- c(clust_order("control"), clust_order("case"))
heat_plot <- function(ca, co) {
  h <- rd("fig3_heat9.csv") %>% mutate(sample = factor(sample, ORD), block = factor(block, BLK), group = factor(group, c("control", "case")))
  lv <- rows9 %>% mutate(block = ifelse(layer == "taxonomy_genus", "taxonomy", "gene families")) %>% arrange(factor(block, BLK), desc(row9))
  lv$key <- paste(lv$block, lv$feature_id, sep = "|")
  h <- h %>% mutate(lab = factor(paste(block, feature_id, sep = "|"), lv$key))
  labf <- function(br) row_lab(lv[match(br, lv$key), ])
  cl <- h %>% filter(!is.na(percentile) & call5 %in% c("below", "within", "above"))
  mk <- h %>% filter(sample %in% c(ca, co)) %>% distinct(sample, group)
  ggplot(h, aes(sample, lab)) +
    geom_tile(data = cl, aes(fill = percentile), colour = NA) +
    geom_tile(data = filter(h, call5 == "missing"), fill = C_MISS, colour = NA) +
    geom_tile(data = filter(h, call5 == "absent"), fill = C_ABS, colour = NA) +
    geom_tile(data = filter(h, call5 == "not_assessable"), fill = "white", colour = NA) +
    geom_point(data = filter(h, call5 == "not_assessable"), shape = 4, size = 0.55, stroke = 0.25, colour = MUTED) +
    # the two samples of panel a, marked under the heatmap columns
    scale_fill_gradientn(colours = HEAT_COLS, values = HEAT_VALS, limits = c(0, 100), guide = "none") +
    facet_grid(rows = vars(block), cols = vars(group), scales = "free", space = "free",
               labeller = labeller(group = as_labeller(c(case = glab_expr("case"), control = glab_expr("control")), label_parsed),
                                   block = as_labeller(c(taxonomy = "taxonomy", "gene families" = "gene families (KO)")))) +
    scale_y_discrete(labels = labf, expand = c(0, 0)) + scale_x_discrete(expand = c(0, 0)) +
    coord_cartesian(clip = "off") +
    labs(x = "samples clustered within each group", y = NULL) +
    theme(axis.text.x = element_blank(), axis.ticks = element_blank(), panel.grid = element_blank(),
          axis.title.x = element_text(size = F6, colour = INK2, hjust = 0, margin = margin(t = 4)),
          axis.text.y = element_text(size = F6, colour = INK), strip.text.x = element_text(size = F7, face = "bold", hjust = 0),
          strip.text.y = element_text(size = F6, face = "bold", colour = INK2, angle = 270, hjust = 0.5),
          panel.border = element_rect(fill = NA, colour = FRAME, linewidth = 0.35),
          panel.spacing.x = unit(5, "pt"), panel.spacing.y = unit(4, "pt"), plot.margin = margin(2, 3, 1, 2))
}
heat_key_grob <- function() {   # percentile gradient + heatmap-only swatch, in mm, left-aligned
  cols <- scales::gradient_n_pal(HEAT_COLS, HEAT_VALS)(seq(0, 1, length.out = 101))
  bw <- 30; out <- grid::gList()
  out <- grid::gList(out, grid::textGrob("percentile of reference (below / within / above)", unit(0, "mm"), unit(0.5, "npc") + unit(0.6, "mm"), hjust = 0, gp = grid::gpar(fontfamily = FONT, fontsize = F6, col = INK)))
  x0 <- systemfonts::string_width("percentile of reference (below / within / above)", family = FONT, size = F6, res = 72) / 72 * 25.4 + 2.5
  out <- grid::gList(out, grid::rasterGrob(matrix(cols, nrow = 1), unit(x0, "mm"), unit(0.5, "npc") + unit(0.6, "mm"), unit(bw, "mm"), unit(2.2, "mm"), just = c(0, 0.5), interpolate = TRUE))
  for (v in c(0, 25, 50, 75, 100)) out <- grid::gList(out, grid::textGrob(v, unit(x0 + bw * v / 100, "mm"), unit(0.5, "npc") - unit(0.8, "mm"), vjust = 1,
                                                                    gp = grid::gpar(fontfamily = FONT, fontsize = F6, col = INK2)))
  x <- x0 + bw + 6
  out <- grid::gList(out, grid::rectGrob(unit(x, "mm"), unit(0.5, "npc") + unit(0.6, "mm"), unit(2.6, "mm"), unit(2.2, "mm"), just = c(0, 0.5), gp = grid::gpar(fill = "white", col = AXIS, lwd = 0.5)),
                     grid::pointsGrob(unit(x + 1.3, "mm"), unit(0.5, "npc") + unit(0.6, "mm"), pch = 4, size = unit(1.3, "mm"), gp = grid::gpar(col = MUTED, lwd = 0.6)),
                     grid::textGrob("gene below the copy-number floor (not assessed)", unit(x + 3.8, "mm"), unit(0.5, "npc") + unit(0.6, "mm"), hjust = 0, gp = grid::gpar(fontfamily = FONT, fontsize = F6, col = INK)))
  grid::gTree(children = out)
}

# ------------------------------------------------------------------ c: the two per-sample summaries, cases vs controls
box_metric <- function(col, ylab, auroc, ca, co, ref = NULL) {
  d <- smp %>% mutate(g = factor(ifelse(group == "case", "cases", "controls"), c("controls", "cases")),
                      v = if (col == "frac_outside_genus") 100 * frac_outside_genus else if (col == "wi_pct") WIP$p[match(sample, WIP$analysis_id)] else wi)
  stopifnot(!anyNA(d$v))
  hl <- d %>% filter(sample %in% c(ca, co))
  set.seed(4)
  p <- ggplot(d, aes(g, v))
  if (!is.null(ref)) p <- p + geom_hline(yintercept = ref, linetype = "22", linewidth = 0.3, colour = INK2)
  # box + jitter drawn to the set-wide rule (Figs 3c, 4a, 4b, 5a, 5b): jitter cloud = 0.70 of the box width and a
  # 0.9 pt median line (fatten retired: deprecated in ggplot2 4.0). The box keeps its 0.78 of the category slot
  # because this panel is only 15 mm wide - the drawn box is 5.9 mm against ~16 mm in Figs 4a, 4b, 5a and 5b.
  p + geom_boxplot(aes(colour = g, fill = g), alpha = 0.12, width = 0.78, outlier.shape = NA, linewidth = 0.45, median.linewidth = 0.9, staplewidth = 0) +
    geom_jitter(aes(colour = g), width = 0.273, height = 0, size = 0.75, alpha = 0.6, stroke = 0) +
    scale_colour_manual(values = c(cases = COL_FOCUS, controls = COL_COMP), guide = "none") + scale_fill_manual(values = c(cases = COL_FOCUS, controls = COL_COMP), guide = "none") +
    scale_x_discrete(labels = c(cases = sprintf("cases\n(%d)", N_CASE), controls = sprintf("controls\n(%d)", N_CTRL)), expand = expansion(add = 0.5)) +
    scale_y_continuous(expand = expansion(c(0.04, 0.16))) +
    labs(x = NULL, y = ylab, subtitle = sprintf("AUROC %.2f\n%s", as.numeric(auroc), fmt_p(BT3[[if (col == "frac_outside_genus") "frac_outside_genus" else "dev_score"]]))) +
    theme(plot.subtitle = element_text(size = F6, colour = INK2, hjust = 0.5, margin = margin(0, 0, 2, 0)),
          panel.grid.major.x = element_blank(), axis.ticks.x = element_blank(), axis.text.x = element_text(size = F6, colour = INK, lineheight = 0.9),
          axis.title.y = element_text(size = F6, colour = INK), plot.margin = margin(2, 3, 2, 3))
}

# ------------------------------------------------------------------ assemble
TA <- "One case and one control on the features that separate the cohort: the case leaves the range, the control stays within it"
TB <- "Across the cohort, cases lose the same genera and genes"
TC <- "Both summaries separate cases"
build <- function(file_tag = "rows9", pair_tag = "rows9", ta = TA) {
  A <- panel_a(file_tag, pair_tag)
  rowA <- (A$col1 | A$col2) + plot_layout(widths = c(1, 1))
  B <- heat_plot(A$ca, A$co)
  c1 <- box_metric("frac_outside_genus", ax_fo("genera"), num[["auroc_fo_genus_cases_vs_controls"]], A$ca, A$co, ref = 5)
  # the checkGM-WI box on the healthy percentile (same ranks as log-odds, so the AUROC and p are unchanged)
  c2 <- box_metric("wi_pct", AX_WI_PCT, num[["auroc_wi_cases_vs_controls"]], A$ca, A$co)
  C <- (c1 | c2)
  keys <- wrap_elements(full = grid::gTree(children = grid::gList(
    grid::gTree(children = grid::gList(call_key_grob(c("missing", "below", "within", "above", "absent"), hjust = 0)),
                vp = grid::viewport(x = 0, y = 0.75, width = 1, height = 0.45, just = c(0, 0.5))),
    grid::gTree(children = grid::gList(heat_key_grob()), vp = grid::viewport(x = 0, y = 0.28, width = 1, height = 0.45, just = c(0, 0.5)))))) &
    theme(plot.margin = margin(0, 3, 0, 6))
  # widths stay 1 : 0.42. c's two box panels are the narrowest in the set (15 mm against a 62 mm height), but b
  # cannot give width away: at 1 : 0.55 the 14 control columns of the heatmap fall to ~9 mm and the two-line strip
  # label "controls / (n = 14)" is clipped by the strip viewport. c keeps the widest box fraction of the set instead.
  rowBC <- (framed(wrap_plots(list(hdr("b", TB), B), ncol = 1, heights = c(0.07, 1))) |
            framed(wrap_plots(list(hdr("c", TC), C), ncol = 1, heights = c(0.07, 1)))) + plot_layout(widths = c(1, 0.42))
  # b/c row 19 -> 17: the heatmap keeps ~4 mm per feature row and c's boxes lose some of their excess height
  wrap_plots(list(framed(wrap_plots(list(hdr("a", ta), wrap_elements(full = rowA)), ncol = 1, heights = c(0.06, 1))),
                  rowBC, keys), ncol = 1, heights = c(A$nrow + 7.5, 17, 2.0))
}

H <- 210 / 25.4
save_final(build(), Sys.getenv("FIG3_NAME", "fig3"), h = H, sub = if (nzchar(Sys.getenv("FIG3_SUB"))) Sys.getenv("FIG3_SUB") else NULL)
if (!is.na(ROUND)) file.copy(file.path(OUT_FIN, "fig3.png"), file.path(OUT_FIN, "variants", sprintf("fig3_%s.png", ROUND)), overwrite = TRUE)
if (!identical(Sys.getenv("FIG3_MAIN_ONLY"), "1")) {
  # a with the previous pair rule (the case and the control closest to their group's median deviation score), same rows
  save_final(build(file_tag = "rows9_medianpair", pair_tag = "devmedian",
                   ta = "Median case and median control on the features that separate the cohort"), "fig3_A_medianpair", h = H, sub = "variants")
}
