# Final Figure 5: Hadza hunter-gatherers (PRJEB49206) against US adults, assembly pipeline, all scored out of sample.
# Data: figures/final/data/fig5_*.csv, written by scripts/viz_final/prep_fig5.py.
# Run: Rscript scripts/viz_final/fig5.R [round tag]  -> figures/final/fig5.{pdf,png}, variants in figures/final/variants/
source("/home/classes/bios/270/khoa/meta2/project/scripts/viz_final/common.R")
args <- commandArgs(TRUE); ROUND <- if (length(args)) args[1] else NULL
rd <- function(f) read_csv(file.path(D_FIN, f), show_col_types = FALSE, col_types = cols(feature_id = col_character()))

GRP <- c("Hadza", "US, same study", "US adults", "other adults")
NG <- rd("fig5_samples.csv") %>% count(group) %>% { setNames(.$n, .$group) }
GLAB <- c("Hadza" = "Hadza", "US, same study" = "US, same study", "US adults" = "US adults,\nother studies",
          "other adults" = "all other\nadults")
fmt_n <- function(g) formatC(NG[g], big.mark = ",", format = "d")
glab_n <- function(g, sep = "\n") paste0(GLAB[g], sep, "n = ", fmt_n(g))
glab1 <- function(g) paste0(c("Hadza" = "Hadza", "US, same study" = "US, same study", "US adults" = "US, other studies",
                               "other adults" = "all other adults")[g], " (", fmt_n(g), ")")
CALLS5 <- c("missing", "below", "within", "above", "absent")

# ------------------------------------------------------------------ (a) deviation score
p_score <- function() {
  s <- rd("fig5_score.csv") %>% mutate(g = factor(group, GRP))
  ggplot(s, aes(g, score)) +
    geom_hline(yintercept = 0, colour = AXIS, linewidth = 0.3, linetype = "22") +
    geom_jitter(data = filter(s, group != "other adults"), width = 0.22, height = 0, size = 0.35, colour = ACC_L,
                alpha = 0.6, stroke = 0, shape = 16) +
    geom_jitter(data = filter(s, group == "other adults"), width = 0.3, height = 0, size = 0.3, colour = ACC_L,
                alpha = 0.3, stroke = 0, shape = 16) +
    geom_boxplot(width = 0.5, outlier.shape = NA, fill = NA, colour = ACC, linewidth = 0.35, median.linewidth = 0.7,
                 staplewidth = 0) +
    annotate("text", x = 4.42, y = 0.25, label = "case side \u2191", hjust = 0, vjust = 0, size = pt(F6), colour = MUTED,
             family = FONT) +
    annotate("text", x = 4.42, y = -0.25, label = "control\nside \u2193", hjust = 0, vjust = 1, size = pt(F6),
             colour = MUTED, family = FONT, lineheight = 0.9) +
    coord_cartesian(xlim = c(0.6, 4.4), clip = "off") +
    scale_x_discrete(labels = c("Hadza" = "Hadza", "US, same study" = "US,\nsame", "US adults" = "US,\nother",
                                "other adults" = "all\nother")) +
    scale_y_continuous("deviation score (log-odds)", breaks = seq(-8, 8, 2)) +
    labs(x = NULL, title = "deviation score (disease classifier)") + title_tagged() +
    theme(panel.grid.major.x = element_blank(), axis.text.x = element_text(size = F6, colour = INK, lineheight = 0.9),
          plot.margin = margin(3, 22, 3, 3))
}

# ------------------------------------------------------------------ (b) fraction outside
p_frac <- function() {
  f <- rd("fig5_frac.csv") %>% mutate(g = factor(group, GRP), layer = factor(layer, c("family", "genus", "gene families")),
                                       y = 100 * frac_outside_raw)
  ggplot(f, aes(g, y)) +
    geom_hline(yintercept = 5, colour = AXIS, linewidth = 0.3, linetype = "22") +
    geom_jitter(data = filter(f, group != "other adults"), width = 0.22, height = 0, size = 0.3, colour = ACC_L,
                alpha = 0.6, stroke = 0, shape = 16) +
    geom_jitter(data = filter(f, group == "other adults"), width = 0.3, height = 0, size = 0.25, colour = ACC_L,
                alpha = 0.25, stroke = 0, shape = 16) +
    geom_boxplot(width = 0.5, outlier.shape = NA, fill = NA, colour = ACC, linewidth = 0.35, median.linewidth = 0.7,
                 staplewidth = 0) +
    facet_wrap(~layer, nrow = 1) +
    scale_x_discrete(labels = c("Hadza" = "Hadza", "US, same study" = "US,\nsame", "US adults" = "US,\nother",
                                "other adults" = "all\nother")) +
    scale_y_continuous("fraction outside (% of features)", breaks = seq(0, 60, 10), expand = expansion(c(0.01, 0.03))) +
    coord_cartesian(ylim = c(0, NA)) +
    labs(x = NULL, title = "fraction outside the reference range") + title_tagged() +
    theme(panel.grid.major.x = element_blank(), axis.text.x = element_text(size = F6, colour = INK, lineheight = 0.9),
          strip.text = element_text(size = F6, face = "plain", colour = INK2, hjust = 0.5))
}

# ------------------------------------------------------------------ (c, d) calls per feature, one column per group
calls_long <- function(blk) {
  d <- rd("fig5_calls.csv") %>% filter(block == blk)
  # row order: features most often above the range in the Hadza first (largest share on top), then those below
  ord <- d %>% filter(group == "Hadza") %>% mutate(k = ifelse(direction == "above", above, below)) %>%
    arrange(desc(direction == "above"), desc(k)) %>% pull(name)
  d %>% pivot_longer(all_of(CALLS5), names_to = "call", values_to = "share") %>%
    mutate(name = factor(name, rev(ord)), call = factor(call, CALLS5), g = factor(group, GRP))
}
short_ko <- function(n) {
  n <- sub(" \\[EC:[^]]*\\]$", "", n)
  n <- sub("^putative ", "", n)
  # a long KEGG name keeps its leading clause and drops a trailing parenthesis, as in Fig. 4d
  ifelse(nchar(n) > 44, sub(" \\([^()]*\\)$", "", sub("( / |, ).*$", "", n)), n)
}
lab_feat <- function(blk) {
  if (blk == "genera") function(br) as.expression(lapply(br, function(n) bquote(italic(.(n)))))
  else function(br) short_ko(br)
}
p_calls <- function(blk, title, xlab = TRUE, strips = TRUE, groups = GRP) {
  d <- calls_long(blk) %>% filter(group %in% groups) %>% mutate(g = factor(group, groups))
  nr <- length(levels(d$name)); nab <- sum(filter(d, group == "Hadza", call == "above")$direction == "above")
  ggplot(d, aes(100 * share, name, fill = call)) +
    geom_col(position = position_stack(reverse = TRUE), width = 0.72, colour = "white", linewidth = 0.15) +
    geom_hline(yintercept = nr - nab + 0.5, colour = INK2, linewidth = 0.25) +
    facet_grid(~g, labeller = as_labeller(function(g) glab1(g))) +
    scale_fill_manual(values = CALLS, labels = CALL_LAB, breaks = CALLS5, name = NULL, drop = FALSE) +
    scale_x_continuous(if (xlab) "samples of the group (%)" else NULL, breaks = c(0, 50, 100),
                       labels = if (xlab) c("0", "50", "100") else NULL, expand = c(0, 0)) +
    scale_y_discrete(labels = lab_feat(blk)) +
    labs(y = NULL, title = title) + title_tagged() +
    theme(panel.grid.major.y = element_blank(), panel.grid.major.x = element_line(colour = GRID, linewidth = 0.3),
          panel.spacing.x = unit(13, "pt"), axis.text.y = element_text(size = F6, colour = INK),
          strip.text = if (strips) element_text(size = F6, face = "bold", colour = INK, hjust = 0) else element_blank(),
          axis.line.y = element_blank(), axis.ticks.y = element_blank(), legend.position = "none")
}

# ------------------------------------------------------------------ (e) range glyphs for key genera
pw <- function(p) ifelse(p <= 2.5, p / 2.5 * 10, ifelse(p <= 97.5, 10 + (p - 2.5) / 95 * 30, 40 + (p - 97.5) / 2.5 * 10))
p_range <- function(groups = GRP) {
  r <- rd("fig5_range.csv") %>% filter(group %in% groups) %>%
    mutate(g = factor(group, rev(groups)), gy = as.numeric(g),
           name = factor(name, c("Treponema", "Sarcina", "Brachyspira", "Prevotella", "Bifidobacterium")))
  pts <- filter(r, !is.na(percentile)); ms <- r %>% group_by(name, g, gy) %>%
    summarise(m = median(percentile, na.rm = TRUE), miss = mean(call == "missing"), .groups = "drop")
  set.seed(5)
  pts <- pts %>% mutate(yj = gy + runif(n(), -0.28, 0.28))
  ggplot() +
    annotate("rect", xmin = pw(2.5), xmax = pw(97.5), ymin = -Inf, ymax = Inf, fill = BAND) +
    annotate("rect", xmin = pw(25), xmax = pw(75), ymin = -Inf, ymax = Inf, fill = IQR_C) +
    annotate("segment", x = pw(50), xend = pw(50), y = -Inf, yend = Inf, colour = MED, linewidth = 0.3) +
    geom_point(data = filter(pts, call == "within"), aes(pw(percentile), yj), shape = 16, size = 0.35, colour = "#6E6E6E",
               alpha = 0.4, stroke = 0) +
    geom_point(data = filter(pts, call == "within", group == "US, same study"), aes(pw(percentile), yj), shape = 16,
               size = 0.6, colour = "#4D4D4D", stroke = 0) +
    geom_point(data = filter(pts, call %in% c("below", "above")), aes(pw(percentile), yj, fill = call, shape = call),
               size = 0.75, stroke = 0.1, colour = "white") +
    geom_point(data = filter(ms, miss > 0), aes(-3.5, gy, size = miss), shape = 21, stroke = 0.45, colour = C_MISS,
               fill = "white") +
    geom_point(data = ms, aes(pw(m), gy), shape = 23, size = 1.5, stroke = 0.35, colour = "white", fill = INK) +
    facet_wrap(~name, nrow = 1) +
    scale_fill_manual(values = CALLS, guide = "none") + scale_shape_manual(values = SH_CALL, guide = "none") +
    scale_size_area(max_size = 2, limits = c(0, 0.1), oob = scales::squish, guide = "none") +
    scale_x_continuous("percentile of reference (tails 0–2.5 and 97.5–100 stretched)", limits = c(-7, 51),
                       breaks = pw(c(0, 2.5, 50, 97.5, 100)), labels = c("0", "2.5", "50", "97.5", "100"), expand = c(0, 0)) +
    scale_y_continuous(NULL, breaks = seq_along(levels(r$g)), labels = gsub("\n", " ", GLAB[levels(r$g)]),
                       expand = c(0, 0.45)) +
    labs(title = "key genera against the reference range") + title_tagged() +
    theme(panel.grid = element_blank(), axis.line.y = element_blank(), axis.ticks.y = element_blank(),
          strip.text = element_text(size = F6, face = "bold.italic", colour = INK, hjust = 0.5),
          axis.text.y = element_text(size = F6, colour = INK), axis.text.x = element_text(size = F6), panel.spacing.x = unit(7, "pt"))
}

# shared legend for the five calls (triangles for below / above, so the legend also reads in greyscale)
p_legend <- function() {
  d <- tibble(call = factor(CALLS5, CALLS5), x = c(0, 1.05, 2.15, 3.25, 4.35))
  ggplot(d) +
    geom_point(aes(x, 0, fill = call), shape = 22, size = 2.4, stroke = 0.15, colour = "grey60") +
    geom_point(data = filter(d, call %in% c("below", "above")), aes(x, 0, shape = call), fill = "white", colour = "white",
               size = 1.1, stroke = 0) +
    geom_text(aes(x + 0.09, 0, label = CALL_LAB[as.character(call)]), hjust = 0, size = pt(F6), family = FONT,
              colour = INK) +
    scale_fill_manual(values = CALLS, guide = "none") + scale_shape_manual(values = SH_CALL, guide = "none") +
    scale_x_continuous(limits = c(-0.15, 5.6), expand = c(0, 0)) + theme_void()
}

# ------------------------------------------------------------------ main figure
fig_main <- function() {
  top <- (free(p_score()) + p_frac()) + plot_layout(widths = c(1, 2.6))
  cal <- (p_calls("genera", "genera most often outside the range in the Hadza", xlab = FALSE) /
          p_calls("gene families", "gene families most often outside the range in the Hadza", strips = FALSE)) +
    plot_layout(heights = c(12, 8))
  p <- (top / cal / p_legend() / p_range()) +
    plot_layout(heights = c(48, 72, 4, 34)) +
    plot_annotation(tag_levels = list(c("a", "b", "c", "", "", "d"))) & TAG_THEME
  p
}

# ------------------------------------------------------------------ key-panel variants
# V-twostep: one row per group; a single number (deviation score), a second single number (fraction outside, families),
# then the reference report: the share of the group called above (up triangle) or below (down triangle) the range for
# each genus of panel c. Reads left to right as "how abnormal" -> "how much outside" -> "which genera, which way".
G3 <- c("Hadza", "US, same study", "US adults")
row_lab <- function(g) paste0(gsub("\n", " ", GLAB[g]), "\n(n = ", fmt_n(g), ")")
p_step_box <- function(d, y, xlab, title, vline) {
  d <- d %>% filter(group %in% G3) %>% mutate(g = factor(group, rev(G3)))
  ggplot(d, aes({{ y }}, g)) +
    geom_vline(xintercept = vline, colour = AXIS, linewidth = 0.3, linetype = "22") +
    geom_jitter(width = 0, height = 0.2, size = 0.35, colour = ACC_L, alpha = 0.5, stroke = 0, shape = 16) +
    geom_boxplot(width = 0.55, outlier.shape = NA, fill = NA, colour = ACC, linewidth = 0.35, median.linewidth = 0.7,
                 staplewidth = 0) +
    scale_y_discrete(labels = row_lab) + labs(x = xlab, y = NULL, title = title) +
    theme(panel.grid.major.y = element_blank(), axis.text.y = element_text(size = F6, colour = INK, lineheight = 0.9))
}
p_step_report <- function(groups = G3, blk = "genera", title = "3  reference report: which genera, which way") {
  d <- calls_long(blk) %>% filter(group %in% groups, call %in% c("above", "below")) %>%
    filter(call == direction) %>% mutate(g = factor(group, rev(groups)),
                                         name = factor(as.character(name), rev(levels(name))))
  ggplot(d, aes(name, g)) +
    geom_point(aes(size = 100 * share, fill = call, shape = call), colour = "white", stroke = 0.1) +
    geom_vline(xintercept = sum(filter(d, group == groups[1])$direction == "above") + 0.5, colour = AXIS,
               linewidth = 0.3) +
    scale_size_area("samples in\nthe call (%)", max_size = 6, limits = c(0, 75), breaks = c(5, 25, 50, 70),
                    guide = guide_legend(override.aes = list(shape = 24, fill = C_HIGH, colour = "white"))) +
    scale_fill_manual(values = CALLS, guide = "none") + scale_shape_manual(values = SH_CALL, guide = "none") +
    scale_x_discrete(labels = lab_feat(blk)) + labs(x = NULL, y = NULL, title = title) +
    theme(panel.grid.major = element_line(colour = GRID, linewidth = 0.3), axis.text.y = element_blank(),
          axis.line = element_blank(), axis.ticks = element_blank(),
          axis.text.x = element_text(angle = 40, hjust = 1, vjust = 1, size = F6, colour = INK),
          legend.position = "right", legend.title = element_text(size = F6, lineheight = 0.9),
          legend.text = element_text(size = F6))
}
fig_twostep <- function() {
  s <- rd("fig5_score.csv"); f <- rd("fig5_frac.csv") %>% filter(layer == "family")
  (p_step_box(s, score, "deviation score (log-odds)", "1  deviation score", 0) +
     p_step_box(f, 100 * frac_outside_raw, "fraction outside (% of families)", "2  fraction outside", 5) +
     theme(axis.text.y = element_blank()) +
     free(p_step_report())) + plot_layout(widths = c(1, 0.8, 2.2))
}

# V-drivers: what moves the score against what the report names. Left: the model features with the largest difference in
# mean contribution to the score, Hadza minus all other adults (log-odds); right: the genera of panel c, share of Hadza
# above / below the range against all other adults.
fig_drivers <- function(k = 12) {
  d <- rd("fig5_score_drivers.csv") %>% slice_max(abs(hadza_minus_other), n = k) %>%
    mutate(lab = sub("^frac_outside:taxonomy_genus$", "fraction outside, genera", label),
           lab = sub("^family ", "family: ", lab), lab = sub("^genus ", "genus: ", lab),
           lab = sub("^KO (K[0-9]+) ", "\\1 ", lab), lab = sub(" \\[EC:[^]]*\\]$", "", lab),
           lab = wrap_name(lab, 60, short = c(       # one line each; full KEGG names in notes/fig5.md
             "K00179 indolepyruvate ferredoxin oxidoreductase, alpha subunit" = "K00179 indolepyruvate ferredoxin oxidoreductase",
             "K12057 conjugal transfer pilus assembly protein TraF" = "K12057 conjugal transfer pilus protein TraF",
             "K14978 two-component system, LuxR family, secretion system sensor histidine kinase SsrA" = "K14978 sensor histidine kinase SsrA",
             "K01704 3-isopropylmalate/(R)-2-methylmalate dehydratase small subunit" = "K01704 isopropylmalate dehydratase, small subunit")),
           lab = factor(lab, lab[order(hadza_minus_other)]), side = ifelse(hadza_minus_other > 0, "up", "down"))
  a <- ggplot(d, aes(hadza_minus_other, lab, fill = side)) + geom_col(width = 0.65) +
    geom_vline(xintercept = 0, colour = AXIS, linewidth = 0.3) +
    scale_fill_manual(values = c(up = ACC, down = ACC_L), guide = "none") +
    labs(x = "contribution to the score,\nHadza minus other adults (log-odds)", y = NULL,
         title = "what moves the deviation score") + title_tagged() +
    theme(panel.grid.major.y = element_blank(), axis.text.y = element_text(size = F6, colour = INK, lineheight = 0.85))
  c <- calls_long("genera") %>% filter(group %in% c("Hadza", "other adults"), call == direction) %>%
    mutate(g = factor(group, c("other adults", "Hadza")))
  b <- ggplot(c, aes(100 * share, name, fill = call, alpha = g)) +
    geom_col(position = position_dodge(width = 0.75), width = 0.7) +
    scale_fill_manual(values = CALLS, guide = "none") +
    scale_alpha_manual(NULL, values = c("Hadza" = 1, "other adults" = 0.35), breaks = c("Hadza", "other adults"),
                       labels = c("Hadza", "all other adults")) +
    scale_x_continuous("samples above (red) or below (blue) the range (%)", expand = c(0, 0), limits = c(0, 75)) +
    scale_y_discrete(labels = lab_feat("genera")) + labs(y = NULL, title = "what the reference report names") + title_tagged() +
    theme(panel.grid.major.y = element_blank(), axis.text.y = element_text(size = F6, colour = INK),
          legend.position = c(0.75, 0.15))
  (a + b) + plot_layout(widths = c(1, 1))
}

# ================================================================== round 7 main: the Hadza alone against the reference
# An exploration workflow: one cohort is run against the reference and read off. Context (reference adults, the 5 %
# expectation, the reference range) is grey; the Hadza are the focus colour.
# Recolour variant: Fig 5 carries its own three-group palette, with no blue, so it is not confused with Fig 4
# (blue/purple) or Fig 3 (slate/ochre). Validated: within-figure worst-case OKLab deltaE 22.2 across
# deuter/protan/tritanopia for every pair, and >= 18.1 from every colour used in the other two figures.
COL_REF5 <- "#80CDC1"   # other reference adults
COL_US5  <- "#009E73"   # US participants of the same study
COL_HZ5  <- "#A63603"   # Hadza
HZ <- COL_HZ5            # retained: panels a and d also draw Hadza-specific marks with this colour

GW <- c("other adults", "US, same study", "Hadza")   # the three groups of panels a and b, comparison first
# all three are reference adults; the comparison group is the other studies, so its label says so
GLAB5 <- c("other reference adults" , "US participants, same study", "Hadza")
p_unusual <- function() {
  # one taxonomic level only (genera, as in c and e); the gene families are KEGG orthologs (eggNOG-mapper)
  f <- rd("fig5_frac.csv") %>% filter(layer != "family", group %in% GW) %>%
    mutate(layer = factor(layer, c("genus", "gene families"), c("taxa\n(genera)", "gene families\n(KEGG orthologs)")),
           g = factor(group, GW), y = 100 * frac_outside_raw)
  stopifnot(nlevels(f$g) == 3, !anyNA(f$g))
  med <- f %>% group_by(layer, g) %>% summarise(m = median(y), .groups = "drop")
  cols <- c("other adults" = COL_REF5, "US, same study" = COL_US5, "Hadza" = COL_HZ5)
  set.seed(5)
  # all three groups are drawn, as in b: the reference adults are a box rather than the grey band they used to be
  sub_ <- f %>% group_by(layer, g) %>% slice_sample(n = 200) %>% ungroup()
  ggplot(f, aes(layer, y, colour = g, fill = g)) +
    geom_hline(yintercept = 5, linetype = "22", linewidth = 0.55, colour = INK) +
    geom_point(data = sub_, position = position_jitterdodge(jitter.width = 0.22, dodge.width = 0.78, seed = 5),
               size = 0.5, alpha = 0.3, stroke = 0) +
    geom_boxplot(width = 0.68, position = position_dodge(width = 0.78), alpha = 0.12, outlier.shape = NA,
                 linewidth = 0.45, median.linewidth = 0.9, staplewidth = 0) +
    geom_text(data = filter(med, g == "Hadza"), aes(x = as.numeric(layer) + 0.42, y = m, label = sprintf("%.1f%%", m)),
              hjust = 0, size = pt(F7), fontface = "bold", family = FONT, colour = HZ, inherit.aes = FALSE) +
    annotate("text", x = 2.92, y = 5, label = "5%\nexpected", hjust = 1, vjust = -0.3, lineheight = 0.9,
             size = pt(F6), fontface = "bold", family = FONT, colour = INK) +
    scale_colour_manual(NULL, values = cols, labels = GLAB5, breaks = GW) +
    scale_fill_manual(NULL, values = cols, labels = GLAB5, breaks = GW) +
    scale_y_continuous(ax_fo("features"), breaks = seq(0, 60, 10), expand = expansion(c(0, 0.02))) +
    coord_cartesian(ylim = c(0, 45), xlim = c(0.45, 2.95), expand = FALSE, clip = "on") +
    guides(colour = guide_legend(nrow = 1, override.aes = list(alpha = 1, linewidth = 0.6, size = 0)),
           fill = guide_legend(nrow = 1)) +
    labs(x = NULL, title = "A quarter of genera fall outside the range",
         subtitle = sprintf("%s, %s and %s samples, each against a reference rebuilt without its own study\n(all three groups are themselves reference adults)",
                            fmt_n("other adults"), fmt_n("US, same study"), fmt_n("Hadza"))) + title_tagged() +
    theme(panel.grid.major.x = element_blank(), axis.text.x = element_text(size = F6, colour = INK, lineheight = 0.9),
          legend.position = "top", legend.justification = "left", legend.margin = margin(0, 0, 0, TAG_IND), legend.key.size = unit(3, "mm"),
          legend.text = element_text(size = F6, colour = INK), legend.background = element_blank(), legend.key = element_blank(),
          plot.subtitle = element_text(size = F6, colour = INK2, lineheight = 1.0, margin = margin(0, 0, 3, TAG_IND)), plot.margin = margin(3, 3, 3, 3))
}
p_wi5 <- function() {
  # the 887 controls the shipped model was fitted on are left out: their scores are in-sample
  fitted <- read_csv(file.path(P, "results/s20/wi_percentile_samples_assembly.csv"), show_col_types = FALSE)$analysis_id
  wi_ref <- read_csv(file.path(P, "results/s20/wi_percentile_samples_assembly.csv"), show_col_types = FALSE) %>% filter(y == 0) %>% pull(wi)   # out-of-sample controls
  s <- rd("fig5_score.csv") %>% filter(group %in% GW, !sample %in% fitted) %>% mutate(g = factor(group, GW), y = vapply(-score, function(x) 100 * mean(wi_ref < x), 0))
  n <- s %>% count(g); med <- s %>% group_by(g) %>% summarise(m = median(y), .groups = "drop")
  bt <- read_csv(file.path(D_FIN, "box_tests.csv"), show_col_types = FALSE) %>% filter(figure == "fig5")
  fp <- function(p) if (p < 0.001) "p < 0.001" else sprintf("p = %.2f", p)
  cols <- c("other adults" = COL_REF5, "US, same study" = COL_US5, "Hadza" = COL_HZ5)
  set.seed(5); sub_ <- s %>% group_by(g) %>% slice_sample(n = 250) %>% ungroup()
  ggplot(s, aes(g, y)) +
    geom_jitter(data = s %>% filter(group != "other adults") %>% bind_rows(filter(sub_, group == "other adults")), aes(colour = g), width = 0.245, height = 0, size = 0.55, alpha = 0.35, stroke = 0) +
    geom_boxplot(aes(colour = g, fill = g), width = 0.70, alpha = 0.12, outlier.shape = NA, linewidth = 0.45, median.linewidth = 0.9, staplewidth = 0) +   # set-wide box rule
    scale_colour_manual(values = cols, guide = "none") + scale_fill_manual(values = cols, guide = "none") +
    scale_x_discrete(labels = c("other adults" = sprintf("reference\nadults\n(%s)", format(n$n[n$g == "other adults"], big.mark = ",")),
                                "US, same study" = sprintf("US\n\n(%d)", n$n[n$g == "US, same study"]),
                                Hadza = sprintf("Hadza\n\n(%d)", n$n[n$g == "Hadza"]))) +
    scale_y_continuous(AX_WI_PCT, limits = c(0, 100), breaks = seq(0, 100, 25)) +
    labs(x = NULL, title = "Scores like the reference",
         subtitle = sprintf("Hadza %.0f vs %.0f, %s;\nsame-study US %.0f, %s", med$m[med$g == "Hadza"], med$m[med$g == "other adults"], fp(bt$p[bt$b == "other adults"]), med$m[med$g == "US, same study"], fp(bt$p[bt$b == "US, same study"]))) + title_tagged() +
    theme(panel.grid.major.x = element_blank(), axis.text.x = element_text(size = F6, colour = INK, lineheight = 0.9),
          plot.subtitle = element_text(size = F6, colour = INK2, lineheight = 1.0, margin = margin(0, 0, 3, TAG_IND)), plot.margin = margin(3, 6, 3, 3))
}
TOP_KO <- 6   # gene families shown per direction, so panel d has the same 12 rows as panel c
# bar thickness of the call panels (c, d): geom_col's width is a fraction of the row slot, so d (6 rows) drew bars
# twice as thick as c (12 rows) in the same panel height. The width is now scaled by the row count, so both panels
# draw the same ~3.6 mm bar and only the gap between rows differs.
BW_REF <- 0.72; NR_REF <- 12
p_which <- function(blk, title) {
  d <- rd("fig5_calls.csv") %>% filter(block == blk, group == "Hadza") %>% mutate(k = ifelse(direction == "above", above, below))
  if (blk == "gene families") d <- d %>% group_by(direction) %>% slice_max(k, n = TOP_KO) %>% ungroup()
  d <- d %>% arrange(desc(direction == "above"), desc(k)) %>%
    mutate(lab = if (blk == "genera") name else wrap_name(paste("KO", feature_id, short_ko(name)), 36), lab = factor(lab, rev(lab)))
  nab <- sum(d$direction == "above")
  long <- d %>% pivot_longer(all_of(CALLS5), names_to = "call", values_to = "share") %>% mutate(call = factor(call, CALLS5))
  labf <- if (blk == "genera") function(br) as.expression(lapply(br, function(n) bquote("genus" ~ italic(.(n))))) else waiver()
  ggplot(long, aes(100 * share, lab, fill = call)) +
    geom_col(position = position_stack(reverse = TRUE), width = BW_REF * nrow(d) / NR_REF, colour = "white", linewidth = 0.15) +
    geom_hline(yintercept = nrow(d) - nab + 0.5, colour = INK2, linewidth = 0.3) +
    geom_text(data = d, aes(x = 102, y = lab, label = sprintf("%.0f%% %s", 100 * k, direction), colour = direction), inherit.aes = FALSE,
              hjust = 0, size = pt(F6), family = FONT, fontface = "bold") +
    scale_fill_manual(values = CALLS, guide = "none") + scale_colour_manual(values = c(above = CALL_TXT[["above"]], below = CALL_TXT[["below"]]), guide = "none") +
    scale_x_continuous("Hadza samples (%)", breaks = c(0, 25, 50, 75, 100), expand = c(0, 0)) +
    scale_y_discrete(labels = labf) + coord_cartesian(xlim = c(0, 100), clip = "off") +
    labs(y = NULL, title = title) + title_tagged() +
    theme(panel.grid.major.y = element_blank(), axis.line.y = element_blank(), axis.ticks.y = element_blank(),
          axis.text.y = element_text(size = F6, colour = INK, lineheight = 0.9), plot.margin = margin(3, 40, 3, 3))
}
p_where <- function() {
  r <- rd("fig5_range.csv") %>% filter(group == "Hadza") %>%
    mutate(name = factor(name, rev(c("Treponema", "Sarcina", "Brachyspira", "Prevotella", "Bifidobacterium"))), gy = as.numeric(name))
  q <- r %>% group_by(name, gy) %>% summarise(q1 = quantile(percentile, 0.25, na.rm = TRUE), m = median(percentile, na.rm = TRUE),
                                             q3 = quantile(percentile, 0.75, na.rm = TRUE), miss = mean(call == "missing"), .groups = "drop")
  set.seed(6); pts <- r %>% filter(!is.na(percentile)) %>% group_by(name) %>% slice_sample(n = 60) %>% ungroup() %>% mutate(yj = gy + runif(n(), -0.2, 0.2))
  ggplot() +
    geom_rect(data = q, aes(xmin = pw(2.5), xmax = pw(97.5), ymin = gy - 0.34, ymax = gy + 0.34), fill = BAND) +
    geom_rect(data = q, aes(xmin = pw(25), xmax = pw(75), ymin = gy - 0.34, ymax = gy + 0.34), fill = IQR_C) +
    geom_segment(data = q, aes(x = pw(50), xend = pw(50), y = gy - 0.42, yend = gy + 0.42), colour = MED, linewidth = MED_LW) +
    geom_point(data = pts, aes(pw(percentile), yj), colour = HZ, size = 0.5, alpha = 0.35, stroke = 0) +
    geom_segment(data = q, aes(x = pw(q1), xend = pw(q3), y = gy, yend = gy), colour = HZ, linewidth = 1.3) +
    geom_point(data = q, aes(pw(m), gy), shape = 21, size = 2.6, fill = HZ, colour = "white", stroke = 0.5) +
    geom_point(data = filter(q, miss > 0), aes(-3.5, gy, size = miss), shape = 21, stroke = 0.5, colour = C_MISS, fill = "white") +
    scale_size_area(max_size = 2.2, limits = c(0, 0.1), oob = scales::squish, guide = "none") +
    scale_x_continuous("percentile of reference (tails 0–2.5 and 97.5–100 stretched)", limits = c(-7, 51),
                       breaks = pw(c(0, 2.5, 25, 50, 75, 97.5, 100)), labels = c("0", "2.5", "25", "50", "75", "97.5", "100"), expand = c(0, 0)) +
    scale_y_continuous(NULL, breaks = q$gy, labels = as.expression(lapply(as.character(q$name), function(n) bquote("genus" ~ italic(.(n))))), expand = c(0, 0.5)) +
    labs(title = quote(bold("Where on the range? ") * bolditalic("Treponema") * bold(" up, ") * bolditalic("Bifidobacterium") * bold(" down")),
         subtitle = "dot: Hadza median; bar: middle half; small dots: 60 samples; ring: share missing\ngrey: reference range, middle half, median") + title_tagged() +
    theme(panel.grid = element_blank(), axis.line.y = element_blank(), axis.ticks.y = element_blank(), axis.text.y = element_text(size = F6, colour = INK),
          plot.subtitle = element_text(size = F6, colour = INK2, lineheight = 1.0, margin = margin(0, 0, 3, TAG_IND)))
}
# 2x2: the two per-sample summaries on top (how unusual, and how it scores), the two call panels below (which taxa,
# which functions).  The former panel e (key genera on the range axis) is a variant: it re-showed c's genera.
fig_hadza <- function() {
  fr <- function(p, tg) framed(p + labs(tag = tg) & TAG_THEME, col = NA)   # no rule between panels
  # r11: both rows share one column split (1 : 1), so a sits exactly above c and b above d. The earlier unequal
  # splits (1.35 : 1 and 0.91 : 1) equalised the plotting areas but left the a|b and c|d frame boundaries 18 mm
  # apart. Panel a's plotting area is kept wide by drawing "5% expected" inside the panel (see p_unusual).
  # panel a carries 6 boxes (2 layers x 3 groups) against panel b's 3, so the row is split in that ratio rather than
  # evenly: equal box widths across a and b matter more here than a lining up with c below it.
  r1 <- (fr(p_unusual(), "a") | fr(p_wi5(), "b")) + plot_layout(widths = c(1.85, 1))
  # no subtitle on d: both panels carry 12 rows and the same bar-width rule, so any extra header on one of them
  # shrinks its plotting height and the bars stop matching c's. The layer is named in the row labels already.
  r2 <- (fr(p_which("genera", "Which taxa? Eight genera often above the range, four below"), "c") |
         fr(p_which("gene families", "Which functions? Shifts in both directions"), "d")) + plot_layout(widths = c(1, 1))
  (r1 / r2 / call_key()) + plot_layout(heights = c(44, 66, 4))
}
fig_hadza5 <- function() {   # the previous five-panel version, kept as a variant
  fr <- function(p, tg) framed(p + labs(tag = tg) & TAG_THEME, col = NA)   # no rule between panels
  r1 <- (fr(p_unusual(), "a") | fr(p_wi5(), "b") | fr(p_which("genera", "Eight genera often above the range, four below"), "c")) + plot_layout(widths = c(1.14, 0.6, 1.1))
  r2 <- (fr(p_which("gene families", "Which functions? Shifts in both directions"), "d") | fr(p_where(), "e")) + plot_layout(widths = c(1.0, 1.15))
  (r1 / r2 / call_key()) + plot_layout(heights = c(62, 44, 4))
}
H5 <- 175 / 25.4
pf <- fig_hadza()
save_final(pf, "fig5", W2, H5)
if (!is.null(ROUND)) save_final(pf, paste0("fig5_", ROUND), W2, H5, sub = "variants")
save_final(fig_hadza5(), "fig5_fivepanel", W2, 170 / 25.4, sub = "variants")

# ---- variants
# the pre-round-7 main (with the US comparisons and the drivers row) is variants/fig5_preround7 / fig5_full
# deviation score (disease classifier) of the Hadza and US groups, and what moves it vs what the report names
if (FALSE) pd_ <- (free(p_score()) + plot_spacer() + plot_layout(widths = c(1, 1.2))) / fig_drivers() + plot_layout(heights = c(1, 1.1)) +
  plot_annotation(tag_levels = "a") & TAG_THEME
if (FALSE) save_final(pd_, "fig5_score_drivers", W2, 130 / 25.4, sub = "variants")
