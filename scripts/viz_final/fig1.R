# Final Figure 1: overview schematic (double column, 183 mm). Data: figures/final/data/fig1_* (scripts/viz_final/prep_fig1.py).
# Drawn with grid primitives in millimetre coordinates plus small ggplots for the real-data insets; no external images.
# Usage: Rscript scripts/viz_final/fig1.R [round_tag]   -> figures/final/fig1.{pdf,png} + variants/fig1_*.{pdf,png}
source(file.path(Filter(nzchar, c(Sys.getenv("CHECKGM_PROJECT"), "/home/classes/bios/270/khoa/meta2/project"))[1],
                 "scripts/viz_final/common.R"))
suppressPackageStartupMessages(library(grid))
CAIRO_PDF(tempfile(fileext = ".pdf"))   # text metrics of the insets measured with the device that writes the figure
args <- commandArgs(TRUE); ROUND <- if (length(args)) args[1] else NA

# ------------------------------------------------------------------ data
coh <- read_csv(file.path(D_FIN, "fig1_cohorts.csv"), show_col_types = FALSE)
dens <- read_csv(file.path(D_FIN, "fig1_density.csv"), show_col_types = FALSE)
dm <- jsonlite::fromJSON(file.path(D_FIN, "fig1_density_meta.json"))
rng <- read_csv(file.path(D_FIN, "fig1_ranges.csv"), show_col_types = FALSE)
bk <- read_csv(file.path(D_FIN, "fig1_breakdown.csv"), show_col_types = FALSE)
s3 <- read_csv(file.path(D_FIN, "fig1_scores.csv"), show_col_types = FALSE)
ss <- jsonlite::fromJSON(file.path(D_FIN, "fig1_scores_summary.json"))
FUN <- read_csv(file.path(D_FIN, "fig1_funnel.csv"), show_col_types = FALSE)
cA <- coh[coh$pipeline == "A", ]; cB <- coh[coh$pipeline == "B", ]
LA <- jsonlite::fromJSON(cA$layers); LB <- jsonlite::fromJSON(cB$layers)
fmt <- function(x) formatC(x, format = "d", big.mark = ",")
cls <- function(r) { e <- sprintf("%g", as.numeric(strsplit(r$class_lo_hi, "|", fixed = TRUE)[[1]])); n <- fmt(as.integer(strsplit(r$class_n, "|", fixed = TRUE)[[1]])); list(e = e, n = n) }
topc <- function(r) { p <- strsplit(r$top_countries, "; ")[[1]]; paste(sub("^(.*) (\\d+)$", "\\1", p), collapse = ", ") }
topn <- function(r) { p <- strsplit(r$top_countries, "; ")[[1]]; fmt(as.integer(sub("^.* (\\d+)$", "\\1", p))) }

# ------------------------------------------------------------------ grid helpers (all lengths in mm)
mm <- function(x) unit(x, "mm")
PTMM <- 0.3528
gpt <- function(size = F6, col = INK, face = "plain", lh = 1.0) gpar(fontfamily = FONT, fontsize = size, col = col, fontface = face, lineheight = lh)
TX <- function(x, y, lab, size = F6, col = INK, face = "plain", hjust = 0, vjust = 0.5, rot = 0, lh = 1.0)
  textGrob(lab, x = mm(x), y = mm(y), hjust = hjust, vjust = vjust, rot = rot, gp = gpt(size, col, face, lh))
RR <- function(x, y, w, h, fill = NA, col = NA, lwd = 0.6, r = 1.2, lty = 1)
  roundrectGrob(x = mm(x), y = mm(y), width = mm(w), height = mm(h), just = c(0, 0), r = mm(r), gp = gpar(fill = fill, col = col, lwd = lwd, lty = lty))
RC <- function(x, y, w, h, fill = NA, col = NA, lwd = 0.6)
  rectGrob(x = mm(x), y = mm(y), width = mm(w), height = mm(h), just = c(0, 0), gp = gpar(fill = fill, col = col, lwd = lwd))
AR <- function(x, y, col = INK2, lwd = 0.7, len = 1.3, head = TRUE)      # polyline arrow through points x, y
  linesGrob(mm(x), mm(y), arrow = if (head) arrow(length = mm(len), type = "closed", angle = 24) else NULL,
            gp = gpar(col = col, fill = col, lwd = lwd, linejoin = "round"))
SEG <- function(x0, y0, x1, y1, col = MUTED, lwd = 0.5, lty = 1) segmentsGrob(mm(x0), mm(y0), mm(x1), mm(y1), gp = gpar(col = col, lwd = lwd, lty = lty))
# a column of text lines, top-anchored at y; items = list(list(lab, size, face, col)); returns gList
LINES <- function(x, y, items, hjust = 0, gap = 1.22) {
  out <- gList(); yy <- y
  for (it in items) {
    s <- if (is.null(it$size)) F6 else it$size
    out <- gList(out, TX(x, yy, it$lab, s, if (is.null(it$col)) INK else it$col, if (is.null(it$face)) "plain" else it$face, hjust = hjust, vjust = 1))
    yy <- yy - s * PTMM * gap - (if (is.null(it$after)) 0 else it$after)
  }
  out
}
L <- function(lab, size = F6, face = "plain", col = INK, after = 0) list(lab = lab, size = size, face = face, col = col, after = after)
TAG <- function(x, y, lab) TX(x, y, lab, FTAG, INK, "bold", vjust = 1)
TITLE <- function(x, y, lab) TX(x, y, lab, F7, INK, "bold", vjust = 1)
GT <- function(..., vp = NULL) gTree(children = gList(...), vp = vp)
PANEL <- function(x, y, w, h, ...) gTree(children = gList(...), vp = viewport(mm(x), mm(y), mm(w), mm(h), just = c(0, 0)))
INSET <- function(p, x, y, w, h) { g <- ggplotGrob(p); g$name <- paste0("inset_", paste(sample(letters, 10, TRUE), collapse = "")); g$vp <- viewport(mm(x), mm(y), mm(w), mm(h), just = c(0, 0)); g }

# icons --------------------------------------------------------------
ell <- function(cx, cy, rx, ry, a0 = 0, a1 = 2 * pi, n = 60) { t <- seq(a0, a1, length.out = n); list(x = cx + rx * cos(t), y = cy + ry * sin(t)) }
TUBE <- function(x, y, s = 1, fill = "#B79A7A") {   # stool tube, bottom-left at x, y; ~4 x 11 mm at s = 1
  w <- 4 * s; h <- 10 * s
  GT(RR(x, y, w, h * 0.92, fill = "white", col = INK2, lwd = 0.7, r = w / 2.2),
     RR(x + 0.45 * s, y + 0.45 * s, w - 0.9 * s, h * 0.45, fill = fill, col = NA, r = (w - 0.9 * s) / 2.2),
     RC(x - 0.4 * s, y + h * 0.88, w + 0.8 * s, h * 0.17, fill = INK2, col = INK2))
}
READS <- function(x, y, w = 10, rows = 4, col = PB, seed = 3) {  # short reads, bottom-left at x, y
  set.seed(seed); out <- gList()
  for (i in seq_len(rows)) { x0 <- x + runif(1, 0, 1.6); while (x0 < x + w - 2) { l <- runif(1, 1.6, 2.4); out <- gList(out, SEG(x0, y + (i - 1) * 1.1, min(x0 + l, x + w), y + (i - 1) * 1.1, col, 1.1)); x0 <- x0 + l + 0.7 } }
  GT(out)
}
CONTIGS <- function(x, y, w = 10, col = PA) GT(SEG(x, y + 2.2, x + w * 0.95, y + 2.2, col, 1.5), SEG(x + 0.5, y + 1.1, x + w * 0.62, y + 1.1, col, 1.5),
                                            SEG(x + w * 0.7, y + 1.1, x + w, y + 1.1, col, 1.5), SEG(x + 1.2, y, x + w * 0.45, y, col, 1.5))
CYL <- function(x, y, w, h, fill, col, lwd = 0.7) {   # database cylinder, bottom-left x, y
  ry <- min(1.2, h * 0.14); top <- ell(x + w / 2, y + h - ry, w / 2, ry); bot <- ell(x + w / 2, y + ry, w / 2, ry, pi, 2 * pi)
  body <- polygonGrob(mm(c(x, bot$x, x + w, x + w, x)), mm(c(y + h - ry, bot$y, y + h - ry, y + h - ry, y + h - ry)), gp = gpar(fill = fill, col = NA))
  GT(body, linesGrob(mm(c(x, x)), mm(c(y + ry, y + h - ry)), gp = gpar(col = col, lwd = lwd)),
     linesGrob(mm(c(x + w, x + w)), mm(c(y + ry, y + h - ry)), gp = gpar(col = col, lwd = lwd)),
     linesGrob(mm(bot$x), mm(bot$y), gp = gpar(col = col, lwd = lwd)),
     polygonGrob(mm(top$x), mm(top$y), gp = gpar(fill = "white", col = col, lwd = lwd)))
}
DOC <- function(x, y, w = 7, h = 9, col = ACC) {     # report sheet with folded corner
  f <- 2
  GT(polygonGrob(mm(c(x, x, x + w - f, x + w, x + w)), mm(c(y, y + h, y + h, y + h - f, y)), gp = gpar(fill = "white", col = col, lwd = 0.8)),
     SEG(x + 1.2, y + h - 3.2, x + w - 1.6, y + h - 3.2, col, 0.6), SEG(x + 1.2, y + h - 4.8, x + w - 1.2, y + h - 4.8, MUTED, 0.6),
     SEG(x + 1.2, y + h - 6.4, x + w - 2.4, y + h - 6.4, MUTED, 0.6))
}


# ------------------------------------------------------------------ small real-data plots (round 7: 6 pt minimum, 7 pt axis titles)
th0 <- theme_final() + theme(plot.background = element_rect(fill = NA, colour = NA), panel.background = element_rect(fill = NA, colour = NA),
                             plot.margin = margin(0, 0, 0, 0), axis.text = element_text(size = F6, colour = INK2),
                             axis.title = element_text(size = F7, colour = INK))

p_density <- function() {
  d <- density(dens$x, bw = "SJ", n = 512); dd <- tibble(x = d$x, y = d$y / max(d$y))
  lo <- dm$`2_5`; hi <- dm$`97_5`
  ggplot(dd, aes(x, y)) +
    geom_area(data = filter(dd, x >= lo, x <= hi), fill = BAND) +
    geom_area(data = filter(dd, x >= dm$`25`, x <= dm$`75`), fill = IQR_C) +
    geom_line(colour = INK2, linewidth = 0.35) +
    annotate("segment", x = 0, xend = 0, y = 0, yend = 1.02, colour = MED, linewidth = MED_LW) +
    annotate("segment", x = lo, xend = hi, y = -0.08, yend = -0.08, colour = INK2, linewidth = 0.45,
             arrow = arrow(ends = "both", length = unit(1, "mm"), angle = 90)) +
    annotate("text", x = (lo + hi) / 2, y = -0.2, label = "reference range, 2.5th–97.5th percentile", size = pt(F6), family = FONT, colour = INK, vjust = 1) +
    scale_x_continuous(breaks = seq(-8, 4, 4), labels = function(b) sub("-", MINUS, b), limits = c(-10, 5.5), expand = c(0, 0)) +
    scale_y_continuous(limits = c(-0.45, 1.05), expand = c(0, 0)) +
    labs(x = "log2 fold from reference median", y = NULL) +
    th0 + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), axis.line.y = element_blank(), panel.grid.major = element_blank())   # r8: no gridlines through the range label
}

RNG_ORDER <- rev(c(rng$label))
p_ranges <- function() {
  # axis -11..12.5; a missing feature sits in the lane left of the axis; a value beyond the axis is clamped to its edge
  # and drawn with a short arrow pointing off scale (same rule for every row and both sides)
  XA <- c(-11, 12.5); LANE <- -12.6
  d <- rng %>% mutate(lab = factor(label, levels = RNG_ORDER), call5 = factor(call5, levels = names(CALLS)),
                      off = !is.na(x) & (x < XA[1] | x > XA[2]),
                      xs = ifelse(call5 %in% c("missing", "absent"), LANE, pmin(pmax(x, XA[1]), XA[2])),
                      fa = ifelse(call5 %in% c("missing", "absent"), RANGE_FADE, 1))   # range faded where the sample is not compared with it
  XL <- c(-13.8, 12.5)
  labs_y <- setNames(lapply(levels(d$lab), function(l) if (grepl("\\(K", l)) sub("^(.*) \\((K[0-9]+)\\)$", "KO \\2 \\1", l) else bquote("genus" ~ italic(.(l)))), levels(d$lab))
  ggplot(d, aes(y = lab)) +
    annotate("rect", xmin = -Inf, xmax = Inf, ymin = 0.5, ymax = 2.5, fill = NEUT_BG) +
    geom_segment(aes(x = lo, xend = hi, yend = lab, alpha = fa), colour = BAND, linewidth = 3.4) +
    geom_segment(aes(x = q1, xend = q3, yend = lab, alpha = fa), colour = IQR_C, linewidth = 3.4) +
    geom_segment(aes(x = 0, xend = 0, y = as.numeric(lab) - 0.3, yend = as.numeric(lab) + 0.3, alpha = fa), colour = MED, linewidth = MED_LW) +
    scale_alpha_identity() +
    geom_segment(data = filter(d, off), aes(x = xs + sign(x) * 0.8, xend = xs + sign(x) * 2.1, yend = lab, colour = call5), linewidth = 0.5,
                 arrow = arrow(length = unit(1, "mm"), type = "closed", angle = 30)) +
    geom_point(data = filter(d, call5 %in% c("below", "above")), aes(x = xs, fill = call5, shape = call5), size = 2.4, colour = INK2, stroke = 0.35) +
    geom_point(data = filter(d, call5 == "absent"), aes(x = xs), shape = 22, size = 1.8, fill = C_ABS, colour = MUTED, stroke = 0.35) +
    geom_point(data = filter(d, call5 == "within"), aes(x = xs), shape = 21, size = 2.0, fill = C_WITHIN, colour = INK2, stroke = 0.35) +
    geom_point(data = filter(d, call5 == "missing"), aes(x = xs), shape = 21, size = 2.2, fill = C_MISS, colour = "white", stroke = 0.35) +
    geom_text(aes(x = XL[2] + 1, label = statement, colour = call5), hjust = 0, size = pt(F6), family = FONT,
              fontface = ifelse(d$call5 %in% c("within", "absent"), "plain", "bold")) +
    scale_fill_manual(values = CALLS, guide = "none") + scale_colour_manual(values = CALL_TXT, guide = "none") +
    scale_shape_manual(values = c(below = 25, above = 24), guide = "none") +
    scale_y_discrete(labels = labs_y) +
    scale_x_continuous(breaks = seq(-10, 10, 5), labels = function(b) sub("-", MINUS, b), expand = c(0, 0)) +
    coord_cartesian(xlim = XL, clip = "off") +
    labs(x = "log2 fold from reference median", y = NULL) +
    th0 + theme(panel.grid.major.y = element_blank(), panel.grid.major.x = element_line(colour = GRID, linewidth = 0.3),
                axis.line.y = element_blank(), axis.ticks.y = element_blank(),
                axis.text.y = element_text(size = F6, colour = INK, lineheight = 0.9),
                plot.margin = margin(0, 33 / 0.3528, 0, 0))   # right room for the statements (33 mm)
}

p_breakdown <- function() {
  d <- bk %>% mutate(call = factor(call, levels = rev(c("missing", "below", "within", "above"))),
                     group = factor(group, levels = c("reference adults", "this sample")),
                     layer = factor(layer, levels = c("bacterial genera", "gene families (KOs)"),
                                    labels = c("genera", "gene families")))
  ggplot(d, aes(x = share * 100, y = group, fill = call)) +
    geom_col(width = 0.74, colour = "white", linewidth = 0.15) +
    facet_wrap(~layer, ncol = 1) +
    scale_fill_manual(values = CALLS, guide = "none") +
    scale_y_discrete(labels = c("this sample" = "this sample", "reference adults" = "reference")) +
    scale_x_continuous(breaks = seq(0, 100, 25), expand = c(0, 0)) +
    labs(x = "calls (% of called features)", y = NULL) +
    th0 + theme(panel.grid.major.y = element_blank(), panel.grid.major.x = element_line(colour = GRID, linewidth = 0.3),
                axis.text.y = element_text(size = F6, colour = INK),
                strip.text = element_text(size = F6, face = "bold", colour = INK, margin = margin(1.5, 0, 1, 0)), panel.spacing = unit(1, "mm"),
                axis.line.y = element_blank(), axis.ticks.y = element_blank())
}

p_fracout <- function() {
  r <- filter(s3, metric == "fraction outside", group == "reference adults")
  x0 <- ss$frac_outside_genus_pct
  ggplot(r, aes(x = pmin(value, 29.5))) +
    geom_histogram(binwidth = 1, boundary = 0, fill = CTX, colour = "white", linewidth = 0.1) +
    annotate("segment", x = x0, xend = x0, y = 0, yend = Inf, colour = ACC, linewidth = 0.7) +
    # r8: labels on a white ground (no border) so the vertical gridlines stop at the text
    annotate("label", x = x0 + 0.7, y = Inf, vjust = 1.05, hjust = 0, size = pt(F6), family = FONT, colour = ACC, lineheight = 0.95, fontface = "bold",
             fill = "white", linewidth = 0, label.padding = unit(0.8, "pt"), label.r = unit(0, "pt"),
             label = sprintf("this sample: %.1f%%,\nabove %.0f%% of reference adults", x0, floor(ss$frac_outside_ref_pctile))) +
    annotate("label", x = 29.5, y = 0.3 * max(table(cut(pmin(r$value, 29.5), seq(0, 30, 1)))), hjust = 1, vjust = 0, size = pt(F6), family = FONT, colour = INK2,
             fill = "white", linewidth = 0, label.padding = unit(0.8, "pt"), label.r = unit(0, "pt"),
             lineheight = 0.95, label = sprintf("grey: reference adults (n = %s)", fmt(ss$n_ref))) +
    scale_x_continuous(limits = c(0, 30), breaks = seq(0, 30, 10), expand = c(0, 0)) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.05)), breaks = NULL) +
    labs(x = ax_fo("genera"), y = NULL) +
    th0 + theme(panel.grid.major.y = element_blank(), axis.line.y = element_blank())
}

p_devscore <- function() {
  r <- filter(s3, metric == "deviation score") %>% mutate(value = -value,                 # checkGM-WI = -(deviation score)
                                                         group = factor(group, levels = c("controls", "cases")),
                                                         me = !is.na(sample) & sample == "MGYA00694698")
  # checkGM-WI on the healthy percentile, as in Figs 3a, 3c and 5b
  WIP1 <- read_csv(file.path(P, "results/s20/wi_percentile_samples_assembly.csv"), show_col_types = FALSE)
  r <- r %>% mutate(value = WIP1$p[match(sample, WIP1$analysis_id)])
  stopifnot(!anyNA(r$value))
  set.seed(7)
  ggplot(r, aes(x = value, y = group)) +
    geom_boxplot(outlier.shape = NA, width = 0.6, linewidth = 0.3, colour = MUTED, fill = NA) +
    geom_point(data = filter(r, !me), aes(colour = group), position = position_jitter(height = 0.15, width = 0), size = 0.7, alpha = 0.55, stroke = 0) +
    geom_point(data = filter(r, me), shape = 21, size = 2.8, fill = ACC, colour = "white", stroke = 0.45) +
    annotate("label", x = WIP1$p[match("MGYA00694698", WIP1$analysis_id)], y = 2.55, label = "this sample", size = pt(F6), family = FONT, colour = ACC, fontface = "bold", vjust = 0,
             fill = "white", linewidth = 0, label.padding = unit(0.8, "pt"), label.r = unit(0, "pt")) +   # r8: clear of the case dots and gridlines
    scale_colour_manual(values = c(controls = COL_COMP, cases = COL_FOCUS), guide = "none") +
    scale_y_discrete(labels = c(controls = sprintf("controls (%d)", ss$dev_n_controls), cases = sprintf("cases (%d)", ss$dev_n_cases)),
                     expand = expansion(add = c(0.6, 0.85))) +
    scale_x_continuous(breaks = seq(0, 100, 25), limits = c(0, 100)) +
    coord_cartesian(clip = "off") +
    labs(x = AX_WI_PCT, y = NULL) +
    th0 + theme(panel.grid.major.y = element_blank(), axis.text.y = element_text(colour = INK), axis.line.y = element_blank(), axis.ticks.y = element_blank())
}

# ------------------------------------------------------------------ panel a: pipelines (tool names only; versions in the caption)
STEP <- function(x, y, w, h, title, lines, col, lty = 1) {
  GT(RR(x, y, w, h, fill = "white", col = col, lwd = 0.7, lty = lty),
     LINES(x + 1.4, y + h - 1.3, c(list(L(title, F7, "bold", col, after = 0.3)), lapply(lines, function(l) L(l, F6, "plain", INK)))))
}
panel_a <- function(W = 180, H = 46) {
  top <- H - 1
  x0 <- 17; xr <- W - 47
  ns <- 4; gap <- 3.4; sw <- (xr - x0 - 2.6 - gap * (ns - 1)) / ns; sx <- x0 + 1.3 + (0:3) * (sw + gap)
  laneH <- 17.5; yA <- top - 6 - laneH; yB <- yA - laneH - 2.5
  bh <- 11.2
  g <- gList(TAG(0, top + 0.5, "a"), TX(5, top, "Each pipeline reproduces how its reference was measured", FT, INK, "bold", vjust = 1),
    RR(x0, yA, xr - x0, laneH, fill = PA_BG, col = NA), RR(x0, yB, xr - x0, laneH, fill = PB_BG, col = NA),
    TX(x0 + 1.4, yA + laneH - 1.2, "Assembly-based pipeline (MGnify v5)", F7, PA, "bold", vjust = 1),
    TX(x0 + 1.4, yB + laneH - 1.2, "Read-based pipeline (curatedMetagenomicData 3)", F7, PB, "bold", vjust = 1))
  ym <- (yA + yB + laneH) / 2
  g <- gList(g, TUBE(3.5, ym - 2, 0.95), TX(5.4, ym - 3.6, "stool\nmetagenome", F6, INK2, hjust = 0.5, vjust = 1, lh = 0.95),
             AR(c(8.3, 12, 12, x0 + 1.1), c(ym + 2.5, ym + 2.5, yA + 1 + bh / 2, yA + 1 + bh / 2), INK2),
             AR(c(12, 12, x0 + 1.1), c(ym + 2.5, yB + 1 + bh / 2, yB + 1 + bh / 2), INK2))
  by <- yA + 1; byB <- yB + 1
  A <- list(list("Assembly", c("metaSPAdes", "or MEGAHIT")), list("Gene calling", c("Prodigal +", "FragGeneScan")),
            list("Annotation", c("DIAMOND, KOfam,", "eggNOG-mapper")), list("Quantification", c("coverage-", "weighted")))
  B <- list(list("Profiling", c("MetaPhlAn 3", "")), list("Function", c("HUMAnN 3", "(optional)")),
            list("Import", c("UniRef90 → KO", "(optional)")), list("Quantification", c("relative", "abundance")))
  for (i in 1:4) g <- gList(g, STEP(sx[i], by, sw, bh, A[[i]][[1]], A[[i]][[2]], PA),
                            STEP(sx[i], byB, sw, bh, B[[i]][[1]], B[[i]][[2]][nzchar(B[[i]][[2]])], PB, lty = if (i %in% 2:3) 2 else 1))
  for (i in 1:3) g <- gList(g, AR(c(sx[i] + sw + 0.2, sx[i + 1] - 0.3), rep(by + bh / 2, 2), PA), AR(c(sx[i] + sw + 0.2, sx[i + 1] - 0.3), rep(byB + bh / 2, 2), PB))
  # shared outputs (neutral: context for panel c)
  ox <- xr + 4; oy <- yB; ow <- W - ox; oh <- yA + laneH - yB
  g <- gList(g, RR(ox, oy, ow, oh, fill = "white", col = MUTED, lwd = 0.6),
             TX(ox + 1.8, oy + oh - 1.3, "The same three layers", F7, INK, "bold", vjust = 1),
             AR(c(sx[4] + sw + 0.2, ox - 0.3), rep(by + bh / 2, 2), PA), AR(c(sx[4] + sw + 0.2, ox - 0.3), rep(byB + bh / 2, 2), PB))
  rows <- list(c("Taxonomy", "families, genera"), c("Gene families", "KEGG orthologs (KO)"), c("Pathways", "KEGG modules | MetaCyc"))
  for (i in 1:3) g <- gList(g, LINES(ox + 1.8, oy + oh - 7 - (i - 1) * 10.5, list(L(rows[[i]][1], F7, "bold", INK2, after = 0.1), L(rows[[i]][2], F6, "plain", INK))))
  g
}

# ------------------------------------------------------------------ panel b: references (counts and storage; selection rules in the caption)
BASE <- function(x, y, w, h, r, L_, col, bg, head, l3, mib) {
  GT(RR(x, y, w, h, fill = bg, col = NA), RC(x, y, 1.2, h, fill = col, col = NA),
     LINES(x + 3, y + h - 1.3, list(
       L(head, F7, "bold", col, after = 0.3),
       L(sprintf("%s healthy adults · %d studies · %d countries", fmt(r$n_adults), r$n_studies, r$n_countries), F7, "bold", INK, after = 0.2),
       L(l3, F6), L(mib, F6, "plain", INK2))),
     CYL(x + w - 10, y + (h - 9) / 2, 7, 9, "white", col))
}
panel_b <- function(W = 180, H = 40) {
  top <- H - 1; cw <- 100; ch <- (top - 6 - 2.5) / 2
  yA <- top - 6 - ch; yB <- yA - 2.5 - ch
  g <- gList(TAG(0, top + 0.5, "b"), TX(5, top, "Reference ranges come from healthy adults measured the same way", FT, INK, "bold", vjust = 1),
    BASE(0, yA, cw, ch, cA, LA, PA, PA_BG, "Assembly baseline",
         sprintf("%s families, %s genera, %s gene families", fmt(LA$taxonomy_family), fmt(LA$taxonomy_genus), fmt(LA$ko_eggnog + LA$ko_kofam + LA$pfam + LA$module)),
         sprintf("%.1f MiB of statistics", cA$stored_mib)),
    BASE(0, yB, cw, ch, cB, LB, PB, PB_BG, "Read baseline",
         sprintf("%s families, %s genera, %s species, %s gene families", LB$taxonomy_family, LB$taxonomy_genus, LB$taxonomy_species, fmt(LB$ko_humann)),
         sprintf("%.1f MiB of statistics", cB$stored_mib)))
  dx <- cw + 4; dw <- W - dx
  g <- gList(g, RR(dx, yB, dw, yA + ch - yB, fill = "white", col = MUTED, lwd = 0.6),
    TX(dx + 1.8, yA + ch - 1.3, "Stored per feature, never per sample", F7, INK, "bold", vjust = 1),
    TX(dx + 1.8, yA + ch - 4.6, expression("percentiles among carriers, and prevalence; e.g. " * italic("Blautia")), F6, INK2, vjust = 1),
    INSET(p_density(), dx + 2.5, yB + 1.2, dw - 5, yA + ch - yB - 9))
  g
}

# ------------------------------------------------------------------ panel c: the report (the punchline: most of the height)
FLOW_V <- function(x, y, w, h) {   # vertical flow: sample -> pipeline -> bundle -> report (x, y bottom-left; h ~ 80)
  cx <- x + w / 2; t <- y + h
  GT(TUBE(cx - 2, t - 11, 0.95), TX(cx, t - 12.6, "new sample", F6, INK2, hjust = 0.5, vjust = 1),
     AR(c(cx, cx), c(t - 15.6, t - 19.6), INK2),
     RR(x, t - 28.5, w / 2, 8, fill = PA_BG, col = NA, r = 1), RR(x + w / 2, t - 28.5, w / 2, 8, fill = PB_BG, col = NA, r = 1),
     TX(x + w / 4, t - 24.5, "assembly", F6, PA, "bold", hjust = 0.5), TX(x + 3 * w / 4, t - 24.5, "read", F6, PB, "bold", hjust = 0.5),
     TX(cx, t - 30, "either pipeline", F6, INK2, hjust = 0.5, vjust = 1),
     AR(c(cx, cx), c(t - 33.2, t - 37.2), INK2),
     CYL(cx - 4, t - 48.5, 8, 10, NEUT_BG, INK2),
     TX(cx, t - 50, "its bundle:\npercentile\nper feature", F6, INK2, hjust = 0.5, vjust = 1, lh = 0.95),
     AR(c(cx, cx), c(t - 58.6, t - 62.6), INK2),
     DOC(cx - 3.5, t - 72.5, 7, 9), TX(cx, t - 74, "report", F6, ACC, "bold", hjust = 0.5, vjust = 1))
}
HDR <- function(x, y, lab) TX(x, y, lab, F7, ACC, "bold", vjust = 1)
RANGE_KEY <- function(x, y) GT(   # band, middle half, median (as drawn in section 1)
  RC(x, y - 1.1, 6, 2.2, fill = BAND, col = NA), RC(x + 1.8, y - 1.1, 2.4, 2.2, fill = IQR_C, col = NA), SEG(x + 3, y - 1.4, x + 3, y + 1.4, MED, MED_LW * 2.2),
  TX(x + 7.2, y, "reference range (2.5th–97.5th percentile), middle half and median", F6, INK2))

panel_c_card <- function(W = 180, H = 112) {
  top <- H - 1
  fx <- 0; fw <- 21; rx <- fw + 4; rw <- W - rx
  ry <- 0; rh <- top - 6.5
  g <- gList(TAG(0, top + 0.5, "c"), TX(5, top, "Every feature of a new sample becomes a named, calibrated statement", FT, INK, "bold", vjust = 1),
             FLOW_V(fx, ry + rh - 80, fw, 80), AR(c(fx + fw / 2 + 4.2, rx - 0.4), c(ry + rh - 80 + 11.5, ry + rh - 80 + 11.5), ACC),
             RR(rx, ry, rw, rh, fill = "white", col = ACC, lwd = 0.9, r = 1.6),
             RC(rx + 0.4, ry + rh - 6.6, rw - 0.8, 6.2, fill = "#EFEAF6", col = NA),
             TX(rx + 2.2, ry + rh - 3.5, "checkGM report", FT, ACC, "bold", vjust = 0.5),
             TX(rx + 27, ry + rh - 3.5, bquote(italic("C. difficile") * " case MGYA00694698 · assembly pipeline · reference rebuilt without its study"), F6, INK, vjust = 0.5))
  ix <- rx + 2.5; iw <- rw - 5; it <- ry + rh - 9
  w1 <- 95; x2 <- ix + w1 + 4; w2 <- iw - w1 - 4
  yS <- ry + 7.5            # bottom of the scores row (call key below it)
  hS <- 30                  # scores row height
  tS <- yS + hS + 4.5       # top of scores header
  g <- gList(g,
    HDR(ix, it, "1  Each feature against its reference range"),
    RANGE_KEY(ix + 0.5, it - 5),
    INSET(p_ranges(), ix, tS + 2, w1, it - 8 - tS - 2),
    SEG(x2 - 2, tS + 2, x2 - 2, it, GRID, 0.6),
    HDR(x2, it, "2  Share of features in each call"),
    INSET(p_breakdown(), x2, tS + 2, w2, it - 4 - tS - 2),
    SEG(ix, tS + 1.2, ix + iw, tS + 1.2, GRID, 0.6),
    HDR(ix, tS - 0.5, "3  Two per-sample summaries: checkGM-FO and checkGM-WI"),
    INSET(p_fracout(), ix, yS, iw / 2 - 6, hS),
    INSET(p_devscore(), ix + iw / 2 + 2, yS, iw / 2 - 2, hS),
    gTree(children = gList(call_key_grob(c("missing", "below", "within", "above", "absent"))), vp = viewport(mm(rx), mm(ry + 1), mm(rw), mm(4.5), just = c(0, 0))))
  g
}

# ------------------------------------------------------------------ assemble
compose <- function(panels, W, H) {   # panels: list of list(grob, x, y, w, h) in mm from bottom-left of the page
  ch <- do.call(gList, lapply(panels, function(p) gTree(children = p$g, vp = viewport(mm(p$x), mm(p$y), mm(p$w), mm(p$h), just = c(0, 0)))))
  wrap_elements(full = gTree(children = ch)) & theme(plot.margin = margin(0, 0, 0, 0), plot.background = element_rect(fill = "white", colour = NA))
}
M <- 1.5   # outer margin (mm)
variant_stacked <- function(hA = 46, hB = 40, hC = 114, gapv = 4.5) {
  W <- 183; H <- hA + hB + hC + 2 * gapv + 2 * M; Wi <- W - 2 * M
  list(p = compose(list(list(g = panel_a(Wi, hA), x = M, y = M + hC + hB + 2 * gapv, w = Wi, h = hA),
                        list(g = panel_b(Wi, hB), x = M, y = M + hC + gapv, w = Wi, h = hB),
                        list(g = panel_c_card(Wi, hC), x = M, y = M, w = Wi, h = hC)), W, H), W = W, H = H)
}

# ------------------------------------------------------------------ write (round 7: the stacked card only; the older flow / side variants are kept as rendered before round 7)
v <- variant_stacked()
save_final(v$p, "fig1_stacked_card", w = v$W / 25.4, h = v$H / 25.4, sub = "variants")
if (!is.na(ROUND)) save_final(v$p, paste0("fig1_", ROUND), w = v$W / 25.4, h = v$H / 25.4, sub = "variants")
save_final(v$p, "fig1", w = v$W / 25.4, h = v$H / 25.4)
