#!/usr/bin/env Rscript
# Figures 1-5 of the two-column paper, drawn with ggplot2 + patchwork from the tidy tables that scripts/viz2/prep.py writes to
# figures/v2/data. One theme and one palette throughout:
#   navy = below the reference range (light navy = expected but missing), dark red = above it, grey = within;
#   violet = checkGM, greys = comparators; teal / ochre = assembly / read pipeline (schematics and curation only).
# Usage: Rscript scripts/viz2/figures.R [fig1 fig2 ...]   (default: all). Output: figures/v2/figN.pdf (+ .png preview, 300 dpi).
#        Rscript scripts/viz2/figures.R --bicob [fig1 ...]  BICOB 2027 versions (122 mm wide, 8 pt) to figures/bicob/ (see end).
suppressPackageStartupMessages({library(ggplot2); library(patchwork); library(dplyr); library(tidyr); library(readr); library(scales)})
options(readr.show_col_types = FALSE, dplyr.summarise.inform = FALSE)
# the project root comes from the environment, as the README documents, and falls back to the tree this was written in
P <- Filter(nzchar, c(Sys.getenv("CHECKGM_PROJECT"), Sys.getenv("REFMB_PROJECT"), "/home/classes/bios/270/khoa/meta2/project"))[1]
D <- file.path(P, "figures/v2/data"); OUT <- file.path(P, "figures/v2")
FONT <- "Lato"   # a Canva font, so the figures can be reworked there; the guard below catches a fallback
SINGLE <- 3.5; DOUBLE <- 7.16                                       # IEEE column and page widths (in)

INK <- "#1A1A1A"; INK2 <- "#4D4D4D"; MUTED <- "#7F7F7F"; AXIS <- "#A6A6A6"; GRID <- "#ECECEC"
BAND <- "#EBEBEB"; IQR <- "#D3D3D3"; MED <- "#555555"
LOW <- "#3C5488"; LOW_L <- "#B4BDD4"; HIGH <- "#8A322C"; WITHIN <- "#8E8E8E"
ACC <- "#5E3C99"; GREY_D <- "#4A4A4A"; GREY_M <- "#8C8C8C"; GREY_L <- "#BDBDBD"
PA <- "#2C7C84"; PA_BG <- "#E3EFF0"; PB <- "#A8761E"; PB_BG <- "#F5ECDA"; NEUT_BG <- "#F4F4F4"
pt <- function(x) x / .pt                                            # font size in pt -> ggplot text size (mm)
MINUS <- "−"

theme_checkgm <- function(base = 7) {
  theme_minimal(base_size = base, base_family = FONT) %+replace% theme(
    text = element_text(colour = INK, family = FONT, size = base),
    axis.text = element_text(size = base - 0.5, colour = INK2), axis.title = element_text(size = base, colour = INK),
    axis.title.x = element_text(margin = margin(t = 3)), axis.title.y = element_text(margin = margin(r = 3), angle = 90),
    axis.line = element_line(colour = AXIS, linewidth = 0.3), axis.ticks = element_line(colour = AXIS, linewidth = 0.3),
    axis.ticks.length = unit(1.6, "pt"),
    panel.grid.major = element_line(colour = GRID, linewidth = 0.25), panel.grid.minor = element_blank(),
    strip.text = element_text(size = base, face = "bold", hjust = 0, colour = INK, margin = margin(2, 0, 2, 0)),
    legend.text = element_text(size = base - 0.5), legend.title = element_text(size = base - 0.5, colour = INK2),
    legend.key.size = unit(7, "pt"), legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(3, "pt"),
    plot.title = element_text(size = base, face = "bold", hjust = 0, margin = margin(0, 0, 3, 0)),
    plot.subtitle = element_text(size = base - 0.5, hjust = 0, colour = INK2, margin = margin(0, 0, 3, 0)),
    plot.tag = element_text(size = base + 2, face = "bold"),
    plot.margin = margin(2, 4, 2, 2))
}
theme_set(theme_checkgm())
tags <- function() plot_annotation(tag_levels = "a") & theme(plot.tag = element_text(size = 9, face = "bold", family = FONT, hjust = 0, vjust = 1))

save_fig <- function(p, name, w, h) {
  ggsave(file.path(OUT, paste0(name, ".pdf")), p, width = w, height = h, units = "in", device = cairo_pdf)
  ggsave(file.path(OUT, paste0(name, ".png")), p, width = w, height = h, units = "in", dpi = 300, device = ragg::agg_png, bg = "white")
  message("wrote ", name)
}
jnum <- function(path) {                                             # flat JSON of numbers -> named list (no jsonlite needed)
  j <- paste(readLines(path, warn = FALSE), collapse = ""); kv <- regmatches(j, gregexpr('"[^"]+": *[-0-9.eE]+', j))[[1]]
  setNames(as.list(as.numeric(sub('.*: *', '', kv))), gsub('"|:.*', '', kv))
}
fold_lab <- function(x) {                                            # log2 difference -> "139x lower"
  f <- 2^abs(x); s <- ifelse(f >= 10, comma(round(f)), sprintf("%.1f", f)); paste0(s, "× ", ifelse(x < 0, "lower", "higher"))
}
pct_lab <- function(p) ifelse(p <= 1, "below the 1st percentile", ifelse(p >= 99, "above the 99th percentile", paste(ordinal(round(p)), "percentile")))
log2_axis <- function(br) ifelse(br == 0, "typical", ifelse(br > 0, paste0(2^br, "×"), paste0("1/", 2^-br)))
# discrete-axis labeller that italicises the taxon names in `ital`, so families and genera are set the same way in the
# figures as in the text; everything else (gene and pathway names) stays roman
ital_lab <- function(ital) function(br) as.expression(lapply(br, function(n) if (n %in% ital) bquote(italic(.(n))) else bquote(.(n))))

# ---- schematic helpers. The schematics (figs 1a, 2a) are laid out in a unit that renders as the same length in x and in
# y, which coord_cartesian does not give: pinning the patchwork row to H inches leaves the row H + 0.152 in tall, so the
# y unit came out 1.17x the x unit and neither the round corners nor the text block inside a box was what it claimed to
# be. coord_fixed is used instead, and the row is pinned to the inches the canvas then needs. Two numbers are measured in
# the rendered PDF rather than derived: patchwork insets the assembled figure by MARG on every side, which leaves PTU
# points for each unit of a DOUBLE-wide canvas, and gives the pinned row that inset back at top and bottom. Only the
# point-to-unit conversions below depend on them, so a few per cent would move a text block by a quarter of a point, and
# pinning slightly tall merely centres the canvas in its row whereas pinning short would also narrow it.
MARG <- 5.48; PTU <- 70.40
U <- function(p) p / PTU                                             # real points -> canvas units
pin_row <- function(H) unit(c(H * PTU / 72 - 2 * MARG / 72 + 0.007, 1), c("in", "null"))
rr <- function(x0, x1, y0, y1, r = 0.035, n = 7) {
  a <- seq(0, pi / 2, length.out = n)
  data.frame(x = c(x1 - r + r * cos(a), x0 + r - r * sin(a), x0 + r - r * cos(a), x1 - r + r * sin(a)),
             y = c(y1 - r + r * sin(a), y1 - r + r * cos(a), y0 + r - r * sin(a), y0 + r - r * cos(a)))
}
box <- function(x0, x1, y0, y1, title, sub = NULL, fill = "white", col = INK2, lty = "solid", ts = 6.8, ss = 6.2, hj = 0.5) {
  xc <- if (hj == 0) x0 + 0.06 else (x0 + x1) / 2; yc <- (y0 + y1) / 2
  L <- list(geom_polygon(data = rr(x0, x1, y0, y1), aes(x, y), fill = fill, colour = col, linewidth = 0.35, linetype = lty, inherit.aes = FALSE))
  ns <- if (is.null(sub)) 0 else length(strsplit(sub, "\n")[[1]])
  # the block is measured in points, where the type is: a line box is one font size tall and grid sets successive lines
  # 1.2 sizes apart, so the title's box plus its leading is 1.35 sizes. Centring the block on the box then needs only the
  # point-to-unit conversion, and both gaps come out equal instead of 2.4 pt above the text and 5.0 pt below it.
  th <- ts * 1.35; blk <- if (ns > 0) th + ss + (ns - 1) * ss * 1.2 else ts
  L <- c(L, annotate("text", xc, yc + U(blk) / 2, label = title, size = pt(ts), fontface = "bold", family = FONT, colour = INK, vjust = 1, hjust = hj, lineheight = 0.95))
  if (ns > 0) L <- c(L, annotate("text", xc, yc + U(blk) / 2 - U(th), label = sub, size = pt(ss), family = FONT, colour = INK2, vjust = 1, hjust = hj, lineheight = 1.0))
  L
}
arr <- function(x0, y0, x1, y1, col = INK2) annotate("segment", x = x0, y = y0, xend = x1, yend = y1, colour = col, linewidth = 0.4,
                                                      arrow = arrow(length = unit(3.2, "pt"), type = "closed", angle = 25))
seg <- function(x0, y0, x1, y1, col = INK2) annotate("segment", x = x0, y = y0, xend = x1, yend = y1, colour = col, linewidth = 0.4)
canvas <- function(w, h) ggplot() + coord_fixed(ratio = 1, xlim = c(0, w), ylim = c(0, h), expand = FALSE, clip = "off") + theme_void(base_family = FONT) +
  theme(plot.margin = margin(0, 0, 0, 0), plot.tag = element_text(size = 9, face = "bold"), plot.tag.position = c(0.004, 0.985))
range_row <- function(x0, x1, y, lo, q1, q3, hi, med, s, col) list(   # mini healthy-range glyph for the schematics
  annotate("rect", xmin = lo, xmax = hi, ymin = y - 0.035, ymax = y + 0.035, fill = BAND),
  annotate("rect", xmin = q1, xmax = q3, ymin = y - 0.035, ymax = y + 0.035, fill = IQR),
  annotate("segment", x = med, xend = med, y = y - 0.05, yend = y + 0.05, colour = MED, linewidth = 0.45),
  annotate("point", x = s, y = y, colour = "white", fill = col, shape = 21, size = 1.9, stroke = 0.3))

# ======================================================================================== Figure 1: overview + one report
fig1 <- function() {
  W <- DOUBLE; H <- 1.02
  reads <- data.frame(x = 0.70 + c(0, .05, .02, .07, .01, .05, .03), y = seq(0.36, 0.72, length.out = 7), len = c(.25, .2, .27, .18, .24, .21, .26))
  a <- canvas(W, H) +
    geom_polygon(data = rr(0.26, 0.48, 0.32, 0.70, r = 0.08), aes(x, y), fill = "#CDB49A", colour = INK2, linewidth = 0.35) +
    annotate("rect", xmin = 0.23, xmax = 0.51, ymin = 0.68, ymax = 0.77, fill = INK2) +
    geom_segment(data = reads, aes(x = x, xend = x + len, y = y, yend = y), colour = c(MUTED, GREY_L)[rep(1:2, 4)][1:7], linewidth = 0.9, lineend = "round") +
    annotate("text", 0.6, 0.17, label = "gut metagenome\n(raw reads)", size = pt(6.5), family = FONT, colour = INK, lineheight = 0.95) +
    seg(1.03, 0.52, 1.12, 0.52) + seg(1.12, 0.275, 1.12, 0.755) + arr(1.12, 0.755, 1.24, 0.755) + arr(1.12, 0.275, 1.24, 0.275) +
    box(1.25, 2.95, 0.56, 0.95, "assembly pipeline", "MGnify v5 workflow: assemble,\ncall genes, annotate", PA_BG, PA) +
    box(1.25, 2.95, 0.08, 0.47, "read pipeline", "curatedMetagenomicData 3 workflow:\nMetaPhlAn 3 and HUMAnN 3", PB_BG, PB) +
    arr(2.97, 0.755, 3.19, 0.755) + arr(2.97, 0.275, 3.19, 0.275) +
    box(3.2, 4.88, 0.56, 0.95, "scored against the reference", "1,941 adults, 26 studies;\nstatistics only, no samples", NEUT_BG, PA) +
    box(3.2, 4.88, 0.08, 0.47, "scored against the reference", "6,494 adults, 19 studies;\nstatistics only, no samples", NEUT_BG, PB) +
    seg(4.9, 0.755, 4.99, 0.755) + seg(4.9, 0.275, 4.99, 0.275) + seg(4.99, 0.275, 4.99, 0.755) + arr(4.99, 0.515, 5.11, 0.515) +
    # The schematic used to end in a thumbnail of the report, which panel (c) draws properly and Fig. 3 draws for a
    # whole cohort: three renderings of one idea inside one figure. The last step is the pair of outputs instead, which
    # is also what the flow was missing, the deviation score having appeared nowhere in it.
    box(5.12, 7.13, 0.56, 0.95, "a report for every feature",
        "percentile, and a call of within,\nbelow or above the range (c)", NEUT_BG, INK2) +
    box(5.12, 7.13, 0.08, 0.47, "a wellness index, checkGM-WI",
        "one number per sample,\nweighted over its percentiles", NEUT_BG, ACC)

  # b: how one feature is placed
  m <- jnum(file.path(D, "f1_density_meta.json")); dz <- read_csv(file.path(D, "f1_density.csv"))
  dd <- density(dz$x, adjust = 1.1, n = 1024); dd <- data.frame(x = dd$x, y = dd$y / max(dd$y)); dd <- dd[dd$x > -10.5 & dd$x < 5.5, ]
  inb <- dd[dd$x >= m[["2_5"]] & dd$x <= m[["97_5"]], ]
  b <- ggplot(dd, aes(x, y)) + geom_area(data = inb, fill = BAND) + geom_line(colour = INK2, linewidth = 0.4) +
    # the percentile ticks sit a little below the top of the plotting window, which keeps them clear of the second line of
    # the annotation that labels the sample; the two shared a column and their glyphs interleaved
    annotate("segment", x = c(m[["2_5"]], m[["97_5"]]), xend = c(m[["2_5"]], m[["97_5"]]), y = 0, yend = 1.04, colour = MUTED, linewidth = 0.3, linetype = "22") +
    annotate("text", x = c(m[["2_5"]], m[["97_5"]]), y = 1.07, label = c("2.5th", "97.5th"), size = pt(6), family = FONT, colour = INK2, vjust = 0) +
    annotate("text", x = 0.4, y = 0.27, label = "reference\nrange", size = pt(6.2), family = FONT, colour = INK2, lineheight = 0.95) +
    annotate("segment", x = m$sample, xend = m$sample, y = 0, yend = 1.33, colour = LOW, linewidth = 0.6) +
    annotate("point", x = m$sample, y = 0, colour = "white", fill = LOW, shape = 21, size = 2.2, stroke = 0.3) +
    annotate("text", x = m$sample + 0.3, y = 1.6, label = paste0("this sample: ", fold_lab(m$sample), "\n(", pct_lab(m$pct), ")"), hjust = 0, vjust = 1,
             size = pt(6.2), family = FONT, colour = LOW, lineheight = 0.95) +
    scale_x_continuous(breaks = c(-8, -4, 0, 4), labels = log2_axis, limits = c(-10.5, 5.5), expand = c(0, 0)) +
    scale_y_continuous(limits = c(0, 1.62), expand = c(0, 0)) +
    # The axis names its unit. For a family the plotted quantity is a difference of centred log-ratios (prep.py writes
    # (clr - p50)/log 2, and refmb/normalize.py defines clr = log p - mean log p over the basis), so 2^x is the ratio of
    # CLR-normalised values, not the ratio of relative abundances: this sample's Blautia is far lower on that
    # scale and 59x lower on proportion_mapped against the pool median. The band, the ticks and the percentile all live in
    # the same CLR space, which is the only space the shipped reference stores for taxa, so the unit is named rather than
    # the number changed.
    # two lines: the one-line form is 170 pt wide against the 136 pt this panel can give an axis title, and the leading
    # word was being clipped at the figure's left edge
    labs(x = "relative to the reference median\n(centred log-ratio)", y = NULL,
         title = expression(bold("placing one feature: ") * bolditalic("Blautia"))) +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), axis.line.y = element_blank(), panel.grid = element_blank(), panel.grid.major = element_blank())

  # c: the report for the same sample (bars clipped to the axis range)
  XL <- c(-14, 8.5); cl <- function(v) pmin(pmax(v, XL[1]), XL[2])
  r <- read_csv(file.path(D, "f1_report.csv")) %>% mutate(call = ifelse(is.na(x), "absent", call))
  r$label <- sub("^lysine racemase.*", "lysine racemase (K20707)", r$label); r$label <- sub("^ECF sigma.*", "ECF sigma factor (K03088)", r$label)
  # missing at >= 97.5 % (call975): an undetected family carried by fewer is absent, as in reference; its range is faded
  r <- r %>% mutate(fa = ifelse(call975 == "absent_ref", 0.35, 1),
                    txt = ifelse(call == "absent", ifelse(call975 == "missing", "missing",
                                 sprintf("absent (carried by %.0f%%)", 100 * prev_band)), paste0(fold_lab(x), " · ", pct_lab(pct))),
                    layer = factor(ifelse(layer == "Genera", "bacterial genera", "gene families"), c("bacterial genera", "gene families")),
                    across(c(lo99, lo, q1, q3, hi, hi99), cl))
  fam <- r$layer == "bacterial genera" & r$call != "absent"; gen <- grepl("^gene", r$layer)
  ordr <- c(r$label[fam][order(r$x[fam])], r$label[r$call == "absent"], r$label[gen][order(r$x[gen])])
  r$label <- factor(r$label, rev(ordr))
  c_ <- ggplot(r, aes(y = label)) +
    geom_rect(data = filter(r, grepl("^gene", layer)) %>% distinct(layer), inherit.aes = FALSE,
              aes(xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf), fill = "#F6F6F6") +
    geom_segment(aes(x = lo99, xend = hi99, yend = label, alpha = fa), colour = AXIS, linewidth = 0.3) +
    geom_tile(aes(x = (lo + hi) / 2, width = hi - lo, alpha = fa), height = 0.62, fill = BAND) +
    geom_tile(aes(x = (q1 + q3) / 2, width = q3 - q1, alpha = fa), height = 0.62, fill = IQR) +
    geom_tile(aes(x = 0, alpha = fa), width = 0.14, height = 0.78, fill = MED) + scale_alpha_identity() +
    geom_point(data = filter(r, call != "absent"), aes(x = x, fill = call), shape = 21, colour = "white", size = 2.1, stroke = 0.3) +
    geom_point(data = filter(r, call975 == "missing"), aes(x = XL[1] + 0.35), shape = 21, colour = LOW_L, fill = "white", size = 1.9, stroke = 0.8) +
    geom_point(data = filter(r, call975 == "absent_ref"), aes(x = XL[1] + 0.35), shape = 22, colour = AXIS, fill = "#F5F5F5", size = 1.7, stroke = 0.5) +
    geom_text(aes(x = XL[2] + 0.4, label = txt), hjust = 0, size = pt(6.2), family = FONT, colour = INK2) +
    # one-line headers above each block, as in Fig. 4a: the rotated two-line "gene families" strip was taller than its
    # two-row facet and spilled out of it at both ends
    facet_wrap(~layer, ncol = 1, scales = "free_y", space = "free_y") +
    scale_fill_manual(values = c(low = LOW, high = HIGH, within = WITHIN), guide = "none") +
    scale_y_discrete(labels = ital_lab(as.character(r$label[r$layer == "bacterial genera"]))) +
    scale_x_continuous(breaks = c(-12, -8, -4, 0, 4, 8), labels = log2_axis, expand = c(0, 0)) +
    coord_cartesian(xlim = XL, clip = "off") +
    # The two facets share one axis but not one unit: the taxa rows are differences of centred log-ratios (fig17_range_report
    # rows(), x = (clr - p50)/log 2), the gene rows are plain log2 ratios of copies per genome (x = log2(value/median)).
    # Only the taxa half needs naming, so the parenthesis qualifies it alone.
    labs(x = "relative to the reference median\n(genera in centred log-ratio)", y = NULL,
         title = expression(bold("report for one ") * bolditalic("C. difficile") * bold(" infection case (excerpt)"))) +
    theme(panel.grid.major.y = element_blank(), axis.text.y = element_text(colour = INK, size = 6.5),
          # the two-row gene facet gives its rotated label a band shorter than the word, and "genes" was being clipped to
          # "jene"; strip.clip = "off" lets the point or so of overflow fall in the panel spacing
          strip.text = element_text(size = 6.5, face = "bold", colour = INK2, hjust = 0, margin = margin(1, 0, 1, 0)),
          panel.spacing.y = unit(3, "pt"),
          plot.margin = margin(2, 122, 2, 2))
  # the schematic row is pinned to the inches its canvas needs rather than given a share of the figure: a relative height
  # rescales the coordinate system but not the pt-sized text, and the box borders then cut through their own last line
  p <- wrap_elements(full = a) / ((b | c_) + plot_layout(widths = c(1, 1.32))) + plot_layout(heights = pin_row(H)) +
    plot_annotation(tag_levels = "a") & theme(plot.tag = element_text(size = 9, face = "bold", family = FONT))
  save_fig(p, "fig1", DOUBLE, 2.98)
}

# ======================================================================================== Figure 2: pipelines, curation, checks
LAYERS <- c("Family", "Genus", "Species", "KO (eggNOG)", "KO (KOfam)", "Pfam", "KEGG module", "KO", "Pathway")
fig2 <- function() {
  W <- DOUBLE; H <- 1.06
  a <- canvas(W, H) +
    annotate("text", 0.16, 0.86, label = "assembly\n(MGnify v5)", hjust = 0, vjust = 1, size = pt(6.8), fontface = "bold", colour = PA, family = FONT, lineheight = 0.95) +
    annotate("text", 0.16, 0.36, label = "read\n(cMD3)", hjust = 0, vjust = 1, size = pt(6.8), fontface = "bold", colour = PB, family = FONT, lineheight = 0.95) +
    arr(0.7, 0.77, 0.81, 0.77, PA) + arr(0.7, 0.27, 0.81, 0.27, PB) +
    box(0.82, 2.14, 0.58, 0.96, "assemble", "metaSPAdes 3.15.3 (paired)\nMEGAHIT 1.2.9 (single-end)", PA_BG, PA) +
    box(2.27, 3.31, 0.58, 0.96, "call genes", "Prodigal 2.6.3,\nFragGeneScan", PA_BG, PA) +
    box(3.44, 5.27, 0.58, 0.96, "annotate", "DIAMOND vs UniRef90 (taxa);\neggNOG-mapper, KOfam, InterProScan", PA_BG, PA) +
    box(0.82, 2.14, 0.08, 0.46, "profile taxa", "MetaPhlAn 3.0.14\n(markers mpa_v30)", PB_BG, PB) +
    box(2.27, 3.31, 0.08, 0.46, "profile genes", "HUMAnN 3\n(KOs, MetaCyc pathways)", PB_BG, PB) +
    arr(2.15, 0.77, 2.26, 0.77, PA) + arr(3.32, 0.77, 3.43, 0.77, PA) + arr(2.15, 0.27, 2.26, 0.27, PB) +
    arr(5.28, 0.77, 5.39, 0.77, PA) + arr(3.32, 0.27, 5.39, 0.27, PB) +
    box(5.4, 6.38, 0.58, 0.96, "features", "families, genera,\nKOs, Pfam, modules", PA_BG, PA) +
    box(5.4, 6.38, 0.08, 0.46, "features", "families, genera,\nspecies, KOs, pathways", PB_BG, PB) +
    seg(6.39, 0.77, 6.45, 0.77) + seg(6.39, 0.27, 6.45, 0.27) + seg(6.45, 0.27, 6.45, 0.77) + arr(6.45, 0.52, 6.51, 0.52) +
    box(6.52, 7.14, 0.08, 0.96, "score", "normalize;\nplace each\nfeature in\nthe range", NEUT_BG, INK2, ts = 6.6, ss = 6.0)

  # b: curation, from public resource to baseline and evaluation sets
  fu <- read_csv(file.path(D, "f2_funnel.csv"))
  ev <- read_tsv(file.path(P, "results/s8/loso_auroc.tsv")) %>% filter(study != "POOLED", feature_set == "reference_relative")
  # the 15 case/control studies of the read pipeline; the 14 with >= 20 cases and >= 20 controls enter the benchmark
  # (SankaranarayananK_2015, 19 cases / 18 controls, does not), but all 15 are counted here as curated samples
  cc <- read_tsv(file.path(P, "results/s14/disease_strata_B_balance.tsv"))
  stopifnot(sum(ev$n_test) == 2294, sum(cc$n_case + cc$n_control) == 1437)
  extra <- tibble(pipeline = c("Assembly (MGnify v5)", "Assembly (MGnify v5)", "Read (cMD3)", "Read (cMD3)"), step = c(6, 7, 6, 7),
                  label = rep(c("held-out healthy adults", "case/control studies"), 2), n = c(233, sum(ev$n_test), 317, sum(cc$n_case + cc$n_control)),
                  studies = c(3, nrow(ev), 3, nrow(cc)))
  fu <- bind_rows(fu, extra) %>% mutate(role = case_when(step == 5 ~ "baseline", step >= 6 ~ "set aside", TRUE ~ "screen"),
                                        label = recode(label, "pass assembly QC" = "pass assembly QC", "gut, one per sample" = "gut, one per sample",
                                                       "adults, profile resolvable" = "adults, resolvable profile", "held-out healthy adults" = "held out, healthy"),
                                        lab = ifelse(is.na(studies), comma(n), paste0(comma(n), " (", studies, ")")),
                                        key = paste(pipeline, step), pal = paste(pipeline, role),
                                        pipeline = recode(pipeline, "Assembly (MGnify v5)" = "assembly pipeline (MGnify v5)", "Read (cMD3)" = "read pipeline (cMD3)"))
  fu$key <- factor(fu$key, rev(fu$key[order(fu$pipeline, fu$step)]))
  fills <- c("Assembly (MGnify v5) screen" = PA_BG, "Assembly (MGnify v5) baseline" = PA, "Assembly (MGnify v5) set aside" = "#9CC5C9",
             "Read (cMD3) screen" = PB_BG, "Read (cMD3) baseline" = PB, "Read (cMD3) set aside" = "#DCC08C")
  # the bottom two rows of each facet are the sets held out of the baseline rather than screened out on the way to it, so
  # a rule separates them from the funnel proper: they are siblings of the baseline and one of them is the longer bar
  b <- ggplot(fu, aes(y = key, x = n, fill = pal)) + geom_col(width = 0.72, colour = NA) +
    geom_hline(yintercept = 2.5, colour = AXIS, linewidth = 0.25, linetype = "22") +
    geom_text(aes(label = lab), hjust = -0.08, size = pt(6), family = FONT, colour = INK2) +
    facet_wrap(~pipeline, ncol = 1, scales = "free_y") +
    scale_fill_manual(values = fills, guide = "none") +
    # thirteen rows of 6 pt counts need 5.7 pt of pitch before the parentheses of consecutive labels touch wherever two
    # bars end at a similar x, which they do five times over in the assembly funnel. The pitch is bought inside the panel
    # rather than from the figure's height: a tighter discrete expansion, closer facets and leaner strips.
    scale_y_discrete(labels = setNames(fu$label, fu$key), expand = expansion(add = 0.45)) +
    scale_x_continuous(labels = function(x) ifelse(x == 0, "0", paste0(x / 1000, "k")), limits = c(0, 33500), breaks = c(0, 10000, 20000), expand = c(0, 0)) +
    labs(x = "samples (studies)", y = NULL, title = "curation") +
    theme(panel.grid.major.y = element_blank(), axis.text.y = element_text(size = 6.2, colour = INK),
          strip.text = element_text(size = 6.5, face = "plain", colour = INK2, margin = margin(1, 0, 1, 0)),
          panel.spacing.y = unit(3, "pt"))

  # c: calibration, share of features outside the range in healthy samples the baseline never saw
  ca <- read_csv(file.path(D, "f2_calibration.csv")) %>% mutate(frac = 100 * frac, layer = factor(layer, rev(LAYERS))) %>% filter(!is.na(layer)) %>%
    mutate(kind = factor(kind, c("held-out cohort", "baseline study left out")),
           pipeline = recode(pipeline, "Assembly (MGnify v5)" = "assembly pipeline", "Read (cMD3)" = "read pipeline"))
  med <- ca %>% group_by(pipeline, layer) %>% summarise(m = median(frac))
  # The Hadza point used to carry a "Hadza study (Fig. 5)" label, which the caption names anyway. A row of this panel is
  # not quite 6 pt, every row is occupied from 3 to 20 % and the family row is the topmost one, so the only y at which a
  # 6 pt line clears both its own circle and the rest of the row lies outside the panel; buying the room from the scale
  # would have left a tenth of each facet blank. The lone point at 20 % against a next-highest 13 % is unmistakable.
  c_ <- ggplot(ca, aes(x = frac, y = layer)) + geom_vline(xintercept = 5, colour = MUTED, linewidth = 0.35, linetype = "22") +
    geom_point(aes(shape = kind), position = position_jitter(height = 0.18, width = 0, seed = 1), size = 0.9, colour = INK2, stroke = 0.35, alpha = 0.8) +
    geom_point(data = med, aes(x = m), shape = 124, size = 3.2, colour = MED) +
    facet_wrap(~pipeline, ncol = 1, scales = "free_y") + scale_shape_manual(values = c(16, 1), name = NULL) +
    scale_y_discrete(expand = expansion(add = c(0.45, 0.7))) +
    scale_x_continuous(limits = c(0, 25), breaks = c(0, 5, 10, 15, 20, 25), labels = function(x) paste0(x, "%"), expand = c(0, 0.3)) +
    labs(x = "features outside the reference range", y = NULL, title = "calibration (5 % expected)") +
    theme(legend.position = "bottom", legend.text = element_text(size = 6), panel.grid.major.y = element_blank(),
          axis.text.y = element_text(size = 6.2, colour = INK2), strip.text = element_text(size = 6.5, face = "plain", colour = INK2))

  # d: the pipelines reproduce the source percentiles from raw reads
  fi <- read_csv(file.path(D, "f2_fidelity.csv")) %>% mutate(layer = factor(layer, rev(LAYERS))) %>% filter(!is.na(layer)) %>%
    mutate(pipeline = recode(pipeline, "Assembly (MGnify v5)" = "assembly pipeline, 61 samples", "Read (cMD3)" = "read pipeline, 34 samples"))
  fm <- fi %>% group_by(pipeline, layer) %>% summarise(m = median(rho), n = n())
  d <- ggplot(fi, aes(x = rho, y = layer)) +
    geom_point(position = position_jitter(height = 0.18, width = 0, seed = 1), size = 0.8, colour = INK2, alpha = 0.55, stroke = 0) +
    geom_point(data = fm, aes(x = m), shape = 124, size = 3.2, colour = MED) +
    geom_text(data = fm, aes(x = 0.405, label = sprintf("%.2f", m)), hjust = 0, size = pt(6), family = FONT, colour = MED) +
    facet_wrap(~pipeline, ncol = 1, scales = "free_y") +
    scale_x_continuous(limits = c(0.4, 1.0), breaks = c(0.4, 0.6, 0.8, 1.0), expand = c(0, 0.01)) +
    labs(x = "Spearman ρ with source percentiles", y = NULL, title = "reproduced from raw reads") +
    theme(panel.grid.major.y = element_blank(), axis.text.y = element_text(size = 6.2, colour = INK2),
          strip.text = element_text(size = 6.5, face = "plain", colour = INK2))
  p <- wrap_elements(full = a) / (b | c_ | d) + plot_layout(heights = pin_row(H)) +   # see fig1: inches, not a share
    plot_annotation(tag_levels = "a") & theme(plot.tag = element_text(size = 9, face = "bold", family = FONT))
  save_fig(p, "fig2", DOUBLE, 3.37)
}

# ======================================================================================== Figure 3: disease benchmark
fig3 <- function() {
  au <- read_csv(file.path(D, "f3_auroc.csv"))
  # one fixed row order in every panel, so that the same metric sits on the same line in both pipelines
  M <- c("checkGM deviation score" = "checkGM-WI", "fraction outside" = "checkGM-FO",
         "raw abundances, same model" = "same model, raw abundances",
         "GMWI2 (published)" = "GMWI2", "GMHI (published)" = "GMHI", "Alpha diversity" = "alpha diversity")
  stopifnot(all(au$method %in% names(M)))   # a rename upstream must not silently drop a row or its colour
  au$method <- M[au$method]
  # "14 of 15" rather than "14": the fifteenth curated case/control study has fewer than 20 cases and 20 controls
  lv <- c("Read pipeline (14 studies)" = "read pipeline, 14 of 15 studies",
          "Read pipeline, 4 studies GMWI2 never saw" = "read pipeline, 4 studies unseen by GMWI2",
          "Assembly pipeline (11 studies)" = "assembly pipeline, 11 studies")
  stopifnot(all(au$pipeline %in% names(lv)))
  au$pipeline <- factor(lv[au$pipeline], lv)
  GRP <- c("checkGM-WI" = "score", "checkGM-FO" = "frac", "same model, raw abundances" = "control",
           "GMWI2" = "published", "GMHI" = "published", "alpha diversity" = "control")
  s <- au %>% group_by(pipeline, method) %>% summarise(m = mean(auroc), .groups = "drop") %>%
    mutate(grp = GRP[method])
  # GMHI and GMWI2 are defined on MetaPhlAn species, which assembly output does not have: the rows are kept, empty and
  # labelled, at the foot of that panel, so that the absence is stated rather than read as an omission
  na <- tibble(pipeline = factor(lv[3], lv), method = c("GMWI2", "GMHI"))
  # each panel has its own y axis with its methods sorted by mean AUROC, highest at top; the y key is pipeline|method so
  # one factor can carry a different order in every facet, and the labeller strips the pipeline back off
  ord <- bind_rows(select(s, pipeline, method, m), mutate(na, m = c(-2, -3))) %>%   # GMWI2 above GMHI, below the rest
    arrange(pipeline, m) %>% mutate(key = paste(pipeline, method, sep = "|"))
  ky <- function(d) mutate(d, key = factor(paste(pipeline, method, sep = "|"), ord$key))
  s <- ky(s); au <- ky(au); na <- ky(na)
  # three plots rather than three facets: a facet's strip is clipped to its own panel, which per-panel y labels leave
  # narrow, whereas a plot title can start over the labels. patchwork keeps the three panels equal in width.
  one <- function(pl, first, last) {
    f <- function(d) filter(d, pipeline == pl)
    ggplot(f(s), aes(y = key)) +
      geom_vline(xintercept = 0.5, colour = MUTED, linewidth = 0.35) +
      geom_tile(aes(x = (0.5 + m) / 2, width = abs(m - 0.5), fill = grp), height = 0.68) +
      # white-rimmed study dots, so that the ones lying over the dark bars stay visible
      geom_point(data = f(au), aes(x = auroc), position = position_jitter(height = 0.16, width = 0, seed = 2),
                 shape = 21, size = 0.85, fill = INK, colour = "white", stroke = 0.15, alpha = 0.8) +
      # the means sit just outside the panel, clear of the highest study dots
      geom_text(aes(x = 1.035, label = sprintf("%.2f", m), fontface = ifelse(grp %in% c("score", "frac"), "bold", "plain")),
                hjust = 0, size = pt(6.2), family = FONT, colour = INK) +
      geom_label(data = f(na), aes(x = 0.58, label = "needs MetaPhlAn\nspecies"), size = pt(5.8), family = FONT,
                 colour = MUTED, fontface = "italic", fill = "white", linewidth = 0, lineheight = 0.9, label.padding = unit(1, "pt")) +
      geom_text(data = f(na), aes(x = 1.035, label = "–"), hjust = 0, size = pt(6.2), family = FONT, colour = MUTED) +
      # limits in the factor's own order: left to training, the empty rows of a later layer are appended above the rest
      scale_y_discrete(labels = function(k) sub("^.*\\|", "", k),
                       limits = intersect(levels(s$key), as.character(c(f(s)$key, f(na)$key)))) +
      scale_fill_manual(values = c(score = ACC, frac = "#AE9BD3", published = GREY_D, control = GREY_L), name = NULL,
                        breaks = c("score", "frac", "published", "control"), drop = FALSE,
                        limits = c("score", "frac", "published", "control"),
                        labels = c(score = "checkGM-WI, wellness index (supervised)", frac = "checkGM-FO, fraction outside (no labels)",
                                   published = "published index", control = "comparison")) +
      scale_x_continuous(breaks = c(0.25, 0.5, 0.75, 1.0), labels = c("0.25", "0.5", "0.75", "1"), expand = c(0, 0)) +
      coord_cartesian(xlim = c(0.15, 1.01), clip = "off") +
      labs(x = if (first) "AUROC in studies left out of training (bar, mean; dots, studies; 0.5 is chance)" else NULL,
           y = NULL, title = pl) +
      guides(fill = if (first) guide_legend(keywidth = unit(6, "pt"), keyheight = unit(6, "pt")) else "none") +
      theme(panel.grid.major.y = element_blank(), plot.title.position = "plot",
            plot.title = element_text(size = 6.8, face = "bold", hjust = 0, margin = margin(0, 0, 3, 0)),
            axis.text.y = element_text(size = 6.2, colour = INK),
            plot.margin = margin(2, 16, 2, if (first) 2 else 6))
  }
  g <- (one(lv[1], FALSE, FALSE) | one(lv[2], TRUE, FALSE) | one(lv[3], FALSE, TRUE)) +
    plot_layout(guides = "collect", axis_titles = "collect") &
    theme(legend.position = "bottom", legend.margin = margin(-2, 0, 0, 0))
  save_fig(g, "fig3", DOUBLE, 2.05)
}

# ---- "share outside the range" bars shared by Figs 4a and 5b: every bar grows rightward from zero and the panel is split by
# direction, so no half of the axis is left empty. The bars are stacked shares, and the share the text quotes for a row is the
# one in that row's own direction, so that segment is drawn first, flush against the axis, and its far end is where the
# comparator marker for the same quantity sits. `d` therefore carries a `dir` column naming the row's direction.
CALLS <- c("below the range" = LOW, "expected but missing" = LOW_L, "above the range" = HIGH)
call_bars <- function(d) bind_rows(d %>% transmute(name, side, dir, v = low, what = "below the range"),
                                   d %>% transmute(name, side, dir, v = missing, what = "expected but missing"),
                                   d %>% transmute(name, side, dir, v = high, what = "above the range")) %>%
  filter(v > 0) %>% mutate(what = factor(what, names(CALLS)),
                           ord = as.integer(what) - 10 * (dir == "above" & what == "above the range")) %>% group_by(name) %>%
  arrange(ord, .by_group = TRUE) %>% mutate(xmax = 100 * cumsum(v), xmin = xmax - 100 * v, x = (xmin + xmax) / 2, w = xmax - xmin) %>%
  ungroup() %>% select(-ord)

# ======================================================================================== Figure 4: known disease associations
cohort_lab <- function(s) sub("^([A-Z][a-z]+)[A-Z]+_([0-9]{4})_?([ab]?)$", "\\1 \\2\\3", s)
# ============================================= Figure 3: the report view carried into a cohort and across nine cohorts
# Both panels are Fig. 1c's geometry on a percentile axis. In percentile space the reference range is 2.5--97.5 for
# every feature, so one band serves every row and a point beyond it is outside the range by construction: the thing the
# earlier version of this figure asserted with shares and shifts without ever drawing the range they departed from.
ref_band <- function(ymax, label = TRUE) {
  list(annotate("rect", xmin = 2.5, xmax = 97.5, ymin = -Inf, ymax = Inf, fill = BAND, colour = NA),
       annotate("rect", xmin = 25, xmax = 75, ymin = -Inf, ymax = Inf, fill = IQR, colour = NA),
       annotate("segment", x = 50, xend = 50, y = -Inf, yend = Inf, colour = MED, linewidth = 0.3))
}
CALL_F <- c(low = LOW, high = HIGH, within = WITHIN, expected_but_missing = LOW_L)
CALL_L <- c(low = "below the range", high = "above the range", within = "within",
            expected_but_missing = "missing")
# One key strip, centred under a panel, in place of a ggplot legend plus a subtitle that explained the remaining marks in
# words: every mark a panel uses is keyed once, in one row, at the size it is drawn. Widths are grid units evaluated at
# draw time, so the spacing follows the real string widths on whatever device renders it.
KEY <- list(
  low     = list(type = "pt", pch = 21, fill = LOW, col = "white", sz = 1.5, lwd = 0.2, label = "below the range"),
  high    = list(type = "pt", pch = 21, fill = HIGH, col = "white", sz = 1.5, lwd = 0.2, label = "above the range"),
  within  = list(type = "pt", pch = 16, fill = WITHIN, col = WITHIN, sz = 0.7, lwd = 0, label = "within"),
  absent  = list(type = "pt", pch = 21, fill = "white", col = LOW_L, sz = 1.5, lwd = 0.7, label = "missing"),
  ctrl    = list(type = "pt", pch = 23, fill = "white", col = INK, sz = 1.6, lwd = 0.4, label = "controls' median"))
key_strip <- function(items, fs = 6.2, gap = 10) {
  sym <- unit(8, "pt")
  tg <- lapply(items, function(i) grid::textGrob(i$label, x = 0, hjust = 0, gp = grid::gpar(fontfamily = FONT, fontsize = fs, col = INK2)))
  w <- lapply(tg, function(g) sym + grid::grobWidth(g))
  tot <- Reduce(`+`, w) + unit(gap * (length(items) - 1), "pt")
  x <- unit(0.5, "npc") - 0.5 * tot; kids <- list()
  for (k in seq_along(items)) {
    i <- items[[k]]; xc <- x + unit(3.5, "pt")
    kids <- c(kids, list(switch(i$type,
      pt = grid::pointsGrob(xc, unit(0.5, "npc"), pch = i$pch, size = unit(i$sz * .pt + i$lwd * .stroke / 2, "pt"),
                            gp = grid::gpar(col = i$col, fill = i$fill, lwd = i$lwd * .stroke / 2)),
      tick = grid::segmentsGrob(xc, unit(0.5, "npc") - unit(3, "pt"), xc, unit(0.5, "npc") + unit(3, "pt"),
                                gp = grid::gpar(col = i$col, lwd = i$lwd * .pt)),
      seg = grid::segmentsGrob(xc - unit(4, "pt"), unit(0.5, "npc"), xc + unit(4, "pt"), unit(0.5, "npc"),
                               gp = grid::gpar(col = i$col, lwd = i$lwd * .pt)))))
    tg[[k]]$x <- x + sym + unit(if (i$type == "seg") 2 else 0, "pt"); tg[[k]]$y <- unit(0.5, "npc")
    x <- x + w[[k]] + unit(gap + if (i$type == "seg") 2 else 0, "pt")
  }
  wrap_elements(panel = grid::gTree(children = do.call(grid::gList, c(kids, tg)))) + theme(plot.margin = margin(0, 0, 0, 0))
}

fig4_old <- function() {
  # (a) one cohort, one dot per patient per feature
  cd <- read_csv(file.path(D, "f3_range_cdi.csv"), show_col_types = FALSE) %>%
    mutate(block = factor(tolower(block), c("bacterial genera", "gene families")),
           # the EC numbers made the gene-family labels the widest thing in the figure and are not what the text names
           name = sub(" \\[EC:[^]]*\\]$", "", name))
  # not_assessable is a feature whose coverage is too thin to place at all, which the method leaves unassessed rather
  # than calling; it is neither a finding nor an absence, so it is dropped rather than drawn as either
  n_na <- sum(cd$call == "not_assessable")
  cd <- filter(cd, call != "not_assessable") %>% mutate(call = factor(call, names(CALL_F)))
  stopifnot(!any(is.na(cd$call)))
  if (n_na > 0) message("  fig4a: ", n_na, " not-assessable cells dropped (too thin to place)")
  ordr <- cd %>% filter(group == "C. difficile cases") %>% group_by(block, name) %>%
    summarise(m = median(pct, na.rm = TRUE), .groups = "drop") %>% arrange(block, m) %>% pull(name)
  cases <- cd %>% filter(group == "C. difficile cases") %>% mutate(name = factor(name, unique(ordr)))
  # an absent feature has no percentile; it is drawn as an open ring at the floor so that shape, not colour alone,
  # carries the distinction, and so that the row's absences are visible rather than silently dropped
  miss <- cases %>% filter(is.na(pct)) %>% count(block, name, name = "k")
  # labelled by the side the feature was selected for, so the number states why the row is in the panel
  n_cases <- dplyr::n_distinct(cases$sample)
  share <- cases %>% group_by(block, name, side) %>%
    summarise(lost = sum(call %in% c("low", "expected_but_missing")) / n_cases,
              below = sum(call == "low") / n_cases,
              gain = sum(call == "high") / n_cases, .groups = "drop") %>%
    # a lost row is lost either by falling below the range or by being absent; the label names whichever it is, so
    # that the number beside a row is the finding that put it there
    mutate(gone = lost - below,
           lab = ifelse(side == "gained", sprintf("%.0f%% above", 100 * gain),
                        ifelse(gone > below, sprintf("%.0f%% absent", 100 * gone), sprintf("%.0f%% below", 100 * below))),
           col = ifelse(side == "gained", HIGH, LOW))
  ctrl <- cd %>% filter(group == "controls") %>% group_by(block, name) %>%
    summarise(m = median(pct, na.rm = TRUE), .groups = "drop") %>% mutate(name = factor(name, unique(ordr)))
  a <- ggplot(cases, aes(y = name)) + ref_band() +
    geom_point(data = filter(cases, !is.na(pct), call == "within"), aes(x = pct), shape = 16, size = 0.55,
               colour = WITHIN, alpha = 0.5, position = position_jitter(height = 0.2, width = 0, seed = 4)) +
    geom_point(data = filter(cases, !is.na(pct), call != "within"), aes(x = pct, fill = call), shape = 21,
               size = 1.5, stroke = 0.2, colour = "white",
               position = position_jitter(height = 0.2, width = 0, seed = 4)) +
    geom_point(data = miss, aes(x = -9, y = name), shape = 21, size = 1.5, stroke = 0.7,
               colour = LOW_L, fill = "white", inherit.aes = FALSE) +
    geom_point(data = ctrl, aes(x = m, y = name), shape = 23, size = 1.6, stroke = 0.4,
               colour = INK, fill = "white", inherit.aes = FALSE) +
    geom_text(data = share, aes(x = 103, y = name, label = lab, colour = col), hjust = 0, size = pt(5.6),
              family = FONT, inherit.aes = FALSE) +
    scale_colour_identity() +
    scale_fill_manual(values = CALL_F, name = NULL, breaks = c("low", "high"),
                      labels = CALL_L[c("low", "high")]) +
    # room to the right of the range for the per-row label; the band and the breaks still end at 97.5
    scale_x_continuous("percentile of the reference population", limits = c(-15, 124),
                       breaks = c(2.5, 25, 50, 75, 97.5), labels = c("2.5", "25", "50", "75", "97.5"),
                       expand = expansion(0)) +
    scale_y_discrete(labels = ital_lab(unique(as.character(filter(cases, block == "bacterial genera")$name)))) +
    facet_grid(block ~ ., scales = "free_y", space = "free_y", switch = "y") +
    labs(title = expression(bold("one cohort: 56 "*bolditalic("C. difficile")*" patients, one dot per patient"))) +
    theme(legend.position = "none", panel.grid.major.y = element_blank(),
          axis.title.y = element_blank(), strip.placement = "outside",
          strip.text.y.left = element_text(angle = 90, size = 6.5, face = "bold", hjust = 0.5, colour = INK2))
  key_a <- key_strip(list(KEY$low, KEY$within, KEY$high, modifyList(KEY$absent, list(label = "missing: unexpected in some samples")),
                          modifyList(KEY$ctrl, list(label = "controls' median"))))

  # (b) nine cohorts, one dot per cohort median
  cr <- read_csv(file.path(D, "f3_range_crc.csv"), show_col_types = FALSE) %>%
    mutate(block = factor(ifelse(block == "Function", "pathways", tolower(block)), c("taxa", "pathways")))
  ordr2 <- cr %>% group_by(block, name) %>% summarise(m = median(median_pct_case, na.rm = TRUE), .groups = "drop") %>%
    arrange(block, m) %>% pull(name)
  cr <- cr %>% mutate(name = factor(name, unique(ordr2)),
                      call = ifelse(median_pct_case < 2.5, "low", ifelse(median_pct_case > 97.5, "high", "within")),
                      call = factor(call, names(CALL_F)))
  # the shift is the quantity the text quotes and the panel's reason for existing, so it is stated per row and the
  # segment is coloured by its direction; a grey segment leaves the reader to measure it off the axis
  shift <- cr %>% group_by(block, name) %>%
    summarise(m = dplyr::first(median_shift), k = dplyr::first(n_studies), .groups = "drop") %>%
    mutate(lab = sprintf("%s%.0f in %d", ifelse(m < 0, MINUS, "+"), abs(m), k), col = ifelse(m < 0, LOW, HIGH))
  cr <- left_join(cr, select(shift, block, name, dir = m), by = c("block", "name"))
  # nine cohorts on one line overprinted one another, so each row's cohorts are fanned out a little in y, in a fixed
  # study order, and every arrow can be followed on its own
  lv <- levels(cr$name); studs <- sort(unique(cr$study))
  cr <- mutate(cr, yr = as.numeric(name), y = yr + 0.78 * ((match(study, studs) - 1) / (length(studs) - 1) - 0.5),
               dcol = ifelse(median_pct_case < median_pct_control, LOW, HIGH))
  shift <- mutate(shift, yr = as.numeric(factor(name, lv)))
  ylab <- function(br) ital_lab(unique(as.character(filter(cr, block == "taxa")$name)))(lv[br])
  # Each cohort is a thin grey line from a tick at its controls' median to a dot at its cases' median, the dot taking
  # the cohort's direction. Nine coloured arrows per row were ink spent on the line rather than on the two ends, which
  # are what is read; the dots now carry the direction and the grey lines only pair them. The breaks are computed from
  # each facet's own limits: one vector of breaks for a free-y facet labelled every row in both panels.
  b <- ggplot(cr, aes(y = y)) + ref_band() +
    # row separators drawn per facet: a bare geom_hline is repeated in every facet and stretched each one over all twelve
    geom_hline(data = distinct(cr, block, yr) %>% group_by(block) %>% filter(yr > min(yr)), aes(yintercept = yr - 0.5),
               colour = "white", linewidth = 0.6) +
    geom_segment(aes(x = median_pct_control, xend = median_pct_case, yend = y), colour = GREY_M, linewidth = 0.28) +
    geom_segment(aes(x = median_pct_control, xend = median_pct_control, y = y - 0.04, yend = y + 0.04),
                 colour = INK, linewidth = 0.5) +
    geom_point(aes(x = median_pct_case, fill = dcol), shape = 21, colour = "white", size = 1.25, stroke = 0.18) +
    geom_text(data = shift, aes(x = 103, y = yr, label = lab, colour = col), hjust = 0, size = pt(5.6),
              family = FONT, inherit.aes = FALSE) +
    scale_colour_identity() + scale_fill_identity() +
    scale_x_continuous("median percentile of the reference population", limits = c(-15, 124),
                       breaks = c(2.5, 25, 50, 75, 97.5), labels = c("2.5", "25", "50", "75", "97.5"),
                       expand = expansion(0)) +
    scale_y_continuous(breaks = function(l) seq(ceiling(l[1]), floor(l[2])), labels = ylab, expand = expansion(add = 0.45)) +
    facet_grid(block ~ ., scales = "free_y", space = "free_y", switch = "y") +
    labs(title = "nine colorectal cancer cohorts: one line per cohort, cases against its own controls",
         subtitle = "label: median shift in percentile points, and the number of cohorts holding it") +
    theme(panel.grid.major.y = element_blank(), axis.title.y = element_blank(), strip.placement = "outside",
          strip.text.y.left = element_text(angle = 90, size = 6.5, face = "bold", hjust = 0.5, colour = INK2))
  key_b <- key_strip(list(list(type = "tick", col = INK, lwd = 0.4, label = "controls' median"),
                          modifyList(KEY$low, list(sz = 1.25, label = "cases' median, below controls")),
                          modifyList(KEY$high, list(sz = 1.25, label = "cases' median, above controls"))))

  p <- (a / key_a / b / key_b) + plot_layout(heights = unit(c(1.0, 9, 1.0, 9), c("null", "pt", "null", "pt"))) +
    plot_annotation(tag_levels = list(c("a", "", "b", ""))) & theme(plot.tag = element_text(size = 9, face = "bold", family = FONT))
  save_fig(p, "fig4_old", DOUBLE, 6.3)
}

# ======================================================================================== Figure 5: a population outside the range
fig5 <- function() {
  fr <- read_csv(file.path(D, "f5_frac.csv")) %>% filter(layer %in% c("Genus", "KO (eggNOG)")) %>% mutate(pct = 100 * frac_outside_raw)
  n <- fr %>% distinct(sample, group) %>% count(group); nn <- setNames(n$n, n$group)
  st <- c("Other baseline studies" = paste0("other reference adults\n(28 studies, n = ", comma(nn[["Other baseline studies"]]), ")"),
          "US participants, same study" = paste0("US participants,\nHadza study (n = ", nn[["US participants, same study"]], ")"),
          "Hadza (Tanzania)" = paste0("Hadza, Tanzania\n(n = ", nn[["Hadza (Tanzania)"]], ")"))
  fr$g <- factor(st[fr$group], rev(st)); fr$layer <- factor(ifelse(fr$layer == "Genus", "bacterial genera", "gene families"), c("bacterial genera", "gene families"))
  # the two layers side by side on one y axis, so each group is named once rather than once per layer; each median is
  # written just past its own box's upper whisker instead of in a separate column that needed a header of its own
  md <- fr %>% group_by(layer, g) %>%
    summarise(m = median(pct), wh = max(pct[pct <= quantile(pct, 0.75) + 1.5 * IQR(pct)]))
  a <- ggplot(fr, aes(x = pct, y = g)) + geom_vline(xintercept = 5, colour = MUTED, linewidth = 0.35, linetype = "22") +
    geom_boxplot(aes(fill = g), width = 0.58, outlier.size = 0.2, outlier.colour = GREY_L, outlier.stroke = 0, linewidth = 0.3, colour = INK2, median.colour = INK, median.linewidth = 0.7) +
    # written just past the upper whisker and lifted off the row's centre line, where the outlier ticks run
    geom_text(data = md, aes(x = wh + 1.2, y = as.numeric(g) + 0.07, label = paste0(sprintf("%.1f", m), "%")), hjust = 0, vjust = 0,
              size = pt(6.2), family = FONT, colour = INK) +
    facet_wrap(~layer, nrow = 1) + scale_fill_manual(values = setNames(rep("white", 3), rev(st)), guide = "none") +
    scale_x_continuous(breaks = c(0, 25, 50), labels = function(x) paste0(x, "%"), expand = c(0, 0)) +
    # the window reaches the largest sample (61.2 %): a narrower one let the boxplot's own outliers escape into the right
    # margin, where they had no axis under them and read as stray ink
    coord_cartesian(xlim = c(0, 63), clip = "off") +
    labs(x = "checkGM-FO, per sample", y = NULL, title = "fraction outside the reference range (checkGM-FO)",
         subtitle = "dashed, the 5% expected by construction;\nlabel, the group's median") +
    theme(panel.grid.major.y = element_blank(), axis.text.y = element_text(colour = INK, size = 6.4, lineheight = 0.95),
          panel.spacing.x = unit(8, "pt"),
          strip.text = element_text(size = 6.5, face = "bold", colour = INK2), plot.margin = margin(2, 6, 2, 2))

  # b: genera and gene families together, so the panel shows both layers of the output. Bars grow from zero; colour carries the
  # direction, so no half of the axis is left empty. Genera are italic, gene families roman.
  rd <- function(f, lay, up, dn) {
    d <- read_csv(file.path(D, f)) %>% mutate(name = sub(" \\(ex .*\\)$", "", name), layer = lay, feature_id = as.character(feature_id))
    h <- filter(d, group == "Hadza (Tanzania)") %>% mutate(score = high - low - missing)
    keep <- c(h %>% filter(direction == "above") %>% slice_max(score, n = up) %>% pull(name),
              h %>% filter(direction == "below") %>% slice_min(score, n = dn) %>% pull(name))
    filter(d, name %in% keep)
  }
  ge <- bind_rows(rd("f5_genera.csv", "genera", 5, 3), rd("f5_ko.csv", "gene families", 4, 3)) %>%
    mutate(name = sub(" \\[EC:[^]]*\\]$", "", name), layer = factor(layer, c("genera", "gene families")))
  hz <- filter(ge, group == "Hadza (Tanzania)") %>% mutate(score = high - low - missing)
  ordr <- hz %>% arrange(desc(layer), score) %>% pull(name)
  ge$name <- factor(ge$name, ordr); hz$name <- factor(hz$name, ordr)
  ital <- hz$name[hz$layer == "genera"]
  bars <- call_bars(hz %>% mutate(side = layer, dir = direction)) %>% mutate(name = factor(name, ordr), layer = side)
  cmp <- ge %>% filter(group != "Hadza (Tanzania)") %>% mutate(x = ifelse(direction == "above", high, low + missing),
           who = factor(ifelse(group == "Other baseline studies", "other reference adults", "US participants, same study"),
                        c("US participants, same study", "other reference adults")))
  # both comparators are drawn on the row itself. A row is 7.4 pt of a figure this size and a legible marker is close to
  # 5 pt, so nudging the pair apart cost more than it bought: the two still overlapped, each hung out of its own bar, and
  # on the four rows where both sit at the same x the four marks of two rows formed a chain whose rows could not be told
  # apart. They are nested instead, the broad baseline an open circle and this study's own US participants a small solid
  # diamond, which stays readable both where the two coincide and where they are a few points apart.
  cmp_pt <- function(w, sz, fl, st) geom_point(data = filter(cmp, who == w), aes(x = 100 * x, shape = who),
                                               size = sz, colour = INK, fill = fl, stroke = st)
  # Panel (b) is Fig. 1c's geometry again: the reference band, and every Hadza sample's percentile against it, so that
  # the genera driving the excess are read off the same axis as the shift itself rather than as a share bar.
  # (c) the disease figure's geometry (Fig. 3a, b): every Hadza sample on the widened-tail percentile axis, the Hadza and
  # US-participant medians as diamonds, and paired share bars against the twelve US participants of the same study,
  # the comparison that holds the protocol fixed; the label states the Hadza share against the US share in the row's call
  H5 <- hadza_inputs()
  b1 <- f3_strip(H5$d, "Hadza", "genera", H5$ital, sprintf("Hadza: %d samples, one dot each", H5$n_h), NULL,
                 ptsz = 1.1, wsz = 0.4, walpha = 0.35, xnum = FALSE)
  b2 <- f3_strip(H5$d, "Hadza", "gene families", H5$ital, NULL, "percentile of the reference population (tails widened)",
                 ptsz = 1.1, wsz = 0.4, walpha = 0.35)
  b3 <- f3_bars(H5$sh, H5$lab, "genera", "Hadza", c(sprintf("US participants (%d)", H5$n_c), sprintf("Hadza (%d)", H5$n_h)), NULL)
  b4 <- f3_bars(H5$sh, H5$lab, "gene families", "Hadza", NULL, "share of samples in each call")
  keyh <- key_strip(list(KEY$low, KEY$within, KEY$high, modifyList(KEY$absent, list(label = "missing: unexpected")),
                         modifyList(KEY$ctrl, list(label = "US participants' median")),
                         modifyList(KEY$ctrl, list(fill = INK, col = "white", label = "Hadza median")),
                         list(type = "pt", pch = 15, fill = "#F5F5F5", col = "#DDDDDD", sz = 1.5, lwd = 0, label = "bar: absent (not detected)")))
  b <- wrap_elements(full = (b1 | b3) / (b2 | b4) + plot_layout(widths = c(1.65, 1.35), heights = c(7, 5))) / keyh +
    plot_layout(heights = unit(c(1, 9), c("null", "pt")))
  # (c) the same question asked of every population the baseline is built from, not just the one that fails loudest
  cc <- read_csv(file.path(D, "f5_countries.csv"), show_col_types = FALSE) %>%
    mutate(layer = factor(layer, c("family", "genus", "species")),
           rep = replicates == "all three layers",
           # the text names countries, not ISO codes
           country = recode(country, MDG = "Madagascar", MNG = "Mongolia", IND = "India", KAZ = "Kazakhstan", JPN = "Japan",
                            IRL = "Ireland", FJI = "Fiji", SWE = "Sweden", ESP = "Spain", ISR = "Israel", FRA = "France",
                            CHN = "China", NLD = "Netherlands", DNK = "Denmark", DEU = "Germany", GBR = "UK", USA = "USA"))
  ord <- cc %>% filter(layer == "family") %>% arrange(pct) %>% pull(country)
  cc <- mutate(cc, country = factor(country, ord))
  spans <- cc %>% filter(layer == "family", studies >= 2) %>% distinct(country, study_lo, study_hi)
  # no beige here: the band colour means the reference range alone, and the 5% rule is drawn as in panel (a)
  cl <- ggplot(cc, aes(y = country)) +
    annotate("segment", x = 5, xend = 5, y = -Inf, yend = Inf, colour = MUTED, linewidth = 0.35, linetype = "22") +
    # the span of a country's own study means: what a protocol alone is observed to do, and the yardstick the
    # elevations have to clear before they can be read as a property of the population
    geom_segment(data = spans, aes(x = study_lo, xend = study_hi, y = country, yend = country), colour = AXIS, linewidth = 1.1,
                 lineend = "round", inherit.aes = FALSE) +
    geom_point(aes(x = pct, shape = layer, colour = ifelse(rep, INK, MUTED), size = rep), stroke = 0.45, fill = "white") +
    scale_colour_identity() + scale_size_manual(values = c(`TRUE` = 1.5, `FALSE` = 1.05), guide = "none") +
    scale_shape_manual(values = c(family = 16, genus = 1, species = 4), name = NULL) +
    scale_x_continuous("checkGM-FO, per sample", labels = function(x) paste0(x, "%"),
                       breaks = c(0, 5, 10), limits = c(0, 11.2), expand = expansion(0)) +
    labs(y = NULL, title = "each country in the reference",
         subtitle = "grey bar, the spread of a country's studies (families);\nblack, elevated at every rank") +
    guides(shape = guide_legend(override.aes = list(size = 1.4, colour = INK))) +
    theme(panel.grid.major.y = element_blank(), legend.position = "bottom",
          axis.text.y = element_text(colour = INK, size = 6.2))

  p <- ((a | cl) + plot_layout(widths = c(1, 0.8))) / wrap_elements(full = b) + plot_layout(heights = c(0.82, 1)) + plot_annotation(tag_levels = "a") & theme(plot.tag = element_text(size = 9, face = "bold", family = FONT))
  save_fig(p, "fig5", DOUBLE, 5.1)
}


# ============================================================ Figure 3 alternatives (v1-v3) and the all-feature breakdown
# Shared inputs for the three layouts, so the versions differ in drawing only, never in data or selection.
f4_inputs <- function() {
  cd <- read_csv(file.path(D, "f3_range_cdi.csv"), show_col_types = FALSE) %>%
    mutate(block = factor(tolower(block), c("bacterial genera", "gene families")),
           name = if ("label" %in% names(.)) label else sub(" \\[EC:[^]]*\\]$", "", name)) %>% filter(call != "not_assessable")
  # rows chosen by the cohort test (prep.py CDI_ROWS = q) carry their rank in `row` (1 = top: lower in cases first, by q);
  # the earlier call-share rows are ordered by the patients' median, as before
  byrow <- "row" %in% names(cd) && !anyNA(cd$row)
  ordr <- if (byrow) cd %>% distinct(block, name, row) %>% arrange(block, desc(row)) %>% pull(name) else
    cd %>% filter(group == "C. difficile cases") %>% group_by(block, name) %>%
    summarise(m = median(pct, na.rm = TRUE), .groups = "drop") %>% arrange(block, m) %>% pull(name)
  cd <- mutate(cd, name = factor(name, unique(ordr)))
  n_case <- n_distinct(cd$sample[cd$group == "C. difficile cases"]); n_ctrl <- n_distinct(cd$sample[cd$group == "controls"])
  # per feature and group, the share of samples in each call; absent = expected but missing
  # shares are over every sample of the group, as in the text: a sample with no row for a feature has it neither
  # detected nor expected, and is counted in a final "not detected" segment rather than dropped from the denominator
  ng <- c("C. difficile cases" = n_case, "controls" = n_ctrl)
  sh <- cd %>% mutate(c4 = recode(as.character(call), low = "below", high = "above", within = "within",
                                  expected_but_missing = "absent")) %>%
    count(block, name, group, c4) %>% group_by(block, name, group) %>%
    group_modify(~ bind_rows(.x, tibble(c4 = "undetected", n = ng[[.y$group]] - sum(.x$n)))) %>%
    mutate(share = n / ng[group]) %>% ungroup()
  lab <- cd %>% filter(group == "C. difficile cases") %>% group_by(block, name, side) %>%
    summarise(below = sum(call == "low") / n_case, gone = sum(call == "expected_but_missing") / n_case,
              gain = sum(call == "high") / n_case, .groups = "drop") %>%
    mutate(lab = ifelse(side == "gained", sprintf("%.0f%% above", 100 * gain),
                        ifelse(gone > below, sprintf("%.0f%% absent", 100 * gone), sprintf("%.0f%% below", 100 * below))),
           col = ifelse(side == "gained", HIGH, LOW))
  if (byrow) {   # the row's label is the test that selected it: median shift (percentile points) and BH q
    tq <- cd %>% distinct(block, name, shift, q)
    lab <- lab %>% select(-lab) %>% left_join(tq, by = c("block", "name")) %>%
      mutate(lab = sprintf("%s%.0f, q %s", ifelse(shift < 0, MINUS, "+"), abs(shift), ifelse(q < 0.001, "< 0.001", paste("=", formatC(signif(q, 2), format = "fg", digits = 2)))))
  }
  cr <- read_csv(file.path(D, "f3_range_crc.csv"), show_col_types = FALSE) %>%
    mutate(block = factor(ifelse(block == "Function", "pathways", tolower(block)), c("taxa", "pathways")))
  o2 <- cr %>% group_by(block, name) %>% summarise(m = median(median_pct_case), .groups = "drop") %>% arrange(block, m) %>% pull(name)
  cr <- mutate(cr, name = factor(name, unique(o2)), d = median_pct_case - median_pct_control)
  crs <- cr %>% group_by(block, name) %>% summarise(m = first(median_shift), k = first(n_studies), .groups = "drop") %>%
    mutate(lab = sprintf("%s%.0f in %d", ifelse(m < 0, MINUS, "+"), abs(m), k))
  bk <- read_csv(file.path(D, "f3_breakdown_cdi.csv"), show_col_types = FALSE)
  list(cd = cd, sh = sh, lab = lab, cr = cr, crs = crs, bk = bk, n_case = n_case, n_ctrl = n_ctrl, byrow = byrow,
       ital = unique(as.character(cd$name[cd$block == "bacterial genera"])),
       ital2 = unique(as.character(cr$name[cr$block == "taxa"])))
}
C4 <- c(absent = LOW_L, below = LOW, within = "#D9D9D9", above = HIGH, undetected = "#F5F5F5")
C4L <- c(absent = "missing", below = "below the range", within = "within", above = "above the range",
         undetected = "absent (not detected)")

# Every assessed feature of every sample, so that the rows drawn are read against the whole: the mean share of a
# sample's features in each call, for the patients, their controls, and reference adults scored out of sample, whose
# breakdown is what the construction leads one to expect (2.5% below and 2.5% above, by definition of the range).
breakdown_panel <- function(bk) {
  bk <- bk %>% mutate(call = factor(call, names(C4)),
                      g = factor(sprintf("%s (n = %s)", group, comma(n_samples)), NA),
                      grp = factor(group, c("C. difficile patients", "controls", "reference adults")))
  gl <- bk %>% distinct(block, grp, g) %>% arrange(desc(grp))
  bk <- bk %>% group_by(block, grp) %>% arrange(call, .by_group = TRUE) %>%
    mutate(x1 = cumsum(share), x0 = x1 - share) %>% ungroup()
  ggplot(bk, aes(y = grp)) +
    geom_rect(aes(xmin = 100 * x0, xmax = 100 * x1, ymin = as.numeric(grp) - 0.34, ymax = as.numeric(grp) + 0.34, fill = call),
              colour = "white", linewidth = 0.25) +
    geom_text(data = filter(bk, share >= 0.045), aes(x = 100 * (x0 + x1) / 2, label = sprintf("%.0f%%", 100 * share),
              colour = ifelse(call %in% c("below", "above"), "white", INK)), size = pt(5.6), family = FONT) +
    scale_fill_manual(values = C4, labels = C4L, name = NULL) + scale_colour_identity() +
    scale_y_discrete(labels = c("C. difficile patients" = "C. difficile patients (56)", "controls" = "controls (14)",
                                "reference adults" = "reference adults,\nout of sample (1,795)")) +
    scale_x_continuous("share of a sample's features (mean over samples)", labels = c("0", "25", "50", "75", "100%"),
                       breaks = c(0, 25, 50, 75, 100), expand = c(0, 0)) +
    facet_wrap(~block, nrow = 1) +
    labs(y = NULL, title = "every feature, not only those drawn: calls across the whole profile") +
    theme(panel.grid = element_blank(), legend.position = "bottom", legend.key.size = unit(6, "pt"),
          strip.text = element_text(size = 6.5, face = "bold", colour = INK2), axis.text.y = element_text(size = 6.2, colour = INK),
          panel.spacing.x = unit(16, "pt"))
}

# piecewise-linear percentile axis: each tail beyond the range gets as much width as a quarter of the range itself,
# since that is where the calls are, and the uninformative middle is compressed
pw <- function(p) ifelse(p <= 2.5, p / 2.5 * 10, ifelse(p <= 97.5, 10 + (p - 2.5) / 95 * 30, 40 + (p - 97.5) / 2.5 * 10))
pw_axis <- function(name, lim = c(-7, 50)) scale_x_continuous(name, limits = lim, breaks = pw(c(0, 2.5, 25, 50, 75, 97.5, 100)),
                                                               labels = c("0", "2.5", "25", "50", "75", "97.5", ""), expand = c(0, 0))
pw_band <- function() list(annotate("rect", xmin = pw(2.5), xmax = pw(97.5), ymin = -Inf, ymax = Inf, fill = BAND),
                           annotate("rect", xmin = pw(25), xmax = pw(75), ymin = -Inf, ymax = Inf, fill = IQR),
                           annotate("segment", x = pw(50), xend = pw(50), y = -Inf, yend = Inf, colour = MED, linewidth = 0.3))

# ---- v1: split subpanels; dot strips on the compressed axis with a flanking share bar; colorectal as slope panels
fig4v1 <- function() {
  I <- f4_inputs()
  strip <- function(blk, title, xlab) {
    cs <- filter(I$cd, group == "C. difficile cases", block == blk) %>% droplevels()
    ct <- filter(I$cd, group == "controls", block == blk) %>% droplevels() %>% group_by(name) %>% summarise(m = median(pct, na.rm = TRUE))
    ms <- cs %>% filter(is.na(pct)) %>% distinct(name)
    ggplot(cs, aes(y = name)) + pw_band() +
      geom_point(data = filter(cs, !is.na(pct), call == "within"), aes(x = pw(pct)), shape = 16, size = 0.5, colour = WITHIN,
                 alpha = 0.5, position = position_jitter(height = 0.2, width = 0, seed = 4)) +
      geom_point(data = filter(cs, !is.na(pct), call != "within"), aes(x = pw(pct), fill = call), shape = 21, size = 1.3,
                 stroke = 0.18, colour = "white", position = position_jitter(height = 0.22, width = 0.3, seed = 4)) +
      geom_point(data = ms, aes(x = -3.5, y = name), shape = 21, size = 1.5, stroke = 0.7, colour = LOW_L, fill = "white", inherit.aes = FALSE) +
      geom_point(data = ct, aes(x = pw(m), y = name), shape = 23, size = 1.5, stroke = 0.4, colour = INK, fill = "white", inherit.aes = FALSE) +
      scale_fill_manual(values = CALL_F, guide = "none") + pw_axis(xlab) +
      scale_y_discrete(labels = if (blk == "bacterial genera") ital_lab(I$ital) else waiver()) +
      labs(y = NULL, title = title) + theme(panel.grid.major.y = element_blank(), axis.text.y = element_text(size = 6.2, colour = INK))
  }
  # patients and controls as two equal columns of stacked bars on the same rows, so that the contrast is read across
  # the row; the label states the finding that put the row there, in patients against controls
  OFF <- 126
  bars <- function(blk, xlab, head = FALSE) {
    lv <- levels(droplevels(filter(I$sh, block == blk))$name)
    d <- filter(I$sh, block == blk) %>% mutate(c4 = factor(c4, names(C4)), yy = match(as.character(name), lv),
                                                x_off = ifelse(group == "controls", OFF, 0)) %>%
      group_by(name, group) %>% arrange(c4, .by_group = TRUE) %>% mutate(x1 = cumsum(share), x0 = x1 - share) %>% ungroup()
    lb <- filter(I$lab, block == blk) %>%
      mutate(yy = match(as.character(name), lv),
             f = ifelse(side == "gained", "above", ifelse(gone > below, "absent", "below"))) %>%
      left_join(filter(d, group == "controls") %>% select(name, f = c4, cs = share) %>% mutate(f = as.character(f)), by = c("name", "f")) %>%
      mutate(cs = coalesce(cs, 0), pv = ifelse(f == "above", gain, ifelse(f == "absent", gone, below)),
             lab = sprintf("%.0f%% vs %.0f%% %s", 100 * pv, 100 * cs, f))
    g <- ggplot(d) +
      geom_rect(aes(xmin = x_off + 100 * x0, xmax = x_off + 100 * x1, ymin = yy - 0.32, ymax = yy + 0.32, fill = c4),
                colour = "white", linewidth = 0.15) +
      geom_text(data = lb, aes(x = OFF + 104, y = yy, label = lab, colour = col), hjust = 0, size = pt(5.6), family = FONT) +
      scale_fill_manual(values = C4, guide = "none") + scale_colour_identity() +
      scale_y_continuous(expand = c(0, 0), breaks = NULL) +
      scale_x_continuous(xlab, breaks = c(0, 50, 100, OFF, OFF + 50, OFF + 100), labels = c("0", "50", "100%", "0", "50", "100%"),
                         expand = c(0, 0)) +
      # limits on the coordinate system, not the scales, so the column headers above the top row are kept
      coord_cartesian(xlim = c(-2, OFF + 170), ylim = c(0.5, length(lv) + 0.5), clip = "off") + labs(y = NULL) +
      theme(panel.grid = element_blank(), axis.line.y = element_blank(), axis.line.x = element_blank(),
            plot.margin = margin(if (head) 12 else 2, 2, 2, 4))
    if (head) g <- g + annotate("text", x = c(50, OFF + 50), y = length(lv) + 0.95, label = c("patients (56)", "controls (14)"),
                                size = pt(6.4), family = FONT, fontface = "bold", colour = INK)
    g
  }
  fam <- strip("bacterial genera", expression(bold("56 "*bolditalic("C. difficile")*" patients: bacterial families")), NULL)
  gen <- strip("gene families", "gene families", "percentile of the reference population (tails widened)")
  bf <- bars("bacterial genera", NULL, head = TRUE); bg <- bars("gene families", "share of samples in each call")
  key1 <- key_strip(list(KEY$low, KEY$within, KEY$high, modifyList(KEY$absent, list(label = "missing: unexpected")),
                         modifyList(KEY$ctrl, list(label = "controls' median"))))
  # colorectal: one slope panel per feature, controls to cases, one line per cohort
  cl <- I$cr %>% select(block, name, study, controls = median_pct_control, cases = median_pct_case, d) %>%
    pivot_longer(c(controls, cases), names_to = "arm", values_to = "pct") %>%
    mutate(x = ifelse(arm == "controls", 1, 2), col = ifelse(d < 0, LOW, HIGH))
  st <- I$crs %>% mutate(strip = paste0(stringr::str_wrap(as.character(name), 24), "\n", lab))
  cl <- left_join(cl, select(st, block, name, strip), by = c("block", "name"))
  cl$strip <- factor(cl$strip, st$strip[order(st$block, -st$m)])
  slope <- ggplot(cl, aes(x, pct, group = study)) +
    annotate("rect", xmin = -Inf, xmax = Inf, ymin = 2.5, ymax = 97.5, fill = BAND) +
    annotate("rect", xmin = -Inf, xmax = Inf, ymin = 25, ymax = 75, fill = IQR) +
    annotate("segment", x = -Inf, xend = Inf, y = 50, yend = 50, colour = MED, linewidth = 0.3) +
    geom_line(aes(colour = col), linewidth = 0.4) + geom_point(aes(colour = col), size = 0.7) +
    facet_wrap(~strip, nrow = 2) + scale_colour_identity() +
    scale_x_continuous(NULL, breaks = 1:2, labels = c("controls", "cases"), expand = expansion(add = 0.25)) +
    scale_y_continuous("median percentile", limits = c(0, 100), breaks = c(2.5, 50, 97.5), labels = c("2.5", "50", "97.5")) +
    labs(title = "nine colorectal cancer cohorts: one line per cohort, its controls' median to its cases'") +
    theme(panel.grid = element_blank(), strip.text = element_text(size = 5.8, face = "plain", lineheight = 0.9),
          axis.text = element_text(size = 5.6), panel.spacing = unit(4, "pt"))
  bd <- breakdown_panel(I$bk)
  top <- (fam | bf) / (gen | bg) + plot_layout(widths = c(1.75, 1.25), heights = c(12, 5))
  p <- wrap_elements(full = top) / key1 / wrap_elements(full = bd) / wrap_elements(full = slope) +
    plot_layout(heights = unit(c(1.25, 9, 0.62, 1.15), c("null", "pt", "null", "null"))) +
    plot_annotation(tag_levels = list(c("a", "", "b", "c"))) & theme(plot.tag = element_text(size = 9, face = "bold", family = FONT))
  save_fig(p, "fig4_v1", DOUBLE, 8.2)
}

# ---- v2: density ("topology") of each feature's patient percentiles, mass beyond the range filled by side
fig4v2 <- function() {
  I <- f4_inputs()
  dens <- function(x, n_all) {
    x <- x[!is.na(x)]; if (length(x) < 3) return(NULL)
    d <- density(x, from = 0, to = 100, bw = 3, n = 256)
    tibble(p = d$x, y = d$y / max(d$y) * length(x) / n_all)   # area scaled by the share placed, so absences shrink it
  }
  rd <- I$cd %>% group_by(block, name, group) %>%
    group_modify(~ { n <- nrow(.x); r <- dens(.x$pct, n); if (is.null(r)) tibble(p = numeric(), y = numeric()) else r }) %>% ungroup() %>%
    mutate(yr = as.numeric(name), part = ifelse(p < 2.5, "below", ifelse(p > 97.5, "above", "within")))
  ab <- I$sh %>% filter(group == "C. difficile cases", c4 == "absent") %>% mutate(yr = as.numeric(name))
  lb <- I$lab %>% mutate(yr = as.numeric(name))
  ridge <- function(blk, title, xl) {
    r <- filter(rd, block == blk); lv <- levels(droplevels(filter(I$cd, block == blk))$name)
    r <- mutate(r, yr = match(as.character(name), lv)); a <- filter(ab, block == blk) %>% mutate(yr = match(as.character(name), lv))
    l <- filter(lb, block == blk) %>% mutate(yr = match(as.character(name), lv))
    cs <- filter(r, group == "C. difficile cases"); ct <- filter(r, group == "controls")
    ggplot() + ref_band() +
      geom_ribbon(data = cs, aes(x = p, ymin = yr - 0.4, ymax = yr - 0.4 + 0.95 * y, group = interaction(name, part), fill = part),
                  colour = NA, alpha = 0.95) +
      geom_line(data = cs, aes(x = p, y = yr - 0.4 + 0.95 * y, group = name), colour = GREY_D, linewidth = 0.25) +
      geom_line(data = ct, aes(x = p, y = yr - 0.4 + 0.95 * y, group = name), colour = INK, linewidth = 0.3, linetype = "22") +
      geom_rect(data = a, aes(xmin = -1 - 13 * share, xmax = -1, ymin = yr - 0.38, ymax = yr - 0.05), fill = LOW_L) +
      geom_text(data = l, aes(x = 103, y = yr - 0.15, label = lab, colour = col), hjust = 0, size = pt(5.6), family = FONT) +
      scale_fill_manual(values = c(below = LOW, within = "#BFBFBF", above = HIGH), guide = "none") + scale_colour_identity() +
      scale_y_continuous(breaks = seq_along(lv), labels = if (blk == "bacterial genera") ital_lab(I$ital)(lv) else lv,
                         expand = expansion(add = c(0.5, 0.7))) +
      scale_x_continuous(xl, limits = c(-15, 124), breaks = c(2.5, 25, 50, 75, 97.5), labels = c("2.5", "25", "50", "75", "97.5"), expand = c(0, 0)) +
      labs(y = NULL, title = title) + theme(panel.grid = element_blank(), axis.text.y = element_text(size = 6.2, colour = INK, vjust = 0.2))
  }
  ka <- key_strip(list(list(type = "pt", pch = 15, fill = LOW, col = LOW, sz = 1.5, lwd = 0, label = "patients below"),
                       list(type = "pt", pch = 15, fill = "#BFBFBF", col = "#BFBFBF", sz = 1.5, lwd = 0, label = "within"),
                       list(type = "pt", pch = 15, fill = HIGH, col = HIGH, sz = 1.5, lwd = 0, label = "above"),
                       list(type = "seg", col = INK, lwd = 0.3, label = "controls (dashed)"),
                       list(type = "pt", pch = 15, fill = LOW_L, col = LOW_L, sz = 1.5, lwd = 0, label = "left bar: absent")))
  fam <- ridge("bacterial genera", expression(bold("56 "*bolditalic("C. difficile")*" patients: where each feature's patients fall")), NULL)
  gen <- ridge("gene families", "gene families", "percentile of the reference population")
  # colorectal: each cohort's shift, case median minus control median, on a shift axis
  cs <- I$cr %>% mutate(yr = as.numeric(name), col = ifelse(d < 0, LOW, HIGH))
  sft <- ggplot(cs, aes(y = name)) + geom_vline(xintercept = 0, colour = MED, linewidth = 0.3) +
    geom_point(aes(x = d, fill = col), shape = 21, colour = "white", size = 1.5, stroke = 0.2,
               position = position_jitter(height = 0.15, width = 0, seed = 3)) +
    geom_text(data = I$crs, aes(x = 42, y = name, label = lab), colour = LOW, hjust = 0, size = pt(5.6), family = FONT) +
    geom_point(data = I$crs, aes(x = m, y = name), shape = 124, size = 3, colour = INK) +
    facet_grid(block ~ ., scales = "free_y", space = "free_y", switch = "y") + scale_fill_identity() +
    scale_y_discrete(labels = ital_lab(I$ital2)) +
    scale_x_continuous("cases' median minus controls' median, percentile points", limits = c(-80, 60), breaks = c(-75, -50, -25, 0, 25)) +
    labs(y = NULL, title = "nine colorectal cancer cohorts: one dot per cohort; bar, the median shift") +
    theme(panel.grid.major.y = element_blank(), strip.placement = "outside",
          strip.text.y.left = element_text(angle = 90, size = 6.5, face = "bold", colour = INK2), axis.text.y = element_text(size = 6.2, colour = INK))
  bd <- breakdown_panel(I$bk)
  p <- wrap_elements(full = fam / gen + plot_layout(heights = c(12, 5))) / ka / wrap_elements(full = bd) / wrap_elements(full = sft) +
    plot_layout(heights = unit(c(1.6, 9, 0.62, 1.1), c("null", "pt", "null", "null"))) +
    plot_annotation(tag_levels = list(c("a", "", "b", "c"))) & theme(plot.tag = element_text(size = 9, face = "bold", family = FONT))
  save_fig(p, "fig4_v2", DOUBLE, 8.6)
}

# ---- v3: binned shares ("histogram as a heatmap"), cases beside controls; colorectal as a cohort-by-feature heatmap
fig4v3 <- function() {
  I <- f4_inputs()
  BIN <- c("absent", "0-2.5", "2.5-25", "25-75", "75-97.5", "97.5-100")
  hb <- I$cd %>% mutate(bin = ifelse(is.na(pct), "absent", as.character(cut(pct, c(-1, 2.5, 25, 75, 97.5, 101), labels = BIN[-1]))),
                        bin = factor(bin, BIN), grp = ifelse(group == "controls", "controls (14)", "patients (56)")) %>%
    count(block, name, grp, bin, .drop = FALSE) %>% group_by(block, name, grp) %>% mutate(share = n / ifelse(grp == "controls (14)", I$n_ctrl, I$n_case)) %>% ungroup() %>%
    semi_join(distinct(I$cd, block, name), by = c("block", "name")) %>% filter(!is.na(grp)) %>%
    mutate(grp = factor(grp, c("patients (56)", "controls (14)")),
           hue = ifelse(bin %in% c("absent", "0-2.5"), "lo", ifelse(bin == "97.5-100", "hi", "mid")))
  # sequential fill within each hue: white -> the call colour, by share; the middle bins in grey
  mix <- function(c, s) grDevices::rgb(grDevices::colorRamp(c("white", c))(pmin(s / 0.6, 1)) / 255)
  hb <- mutate(hb, fill = ifelse(hue == "lo", mapply(mix, ifelse(bin == "absent", "#7F8FB5", LOW), share),
                                 ifelse(hue == "hi", mapply(mix, HIGH, share), mapply(mix, "#6E6E6E", share))))
  hm <- ggplot(hb, aes(x = bin, y = name)) + geom_tile(aes(fill = fill), colour = "white", linewidth = 0.5) +
    geom_text(aes(label = ifelse(share >= 0.05, sprintf("%.0f", 100 * share), ""), colour = ifelse(share > 0.35, "white", INK)),
              size = pt(5.4), family = FONT) +
    facet_grid(block ~ grp, scales = "free_y", space = "free_y", switch = "y") + scale_fill_identity() + scale_colour_identity() +
    scale_y_discrete(labels = ital_lab(I$ital)) +
    scale_x_discrete("percentile bin of the reference population (reference range 2.5-97.5)", position = "bottom") +
    labs(y = NULL, title = expression(bold(bolditalic("C. difficile")*": % of patients and of controls in each percentile bin"))) +
    theme(panel.grid = element_blank(), axis.line = element_blank(), axis.ticks = element_blank(), strip.placement = "outside",
          axis.text.x = element_text(size = 5.6), axis.text.y = element_text(size = 6.2, colour = INK),
          strip.text.y.left = element_text(angle = 90, size = 6.5, face = "bold", colour = INK2),
          strip.text.x = element_text(size = 6.5, face = "bold", hjust = 0.5), panel.spacing = unit(5, "pt"))
  # colorectal heatmap: shift per cohort, diverging blue-grey-orange around zero
  ch <- I$cr %>% mutate(coh = cohort_lab(study))
  sh <- ggplot(ch, aes(x = coh, y = name)) + geom_tile(aes(fill = d), colour = "white", linewidth = 0.5) +
    geom_text(aes(label = sprintf("%.0f", d), colour = ifelse(abs(d) > 30, "white", INK)), size = pt(5.2), family = FONT) +
    geom_text(data = I$crs, aes(x = 10, y = name, label = lab), inherit.aes = FALSE, hjust = 0, colour = LOW, size = pt(5.6), family = FONT) +
    facet_grid(block ~ ., scales = "free_y", space = "free_y", switch = "y") +
    scale_fill_gradient2(low = LOW, mid = "#F2F2F2", high = HIGH, midpoint = 0, limits = c(-60, 60), oob = scales::squish,
                         name = "cases minus controls, percentile points") + scale_colour_identity() +
    scale_y_discrete(labels = ital_lab(I$ital2)) + scale_x_discrete(NULL, expand = expansion(add = c(0.5, 1.6))) +
    coord_cartesian(clip = "off") +
    labs(y = NULL, title = "nine colorectal cancer cohorts: each cohort's shift, cases' median minus controls'") +
    theme(panel.grid = element_blank(), axis.line = element_blank(), axis.ticks = element_blank(), strip.placement = "outside",
          axis.text.x = element_text(size = 5.6, angle = 30, hjust = 1), axis.text.y = element_text(size = 6.2, colour = INK),
          strip.text.y.left = element_text(angle = 90, size = 6.5, face = "bold", colour = INK2), legend.position = "bottom",
          legend.key.height = unit(5, "pt"), legend.key.width = unit(22, "pt"), legend.title = element_text(size = 6, vjust = 1))
  bd <- breakdown_panel(I$bk)
  p <- wrap_elements(full = hm) / wrap_elements(full = bd) / wrap_elements(full = sh) + plot_layout(heights = c(1.25, 0.6, 1.15)) +
    plot_annotation(tag_levels = "a") & theme(plot.tag = element_text(size = 9, face = "bold", family = FONT))
  save_fig(p, "fig4_v3", DOUBLE, 8.4)
}


# ================================================================= Figure 3: two diseases drawn the same way
# One layout for both: (a) C. difficile and (b) colorectal cancer each get the same two parts per row, every patient
# against the reference band on an axis whose tails are widened (the calls are there) and the uninformative middle
# compressed, then the share of patients and of controls in each call as two equal stacked bars on that row, with the
# finding that put the row there stated as patients against controls. (c) is the same breakdown over every feature, the
# view that involves no selection at all.
f3_rows <- function(d, n_pat, n_ctrl, pat) {
  # d: block, name, sample, group (pat | "controls"), pct, call; returns per-row shares with a "not detected" remainder
  ng <- setNames(c(n_pat, n_ctrl), c(pat, "controls"))
  d %>% filter(call != "not_assessable") %>%
    mutate(c4 = recode(as.character(call), low = "below", high = "above", within = "within", expected_but_missing = "absent")) %>%
    count(block, name, group, c4) %>% group_by(block, name, group) %>%
    group_modify(~ bind_rows(.x, tibble(c4 = "undetected", n = ng[[.y$group]] - sum(.x$n)))) %>%
    mutate(share = n / ng[group]) %>% ungroup()
}
f3_strip <- function(d, pat, blk, ital, title, xlab, ptsz = 1.3, wsz = 0.5, walpha = 0.5, xnum = TRUE, undet0 = FALSE,
                     pat_lab = "patients") {
  cs <- filter(d, group == pat, block == blk, call != "not_assessable") %>% droplevels()
  # undet0 (journal Fig. 3a, 2026-10-30): the medians count an undetected sample as the 0th percentile, over every sample,
  # as the shift in the row label does (figS2_volcano.csv); otherwise the medians are over the carriers
  # (a sample without a row for the feature did not detect it: the group's sample count pads those with 0)
  med_of <- function(x, g) {
    if (!undet0) return(x %>% summarise(m = median(pct, na.rm = TRUE)))
    n_g <- n_distinct(d$sample[d$group == g])
    x %>% summarise(m = median(c(coalesce(pct, 0), rep(0, n_g - n_distinct(sample)))))
  }
  ct <- filter(d, group == "controls", block == blk) %>% droplevels() %>% group_by(name) %>% med_of("controls")
  ms <- cs %>% filter(is.na(pct)) %>% distinct(name)
  pm <- (if (undet0) filter(d, group == pat, block == blk) %>% droplevels() else cs) %>% group_by(name) %>% med_of(pat)
  ggplot(cs, aes(y = name)) + pw_band() +
    geom_point(data = filter(cs, !is.na(pct), call == "within"), aes(x = pw(pct)), shape = 16, size = wsz, colour = WITHIN,
               alpha = walpha, position = position_jitter(height = 0.22, width = 0, seed = 4)) +
    geom_point(data = filter(cs, !is.na(pct), call != "within"), aes(x = pw(pct), fill = call), shape = 21, size = ptsz,
               stroke = 0.15, colour = "white", position = position_jitter(height = 0.24, width = 0.3, seed = 4)) +
    geom_point(data = ms, aes(x = -3.5, y = name), shape = 21, size = 1.5, stroke = 0.7, colour = LOW_L, fill = "white", inherit.aes = FALSE) +
    # the two medians, so that the shift between the groups is read on the row as well as the calls
    geom_segment(data = left_join(pm, ct, by = "name", suffix = c("_p", "_c")), aes(x = pw(m_c), xend = pw(m_p), y = name, yend = name),
                 colour = INK, linewidth = 0.35, inherit.aes = FALSE) +
    geom_point(data = ct, aes(x = pw(m), y = name), shape = 23, size = 1.5, stroke = 0.4, colour = INK, fill = "white", inherit.aes = FALSE) +
    geom_point(data = pm, aes(x = pw(m), y = name), shape = 23, size = 1.5, stroke = 0.4, colour = "white", fill = INK, inherit.aes = FALSE) +
    scale_fill_manual(values = CALL_F, guide = "none") + pw_axis(xlab) +
    scale_y_discrete(labels = ital_lab(ital)) +
    labs(y = NULL, title = title) +
    theme(panel.grid.major.y = element_blank(), axis.text.y = element_text(size = 6.2, colour = INK),
          plot.title = element_text(size = 6.8, face = "bold"),
          axis.text.x = if (xnum) element_text(size = 6.5, colour = INK2) else element_blank())
}
f3_bars <- function(sh, lab, blk, pat, heads, xlab, OFF = 126, xr = 176) {
  lv <- levels(droplevels(filter(sh, block == blk))$name)
  d <- filter(sh, block == blk) %>% mutate(c4 = factor(c4, names(C4)), yy = match(as.character(name), lv),
                                           x_off = ifelse(group == "controls", 0, OFF)) %>%   # comparison group left; heads in that order
    group_by(name, group) %>% arrange(c4, .by_group = TRUE) %>% mutate(x1 = cumsum(share), x0 = x1 - share) %>% ungroup()
  lb <- filter(lab, block == blk) %>% mutate(yy = match(as.character(name), lv))
  g <- ggplot(d) +
    geom_rect(aes(xmin = x_off + 100 * x0, xmax = x_off + 100 * x1, ymin = yy - 0.32, ymax = yy + 0.32, fill = c4),
              colour = "white", linewidth = 0.15) +
    geom_text(data = lb, aes(x = OFF + 104, y = yy, label = lab, colour = col), hjust = 0, size = pt(5.6), family = FONT) +
    scale_fill_manual(values = C4, guide = "none") + scale_colour_identity() +
    scale_y_continuous(expand = c(0, 0), breaks = NULL) +
    scale_x_continuous(xlab, breaks = c(0, 50, 100, OFF, OFF + 50, OFF + 100), labels = c("0", "50", "100%", "0", "50", "100%"),
                       expand = c(0, 0)) +
    coord_cartesian(xlim = c(-2, OFF + xr), ylim = c(0.5, length(lv) + 0.5), clip = "off") + labs(y = NULL) +
    theme(panel.grid = element_blank(), axis.line.y = element_blank(), axis.line.x = element_blank(),
          plot.margin = margin(if (!is.null(heads)) 12 else 2, 2, 2, 4),
          axis.text.x = if (is.null(heads)) element_text(size = 6.5, colour = INK2) else element_blank())
  if (!is.null(heads)) g <- g + annotate("text", x = c(50, OFF + 50), y = length(lv) + 0.95, label = heads,
                                         size = pt(6.4), family = FONT, fontface = "bold", colour = INK)
  g
}
# Hadza rows for the Fig. 3 geometry (Fig. 5c and its BICOB version): the Hadza samples and the 12 US participants of the
# same study, as the f3_* helpers expect them (group "Hadza" | "controls"); shares and labels are computed from the
# per-sample calls in f4_range_hadza.csv exactly as for the disease cohorts, so no number is entered by hand.
# `keep` optionally restricts the rows drawn (the BICOB version shows fewer).
hadza_inputs <- function(keep = NULL) {
  hz <- read_csv(file.path(D, "f4_range_hadza.csv"), show_col_types = FALSE) %>%
    filter(group %in% c("Hadza (Tanzania)", "US participants, same study")) %>%
    mutate(block = factor(ifelse(block == "Common gut genera", "genera", tolower(block)), c("genera", "gene families")),
           name = sub(" \\(ex [^)]*\\)$", "", sub(" \\[EC:[^]]*\\]$", "", name)),   # "Neobittarella (ex Bilen et al. 2018)"
           group = ifelse(group == "Hadza (Tanzania)", "Hadza", "controls"))
  stopifnot(all(hz$call %in% c(names(CALL_F), "not_assessable")))
  if (!is.null(keep)) { stopifnot(all(keep %in% hz$name)); hz <- filter(hz, name %in% keep) }
  n_h <- n_distinct(hz$sample[hz$group == "Hadza"]); n_c <- n_distinct(hz$sample[hz$group == "controls"])
  ord <- hz %>% filter(group == "Hadza", call != "not_assessable") %>% group_by(block, name) %>%
    summarise(m = median(pct, na.rm = TRUE), .groups = "drop") %>% arrange(block, m) %>% pull(name)
  hz <- mutate(hz, name = factor(name, unique(ord)))
  sh <- f3_rows(hz, n_h, n_c, "Hadza") %>% mutate(name = factor(as.character(name), levels(hz$name)))
  w <- sh %>% select(block, name, group, c4, share) %>%
    pivot_wider(names_from = c4, values_from = share, values_fill = 0)
  for (k in c("below", "absent", "above")) if (!k %in% names(w)) w[[k]] <- 0
  # the row's call is the journal rule: above if more Hadza samples are above than lost, else the larger of absent and below
  hw <- filter(w, group == "Hadza") %>%
    mutate(want = ifelse(above > below + absent, "above", ifelse(absent > below, "absent", "below")),
           pv = ifelse(want == "above", above, ifelse(want == "absent", absent, below)))
  cw <- filter(w, group == "controls") %>% select(block, name, c_below = below, c_absent = absent, c_above = above)
  lab <- left_join(hw, cw, by = c("block", "name")) %>%
    mutate(cs = coalesce(ifelse(want == "above", c_above, ifelse(want == "absent", c_absent, c_below)), 0),
           lab = sprintf("%.0f%% vs %.0f%% %s", 100 * pv, 100 * cs, want), col = ifelse(want == "above", HIGH, LOW)) %>%
    select(block, name, want, pv, cs, lab, col)
  list(d = hz, sh = sh, lab = lab, n_h = n_h, n_c = n_c, ital = unique(as.character(hz$name[hz$block == "genera"])))
}

f3_breakdown <- function(bk, pat_lab = "patients") {
  bk <- bk %>% mutate(call = factor(call, names(C4)),
                      grp = factor(group, c("patients", "controls", "reference adults")),
                      col = factor(col, unique(col)))
  bk <- bk %>% group_by(dis, col, grp) %>% arrange(call, .by_group = TRUE) %>% mutate(x1 = cumsum(share), x0 = x1 - share) %>% ungroup()
  nl <- bk %>% distinct(dis, col, grp, n_samples) %>% group_by(dis, grp) %>% summarise(n = max(n_samples), .groups = "drop")
  ggplot(bk, aes(y = grp)) +
    geom_rect(aes(xmin = 100 * x0, xmax = 100 * x1, ymin = as.numeric(grp) - 0.36, ymax = as.numeric(grp) + 0.36, fill = call),
              colour = "white", linewidth = 0.25) +
    geom_text(data = filter(bk, share >= 0.05), aes(x = 100 * (x0 + x1) / 2, label = sprintf("%.0f%%", 100 * share),
              colour = ifelse(call %in% c("below", "above"), "white", INK)), size = pt(5.6), family = FONT) +
    scale_fill_manual(values = C4[1:4], labels = C4L[1:4], name = NULL) + scale_colour_identity() +
    scale_y_discrete(labels = c(patients = pat_lab, controls = "controls", "reference adults" = "reference adults")) +
    scale_x_continuous("share of a sample's features (mean over samples)", labels = c("0", "25", "50", "75", "100%"),
                       breaks = c(0, 25, 50, 75, 100), expand = c(0, 0)) +
    facet_grid(dis ~ col, switch = "y", labeller = labeller(dis = as_labeller(c("C. difficile" = "italic('C. difficile')",
                                                                                   colorectal = "colorectal"), default = label_parsed))) +
    labs(y = NULL, title = "every assessed feature, not only those drawn: mean share of a sample's features in each call") +
    # no legend: the four colours are the four calls already keyed in the strip above (c) and used by the bars of (a, b)
    theme(panel.grid = element_blank(), legend.position = "none",
          strip.text.x = element_text(size = 6.5, face = "bold", colour = INK2),
          # set horizontally: a rotated strip is clipped to its three-bar panel at this height
          strip.text.y.left = element_text(size = 6.2, face = "bold", colour = INK2, angle = 0, hjust = 0, vjust = 0.5,
                                           margin = margin(0, 4, 0, 0)),
          strip.placement = "outside", axis.text.y = element_text(size = 6.2, colour = INK),
          panel.spacing.x = unit(16, "pt"), panel.spacing.y = unit(6, "pt"), plot.title = element_text(size = 6.8, face = "bold"))
}

# (d) the two per-sample summaries checkGM reports, out of sample only: one panel per disease and metric, groups by
# position. Violet marks a checkGM output (dark = deviation score, light = fraction outside); reference adults carry the
# fraction outside only, as the expectation, and are drawn as a box without points (thousands of samples).
ACC_L <- "#AE9BD3"; FO_CAP <- 0.4
f3_metrics_panel <- function(pat_lab = "patients") {
  # checkGM-WI as its healthy percentile, as in the final figure set (results/s20, scripts/s20_wi_reference.py)
  WIPC <- bind_rows(read_csv(file.path(P, "results/s20/wi_percentile_samples_assembly.csv"), show_col_types = FALSE),
                    read_csv(file.path(P, "results/s20/wi_percentile_samples_reads.csv"), show_col_types = FALSE)) %>%
    distinct(analysis_id, .keep_all = TRUE)
  m <- read_csv(file.path(D, "f3_metrics.csv"), show_col_types = FALSE) %>%
    mutate(value = ifelse(metric == "deviation score", WIPC$p[match(sample, WIPC$analysis_id)], value))
  stopifnot(!anyNA(m$value))
  au <- read_csv(file.path(D, "f3_metrics_auroc.csv"), show_col_types = FALSE)
  lv_p <- c("C. difficile|deviation score", "C. difficile|fraction outside", "colorectal|deviation score", "colorectal|fraction outside")
  strip_of <- c("C. difficile|deviation score" = "bolditalic('C. difficile')*bold(': checkGM-WI')",
                "C. difficile|fraction outside" = "bolditalic('C. difficile')*bold(': checkGM-FO, genus')",
                "colorectal|deviation score" = "bold('colorectal: checkGM-WI')",
                "colorectal|fraction outside" = "bold('colorectal: checkGM-FO, species')")
  one <- function(key) {
    d <- m %>% filter(paste(dis, metric, sep = "|") == key) %>%
      mutate(grp = factor(group, intersect(c("controls", "patients", "reference adults"), unique(group))))
    fo <- d$metric[1] == "fraction outside"; col <- if (fo) ACC_L else ACC
    if (fo) d <- mutate(d, y = 100 * pmin(value, FO_CAP)) else d <- mutate(d, y = value)
    a <- filter(au, paste(dis, metric, sep = "|") == key)
    al <- if (a$n_studies > 1) sprintf("AUROC %.2f (%d-cohort mean)", a$auroc, a$n_studies) else sprintf("AUROC %.2f (one study)", a$auroc)
    nl <- d %>% count(grp) %>% mutate(lab = sprintf("%s\n%s", ifelse(grp == "patients", pat_lab, as.character(grp)), comma(n)))
    g <- ggplot(d, aes(grp, y))
    # the 5 % a reference adult is expected to carry outside the 2.5-97.5 range, by construction
    if (fo) g <- g + geom_hline(yintercept = 5, colour = MUTED, linewidth = 0.3, linetype = "22")
    g <- g +
      geom_point(data = filter(d, grp != "reference adults"), colour = col, shape = 16, size = 0.4, alpha = 0.4,
                 position = position_jitter(width = 0.2, height = 0, seed = 3)) +
      geom_boxplot(fill = col, colour = if (fo) INK2 else INK, width = 0.46, linewidth = 0.3, outlier.shape = NA,
                   alpha = 0.6, staplewidth = 0) +
      scale_x_discrete(NULL, labels = setNames(nl$lab, nl$grp)) +
      labs(title = parse(text = strip_of[[key]])[[1]], subtitle = al,
           y = if (fo) "% of features\noutside" else "checkGM-WI\npercentile") +
      theme(panel.grid.major.x = element_blank(), axis.text.x = element_text(size = 6, colour = INK, lineheight = 0.9),
            axis.title.y = element_text(size = 6, colour = INK2, angle = 90, margin = margin(r = 2)),
            plot.margin = margin(8, 6, 2, 2),
            plot.title = element_text(size = 6.5, face = "bold", colour = INK2, margin = margin(0, 0, 1, 0)),
            plot.subtitle = element_text(size = 6, colour = INK, margin = margin(0, 0, 2, 0)))
    if (fo) g + scale_y_continuous(limits = c(0, 100 * FO_CAP), breaks = seq(0, 40, 10),
                                   labels = c("0", "10", "20", "30", "≥40"), expand = expansion(mult = c(0, 0.02)))
    else g + scale_y_continuous(expand = expansion(mult = 0.04), labels = function(b) sub("^-", MINUS, format(b, trim = TRUE)))
  }
  wrap_plots(lapply(lv_p, one), nrow = 1, widths = c(2, 3, 2, 3))
}

fig4 <- function() {
  I <- f4_inputs()
  # ---- (a) C. difficile
  # label: for a lost row the largest of below, missing (>= 97.5 % rule) and absent (not detected) in patients; else above
  shw <- I$sh %>% select(block, name, group, c4, share) %>% pivot_wider(names_from = c4, values_from = share, values_fill = 0)
  for (k in c("below", "absent", "above", "undetected")) if (!k %in% names(shw)) shw[[k]] <- 0
  cdl <- I$lab %>% left_join(filter(shw, group == "C. difficile cases") %>% select(block, name, p_b = below, p_m = absent, p_u = undetected),
                             by = c("block", "name")) %>%
    left_join(filter(shw, group == "controls") %>% select(block, name, c_b = below, c_m = absent, c_u = undetected, c_a = above),
              by = c("block", "name")) %>%
    mutate(want = ifelse(side == "gained", "above", ifelse(p_u > pmax(p_b, p_m), "absent", ifelse(p_m > p_b, "missing", "below"))),
           pv = case_when(want == "above" ~ gain, want == "missing" ~ p_m, want == "absent" ~ p_u, TRUE ~ p_b),
           cs = coalesce(case_when(want == "above" ~ c_a, want == "missing" ~ c_m, want == "absent" ~ c_u, TRUE ~ c_b), 0),
           lab = if (I$byrow) lab else sprintf("%.0f%% vs %.0f%% %s", 100 * pv, 100 * cs, want))
  shc <- I$sh %>% mutate(group = ifelse(group == "C. difficile cases", "patients", group))
  cdd <- I$cd %>% mutate(group = ifelse(group == "C. difficile cases", "patients", group))
  a1 <- f3_strip(cdd, "patients", "bacterial genera", I$ital,
                 expression(bold(bolditalic("C. difficile")*": 56 cases, one dot each")), NULL, xnum = FALSE, undet0 = TRUE)
  a2 <- f3_strip(cdd, "patients", "gene families", I$ital, NULL, NULL, undet0 = TRUE)
  a3 <- f3_bars(shc, cdl, "bacterial genera", "patients", c("controls (14)", "cases (56)"), NULL)
  a4 <- f3_bars(shc, cdl, "gene families", "patients", NULL, NULL)
  # ---- (b) colorectal cancer: the same rows as before, every patient of the nine cohorts
  cm <- read_csv(file.path(D, "f3_crc_samples_meta.csv"), show_col_types = FALSE)
  n_p <- sum(cm$group == "CRC patients"); n_c <- sum(cm$group == "controls")
  cr <- read_csv(file.path(D, "f3_range_crc_samples.csv"), show_col_types = FALSE) %>%
    mutate(block = factor(ifelse(block == "Function", "pathways", tolower(block)), c("taxa", "pathways")),
           group = ifelse(group == "CRC patients", "patients", group))
  o3 <- cr %>% filter(group == "patients") %>% group_by(block, name) %>% summarise(m = median(pct, na.rm = TRUE), .groups = "drop") %>%
    arrange(block, m) %>% pull(name)
  cr <- mutate(cr, name = factor(name, unique(o3)))
  shr <- f3_rows(cr, n_p, n_c, "patients") %>% mutate(name = factor(name, levels(cr$name)))
  lost <- shr %>% filter(c4 %in% c("below", "absent")) %>% group_by(block, name, group) %>% summarise(s = sum(share), .groups = "drop") %>%
    pivot_wider(names_from = group, values_from = s, values_fill = 0)
  crl <- I$crs %>% mutate(name = factor(as.character(name), levels(cr$name))) %>% left_join(lost, by = c("block", "name")) %>%
    # the cohort-level median shift is what the text quotes for these rows; the pooled shares are in the bars
    mutate(lab = paste0(lab, " cohorts"), col = LOW)
  ital_b <- unique(as.character(cr$name[cr$block == "taxa"]))
  b1 <- f3_strip(cr, "patients", "taxa", ital_b,
                 sprintf("colorectal cancer: %s cases, nine cohorts", comma(n_p)), NULL, ptsz = 0.9, wsz = 0.3, walpha = 0.25, xnum = FALSE)
  b2 <- f3_strip(cr, "patients", "pathways", ital_b, NULL, "percentile of the reference population (tails widened)",
                 ptsz = 0.9, wsz = 0.3, walpha = 0.25)
  b3 <- f3_bars(shr, crl, "taxa", "patients", c(sprintf("controls (%s)", n_c), sprintf("cases (%s)", n_p)), NULL)
  b4 <- f3_bars(shr, crl, "pathways", "patients", NULL, "share of samples in each call")
  key1 <- key_strip(list(KEY$low, KEY$within, KEY$high, modifyList(KEY$absent, list(label = "missing: unexpected")),
                         modifyList(KEY$ctrl, list(label = "controls' median")),
                         modifyList(KEY$ctrl, list(fill = INK, col = "white", label = "cases' median")),
                         list(type = "pt", pch = 15, fill = "#F5F5F5", col = "#DDDDDD", sz = 1.5, lwd = 0, label = "bar: absent (not detected)")))
  # ---- (c) every feature
  b_cd <- read_csv(file.path(D, "f3_breakdown_cdi.csv"), show_col_types = FALSE) %>%
    mutate(dis = "C. difficile", col = ifelse(block == "bacterial genera", "bacterial genera", "gene families / pathways"),
           group = recode(group, "C. difficile patients" = "patients"))
  b_cr <- read_csv(file.path(D, "f3_breakdown_crc.csv"), show_col_types = FALSE) %>%
    mutate(dis = "colorectal", col = ifelse(block == "bacterial genera", "bacterial genera", "gene families / pathways"),
           group = recode(group, "CRC patients" = "patients"))
  bk <- bind_rows(b_cd, b_cr) %>% mutate(dis = factor(dis, c("C. difficile", "colorectal")))
  c1 <- f3_breakdown(bk, pat_lab = "cases")
  W <- c(1.65, 1.35)
  ra <- (a1 | a3) / (a2 | a4) + plot_layout(widths = W, heights = c(nlevels(droplevels(filter(I$cd, block == "bacterial genera"))$name),
                                                                   nlevels(droplevels(filter(I$cd, block == "gene families"))$name)))
  rb <- (b1 | b3) / (b2 | b4) + plot_layout(widths = W, heights = c(6, 6))
  d1 <- f3_metrics_panel(pat_lab = "cases")
  p <- wrap_elements(full = ra) / wrap_elements(full = rb) / key1 / wrap_elements(full = c1) / wrap_elements(full = d1) +
    plot_layout(heights = unit(c(1.25, 1.05, 9, 0.68, 0.56), c("null", "null", "pt", "null", "null"))) +
    plot_annotation(tag_levels = list(c("a", "b", "", "c", "d"))) & theme(plot.tag = element_text(size = 9, face = "bold", family = FONT))
  save_fig(p, "fig4", DOUBLE, 7.4)   # 7.4 in + a ~12-line caption fits IEEE's 672 pt \textheight
}
args <- commandArgs(trailingOnly = TRUE)
BICOB <- "--bicob" %in% args; args <- setdiff(args, "--bicob")   # --bicob: conference versions to figures/bicob (see end)
if (length(args) == 0) args <- c("fig1", "fig3", "fig4", "fig5", "fig6")
# ================================================================== Figure 5: ageing read against the reference range
# The colorectal panel's geometry exactly, so the two are read in the same units: the reference band, a cohort's two
# arm medians on it, and the shift stated per row. Here the arms are age groups inside one study rather than cases and
# controls, which is what removes the study confound.
fig6_arrows <- function() {
  ag <- read_csv(file.path(D, "f6_age.csv"), show_col_types = FALSE) %>%
    mutate(layer = factor(layer, c("Family", "Genus", "Species")))
  lab <- ag %>% group_by(layer, name) %>%
    summarise(m = first(median_shift), k = dplyr::n(), bar = first(consistent), .groups = "drop") %>%
    mutate(txt = sprintf("%s%.0f in %d", ifelse(m < 0, MINUS, "+"), abs(m), k),
           col = ifelse(m < 0, LOW, HIGH))
  ord <- lab %>% arrange(m) %>% pull(name)
  ag <- mutate(ag, name = factor(name, ord)); lab <- mutate(lab, name = factor(name, ord))
  ital <- ag %>% filter(layer != "Family") %>% distinct(name) %>% pull(name) %>% as.character()
  g <- ggplot(ag, aes(y = name)) + ref_band() +
    geom_segment(aes(x = med_young, xend = med_old, yend = name,
                     colour = ifelse(median_shift < 0, LOW, HIGH)), linewidth = 0.38, alpha = 0.75,
                 arrow = arrow(length = unit(2.1, "pt"), type = "closed", angle = 22)) +
    geom_point(aes(x = med_young), shape = 23, size = 1.1, stroke = 0.3, colour = MUTED, fill = "white") +
    geom_text(data = lab, aes(x = 103, y = name, label = txt, colour = col), hjust = 0, size = pt(5.6),
              family = FONT, inherit.aes = FALSE) +
    # the three that also clear the significance arm of the atlas's bar; the rest are unanimous in direction only
    geom_point(data = filter(lab, bar), aes(x = 136, y = name), shape = 8, size = 1.0, stroke = 0.35,
               colour = INK, inherit.aes = FALSE) +
    scale_colour_identity() +
    scale_y_discrete(labels = ital_lab(ital)) +
    scale_x_continuous("median percentile of the reference population", limits = c(0, 152),
                       breaks = c(2.5, 25, 50, 75, 97.5), labels = c("2.5", "25", "50", "75", "97.5"),
                       expand = expansion(mult = c(0.018, 0))) +
    labs(y = NULL,
         title = "ageing, read in the same units as disease",
         subtitle = "one arrow per study: 18-39 to 65+") +
    theme(panel.grid.major.y = element_blank(), axis.text.y = element_text(colour = INK, size = 6.5))
  save_fig(g, "fig6_arrows", SINGLE, 3.25)
}

# ================================================================== Figure 5 (slope version): the headline ageing shifts
# Two positions on x, the 18-39 and 65+ arms of one study; one line per study joining its two medians, so a decline
# reads off the slope. Each line takes its own study's direction, which is what lets a study running against the
# majority show as the one line sloping the other way.
fig6 <- function() {
  keep <- c("Bifidobacterium", "Bifidobacterium adolescentis", "Dialister", "Clostridium", "Clostridiaceae", "Akkermansia")
  ag <- read_csv(file.path(D, "f6_age.csv"), show_col_types = FALSE) %>% filter(name %in% keep) %>%
    mutate(short = sub("^Bifidobacterium ", "B. ", name),
           # every taxon is set in italics, families included, as in Figs. 1, 3 and 4
           strip = sprintf('%s~~"%s%.0f in %d"', sprintf('italic("%s")', short),
                           ifelse(median_shift < 0, MINUS, "+"), abs(median_shift), studies))
  strips <- ag %>% distinct(name, strip) %>% mutate(name = factor(name, keep)) %>% arrange(name) %>% pull(strip)
  ag <- mutate(ag, strip = factor(strip, strips), col = ifelse(shift < 0, LOW, ifelse(shift > 0, HIGH, MUTED)))
  long <- ag %>% select(strip, study, col, `18-39` = med_young, `65+` = med_old) %>%
    pivot_longer(c(`18-39`, `65+`), names_to = "arm", values_to = "pct") %>% mutate(x = ifelse(arm == "18-39", 1, 2))
  g <- ggplot(long, aes(x, pct, group = study)) +
    annotate("rect", xmin = -Inf, xmax = Inf, ymin = 2.5, ymax = 97.5, fill = BAND) +
    annotate("rect", xmin = -Inf, xmax = Inf, ymin = 25, ymax = 75, fill = IQR) +
    annotate("segment", x = -Inf, xend = Inf, y = 50, yend = 50, colour = MED, linewidth = 0.3) +
    geom_line(aes(colour = col), linewidth = 0.5) +
    geom_point(aes(colour = col), size = 1.1) +
    facet_wrap(~strip, ncol = 2, labeller = label_parsed) +
    scale_colour_identity() +
    scale_x_continuous(NULL, breaks = 1:2, labels = c("aged 18–39", "aged 65+"), expand = expansion(add = 0.25)) +
    scale_y_continuous("median percentile of the reference population", limits = c(0, 100),
                       breaks = c(2.5, 25, 50, 75, 97.5), labels = c("2.5", "25", "50", "75", "97.5")) +
    labs(subtitle = "one line per study, joining its younger and older adults") +
    theme(panel.grid = element_blank(), panel.spacing.x = unit(10, "pt"), panel.spacing.y = unit(5, "pt"),
          strip.text = element_text(size = 6.5, face = "plain", hjust = 0))
  # (b) the two per-sample summaries, contrasted the same way: one line per study joining the medians of its two arms.
  # Violet = checkGM output (dark deviation score, light fraction outside); the AUROC is 65+ against 18-39 within study.
  # checkGM-WI is drawn as its healthy percentile, as in the final set; the log-odds rows of f6_metrics.csv are unused.
  # auroc_old there was computed with the log-odds convention (lower = case-like), so for the percentile it is 1 - that.
  MET6 <- c("checkGM-WI percentile", "fraction outside")
  sm <- read_csv(file.path(D, "f6_metrics.csv"), show_col_types = FALSE) %>%
    filter(metric %in% MET6) %>%
    mutate(x = ifelse(arm == "young", 1, 2), y = ifelse(metric == "fraction outside", 100 * median, median),
           auroc_old = ifelse(metric == "checkGM-WI percentile", 1 - auroc_old, auroc_old))
  stopifnot(nrow(sm) == 24)
  au <- sm %>% distinct(metric, study, auroc_old) %>% group_by(metric) %>%
    summarise(lo = min(auroc_old), hi = max(auroc_old), md = median(auroc_old), up = sum(auroc_old > 0.5), k = dplyr::n(), .groups = "drop")
  st <- setNames(sprintf("%s\nAUROC %.2f (%.2f\u2013%.2f)", c("checkGM-WI percentile", "checkGM-FO, species (%)")[match(au$metric, MET6)],
                         au$md, au$lo, au$hi), au$metric)
  sm <- mutate(sm, strip = factor(st[metric], st[MET6]),
               col = ifelse(metric == "checkGM-WI percentile", ACC, ACC_L))
  g2 <- ggplot(sm, aes(x, y, group = study)) +
    geom_line(aes(colour = col), linewidth = 0.5) + geom_point(aes(colour = col), size = 1.1) +
    facet_wrap(~strip, ncol = 2, scales = "free_y") + scale_colour_identity() +
    scale_x_continuous(NULL, breaks = 1:2, labels = c("aged 18–39", "aged 65+"), expand = expansion(add = 0.25)) +
    scale_y_continuous(NULL, labels = function(b) sub("^-", MINUS, format(b, trim = TRUE))) +
    labs(subtitle = "per-sample summaries: arm medians, one line per study;\nAUROC of 65+ vs 18–39 within study, median (range)") +
    theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(), panel.spacing.x = unit(10, "pt"),
          strip.text = element_text(size = 6, face = "plain", hjust = 0, lineheight = 0.95))
  p <- (g + labs(tag = "a")) / (g2 + labs(tag = "b")) + plot_layout(heights = c(3, 0.95)) &
    theme(plot.tag = element_text(size = 9, face = "bold", family = FONT))
  save_fig(p, "fig6", SINGLE, 5.25)
}

# ======================================================================================== BICOB 2027 (Springer svproc)
# Conference versions of the five journal figures, for a 122 mm single-column text block, 8 pt type with a 7 pt floor.
# `Rscript scripts/viz2/figures.R --bicob [fig1 ...]` writes figures/bicob/figN.{pdf,png}; figures/v2 is not touched and
# the journal functions above are not changed by the switch. Same data, same palette, with three print-driven changes:
#   - the call direction is carried by shape as well as colour (down-pointing triangle below, up-pointing above),
#     because the navy and the dark red convert to nearly the same grey;
#   - the middle-half screen is darkened (#C4C4C4 on #EBEBEB) and the "within" bar grey lightened (#E6E6E6), so that
#     adjacent grey screens differ by more than 15 % in greyscale;
#   - in-figure explanations that the caption carries are dropped, and dense panels show fewer rows (listed per figure).
BW <- 122 / 25.4                                                     # Springer text width (in)
F8 <- 8; F7 <- 7.5; F6 <- 7                                          # titles and axis titles, labels, floor (pt)
IQR_B <- "#C4C4C4"; WBAR_B <- "#C4C4C4"   # within-range bars mid grey, so the pale "absent, as in reference" remainder stands apart
SH_B <- c(low = 25, high = 24)
ABS_B <- "#D4A03A"; ND_B <- "#F4EEE2"                               # missing (a call); absent, as in reference (no call)
C4_B <- c(absent = ABS_B, below = LOW, within = WBAR_B, above = HIGH, undetected = ND_B)
theme_bicob <- function() theme_checkgm(F8) + theme(
  axis.text = element_text(size = F7, colour = INK2), axis.title = element_text(size = F8, colour = INK),
  legend.text = element_text(size = F7), legend.title = element_text(size = F7, colour = INK2), legend.key.size = unit(8, "pt"),
  strip.text = element_text(size = F8, face = "bold", hjust = 0, colour = INK2, margin = margin(2, 0, 2, 0)),
  plot.title = element_text(size = F8, face = "bold", hjust = 0, margin = margin(0, 0, 3, 0)),
  plot.subtitle = element_text(size = F7, hjust = 0, colour = INK2, margin = margin(0, 0, 3, 0)),
  plot.title.position = "plot", plot.tag = element_text(size = 10, face = "bold"))
TAG_B <- theme(plot.tag = element_text(size = 10, face = "bold", family = FONT))
# a tag drawn in the plot's own top-left corner rather than in a row of its own above it (nested layouts would
# otherwise give every tag a strip of white); titles beside it are indented to clear it
TAG_IN <- theme(plot.tag.location = "plot", plot.tag.position = c(0, 1),
                plot.tag = element_text(size = 10, face = "bold", family = FONT, hjust = 0, vjust = 1))
# the fill key of the five call segments, in bar order (shared by every stacked bar of a figure); each swatch has the
# bars' thin outline, so that the white "not detected" swatch still reads as one
C4_LAB <- c(absent = "missing: unexpected", below = "below range", within = "within range", above = "above range", undetected = "missing: expected")
key_fill_b <- function(fs = F7, gap = 9) {
  sw <- unit(9, "pt"); sh <- unit(5.5, "pt"); pad <- unit(2.5, "pt")
  tg <- lapply(C4_LAB, function(l) grid::textGrob(l, x = 0, hjust = 0, gp = grid::gpar(fontfamily = FONT, fontsize = fs, col = INK2)))
  w <- lapply(tg, function(g) sw + pad + grid::grobWidth(g))
  x <- unit(0.5, "npc") - 0.5 * (Reduce(`+`, w) + unit(gap * (length(tg) - 1), "pt")); kids <- list()
  for (k in seq_along(tg)) {
    kids <- c(kids, list(grid::rectGrob(x, unit(0.5, "npc"), sw, sh, just = c(0, 0.5),
                                        gp = grid::gpar(fill = C4_B[[names(C4_LAB)[k]]], col = AXIS, lwd = 0.25 * .pt))))
    tg[[k]]$x <- x + sw + pad; tg[[k]]$y <- unit(0.5, "npc")
    x <- x + w[[k]] + unit(gap, "pt")
  }
  wrap_elements(panel = grid::gTree(children = do.call(grid::gList, c(kids, unname(tg))))) + theme(plot.margin = margin(0, 0, 0, 0))
}
# taxa italic; gene and pathway names wrapped instead (plotmath cannot break a line)
lab_b <- function(ital, width = 26) function(br) {
  if (any(br %in% ital)) as.expression(lapply(br, function(n) if (n %in% ital) bquote(italic(.(n))) else bquote(.(n))))
  else stringr::str_wrap(br, width)
}

# one row per feature and one stacked bar per group, in two columns side by side: the group (left) and its controls
# (right), each a facet with its own 0-100 % axis, split into the share of samples in each call (C4_B order). The bars
# are compared by length against the axis, whose 25 % grid runs behind them, so no value is printed. The column heads
# (`heads`, the group then the controls) are drawn as bold strips over the first block only. `sh` comes from f3_rows();
# its name levels give the row order (last on top).
# `blab` names the feature layer of the block ("taxonomy (genus)", "gene families", "pathways"): it is set in a row
# of its own above the block's first bar, right-aligned with the row labels, `BX` rows tall.
f3_share_b <- function(sh, pat, blk, ital, title = NULL, xlab = NULL, xnum = TRUE, wrap = 40, heads = NULL, H = 0.31, fy = F7,
                       blab = NULL, BX = 0.95) {
  lv <- levels(droplevels(filter(sh, block == blk))$name)
  bx <- if (is.null(blab)) 0 else BX
  d <- filter(sh, block == blk) %>% mutate(c4 = factor(c4, names(C4_B)), yy = match(as.character(name), lv),
                                           col = factor(ifelse(group == pat, "pat", "ctrl"), c("ctrl", "pat"))) %>%   # comparison group left
    group_by(name, group) %>% arrange(c4, .by_group = TRUE) %>% mutate(x1 = cumsum(share), x0 = x1 - share) %>% ungroup()
  stopifnot(!anyNA(d$yy), nlevels(droplevels(d$col)) == 2,
            all(abs(d %>% group_by(name, group) %>% summarise(s = sum(share), .groups = "drop") %>% pull(s) - 1) < 1e-9))
  fr <- distinct(d, yy, col)
  hl <- if (is.null(heads)) c(pat = "", ctrl = "") else c(pat = heads[[1]], ctrl = heads[[2]])
  g <- ggplot(d) +
    annotate("segment", x = c(25, 50, 75), xend = c(25, 50, 75), y = 0.5, yend = length(lv) + 0.5, colour = "#D2D2D2", linewidth = 0.3) +
    geom_rect(aes(xmin = 100 * x0, xmax = 100 * x1, ymin = yy - H, ymax = yy + H, fill = c4), colour = NA) +
    # an outline round each bar, so the white "not detected" remainder still reads as part of it
    geom_rect(data = fr, aes(xmin = 0, xmax = 100, ymin = yy - H, ymax = yy + H), fill = NA, colour = AXIS, linewidth = 0.25) +
    facet_wrap(~col, nrow = 1, labeller = as_labeller(hl)) +
    scale_fill_manual(values = C4_B, guide = "none") +
    scale_y_continuous(breaks = seq_along(lv), labels = lab_b(ital, wrap)(lv), expand = c(0, 0)) +
    scale_x_continuous(xlab, breaks = seq(0, 100, 25), labels = if (xnum) c("0", "", "50", "", "100%") else NULL, expand = c(0, 0)) +
    coord_cartesian(xlim = c(0, 100), ylim = c(0.5, length(lv) + 0.5 + bx), expand = FALSE, clip = "off") +
    labs(y = NULL, title = title) +
    theme(panel.grid = element_blank(), axis.line = element_blank(), axis.ticks.y = element_blank(),
          axis.text.y = element_text(size = fy, colour = INK, lineheight = 0.9),
          # with column heads, the title shares their row (over the row labels) instead of taking a row of its own
          plot.title = element_text(size = F8, face = "bold", hjust = 0, margin = margin(0, 0, if (is.null(heads)) 3 else -10, 13)),
          strip.text = if (is.null(heads)) element_blank() else element_text(size = F8, face = "bold", colour = INK, hjust = 0.5, margin = margin(1, 0, 2, 0)),
          panel.spacing.x = unit(20, "pt"),
          axis.ticks.x = if (xnum) element_line(colour = AXIS, linewidth = 0.3) else element_blank(),
          axis.ticks.length.x = unit(if (xnum) 2 else 0, "pt"),
          axis.text.x = element_text(size = F7, colour = INK2), axis.title.x = element_text(size = F8),
          plot.margin = margin(2, 8, 2, 2))
  # in the patients facet only, just left of its axis, so that it ends where the row labels end
  if (!is.null(blab)) g <- g + geom_text(data = data.frame(col = factor("pat", c("pat", "ctrl"))), inherit.aes = FALSE,
                                         aes(x = -3, y = length(lv) + 0.5 + bx / 2), label = blab, hjust = 1, vjust = 0.5,
                                         size = pt(F7), fontface = "bold", family = FONT, colour = INK2)
  g
}
f3_bars_b <- function(sh, lab, blk, heads, xlab, OFF = 158, xr = 380) {
  lv <- levels(droplevels(filter(sh, block == blk))$name)
  d <- filter(sh, block == blk) %>% mutate(c4 = factor(c4, names(C4_B)), yy = match(as.character(name), lv),
                                           x_off = ifelse(group == "controls", OFF, 0)) %>%
    group_by(name, group) %>% arrange(c4, .by_group = TRUE) %>% mutate(x1 = cumsum(share), x0 = x1 - share) %>% ungroup()
  fr <- distinct(d, yy, x_off)
  lb <- filter(lab, block == blk) %>% mutate(yy = match(as.character(name), lv))
  g <- ggplot(d) +
    geom_rect(aes(xmin = x_off + 100 * x0, xmax = x_off + 100 * x1, ymin = yy - 0.32, ymax = yy + 0.32, fill = c4), colour = NA) +
    # an outline round each bar, so the white "not detected" remainder still reads as part of it
    geom_rect(data = fr, aes(xmin = x_off, xmax = x_off + 100, ymin = yy - 0.32, ymax = yy + 0.32), fill = NA, colour = AXIS, linewidth = 0.25) +
    geom_text(data = lb, aes(x = OFF + 108, y = yy, label = lab, colour = col), hjust = 0, size = pt(F7), family = FONT) +
    scale_fill_manual(values = C4_B, guide = "none") + scale_colour_identity() +
    scale_y_continuous(expand = c(0, 0), breaks = NULL) +
    # only the ends of each bar are numbered: a bar is a third of an inch wide and "50" ran into "100"
    scale_x_continuous(xlab, breaks = c(0, 100, OFF, OFF + 100), labels = c("0", "100", "0", "100"), expand = c(0, 0)) +
    coord_cartesian(xlim = c(-2, OFF + xr), ylim = c(0.5, length(lv) + 0.5), expand = FALSE, clip = "off") + labs(y = NULL) +
    theme(panel.grid = element_blank(), axis.line = element_blank(),
          # the column heads are drawn into the title row of the strip beside them, so no top margin is added for them
          plot.margin = margin(if (!is.null(heads)) 5 else 2, 2, 2, 6),
          axis.text.x = if (is.null(heads)) element_text(size = F7, colour = INK2) else element_blank(),
          axis.ticks.x = if (is.null(heads)) element_line(colour = AXIS, linewidth = 0.3) else element_blank(),
          axis.title.x = element_text(size = F8, hjust = 0, lineheight = 0.95))
  if (!is.null(heads)) g <- g + annotate("text", x = c(50, OFF + 50), y = length(lv) + 0.55, label = heads, vjust = 0,
                                         size = pt(F7), fontface = "bold", family = FONT, colour = INK, lineheight = 0.9)
  g
}
# ---- BICOB Fig. 1: overview, one feature, one report
fig1_bicob <- function() {
  W <- BW; H <- 1.04
  reads <- data.frame(x = 0.30 + c(0, .03, .01, .04, .005, .03, .015), y = seq(0.40, 0.70, length.out = 7), len = c(.17, .14, .18, .12, .16, .15, .17))
  a <- canvas(W, H) +
    geom_polygon(data = rr(0.06, 0.22, 0.38, 0.68, r = 0.06), aes(x, y), fill = "#CDB49A", colour = INK2, linewidth = 0.35) +
    annotate("rect", xmin = 0.04, xmax = 0.24, ymin = 0.66, ymax = 0.73, fill = INK2) +
    geom_segment(data = reads, aes(x = x, xend = x + len, y = y, yend = y), colour = c(MUTED, GREY_L)[rep(1:2, 4)][1:7], linewidth = 0.8, lineend = "round") +
    annotate("text", 0.29, 0.20, label = "gut\nmetagenome\n(raw reads)", size = pt(F6), family = FONT, colour = INK, lineheight = 0.9) +
    seg(0.55, 0.52, 0.63, 0.52) + seg(0.63, 0.27, 0.63, 0.77) + arr(0.63, 0.77, 0.71, 0.77) + arr(0.63, 0.27, 0.71, 0.27) +
    box(0.72, 1.92, 0.54, 1.00, "assembly pipeline", "MGnify v5: assemble,\ncall genes, annotate", PA_BG, PA, ts = F7, ss = F6) +
    box(0.72, 1.92, 0.04, 0.50, "read pipeline", "cMD3: MetaPhlAn 3\nand HUMAnN 3", PB_BG, PB, ts = F7, ss = F6) +
    arr(1.94, 0.77, 2.04, 0.77) + arr(1.94, 0.27, 2.04, 0.27) +
    box(2.05, 3.30, 0.54, 1.00, "reference baseline", "1,941 adults, 26 studies;\nsummary statistics only", NEUT_BG, PA, ts = F7, ss = F6) +
    box(2.05, 3.30, 0.04, 0.50, "reference baseline", "6,494 adults, 19 studies;\nsummary statistics only", NEUT_BG, PB, ts = F7, ss = F6) +
    seg(3.32, 0.77, 3.39, 0.77) + seg(3.32, 0.27, 3.39, 0.27) + seg(3.39, 0.27, 3.39, 0.77) + arr(3.39, 0.52, 3.47, 0.52) +
    box(3.48, 4.79, 0.54, 1.00, "a report per feature", "percentile and a call: within,\nbelow or above the range (c)", NEUT_BG, INK2, ts = F7, ss = F6) +
    box(3.48, 4.79, 0.04, 0.50, "checkGM-WI", "wellness index per sample,\nweighted over its percentiles", NEUT_BG, ACC, ts = F7, ss = F6)

  m <- jnum(file.path(D, "f1_density_meta.json")); dz <- read_csv(file.path(D, "f1_density.csv"))
  dd <- density(dz$x, adjust = 1.1, n = 1024); dd <- data.frame(x = dd$x, y = dd$y / max(dd$y)); dd <- dd[dd$x > -10.5 & dd$x < 5.5, ]
  inb <- dd[dd$x >= m[["2_5"]] & dd$x <= m[["97_5"]], ]
  b <- ggplot(dd, aes(x, y)) + geom_area(data = inb, fill = BAND) + geom_line(colour = INK2, linewidth = 0.4) +
    annotate("segment", x = c(m[["2_5"]], m[["97_5"]]), xend = c(m[["2_5"]], m[["97_5"]]), y = 0, yend = 1.04, colour = MUTED, linewidth = 0.3, linetype = "22") +
    annotate("text", x = c(m[["2_5"]], m[["97_5"]]), y = 1.07, label = c("2.5th", "97.5th"), size = pt(F6), family = FONT, colour = INK2, vjust = 0) +
    annotate("segment", x = m$sample, xend = m$sample, y = 0, yend = 1.33, colour = LOW, linewidth = 0.6) +
    annotate("point", x = m$sample, y = 0.035, colour = "white", fill = LOW, shape = 25, size = 2.2, stroke = 0.3) +
    annotate("text", x = m$sample + 0.3, y = 1.62, label = paste0("this sample: ", fold_lab(m$sample), "\n(", sub("percentile", "pct.", pct_lab(m$pct)), ")"),
             hjust = 0, vjust = 1, size = pt(F6), family = FONT, colour = LOW, lineheight = 0.95) +
    scale_x_continuous(breaks = c(-8, -4, 0, 4), labels = c("1/256", "", "typical", "16×"), limits = c(-10.5, 5.5), expand = c(0, 0)) +
    scale_y_continuous(limits = c(0, 1.64), expand = c(0, 0)) +
    labs(x = "relative to the reference\nmedian (centred log-ratio)", y = NULL, title = expression(bolditalic("Blautia"))) +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), axis.line.y = element_blank(), panel.grid = element_blank(),
          panel.grid.major.y = element_blank(), plot.margin = margin(2, 8, 2, 2))

  # the axis reaches every drawn range (Enterobacteriaceae's 97.5th percentile lies at 2^11.7): a range cut at the panel
  # edge put that within-range case at the apparent end of its range
  XL <- c(-14.5, 13.2); cl <- function(v) pmin(pmax(v, XL[1]), XL[2])
  stopifnot(all(with(read_csv(file.path(D, "f1_report.csv"), show_col_types = FALSE), c(lo99, hi99, x)) >= XL[1] - 0.01 &
                with(read_csv(file.path(D, "f1_report.csv"), show_col_types = FALSE), c(lo99, hi99, x)) <= XL[2], na.rm = TRUE))
  r <- read_csv(file.path(D, "f1_report.csv")) %>% mutate(call = ifelse(is.na(x), "absent", call))
  r$label <- sub("^lysine racemase.*", "lysine racemase", r$label); r$label <- sub("^ECF sigma.*", "ECF sigma factor", r$label)
  pshort <- function(p) ifelse(p <= 1, "<1st", ifelse(p >= 99, ">99th", ordinal(round(p))))
  # only the percentile is printed: the fold change is read on the axis
  r <- r %>% mutate(fa = ifelse(call975 == "absent_ref", 0.35, 1),     # missing at >= 97.5 %; else absent, range faded
                    txt = ifelse(call == "absent", ifelse(call975 == "missing", "missing", "absent"), pshort(pct)),
                    layer = factor(ifelse(layer == "Genera", "taxonomy (genus)", "gene families (KOs)"), c("taxonomy (genus)", "gene families (KOs)")),
                    across(c(lo99, lo, q1, q3, hi, hi99), cl))
  fam <- r$layer == "taxonomy (genus)" & r$call != "absent"; gen <- grepl("^gene", r$layer)
  ordr <- c(r$label[fam][order(r$x[fam])], r$label[r$call == "absent"], r$label[gen][order(r$x[gen])])
  r$label <- factor(r$label, rev(ordr))
  c_ <- ggplot(r, aes(y = label)) +
    geom_segment(aes(x = lo99, xend = hi99, yend = label, alpha = fa), colour = AXIS, linewidth = 0.3) +
    geom_tile(aes(x = (lo + hi) / 2, width = hi - lo, alpha = fa), height = 0.62, fill = BAND) +
    geom_tile(aes(x = (q1 + q3) / 2, width = q3 - q1, alpha = fa), height = 0.62, fill = IQR_B) +
    geom_tile(aes(x = 0, alpha = fa), width = 0.16, height = 0.78, fill = MED) + scale_alpha_identity() +
    geom_point(data = filter(r, call == "within"), aes(x = x), shape = 21, fill = WITHIN, colour = "white", size = 2.0, stroke = 0.3) +
    geom_point(data = filter(r, call %in% c("low", "high")), aes(x = x, fill = call, shape = call), colour = "white", size = 2.1, stroke = 0.3) +
    geom_point(data = filter(r, call975 == "missing"), aes(x = XL[1] + 1.0), shape = 21, colour = ABS_B, fill = "white", size = 1.8, stroke = 0.8) +
    geom_point(data = filter(r, call975 == "absent_ref"), aes(x = XL[1] + 1.0), shape = 22, colour = AXIS, fill = ND_B, size = 1.6, stroke = 0.5) +
    geom_text(aes(x = XL[2] + 0.9, label = txt), hjust = 0, size = pt(F6), family = FONT, colour = INK2) +
    geom_text(data = data.frame(layer = factor("taxonomy (genus)", levels(r$layer))), inherit.aes = FALSE,
              aes(x = XL[2] + 0.9, y = Inf), label = "percentile", hjust = 0, vjust = -0.6, size = pt(F6), fontface = "bold",
              family = FONT, colour = INK2) +
    facet_wrap(~layer, ncol = 1, scales = "free_y", space = "free_y") +
    scale_fill_manual(values = c(low = LOW, high = HIGH), guide = "none") + scale_shape_manual(values = SH_B, guide = "none") +
    scale_y_discrete(labels = ital_lab(as.character(r$label[r$layer == "taxonomy (genus)"]))) +
    scale_x_continuous(breaks = c(-12, -6, 0, 6, 12), labels = c("1/4096", "", "typical", "", "4096×"), expand = c(0, 0)) +
    coord_cartesian(xlim = XL, clip = "off", expand = FALSE) +
    labs(x = "relative to the reference median\n(taxonomy in centred log-ratio)", y = NULL,
         title = expression(bold("report for one ") * bolditalic("C. difficile") * bold(" case (excerpt)"))) +
    theme(panel.grid.major.y = element_blank(), axis.text.y = element_text(colour = INK, size = F7),
          strip.text = element_text(size = F6, face = "bold", colour = INK2, hjust = 0, margin = margin(1, 0, 1, 0)),
          panel.spacing.y = unit(3, "pt"), plot.margin = margin(2, 62, 2, 6))
  p <- wrap_elements(full = a) / ((b | c_) + plot_layout(widths = c(1, 0.92))) + plot_layout(heights = pin_row(H)) +
    plot_annotation(tag_levels = "a") & TAG_B
  save_fig(p, "fig1", BW, 3.55)
}

# ---- BICOB Fig. 2: benchmark. The three panels are stacked, each with its own method axis sorted by its own mean AUROC
# (highest on top), on one shared AUROC axis; GMWI2 and GMHI need MetaPhlAn species and are left out of the assembly panel
fig3_bicob <- function() {
  au <- read_csv(file.path(D, "f3_auroc.csv"))
  M <- c("checkGM deviation score" = "checkGM-WI", "fraction outside" = "checkGM-FO",
         "raw abundances, same model" = "same model, raw abundances",
         "GMWI2 (published)" = "GMWI2", "GMHI (published)" = "GMHI", "Alpha diversity" = "Shannon diversity")
  stopifnot(all(au$method %in% names(M))); au$method <- M[au$method]
  lv <- c("Read pipeline (14 studies)" = "read pipeline, 14 studies",
          "Read pipeline, 4 studies GMWI2 never saw" = "read pipeline, the 4 studies GMWI2 never saw",
          "Assembly pipeline (11 studies)" = "assembly pipeline, 11 studies")
  stopifnot(all(au$pipeline %in% names(lv))); au$pipeline <- factor(lv[au$pipeline], lv)
  GRP <- c("checkGM-WI" = "score", "checkGM-FO" = "frac", "same model, raw abundances" = "control",
           "GMWI2" = "published", "GMHI" = "published", "Shannon diversity" = "control")
  s <- au %>% group_by(pipeline, method) %>% summarise(m = mean(auroc), .groups = "drop") %>% mutate(grp = GRP[method])
  stopifnot(nrow(filter(s, pipeline == lv[3], grp == "published")) == 0)
  # comparator greys moved off the two violets' grey levels (32 % and 66 %): 50 % and 85 %, so the four fills stay
  # apart by at least 15 % when the page is printed in greyscale
  FILL <- c(score = ACC, frac = ACC_L, published = "#7F7F7F", control = "#D9D9D9")
  one <- function(k, last) {
    sk <- filter(s, pipeline == lv[k]); ak <- filter(au, pipeline == lv[k])
    o <- sk %>% arrange(m) %>% pull(method); sk$method <- factor(sk$method, o); ak$method <- factor(ak$method, o)
    ggplot(sk, aes(y = method)) +
      geom_vline(xintercept = 0.5, colour = MUTED, linewidth = 0.4) +
      geom_tile(aes(x = (0.5 + m) / 2, width = abs(m - 0.5), fill = grp), height = 0.7) +
      geom_point(data = ak, aes(x = auroc), position = position_jitter(height = 0.17, width = 0, seed = 2),
                 shape = 21, size = 1.1, fill = INK, colour = "white", stroke = 0.3, alpha = 0.85) +
      # one key, taken from the first panel (the only one with all four fills) and collected under the figure
      scale_fill_manual(values = FILL, limits = names(FILL), drop = FALSE, name = NULL,
                        guide = if (k == 1) guide_legend(nrow = 1, keywidth = unit(8, "pt"), keyheight = unit(8, "pt")) else "none",
                        labels = c(score = "checkGM, supervised", frac = "checkGM, no labels",
                                   published = "published index", control = "comparison")) +
      scale_x_continuous(breaks = seq(0.2, 1, 0.1), labels = if (last) sprintf("%.1f", seq(0.2, 1, 0.1)) else NULL,
                         minor_breaks = NULL, expand = c(0, 0)) +
      scale_y_discrete(expand = expansion(add = 0.55)) +
      coord_cartesian(xlim = c(0.15, 1.0), clip = "off") +
      labs(x = if (last) "AUROC in studies left out of training (bar, mean; dot, one study)" else NULL, y = NULL, title = lv[k]) +
      theme(panel.grid.major.y = element_blank(), panel.grid.major.x = element_line(colour = "#E2E2E2", linewidth = 0.3),
            axis.text.y = element_text(size = F7, colour = INK), axis.line.x = if (last) element_line(colour = AXIS, linewidth = 0.3) else element_blank(),
            axis.ticks.x = if (last) element_line(colour = AXIS, linewidth = 0.3) else element_blank(),
            plot.title = element_text(size = F8, face = "bold", colour = INK, margin = margin(0, 0, 1, 0)),
            plot.title.position = "panel", plot.margin = margin(1, 6, 3, 2))
  }
  n <- s %>% count(pipeline) %>% pull(n)
  p <- one(1, FALSE) / one(2, FALSE) / one(3, TRUE) + plot_layout(heights = n, guides = "collect") &
    theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(2, "pt"),
          # flush right under the panels: centred, the key is wider than the panel column and ran off the page
          legend.justification = "right", legend.text = element_text(size = F7, margin = margin(l = 2, r = 5)))
  save_fig(p, "fig3", BW, 3.1)
}

# BICOB per-feature rows, chosen by the one stated rule of scripts/viz2/prep_select.py (top k per layer by
# |mean within-study AUROC - 0.5| of the out-of-sample percentile, undetected = 0th percentile) rather than by hand. The
# samples are that script's (sel_meta.csv); group B (cases, Hadza) is drawn as `pat`, group A as "controls". Shares per
# call are f3_rows()'s (denominator every sample of the group, a "not detected" remainder). Rows follow the file's
# `order` (1 = top): the rows lower in group B first, then the higher ones, strongest first within each.
sel_rows <- function(panel, pat, SHORT = c(), pre = "sel") {   # pre: "selB"/"selD" for the Fig. 3 preview variants
  ft <- read_csv(file.path(D, sprintf("%s_features.csv", pre)), show_col_types = FALSE) %>% filter(.data$panel == !!panel)
  me <- read_csv(file.path(D, "sel_meta.csv"), show_col_types = FALSE) %>% filter(.data$panel == !!panel)
  nm <- function(x) { x <- sub(" \\[EC:[^]]*\\]$", "", x); ifelse(x %in% names(SHORT), SHORT[x], x) }
  ft <- mutate(ft, name = nm(name))
  stopifnot(!anyDuplicated(ft$name))
  lv <- ft %>% arrange(block, desc(order)) %>% pull(name)
  d <- read_csv(file.path(D, sprintf("%s_%s_samples.csv", pre, panel)), show_col_types = FALSE) %>%
    select(-group) %>% left_join(select(me, sample, grp), by = "sample") %>%
    mutate(group = ifelse(grp == "B", pat, "controls"), name = factor(nm(name), lv))
  stopifnot(!anyNA(d$grp), !anyNA(d$name))
  n_p <- sum(me$grp == "B"); n_c <- sum(me$grp == "A")
  sh <- f3_rows(d, n_p, n_c, pat) %>% mutate(name = factor(as.character(name), lv))
  list(d = d, sh = sh, ft = ft, n_p = n_p, n_c = n_c, ital = ft$name[grepl("^taxonomy", ft$layer)])
}

# BICOB gene-family categories (prep_select.py, sel_categories.csv / sel_category_members.csv): the eligible KOs of a
# comparison grouped by KEGG BRITE level-2 category, one row per category, a box of its members' mean AUROCs on a 0-1
# axis with the 0.5 line dashed; the top k categories by |median - 0.5|, strongest at the top. The box and a triangle
# at its median carry the median's direction (navy and down below 0.5, dark red and up above), as the calls do.
# above = TRUE sets each category's name over its box instead of in a label column, so that a half-width panel keeps
# a long axis; the light 25 % rules then run only through the box band, not through the names.
# tax = TRUE draws the genera of the comparison by NCBI phylum instead (sel_tax_groups.csv / sel_tax_group_members.csv,
# the same competitive test), phylum names in italics; a comparison with fewer than k phyla leaves the bottom rows empty.
# dir = c(lower, higher) sets the two directions in 7 pt at the ends of the tick-label line (full-width panels only).
# Fig. 3 preview variants (FIG3_VARIANT, prep_select_variants.py): mode "B" (pre "selB") draws, under each category's
# cases-vs-reference box, a lighter box of its controls vs the same reference; "C" the cases box only; "D" (pre "selD")
# the members' share of cases outside the range on a 0-100 % axis. mode "A" is the live figure, unchanged.
cat_panel_b <- function(panel, k, xlab = NULL, title = "gene families by KEGG category", xnum = TRUE, above = FALSE,
                        BH = if (above) 0.2 else 0.62, tax = FALSE, dir = NULL, YB_A = -0.36, LO = 0.30, pre = "sel", mode = "A") {
  fs <- sprintf(if (tax) c("%s_tax_groups.csv", "%s_tax_group_members.csv") else c("%s_categories.csv", "%s_category_members.csv"), pre)
  ct <- read_csv(file.path(D, fs[1]), show_col_types = FALSE) %>% filter(comparison == panel, rank <= k)
  mm <- read_csv(file.path(D, fs[2]), show_col_types = FALSE) %>% filter(comparison == panel)
  if (mode != "A") { ct <- rename(ct, median_auroc = median_value); mm <- rename(mm, mean_auroc = value)
                     if ("ctrl_value" %in% names(mm)) mm <- rename(mm, ctrl_auroc = ctrl_value) }
  if (mode == "B") { YO <- 0.055; BH <- 0.12 } else YO <- 0                # cases box raised, controls box beneath
  if (tax) { ct <- rename(ct, category = phylum); mm <- rename(mm, category = phylum) }
  stopifnot(nrow(ct) == k || (tax && nrow(ct) >= 1 && nrow(ct) < k))
  YB <- if (above) YB_A else 0                                        # box centre relative to its row
  # KEGG names shortened where they would widen the label column (the caption gives the full name)
  SC <- c("Biosynthesis of other secondary metabolites" = "Other secondary metabolites",
          "Metabolism of terpenoids and polyketides" = "Terpenoids and polyketides",
          "Glycan biosynthesis and metabolism" = "Glycan metabolism",
          # names met only in the preview variants (FIG3_VARIANT)
          "Metabolism of other amino acids" = "Other amino acids", "Cellular community - prokaryotes" = "Cellular community",
          "Xenobiotics biodegradation and metabolism" = "Xenobiotics degradation",
          "Folding, sorting and degradation" = "Folding and sorting", "Carbohydrate metabolism" = "Carbohydrate metabolism",
          "Metabolism of cofactors and vitamins" = "Cofactors and vitamins")
  # the variants' three narrow columns need two names shorter still
  if (mode != "A") SC[c("Biosynthesis of other secondary metabolites", "Metabolism of terpenoids and polyketides")] <-
    c("Secondary metabolites", "Terpenoids, polyketides")
  ct <- mutate(ct, lab = if (tax) sprintf('italic("%s")*" (n = %d)"', category, n)
                         else sprintf("%s (n = %d)", ifelse(category %in% names(SC), SC[category], category), n),
               yy = k + 1 - rank, yb = yy + YB + YO)
  # judged against the comparison's other gene families (dashed line = median of all eligible KOs, prep_select.py):
  # coloured by direction where the competitive test holds (BH q < 0.05), grey otherwise; the triangle gives direction
  ref <- unique(ct$overall_median); stopifnot(length(ref) == 1)
  ct <- mutate(ct, col = ifelse(q < 0.05, direction, "ns"))
  d <- inner_join(mm, select(ct, category, lab, yy, yb, direction, col), by = "category")
  stopifnot(all(count(d, category)$n == ct$n[match(count(d, category)$category, ct$category)]))
  DC <- c(lower = LOW, higher = HIGH, ns = "#9A9A9A")
  gx <- if (mode == "A") c(0, 0.25, 0.75, 1) else c(0, 0.25, 0.5, 0.75, 1)   # variants: 0.5 (or 50 %) ruled too
  gr <- if (above) expand.grid(x = gx, yy = ct$yy) %>% mutate(y0 = yy + YB - 0.13, y1 = yy + YB + 0.12)
        else data.frame(x = gx, y0 = 0.5, y1 = k + 0.5)
  # the median of all eligible gene families, drawn over the boxes so that each box is read against it
  rl <- if (above) data.frame(y0 = ct$yb - 0.2, y1 = ct$yb + min(0.2, LO - 0.08)) else data.frame(y0 = 0.5, y1 = k + 0.5)
  g <- ggplot(d, aes(x = mean_auroc, y = yb, group = yy)) +
    geom_segment(data = gr, aes(x = x, xend = x, y = y0, yend = y1), inherit.aes = FALSE, colour = "#D2D2D2", linewidth = 0.3)
  if (mode == "B") {
    # controls vs the reference, a lighter box of the same hue just beneath the cases box (median line only, no marker)
    DCL <- c(lower = "#8E9CC0", higher = "#BC8A86", ns = "#BDBDBD")
    for (cc in unique(d$col)) g <- g + geom_boxplot(data = filter(d, col == cc), aes(x = ctrl_auroc, y = yb - 2 * YO - 0.03, group = yy),
                                                   orientation = "y", width = 0.085, linewidth = 0.25, fill = DCL[[cc]], colour = DCL[[cc]],
                                                   alpha = 0.3, outlier.size = 0.35, outlier.stroke = 0, staplewidth = 0, median.linewidth = 0.4)
  }
  g <- g +
    geom_boxplot(aes(fill = col, colour = col), orientation = "y", width = BH, linewidth = 0.3, alpha = 0.35,
                 outlier.size = 0.5, outlier.stroke = 0, outlier.alpha = 1, staplewidth = 0, median.linewidth = 0.5) +
    geom_segment(data = rl, aes(x = ref, xend = ref, y = y0, yend = y1), inherit.aes = FALSE,
                 colour = INK, linewidth = 0.35, linetype = "22") +
    geom_point(data = ct, aes(x = median_auroc, y = yb, shape = direction, fill = col), inherit.aes = FALSE,
               colour = "white", size = 1.5, stroke = 0.3) +
    scale_fill_manual(values = DC, guide = "none") + scale_colour_manual(values = DC, guide = "none") +
    scale_shape_manual(values = c(lower = SH_B[["low"]], higher = SH_B[["high"]]), guide = "none") +
    scale_y_continuous(breaks = if (above) NULL else ct$yy,
                       labels = if (above) NULL else if (tax) parse(text = ct$lab) else ct$lab, expand = c(0, 0)) +
    scale_x_continuous(xlab, breaks = seq(0, 1, 0.25), labels = if (!xnum) NULL else if (mode == "D") c("0", "", "50", "", "100") else c("0", "", "0.5", "", "1"),
                       expand = c(0, 0)) +
    coord_cartesian(xlim = c(0, 1), ylim = c(0.5, k + 0.5), clip = "off") + labs(y = NULL, title = title) +
    theme(panel.grid = element_blank(), panel.grid.major = element_blank(), axis.line = element_blank(), axis.ticks.y = element_blank(),
          axis.text.y = element_text(size = F6, colour = INK), axis.text.x = element_text(size = F7, colour = INK2),
          axis.ticks.x = element_line(colour = AXIS, linewidth = 0.3), axis.ticks.length.x = unit(2, "pt"),
          axis.title.x = element_text(size = F8),
          plot.title = element_text(size = F8, face = "bold", colour = INK, hjust = 0, margin = margin(0, 0, 2, 0)),
          plot.title.position = "plot", plot.margin = margin(2, 8, 2, 2))
  if (above) g <- g + geom_text(data = ct, aes(x = 0, y = yb + LO, label = lab), inherit.aes = FALSE, hjust = 0, vjust = 0,
                                size = pt(F6), family = FONT, colour = INK, parse = tax)
  if (!is.null(dir)) {
    # on the tick-label line, inside the 0-0.5 and 0.5-1 spans, clear of the 0, 0.5 and 1 labels
    tl <- function(l, x, hj) annotation_custom(grid::textGrob(l, x = unit(x, "npc"), y = unit(-5.5, "pt"), hjust = hj, vjust = 1,
                                                              gp = grid::gpar(fontfamily = FONT, fontsize = F6, col = INK2)),
                                               xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = -Inf)
    g <- g + tl(paste("\u2190", dir[1]), 0.04, 0) + tl(paste(dir[2], "\u2192"), 0.96, 1)
  }
  g
}

# ---- BICOB Fig. 3: three diseases, ordered from the grossest disruption to the subtlest: C. difficile infection (one
# cohort, assembly pipeline), inflammatory bowel disease (one cohort, HMP_2019, read pipeline) and colorectal cancer
# (nine cohorts, read pipeline). The per-feature rows (c-e) are the rule's top k families (KF below, a prefix of the k
# that prep_select.py ranked, so the rows are the same rule's, only fewer); beneath, the top KT phyla and KC gene-family categories
# of each disease (f, cat_panel_b).
fig4_bicob <- function() {
  # FIG3_VARIANT = B, C or D renders a preview variant (prep_select_variants.py, selB_* / selD_*); unset or A, the live figure
  V <- Sys.getenv("FIG3_VARIANT", "A"); if (V == "") V <- "A"; stopifnot(V %in% c("A", "B", "C", "D"))
  PRE <- c(A = "sel", B = "selB", C = "selB", D = "selD")[[V]]
  KF <- c(cdi = 5, ibd = 4, crc = 4)                                  # families drawn per disease
  KC <- 4; KT <- 3                                                    # gene-family categories, phyla per disease
  RW <- 0.16                                                          # height of one row of (f) (in)
  # heights (in): (a, b); the bars (c-e), 1.15 in of heads and axis plus 0.087 in per row; (f), 0.765 in of titles and
  # axis plus RW per row
  HAB <- 1.6; HBAR <- 1.15 + 0.087 * sum(KF); HCAT <- 0.765 + RW * (KT + KC)
  # one-line names for the function rows, so that a row is one line high at 122 mm (the caption gives the full names)
  SHORT <- c("thiamin formation from pyrithiamine and oxythiamine (yeast)" = "thiamin formation (yeast)",
             "L-isoleucine biosynthesis I (from threonine)" = "L-isoleucine biosynthesis I",
             "superpathay of heme biosynthesis from glutamate" = "heme biosynthesis from glutamate",
             "3-oxo-5-alpha-steroid 4-dehydrogenase 1" = "3-oxo-5α-steroid 4-dehydrogenase",
             "4,4'-dithiodibutanoate disulfide reductase" = "dithiodibutanoate reductase",
             "UDP-N-acetylmuramate L-alanyl-gamma-D-glutamyl-meso-diaminopimelate ligase" = "UDP-MurNAc-tripeptide ligase (Mpl)")
  # the rule's top k families: sel_features.csv holds the top 6-8 by rank; the drawn rows are those of rank <= k, in the
  # file's row order (lower in cases first, strongest first within each direction)
  topk <- function(S, k) {
    keep <- S$ft %>% filter(block == "bacterial genera", rank <= k) %>% pull(name)
    stopifnot(length(keep) == k)
    S$sh <- S$sh %>% filter(block == "bacterial genera", name %in% keep) %>%
      mutate(name = factor(as.character(name), intersect(levels(name), keep)))
    S$ital <- keep; S
  }
  A <- sel_rows("cdi", "patients", SHORT, PRE); I <- sel_rows("ibd", "patients", SHORT, PRE); B <- sel_rows("crc", "patients", SHORT, PRE)
  NF <- if (V == "A") 12 else 8                                       # the variant files hold the top 8 families only
  stopifnot(A$n_p == 56, A$n_c == 14, I$n_p == 62, I$n_c == 20, nrow(A$ft) == NF, nrow(I$ft) == NF, nrow(B$ft) == NF)
  A <- topk(A, KF[["cdi"]]); I <- topk(I, KF[["ibd"]]); B <- topk(B, KF[["crc"]])
  # row labels at the 7 pt floor
  BXc <- 1.3
  f3_share_b <- function(...) get("f3_share_b", envir = globalenv())(..., fy = F6, BX = BXc)
  hd <- function(S) sprintf(c("cases (%d)", "controls (%d)"), c(S$n_p, S$n_c))
  c1 <- f3_share_b(A$sh, "patients", "bacterial genera", A$ital,
                   bquote(bold(bolditalic("C. difficile")*" infection")), xnum = FALSE, heads = hd(A)) + labs(tag = "c") + TAG_IN
  d1 <- f3_share_b(I$sh, "patients", "bacterial genera", I$ital, "IBD", xnum = FALSE, heads = hd(I)) + labs(tag = "d") + TAG_IN
  e1 <- f3_share_b(B$sh, "patients", "bacterial genera", B$ital, "colorectal cancer",
                   "% of samples in each call", heads = hd(B)) + labs(tag = "e") + TAG_IN
  # (f) each disease in a narrow column, names over the boxes, in two blocks on one AUROC axis: the genera by phylum
  # (top KT phyla) over the gene families by KEGG category (top KC), each block against its own overall median. The
  # block is named once, over the first column (the other columns carry an empty line in its place, so rows align).
  BT <- theme(plot.subtitle = element_text(size = F6, face = "bold", colour = INK2, margin = margin(1, 0, 2.5, 0)))
  NOX <- theme(axis.ticks.x = element_blank(), axis.ticks.length.x = unit(0, "pt"))
  ft <- function(dz, ttl, first) cat_panel_b(dz, KT, NULL, ttl, xnum = FALSE, above = TRUE, tax = TRUE, YB_A = -0.36, LO = 0.21,
                                             pre = PRE, mode = V) + NOX + BT +
    labs(subtitle = if (first) "taxonomy (genera by phylum)" else " ") +
    theme(plot.margin = margin(2, 6, 0, if (first) 2 else 8))
  fc <- function(dz, first) cat_panel_b(dz, KC, NULL, NULL, above = TRUE, YB_A = -0.36, LO = 0.25, pre = PRE, mode = V) + BT +
    labs(subtitle = if (first) "gene families (KOs by KEGG category)" else " ") +
    theme(plot.margin = margin(1, 6, 1, if (first) 2 else 8))
  f1 <- ft("cdi", bquote(bolditalic("C. difficile")*bold(" infection")), TRUE) + labs(tag = "f") + TAG_IN +
    theme(plot.title = element_text(margin = margin(0, 0, 2, 13)))
  f2 <- ft("ibd", "IBD", FALSE); f3 <- ft("crc", "colorectal cancer", FALSE)
  g1 <- fc("cdi", TRUE); g2 <- fc("ibd", FALSE); g3 <- fc("crc", FALSE)
  # one axis title for the three columns, the two directions at its ends (left: AUROC < 0.5 in every column)
  tg <- function(l, x, hj, fs, col) grid::textGrob(l, x = x, y = unit(0.5, "npc"), hjust = hj,
                                                   gp = grid::gpar(fontfamily = FONT, fontsize = fs, col = col))
  XT <- switch(V, A = c("\u2190 lower in cases", "AUROC of each genus or gene family (cases vs controls)", "higher in cases \u2192"),
               B = , C = c("\u2190 lower in cases than reference", "AUROC vs reference adults", "higher in cases than reference \u2192"),
               D = c("\u2190 fewer cases outside", "% of cases outside the range", "more cases outside \u2192"))
  xt <- wrap_elements(full = grid::gTree(children = grid::gList(
    tg(XT[1], unit(2, "pt"), 0, F6, INK2),
    tg(XT[2], unit(0.5, "npc"), 0.5, F7, INK),
    tg(XT[3], unit(1, "npc") - unit(6, "pt"), 1, F6, INK2)))) + theme(plot.margin = margin(0, 0, 0, 0))
  key1 <- key_fill_b()
  # (a) every assessed feature and (b) the two per-sample summaries, on one set of rows
  b_cd <- read_csv(file.path(D, "f3_breakdown_cdi.csv"), show_col_types = FALSE) %>%
    mutate(dis = "C. difficile", group = recode(group, "C. difficile patients" = "patients"))
  # colorectal: the taxonomy rows of prep.py's breakdown, and gene families (HUMAnN KOs, prep_select.py) in place of its
  # pathways, so that the functional layer is gene families in every disease, as in (c-e)
  b_cr <- bind_rows(read_csv(file.path(D, "f3_breakdown_crc.csv"), show_col_types = FALSE) %>% filter(block == "bacterial genera"),
                    read_csv(file.path(D, "sel_breakdown_crc_ko.csv"), show_col_types = FALSE)) %>%
    mutate(dis = "colorectal", group = recode(group, "CRC patients" = "patients"))
  # IBD: families and HUMAnN KOs, computed the same way (prep_select.py)
  b_ib <- read_csv(file.path(D, "sel_breakdown_ibd.csv"), show_col_types = FALSE) %>%
    mutate(dis = "IBD", group = recode(group, "IBD patients" = "patients"))
  DZ <- c("C. difficile", "IBD", "colorectal")
  # patients and controls only: the reference adults' expectation is the dashed 5 % line of (b)
  GL <- c("controls", "patients")
  GLAB <- c("controls", "cases")   # displayed as cases/controls, the paper's terms
  bk <- bind_rows(b_cd, b_ib, b_cr) %>% filter(group %in% GL) %>%
    mutate(dis = factor(dis, DZ), call = factor(call, names(C4_B)), grp = factor(group, GL),
           lay = ifelse(block == "bacterial genera", "tax", "fun")) %>%
    group_by(dis, lay, grp) %>% arrange(call, .by_group = TRUE) %>% mutate(x1 = cumsum(share), x0 = x1 - share) %>% ungroup()
  stopifnot(nrow(bk) == 3 * 2 * 2 * 4)
  # the functional layer is gene families in all three: eggNOG KOs for C. difficile (assembly pipeline), HUMAnN KOs for
  # IBD and colorectal cancer (read pipeline); each disease is its own plot, with its own column heads
  LAY <- c(tax = "taxonomy (genus)", fun = "gene families")
  stopifnot(all(filter(bk, lay == "fun")$block == "gene families"))
  # no values printed in the bars: they are read on the axis, whose 25 % grid runs behind the bars
  # one plain plot per disease and layer rather than facets: patchwork counts a facet's axes and strips as part of its
  # panel, which would set the boxes of (b) against the bars' axis numbers instead of against the bars. The layer is
  # the plot's title (first row only), and the disease the y-axis title of the left column, reading upwards beside its rows.
  # abbreviated (the caption expands them): a row of three is too short for "C. difficile" or "colorectal" set upright
  YD <- list("C. difficile" = "CDI", IBD = "IBD", colorectal = "CRC")
  a_one <- function(dz, ly, first, last) {
    d <- filter(bk, dis == dz, lay == ly); left <- ly == "tax"
    ggplot(d) +
      geom_vline(xintercept = c(25, 50, 75), colour = "#C8C8C8", linewidth = 0.35) +
      geom_rect(aes(xmin = 100 * x0, xmax = 100 * x1, ymin = as.numeric(grp) - 0.38, ymax = as.numeric(grp) + 0.38, fill = call), colour = NA) +
      scale_fill_manual(values = C4_B, guide = "none") +
      scale_x_continuous(if (last) "% of a sample's features" else NULL, breaks = c(0, 25, 50, 75, 100),
                         labels = if (last) c("0", "", "50", "", "100") else NULL, expand = c(0, 0)) +
      scale_y_continuous(breaks = 1:2, labels = if (left) GLAB else NULL, expand = c(0, 0)) + coord_cartesian(ylim = c(0.45, 2.55)) +
      labs(y = if (left) YD[[dz]] else NULL, title = if (first) LAY[[ly]] else NULL) +
      theme(panel.grid = element_blank(), axis.line.y = element_blank(), axis.ticks.y = element_blank(),
            axis.ticks.x = if (last) element_line(colour = AXIS, linewidth = 0.3) else element_blank(),
            plot.title = element_text(size = F6, face = "bold", colour = INK2, margin = margin(1, 0, 2, 0)),
            plot.title.position = "panel",
            # centred on its rows, at the 7 pt floor
            axis.title.y = element_text(size = F6, face = "bold", colour = INK2, hjust = 0.5, margin = margin(0, 3, 0, 0)),
            axis.text.y = element_text(size = F7, colour = INK),
            plot.margin = margin(2, if (left) 14 else 4, 2, 2))
  }
  WIPB <- bind_rows(read_csv(file.path(P, "results/s20/wi_percentile_samples_assembly.csv"), show_col_types = FALSE),
                    read_csv(file.path(P, "results/s20/wi_percentile_samples_reads.csv"), show_col_types = FALSE)) %>%
    distinct(analysis_id, .keep_all = TRUE)
  mt <- bind_rows(read_csv(file.path(D, "f3_metrics.csv"), show_col_types = FALSE),
                  read_csv(file.path(D, "sel_ibd_metrics.csv"), show_col_types = FALSE)) %>% filter(group %in% GL) %>%
    mutate(grp = factor(group, GL), dis = factor(dis, DZ),
           y = ifelse(metric == "fraction outside", 100 * pmin(value, FO_CAP),
                      WIPB$p[match(sample, WIPB$analysis_id)]))   # checkGM-WI as its healthy percentile
  stopifnot(!anyNA(mt$dis), !anyNA(mt$y))
  ma <- bind_rows(read_csv(file.path(D, "f3_metrics_auroc.csv"), show_col_types = FALSE),
                  read_csv(file.path(D, "sel_ibd_metrics_auroc.csv"), show_col_types = FALSE)) %>%
    mutate(lab = sprintf("AUROC %.2f", auroc))
  # vertical boxes, groups along x and the metric in its own unit on y; the AUROC is a 7 pt note in the top corner,
  # in headroom added above the data. Fraction outside is capped at 40 % (the top label reads "≥40").
  YT <- c("deviation score" = "checkGM-WI\npercentile", "fraction outside" = "checkGM-FO\n(% of features)")
  b_one <- function(dz, met, last) {
    d <- filter(mt, dis == dz, metric == met); m <- filter(ma, dis == dz, metric == met); stopifnot(nrow(m) == 1)
    fo <- met == "fraction outside"; fl <- if (fo) ACC_L else ACC
    g <- ggplot(d, aes(x = factor(grp, GL), y = y))   # controls left, cases right, as in (c-e)
    if (fo) g <- g + geom_hline(yintercept = 5, colour = MUTED, linewidth = 0.35, linetype = "22")
    g + geom_point(colour = fl, shape = 16, size = 0.4, alpha = 0.35, position = position_jitter(width = 0.18, height = 0, seed = 3)) +
      geom_boxplot(fill = fl, colour = INK, width = 0.62, linewidth = 0.3, outlier.shape = NA, alpha = 0.6, staplewidth = 0) +
      annotate("text", x = 1.5, y = Inf, label = m$lab, hjust = 0.5, vjust = 1.15, size = pt(F6), family = FONT, colour = INK2) +
      scale_x_discrete(NULL, labels = if (last) GLAB else NULL, expand = expansion(add = 0.38)) +
      scale_y_continuous(YT[[met]], breaks = if (fo) c(0, 20, 40) else seq(-8, 8, 4),
                         labels = function(b) if (fo) ifelse(b >= 40, "≥40", b) else sub("^-", MINUS, format(b, trim = TRUE)),
                         expand = expansion(mult = c(0.04, 0.36))) +
      theme(panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
            axis.ticks.x = if (last) element_line(colour = AXIS, linewidth = 0.3) else element_blank(),
            # level, as "cases" is short enough to sit beside "controls"
            axis.text.x = element_text(size = F7, colour = INK),
            axis.title.y = element_text(size = F7, colour = INK),
            plot.margin = margin(2, 2, 2, 6))
  }
  # the summaries (a, b) first, one row per disease so that each box pair sits level with its bars; then the
  # per-feature bars (c-e) across the full width, heights following the row counts, the fill key shared by (a), (c-e),
  # and the KC gene-family categories of each disease (f)
  row_ab <- function(dz, first, last) {
    r <- list(a_one(dz, "tax", first, last), a_one(dz, "fun", first, last),
              b_one(dz, "deviation score", last), b_one(dz, "fraction outside", last))
    if (first) { r[[1]] <- r[[1]] + labs(tag = "a") + TAG_IN; r[[3]] <- r[[3]] + labs(tag = "b") + TAG_IN }
    r
  }
  ab <- wrap_plots(c(row_ab("C. difficile", TRUE, FALSE), row_ab("IBD", FALSE, FALSE), row_ab("colorectal", FALSE, TRUE)),
                   ncol = 4, widths = c(0.65, 0.65, 0.6, 0.6)) + plot_layout(axis_titles = "collect")
  # (c-e) hold taxonomy only, so their rows need no layer label: the family names and the caption carry it
  bars <- wrap_plots(c1, d1, e1, ncol = 1, heights = unname(KF))
  cats <- wrap_plots(A = f1, B = f2, C = f3, D = g1, E = g2, F = g3, G = xt, design = "ABC\nDEF\nGGG") +
    plot_layout(heights = unit(c(KT, KC, 10), c("null", "null", "pt")))
  p <- wrap_elements(full = ab) / wrap_elements(full = bars) / key1 / wrap_elements(full = cats) +
    plot_layout(heights = unit(c(HAB, 1, 10, HCAT), c("in", "null", "pt", "in"))) +
    plot_annotation(theme = theme(plot.margin = margin(0, 0, 0, 0)))
  HTOT <- HAB + HBAR + 10 / 72 + HCAT - 4 / 72                        # less the outer margins removed above
  save_fig(p, "fig4", BW, HTOT)
  message(sprintf("fig4 height %.2f in (%.1f mm)", HTOT, 25.4 * HTOT))
}

# ---- BICOB ageing figure: the six slope panels as a 3 x 2 grid, the two summary slopes stacked beside them
fig6_bicob <- function() {
  # every panel shows one quantity, the change from adults aged 18-39 to adults aged 65 and over within a study, one dot
  # per study and a bar at the median of the six. (a) the six genera of the stated rule (scripts/viz2/prep_select.py),
  # rows in the file's order (lower with age first, strongest first); (b) the two per-sample summaries, each in its unit
  ft <- read_csv(file.path(D, "sel_features.csv"), show_col_types = FALSE) %>% filter(panel == "age") %>% arrange(order)
  ag <- read_csv(file.path(D, "sel_auroc_per_study.csv"), show_col_types = FALSE) %>% filter(panel == "age") %>%
    inner_join(select(ft, feature_id, name), by = "feature_id")
  stopifnot(nrow(ag) == 36, all(abs(ag$shift - (ag$med_B - ag$med_A)) < 1e-6))
  ag <- mutate(ag, name = factor(name, rev(ft$name)))
  md <- ag %>% group_by(name) %>% summarise(m = median(shift), .groups = "drop") %>% mutate(col = ifelse(m < 0, LOW, HIGH))
  ag <- left_join(ag, select(md, name, col), by = "name")
  g <- ggplot(ag, aes(shift, name)) +
    geom_vline(xintercept = 0, colour = MED, linewidth = 0.35) +
    geom_point(aes(colour = col), size = 1.5, alpha = 0.6, stroke = 0, position = position_jitter(height = 0.12, seed = 1)) +
    geom_errorbar(data = md, aes(xmin = m, xmax = m, y = name, colour = col), inherit.aes = FALSE, width = 0.55, linewidth = 0.9,
                  orientation = "y") +
    scale_colour_identity() +
    scale_x_continuous("change in median percentile, 65+ vs 18–39 (points)", breaks = seq(-40, 40, 10),
                       labels = function(b) sub("^-", MINUS, b)) +
    coord_cartesian(xlim = c(-38, 30)) + labs(y = NULL, tag = "a") +
    theme(panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
          axis.text.y = element_text(face = "italic", colour = INK, size = F7), axis.ticks.y = element_blank())
  # checkGM-WI as its healthy percentile, as in the final figure set, so the change reads in percentile points
  sm <- read_csv(file.path(D, "f6_metrics.csv"), show_col_types = FALSE) %>%
    filter(metric != "deviation score") %>%
    mutate(y = ifelse(metric == "fraction outside", 100 * median, median)) %>%
    select(metric, study, arm, y, auroc_old) %>% pivot_wider(names_from = arm, values_from = y) %>% mutate(d = old - young)
  stopifnot(nrow(sm) == 12, !anyNA(sm$d))
  YT6 <- c("checkGM-WI percentile" = "change in checkGM-WI\n(percentile points)", "fraction outside" = "change in checkGM-FO\n(% of features)")
  s_one <- function(met) {
    d <- filter(sm, metric == met)
    ggplot(d, aes(1, d)) + geom_hline(yintercept = 0, colour = MED, linewidth = 0.35) +
      geom_point(colour = ACC, size = 1.5, alpha = 0.6, stroke = 0, position = position_jitter(width = 0.08, seed = 1)) +
      geom_errorbar(aes(ymin = median(d), ymax = median(d)), width = 0.4, colour = ACC, linewidth = 0.9) +
      # the AUROC (median over studies) as a note under the strip, where the x axis would be named (the panel is too
      # narrow to hold it at the top, as in Fig. 3b)
      scale_x_continuous(sprintf("AUROC %.2f", median(if (met == "checkGM-WI percentile") 1 - d$auroc_old else d$auroc_old)), breaks = NULL, limits = c(0.6, 1.4)) +
      # symmetric about zero
      scale_y_continuous(YT6[[met]], labels = function(b) sub("^-", MINUS, format(b, trim = TRUE, drop0trailing = TRUE)),
                         breaks = if (met == "fraction outside") seq(-2, 2, 1) else seq(-10, 10, 5),
                         limits = if (met == "fraction outside") c(-2.3, 2.3) else c(-12.5, 12.5), expand = c(0, 0)) +
      theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
            axis.title.y = element_text(size = F7, colour = INK, lineheight = 0.95),
            axis.title.x = element_text(size = F6, colour = INK2))
  }
  p <- (g | (s_one("checkGM-WI percentile") + labs(tag = "b")) | s_one("fraction outside")) +
    plot_layout(widths = c(3, 0.75, 0.75)) & TAG_B
  save_fig(p, "fig6", BW, 2.1)
}

# ---- BICOB Hadza figure: (a) fraction outside, (b) the 17 countries as columns rather than rows, (c) the Fig. 3 geometry
# for the five genera the text names and the strongest gene family in each direction (7 of 12 rows)
fig5_bicob <- function() {
  fr <- read_csv(file.path(D, "f5_frac.csv")) %>% filter(layer %in% c("Genus", "KO (eggNOG)")) %>% mutate(pct = 100 * frac_outside_raw)
  n <- fr %>% distinct(sample, group) %>% count(group); nn <- setNames(n$n, n$group)
  # vertical boxes: the three groups along x (short names, n beneath; the caption gives the full names), fraction
  # outside in its unit on y
  st <- c("Hadza (Tanzania)" = paste0("Hadza\n", nn[["Hadza (Tanzania)"]]),
          "US participants, same study" = paste0("US\n", nn[["US participants, same study"]]),
          "Other baseline studies" = paste0("other adults\n", comma(nn[["Other baseline studies"]])))
  fr$g <- factor(st[fr$group], rev(st))   # comparison groups left, Hadza right
  fr$layer <- factor(ifelse(fr$layer == "Genus", "taxonomy (genus)", "gene families"), c("taxonomy (genus)", "gene families"))
  # medians are read on the axis (10 % rules), not printed beside the boxes
  # one panel: within each group, taxonomy (white) beside gene families (grey), so each group is named once
  a <- ggplot(fr, aes(x = g, y = pct, fill = layer)) + geom_hline(yintercept = 5, colour = MUTED, linewidth = 0.35, linetype = "22") +
    geom_boxplot(width = 0.72, position = position_dodge(0.8), outlier.size = 0.4, outlier.colour = MUTED, outlier.stroke = 0,
                 linewidth = 0.3, colour = INK2, median.colour = INK, median.linewidth = 0.7) +
    scale_fill_manual(NULL, values = c("taxonomy (genus)" = "white", "gene families" = "#BDBDBD")) +
    guides(fill = guide_legend(direction = "horizontal", keywidth = unit(8, "pt"), keyheight = unit(7, "pt"))) +
    scale_y_continuous(breaks = seq(0, 60, 10), labels = function(x) ifelse(x %% 20 == 0 & x < 60, x, ""), expand = c(0, 0)) +
    coord_cartesian(ylim = c(0, 62), clip = "off") +
    labs(y = "checkGM-FO\n(% of features)", x = NULL, tag = "a") + TAG_IN +
    theme(panel.grid.major.x = element_blank(), axis.text.x = element_text(colour = INK, size = F7, lineheight = 0.9, vjust = 1),
          axis.title.y = element_text(size = F7, colour = INK, lineheight = 0.95),
          legend.position = "top", legend.justification = c(1, 1), legend.margin = margin(0, 0, 0, 0),
          legend.box.spacing = unit(2, "pt"), legend.text = element_text(size = F7, margin = margin(l = 2, r = 5)),
          plot.margin = margin(2, 6, 2, 14))
  # family level only: one dot per country, and for countries with several studies the span of their study means,
  # the protocol yardstick the country differences are read against
  cc <- read_csv(file.path(D, "f5_countries.csv"), show_col_types = FALSE) %>% filter(layer == "family") %>%
    mutate(country = recode(country, MDG = "Madagascar", MNG = "Mongolia", IND = "India", KAZ = "Kazakhstan", JPN = "Japan",
                            IRL = "Ireland", FJI = "Fiji", SWE = "Sweden", ESP = "Spain", ISR = "Israel", FRA = "France",
                            CHN = "China", NLD = "Netherlands", DNK = "Denmark", DEU = "Germany", GBR = "UK", USA = "USA"))
  stopifnot(nrow(cc) == 17)
  ord <- cc %>% arrange(pct) %>% pull(country)
  cc <- mutate(cc, country = factor(country, ord))
  spans <- filter(cc, studies >= 2)
  cl <- ggplot(cc, aes(x = country)) +
    annotate("segment", y = 5, yend = 5, x = -Inf, xend = Inf, colour = MUTED, linewidth = 0.35, linetype = "22") +
    geom_segment(data = spans, aes(y = study_lo, yend = study_hi, x = country, xend = country), colour = GREY_L, linewidth = 1.6,
                 lineend = "round", inherit.aes = FALSE) +
    geom_point(aes(y = pct), colour = INK, size = 1.5) +
    scale_x_discrete(limits = ord) +
    # the unit on the labels and the quantity in a title: a y title would run into the tag in this short panel
    scale_y_continuous(NULL, labels = function(x) paste0(x, "%"), breaks = c(0, 5, 10), limits = c(0, 11.2), expand = expansion(0)) +
    labs(x = NULL, tag = "b", title = "checkGM-FO of families, per country") + TAG_IN +
    theme(panel.grid.major.x = element_blank(), plot.title.position = "plot",
          plot.title = element_text(size = F7, colour = INK, face = "plain", hjust = 0, margin = margin(0, 0, 3, 13)),
          axis.text.x = element_text(colour = INK, size = F6, angle = 90, hjust = 1, vjust = 0.5), plot.margin = margin(2, 2, 2, 13))
  # (c) the rule's top 6 genera and top 3 gene families (sel_rows; Hadza = group B, the other reference adults of (a),
  # scored out of sample, = group A; one pooled AUROC, not a within-study contrast)
  H5 <- sel_rows("hadza", "Hadza")
  stopifnot(H5$n_p == 169, H5$n_c == nn[["Other baseline studies"]])
  c1 <- f3_share_b(H5$sh, "Hadza", "genera", H5$ital, NULL, "% of samples in each call", fy = F6,
                   heads = c(sprintf("Hadza (%d)", H5$n_p), sprintf("other adults (%s)", comma(H5$n_c)))) +
    labs(tag = "c") + TAG_IN   # taxonomy only, so no layer label: the genus names and the caption carry it
  # (d) the gene families by KEGG category (cat_panel_b), names in a label column: at full width the axis stays long
  KH <- 5
  c2 <- cat_panel_b("hadza", KH, "AUROC of each gene family (Hadza vs other adults)", "gene families (KOs) by KEGG category",
                    dir = c("lower in Hadza", "higher in Hadza")) +
    labs(tag = "d") + TAG_IN + theme(plot.title = element_text(margin = margin(0, 0, 2, 13)))
  key <- key_fill_b()
  # b is wrapped so that its rotated country names do not push panel (a)'s axis title down to their depth
  top <- (a | wrap_elements(full = cl)) + plot_layout(widths = c(1.75, 2.05))
  p <- wrap_elements(full = top) / wrap_elements(full = c1) / key / wrap_elements(full = c2) +
    plot_layout(heights = unit(c(1.37, 1, 10, 0.93), c("in", "null", "pt", "in")))
  save_fig(p, "fig5", BW, 3.74)
}

if (BICOB) {
  OUT <- file.path(P, "figures/bicob"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
  PTU <- (BW * 72 - 2 * MARG) / BW                                   # points per canvas unit at the BICOB width
  theme_set(theme_bicob())
  for (f in args) get(paste0(f, "_bicob"))()
} else for (f in args) get(f)()
