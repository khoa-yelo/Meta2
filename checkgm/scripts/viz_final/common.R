# Shared look for the final checkGM figure set (scripts/viz_final/figN*.R -> figures/final/).
# Every figure script sources this file and nothing else from scripts/viz2, so the journal (figures/v2) and BICOB
# (figures/bicob) figures are never touched. Sizes follow Nature: 89 mm single column, 183 mm double, <= 247 mm tall;
# lettering 5-7 pt sans serif (panel letters 8 pt bold), lines >= 0.25 pt.
suppressPackageStartupMessages({ library(ggplot2); library(dplyr); library(tidyr); library(readr); library(patchwork) })

P <- Filter(nzchar, c(Sys.getenv("CHECKGM_PROJECT"), "/home/classes/bios/270/khoa/meta2/project"))[1]
D_V2 <- file.path(P, "figures/v2/data")                              # existing tidy data (read only)
D_FIN <- Sys.getenv("CHECKGM_FIG_DATA", file.path(P, "figures/final/data"))   # override: a variant's data                          # data written for this figure set
OUT_FIN <- Sys.getenv("CHECKGM_FIG_OUT", file.path(P, "figures/final"))   # override: build a variant set elsewhere
dir.create(D_FIN, showWarnings = FALSE, recursive = TRUE)

FONT <- "Lato"                                                # needs ~/.local/share/fonts/urw-base35 on some nodes
W1 <- 89 / 25.4; W2 <- 183 / 25.4; HMAX <- 247 / 25.4                 # inches
F5 <- 5; F6 <- 6; F7 <- 7; FTAG <- 8
F55 <- 5.5; FT <- 7.5                                                # dense heatmap row labels only; panel (takeaway) titles
pt <- function(x) x / .pt
MINUS <- "−"

# ink
INK <- "#1A1A1A"; INK2 <- "#4D4D4D"; MUTED <- "#7F7F7F"; AXIS <- "#A6A6A6"; GRID <- "#ECECEC"
# reference range drawing
FRAME <- "#B3B3B3"                                                   # panel frames (round 9)
BAND <- "#EBEBEB"; IQR_C <- "#C4C4C4"; MED <- "#555555"
MED_LW <- 0.45                                                       # median line of every range glyph (Figs 1, 3, 4, 5)
# ---- calls (round 9: one harmonised blue/red family, ColorBrewer RdBu-derived; single source for every figure) ----------
# light blue / light red = below / above range (also drawn as down / up triangles, greyscale-safe); grey = within;
# dark blue = missing (undetected although >= 97.5 % of reference adults of the depth band carry it; package call, the
# same 2.5 % tail as the range), labelled "missing: unexpected"; near-white (outlined) = undetected and carried by < 97.5 %,
# labelled "missing: expected". Both mean not detected; the pair says whether the reference expected the feature.
# The figure-level "unexpected" call of round 9 is retired (2026-10-29; scripts/viz_final/retired/unexpected.py).
# Checked with colorspace (CIELAB dE; deutan / protan / tritan simulations) and greyscale L*: missing 27,
# within 69, above 75, below 78, absent 96 (below vs above vs within differ in greyscale by the triangles only).
C_MISS <- "#183F70"; C_LOW <- "#9CC8E2"; C_WITHIN <- "#A9A9A9"; C_HIGH <- "#F4A88A"; C_ABS <- "#F3F3F3"
CALLS <- c(missing = C_MISS, below = C_LOW, within = C_WITHIN, above = C_HIGH, absent = C_ABS)
CALL_LAB <- c(missing = "missing: unexpected", below = "below range", within = "within range", above = "above range",
              absent = "missing: expected")
CALL_TXT <- c(missing = C_MISS, below = "#3F7FAE", within = "#5F5F5F", above = "#C4573A", absent = "#7F7F7F")  # text in a call's colour (darker light tints)
RANGE_FADE <- 0.35                                                   # alpha of a report row's range when the sample is not compared with it (missing / absent)
SH_CALL <- c(below = 25, above = 24)                                 # down / up triangles (greyscale-safe)
# heatmap percentile scale, harmonised with the calls: dark blue -> light blue -> grey -> light red -> dark red; the
# categorical cell missing sits beyond its low end (darker than the 0th percentile); absent is near-white
HEAT_COLS <- c("#4A84BE", C_LOW, "#D6D6D6", C_HIGH, "#D9604F"); HEAT_VALS <- c(0, 0.25, 0.5, 0.75, 1)
# checkGM outputs and groups
ACC <- "#5E3C99"; ACC_L <- "#AE9BD3"                                 # checkGM-WI (dark), checkGM-FO (light)
# ---- group colour rule (round 9, Figs 1c, 3-5): red / blue now mean calls, so groups are a muted ochre (focus group:
# cases, 65+, Hadza) and a dark slate (comparison group: controls, 18-39, other reference adults); third / fourth groups
# are greys. Neither hue is used by the calls, by checkGM's purple accent, or (closely) by the pipeline colours.
COL_FOCUS <- "#C9973F"; COL_COMP <- "#33494F"; COL_OTHER1 <- "#6F6F6F"; COL_OTHER2 <- "#ABABAB"
COL_US <- "#009E73"   # the same-study US participants: Okabe-Ito bluish green, distinct from slate and ochre
CASE <- COL_FOCUS; CTRL <- COL_COMP
OTHER <- "#9A9A9A"                                                   # other methods / neutral groups
CTX <- "#BDBDBD"                                                     # context marks (single studies, other methods)
# ---- names of the two per-sample summaries (round 9) ----------------------------------------------------------------
# checkGM-WI (wellness index) = -(deviation score): the negated L1 log-odds, higher = healthier (as GMWI2). AUROCs keep
# their case-vs-control orientation (unchanged values). checkGM-FO = fraction outside (% of assessed features outside
# the 2.5th-97.5th percentile range), exactly the package value.
WI <- "checkGM-WI"; FO <- "checkGM-FO"
AX_WI <- "checkGM-WI (log-odds, higher = healthier)"
# a rotated y title sets the panel's minimum height, so this stays short; the reference set is named in the caption
AX_WI_PCT <- "checkGM-WI percentile"
# a rotated y title sets the panel's minimum height, so it stays short; "outside the range" is in the captions
ax_fo <- function(what = "features") sprintf("checkGM-FO (%% of %s)", what)
# methods (Fig 2): checkGM in its purples, the others in Okabe-Ito hues
METH_COL <- c("checkGM-WI" = ACC, "checkGM-FO" = ACC_L, GMWI2 = "#009E73", GMHI = "#D55E00", Shannon = "#0072B2")
# pipelines
PA <- "#2C7C84"; PA_BG <- "#E3EFF0"                                  # assembly-based (MGnify v5)
PB <- "#A8761E"; PB_BG <- "#F5ECDA"                                  # read-based (cMD3)
NEUT_BG <- "#F4F4F4"

theme_final <- function(base = F6) theme_minimal(base_size = base, base_family = FONT) + theme(
  text = element_text(colour = INK), axis.text = element_text(size = F6, colour = INK2),
  axis.title = element_text(size = F7, colour = INK), axis.line = element_blank(),
  panel.border = element_rect(fill = NA, colour = FRAME, linewidth = 0.35),                # round 9: every plot area framed
  axis.ticks = element_line(colour = AXIS, linewidth = 0.3), axis.ticks.length = unit(2, "pt"),
  panel.grid.major = element_line(colour = GRID, linewidth = 0.3), panel.grid.minor = element_blank(),
  strip.text = element_text(size = F7, face = "bold", colour = INK, hjust = 0),
  legend.text = element_text(size = F6), legend.title = element_text(size = F6, colour = INK2),
  legend.key.size = unit(7, "pt"), plot.title = element_text(size = F7, face = "bold", hjust = 0),
  plot.title.position = "plot", plot.tag = element_text(size = FTAG, face = "bold", family = FONT),
  plot.margin = margin(3, 3, 3, 3))
theme_set(theme_final())
DPI <- 600

# write <name>.pdf (cairo, fonts embedded) and <name>.png (600 dpi) under figures/final[/sub]
# plotmath spaces ("~") and symbols are drawn in the symbol family: map it to Nimbus Sans so no fallback font is embedded
CAIRO_PDF <- function(...) grDevices::cairo_pdf(..., symbolfamily = grDevices::cairoSymbolFont(FONT, usePUA = FALSE))
save_final <- function(p, name, w = W2, h, sub = NULL) {
  stopifnot(h <= HMAX + 1e-9)
  od <- if (is.null(sub)) OUT_FIN else file.path(OUT_FIN, sub); dir.create(od, showWarnings = FALSE, recursive = TRUE)
  ggsave(file.path(od, paste0(name, ".pdf")), p, width = w, height = h, units = "in", device = CAIRO_PDF)
  ggsave(file.path(od, paste0(name, ".png")), p, width = w, height = h, units = "in", dpi = DPI,
         device = ragg::agg_png, bg = "white")
  message(sprintf("wrote %s (%.0f x %.0f mm)", file.path(od, name), w * 25.4, h * 25.4))
}

# guard against a silent font fallback (missing system fonts on some login nodes)
local({ m <- systemfonts::match_fonts(FONT)
  if (!grepl(gsub(" ", "", FONT), gsub(" ", "", m$path[1]), ignore.case = TRUE))
    stop(sprintf("%s not found; the device would fall back silently (see memory figure-font-nodes)", FONT)) })

# ---- set-wide consistency (final audit) ------------------------------------------------------------------------
# proper minus signs (U+2212) on every continuous axis: the default labels of the continuous position scales are
# replaced by a formatter that swaps the hyphen-minus; scripts that pass their own `labels` are unaffected.
minus_lab <- function(x) { out <- gsub("-", MINUS, format(x, trim = TRUE, scientific = FALSE)); out[is.na(x)] <- NA; out }
scale_x_continuous <- function(..., labels = minus_lab) ggplot2::scale_x_continuous(..., labels = labels)
scale_y_continuous <- function(..., labels = minus_lab) ggplot2::scale_y_continuous(..., labels = labels)
scale_y_sqrt <- function(..., labels = minus_lab) ggplot2::scale_y_sqrt(..., labels = labels)
# panel letters: 8 pt bold lowercase at the top-left corner of the panel; a panel title (7 pt bold) sits on the same
# line, indented by TAG_IND (as in the grid-drawn Fig. 1: letter at 0 mm, title at 5 mm). Untitled panels get a blank
# title line (TITLE_BLANK) so the letter never overlaps data.
TAG_IND_MM <- 5; TAG_IND <- TAG_IND_MM / 0.3528                     # pt
TAG_THEME <- theme(plot.tag = element_text(size = FTAG, face = "bold", family = FONT, colour = INK, hjust = 0, vjust = 1),
                   plot.tag.position = c(0, 1), plot.tag.location = "plot")
title_tagged <- function(...) theme(plot.title = element_text(size = FT, face = "bold", hjust = 0, margin = margin(0, 0, 3, TAG_IND), ...))
TITLE_BLANK <- " "
# legend key for call swatches: the call colour, with a white down / up triangle on below / above (greyscale-safe)
draw_key_call <- function(data, params, size) {
  r <- grid::rectGrob(gp = grid::gpar(col = NA, fill = data$fill, lty = 0))
  sh <- if (identical(toupper(data$fill), toupper(C_LOW))) 25 else if (identical(toupper(data$fill), toupper(C_HIGH))) 24 else NA
  if (is.na(sh)) return(r)
  grid::grobTree(r, grid::pointsGrob(0.5, 0.5, pch = sh, size = grid::unit(0.6, "npc"), gp = grid::gpar(col = NA, fill = "white")))
}
# long names on two lines (never truncated); a name that needs three lines must be given a curated short form
wrap_name <- function(x, width, short = NULL) vapply(x, function(n) {
  if (!is.null(short) && n %in% names(short)) n <- short[[n]]
  w <- strwrap(n, width); if (length(w) > 2) stop("name needs a curated short form: ", n); paste(w, collapse = "\n") }, "", USE.NAMES = FALSE)

# ---- one call key for the whole set (round 7): five swatches (triangles on below / above), 6 pt labels, one row,
# drawn in absolute mm and centred (hjust) in whatever slot it is given. items: subset of names(CALLS); fills: swatch
# colours (e.g. a lighter missing tint in a heatmap); extra: named c(key = label) swatches appended (white, outlined).
call_key_grob <- function(items = names(CALLS), fs = F6, fills = CALLS, gap_mm = 4, extra = NULL, hjust = 0.5, extra_pch = 4) {
  lab <- unname(CALL_LAB[items]); fl <- unname(fills[items])
  if (!is.null(extra)) { items <- c(items, names(extra)); lab <- c(lab, unname(extra)); fl <- c(fl, rep("white", length(extra))) }
  tw <- systemfonts::string_width(lab, family = FONT, size = fs, res = 72) / 72 * 25.4
  sw <- 2.6; w <- sw + 1.2 + tw; x0 <- cumsum(c(0, head(w, -1) + gap_mm)); W <- sum(w) + gap_mm * (length(w) - 1)
  mmx <- function(x) grid::unit(hjust, "npc") + grid::unit(x - hjust * W, "mm")
  out <- grid::gList()
  for (i in seq_along(items)) {
    out <- grid::gList(out, grid::rectGrob(mmx(x0[i]), grid::unit(0.5, "npc"), grid::unit(sw, "mm"), grid::unit(2.2, "mm"), just = c(0, 0.5),
      gp = grid::gpar(fill = fl[i], col = if (items[i] %in% c("absent") || !items[i] %in% names(CALLS)) AXIS else NA, lwd = 0.5)))
    if (items[i] %in% c("below", "above")) out <- grid::gList(out, grid::pointsGrob(mmx(x0[i] + sw / 2), grid::unit(0.5, "npc"),
      pch = SH_CALL[[items[i]]], size = grid::unit(1.5, "mm"), gp = grid::gpar(col = NA, fill = "white")))
    if (!items[i] %in% names(CALLS)) out <- grid::gList(out, grid::pointsGrob(mmx(x0[i] + sw / 2), grid::unit(0.5, "npc"),
      pch = extra_pch, size = grid::unit(1.3, "mm"), gp = grid::gpar(col = MUTED, lwd = 0.6)))
    out <- grid::gList(out, grid::textGrob(lab[i], mmx(x0[i] + sw + 1.2), grid::unit(0.5, "npc"), hjust = 0, vjust = 0.5,
      gp = grid::gpar(fontfamily = FONT, fontsize = fs, col = INK)))
  }
  g <- grid::gTree(children = out); attr(g, "width_mm") <- W; g
}
call_key <- function(...) wrap_elements(full = call_key_grob(...)) & theme(plot.margin = margin(0, 0, 0, 0))

# ---- feature names carry their type (round 9) -------------------------------------------------------------------------
# "family *Oscillospiraceae*", "genus *Treponema*", "species *...*" (taxon italic, prefix roman); "KO K01192 beta-mannosidase"
# (gene families are KEGG orthologs); "pathway ...". type: family / genus / species / KO / pathway. Returns plotmath
# expressions (for axis labels and geom_text(parse = TRUE) via feat_lab_str).
feat_lab <- function(type, name, id = NULL) {
  as.expression(mapply(function(t, n, i) {
    if (t %in% c("family", "genus", "species")) bquote(.(t) ~ italic(.(n)))
    else if (t == "KO") bquote(.(paste0("KO ", i, " ", n)))
    else bquote(.(paste0(t, " ", n)))
  }, type, name, if (is.null(id)) rep("", length(name)) else id, SIMPLIFY = FALSE, USE.NAMES = FALSE))
}
# the same as a parseable string (for geom_text(parse = TRUE) and labeller)
feat_lab_str <- function(type, name, id = NULL) {
  q <- function(x) paste0("'", gsub("'", "\\\\'", x), "'")
  if (is.null(id)) id <- rep("", length(name))
  ifelse(type %in% c("family", "genus", "species"), paste0(q(type), "~italic(", q(name), ")"),
         ifelse(type == "KO", q(paste0("KO ", id, " ", name)), q(paste0(type, " ", name))))
}
# a thin grey frame around a whole sub-figure (between-panel separation)
framed <- function(p, pad = 1.2, col = "#9A9A9A", lwd = 0.8) {
  g <- if (inherits(p, "patchwork")) patchwork::patchworkGrob(p) else if (inherits(p, "ggplot")) ggplotGrob(p) else p
  inner <- grid::gTree(children = grid::gList(g), vp = grid::viewport(width = grid::unit(1, "npc") - grid::unit(2 * pad, "mm"),
                                                                     height = grid::unit(1, "npc") - grid::unit(2 * pad, "mm")))
  wrap_elements(full = grid::gTree(children = grid::gList(inner, grid::rectGrob(gp = grid::gpar(fill = NA, col = col, lwd = lwd))))) +
    theme(plot.margin = margin(1, 1, 1, 1))
}
# framed() builds grobs at construction time: measure text on a cairo device (the default pdf() device cannot load Nimbus Sans)
if (names(grDevices::dev.cur()) == "null device") CAIRO_PDF(tempfile(fileext = ".pdf"))
