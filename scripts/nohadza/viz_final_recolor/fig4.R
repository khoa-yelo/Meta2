# Figure 4: ageing read against the read-pipeline reference (healthy adults 65+ vs 18-39, six studies, out of sample).
# Data: figures/final/data/fig4_*.csv from scripts/viz_final/prep_fig4.py.
# Usage: Rscript fig4.R [round-tag]   (a round tag also writes variants/fig4_<tag>.png snapshot of the main figure)
source("/home/classes/bios/270/khoa/meta2/project/scripts/viz_final/common.R")
suppressPackageStartupMessages(library(ggrepel))
args <- commandArgs(TRUE); ROUND <- if (length(args)) args[1] else NA

smp <- read_csv(file.path(D_FIN, "fig4_samples.csv"), show_col_types = FALSE)
refl <- read_csv(file.path(D_FIN, "fig4_reference_levels.csv"), show_col_types = FALSE)
heat <- read_csv(file.path(D_FIN, "fig4_heatmap.csv"), show_col_types = FALSE, guess_max = 1e5, col_types = cols(feature_id = "c"))
cmp <- read_csv(file.path(D_FIN, "fig4_compare.csv"), show_col_types = FALSE, guess_max = 1e5, col_types = cols(feature_id = "c"))
ps <- read_csv(file.path(D_FIN, "fig4_compare_per_study.csv"), show_col_types = FALSE, guess_max = 1e5, col_types = cols(feature_id = "c"))
auc <- read_csv(file.path(D_FIN, "fig4_summary_auroc.csv"), show_col_types = FALSE)
P4A <- read_csv(file.path(D_FIN, "box_tests.csv"), show_col_types = FALSE) %>% filter(figure == "fig4") %>% select(panel, p) %>% tibble::deframe()   # van Elteren, prep_tests.py

GRP <- c("18-39", "65+")
n_g <- smp %>% filter(layer == "species") %>% count(group)
GLAB <- setNames(sprintf("%s years (n = %s)", sub("-", "–", n_g$group), trimws(format(n_g$n, big.mark = ","))), n_g$group)
G_COL <- c("18-39" = "#8C8C8C", "65+" = "#3A3A3A")
DIR_COL <- c(lower = C_LOW, higher = C_HIGH); DIR_SH <- c(lower = 25, higher = 24)
fmt_q <- function(q) ifelse(q < 0.001, "<0.001", sprintf("%.3f", q))
pct_lab <- function(x) paste0(x)

# ------------------------------------------------------------------ a: per-sample call composition (species)
sp <- smp %>% filter(layer == "species")
comp <- sp %>% group_by(group) %>% arrange(frac_outside, .by_group = TRUE) %>%
  mutate(x = (row_number() - 0.5) / n(), w = 1 / n()) %>% ungroup() %>%
  select(sample, group, x, w, missing, below, within, above) %>%
  pivot_longer(missing:above, names_to = "call", values_to = "share") %>%
  mutate(call = factor(call, levels = c("missing", "above", "within", "below")),
         group = factor(group, GRP, GLAB[GRP]))
p_comp <- ggplot(comp, aes(x, share * 100, fill = call)) +
  geom_col(aes(width = w), position = "stack", colour = NA, key_glyph = draw_key_call) +
  geom_hline(yintercept = 95, linetype = "22", linewidth = 0.3, colour = INK) +
  facet_wrap(~group, nrow = 1) +
  scale_fill_manual(values = CALLS, labels = CALL_LAB[c("missing", "below", "within", "above")], breaks = c("missing", "below", "within", "above"), name = NULL) +
  scale_x_continuous(expand = c(0, 0), breaks = NULL) +
  scale_y_continuous(expand = c(0, 0), breaks = seq(0, 100, 25)) + coord_cartesian(ylim = c(0, 100)) +
  labs(x = "samples, ranked by fraction outside", y = "calls (% of called species)", title = TITLE_BLANK) +
  theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(2, "pt"),
        panel.grid.major.x = element_blank(), panel.spacing.x = unit(6, "pt"),
        strip.text = element_text(size = F6, face = "plain"))

# ------------------------------------------------------------------ b: per-sample summaries, vertical boxes
box_base <- function(d, y, ylab) {
  ggplot(d, aes(factor(group, GRP, sub("-", "–", GRP)), {{ y }})) +
    geom_jitter(aes(colour = group), width = 0.28, height = 0, size = 0.15, alpha = 0.35, stroke = 0) +
    geom_boxplot(aes(colour = group), width = 0.55, outlier.shape = NA, fill = NA, linewidth = 0.35, median.linewidth = 0.6) +
    scale_colour_manual(values = G_COL, guide = "none") +
    labs(x = "age (years)", y = ylab, title = TITLE_BLANK) + theme(panel.grid.major.x = element_blank())
}
au <- function(met) auc %>% filter(layer == "genera", metric == met)
p_fo <- box_base(sp, frac_outside * 100, "fraction outside (% of species)") +
  geom_hline(yintercept = 5, linetype = "22", linewidth = 0.3, colour = INK) +
  annotate("text", x = 2.66, y = 5, label = "5 %\nexpected", hjust = 0, vjust = 0.5, lineheight = 0.9, size = pt(F5), family = FONT, colour = INK) +
  coord_cartesian(ylim = c(0, 25), xlim = c(0.4, 2.6), expand = FALSE, clip = "off") +
  labs(caption = sprintf("within-study AUROC %.2f", au("frac_outside")$auroc_median_over_studies)) +
  theme(plot.margin = margin(3, 30, 3, 3), plot.caption = element_text(size = F5, colour = MUTED, hjust = 0.5))
dref <- refl %>% filter(metric == "deviation score") %>%
  mutate(lab = sprintf("benchmark %s", level))
p_dev <- box_base(sp, deviation_score, "deviation score (log-odds)") +
  geom_hline(data = dref, aes(yintercept = value), linetype = "22", linewidth = 0.3,
             colour = c(cases = CASE, controls = CTRL)[dref$level]) +
  geom_text(data = dref, aes(x = 2.66, y = value, label = lab), hjust = 0, size = pt(F5), family = FONT,
            colour = c(cases = CASE, controls = CTRL)[dref$level], inherit.aes = FALSE) +
  coord_cartesian(xlim = c(0.4, 2.6), expand = FALSE, clip = "off") +
  labs(caption = sprintf("within-study AUROC %.2f", au("deviation_score")$auroc_median_over_studies)) +
  theme(plot.margin = margin(3, 46, 3, 3), plot.caption = element_text(size = F5, colour = MUTED, hjust = 0.5))

# ------------------------------------------------------------------ c: heatmap of genus percentiles, samples by group
HG <- cmp %>% filter(layer == "genera", q_vanelteren <= 0.05, abs(median_shift) >= 5) %>% arrange(p_vanelteren) %>%
  slice_head(n = 10) %>% arrange(desc(median_shift))
hm <- heat %>% filter(feature_id %in% HG$feature_id) %>%
  mutate(name = factor(name, rev(HG$name)), group = factor(group, GRP, GLAB[GRP]))
# display order only: within each group, samples by a signed index (mean percentile of the genera higher with age minus
# that of the genera lower with age; undetected = 0), so that the group difference reads as a shifted gradient
idx <- hm %>% mutate(s = sign(median_shift) * percentile) %>% group_by(sample) %>% summarise(idx = mean(s), .groups = "drop")
ord <- hm %>% distinct(sample, group, study) %>% left_join(idx, by = "sample") %>% group_by(group) %>%
  arrange(idx, .by_group = TRUE) %>%
  mutate(x = (row_number() - 0.5) / n(), w = 1 / n()) %>% ungroup() %>% select(sample, x, w)
hm <- hm %>% left_join(ord, by = "sample")
det <- hm %>% filter(call %in% c("within", "low", "high"))
nod <- hm %>% filter(!call %in% c("within", "low", "high"))
p_heat <- ggplot() +
  geom_tile(data = nod %>% mutate(k = ifelse(call == "expected_but_missing", "missing: unexpected", "missing: expected")),
            aes(x, name, width = w, colour = k), height = 1, linewidth = 0,
            fill = ifelse(nod$call == "expected_but_missing", C_MISS, C_ABS)) +
  scale_colour_manual(values = c("missing: unexpected" = C_MISS, "missing: expected" = C_ABS), name = NULL) +
  geom_tile(data = det, aes(x, name, width = w, fill = percentile), height = 1) +
  facet_wrap(~group, nrow = 1) +
  scale_fill_gradientn(colours = c(C_LOW, "#8E9DBF", "#F2F2F2", "#C2918C", C_HIGH), values = c(0, 0.25, 0.5, 0.75, 1),
                       limits = c(0, 100), breaks = c(2.5, 50, 97.5), labels = c("2.5", "50", "97.5"),
                       name = "percentile of reference") +
  scale_x_continuous(expand = c(0, 0), breaks = NULL) + scale_y_discrete(expand = c(0, 0)) +
  labs(x = "samples, ordered by age-associated genera", y = NULL, title = TITLE_BLANK) +
  guides(colour = guide_legend(override.aes = list(fill = c(C_ABS, C_MISS), linewidth = 0.2, colour = AXIS), order = 2),
         fill = guide_colourbar(order = 1, barwidth = unit(28, "mm"), barheight = unit(2, "mm"), title.position = "left",
                                title.vjust = 1)) +
  theme(axis.text.y = element_text(face = "italic", size = F6), panel.grid = element_blank(),
        legend.position = "bottom", legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(2, "pt"),
        strip.text = element_text(size = F6, face = "plain"), panel.spacing.x = unit(6, "pt"))

# ------------------------------------------------------------------ d/e: compare, ranked lollipops
MIN_SHIFT <- 2          # |median shift| < 2 points: the test reflects detection rate, not a percentile shift -> not drawn
# presence-driven (dagger): among carriers only (s19 convention) the shift is < 1/3 of the overall one or reverses sign
presence_driven <- function(m, s19) !is.na(s19) & (abs(s19) < abs(m) / 3 | sign(s19) != sign(m))
lolli <- function(lay, n = 15, italic = FALSE, width_chr = 46, xlim = NULL, wrap = NULL) {
  f <- cmp %>% filter(layer == lay, abs(median_shift) >= MIN_SHIFT) %>% arrange(p_vanelteren) %>% slice_head(n = n) %>%
    mutate(dir = ifelse(z_vanelteren < 0, "lower", "higher"),
           name = sub(" \\[EC:.*$", "", name),
           lab = if (is.null(wrap)) ifelse(nchar(name) > width_chr, paste0(substr(name, 1, width_chr - 1), "…"), name)
                 else wrap_pw(name, wrap),
           dag = lay == "genera" & presence_driven(median_shift, s19_median_shift)) %>%
    arrange(median_shift, z_vanelteren)
  f$lab <- make.unique(f$lab, sep = " ")
  lev <- f$lab
  d <- ps %>% filter(layer == lay, feature_id %in% f$feature_id) %>% left_join(f %>% select(feature_id, lab, dir), by = "feature_id")
  f$lab <- factor(f$lab, lev); d$lab <- factor(d$lab, lev)
  ns <- unique(f$n_studies)
  ggplot(f, aes(y = lab)) +
    geom_vline(xintercept = 0, colour = AXIS, linewidth = 0.3) +
    geom_segment(aes(x = 0, xend = median_shift, yend = lab, colour = dir), linewidth = 0.5) +
    geom_point(data = d, aes(x = shift), shape = 21, size = 0.9, stroke = 0.25, colour = MUTED, fill = "white") +
    geom_point(aes(x = median_shift, fill = dir, shape = dir), size = 1.8, stroke = 0.3, colour = "white") +
    scale_colour_manual(values = DIR_COL, guide = "none") + scale_fill_manual(values = DIR_COL, guide = "none") +
    scale_shape_manual(values = DIR_SH, guide = "none") +
    scale_y_discrete(labels = if (italic) setNames(as.expression(lapply(seq_len(nrow(f)), function(i)
                       if (f$dag[i]) bquote(italic(.(as.character(f$lab[i]))) * "†") else bquote(italic(.(as.character(f$lab[i])))))), f$lab) else waiver(),
                     sec.axis = dup_axis(labels = setNames(fmt_q(f$q_vanelteren), f$lab), name = "q")) +
    scale_x_continuous(breaks = seq(-60, 60, 20), labels = function(x) gsub("-", MINUS, x), expand = expansion(mult = c(0.05, 0.1))) +   # r8: room before the q column
    { if (!is.null(xlim)) coord_cartesian(xlim = xlim) } +
    labs(x = "percentile shift, 65+ minus 18–39 (points)", y = NULL,
         title = sprintf("%s (%d studies)", lay, ns)) + title_tagged() +
    theme(axis.text.y.left = element_text(size = F6, colour = INK, lineheight = 0.82),
          axis.text.y.right = element_text(size = F6, colour = MUTED), axis.ticks.y = element_blank(),
          axis.title.y.right = element_text(size = F6, colour = MUTED, angle = 0, vjust = 1.03, margin = margin(l = -8)),
          axis.line.y = element_blank(), panel.grid.major.y = element_blank(),
          plot.title = element_text(size = FT, face = "bold", margin = margin(0, 0, 3, TAG_IND)))
}
p_gen <- lolli("genera", 15, italic = TRUE) +
  labs(caption = "† mainly more often present at 65+: among carriers the shift is small or reversed") +
  theme(plot.caption = element_text(size = F6, colour = INK2, hjust = 0, margin = margin(t = 2)), plot.caption.position = "plot")
# curated short forms where two lines would still collide (full names in notes/fig4.md)
PW_SHORT <- c("superpathway of L-lysine, L-threonine and L-methionine biosynthesis I" = "Lys, Thr and Met biosynthesis superpathway I",
              "C4 photosynthetic carbon assimilation cycle, NAD-ME type" = "C4 carbon assimilation cycle (NAD-ME)",
              "peptidoglycan maturation (meso-diaminopimelate containing)" = "peptidoglycan maturation (meso-DAP)")
wrap_pw <- function(x, width) wrap_name(x, width, short = PW_SHORT)
p_pw <- lolli("pathways", 15, wrap = 40)

# ------------------------------------------------------------------ round 7 main: point 1 (a) and point 2 (b, c)
# Recolour variant: Fig 4 carries its own pair, separable from Fig 3 (slate/ochre) and from Fig 5 (sky/rose).
# Validated: worst-case OKLab deltaE 14.0 between the two across deuter/protan/tritanopia, and >= 17.2 from
# every colour used in the other two figures.
COL_COMP4 <- "#0072B2"    # 18-39, and "lower at 65+" in panels c and d
COL_FOCUS4 <- "#7A0177"   # 65+,  and "higher at 65+" in panels c and d
GC4 <- c("18-39" = COL_COMP4, "65+" = COL_FOCUS4)
gl4 <- function(g) sub("-", "–", g)
p_fo_main <- function() {
  d <- sp %>% mutate(g = factor(group, GRP, gl4(GRP)), y = 100 * frac_outside)
  set.seed(11); sub_ <- d %>% group_by(g) %>% slice_sample(n = 250) %>% ungroup()
  med <- d %>% group_by(g) %>% summarise(m = median(y), n = n(), .groups = "drop")
  # r8: the panel clips (dots above the axis no longer spill into the title); the hidden dots are counted in the caption;
  # "5% expected" is a right-axis label (outside the data); the medians sit beside the boxes with a clear gap
  YT <- 21                                               # top of the drawn range (0-20 axis + 5 % expansion)
  nh <- sub_ %>% group_by(g) %>% summarise(k = sum(y > YT), .groups = "drop")
  ggplot(d, aes(g, y)) +
    geom_hline(yintercept = 5, linetype = "22", linewidth = 0.6, colour = INK) +
    geom_jitter(data = sub_, aes(colour = g), width = 0.2, height = 0, size = 0.5, alpha = 0.3, stroke = 0) +
    geom_boxplot(aes(colour = g), width = 0.5, outlier.shape = NA, fill = NA, linewidth = 0.45, median.linewidth = 0.9, staplewidth = 0) +
    geom_text(data = med, aes(x = as.numeric(g) + ifelse(as.numeric(g) == 1, -0.34, 0.34), y = m, label = sprintf("%.1f%%", m), colour = g, hjust = ifelse(as.numeric(g) == 1, 1, 0)), size = pt(F7),
              fontface = "bold", family = FONT) +
    scale_colour_manual(NULL, values = setNames(GC4, gl4(GRP)), breaks = gl4(GRP),
                        guide = guide_legend(override.aes = list(size = 2.2, alpha = 1, linewidth = 0))) +
    scale_x_discrete(labels = function(x) paste0(x, "\n(", trimws(format(med$n[match(x, med$g)], big.mark = ",")), ")")) +
    scale_y_continuous("fraction outside (% of species)", breaks = seq(0, 20, 5),
                       sec.axis = sec_axis(~., breaks = 5, labels = "5% expected")) +
    coord_cartesian(ylim = c(0, 20), xlim = c(0.1, 2.9), clip = "on") +
    labs(x = "age (years)", title = "Older adults stay within range",
         caption = sprintf("within-study AUROC, 65+ vs 18–39: %.2f\n(dots: 250 random samples per group;\n%d and %d above 21%% not shown)",
                           au("frac_outside")$auroc_median_over_studies, nh$k[1], nh$k[2])) + title_tagged() +
    theme(panel.grid.major.x = element_blank(), axis.text.x = element_text(size = F6, colour = INK, lineheight = 0.95),
          axis.text.y.right = element_text(size = F6, face = "bold", colour = INK, margin = margin(l = 2)), axis.ticks.y.right = element_blank(),
          axis.line.y.right = element_blank(),
          plot.caption = element_text(size = F6, colour = INK2, hjust = 0), plot.caption.position = "plot", plot.margin = margin(3, 3, 3, 3))
}
# variant: per-study medians, paired (6 studies x 2 groups), against the 5 % line
p_fo_paired <- function() {
  d <- sp %>% group_by(study, group) %>% summarise(m = 100 * median(frac_outside), .groups = "drop") %>% mutate(g = factor(group, GRP, gl4(GRP)))
  ggplot(d, aes(g, m)) + scale_x_discrete() +
    geom_hline(yintercept = 5, linetype = "22", linewidth = 0.6, colour = INK) +
    annotate("text", x = 2.4, y = 5, label = "5%\nexpected", hjust = 1, vjust = -0.3, lineheight = 0.9, size = pt(F6), fontface = "bold", family = FONT, colour = INK) +
    geom_line(aes(group = study), colour = AXIS, linewidth = 0.4) +
    geom_point(aes(colour = g), size = 2) +
    scale_colour_manual(values = setNames(GC4, gl4(GRP)), guide = "none") +
    scale_y_continuous("median fraction outside (% of species)", limits = c(0, 8), breaks = seq(0, 8, 2)) +
    labs(x = "age (years)", title = "Older adults stay within range", subtitle = "one line per study (6 studies)") + title_tagged() +
    theme(panel.grid.major.x = element_blank(), plot.subtitle = element_text(size = F6, colour = INK2, margin = margin(0, 0, 3, TAG_IND)),
          plot.margin = margin(3, 30, 3, 3))
}
# ------------------------------------------------------------------ round 9 main
# b, c: the features with the smallest van Elteren p (= smallest BH q within the layer), |median shift| >= 2 points;
# lollipops coloured by the group that sits higher (65+ = focus ochre, 18-39 = comparison slate), triangles for the
# direction; superscripts: associations reported in the ageing literature (notes/fig4.md, CAPTIONS.md), superscripts
# give the source; ‡ marks a published direction opposite to ours.
LIT <- tibble::tribble(
  ~name,                  ~refs, ~agree,
  "Bifidobacterium",      "1,2",  TRUE,    # Odamaki 2016 (age-related reduction); Biagi 2016 (lower prevalence in elderly, centenarians)
  "Akkermansia",          "2,3",  TRUE,    # Biagi 2016 (increasing trajectory with age); Badal 2020 (most consistent: higher with age)
  "Clostridium",          "3",    TRUE,    # Badal 2020 (higher in oldest-old, two articles)
  "Faecalibacterium",     "2,3",  TRUE,    # Biagi 2016 (negatively associated with age); Badal 2020 (reduced, six articles)
  "Dorea",                "3",    TRUE,    # Badal 2020, Table 1 (Wu et al. 2019: lower vs young and adults)
  "Blautia",              "1,3",  TRUE,    # Odamaki 2016 (adult-associated); Badal 2020, Table 1 (Claesson et al. 2012: lower in elderly)
  "Phascolarctobacterium", "3",   TRUE,    # Badal 2020, Table 1 (Yu et al. 2015: higher in long-lived)
  "Collinsella",          "3",    FALSE)   # Badal 2020, Table 1 (Kim et al. 2019: higher in long-lived); lower here
SUP <- c("1" = "¹", "2" = "²", "3" = "³")
sup <- function(r) paste(SUP[strsplit(r, ",")[[1]]], collapse = ",")
DIR9 <- c(lower = COL_COMP4, higher = COL_FOCUS4)   # panels c/d share the age-group palette
# c and d: a diverging bar from no shift, one bar per feature, with the per-study shifts as open circles.  Bars read
# magnitude more directly than a lollipop, and with 10 rows per panel the two panels fill equally.  Row labels carry no
# marks: the literature agreement and the presence-driven genera are named in the footnote instead.
lolli9 <- function(lay, n, wrap = NULL, title) {
  f <- cmp %>% filter(layer == lay, abs(median_shift) >= MIN_SHIFT, q_vanelteren < 0.05) %>% arrange(p_vanelteren) %>% slice_head(n = n) %>%
    mutate(dir = ifelse(z_vanelteren < 0, "lower", "higher"), name = sub(" \\[EC:.*$", "", name),
           dag = lay == "genera" & presence_driven(median_shift, s19_median_shift)) %>%
    left_join(LIT, by = "name") %>% arrange(median_shift, z_vanelteren)
  f$key <- make.unique(f$name)
  f$y <- seq_len(nrow(f))
  # KEGG names over 50 characters keep their leading clause, without a trailing parenthesis
  ko_nm <- function(n) ifelse(nchar(n) > 50, sub(" \\([^()]*\\)$", "", sub("( / |, ).*$", "", n)), n)
  labs_ <- if (lay == "gene families")
    vapply(seq_len(nrow(f)), function(i) wrap_name(paste("KO", f$feature_id[i], if (f$feature_id[i] == "K11752") "riboflavin biosynthesis protein RibD" else ko_nm(f$name[i])), wrap), "")
  else as.expression(lapply(seq_len(nrow(f)), function(i) bquote("genus" ~ italic(.(f$name[i])))))
  d <- ps %>% filter(layer == lay, feature_id %in% f$feature_id) %>% left_join(f %>% select(feature_id, y), by = "feature_id")
  ns <- unique(f$n_studies)
  XL <- range(c(d$shift, f$median_shift, 0)) + c(-6, 6)
  ggplot(f, aes(y = y)) +
    geom_col(aes(x = median_shift, fill = dir), width = 0.62, orientation = "y") +
    geom_vline(xintercept = 0, colour = AXIS, linewidth = 0.3) +
    geom_point(data = d, aes(x = shift), shape = 21, size = 0.9, stroke = 0.25, colour = MUTED, fill = "white") +
    scale_fill_manual(values = DIR9, guide = "none") +
    scale_y_continuous(breaks = f$y, labels = labs_, expand = expansion(add = 0.6)) +
    scale_x_continuous(breaks = seq(-60, 60, 20), labels = function(x) ifelse(lay != "genera" | x %% 40 == 0, gsub("-", MINUS, x), ""), expand = c(0, 0)) +
    coord_cartesian(xlim = XL) +
    labs(x = "shift, 65+ minus 18\u201339\n(percentile points)", y = NULL, title = title,
         subtitle = if (lay == "genera") sprintf("the %d genera with smallest q (all < 0.01), %d studies; by shift", nrow(f), ns) else
           sprintf("%d gene families (KEGG orthologs, KO) with smallest q (all < 0.001), %d studies", n, ns)) + title_tagged() +
    theme(axis.text.y.left = element_text(size = F6, colour = INK, lineheight = 0.82),
          axis.ticks.y = element_blank(), panel.grid.major.y = element_blank(),
          plot.subtitle = element_text(size = F6, colour = INK2, margin = margin(0, 0, 3, TAG_IND)))
}
p_fo9 <- function() {
  d <- smp %>% filter(layer == "genera") %>% mutate(g = factor(group, GRP, gl4(GRP)), y = 100 * frac_outside)
  set.seed(11); sub_ <- d %>% group_by(g) %>% slice_sample(n = 250) %>% ungroup()
  med <- d %>% group_by(g) %>% summarise(m = median(y), n = n(), .groups = "drop")
  YT <- 21; nh <- sub_ %>% group_by(g) %>% summarise(k = sum(y > YT), .groups = "drop")
  assign("NH4", nh, envir = .GlobalEnv)
  ggplot(d, aes(g, y)) +
    geom_hline(yintercept = 5, linetype = "22", linewidth = 0.5, colour = INK) +
    # box + jitter to the set-wide rule (Figs 3c, 4a, 4b, 5a, 5b): box = 0.64 of the category slot (the panel spans
    # 2.8 units), jitter cloud = 0.70 of the box, median line 0.9 pt
    geom_jitter(data = sub_, aes(colour = g), width = 0.225, height = 0, size = 0.55, alpha = 0.35, stroke = 0) +
    geom_boxplot(aes(colour = g, fill = g), width = 0.64, alpha = 0.12, outlier.shape = NA, linewidth = 0.45, median.linewidth = 0.9, staplewidth = 0) +
    geom_text(data = med, aes(x = as.numeric(g) + ifelse(as.numeric(g) == 1, -0.4, 0.4), y = m, label = sprintf("%.1f%%", m), colour = g,
                              hjust = ifelse(as.numeric(g) == 1, 1, 0)), size = pt(F7),
              fontface = "bold", family = FONT) +
    # r11: "5% expected" sits inside the panel, above the right end of the dashed line, in the empty margin right of
    # the 65+ box (the jitter stops at 2.225, the median label at ~2.7; the panel runs to 3.5 after the discrete
    # expansion). As a right-axis label it reserved 15 mm of gutter, which the shared a|c column split cannot spare.
    annotate("text", x = 3.45, y = 5, label = "5%\nexpected", hjust = 1, vjust = -0.3, lineheight = 0.9,
             size = pt(F6), fontface = "bold", family = FONT, colour = INK) +
    # recolour variant: the age groups carry a legend of their own, so the two colours are named rather than
    # inferred from the x axis alone.
    scale_colour_manual(NULL, values = setNames(GC4, gl4(GRP)), breaks = gl4(GRP),
                        guide = guide_legend(nrow = 1, position = "inside",
                                            override.aes = list(alpha = 1, linewidth = 0.6, size = 0))) +
    scale_fill_manual(NULL, values = setNames(GC4, gl4(GRP)), breaks = gl4(GRP)) +
    scale_x_discrete(labels = function(x) paste0(x, "\n(", trimws(format(med$n[match(x, med$g)], big.mark = ",")), ")")) +
    scale_y_continuous(ax_fo("genera"), breaks = seq(0, 20, 5)) +
    coord_cartesian(ylim = c(0, 20), xlim = c(0.1, 2.9), clip = "on") +
    labs(x = "age (years)", title = "Older adults stay in range",
         subtitle = sprintf("within-study AUROC %.2f, p = %.2f", au("frac_outside")$auroc_median_over_studies, P4A[["a"]])) + title_tagged() +
    theme(panel.grid.major.x = element_blank(), axis.text.x = element_text(size = F6, colour = INK, lineheight = 0.95),
          plot.subtitle = element_text(size = F6, colour = INK2, margin = margin(0, 0, 3, TAG_IND)),
          # drawn inside the plotting area: a legend below panel a would shorten it relative to panel b
          legend.position.inside = c(0.015, 0.995), legend.justification = c(0, 1),
          legend.direction = "horizontal", legend.background = element_rect(fill = "white", colour = NA),
          legend.margin = margin(1, 2, 1, 1), legend.key.height = unit(6, "pt"),
          legend.key.width = unit(9, "pt"))
}
p_wi9 <- function() {
  # checkGM-WI as its healthy percentile, the scale of Figs 1, 3 and 5 (read pipeline reference)
  WIP4 <- read_csv(file.path(P, "results/s20/wi_percentile_samples_reads.csv"), show_col_types = FALSE)
  d <- smp %>% filter(layer == "genera") %>% mutate(deviation_score = -WIP4$p[match(sample, WIP4$analysis_id)]) %>% mutate(g = factor(group, GRP, gl4(GRP)), y = -deviation_score)
  set.seed(11); sub_ <- d %>% group_by(g) %>% slice_sample(n = 250) %>% ungroup()
  med <- d %>% group_by(g) %>% summarise(m = median(y), n = n(), .groups = "drop")
  fp <- function(p) if (p < 0.001) "p < 0.001" else sprintf("p = %.3f", p)
  ggplot(d, aes(g, y)) +
    geom_jitter(data = sub_, aes(colour = g), width = 0.225, height = 0, size = 0.55, alpha = 0.35, stroke = 0) +   # same box rule as a
    geom_boxplot(aes(colour = g, fill = g), width = 0.64, alpha = 0.12, outlier.shape = NA, linewidth = 0.45, median.linewidth = 0.9, staplewidth = 0) +
    geom_text(data = med, aes(x = as.numeric(g) + ifelse(as.numeric(g) == 1, -0.4, 0.4), y = m, label = sprintf("%.0f", m), colour = g,
                              hjust = ifelse(as.numeric(g) == 1, 1, 0)), size = pt(F7), fontface = "bold", family = FONT) +
    scale_colour_manual(values = setNames(GC4, gl4(GRP)), guide = "none") + scale_fill_manual(values = setNames(GC4, gl4(GRP)), guide = "none") +
    scale_x_discrete(labels = function(x) paste0(x, "\n(", trimws(format(med$n[match(x, med$g)], big.mark = ",")), ")")) +
    scale_y_continuous(AX_WI_PCT, limits = c(0, 100), breaks = seq(0, 100, 25)) +
    coord_cartesian(xlim = c(0.1, 2.9), clip = "on") +
    labs(x = "age (years)", title = "checkGM-WI falls slightly with age",
         subtitle = sprintf("within-study AUROC %.2f, %s", au("deviation_score")$auroc_median_over_studies, fp(P4A[["b"]]))) + title_tagged() +
    theme(panel.grid.major.x = element_blank(), axis.text.x = element_text(size = F6, colour = INK, lineheight = 0.95),
          plot.subtitle = element_text(size = F6, colour = INK2, margin = margin(0, 0, 3, TAG_IND)))
}
foot4 <- function() {
  txt <- c(sprintf("a, b, boxes: all samples; dots: 250 random samples per group (a: %d and %d above 21%% not shown). c, d: the ten features with the smallest q and a median",
                   NH4$k[1], NH4$k[2]),
           "shift of at least 2 points; bar: median over studies of the per-study shift in median percentile (undetected = 0th percentile); open circles: single studies.",
           "q: stratified Wilcoxon\u2013Mann\u2013Whitney (van Elteren) test, 65+ vs 18\u201339, across the 6 (genera) or 5 (KO) studies, Benjamini\u2013Hochberg-adjusted within layer.",
           "Reported in the ageing literature in the same direction: Bifidobacterium lower (Odamaki et al. 2016 BMC Microbiol; Biagi et al. 2016 Curr Biol), Akkermansia higher",
           "(Biagi; Badal et al. 2020 Nutrients) and Clostridium higher (Badal). Collinsella is reported higher in long-lived adults (Badal) but falls here. Akkermansia and",
           "Veillonella are mainly more often present at 65+, the shift among carriers being small or reversed.")
  wrap_elements(full = grid::textGrob(paste(txt, collapse = "\n"), x = grid::unit(1, "mm"), hjust = 0, gp = grid::gpar(fontfamily = FONT, fontsize = F6, col = INK2, lineheight = 1.05)))
}
build_main <- function(pa = p_fo9()) {
  # widths: r11 - both rows share one column split (1 : 1), so a sits exactly above c and b above d. The earlier
  # unequal splits (1.13 : 1 and 0.9 : 1) equalised the plotting areas but left the a|b and c|d frame boundaries
  # 10 mm apart. Panel a's plotting area is kept wide by drawing "5% expected" inside the panel (see p_fo9).
  top <- (framed(pa + labs(tag = "a") & TAG_THEME, col = NA) | framed(p_wi9() + labs(tag = "b") & TAG_THEME, col = NA)) + plot_layout(widths = c(1, 1))
  bot <- (framed(lolli9("genera", 10, title = "Genera shift within the range") + labs(tag = "c") & TAG_THEME, col = NA) |
          framed(lolli9("gene families", 10, wrap = 48, title = "Gene families mostly fall with age") + labs(tag = "d") & TAG_THEME, col = NA)) + plot_layout(widths = c(1, 1))
  # heights: the lollipop row held 81 mm for 6 (c) and 10 (d) rows and the footnote block 25 mm for five 6 pt lines;
  # 0.87 : 1 : 0.16 at 189 mm keeps ~6.5 mm per KO row and tightens c's row pitch from 13.5 to ~10 mm
  wrap_elements(full = top) / wrap_elements(full = bot) / foot4() + plot_layout(heights = c(0.62, 1.3, 0.16))
}
H_MAIN <- 189 / 25.4
pm <- build_main()
save_final(pm, "fig4", h = H_MAIN)
if (!is.na(ROUND)) save_final(pm, paste0("fig4_", ROUND), h = H_MAIN, sub = "variants")
