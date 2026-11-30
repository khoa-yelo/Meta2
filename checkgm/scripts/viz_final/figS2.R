# Supplementary Fig. S2: all candidate features of the C. difficile cohort as volcanoes (a genera, b gene families),
# with the rows drawn in Fig. 3 labelled. Data: figures/final/data/figS2_volcano.csv (scripts/viz_final/prep_figS2.py).
P0 <- Filter(nzchar, c(Sys.getenv("CHECKGM_PROJECT"), "/home/classes/bios/270/khoa/meta2/project"))[1]
source(file.path(P0, "scripts/viz_final/common.R"))
library(ggrepel)
v <- read_csv(file.path(D_FIN, "figS2_volcano.csv"), show_col_types = FALSE, col_types = cols(feature_id = "c")) %>%
  mutate(y = -log10(pmax(q, 1e-12)),
         cls = case_when(q <= 0.05 & shift <= -10 ~ "lower", q <= 0.05 & shift >= 10 ~ "higher", TRUE ~ "ns"),
         # a long KEGG name keeps its leading clause, as in Fig. 4d, so the labels do not overlap
         lab = ifelse(layer == "ko_eggnog",
                      paste0(feature_id, " ", ifelse(nchar(name) > 50, sub(" \\([^()]*\\)$", "", sub("( / |, ).*$", "", name)), name)),
                      name))
DCOL <- c(lower = COL_COMP, higher = COL_FOCUS, ns = "#C8C8C8")
vol <- function(lay, title, sub) {
  d <- v %>% filter(layer == lay); hl <- d %>% filter(in_fig3)
  # genera: also name the significant ones Fig. 3 does not draw (grey, no ring)
  # genera: name the significant ones Fig. 3 does not draw, the six with the smallest q (naming all 15 overlaps)
  ex <- if (lay == "taxonomy_genus") d %>% filter(!in_fig3, q <= 0.05, abs(shift) >= 10) %>% slice_min(q, n = 4) else d[0, ]
  nsig <- d %>% filter(cls != "ns") %>% count(cls)
  k <- function(c_) { x <- nsig$n[nsig$cls == c_]; if (length(x)) x else 0 }
  ggplot(d, aes(shift, y)) +
    geom_hline(yintercept = -log10(0.05), linetype = "22", linewidth = 0.3, colour = INK2) +
    geom_vline(xintercept = c(-10, 10), linetype = "22", linewidth = 0.3, colour = INK2) +
    geom_point(aes(colour = cls), size = if (lay == "ko_eggnog") 0.5 else 1.1, alpha = if (lay == "ko_eggnog") 0.55 else 0.8, stroke = 0) +
    geom_point(data = hl, shape = 21, size = 1.9, fill = NA, colour = INK, stroke = 0.5) +
    geom_text_repel(data = ex, aes(label = lab), family = FONT, size = pt(F6), colour = MUTED, fontface = "italic",
                    min.segment.length = 0, segment.size = 0.25, segment.colour = MUTED, bg.colour = "white", bg.r = 0.12, box.padding = 0.35, max.overlaps = Inf, seed = 5) +
    geom_text_repel(data = hl, aes(label = lab), family = FONT, size = pt(F6), colour = INK, fontface = if (lay == "ko_eggnog") "plain" else "italic",
                    min.segment.length = 0, segment.size = 0.25, segment.colour = INK2, bg.colour = "white", bg.r = 0.12, box.padding = if (lay == "ko_eggnog") 0.6 else 0.35, point.padding = 0.2,
                    nudge_y = if (lay == "ko_eggnog") 0.5 else 0, force = 12, force_pull = 0.4, direction = if (lay == "ko_eggnog") "y" else "both",
                    max.overlaps = Inf, seed = 3) +
    scale_colour_manual(values = DCOL, guide = "none") +
    scale_x_continuous("shift, cases' minus controls' median percentile (points)", limits = c(-100, 100), breaks = seq(-100, 100, 50),
                       labels = function(x) gsub("-", MINUS, x)) +
    scale_y_continuous(expression(-log[10]~italic(q)), expand = expansion(c(0.02, if (lay == "ko_eggnog") 0.30 else 0.12))) +
    labs(title = title, subtitle = sprintf("%s; %s lower and %s higher in cases at q ≤ 0.05 and |shift| ≥ 10",
                                           sub, format(k("lower"), big.mark = ","), format(k("higher"), big.mark = ","))) +
    title_tagged() +
    theme(plot.subtitle = element_text(size = F6, colour = INK2, margin = margin(0, 0, 3, TAG_IND)),
          panel.border = element_rect(fill = NA, colour = FRAME, linewidth = 0.35))
}
nf <- sum(v$layer == "taxonomy_genus"); nk <- sum(v$layer == "ko_eggnog")
pa <- vol("taxonomy_genus", "Genera: a handful separate the cohort", sprintf("%d bacterial genera", nf)) + labs(tag = "a")
pb <- vol("ko_eggnog", "Gene families (KEGG orthologs, KO): many shift", sprintf("%s KO", format(nk, big.mark = ","))) + labs(tag = "b")
foot <- wrap_elements(full = grid::textGrob(paste0(
  "56 C. difficile cases vs 14 controls (PRJEB26165), each scored against the baseline rebuilt without the study; undetected = 0th percentile.\n",
  "q: two-sided Mann–Whitney U, Benjamini–Hochberg within layer; dashed lines: q = 0.05 and a shift of 10 points. ",
  "Colour: lower (slate) or higher (ochre) in cases.\n",
  "Ringed, black labels: the rows drawn in Fig. 3; grey labels (a): the four further genera with the smallest q that Fig. 3 does not draw."),
  x = 0.01, hjust = 0, gp = grid::gpar(fontfamily = FONT, fontsize = F6, col = INK2, lineheight = 1.1)))
p <- ((framed(pa & TAG_THEME) | framed(pb & TAG_THEME)) + plot_layout(widths = c(1, 1))) / foot + plot_layout(heights = c(1, 0.11))
save_final(p, "figS2", w = W2, h = 105 / 25.4)
