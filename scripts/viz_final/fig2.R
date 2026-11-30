# Figure 2 (round 9): how well each per-sample score separates cases from controls, per pipeline.
# Data: figures/final/data/fig2_*.csv written by scripts/viz_final/prep_fig2.py (unchanged in round 9).
# Per pipeline one panel: per method a box plot of the per-study AUROCs with the studies as dots (strip), and
# the 0.5 chance line; methods sorted by
# pooled AUROC within the panel; each method its own colour (checkGM in purples, the others in Okabe-Ito hues), with a legend.
# checkGM-WI = -(deviation score); every AUROC keeps the case-vs-control orientation of prep_fig2.py (values unchanged).
args <- commandArgs(trailingOnly = TRUE); ROUND <- if (length(args)) args[1] else NA
source("/home/classes/bios/270/khoa/meta2/project/scripts/viz_final/common.R")

REN <- c("deviation score" = "checkGM-WI", "fraction outside" = "checkGM-FO", Shannon = "Shannon", GMHI = "GMHI", GMWI2 = "GMWI2")
po <- read_csv(file.path(D_FIN, "fig2_pooled_auroc.csv"), show_col_types = FALSE) %>% mutate(m = REN[method])
ps <- read_csv(file.path(D_FIN, "fig2_perstudy_auroc.csv"), show_col_types = FALSE) %>% mutate(m = REN[method])
nn <- read_csv(file.path(D_FIN, "fig2_n.csv"), show_col_types = FALSE)
bt <- read_csv(file.path(D_FIN, "box_tests.csv"), show_col_types = FALSE) %>% filter(figure == "fig2") %>% mutate(m_a = REN[a], m_b = REN[b])   # prep_tests.py
fmt_p <- function(p) ifelse(p < 0.001, "p < 0.001", sprintf("p = %s", formatC(signif(p, 2), format = "fg", digits = 2)))
XLAB <- c("checkGM-WI" = "checkGM-WI", "checkGM-FO" = "checkGM-FO", Shannon = "Shannon\ndiversity", GMHI = "GMHI", GMWI2 = "GMWI2")
fmt <- function(x) formatC(x, format = "f", digits = 2)
TITLE <- c(assembly = "Assembly-based (MGnify v5): checkGM-WI is best",
           read = "Read-based (curatedMetagenomicData 3): checkGM-WI matches GMWI2")

panel <- function(pp) {
  a <- po %>% filter(pipeline == pp) %>% arrange(desc(pooled_auroc)); o <- a$m
  a <- a %>% mutate(x = factor(m, o)); s <- ps %>% filter(pipeline == pp) %>% mutate(x = factor(m, o))
  n <- nn %>% filter(pipeline == pp)
  set.seed(5)
  ggplot(s, aes(x, auroc)) +
    geom_hline(yintercept = 0.5, colour = INK2, linewidth = 0.35, linetype = "22") +
    geom_boxplot(aes(colour = m, fill = m), alpha = 0.18, width = 0.52, outlier.shape = NA, linewidth = 0.4, median.linewidth = 0.6) +
    geom_jitter(aes(colour = m), width = 0.13, height = 0, size = 1.0, alpha = 0.85, stroke = 0) +
    annotate("text", x = Inf, y = 0.5, label = "chance", hjust = -0.12, size = pt(F6), family = FONT, colour = INK2) +
    coord_cartesian(clip = "off") +
    scale_colour_manual(values = METH_COL, guide = "none") + scale_fill_manual(values = METH_COL, guide = "none") +
    scale_x_discrete(labels = XLAB[o], expand = expansion(add = c(0.5, 0.5))) +
    scale_y_continuous("AUROC, cases vs controls", limits = c(0.1, 1.02), breaks = seq(0.1, 1, 0.1), labels = fmt, expand = expansion(0)) +
    labs(x = NULL, title = TITLE[[pp]],
         subtitle = sprintf("%d studies; %s cases, %s controls; box and dots: per-study AUROCs", n$n_studies, format(n$n_cases, big.mark = ","), format(n$n_controls, big.mark = ","))) +
    title_tagged(colour = INK) +
    theme(plot.subtitle = element_text(size = F6, colour = INK2, margin = margin(0, 0, 3, TAG_IND)),
          plot.margin = margin(3, 22, 3, 3), panel.grid.major.x = element_blank(), axis.ticks.x = element_blank(), axis.text.x = element_text(size = F7, colour = INK, lineheight = 0.9))
}

legend_row <- function() {   # method colours + the marks, one line, drawn in mm
  items <- c("checkGM-WI", "checkGM-FO", "GMWI2", "GMHI", "Shannon")
  lab <- c("checkGM-WI", "checkGM-FO", "GMWI2", "GMHI", "Shannon diversity")
  out <- grid::gList(); x <- 0; y <- grid::unit(0.5, "npc")
  for (i in seq_along(items)) {
    out <- grid::gList(out, grid::rectGrob(grid::unit(x, "mm"), y, grid::unit(2.8, "mm"), grid::unit(2.2, "mm"), just = c(0, 0.5),
                                           gp = grid::gpar(fill = METH_COL[[items[i]]], col = NA)),
                       grid::textGrob(lab[i], grid::unit(x + 3.8, "mm"), y, hjust = 0, gp = grid::gpar(fontfamily = FONT, fontsize = F6, col = INK)))
    x <- x + 3.8 + systemfonts::string_width(lab[i], family = FONT, size = F6, res = 72) / 72 * 25.4 + 4.5
  }
  x <- x - 4.5
  wrap_elements(full = grid::gTree(children = out, vp = grid::viewport(x = grid::unit(0.5, "npc"), width = grid::unit(x, "mm"))))
}

build <- function() {
  pa <- panel("assembly") + labs(tag = "a"); pb <- panel("read") + labs(tag = "b")
  # widths 4 : 5.4 (not 4 : 5): a draws 3 methods and b draws 5, so equal frames made a's boxes a quarter wider than
  # b's. 4 : 6 would equalise the millimetres per method exactly, but a's subtitle needs ~75 mm and is clipped by the
  # frame below ~77 mm of panel width, so 5.4 is the furthest the correction can go.
  ((framed(pa & TAG_THEME) | framed(pb & TAG_THEME)) + plot_layout(widths = c(4, 5.4))) / legend_row() + plot_layout(heights = c(1, 0.07))
}
H2 <- 82 / 25.4
p1 <- build()
save_final(p1, "fig2", W2, H2)
if (!is.na(ROUND)) file.copy(file.path(OUT_FIN, "fig2.png"), file.path(OUT_FIN, "variants", sprintf("fig2_%s.png", ROUND)), overwrite = TRUE)
