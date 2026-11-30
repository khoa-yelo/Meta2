# Supplementary Fig. S1: every layer of both bundles, calibration (a) and case/control separation (b).
# Data: figures/final/data/figS1_{calibration,auroc,devscore,layers}.csv, written by scripts/viz_final/prep_tables.py.
# Usage: Rscript scripts/viz_final/figS1.R [round tag]   (a tag also writes a review snapshot to $FIGS1_SNAP, outside the project)
P0 <- Filter(nzchar, c(Sys.getenv("CHECKGM_PROJECT"), "/home/classes/bios/270/khoa/meta2/project"))[1]
source(file.path(P0, "scripts/viz_final/common.R"))                     # sourced fresh at every render (read only)
args <- commandArgs(trailingOnly = TRUE); ROUND <- if (length(args)) args[1] else NA

LAB <- c(taxonomy_family = "family", taxonomy_genus = "genus", taxonomy_species = "species", ko_eggnog = "KO, eggNOG-mapper",
         ko_kofam = "KO, KofamScan", pfam = "Pfam domain", module = "KEGG module", ko_humann = "KO, HUMAnN",
         pathway_humann = "MetaCyc pathway")
PL <- c(assembly = "Assembly pipeline (MGnify v5)", read = "Read pipeline (curatedMetagenomicData 3)")
PCOL <- c(assembly = PA, read = PB)
lay <- read_csv(file.path(D_FIN, "figS1_layers.csv"), show_col_types = FALSE)
MAINL <- lay %>% transmute(pl = pipeline, layer_id, main = grepl("^yes", in_main_figures))

# ---------------- (a) calibration -----------------------------------------------------------------------------
cal <- read_csv(file.path(D_FIN, "figS1_calibration.csv"), show_col_types = FALSE) %>%
  mutate(kind = ifelse(kind == "held-out cohort", "held out", "LOSO"), pct = 100 * frac)
med <- cal %>% group_by(pl, layer_id, kind) %>% summarise(pct = median(pct), .groups = "drop")
ord_a <- med %>% filter(kind == "LOSO") %>% arrange(pl, pct)             # each pipeline sorted by its LOSO median

panel_a <- function(p) {
  o <- ord_a %>% filter(pl == p) %>% pull(layer_id)
  d <- cal %>% filter(pl == p) %>% mutate(y = factor(layer_id, o)); m <- med %>% filter(pl == p) %>% mutate(y = factor(layer_id, o))
  dodge <- c("held out" = 0.17, LOSO = -0.17)
  d$yy <- as.numeric(d$y) + dodge[d$kind]; m$yy <- as.numeric(m$y) + dodge[m$kind]
  set.seed(1); d$yy <- d$yy + ifelse(d$kind == "LOSO", runif(nrow(d), -0.07, 0.07), 0)
  ggplot() +
    geom_vline(xintercept = 5, colour = INK2, linewidth = 0.35, linetype = "22") +
    geom_point(data = d %>% filter(kind == "LOSO"), aes(pct, yy), shape = 16, size = 0.7, colour = PCOL[[p]], alpha = 0.35) +
    geom_point(data = d %>% filter(kind == "held out"), aes(pct, yy), shape = 21, size = 1.3, stroke = 0.35, colour = INK, fill = "white") +
    geom_segment(data = m, aes(x = pct, xend = pct, y = yy - 0.13, yend = yy + 0.13, colour = kind), linewidth = 0.9) +
    scale_colour_manual(values = c("held out" = INK, LOSO = PCOL[[p]]), guide = "none") +
    scale_x_log10(breaks = c(0.1, 0.3, 1, 3, 5, 10, 30), labels = c("0.1", "0.3", "1", "3", "5", "10", "30"),
                  limits = c(0.1, 30), expand = expansion(0)) +
    scale_y_continuous(breaks = seq_along(o), labels = LAB[o], expand = expansion(add = 0.5)) +
    labs(x = ax_fo("features"), y = NULL, title = PL[[p]]) +
    theme(panel.grid.major.y = element_blank(),
          axis.text.y = element_text(face = ifelse(MAINL$main[match(paste(p, o), paste(MAINL$pl, MAINL$layer_id))], "bold", "plain")))
}

# ---------------- (b) case/control AUROC ---------------------------------------------------------------------
au <- read_csv(file.path(D_FIN, "figS1_auroc.csv"), show_col_types = FALSE) %>% transmute(pl, row = layer_id, study, auroc, what = "fo")
dv <- read_csv(file.path(D_FIN, "figS1_devscore.csv"), show_col_types = FALSE) %>%
  filter(group != "deviation score, all layers") %>% transmute(pl, row = group, study, auroc, what = "dev")
ab <- bind_rows(au, dv)
mb <- ab %>% group_by(pl, row, what) %>% summarise(m = mean(auroc), .groups = "drop")
DEVLAB <- c("deviation score, taxonomy" = "checkGM-WI: taxonomy", "deviation score, KO + modules" = "checkGM-WI: KO + modules")   # WI = -(deviation score); AUROC kept case vs control

panel_b <- function(p) {
  m <- mb %>% filter(pl == p) %>% arrange(what == "fo", m)                 # deviation rows on top, each block sorted by mean
  m <- m %>% arrange(desc(what), m); o <- m$row
  d <- ab %>% filter(pl == p) %>% mutate(y = as.numeric(factor(row, o)))
  m <- m %>% mutate(y = as.numeric(factor(row, o)))
  lab <- ifelse(o %in% names(LAB), LAB[o], DEVLAB[o])
  set.seed(2); d$yj <- d$y + runif(nrow(d), -0.18, 0.18)
  nfo <- sum(m$what == "fo")
  ggplot() +
    geom_vline(xintercept = 0.5, colour = INK2, linewidth = 0.35, linetype = "22") +
    { if (any(m$what == "dev")) annotate("rect", xmin = -Inf, xmax = Inf, ymin = nfo + 0.5, ymax = Inf, fill = NEUT_BG) } +
    geom_point(data = d, aes(auroc, yj, colour = what), shape = 16, size = 0.75, alpha = 0.45) +
    geom_segment(data = m, aes(x = 0.5, xend = m, y = y, yend = y, colour = what), linewidth = 2.2, alpha = 0.9, lineend = "butt") +
    scale_colour_manual(values = c(fo = ACC_L, dev = ACC), guide = "none") +
    scale_x_continuous(limits = c(0.2, 1), breaks = seq(0.2, 1, 0.1), expand = expansion(0)) +
    scale_y_continuous(breaks = seq_along(o), labels = lab, expand = expansion(add = 0.5)) +
    labs(x = "AUROC, cases vs controls (mean over studies)", y = NULL, title = PL[[p]]) +
    theme(panel.grid.major.y = element_blank(),
          axis.text.y = element_text(face = ifelse(o %in% names(LAB) & MAINL$main[match(paste(p, o), paste(MAINL$pl, MAINL$layer_id))] %in% TRUE, "bold", "plain")))
}

TA <- "Every layer sits near 5 % outside, except KEGG modules"
TB <- "No single layer's checkGM-FO separates cases"
legend_a <- "open circles: held-out studies (3 per pipeline); dots: baseline studies, each scored\nleave-one-study-out; ticks: medians; bold: layers drawn in the main figures;\nKO: gene families (KEGG orthologs, KO)"
legend_b <- "light bars: checkGM-FO of one layer; dark bars: checkGM-WI over a layer group\n(no per-layer runs exist); bars: mean over benchmark studies; dots: studies"

a1 <- panel_a("assembly") + labs(title = TA, subtitle = PL[["assembly"]]) + title_tagged() +
  theme(plot.subtitle = element_text(size = F6, colour = PA, margin = margin(0, 0, 2, 0)))
a2 <- panel_a("read") + labs(title = NULL, subtitle = PL[["read"]]) +
  theme(plot.subtitle = element_text(size = F6, colour = PB, margin = margin(4, 0, 2, 0)))
b1 <- panel_b("assembly") + labs(title = TB, subtitle = PL[["assembly"]]) + title_tagged() +
  theme(plot.subtitle = element_text(size = F6, colour = PA, margin = margin(0, 0, 2, 0)))
b2 <- panel_b("read") + labs(title = NULL, subtitle = PL[["read"]]) +
  theme(plot.subtitle = element_text(size = F6, colour = PB, margin = margin(4, 0, 2, 0)))
cap_a <- wrap_elements(full = grid::textGrob(legend_a, x = grid::unit(2, "mm"), hjust = 0, gp = grid::gpar(fontsize = F6, fontfamily = FONT, col = INK2)))
cap_b <- wrap_elements(full = grid::textGrob(legend_b, x = grid::unit(2, "mm"), hjust = 0, gp = grid::gpar(fontsize = F6, fontfamily = FONT, col = INK2)))

pa_ <- (a1 / a2 / cap_a) + plot_layout(heights = c(6, 5, 1.3))
pb_ <- (b1 / b2 / cap_b) + plot_layout(heights = c(8, 6, 1))
fig <- (framed(pa_) + labs(tag = "a")) + (framed(pb_) + labs(tag = "b"))
fig <- fig + plot_layout(widths = c(1, 1)) & TAG_THEME
H <- 120 / 25.4
od <- OUT_FIN
ggsave(file.path(od, "figS1.pdf"), fig, width = W2, height = H, units = "in", device = CAIRO_PDF)
ggsave(file.path(od, "figS1.png"), fig, width = W2, height = H, units = "in", dpi = 600, device = ragg::agg_png, bg = "white")
if (!is.na(ROUND)) ggsave(file.path(Sys.getenv("FIGS1_SNAP", tempdir()), paste0("figS1_", ROUND, ".png")), fig, width = W2, height = H, units = "in",
                          dpi = 300, device = ragg::agg_png, bg = "white")
message("wrote figS1 (183 x ", round(H * 25.4), " mm)")
