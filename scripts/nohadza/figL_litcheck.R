# Literature-direction check: genera reported in prior work, read against our reference ranges.
# Writes figures/final_nohadza/litcheck/figL_litcheck.{pdf,png}. Touches no shipped figure.
P0 <- Filter(nzchar, c(Sys.getenv("CHECKGM_PROJECT"), "/home/classes/bios/270/khoa/meta2/project"))[1]
source(file.path(P0, "scripts/viz_final/common.R"))
DD <- "/home/classes/bios/270/khoa/meta2/project/figures/final_nohadza/litcheck/data"
d <- read_csv(file.path(DD, "litcheck.csv"), show_col_types = FALSE) %>%
  mutate(note = ifelse(is.na(note), "", note))   # empty strings read back as NA; nchar(NA) would drop the row

LAB <- c(a = "a   C. difficile cases vs controls  (assembly pipeline, genera)",
         b = "b   healthy adults 65+ vs 18-39  (read pipeline, genera)",
         c = "c   Hadza vs reference adults  (assembly pipeline, genera)")
pan <- function(k, legend = FALSE) {
  x <- d %>% filter(panel == k) %>% arrange(shift) %>%
    mutate(nm0 = ifelse(nchar(note) > 0, sprintf("%s  (%s)", name, note), name),
           nm = factor(nm0, levels = nm0),
           dir = ifelse(shift > 0, "higher", ifelse(shift < 0, "lower", "none")),
           sig = ifelse(q < 0.001, "q < 0.001", ifelse(q <= 0.05, "q <= 0.05", "not significant")),
           lab = sprintf("%+.1f", shift))
  rng <- max(abs(x$shift)); pad <- rng * 0.40 + 8
  ggplot(x, aes(shift, nm, fill = dir)) +
    geom_vline(xintercept = 0, colour = INK2, linewidth = 0.3) +
    geom_col(width = 0.62, orientation = "y") +
    geom_text(aes(x = shift + sign(ifelse(shift == 0, 1, shift)) * (rng * 0.045 + 1.2),
                  label = lab, hjust = ifelse(shift >= 0, 0, 1)),
              size = pt(F6), family = FONT, colour = INK) +
    geom_point(aes(x = 0, colour = sig), size = 1.1) +
    scale_colour_manual(values = c("q < 0.001" = "#183F70", "q <= 0.05" = "#9CC8E2",
                                   "not significant" = "#D9D9D9"), name = NULL, drop = FALSE) +
    scale_fill_manual(values = c(higher = COL_FOCUS, lower = COL_COMP, none = "#BFBFBF"), guide = "none") +
    scale_x_continuous("shift in percentile of reference (points)",
                       limits = c(-rng - pad, rng + pad), expand = c(0, 0)) +
    labs(y = NULL, title = LAB[[k]]) +
    theme(plot.title = element_text(size = F7, face = "bold", colour = INK, hjust = 0,
                                    margin = margin(0, 0, 2, 0)),
          axis.text.y = element_text(size = F6),
          legend.position = if (legend) "bottom" else "none",
          panel.grid.major.y = element_blank())
}
fig <- (pan("a") / pan("b") / pan("c", legend = TRUE)) + plot_layout(heights = c(6, 12, 12))
save_final(fig, "figL_litcheck", W2, 200 / 25.4, sub = "litcheck")
