# Shared helpers for the figure-variant scripts (25a-25d). Run from project root.
# Jamie, 2026-12-02: "Can you make 5 variations of each of those figures" ->
# scope "Main + supplement" (review figures 02-16), 5 variants each.
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(purrr); library(ggplot2);
  library(patchwork) })
o    <- "output"
vdir <- file.path(o, "variants")
rd   <- function(f) read.csv(file.path(o, f))
col  <- c(Amygdala = "#257de0", Hippocampus = "#f47230")       # region (categorical slots 1-2)
tier <- c(`max-T p < .05 (familywise)` = "#6b0f0f", `FDR q < .05` = "#c0392b",
          `p < .05 (uncorrected)` = "#eba29d", `p ≥ .05` = "grey70")
sigcol <- c(`p < .05` = "#c0392b", `p ≥ .05` = "grey65")
th <- function(base = 10) theme_minimal(base_size = base) +
  theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold"),
        plot.subtitle = element_text(size = base - 1.5, colour = "grey30"),
        strip.text = element_text(face = "bold"), legend.position = "top", legend.justification = "left")
vsave <- function(p, fig, k, desc, w = 9, h = 5) {
  d <- file.path(vdir, fig); dir.create(d, recursive = TRUE, showWarnings = FALSE)
  f <- file.path(d, sprintf("%s_v%d_%s.png", fig, k, desc))
  ggsave(f, p, width = w, height = h, dpi = 300, bg = "white"); invisible(f)
}
core <- rd("core_multiverse_results.csv") %>% filter(sample == "common", primary)
dfr  <- median(core$df_resid); r_crit <- qt(.975, dfr) / sqrt(qt(.975, dfr)^2 + dfr)
# zero line + dashed approximate p = .05 line (vertical)
refl <- function() list(geom_vline(xintercept = 0, colour = "grey45", linewidth = .35),
                        geom_vline(xintercept = -r_crit, colour = "grey45", linetype = "22", linewidth = .35))
