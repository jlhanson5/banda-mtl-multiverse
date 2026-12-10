# 29_strain_figs_redraw.R — redraw every expanded-STRAIN figure from the saved CSVs (no refitting,
# no permutations). Jamie, 2026-12-03: "Yes, FDR only" (max-T dropped from figures and text) and
# "let's put the full STRAIN heatmap with matched colors in the supplement". Run from the project root.
suppressPackageStartupMessages({ library(dplyr); library(ggplot2) })
source("analysis/helpers/strain_expanded_figs.R")
source("analysis/helpers/paths.R"); rd <- function(f) read.csv(out_path(f))
meas <- rd("strain_expanded_measures.csv")
for (s in c("", "_imputed")) {
  res <- rd(paste0("strain_expanded", s, "_results.csv"))
  nc  <- rd(paste0("strain_expanded", s, "_null_curve.csv")); po <- rd(paste0("strain_expanded", s, "_permutation.csv"))
  mi  <- s == "_imputed"
  ttl <- if (mi) "Expanded STRAIN analysis at N = 197 (puberty imputed)" else "Expanded STRAIN analysis"
  ggsave(out_path(paste0("strain_expanded", s, "_heatmap.png")),
         strain_heatmap(res, meas, title = paste0(ttl, ": every score x ROI"),
                        sub = if (mi) "Cell = pooled partial r (age, sex, puberty, eTIV); puberty imputed for 3 participants (m = 20)."
                              else "Cell = partial r (age, sex, puberty, eTIV). N = 187."),
         width = 8, height = 10, dpi = 300, bg = "white")
  ggsave(out_path(paste0("strain_expanded", s, "_curve.png")),
         strain_curve(res, nc, po, title = paste0(ttl, ": ranked results vs. ", if (mi) "chance" else "what chance produces")),
         width = 9, height = 5.2, dpi = 300, bg = "white")
}
ggsave(out_path("strain_expanded.png"), strain_dotplot(rd("strain_expanded_results.csv"), meas),
       width = 10, height = 7.5, dpi = 300, bg = "white")
cat("37 done\n")
