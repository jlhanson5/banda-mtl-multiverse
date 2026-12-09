# 38: Figures 1-2 in FDR versions, for comparison with the locked permutation versions.
# Jamie, 2026-12-03: "can you make figures 1 and 2 with FDR and then permutation (as different version)".
# v1 = FDR within each ROI (192) + permutation; v2 = FDR within region (576) + permutation;
# v3 = FDR within region only (no permutation); v4 = FDR within ROI only. Run from the project root.
suppressPackageStartupMessages({ library(dplyr); library(ggplot2); library(patchwork); library(purrr) })
source("analysis/30_figure_speccurve_perm.R")
out <- "figures_review/4_fdr_versions"
vs <- list(v1_fdr_roi_plus_perm = list(fdr = "roi", perm = TRUE), v2_fdr_region_plus_perm = list(fdr = "region", perm = TRUE),
           v3_fdr_region_only = list(fdr = "region", perm = FALSE), v4_fdr_roi_only = list(fdr = "roi", perm = FALSE))
for (rg in c("Amygdala", "Hippocampus")) {
  file.copy(file.path(o, paste0("figure", if (rg == "Amygdala") 1 else 2, "_speccurve_", tolower(rg), ".png")),
            file.path(out, paste0(tolower(rg), "_v0_permutation_locked.png")), overwrite = TRUE)
  for (nm in names(vs)) {
    f <- speccurve_perm(rg, ci = "lines", fdr = vs[[nm]]$fdr, perm = vs[[nm]]$perm)
    ggsave(file.path(out, paste0(tolower(rg), "_", nm, ".png")), f, width = 12.5, height = 8.6, dpi = 200, bg = "white")
  }
}
cat("38 done\n")
