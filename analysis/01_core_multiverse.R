# =============================================================================
# 01_core_multiverse.R  —  Revised primary multiverse (response to reviews)
# Run from the repository root:  Rscript analysis/01_core_multiverse.R
#
# Changes from the submitted analysis:
#   * Direction: brain volume is the OUTCOME, stress the predictor (R1.1, R2.5)
#   * Standardized effects: outcome and stress z-scored within each model's
#     sample. The headline effect size is partial r (with Fisher-z 95% CI),
#     which is comparable across ROIs AND head-size methods; standardized
#     beta is inflated under the residual method (R1.3, R2.2)
#   * Head-size fork now spans the methods used in the literature (R1.1, R2.5):
#       none        raw volume
#       eTIV_cov    eTIV entered as a covariate
#       proportion  volume / eTIV
#       residual    volume residualized on eTIV (residual method)
#       BrainSegVol_cov   total brain segmentation volume as a covariate
#       TotalGrayVol_cov  total gray matter volume as a covariate
#   * Age + sex are always included (R2.4)
#   * Age + sex + puberty always included (puberty: R3; puberty-free version
#     in 09, supplement)
#   * Optional covariate forks: CAT12, race, parental education (2^3)
#   * Clinical fork: diagnostic group (Control/Anxiety/Depression) absent or
#     present as a covariate (R1.8, R2.7). Medication is not in the BANDA release.
#   * Stress transform fork: raw or winsorized at the 95th
#     percentile (R1.7); further tail-handling options in 05 (supplement)
#   * Primary sample: common complete-case sample, N = 187 (R2.6);
#     available-case results are a sensitivity analysis
#
# Primary multiverse: 3 ROI x 6 head-size x 8 covariate sets x 2 clinical x 2 transform
#                     = 576 per region
# =============================================================================

source("analysis/00_data.R")
source("analysis/fns.R")
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })

out_dir <- "output"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

res_common    <- run_multiverse(data_common, "common")
res_available <- run_multiverse(data_all,    "available")
res <- bind_rows(res_common, res_available)

write.csv(res, file.path(out_dir, "core_multiverse_results.csv"), row.names = FALSE)

# --- Summaries ---------------------------------------------------------------
summ <- function(d) d %>% summarise(
  n_specs   = n(),
  median_pr = median(partial_r), min_pr = min(partial_r), max_pr = max(partial_r),
  median_b  = median(beta),
  pct_neg   = 100 * mean(beta < 0),
  pct_sig   = 100 * mean(significant),
  n_range   = paste(min(n), max(n), sep = "-"), .groups = "drop")

prim <- res %>% filter(primary)
tab_region <- prim %>% group_by(sample, region) %>% summ()
tab_roi    <- prim %>% group_by(sample, region, side) %>% summ()
tab_head   <- res  %>% filter(sample == "common") %>% group_by(region, head) %>% summ()

write.csv(tab_region, file.path(out_dir, "core_summary_by_region.csv"), row.names = FALSE)
write.csv(tab_roi,    file.path(out_dir, "core_summary_by_roi.csv"),    row.names = FALSE)
write.csv(tab_head,   file.path(out_dir, "core_summary_by_headsize.csv"), row.names = FALSE)

# One row per level of every fork (common sample)
fork_cols <- c("side", "head_family", "head", "cat12", "race", "parent_educ",
               "clinical", "transform")
tab_fork <- map_dfr(fork_cols, function(fc) prim %>%
  filter(sample == "common") %>%
  group_by(region, level = as.character(.data[[fc]])) %>% summ() %>%
  mutate(fork = fc, .before = 1))
write.csv(tab_fork, file.path(out_dir, "core_summary_by_fork.csv"), row.names = FALSE)

# Head-size fork: how much of its variance is between vs within the two families
hs <- prim %>% filter(sample == "common") %>% group_by(region) %>%
  group_modify(function(d, k) {
    a <- anova(lm(partial_r ~ head_family + head, data = d))
    tibble(between_families_pct = 100 * a$`Sum Sq`[1] / sum(a$`Sum Sq`[1:2]),
           within_families_pct  = 100 * a$`Sum Sq`[2] / sum(a$`Sum Sq`[1:2]))
  }) %>% ungroup()
write.csv(hs, file.path(out_dir, "headsize_family_split.csv"), row.names = FALSE)
cat("\n== Head-size fork variance: between vs within families (%)\n"); print(as.data.frame(hs), digits = 3)
print(as.data.frame(tab_fork %>% select(fork, region, level, median_pr, pct_sig)), digits = 3)

print(as.data.frame(tab_region), digits = 3)
print(as.data.frame(tab_roi),    digits = 3)
print(as.data.frame(tab_head),   digits = 3)

# --- Specification curves (primary multiverse, common sample) ---------------
spec_curve <- function(region_name) {
  d <- prim %>% filter(sample == "common", region == region_name) %>%
    arrange(partial_r) %>% mutate(rank = row_number())

  top <- ggplot(d, aes(rank, partial_r, colour = significant)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
    geom_errorbar(aes(ymin = pr_ci_low, ymax = pr_ci_high), width = 0, alpha = .15) +
    geom_point(size = 0.8) +
    scale_colour_manual(values = c(`TRUE` = "#D7263D", `FALSE` = "grey60"),
                        labels = c(`TRUE` = "p < .05", `FALSE` = "p ≥ .05"),
                        name = NULL) +
    scale_x_continuous(breaks = NULL) +
    labs(y = "Partial r (stress, volume) with 95% CI", x = NULL,
         title = paste0(region_name, ": ", nrow(d),
                        " specifications (common sample, N = ", max(d$n), ")")) +
    theme_bw(base_size = 11) +
    theme(legend.position = "top", panel.grid.major.x = element_blank())

  tiles <- d %>%
    transmute(rank,
              ROI = side,
              # Head-size options grouped into two families (two tile rows)
              `Head size:\neTIV / none` = recode(head, eTIV_cov = "eTIV covariate",
                                   proportion = "Proportion", residual = "Residual",
                                   none = "None", BrainSegVol_cov = NA_character_,
                                   TotalGrayVol_cov = NA_character_),
              `Head size:\nbrain tissue` = recode(head, BrainSegVol_cov = "BrainSegVol",
                                   TotalGrayVol_cov = "TotalGrayVol", .default = NA_character_),
              CAT12 = ifelse(cat12, "CAT12", NA),
              Race = ifelse(race, "Race", NA),
              `Parent educ.` = ifelse(parent_educ, "Parent educ.", NA),
              Clinical = ifelse(clinical, "Diagnostic group", NA),
              Stress = recode(transform, raw = NA_character_, log = "log(x + 1)",
                              winsor95 = "Winsorized 95th")) %>%
    pivot_longer(-rank, names_to = "dimension", values_to = "choice") %>%
    filter(!is.na(choice)) %>%
    mutate(dimension = factor(dimension, levels = c("ROI", "Head size:\neTIV / none",
                                                    "Head size:\nbrain tissue", "CAT12",
                                                    "Race", "Parent educ.",
                                                    "Clinical", "Stress")))

  bottom <- ggplot(tiles, aes(rank, choice)) +
    geom_tile(fill = "#2C3E50", height = .8) +
    facet_grid(dimension ~ ., scales = "free_y", space = "free_y", switch = "y") +
    scale_x_continuous(breaks = NULL) +
    labs(x = "Specifications, ordered by partial r", y = NULL) +
    theme_bw(base_size = 9) +
    theme(strip.placement = "outside", strip.text.y.left = element_text(angle = 0),
          strip.background = element_rect(fill = "#ECF0F1", colour = NA),
          panel.grid = element_blank())

  p <- top / bottom + plot_layout(heights = c(2, 2.2))
  ggsave(file.path(out_dir, paste0("core_speccurve_", tolower(region_name), ".png")),
         p, width = 11, height = 9, dpi = 300)
  p
}
invisible(lapply(c("Amygdala", "Hippocampus"), spec_curve))

writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo_core.txt"))
message("Done. Outputs in ", out_dir)
