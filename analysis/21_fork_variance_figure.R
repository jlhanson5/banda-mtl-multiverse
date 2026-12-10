# =============================================================================
# 21_fork_variance_figure.R  —  Main-text figure: how much each analytic fork
# moves the stress-volume estimate. Run from the project root after 01-02.
# Jamie, 2026-12-02: "for the main manuscript ... a graphic showing how much
# variance is seen with different analytic forks".
#   A. Share of between-specification variance in partial r explained by each
#      fork (variance decomposition from 02; balanced grid, so shares sum to
#      100 with the interaction residual).
#   B. What each option of each fork does: median partial r across the
#      specifications using that option, with the interquartile range and the
#      full range.
# Primary multiverse, common sample (N = 187), 576 specifications per region.
# Colours: categorical slots 1-2 of the reference palette; every colour is
# also named by a label or facet (orange is below 3:1 contrast).
# =============================================================================

suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(ggplot2); library(patchwork) })
source("analysis/helpers/paths.R")
col <- c(Amygdala = "#257de0", Hippocampus = "#f47230")

core <- read.csv(out_path("core_multiverse_results.csv")) %>% filter(sample == "common", primary)
vd   <- read.csv(out_path("variance_decomposition.csv"))
stopifnot(nrow(core) == 1152)
sds  <- core %>% group_by(region) %>% summarise(sd = sd(partial_r), lo = min(partial_r), hi = max(partial_r))

fork_lab <- c("ROI (left/right/total)" = "ROI", "Head-size method" = "Head-size correction",
              "Diagnostic group" = "Diagnostic group covariate", "Stress transform" = "Stress transform",
              "Parental education" = "Parental education covariate", "CAT12" = "CAT12 quality covariate",
              "Race" = "Race covariate", "Interactions" = "Interactions among forks")
fork_order <- vd %>% filter(node != "Interactions") %>% group_by(node) %>%
  summarise(m = mean(pct_variance)) %>% arrange(desc(m)) %>% pull(node)
fork_order <- c(fork_order, "Interactions")

# --- A -----------------------------------------------------------------------------
pa <- vd %>% mutate(fork = factor(fork_lab[node], rev(fork_lab[fork_order])),
                    region = factor(region, c("Hippocampus", "Amygdala")))  # amygdala drawn on top
pA <- ggplot(pa, aes(pct_variance, fork, fill = region)) +
  geom_col(position = position_dodge(width = .75), width = .7) +
  geom_text(aes(label = ifelse(pct_variance >= .5, sprintf("%.0f%%", pct_variance), "<1%")),
            position = position_dodge(width = .75), hjust = -.15, size = 2.8, colour = "grey15") +
  scale_fill_manual(values = col, breaks = names(col), name = NULL) +
  scale_x_continuous(limits = c(0, 75), breaks = seq(0, 75, 25), labels = function(x) paste0(x, "%"),
                     expand = expansion(mult = c(0, .02))) +
  labs(title = "A. Share of the variation in the estimate due to each fork",
       subtitle = sprintf("Across 576 specifications per region; SD of partial r = %.3f amygdala, %.3f hippocampus.",
                          sds$sd[1], sds$sd[2]),
       x = "% of between-specification variance in partial r", y = NULL) +
  theme_minimal(base_size = 10) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(),
        legend.position = "top", legend.justification = "left", plot.subtitle = element_text(size = 8.5))

# --- B -----------------------------------------------------------------------------
head_lab <- c(none = "None", eTIV_cov = "eTIV (covariate)", proportion = "eTIV (proportion)",
              residual = "eTIV (residual)", BrainSegVol_cov = "Brain volume (covariate)",
              TotalGrayVol_cov = "Grey matter (covariate)")
inout <- function(x) ifelse(x, "Included", "Omitted")
lv <- core %>% transmute(region, partial_r,
  `ROI` = side, `Head-size correction` = head_lab[head],
  `Diagnostic group covariate` = inout(clinical), `Stress transform` = ifelse(transform == "raw", "Raw", "Winsorized (95%)"),
  `Parental education covariate` = inout(parent_educ), `CAT12 quality covariate` = inout(cat12),
  `Race covariate` = inout(race)) %>%
  pivot_longer(-c(region, partial_r), names_to = "fork", values_to = "level") %>%
  group_by(region, fork, level) %>%
  summarise(med = median(partial_r), q1 = quantile(partial_r, .25), q3 = quantile(partial_r, .75),
            mn = min(partial_r), mx = max(partial_r), .groups = "drop") %>%
  mutate(fork = factor(fork, fork_lab[setdiff(fork_order, "Interactions")]),
         level = factor(level, rev(c("Left", "Right", "Total", head_lab, "Omitted", "Included",
                                     "Raw", "Winsorized (95%)"))),
         region = factor(region, c("Hippocampus", "Amygdala")))
dfr <- median(core$df_resid); r_crit <- qt(.975, dfr) / sqrt(qt(.975, dfr)^2 + dfr)
pB <- ggplot(lv, aes(y = level, colour = region)) +
  geom_vline(xintercept = 0, colour = "grey45", linewidth = .35) +
  geom_vline(xintercept = -r_crit, colour = "grey45", linetype = "22", linewidth = .35) +
  geom_linerange(aes(xmin = mn, xmax = mx), position = position_dodge(width = .6), linewidth = .35, alpha = .6) +
  geom_linerange(aes(xmin = q1, xmax = q3), position = position_dodge(width = .6), linewidth = 1.6) +
  geom_point(aes(x = med), position = position_dodge(width = .6), size = 2, shape = 21, fill = "white", stroke = .9) +
  facet_grid(fork ~ ., scales = "free_y", space = "free_y", switch = "y") +
  scale_colour_manual(values = col, guide = "none") +
  scale_x_continuous(breaks = seq(-.25, .05, .05)) +
  labs(title = "B. What each option does to the estimate",
       subtitle = "Circle = median partial r across specifications using that option; thick bar = middle 50%;\nthin line = full range. Dashed line = approximate p = .05 threshold for one model.",
       x = "Partial r (stress, volume)", y = NULL) +
  theme_minimal(base_size = 10) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_line(colour = "grey94"),
        strip.placement = "outside", strip.text.y.left = element_text(angle = 0, hjust = 1, face = "bold", size = 8.5),
        plot.subtitle = element_text(size = 8.5), panel.spacing.y = unit(.5, "lines"))

fig <- pA / pB + plot_layout(heights = c(1, 2.6))
ggsave(out_path("fork_variance_figure.png"), fig, width = 8.5, height = 10.5, dpi = 300, bg = "white")
write.csv(lv, out_path("fork_variance_levels.csv"), row.names = FALSE)
message("Wrote ", out_path("fork_variance_figure.png"))
