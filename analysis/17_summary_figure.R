# =============================================================================
# 17_summary_figure.R  —  Preliminary summary figure of the revised results
# Run from the project root after 01-17. Writes output/summary_figure.png.
#   A. Partial r in every primary specification, by region and ROI, with the
#      approximate p = .05 threshold and the permutation null for the median.
#   B. Median partial r under the main robustness and sensitivity checks.
# Colours: categorical slots 1-2 of the reference palette (validated; orange
# is below 3:1 contrast, so every colour is also named by a facet or label).
# =============================================================================

suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(ggplot2);
  library(patchwork) })
source("analysis/helpers/paths.R")
rd <- function(f) read.csv(out_path(f))
col <- c(Amygdala = "#257de0", Hippocampus = "#f47230")

core <- rd("core_multiverse_results.csv") %>% filter(sample == "common")
perm <- rd("permutation_test_summary.csv")
# Critical |r| for p = .05 at the typical residual df of the primary models
dfr <- median(core$df_resid); r_crit <- qt(.975, dfr) / sqrt(qt(.975, dfr)^2 + dfr)

# --- A ----------------------------------------------------------------------------
pa_dat <- core %>% mutate(side = factor(side, c("Total", "Right", "Left")))
med <- pa_dat %>% group_by(region, side) %>%
  summarise(m = median(partial_r), pct = 100 * mean(p < .05), .groups = "drop")
null <- perm %>% transmute(region,
  lo = as.numeric(sub(" to.*", "", null_median_pr_95)),
  hi = as.numeric(sub(".* to ", "", null_median_pr_95))) %>%
  mutate(lo = pmax(lo, -.25), hi = pmin(hi, .05))   # band drawn inside the axis limits (clip = "off")
pA <- ggplot(pa_dat, aes(partial_r, side, colour = region)) +
  geom_rect(data = null, aes(xmin = lo, xmax = hi, ymin = -Inf, ymax = Inf),
            inherit.aes = FALSE, fill = "grey92") +
  geom_vline(xintercept = 0, colour = "grey45", linewidth = .4) +
  geom_vline(xintercept = -r_crit, colour = "grey45", linetype = "22", linewidth = .4) +
  geom_jitter(height = .18, width = 0, size = .9, alpha = .35, stroke = 0) +
  geom_point(data = med, aes(m, side), inherit.aes = FALSE, shape = 21, size = 3.2,
             fill = "white", colour = "grey15", stroke = .9) +
  geom_text(data = med, aes(m, side, label = sprintf("%.2f  (%.0f%% p < .05)", m, pct)),
            inherit.aes = FALSE, nudge_y = .36, size = 3, colour = "grey15") +
  facet_wrap(~ region, ncol = 2) +
  scale_colour_manual(values = col, guide = "none") +
  scale_x_continuous(breaks = seq(-.25, .05, .05)) +
  coord_cartesian(xlim = c(-.25, .05), clip = "off") +
  annotate("text", x = -r_crit, y = .45, label = "p = .05", hjust = 1.05, size = 2.8,
           colour = "grey35") +
  labs(title = "A. Stress and volume across 576 specifications per region",
       subtitle = paste0("Each dot = one specification (192 per ROI); circle = median; dashed line = approximate p = .05 threshold.\n",
                         "Grey band = 95% permutation null for the median (median r, perm p = ",
                         sprintf("%.3f", perm$p_median_pr[1]), " amygdala, ",
                         sprintf("%.3f", perm$p_median_pr[2]), " hippocampus)."),
       x = "Partial r (stress, volume)", y = NULL) +
  theme_minimal(base_size = 10) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(),
        strip.text = element_text(face = "bold", size = 10), plot.subtitle = element_text(size = 8.5),
        panel.spacing.x = unit(2, "lines"))

# --- B ----------------------------------------------------------------------------
mp <- function(d, label, grp = "Robustness") d %>% group_by(region) %>%
  summarise(m = median(partial_r), .groups = "drop") %>% mutate(check = label, group = grp)
rob <- rd("influence_robust_regression.csv") %>% filter(converged)
tail <- rd("tail_alternatives_results.csv")
pB_dat <- bind_rows(
  mp(core, "Primary (N = 187)", "Primary"),
  mp(core %>% filter(head_family == "Brain tissue"), "Head size: brain-tissue family", "Decision nodes"),
  mp(core %>% filter(head_family != "Brain tissue"), "Head size: none / eTIV family", "Decision nodes"),
  mp(core %>% filter(!clinical), "Diagnostic group: out", "Decision nodes"),
  mp(core %>% filter(clinical), "Diagnostic group: in", "Decision nodes"),
  mp(rd("core_multiverse_results.csv") %>% filter(sample == "available"), "Available-case (N = 187-194)"),
  mp(rd("imputed_covariates_results.csv") %>% filter(analysis == "imputed"), "Covariates imputed (N = 197)"),
  mp(rob %>% transmute(region, partial_r = rob_pr), "Robust (MM) regression"),
  mp(tail %>% filter(stress_version == "log"), "Stress log-transformed"),
  mp(tail %>% filter(stress_version == "rankit"), "Stress rank-normalized"),
  rd("influence_trimming.csv") %>% filter(trim == "top10", transform == "raw") %>%
    transmute(region, m = median_pr, check = "Top 10% stress excluded (N = 168, raw)",
              group = "Robustness"),
  mp(rd("iq_results.csv") %>% filter(analysis == "with IQ"), "Adjusted for IQ", "Sensitivity"),
  mp(rd("puberty_sensitivity_results.csv") %>% filter(puberty_adj == "without puberty"), "Puberty omitted", "Sensitivity"),
  mp(rd("symptom_severity_results.csv") %>% filter(adj == "cbcl_int"), "Internalizing symptoms (N = 186)", "Sensitivity"),
  mp(rd("strain_secondary_results.csv") %>% filter(score == "stressct"), "Stress = total count (secondary)", "Sensitivity"))
ord <- unique(pB_dat$check)
pB_dat <- pB_dat %>% mutate(check = factor(check, rev(ord)),
                            group = factor(group, c("Primary", "Decision nodes", "Robustness", "Sensitivity")))
pB <- ggplot(pB_dat, aes(m, check, colour = region)) +
  geom_vline(xintercept = 0, colour = "grey45", linewidth = .4) +
  geom_vline(xintercept = -r_crit, colour = "grey45", linetype = "22", linewidth = .4) +
  geom_line(aes(group = check), colour = "grey80", linewidth = .6) +
  geom_point(size = 2.6) +
  facet_grid(group ~ ., scales = "free_y", space = "free_y", switch = "y") +
  scale_colour_manual(values = col, name = NULL) +
  scale_x_continuous(breaks = seq(-.25, .05, .05)) +
  coord_cartesian(xlim = c(-.25, .05)) +
  labs(title = "B. Median partial r under alternative choices and checks",
       subtitle = "Dashed line = approximate p = .05 threshold for a single model.",
       x = "Median partial r across specifications", y = NULL) +
  theme_minimal(base_size = 10) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_line(colour = "grey94"),
        legend.position = "top", legend.justification = "left",
        strip.placement = "outside", strip.text.y.left = element_text(angle = 0, face = "bold", size = 8),
        plot.subtitle = element_text(size = 8.5))

fig <- free(pA) / pB + plot_layout(heights = c(1, 1.5))
ggsave(out_path("summary_figure.png"), fig, width = 8.5, height = 10, dpi = 300, bg = "white")
message("Wrote ", out_path("summary_figure.png"))

# --- Figure 1: panel A alone ----------------------------------------------------------
# Jamie, 2026-12-03: "I think 02_summary_figure.png will be the first figure, but only the top panel"
fig1 <- pA + labs(title = "Stress and volume across 576 specifications per region") +
  scale_x_continuous(breaks = seq(-.2, 0, .1), minor_breaks = NULL) +
  theme(panel.spacing.x = unit(2.5, "lines"))
# Renamed 2026-12-03: no longer Figure 1 (spec curves took Figures 1-2); number open.
ggsave(out_path("summary_top_panel_specifications.png"), fig1, width = 8.5, height = 4.2, dpi = 300, bg = "white")
