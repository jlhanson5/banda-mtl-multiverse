# 31_figure_187_vs_197.R — primary multiverse at N = 187 (complete case) against N = 197 (covariates
# imputed, m = 20, Rubin's rules), specification by specification, one panel per ROI.
# Jamie, 2026-12-03: "do the 187 v. 197 comparisons for each ROI, as a new figure".
# Drawn from saved CSVs (no refitting, no permutations). Run from the project root.
suppressPackageStartupMessages({ library(dplyr); library(ggplot2) })
source("analysis/helpers/paths.R"); rd <- function(f) read.csv(out_path(f))
reg_col <- c(Amygdala = "#c0392b", Hippocampus = "#f47230")
f2 <- function(x) sub("^(-?)0\\.", "\\1.", sprintf("%.2f", x))
fp <- function(p) ifelse(p < .001, "< .001", paste0("= ", sub("^0", "", sprintf("%.3f", p))))
keys <- c("spec_id", "roi", "head", "cat12", "race", "parent_educ", "puberty", "clinical", "transform", "region", "side")
cc <- rd("core_multiverse_results.csv") %>% filter(sample == "common", primary) %>% select(all_of(keys), r187 = partial_r, p187 = p)
mi <- rd("primary_imputed_results.csv") %>% select(all_of(keys), r197 = partial_r, p197 = p)
d <- inner_join(cc, mi, by = keys)
stopifnot(nrow(cc) == 1152, nrow(mi) == 1152, nrow(d) == 1152)
d <- d %>% mutate(side = factor(side, c("Left", "Right", "Total")),
  agree = case_when(p187 < .05 & p197 < .05 ~ "p < .05 in both", p187 < .05 ~ "p < .05 at N = 187 only",
                    p197 < .05 ~ "p < .05 at N = 197 only", TRUE ~ "p ≥ .05 in both"),
  key = ifelse(agree == "p < .05 in both", region, ifelse(agree == "p ≥ .05 in both", "ns", agree)))
ps <- bind_rows(rd("permutation_by_roi_summary.csv") %>% mutate(s = "187"),
                rd("permutation_imputed_by_roi_summary.csv") %>% mutate(s = "197")) %>%
  select(region, side, s, median_pr, n_sig_neg, p_median_pr) %>%
  tidyr::pivot_wider(names_from = s, values_from = c(median_pr, n_sig_neg, p_median_pr))
lab <- d %>% group_by(region, side) %>% summarise(flip = sum((p187 < .05) != (p197 < .05)), maxd = max(abs(r197 - r187)), .groups = "drop") %>%
  left_join(ps, by = c("region", "side")) %>% mutate(side = factor(side, levels(d$side)), lab = paste0(
    "N = 187 \u2192 197\n",
    "median r: ", f2(median_pr_187), " \u2192 ", f2(median_pr_197), "\n",
    "p < .05: ", n_sig_neg_187, " \u2192 ", n_sig_neg_197, " of 192\n",
    "perm p: ", sub("^= ", "", fp(p_median_pr_187)), " \u2192 ", sub("^= ", "", fp(p_median_pr_197)), "\n",
    flip, " verdicts change; max shift in r ", f2(maxd)))
stopifnot(nrow(lab) == 6)
dfr <- 187 - 9; rc <- qt(.975, dfr) / sqrt(qt(.975, dfr)^2 + dfr)
lim <- c(floor(min(d$r187, d$r197) * 20) / 20, max(.02, ceiling(max(d$r187, d$r197) * 20) / 20))
pal <- c(reg_col, `p < .05 at N = 187 only` = "grey20", `p < .05 at N = 197 only` = "#7a7a7a", ns = "grey75")
g <- ggplot(d, aes(r187, r197)) +
  annotate("rect", xmin = -Inf, xmax = -rc, ymin = -Inf, ymax = -rc, fill = "grey94") +
  geom_abline(slope = 1, intercept = 0, colour = "grey45", linewidth = .35) +
  geom_vline(xintercept = -rc, colour = "grey55", linetype = "dotted", linewidth = .4) +
  geom_hline(yintercept = -rc, colour = "grey55", linetype = "dotted", linewidth = .4) +
  geom_point(aes(colour = key, shape = key), size = 1.3, alpha = .85) +
  geom_label(data = lab, aes(x = lim[1] + .005, y = lim[2] - .005, label = lab), hjust = 0, vjust = 1, size = 2.4,
             lineheight = .95, linewidth = 0, fill = alpha("white", .85), colour = "grey15", inherit.aes = FALSE) +
  facet_grid(region ~ side) + coord_equal(xlim = lim, ylim = lim) +
  scale_colour_manual(values = pal, breaks = c("Amygdala", "Hippocampus", "p < .05 at N = 187 only", "p < .05 at N = 197 only", "ns"),
                      labels = c("p < .05 in both (amygdala)", "p < .05 in both (hippocampus)", "p < .05 at N = 187 only",
                                 "p < .05 at N = 197 only", "p ≥ .05 in both"), name = NULL) +
  scale_shape_manual(values = c(Amygdala = 16, Hippocampus = 16, `p < .05 at N = 187 only` = 4, `p < .05 at N = 197 only` = 3, ns = 16),
                     breaks = c("Amygdala", "Hippocampus", "p < .05 at N = 187 only", "p < .05 at N = 197 only", "ns"),
                     labels = c("p < .05 in both (amygdala)", "p < .05 in both (hippocampus)", "p < .05 at N = 187 only",
                                "p < .05 at N = 197 only", "p ≥ .05 in both"), name = NULL) +
  scale_x_continuous(breaks = c(-.3, -.2, -.1, 0), labels = c("-.3", "-.2", "-.1", "0")) +
  scale_y_continuous(breaks = c(-.3, -.2, -.1, 0), labels = c("-.3", "-.2", "-.1", "0")) +
  labs(x = "Partial r, complete case (N = 187)", y = "Partial r, covariates imputed (N = 197)",
       title = "Complete-case (N = 187) vs imputed (N = 197) results for each region of interest",
       subtitle = paste0("Each point: one of the 192 primary specifications for that ROI. Solid diagonal = identical results.\n",
                         "Dotted = approximate p = .05; shaded corner = p < .05 in both. Imputed: race, parental education and puberty for 10 participants (m = 20, Rubin's rules).")) +
  theme_minimal(base_size = 10) +
  theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold", size = 11.5),
        plot.subtitle = element_text(size = 9, colour = "grey30"), strip.text = element_text(face = "bold", size = 10),
        strip.text.y = element_text(angle = 0), legend.position = "bottom", panel.spacing = unit(.8, "lines")) +
  guides(colour = guide_legend(nrow = 1, override.aes = list(size = 2.2, alpha = 1)))
ggsave(out_path("figure_187_vs_197_by_roi.png"), g, width = 10, height = 7.6, dpi = 300, bg = "white")
print(as.data.frame(select(lab, region, side, flip, maxd, starts_with("median"), starts_with("n_sig"))), digits = 3)
cat("40 done\n")
