# 26: ten specification-curve variants, amygdala only (576 specs, common sample).
# Jamie, 2026-12-03: "Can you make some variations of spec curves? Like maybe 10 for just
# the amygdala... and then I will figure out which one I like". Run from project root.
source("analysis/variants/vhelpers.R")
F <- "A_speccurve_amygdala"
grey_ns <- "grey70"; red <- "#c0392b"
perm <- rd("permutation_test_summary.csv") %>% filter(region == "Amygdala")
nb <- as.numeric(strsplit(perm$null_median_pr_95, " to ")[[1]])

hl <- c(none = "None", eTIV_cov = "eTIV covariate", BrainSegVol_cov = "BrainSegVol covariate",
        TotalGrayVol_cov = "TotalGrayVol covariate", proportion = "Proportion of eTIV", residual = "Residual on eTIV")
a <- core %>% filter(region == "Amygdala") %>% arrange(partial_r) %>%
  mutate(rank = row_number(), sig = factor(ifelse(p < .05, "p < .05", "p ≥ .05"), c("p < .05", "p ≥ .05")),
         head_l = factor(hl[head], hl), side = factor(side, c("Left", "Right", "Total")))
stopifnot(nrow(a) == 576, !anyNA(a$head_l))
yn <- function(x, on, off) ifelse(x, on, off)
dash <- a %>% transmute(rank, sig, partial_r,
  `ROI` = as.character(side), `Head size` = as.character(head_l),
  `CAT12 QC` = yn(cat12, "Included", "Not included"), `Race` = yn(race, "Included", "Not included"),
  `Parental education` = yn(parent_educ, "Included", "Not included"),
  `Diagnostic group` = yn(clinical, "Included", "Not included"),
  `Stress score` = ifelse(transform == "raw", "Raw", "Winsorized 95th")) %>%
  pivot_longer(-c(rank, sig, partial_r), names_to = "fork", values_to = "level")
forks <- c("ROI", "Head size", "Stress score", "Diagnostic group", "Parental education", "Race", "CAT12 QC")
lvl_order <- c("Left", "Right", "Total", hl, "Raw", "Winsorized 95th", "Included", "Not included")
dash <- dash %>% mutate(fork = factor(fork, forks), level = factor(level, rev(unique(lvl_order))))
med <- median(a$partial_r); pct <- 100 * mean(a$p < .05)
sub0 <- sprintf("576 specifications, ranked. Median r = %.2f; %.0f%% p < .05; permutation p (median) = %.3f.", med, pct, perm$p_median_pr)
xr <- scale_x_continuous(expand = expansion(add = 4))
hz <- function() list(geom_hline(yintercept = 0, colour = "grey45", linewidth = .35),
                      geom_hline(yintercept = -r_crit, colour = "grey45", linetype = "22", linewidth = .35))
dtheme <- function(b = 9) th(b) + theme(strip.text.y.left = element_text(angle = 0, hjust = 1, face = "bold"),
  strip.placement = "outside", axis.text.x = element_blank(), panel.grid = element_blank(),
  panel.spacing.y = unit(.25, "lines"), legend.position = "none")
dashboard <- function(colour_by = "sig", b = 8.5, size = .5) {
  aes_c <- if (colour_by == "sig") aes(colour = sig) else aes(colour = .data[[colour_by]])
  ggplot(dash, aes(rank, level)) + geom_point(aes_c, shape = 124, size = size * 4) +
    facet_grid(fork ~ ., scales = "free_y", space = "free_y", switch = "y") + xr +
    labs(x = "Specification rank (most negative left)", y = NULL) + dtheme(b) +
    theme(axis.title.x = element_text(size = b))
}
sc <- scale_colour_manual(values = c(`p < .05` = red, `p ≥ .05` = grey_ns), name = NULL)

# v1 classic: points + CIs, sig colour, dashboard of ticks
p1 <- ggplot(a, aes(rank, partial_r, colour = sig)) + hz() +
  geom_linerange(aes(ymin = pr_ci_low, ymax = pr_ci_high), linewidth = .25, alpha = .5) + geom_point(size = .8) +
  sc + xr + labs(title = "Amygdala: specification curve", subtitle = sub0, x = NULL, y = "Partial r (95% CI)") + th(10) +
  theme(axis.text.x = element_blank(), panel.grid.major.x = element_blank())
vsave(p1 / (dashboard() + sc) + plot_layout(heights = c(1, 1.3)), F, 1, "classic", w = 9, h = 8)

# v2 points only, coloured by ROI side; dashboard ticks coloured by ROI too
sidec <- c(Left = "#257de0", Right = "#6a4ce2", Total = "grey25")
a2 <- a; dash2 <- dash %>% left_join(a %>% select(rank, side), by = "rank")
p2 <- ggplot(a2, aes(rank, partial_r, colour = side)) + hz() + geom_point(size = 1) +
  scale_colour_manual(values = sidec, name = NULL) + xr +
  labs(title = "Amygdala: specification curve by hemisphere", subtitle = "The left amygdala fills the strong end of the curve; the right fills the weak end.",
       x = NULL, y = "Partial r") + th(10) + theme(axis.text.x = element_blank(), panel.grid.major.x = element_blank())
d2 <- ggplot(dash2, aes(rank, level, colour = side)) + geom_point(shape = 124, size = 2) +
  facet_grid(fork ~ ., scales = "free_y", space = "free_y", switch = "y") + xr +
  scale_colour_manual(values = sidec) + labs(x = "Specification rank", y = NULL) + dtheme(8.5)
vsave(p2 / d2 + plot_layout(heights = c(1, 1.3)), F, 2, "by_hemisphere", w = 9, h = 8)

# v3 CI ribbon + line; dashboard as filled tiles
p3 <- ggplot(a, aes(rank, partial_r)) + hz() +
  geom_ribbon(aes(ymin = pr_ci_low, ymax = pr_ci_high), fill = "#257de0", alpha = .18) +
  geom_line(colour = "#257de0", linewidth = .8) +
  geom_rug(data = filter(a, p < .05), sides = "b", colour = red, length = unit(.025, "npc"), linewidth = .15, alpha = .6) +
  xr + labs(title = "Amygdala: specification curve", subtitle = paste(sub0, "Red ticks = p < .05."), x = NULL, y = "Partial r (95% CI)") +
  th(10) + theme(axis.text.x = element_blank(), panel.grid.major.x = element_blank())
d3 <- ggplot(dash, aes(rank, level, fill = sig)) + geom_tile(height = .8) +
  facet_grid(fork ~ ., scales = "free_y", space = "free_y", switch = "y") + xr +
  scale_fill_manual(values = c(`p < .05` = red, `p ≥ .05` = "grey80")) + labs(x = "Specification rank", y = NULL) + dtheme(8.5)
vsave(p3 / d3 + plot_layout(heights = c(1, 1.3)), F, 3, "ribbon_tiles", w = 9, h = 8)

# v4 one curve per ROI, side by side
a4 <- a %>% group_by(side) %>% arrange(partial_r, .by_group = TRUE) %>% mutate(rk = row_number()) %>% ungroup()
m4 <- a4 %>% group_by(side) %>% summarise(m = median(partial_r), pct = 100 * mean(p < .05))
p4 <- ggplot(a4, aes(rk, partial_r, colour = sig)) + hz() +
  geom_linerange(aes(ymin = pr_ci_low, ymax = pr_ci_high), linewidth = .3, alpha = .45) + geom_point(size = .9) +
  geom_text(data = m4, aes(x = 96, y = .1, label = sprintf("median %.2f, %.0f%% p < .05", m, pct)), inherit.aes = FALSE, size = 3, colour = "grey20") +
  sc + facet_wrap(~ side) + labs(title = "Amygdala: one curve per ROI", subtitle = "192 specifications each.", x = "Rank within ROI", y = "Partial r (95% CI)") + th(10)
vsave(p4, F, 4, "per_roi", w = 10, h = 4.6)

# v5 curve with permutation band for the median; no dashboard
p5 <- ggplot(a, aes(rank, partial_r)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = nb[1], ymax = nb[2], fill = "grey90") +
  annotate("text", x = 570, y = nb[2] - .005, label = "95% permutation null\nfor the median", hjust = 1, vjust = 1, size = 3, colour = "grey35") +
  geom_hline(yintercept = 0, colour = "grey45", linewidth = .35) + geom_hline(yintercept = med, colour = "grey15", linewidth = .6) +
  annotate("text", x = 10, y = med - .012, label = sprintf("observed median %.3f", med), hjust = 0, size = 3.2, colour = "grey15") +
  geom_point(aes(colour = sig), size = 1) + sc +
  labs(title = "Amygdala: specification curve against the null", subtitle = sub0, x = "Specification rank", y = "Partial r") + th(10)
vsave(p5, F, 5, "with_null_band", w = 8, h = 4.8)

# v6 curve + dashboard with a right-hand bar: % significant per fork level
pctl <- dash %>% group_by(fork, level) %>% summarise(pct = 100 * mean(sig == "p < .05"), .groups = "drop")
d6b <- ggplot(pctl, aes(pct, level)) + geom_col(fill = red, width = .6) +
  geom_text(aes(label = sprintf("%.0f%%", pct)), hjust = -.15, size = 2.6, colour = "grey20") +
  facet_grid(fork ~ ., scales = "free_y", space = "free_y") + scale_x_continuous(limits = c(0, 115), breaks = c(0, 50, 100)) +
  labs(x = "% p < .05", y = NULL) + th(8.5) + theme(axis.text.y = element_blank(), strip.text = element_blank(), panel.grid = element_blank(), panel.spacing.y = unit(.25, "lines"))
top6 <- p1 + labs(title = "Amygdala: specification curve, with % significant per choice")
vsave(top6 + plot_spacer() + (dashboard() + sc) + d6b + plot_layout(ncol = 2, widths = c(4, 1), heights = c(1, 1.3)), F, 6, "pct_sig_margin", w = 10.5, h = 8)

# v7 histogram of the 576 estimates + median r by fork level
p7a <- ggplot(a, aes(partial_r, fill = sig)) + geom_histogram(binwidth = .01, boundary = 0, colour = "white", linewidth = .2) +
  geom_vline(xintercept = c(0), colour = "grey45") + geom_vline(xintercept = -r_crit, linetype = "22", colour = "grey45") +
  scale_fill_manual(values = c(`p < .05` = red, `p ≥ .05` = "grey75"), name = NULL) +
  labs(title = "A. Distribution of 576 estimates", x = "Partial r", y = "Specifications") + th(10)
ml <- dash %>% group_by(fork, level) %>% summarise(m = median(partial_r), .groups = "drop")
p7b <- ggplot(ml, aes(m, level)) + geom_vline(xintercept = med, colour = "grey60") + geom_point(size = 2.4, colour = "#257de0") +
  facet_grid(fork ~ ., scales = "free_y", space = "free_y", switch = "y") +
  labs(title = "B. Median r for each choice", subtitle = "Grey line = overall median.", x = "Median partial r", y = NULL) +
  th(9) + theme(strip.text.y.left = element_text(angle = 0, hjust = 0), strip.placement = "outside", panel.spacing.y = unit(.3, "lines"))
vsave(p7a + p7b + plot_layout(widths = c(1, 1.1)), F, 7, "histogram_by_choice", w = 11, h = 5.5)

# v8 coloured by head-size method (6 levels)
headc <- c(None = "grey60", `eTIV covariate` = "#257de0", `BrainSegVol covariate` = "#6a4ce2",
           `TotalGrayVol covariate` = "#00b894", `Proportion of eTIV` = "#f47230", `Residual on eTIV` = "grey15")
p8 <- ggplot(a, aes(rank, partial_r, colour = head_l)) + hz() + geom_point(size = 1.1) +
  scale_colour_manual(values = headc, name = NULL) + guides(colour = guide_legend(nrow = 2, override.aes = list(size = 2.5))) +
  facet_wrap(~ side, ncol = 1, strip.position = "left") +
  labs(title = "Amygdala: specification curve by head-size method", subtitle = "Overall rank; each row shows one ROI's specifications.", x = "Specification rank", y = "Partial r") +
  th(10) + theme(strip.placement = "outside", strip.text.y.left = element_text(angle = 0))
vsave(p8, F, 8, "by_headsize", w = 9, h = 6.5)

# v9 ordered by design, not by effect: ROI > head size > stress score
a9 <- a %>% arrange(side, head_l, transform, clinical, parent_educ, race, cat12) %>% mutate(pos = row_number())
lab9 <- a9 %>% group_by(side, head_l) %>% summarise(x = mean(pos), xmin = min(pos), .groups = "drop")
p9 <- ggplot(a9, aes(pos, partial_r, colour = sig)) + hz() +
  geom_vline(xintercept = lab9$xmin[-1] - .5, colour = "grey88", linewidth = .3) +
  geom_vline(xintercept = c(192.5, 384.5), colour = "grey40", linewidth = .5) +
  geom_point(size = .9) + sc +
  annotate("text", x = c(96, 288, 480), y = .08, label = c("Left", "Right", "Total"), fontface = "bold", size = 3.6) +
  scale_x_continuous(breaks = lab9$x, labels = sub(" ", "\n", lab9$head_l), expand = expansion(add = 3)) +
  labs(title = "Amygdala: estimates ordered by design", subtitle = "Grouped by ROI, then head-size method (32 specifications per block).",
       x = NULL, y = "Partial r") + th(12) + theme(axis.text.x = element_text(size = 8, lineheight = .85), panel.grid.major.x = element_blank())
vsave(p9, F, 9, "ordered_by_design", w = 14, h = 5.5)

# v10 minimal publication version: black/grey, compact dashboard
p10 <- ggplot(a, aes(rank, partial_r)) + hz() +
  geom_linerange(aes(ymin = pr_ci_low, ymax = pr_ci_high, colour = sig), linewidth = .2) +
  geom_point(aes(colour = sig), size = .55) +
  scale_colour_manual(values = c(`p < .05` = "grey5", `p ≥ .05` = "grey72"), name = NULL) +
  annotate("text", x = 8, y = .07, hjust = 0, size = 3, label = sprintf("Median r = %.2f\n%.0f%% of specifications p < .05", med, pct)) +
  xr + labs(x = NULL, y = "Partial r (95% CI)") + th(9) +
  theme(axis.text.x = element_blank(), panel.grid = element_blank(), axis.line.y = element_line(colour = "grey30"), legend.position = "none")
d10 <- dashboard(size = .45) + scale_colour_manual(values = c(`p < .05` = "grey5", `p ≥ .05` = "grey72")) + theme(text = element_text(size = 8))
vsave(p10 / d10 + plot_layout(heights = c(1, 1.4)), F, 10, "minimal_bw", w = 7.5, h = 6.8)
cat("26 done\n")
