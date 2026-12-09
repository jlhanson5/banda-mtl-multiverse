# 47: variations on the tail-alternatives BOXPLOT itself (supplement figure 3).
# Jamie, 2026-12-03: "No, I want to just have variations of the boxplot".
# Same data: tail_alternatives_results.csv, 8 methods x 288 specs per region, N = 187. Run from the project root.
suppressPackageStartupMessages({ library(dplyr); library(ggplot2) })
o <- "output"; rd <- function(f) read.csv(file.path(o, f))
out <- "figures_review/3_variants"; F <- "M_box"
vs <- function(g, k, nm, w = 9, h = 5.4) ggsave(file.path(out, sprintf("%s_%02d_%s.png", F, k, nm)), g, width = w, height = h, dpi = 200, bg = "white")
reg_col <- c(Amygdala = "#c0392b", Hippocampus = "#f47230")
alts <- c("raw", "winsor95", "winsor90", "log", "rankit", "tertile", "quintile", "top20")
lab <- c(raw = "Raw (reference)", winsor95 = "Winsorized 95th", winsor90 = "Winsorized 90th", log = "log(x + 1)",
         rankit = "Rank-based normal", tertile = "Tertiles (trend)", quintile = "Quintiles (trend)", top20 = "Top 20% vs rest")
grp <- c(raw = "Reference", winsor95 = "Cap the tail", winsor90 = "Cap the tail", log = "Compress the tail",
         rankit = "Compress the tail", tertile = "Group stress", quintile = "Group stress", top20 = "Group stress")
ta <- rd("tail_alternatives_results.csv") %>%
  mutate(y = factor(lab[stress_version], rev(lab[alts])), x = factor(lab[stress_version], lab[alts]), ref = stress_version == "raw",
         grp = factor(grp[stress_version], c("Reference", "Cap the tail", "Compress the tail", "Group stress")),
         region = factor(region, names(reg_col)), side = factor(side, c("Left", "Right", "Total")))
stopifnot(all(count(ta, region, stress_version)$n == 288))
pc <- ta %>% group_by(region, y, x, grp, ref) %>% summarise(pct = 100 * mean(p < .05), md = median(partial_r), .groups = "drop")
dfr <- 187 - 9; rc <- qt(.975, dfr) / sqrt(qt(.975, dfr)^2 + dfr)
ttl <- "Handling the high-stress tail without dropping participants"
sub0 <- "Each box: 288 specifications (ROI × head size × covariates × diagnostic group). N = 187."
th <- theme_minimal(base_size = 10) + theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold", size = 11.5),
  plot.subtitle = element_text(size = 9, colour = "grey30"), strip.text = element_text(face = "bold", size = 10), legend.position = "top")
vref <- list(geom_vline(xintercept = 0, colour = "grey45", linewidth = .35), geom_vline(xintercept = -rc, colour = "grey55", linetype = "dotted", linewidth = .45))
xs <- scale_x_continuous(breaks = c(-.2, -.1, 0), labels = c("-.2", "-.1", "0"))
fc <- scale_fill_manual(values = reg_col, guide = "none"); cc <- scale_colour_manual(values = reg_col, guide = "none")

# 01: plain: white boxes, region-colour outlines, raw filled, outliers shown
g <- ggplot(ta, aes(partial_r, y)) + vref +
  geom_boxplot(aes(colour = region, fill = region, alpha = ref), width = .6, linewidth = .5, outlier.size = .6, outlier.alpha = .6) +
  facet_wrap(~ region) + fc + cc + scale_alpha_manual(values = c(`TRUE` = .6, `FALSE` = 0), guide = "none") + xs +
  labs(x = "Partial r (stress, volume)", y = NULL, title = ttl, subtitle = paste0(sub0, "\nFilled = raw stress (reference). Dotted = approximate p = .05.")) +
  th + theme(panel.grid.major.y = element_blank())
vs(g, 1, "plain_outlines")

# 02: boxes with every specification as a jittered point behind
g <- ggplot(ta, aes(partial_r, y)) + vref +
  geom_jitter(aes(colour = region), height = .2, size = .35, alpha = .25) +
  geom_boxplot(aes(colour = region, fill = region, alpha = ref), width = .55, linewidth = .5, outlier.shape = NA) +
  facet_wrap(~ region) + fc + cc + scale_alpha_manual(values = c(`TRUE` = .55, `FALSE` = .12), guide = "none") + xs +
  labs(x = "Partial r (stress, volume)", y = NULL, title = ttl, subtitle = paste0(sub0, "\nDots = specifications. Darker = raw stress. Dotted = approximate p = .05.")) +
  th + theme(panel.grid.major.y = element_blank())
vs(g, 2, "with_points")

# 03: grouped by kind of fix (facet rows), % p < .05 printed in the box's row
g <- ggplot(ta, aes(partial_r, y)) + vref +
  geom_boxplot(aes(colour = region, fill = region, alpha = ref), width = .6, linewidth = .45, outlier.size = .5) +
  geom_text(data = pc, aes(x = .06, label = sprintf("%.0f%%", pct)), hjust = 1, size = 2.8, colour = "grey25") +
  facet_grid(grp ~ region, scales = "free_y", space = "free_y") + fc + cc +
  scale_alpha_manual(values = c(`TRUE` = .6, `FALSE` = .18), guide = "none") +
  scale_x_continuous(breaks = c(-.2, -.1, 0), labels = c("-.2", "-.1", "0"), limits = c(NA, .065)) +
  labs(x = "Partial r (stress, volume)", y = NULL, title = ttl, subtitle = paste0(sub0, "\nRight: % with p < .05. Darker = raw stress.")) +
  th + theme(panel.grid.major.y = element_blank(), strip.text.y = element_text(angle = 0, hjust = 0, size = 8.5, colour = "grey30"))
vs(g, 3, "grouped_by_fix", h = 5.8)

# 04: vertical boxes, methods along x
g <- ggplot(ta, aes(x, partial_r)) +
  geom_hline(yintercept = 0, colour = "grey45", linewidth = .35) + geom_hline(yintercept = -rc, colour = "grey55", linetype = "dotted") +
  geom_boxplot(aes(colour = region, fill = region, alpha = ref), width = .6, linewidth = .45, outlier.size = .5) +
  geom_text(data = pc, aes(y = .04, label = sprintf("%.0f%%", pct)), size = 2.7, colour = "grey25") +
  facet_wrap(~ region, ncol = 1) + fc + cc + scale_alpha_manual(values = c(`TRUE` = .6, `FALSE` = .18), guide = "none") +
  scale_y_continuous(breaks = c(-.2, -.1, 0), labels = c("-.2", "-.1", "0")) +
  labs(x = NULL, y = "Partial r (stress, volume)", title = ttl, subtitle = paste0(sub0, "\nTop: % with p < .05. Darker = raw stress. Dotted = approximate p = .05.")) +
  th + theme(panel.grid.major.x = element_blank(), axis.text.x = element_text(size = 8.5))
vs(g, 4, "vertical", w = 9, h = 7)

# 05: both regions in one panel, boxes side by side per method
g <- ggplot(ta, aes(partial_r, y)) + vref +
  geom_boxplot(aes(colour = region, fill = region), alpha = .3, width = .7, linewidth = .45, outlier.size = .4, position = position_dodge(.8)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = 7.5, ymax = 8.5, fill = "grey40", alpha = .07) +
  scale_fill_manual(values = reg_col, name = NULL) + scale_colour_manual(values = reg_col, name = NULL) + xs +
  labs(x = "Partial r (stress, volume)", y = NULL, title = ttl, subtitle = paste0(sub0, "\nShaded row = raw stress. Dotted = approximate p = .05.")) +
  th + theme(panel.grid.major.y = element_blank())
vs(g, 5, "regions_side_by_side", w = 7.5, h = 6)

# 06: split by ROI side (left / right / total dodged) within each method
g <- ggplot(ta, aes(partial_r, y)) + vref +
  geom_boxplot(aes(fill = interaction(side, region), colour = region), width = .75, linewidth = .35, outlier.size = .3, position = position_dodge(.85)) +
  facet_wrap(~ region) + cc +
  scale_fill_manual(values = c(Left.Amygdala = "#c0392b", Right.Amygdala = "#e3958d", Total.Amygdala = "#f4d3cf",
                               Left.Hippocampus = "#f47230", Right.Hippocampus = "#f8ad84", Total.Hippocampus = "#fde0cf"),
                    breaks = c("Left.Amygdala", "Right.Amygdala", "Total.Amygdala"), labels = c("Left", "Right", "Total"), name = "ROI (darkest = left)") +
  xs + labs(x = "Partial r (stress, volume)", y = NULL, title = ttl,
            subtitle = "Each box: 96 specifications (head size × covariates × diagnostic group) for one ROI. N = 187. Dotted = approximate p = .05.") +
  th + theme(panel.grid.major.y = element_blank())
vs(g, 6, "split_by_roi", h = 6.4)

# 07: notched boxes (notch = rough 95% CI of the median), classic axes
g <- ggplot(ta, aes(partial_r, y)) + vref +
  geom_boxplot(aes(colour = region, fill = region, alpha = ref), notch = TRUE, width = .6, linewidth = .45, outlier.size = .5) +
  facet_wrap(~ region) + fc + cc + scale_alpha_manual(values = c(`TRUE` = .6, `FALSE` = .18), guide = "none") + xs +
  labs(x = "Partial r (stress, volume)", y = NULL, title = ttl,
       subtitle = paste0(sub0, "\nNotch = rough 95% CI of the median. Darker = raw stress. Dotted = approximate p = .05.")) +
  theme_classic(base_size = 10) + theme(plot.title = element_text(face = "bold", size = 11.5), plot.subtitle = element_text(size = 9, colour = "grey30"),
                                        strip.background = element_blank(), strip.text = element_text(face = "bold", size = 10))
vs(g, 7, "notched_classic")

# 08: only raw in colour; alternatives grey with the raw median carried down as a line
rm <- pc %>% filter(ref) %>% select(region, rmd = md)
g <- ggplot(ta, aes(partial_r, y)) + vref +
  geom_vline(data = rm, aes(xintercept = rmd, colour = region), linewidth = .5, alpha = .7) +
  geom_boxplot(aes(fill = ifelse(ref, as.character(region), "alt"), colour = ifelse(ref, as.character(region), "alt2")), width = .6, linewidth = .45, outlier.size = .5) +
  geom_text(data = pc, aes(x = .06, label = sprintf("%.0f%%", pct)), hjust = 1, size = 2.8, colour = "grey25") +
  facet_wrap(~ region) +
  scale_fill_manual(values = c(reg_col, alt = "grey88"), guide = "none") + scale_colour_manual(values = c(reg_col, alt2 = "grey45"), guide = "none") +
  scale_x_continuous(breaks = c(-.2, -.1, 0), labels = c("-.2", "-.1", "0"), limits = c(NA, .065)) +
  labs(x = "Partial r (stress, volume)", y = NULL, title = ttl,
       subtitle = paste0(sub0, "\nColoured = raw stress; its median continues as the coloured line. Grey = alternatives. Right: % with p < .05. Dotted = approximate p = .05.")) +
  th + theme(panel.grid.major.y = element_blank())
vs(g, 8, "raw_colour_rest_grey", h = 5.5)

# 09: thin boxes with mean marked (diamond) and median labelled
g <- ggplot(ta, aes(partial_r, y)) + vref +
  geom_boxplot(aes(colour = region), fill = "white", width = .35, linewidth = .5, outlier.size = .4, staplewidth = .5) +
  stat_summary(aes(fill = region), fun = mean, geom = "point", shape = 23, size = 2.3, colour = "white", stroke = .4) +
  geom_text(data = pc, aes(x = md, label = sub("^(-?)0\\.", "\\1.", sprintf("%.2f", md))), vjust = -2.1, size = 2.5, colour = "grey25") +
  facet_wrap(~ region) + fc + cc + xs +
  labs(x = "Partial r (stress, volume)", y = NULL, title = ttl,
       subtitle = paste0(sub0, "\nDiamond = mean; number = median. Dotted = approximate p = .05.")) +
  th + theme(panel.grid.major.y = element_blank())
vs(g, 9, "thin_mean_median", h = 5.6)

# 10: the original layout (39), cleaner: light grid, % in a separate column, raw bold label
g <- ggplot(ta, aes(partial_r, y)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = 7.5, ymax = 8.5, fill = "grey95") + vref +
  geom_boxplot(aes(colour = region, fill = region), alpha = .35, width = .6, linewidth = .5, outlier.size = .5, outlier.alpha = .5) +
  geom_label(data = pc, aes(x = .055, label = sprintf("%.0f%%", pct)), hjust = 1, size = 2.8, label.size = 0, fill = "white", colour = "grey20") +
  facet_wrap(~ region) + fc + cc +
  scale_x_continuous(breaks = c(-.2, -.1, 0), labels = c("-.2", "-.1", "0"), limits = c(NA, .06)) +
  labs(x = "Partial r (stress, volume)", y = NULL, title = ttl, subtitle = paste0(sub0, "\nShaded row = raw stress. Right: % with p < .05. Dotted = approximate p = .05.")) +
  th + theme(panel.grid.major.y = element_blank(), axis.text.y = element_text(face = c(rep("plain", 7), "bold")))
vs(g, 10, "original_cleaned")
cat("47 done\n")
