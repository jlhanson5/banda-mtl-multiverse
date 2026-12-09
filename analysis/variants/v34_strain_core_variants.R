# 34: five variations of a core-only STRAIN figure for the main text (full heatmap -> supplement).
# Jamie, 2026-12-03: "Perhaps let's split this one into core (for the main manuscript). and then
# whole things for the supplement. But give me 5 variations. I like where this is going".
# Core = Total, Acute, Chronic stress, each as count and severity, x 6 ROIs (36 models).
# Colours as Figures 1-4: amygdala red, hippocampus orange. Correction = Benjamini-Hochberg FDR across
# all 108 expanded models per region (Jamie: "let's not worry about max T"; max-T survivors are a subset at N = 187).
# Run from the project root.
source("analysis/variants/vhelpers.R")
source("analysis/strain_expanded_figs.R")       # strain_heatmap, shade, reg_col
F <- "F_strain_core"
res  <- rd("strain_expanded_results.csv"); meas <- rd("strain_expanded_measures.csv")
cr <- res %>% filter(family == "Core") %>% mutate(
  type = factor(label, c("Total", "Acute", "Chronic")), metric = factor(metric, c("Count", "Severity")),
  side = factor(side, c("Left", "Right", "Total")), region = factor(region, names(reg_col)),
  sig = p < .05, corr = p_fdr < .05,   # Jamie: "let's not worry about max T" -> FDR only
  score = factor(paste0(type, " (", tolower(metric), ")"),
                 rev(paste0(rep(c("Total", "Acute", "Chronic"), each = 2), c(" (count)", " (severity)")))),
  fill = shade(partial_r, as.character(region)),
  ink = ifelse(partial_r < -.2 & region == "Amygdala", "white", "grey10"))
stopifnot(nrow(cr) == 36)
n_dfr <- 187 - 5 - 1                                       # stress + age, sex, puberty, eTIV
rc <- qt(.975, n_dfr) / sqrt(qt(.975, n_dfr)^2 + n_dfr)
ttl <- "Childhood stress (STRAIN core scores) and amygdala and hippocampal volume"
sub0 <- "Partial r adjusted for age, sex, puberty and eTIV. N = 187."
corr_note <- "FDR correction across all 108 expanded-STRAIN models per region."
fmt <- function(r) sprintf("%.2f", r)
thm <- th(10) + theme(plot.title = element_text(face = "bold", size = 11.5),
                      plot.subtitle = element_text(size = 9, colour = "grey30"))
cell_th <- theme(panel.grid = element_blank(), strip.background = element_rect(fill = "grey95", colour = NA),
                 strip.text = element_text(face = "bold", size = 10), axis.text.x.top = element_text(face = "bold"),
                 strip.placement = "outside")
boxes <- function(d, w1 = .92, h1 = .84, w2 = .76, h2 = .58)
  list(geom_tile(data = filter(d, sig), fill = NA, colour = "grey10", linewidth = .4, width = w1, height = h1),
       geom_tile(data = filter(d, corr), fill = NA, colour = "grey10", linewidth = .55, width = w2, height = h2))
key <- function() {   # the same two-row key as Figure 4
  k <- expand.grid(r = seq(0, -r_max, by = -.01), region = names(reg_col)) %>%
    mutate(fill = shade(r, as.character(region)), region = factor(region, rev(names(reg_col))))
  ggplot(k, aes(r, region, fill = fill)) + geom_tile(height = .8) + scale_fill_identity() +
    scale_x_reverse(breaks = c(0, -.1, -.2, -.3), labels = c("0 or above", "-.10", "-.20", "-.30 or below"), expand = c(0, 0)) +
    labs(x = "Partial r (darker = smaller volume with more stress)", y = NULL) +
    theme_minimal(base_size = 8) + theme(panel.grid = element_blank(), axis.text.y = element_text(face = "bold"))
}
with_key <- function(g, h = .09) g / (plot_spacer() + key() + plot_spacer() + plot_layout(widths = c(1, 2.2, 1))) +
  plot_layout(heights = c(1, h))

# v1: Figure 4's heatmap, core rows only
g <- ggplot(cr, aes(side, score)) + geom_tile(aes(fill = fill), colour = "white", linewidth = .6) + boxes(cr) +
  geom_text(aes(label = fmt(partial_r), colour = ink, fontface = ifelse(corr, "bold", "plain")), size = 3.2) +
  facet_wrap(~ region) + scale_fill_identity() + scale_colour_identity() + scale_x_discrete(position = "top") +
  labs(x = NULL, y = NULL, title = ttl,
       subtitle = paste0(sub0, "\nSingle box = p < .05; double box and bold = also survives FDR. ", corr_note)) +
  thm + cell_th
vsave(with_key(g, .1), F, 1, "heatmap", w = 8.5, h = 4.6)

# v2: one row per stress type; each cell split into count | severity
cr2 <- cr %>% mutate(x = as.numeric(side) + ifelse(metric == "Count", -.22, .22),
                     typ = factor(type, rev(levels(type))))
g <- ggplot(cr2, aes(x, typ)) + geom_tile(aes(fill = fill), colour = "white", linewidth = .6, width = .44) +
  geom_tile(data = filter(cr2, sig), fill = NA, colour = "grey10", linewidth = .4, width = .4, height = .84) +
  geom_tile(data = filter(cr2, corr), fill = NA, colour = "grey10", linewidth = .55, width = .32, height = .58) +
  geom_text(aes(label = fmt(partial_r), colour = ink, fontface = ifelse(corr, "bold", "plain")), size = 2.9) +
  facet_wrap(~ region) + scale_fill_identity() + scale_colour_identity() +
  scale_x_continuous(breaks = 1:3, labels = c("Left", "Right", "Total"), position = "top", expand = c(0, 0)) +
  labs(x = NULL, y = NULL, title = ttl,
       subtitle = paste0(sub0, " Each cell: count (left half) | severity (right half).\nSingle box = p < .05; double box and bold = also survives FDR. ", corr_note)) +
  thm + cell_th
vsave(with_key(g, .13), F, 2, "split_count_severity", w = 8.5, h = 3.8)

# v3: forest plot with 95% CIs (as Figures 1-2): filled = p < .05, ringed = survives correction
g <- ggplot(cr, aes(partial_r, score)) +
  geom_vline(xintercept = 0, colour = "grey45", linewidth = .35) +
  geom_vline(xintercept = -rc, colour = "grey45", linetype = "dotted", linewidth = .45) +
  geom_linerange(aes(xmin = pr_ci_low, xmax = pr_ci_high, colour = ifelse(sig, as.character(region), "ns")), linewidth = .7) +
  geom_point(data = filter(cr, corr), size = 4.6, shape = 21, fill = NA, colour = "grey10", stroke = .8) +
  geom_point(aes(fill = ifelse(sig, as.character(region), "ns")), shape = 21, size = 2.6, colour = "white", stroke = .4) +
  facet_grid(. ~ region + side, labeller = labeller(.multi_line = FALSE)) +
  scale_colour_manual(values = c(reg_col, ns = "grey65"), guide = "none") +
  scale_fill_manual(values = c(reg_col, ns = "grey65"), guide = "none") +
  scale_x_continuous(breaks = c(-.4, -.2, 0, .2), labels = c("-.4", "-.2", "0", ".2")) +
  labs(x = "Partial r (95% CI)", y = NULL, title = ttl,
       subtitle = paste0(sub0, " Dotted = approximate p = .05.\nColoured = p < .05; grey = p ≥ .05; ringed = also survives FDR. ", corr_note)) +
  thm + theme(panel.grid.major.y = element_line(colour = "grey93"), panel.spacing.x = unit(.9, "lines"),
              strip.text = element_text(size = 9))
vsave(g, F, 3, "forest_ci", w = 10.5, h = 3.8)

# v4: transposed heatmap, ROIs as rows (grouped by region), scores as columns
cr4 <- cr %>% mutate(col = factor(paste0(type, "\n", tolower(metric)),
                                  paste0(rep(c("Total", "Acute", "Chronic"), each = 2), "\n", c("count", "severity"))),
                     roi = factor(side, rev(levels(side))))
g <- ggplot(cr4, aes(col, roi)) + geom_tile(aes(fill = fill), colour = "white", linewidth = .6) + boxes(cr4) +
  geom_text(aes(label = fmt(partial_r), colour = ink, fontface = ifelse(corr, "bold", "plain")), size = 3.2) +
  facet_grid(region ~ ., switch = "y") + scale_fill_identity() + scale_colour_identity() +
  scale_x_discrete(position = "top") +
  labs(x = NULL, y = NULL, title = ttl,
       subtitle = paste0(sub0, "\nSingle box = p < .05; double box and bold = also survives FDR. ", corr_note)) +
  thm + cell_th + theme(strip.placement = "outside", strip.text.y.left = element_text(angle = 0, face = "bold"))
vsave(with_key(g, .12), F, 4, "rois_as_rows", w = 9, h = 4.4)

# v5: bars with 95% CIs, grouped by stress type; bar in the region colour when p < .05
cr5 <- cr %>% mutate(lab = substr(as.character(side), 1, 1))
g <- ggplot(cr5, aes(interaction(side, type, sep = " "), partial_r)) +
  geom_hline(yintercept = 0, colour = "grey45", linewidth = .35) +
  geom_hline(yintercept = -rc, colour = "grey45", linetype = "dotted", linewidth = .45) +
  geom_col(aes(fill = ifelse(sig, as.character(region), "ns"), colour = corr, linewidth = corr), width = .78) +
  geom_errorbar(aes(ymin = pr_ci_low, ymax = pr_ci_high), width = .25, linewidth = .35, colour = "grey30") +
  geom_text(aes(y = .12, label = lab), size = 2.6, colour = "grey30") +
  facet_grid(metric ~ region) +
  scale_fill_manual(values = c(reg_col, ns = "grey75"), guide = "none") +
  scale_colour_manual(values = c(`TRUE` = "grey10", `FALSE` = NA), guide = "none") +
  scale_linewidth_manual(values = c(`TRUE` = .6, `FALSE` = 0), guide = "none") +
  scale_x_discrete(labels = function(x) ifelse(grepl("^Right", x), sub("^Right ", "", x), "")) +
  scale_y_continuous(breaks = c(-.4, -.2, 0), labels = c("-.4", "-.2", "0"), limits = c(-.4, .14)) +
  labs(x = NULL, y = "Partial r (95% CI)", title = ttl,
       subtitle = paste0(sub0, " L / R / T = left, right, total. Dotted = approximate p = .05.\nColoured = p < .05; grey = p ≥ .05; outlined = also survives FDR. ", corr_note)) +
  thm + theme(panel.grid.major.x = element_blank(), axis.ticks.x = element_blank(), strip.text.y = element_text(angle = 0))
vsave(g, F, 5, "bars_ci", w = 9.5, h = 5.2)
cat("34 done\n")
