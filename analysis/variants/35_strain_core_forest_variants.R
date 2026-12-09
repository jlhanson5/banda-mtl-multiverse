# 35: variations on the core-STRAIN forest plot (34 v3). Jamie, 2026-12-03: "I think #3 of 5.
# Can you make a few different variations of this one". Same data and marks as 34 v3:
# region colour = p < .05, grey = p >= .05, ring = also survives FDR (across all 108 models per
# region; "let's not worry about max T"), dotted = approximate p = .05. Run from the project root.
source("analysis/variants/vhelpers.R")
source("analysis/strain_expanded_figs.R")       # reg_col
F <- "G_strain_core_forest"
cr <- rd("strain_expanded_results.csv") %>% filter(family == "Core") %>% mutate(
  type = factor(label, c("Total", "Acute", "Chronic")), metric = factor(metric, c("Count", "Severity")),
  side = factor(side, c("Left", "Right", "Total")), region = factor(region, names(reg_col)),
  sig = p < .05, corr = p_fdr < .05, key = ifelse(sig, as.character(region), "ns"),
  score = factor(paste0(type, " (", tolower(metric), ")"),
                 rev(paste0(rep(c("Total", "Acute", "Chronic"), each = 2), c(" (count)", " (severity)")))))
stopifnot(nrow(cr) == 36)
n_dfr <- 187 - 5 - 1
rc <- qt(.975, n_dfr) / sqrt(qt(.975, n_dfr)^2 + n_dfr)
ttl  <- "Childhood stress (STRAIN core scores) and amygdala and hippocampal volume"
sub0 <- "Partial r with 95% CI, adjusted for age, sex, puberty and eTIV. N = 187. Dotted = approximate p = .05."
marks <- "Coloured = p < .05; grey = p ≥ .05; ringed = also survives FDR (across all 108 expanded-STRAIN models per region)."
pal <- c(reg_col, ns = "grey65")
xs <- scale_x_continuous(breaks = c(-.4, -.2, 0, .2), labels = c("-.4", "-.2", "0", ".2"))
refs <- list(geom_vline(xintercept = 0, colour = "grey45", linewidth = .35),
             geom_vline(xintercept = -rc, colour = "grey45", linetype = "dotted", linewidth = .45))
thm <- th(10) + theme(plot.title = element_text(face = "bold", size = 11.5),
                      plot.subtitle = element_text(size = 9, colour = "grey30"),
                      panel.grid.major.y = element_line(colour = "grey93"), strip.text = element_text(size = 9.5))
# point layers. d must have numeric y position yy and a shape column shp (mapped; legend optional).
pts <- function(size = 2.6) list(
  geom_linerange(aes(y = yy, xmin = pr_ci_low, xmax = pr_ci_high, colour = key), linewidth = .7),
  geom_point(data = function(d) filter(d, corr), aes(y = yy, shape = shp), size = size + 2, fill = NA,
             colour = "grey10", stroke = .8),
  geom_point(aes(y = yy, fill = key, shape = shp), size = size, colour = "white", stroke = .4),
  scale_colour_manual(values = pal, guide = "none"), scale_fill_manual(values = pal, guide = "none"))
shape_leg <- function(vals, name) list(scale_shape_manual(values = vals, breaks = names(vals), name = name),
  guides(shape = guide_legend(override.aes = list(fill = "grey40", colour = "white", size = 3, stroke = .4))))
no_shape <- scale_shape_manual(values = c(all = 21), guide = "none")
ys <- function(levs) scale_y_continuous(breaks = seq_along(levs), labels = levs, expand = expansion(add = .6))
# base data: y = score (top to bottom), one shape
d1 <- cr %>% mutate(yy = as.numeric(score), shp = "all")
sl <- levels(cr$score)

# g1: regions stacked (2 rows x 3 sides): narrower, easier to compare left / right / total
g <- ggplot(d1, aes(partial_r)) + refs + pts() + no_shape + ys(sl) + facet_grid(region ~ side) + xs +
  labs(x = "Partial r (95% CI)", y = NULL, title = ttl, subtitle = paste0(sub0, "\n", marks)) +
  thm + theme(strip.text.y = element_text(angle = 0, face = "bold"), panel.spacing = unit(.9, "lines"))
vsave(g, F, 1, "regions_stacked", w = 9, h = 6)

# g2: one panel per region; left / right / total side by side within each score (shape = side)
d2 <- cr %>% mutate(yy = as.numeric(score) + c(.25, 0, -.25)[as.numeric(side)], shp = side)
g <- ggplot(d2, aes(partial_r)) + refs + pts(2.3) + facet_wrap(~ region) + xs + ys(sl) +
  shape_leg(c(Left = 21, Right = 24, Total = 22), "ROI") +
  labs(x = "Partial r (95% CI)", y = NULL, title = ttl, subtitle = paste0(sub0, "\n", marks)) +
  thm + theme(legend.position = "top", panel.spacing = unit(1.2, "lines"))
vsave(g, F, 2, "one_panel_per_region", w = 9, h = 6.2)

# g3: as 34 v3, but count and severity paired on one row per stress type (shape = measure)
tl <- rev(levels(cr$type))
d3 <- cr %>% mutate(yy = match(as.character(type), tl) + ifelse(metric == "Count", .15, -.15), shp = metric)
g <- ggplot(d3, aes(partial_r)) + refs + pts() + ys(tl) +
  facet_grid(. ~ region + side, labeller = labeller(.multi_line = FALSE)) + xs +
  shape_leg(c(Count = 21, Severity = 23), "STRAIN score") +
  labs(x = "Partial r (95% CI)", y = NULL, title = ttl, subtitle = paste0(sub0, "\n", marks)) +
  thm + theme(legend.position = "top", panel.spacing.x = unit(.9, "lines"))
vsave(g, F, 3, "count_severity_paired", w = 10.5, h = 3.8)

# g4: g1 with the partial r printed beside each estimate
g <- ggplot(d1, aes(partial_r)) + refs + pts() + no_shape + ys(sl) +
  geom_text(aes(x = .27, y = yy, label = sprintf("%.2f", partial_r), fontface = ifelse(corr, "bold", "plain")),
            hjust = 1, size = 2.9, colour = "grey20") +
  facet_grid(region ~ side) +
  scale_x_continuous(breaks = c(-.4, -.2, 0, .2), labels = c("-.4", "-.2", "0", ".2"), limits = c(-.42, .28)) +
  labs(x = "Partial r (95% CI)", y = NULL, title = ttl,
       subtitle = paste0(sub0, " Numbers = partial r (bold = survives FDR).\n", marks)) +
  thm + theme(strip.text.y = element_text(angle = 0, face = "bold"), panel.spacing = unit(.9, "lines"))
vsave(g, F, 4, "stacked_with_values", w = 9.5, h = 6)

# g5: stress type as rows of panels, region as columns; ROI on the y axis, count / severity paired
rl <- rev(levels(cr$side))
d5 <- cr %>% mutate(yy = match(as.character(side), rl) + ifelse(metric == "Count", .15, -.15), shp = metric)
g <- ggplot(d5, aes(partial_r)) + refs + pts() + ys(rl) +
  facet_grid(type ~ region) + xs + shape_leg(c(Count = 21, Severity = 23), "STRAIN score") +
  labs(x = "Partial r (95% CI)", y = NULL, title = ttl, subtitle = paste0(sub0, "\n", marks)) +
  thm + theme(legend.position = "top", strip.text.y = element_text(angle = 0, face = "bold"),
              panel.spacing = unit(.9, "lines"))
vsave(g, F, 5, "stress_type_rows", w = 8.5, h = 6.2)
cat("35 done\n")
