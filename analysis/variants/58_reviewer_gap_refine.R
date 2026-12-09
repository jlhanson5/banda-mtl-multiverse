# 58: refinements of 57's picks. Jamie, 2026-12-03: "Do panel 6 for the stress measure, but make the bars more
# transparent / For CAT12, do #3, but can you make the bars more transparent / STRAIN correlations #4, but try to
# separate the two triangles a bit... so someone knows that the reports measures are two different types of
# correlations" + "for each of those, give me 5 variations". Variants only. Run from the project root.
suppressMessages(source("analysis/00_data.R"))
suppressPackageStartupMessages(library(ggplot2))
out <- "figures_review/3_variants"; o <- "output"
red <- "#c0392b"; ora <- "#f47230"; ink <- "grey15"; mute <- "grey40"
gcol <- c(Control = "grey45", Anxiety = "#2f7f8f", Depression = "#6b4c9a")
th <- theme_minimal(base_size = 11.5) + theme(panel.grid.minor = element_blank(),
  plot.title = element_text(face = "bold", size = 12.5), plot.subtitle = element_text(size = 10, colour = "grey25"),
  plot.caption = element_text(size = 8.8, colour = mute, hjust = 0), strip.text = element_text(hjust = 0, face = "bold"))
cw <- function(x, n = 120) paste(strwrap(x, n), collapse = "\n")
vs <- function(g, f, w = 10, h = 5.5) ggsave(file.path(out, f), g, width = w, height = h, dpi = 200, bg = "white")
rf <- function(r) sub("^(-?)0", "\\1", sprintf("%.2f", r))

# ---------------------------------------------------------------- stress: 57's T_06 with lighter bars
d <- data_common %>% transmute(s = stressth, g = phenotype); stopifnot(nrow(d) == 187)
w95 <- unname(quantile(d$s, .95)); ncap <- sum(d$s > w95)
sk <- mean((d$s - mean(d$s))^3) / sd(d$s)^3
kw <- kruskal.test(s ~ g, d)$p.value; stopifnot(kw < .001)
d2 <- bind_rows(mutate(d, v = s, k = "Raw (primary)"), mutate(d, v = pmin(s, w95), k = "Winsorized at the 95th percentile")) %>%
  mutate(k = factor(k, unique(k)))
med <- d2 %>% group_by(k, g) %>% summarise(m = median(v), .groups = "drop")
capS <- cw(sprintf("STRAIN Total Lifetime Stressor Severity, N = 187 (Control 59, Anxiety 69, Depression 59). Skewness %.2f. Dashed = 95th percentile (%.0f), the winsorizing cut-off; %d participants above it are set to %.0f. Groups differ: Kruskal-Wallis p < .001.",
                   sk, w95, ncap, w95), 135)
ttl <- "Lifetime stress severity in the analytic sample"; xl <- "Total lifetime stressor severity (STRAIN)"
cut <- geom_vline(xintercept = w95, colour = ink, linetype = "dashed", linewidth = .45)
sf <- scale_fill_manual(values = gcol, name = NULL); sc <- scale_colour_manual(values = gcol, name = NULL)
base <- function(sub) list(cut, facet_wrap(~ k, nrow = 1), sf, sc,
  labs(title = ttl, subtitle = sub, x = xl, y = "Participants", caption = capS), th, theme(legend.position = "top"))
hb <- function(...) geom_histogram(binwidth = 8, boundary = 0, ...)

vs(ggplot(d2, aes(v, fill = g)) + hb(alpha = .45, colour = "white", linewidth = .3) +
   base("Stacked by diagnostic group; lighter fill"), "W_stress_01_stacked_light.png")
vs(ggplot(d2, aes(v, fill = g, colour = g)) + hb(alpha = .3, linewidth = .35) +
   base("Stacked by diagnostic group; light fill with group-coloured outlines"), "W_stress_02_stacked_outline.png")
vs(ggplot(d2, aes(v, fill = g, colour = g)) + hb(alpha = .25, linewidth = .4, position = "identity") +
   base("Groups overlaid rather than stacked, so each group's own shape shows"), "W_stress_03_overlaid.png")
vs(ggplot(d2, aes(v, fill = g)) + hb(alpha = .45, colour = "white", linewidth = .3) + cut +
   geom_vline(data = med, aes(xintercept = m, colour = g), linewidth = .7) +
   facet_grid(g ~ k) + sf + sc + labs(title = ttl, subtitle = "One row per diagnostic group; solid line = group median", x = xl, y = "Participants", caption = capS) +
   th + theme(legend.position = "none", strip.text.y = element_text(angle = 0, hjust = 0, face = "bold")), "W_stress_04_grid_by_group.png", h = 7)
lab <- data.frame(k = factor(levels(d2$k)[2], levels(d2$k)), x = w95, y = Inf, t = sprintf("  %d participants\n  set to %.0f", ncap, w95))
vs(ggplot(d2, aes(v, fill = g)) + hb(alpha = .4, colour = "white", linewidth = .3) +
   geom_text(data = lab, aes(x, y, label = t), inherit.aes = FALSE, hjust = 0, vjust = 1.3, size = 3.2, colour = ink, lineheight = .9) +
   base("Stacked by diagnostic group; the winsorized panel marks how many scores were capped"), "W_stress_05_stacked_annotated.png")

# ---------------------------------------------------------------- CAT12: 57's U_03 with lighter bars
r <- read.csv(file.path(o, "core_multiverse_results.csv")) %>% filter(sample == "common", primary)
k <- c("region", "side", "head", "race", "parent_educ", "clinical", "transform")
pr <- inner_join(filter(r, !cat12) %>% select(all_of(k), r0 = partial_r, p0 = p),
                 filter(r, cat12) %>% select(all_of(k), r1 = partial_r, p1 = p), by = k)
stopifnot(nrow(pr) == 576)
pr <- pr %>% mutate(dr = r1 - r0, roi = factor(paste(side, tolower(region)), c(paste(c("Left", "Right", "Total"), "amygdala"), paste(c("Left", "Right", "Total"), "hippocampus"))))
capC <- cw(sprintf("576 pairs of specifications identical except for CAT12 image quality, N = 187. Largest change in partial r: %.4f; correlation between the two sets %.3f; %d of 576 pairs change side of p = .05.",
                   max(abs(pr$dr)), cor(pr$r0, pr$r1), sum((pr$p0 < .05) != (pr$p1 < .05))), 115)
ttlC <- "Adding CAT12 image quality barely changes the estimates"; xc <- "Change in partial r (with minus without CAT12)"
rc <- c(Amygdala = red, Hippocampus = ora)
cf <- scale_fill_manual(values = rc, name = NULL); cc <- scale_colour_manual(values = rc, name = NULL)
zero <- geom_vline(xintercept = 0, colour = ink, linewidth = .4)
cb <- function(sub) list(zero, cf, cc, labs(title = ttlC, subtitle = sub, x = xc, y = "Specification pairs", caption = capC), th)

vs(ggplot(pr, aes(dr, fill = region)) + geom_histogram(bins = 40, alpha = .45, colour = "white", linewidth = .3) +
   facet_wrap(~ region, ncol = 1) + cb("One panel per region; lighter fill") + theme(legend.position = "none"), "X_cat12_01_light.png", w = 9, h = 6)
vs(ggplot(pr, aes(dr, fill = region, colour = region)) + geom_histogram(bins = 40, alpha = .3, linewidth = .35) +
   facet_wrap(~ region, ncol = 1) + cb("One panel per region; light fill with outlines") + theme(legend.position = "none"), "X_cat12_02_outline.png", w = 9, h = 6)
vs(ggplot(pr, aes(dr, fill = region, colour = region)) + geom_histogram(bins = 40, alpha = .3, linewidth = .35, position = "identity") +
   cb("Both regions on one axis: amygdala shifts slightly toward zero, hippocampus slightly away") + theme(legend.position = "top"), "X_cat12_03_overlaid.png", w = 9, h = 5)
vs(ggplot(pr, aes(dr, fill = region)) + geom_histogram(bins = 25, alpha = .45, colour = "white", linewidth = .3) +
   facet_wrap(~ roi, nrow = 2) + cb("One panel per region of interest (96 pairs each)") + theme(legend.position = "none"), "X_cat12_04_by_roi.png", w = 10, h = 6)
mr <- median(abs(r$partial_r))
vs(ggplot(pr, aes(dr, fill = region)) + geom_histogram(binwidth = .002, boundary = 0, alpha = .45, colour = "white", linewidth = .2) +
   annotate("rect", xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf, fill = NA) + coord_cartesian(xlim = c(-mr, mr)) +
   facet_wrap(~ region, ncol = 1) +
   cb(sprintf("x-axis spans ± the median effect size (|r| = %s), so the change can be judged against the effect itself", rf(mr))) +
   theme(legend.position = "none"), "X_cat12_05_effect_scale.png", w = 9, h = 6)

# ---------------------------------------------------------------- STRAIN: 57's V_04 with the triangles pulled apart
sv <- c(stressth = "Total severity", evntth = "Event severity", diffth = "Difficulty severity",
        stressct = "Total count", evntct = "Event count", diffct = "Difficulty count")
X <- data_common[names(sv)]; stopifnot(nrow(X) == 187)
mp <- cor(X); ms <- cor(X, method = "spearman")
lo <- .7; stopifnot(min(mp, ms) > lo)
n <- length(sv)
cells <- expand.grid(i = 1:n, j = 1:n) %>%   # i = row (top to bottom), j = column
  mutate(tri = ifelse(i > j, "P", ifelse(i < j, "S", "D")), r = ifelse(tri == "P", mp[cbind(i, j)], ms[cbind(i, j)]),
         x = j, y = n + 1 - i)
capH <- cw("STRAIN lifetime summary scores, N = 187. Severity sums the rated severity of each stressor; count is the number of stressors. Events = acute; difficulties = chronic. Pearson uses the raw scores; Spearman uses their ranks, so it is not driven by the few very high scores.", 105)
ttlH <- "How the six STRAIN scores relate"
ramp <- function(r, hi) colorRampPalette(c("#f6f5f8", hi))(101)[round((r - lo) / (1 - lo) * 100) + 1]
pur <- "#3f2a6b"; tea <- "#1f5f6b"
lowpoly <- function() { s <- 1:(n - 1)   # outline of the cells below the diagonal
  st <- unlist(lapply(s, function(q) list(c(q + .5, n - q + .5), c(q + .5, n - q - .5))), recursive = FALSE)
  m <- rbind(c(.5, n - .5), c(.5, .5), c(n - .5, .5), do.call(rbind, rev(st)[-1]), c(1.5, n - .5)) ; data.frame(x = m[, 1], y = m[, 2]) }
lp <- lowpoly(); up <- data.frame(x = n + 1 - lp$y, y = n + 1 - lp$x)
hm <- function(d = .12, hiP = pur, hiS = pur, outline = FALSE, circles = FALSE, f, sub, tags = TRUE) {
  cc <- cells %>% mutate(dx = case_when(tri == "P" ~ -d, tri == "S" ~ d, TRUE ~ 0), x = x + dx, y = y + dx,
                         fill = ifelse(tri == "P", ramp(r, hiP), ramp(r, hiS)), txt = ifelse(r > .88, "white", ink))
  t <- filter(cc, tri != "D"); dg <- filter(cc, tri == "D") %>% mutate(lab = unname(sv)[i])
  g <- ggplot() +
    (if (circles) list(geom_tile(data = filter(t, tri == "P"), aes(x, y, fill = fill), width = .94, height = .94),
                       geom_tile(data = filter(t, tri == "S"), aes(x, y), fill = "grey97", width = .94, height = .94),
                       geom_point(data = filter(t, tri == "S"), aes(x, y, fill = fill, size = r), shape = 21, colour = "white"),
                       scale_size(range = c(9, 17), guide = "none"))
     else geom_tile(data = t, aes(x, y, fill = fill), width = .94, height = .94)) +
    scale_fill_identity() +
    geom_text(data = t, aes(x, y, label = rf(r), colour = txt), size = 3.6) + scale_colour_identity() +
    geom_text(data = dg, aes(x, y, label = sub(" ", "\n", lab)), size = 3.1, fontface = "bold", colour = "grey30", lineheight = .9)
  if (outline) g <- g + geom_polygon(data = mutate(lp, x = x - d, y = y - d), aes(x, y), fill = NA, colour = hiP, linewidth = .7) +
                       geom_polygon(data = mutate(up, x = x + d, y = y + d), aes(x, y), fill = NA, colour = hiS, linewidth = .7)
  if (tags) g <- g + annotate("text", x = .5 - d, y = .5 - d - .35, label = "Below the diagonal: Pearson r", hjust = 0, vjust = 1, size = 3.8, fontface = "bold", colour = ink) +
                     annotate("text", x = n + .5 + d, y = n + .5 + d + .35, label = "Above the diagonal: Spearman rank r", hjust = 1, vjust = 0, size = 3.8, fontface = "bold", colour = ink)
  g <- g + coord_equal(clip = "off") + scale_x_continuous(expand = expansion(add = .3)) + scale_y_continuous(expand = expansion(add = .9)) +
    labs(title = ttlH, subtitle = sub, x = NULL, y = NULL, caption = capH) + th +
    theme(panel.grid = element_blank(), axis.text = element_blank())
  vs(g, f, w = 7.6, h = 8)
}
hm(d = .15, f = "Y_strain_01_gap.png", sub = "Diagonal = the six scores; the two triangles are pulled apart and labelled")
hm(d = .15, hiS = tea, f = "Y_strain_02_two_hues.png", sub = "Pearson in purple (lower left), Spearman in teal (upper right); colour scale .70 to 1")
hm(d = .15, outline = TRUE, f = "Y_strain_03_outlined.png", sub = "Each triangle outlined; diagonal = the six scores")
hm(d = .15, circles = TRUE, f = "Y_strain_04_squares_circles.png", sub = "Pearson as squares (lower left), Spearman as circles (upper right)")
hm(d = .35, hiS = tea, outline = TRUE, f = "Y_strain_05_wide_split.png", sub = "Wide split, two hues and outlines: two separate matrices sharing one diagonal")
cat("58 done.\n")
