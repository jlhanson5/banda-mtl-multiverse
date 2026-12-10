# 35_supplement_reviewer_figs.R — owner of supplement S2, S4 and S8 (renumbered twice on Jamie's reorders, 2026-12-03; first locked as S11-S13), three figures added for reviewer points that had none.
# Jamie, 2026-12-03, picking from design variants 58: "STRAIN distribution, let's do #5 / CAT changes, let's #2 / STRAIN
# correlations, let's do #2".
#   S8 stress_distribution.png       (W_stress_05)  R1.7 skew; R2.7 / R3 clinical composition and adversity exposure
#   S4 cat12_change.png              (X_cat12_02)   R1.4 / R2.4 CAT12 adds little; effective multiverse smaller
#   S2 strain_intercorrelations.png (Y_strain_02)  how the six STRAIN scores relate (Pearson vs Spearman)
# Draws to output/, copies to supplement/, writes checksums to supplement/LOCKED_figures.csv. Run from the project root.
suppressMessages(source("analysis/00_data.R"))
suppressPackageStartupMessages(library(ggplot2))
source("analysis/helpers/paths.R"); sup <- SUP_BUILD
red <- "#c0392b"; ora <- "#f47230"; ink <- "grey15"; mute <- "grey40"
gcol <- c(Control = "grey45", Anxiety = "#2f7f8f", Depression = "#6b4c9a")
th <- theme_minimal(base_size = 11.5) + theme(panel.grid.minor = element_blank(),
  plot.title = element_text(face = "bold", size = 12.5), plot.subtitle = element_text(size = 10, colour = "grey25"),
  plot.caption = element_text(size = 8.8, colour = mute, hjust = 0), strip.text = element_text(hjust = 0, face = "bold"))
cw <- function(x, n = 120) paste(strwrap(x, n), collapse = "\n")
rf <- function(r) sub("^(-?)0", "\\1", sprintf("%.2f", r))
figs <- list()

# ---------------------------------------------------------------- S8 stress distribution (raw vs winsorized, by group)
d <- data_common %>% transmute(s = stressth, g = phenotype); stopifnot(nrow(d) == 187, !anyNA(d$s))
w95 <- unname(quantile(d$s, .95)); ncap <- sum(d$s > w95)
sk <- mean((d$s - mean(d$s))^3) / sd(d$s)^3
kw <- kruskal.test(s ~ g, d)$p.value; stopifnot(kw < .001)
d2 <- bind_rows(mutate(d, v = s, k = "Raw (primary)"), mutate(d, v = pmin(s, w95), k = "Winsorized at the 95th percentile")) %>%
  mutate(k = factor(k, unique(k)))
lab <- data.frame(k = factor(levels(d2$k)[2], levels(d2$k)), x = w95, y = Inf, t = sprintf("  %d participants\n  set to %.0f", ncap, w95))
figs$stress_distribution.png <- list(w = 10, h = 5.5, g =
  ggplot(d2, aes(v, fill = g)) + geom_histogram(binwidth = 8, boundary = 0, alpha = .4, colour = "white", linewidth = .3) +
  geom_vline(xintercept = w95, colour = ink, linetype = "dashed", linewidth = .45) +
  geom_text(data = lab, aes(x, y, label = t), inherit.aes = FALSE, hjust = 0, vjust = 1.3, size = 3.2, colour = ink, lineheight = .9) +
  facet_wrap(~ k, nrow = 1) + scale_fill_manual(values = gcol, name = NULL) +
  labs(title = "Lifetime stress severity in the analytic sample",
       subtitle = "Stacked by diagnostic group; the winsorized panel marks how many scores were capped",
       x = "Total lifetime stressor severity (STRAIN)", y = "Participants",
       caption = cw(sprintf("N = 187 (Control 59, Anxiety 69, Depression 59). Skewness %.2f. Dashed = 95th percentile (%.0f), the winsorizing cut-off. Groups differ: Kruskal-Wallis p < .001.", sk, w95), 135)) +
  th + theme(legend.position = "top"))

# ---------------------------------------------------------------- S4 change in partial r when CAT12 is added
r <- read.csv(out_path("core_multiverse_results.csv")) %>% filter(sample == "common", primary)
k <- c("region", "side", "head", "race", "parent_educ", "clinical", "transform")
pr <- inner_join(filter(r, !cat12) %>% select(all_of(k), r0 = partial_r, p0 = p),
                 filter(r, cat12) %>% select(all_of(k), r1 = partial_r, p1 = p), by = k)
stopifnot(nrow(pr) == 576)
pr <- mutate(pr, dr = r1 - r0)
st12 <- c(max = max(abs(pr$dr)), cor = cor(pr$r0, pr$r1), flips = sum((pr$p0 < .05) != (pr$p1 < .05)))
rc <- c(Amygdala = red, Hippocampus = ora)
figs$cat12_change.png <- list(w = 9, h = 6, g =
  ggplot(pr, aes(dr, fill = region, colour = region)) + geom_histogram(aes(y = after_stat(ifelse(count == 0, NA, count))), bins = 40, alpha = .3, linewidth = .35, na.rm = TRUE) +
  geom_vline(xintercept = 0, colour = ink, linewidth = .4) + facet_wrap(~ region, ncol = 1) +
  scale_fill_manual(values = rc, guide = "none") + scale_colour_manual(values = rc, guide = "none") +
  labs(title = "Adding CAT12 image quality barely changes the estimates",
       subtitle = "Change in partial r for each pair of specifications identical except for CAT12 (288 pairs per region)",
       x = "Change in partial r (with minus without CAT12)", y = "Specification pairs",
       caption = cw(sprintf("N = 187. Largest change in partial r: %.4f; correlation between the two sets of estimates %.3f; %d of 576 pairs change side of p = .05.",
                            st12[["max"]], st12[["cor"]], st12[["flips"]]), 115)) + th)

# ---------------------------------------------------------------- S2 STRAIN intercorrelations (Pearson lower, Spearman upper)
sv <- c(stressth = "Total severity", evntth = "Event severity", diffth = "Difficulty severity",
        stressct = "Total count", evntct = "Event count", diffct = "Difficulty count")
X <- data_common[names(sv)]; stopifnot(nrow(X) == 187, !anyNA(X))
mp <- cor(X); ms <- cor(X, method = "spearman"); lo <- .7; stopifnot(min(mp, ms) > lo)
n <- length(sv); dd <- .15; pur <- "#1c4f8c"; tea <- "#6b4423"   # blue / brown: kept clear of the group (grey, teal, purple) and region (red, orange) colours, Jamie 2026-12-03
ramp <- function(r, hi) colorRampPalette(c("#f6f5f8", hi))(101)[round((r - lo) / (1 - lo) * 100) + 1]
cells <- expand.grid(i = 1:n, j = 1:n) %>%   # i = row (top to bottom), j = column; lower triangle = Pearson
  mutate(tri = ifelse(i > j, "P", ifelse(i < j, "S", "D")), r = ifelse(tri == "P", mp[cbind(i, j)], ms[cbind(i, j)]),
         off = case_when(tri == "P" ~ -dd, tri == "S" ~ dd, TRUE ~ 0), x = j + off, y = n + 1 - i + off,
         fill = ifelse(tri == "P", ramp(r, pur), ramp(r, tea)), txt = ifelse(r > .88, "white", ink))
t <- filter(cells, tri != "D"); dg <- filter(cells, tri == "D") %>% mutate(lab = sub(" ", "\n", unname(sv)[i]))
stopifnot(all.equal(t$r[t$i == 3 & t$j == 1], mp[3, 1]), all.equal(t$r[t$i == 1 & t$j == 3], ms[1, 3]))
figs$strain_intercorrelations.png <- list(w = 7.6, h = 8, g =
  ggplot() + geom_tile(data = t, aes(x, y, fill = fill), width = .94, height = .94) + scale_fill_identity() +
  geom_text(data = t, aes(x, y, label = rf(r), colour = txt), size = 3.6) + scale_colour_identity() +
  geom_text(data = dg, aes(x, y, label = lab), size = 3.1, fontface = "bold", colour = "grey30", lineheight = .9) +
  annotate("text", x = .5 - dd, y = .15 - dd, label = "Below the diagonal: Pearson r", hjust = 0, vjust = 1, size = 3.8, fontface = "bold", colour = ink) +
  annotate("text", x = n + .5 + dd, y = n + .85 + dd, label = "Above the diagonal: Spearman rank r", hjust = 1, vjust = 0, size = 3.8, fontface = "bold", colour = ink) +
  coord_equal(clip = "off") + scale_x_continuous(expand = expansion(add = .3)) + scale_y_continuous(expand = expansion(add = .9)) +
  labs(title = "How the six STRAIN scores relate",
       subtitle = "Pearson in blue (lower left), Spearman in brown (upper right); colour scale .70 to 1", x = NULL, y = NULL,
       caption = cw("N = 187. Events = acute stressors; difficulties = chronic. Pearson uses the raw scores; Spearman uses their ranks, so it is not driven by the few very high scores.", 105)) +
  th + theme(panel.grid = element_blank(), axis.text = element_blank()))

# ---------------------------------------------------------------- save, copy, lock
lk <- read.csv(file.path(sup, "LOCKED_figures.csv"))
meta <- data.frame(no = c("S8", "S4", "S2"), file = names(figs),
                   figure = c("Stress severity: raw vs winsorized, by diagnostic group", "Change in partial r when CAT12 is added",
                              "STRAIN score intercorrelations (Pearson lower, Spearman upper)"))
for (q in seq_len(nrow(meta))) {
  f <- meta$file[q]; z <- figs[[f]]
  ggsave(out_path(f), z$g, width = z$w, height = z$h, dpi = 300, bg = "white")
  file.copy(out_path(f), file.path(sup, f), overwrite = TRUE)
  sha <- sub(" .*", "", system2("shasum", c("-a", "256", shQuote(file.path(sup, f))), stdout = TRUE))
  row <- data.frame(provisional_no = meta$no[q], file = f, figure = meta$figure[q], drawn_by = "analysis/35_supplement_reviewer_figs.R",
                    sha256 = sha, locked = "2026-12-03")
  lk <- rbind(filter(lk, file != f), row); cat("Wrote", f, "\n")
}
lk <- lk[order(as.integer(sub("S", "", lk$provisional_no))), ]   # keep the lock file in supplement order
write.csv(lk, file.path(sup, "LOCKED_figures.csv"), row.names = FALSE)
cat(sprintf("S8: skew %.2f, cut %.0f, capped %d | S4: max %.4f, cor %.3f, flips %d\n", sk, w95, ncap, st12[["max"]], st12[["cor"]], st12[["flips"]]))
