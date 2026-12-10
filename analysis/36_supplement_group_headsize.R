# 36_supplement_group_headsize.R — owner of supplement S3 and S9 (renumbered twice on Jamie's reorders, 2026-12-03; first locked as S14-S15). Jamie, 2026-12-03, picking from design variants 60:
# "Let's do: Z_group_01, Z_head_03".
#   S9 group_within_between.png   (Z_group_01)  R1.8, R2.7, R3: does the stress-volume association hold within diagnostic groups?
#   S3 headsize_pct_sig.png       (Z_head_03)   R2.4, R2.5: share of specifications with p < .05 for each head-size option
# Also writes output/group_within_between.csv (stress x group test, within-group partial r) and
# output/headsize_by_roi_summary.csv. Copies figures to supplement/ and locks them. Run from the project root.
suppressMessages(source("analysis/00_data.R"))
suppressPackageStartupMessages({ library(ggplot2); library(purrr) })
source("analysis/helpers/paths.R"); sup <- SUP_BUILD
red <- "#c0392b"; ora <- "#f47230"; ink <- "grey15"; mute <- "grey40"
rc <- c(Amygdala = red, Hippocampus = ora)
gcol <- c(Control = "grey45", Anxiety = "#2f7f8f", Depression = "#6b4c9a")
th <- theme_minimal(base_size = 11.5) + theme(panel.grid.minor = element_blank(),
  plot.title = element_text(face = "bold", size = 12.5), plot.subtitle = element_text(size = 10, colour = "grey25"),
  plot.caption = element_text(size = 8.8, colour = mute, hjust = 0), strip.text = element_text(hjust = 0, face = "bold"))
cw <- function(x, n = 130) paste(strwrap(x, n), collapse = "\n")
pf <- function(p) ifelse(p < .001, "p < .001", paste0("p = ", sub("^0", "", sprintf("%.3f", p))))
roil <- setNames(paste(sub("\\..*", "", roi_vars), tolower(sub(".*\\.", "", roi_vars))), roi_vars)
roif <- function(x) factor(roil[x], roil)
figs <- list()

# ---------------------------------------------------------------- S9 diagnostic group
# Reference specification (as S7): eTIV covariate + age, sex, puberty, CAT12, race, parental education; raw stress.
d <- data_common %>% mutate(s_z = as.numeric(scale(stressth))); stopifnot(nrow(d) == 187)
covs <- c("interview_age", "sex", "puberty_mean", "CAT12_Grade", "race_cat", "parent_educ_3level", "eTIV")
pr_of <- function(fit) { tt <- summary(fit)$coefficients["s_z", ]; dfr <- fit$df.residual
  r <- tt[["t value"]] / sqrt(tt[["t value"]]^2 + dfr); se <- 1 / sqrt(dfr - 1)
  c(r = r, lo = tanh(atanh(r) - 1.96 * se), hi = tanh(atanh(r) + 1.96 * se), p = tt[["Pr(>|t|)"]], df = dfr) }
res <- map_dfr(roi_vars, function(v) {
  dd <- mutate(d, y = as.numeric(scale(.data[[v]])))
  f0 <- reformulate(c("s_z", covs), "y"); f1 <- reformulate(c("s_z", covs, "phenotype"), "y")
  pint <- anova(lm(f1, dd), lm(reformulate(c("s_z * phenotype", covs), "y"), dd))$`Pr(>F)`[2]
  rows <- list(c(what = "All, not adjusted for group", pr_of(lm(f0, dd))), c(what = "All, adjusted for group", pr_of(lm(f1, dd))))
  for (g in levels(d$phenotype)) {
    dg <- filter(dd, phenotype == g) %>% mutate(s_z = as.numeric(scale(stressth)))
    rows[[length(rows) + 1]] <- c(what = paste("Within", g), pr_of(lm(f0, dg)))
  }
  bind_rows(lapply(rows, function(x) as.data.frame(as.list(x)))) %>% mutate(roi = v, p_int = pint)
}) %>% mutate(across(c(r, lo, hi, p, df), as.numeric), roi = roif(roi))
write.csv(res, out_path("group_within_between.csv"), row.names = FALSE)
pint <- distinct(res, roi, p_int); stopifnot(nrow(pint) == 6)
adj <- map_dfr(roi_vars, function(v) {
  dd <- mutate(d, y = as.numeric(scale(.data[[v]])))
  mutate(dd, a = resid(lm(reformulate(covs, "y"), dd)), roi = v) %>% select(stressth, phenotype, a, roi)
}) %>% mutate(roi = roif(roi))
figs$group_within_between.png <- list(w = 11, h = 7.5, g =
  ggplot(adj, aes(stressth, a)) + geom_point(aes(colour = phenotype), size = 1.1, alpha = .55) +
  geom_smooth(aes(colour = phenotype), method = "lm", formula = y ~ x, se = FALSE, linewidth = .8) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = ink, linetype = "dashed", linewidth = .7) +
  geom_text(data = mutate(pint, t = paste("Stress × group", pf(p_int))), aes(x = Inf, y = Inf, label = t), hjust = 1.05, vjust = 1.4, size = 3, colour = ink) +
  facet_wrap(~ roi, nrow = 2) + scale_colour_manual(values = gcol, name = NULL) +
  labs(title = "Does the stress–volume association hold within diagnostic groups?",
       subtitle = "Coloured lines = fit within each group; dashed = fit across everyone", x = "Total lifetime stressor severity (STRAIN)",
       y = "Adjusted volume (SD)",
       caption = cw("Volume adjusted for age, sex, puberty, CAT12 quality, race, parental education and eTIV (not for stress or group). Stress × group: 2 df F test in the reference specification. Control n = 59, Anxiety n = 69, Depression n = 59; N = 187.")) +
  th + theme(legend.position = "top"))

# ---------------------------------------------------------------- S3 head-size options: % p < .05
core <- read.csv(out_path("core_multiverse_results.csv")) %>% filter(sample == "common", primary)
stopifnot(nrow(core) == 1152)
hl <- c(none = "No adjustment", eTIV_cov = "eTIV (covariate)", proportion = "Proportion of eTIV", residual = "Residual on eTIV",
        BrainSegVol_cov = "Brain volume (covariate)", TotalGrayVol_cov = "Grey matter (covariate)")
stopifnot(all(core$head %in% names(hl)))
core <- core %>% mutate(hd = factor(hl[head], hl), roi = factor(paste(side, tolower(region)), roil), sig = p < .05)
hs <- core %>% group_by(region, roi, hd) %>% summarise(n = n(), med = median(partial_r), lo = min(partial_r), hi = max(partial_r),
                                                      pct = 100 * mean(sig), .groups = "drop")
stopifnot(all(hs$n == 32))
write.csv(hs, out_path("headsize_by_roi_summary.csv"), row.names = FALSE)
figs$headsize_pct_sig.png <- list(w = 11, h = 6.5, g =
  ggplot(hs, aes(pct, hd, fill = region)) + geom_col(alpha = .6, width = .7) +
  geom_text(aes(label = sprintf("%.0f%%", pct)), hjust = -.15, size = 3, colour = ink) +
  facet_wrap(~ roi, nrow = 2) + scale_fill_manual(values = rc, guide = "none") + scale_y_discrete(limits = rev) +
  scale_x_continuous(limits = c(0, 112), breaks = c(0, 50, 100)) +
  labs(title = "How often each head-size option gives p < .05",
       subtitle = "Share of the 32 specifications for each head-size option and ROI with p < .05",
       x = "% of specifications with p < .05", y = NULL,
       caption = cw("Primary multiverse, N = 187. Each bar = 32 specifications (CAT12, race, parental education, diagnostic group, stress scaling). Brain volume and grey matter contain the regions of interest; no adjustment, eTIV covariate, proportion and residual are the conventional options.")) + th)

# ---------------------------------------------------------------- save, copy, lock
lk <- read.csv(file.path(sup, "LOCKED_figures.csv"))
meta <- data.frame(no = c("S9", "S3"), file = names(figs),
                   figure = c("Stress-volume association within diagnostic groups", "% of specifications with p < .05 by head-size option"))
for (q in seq_len(nrow(meta))) {
  f <- meta$file[q]; z <- figs[[f]]
  ggsave(out_path(f), z$g, width = z$w, height = z$h, dpi = 300, bg = "white")
  file.copy(out_path(f), file.path(sup, f), overwrite = TRUE)
  sha <- sub(" .*", "", system2("shasum", c("-a", "256", shQuote(file.path(sup, f))), stdout = TRUE))
  lk <- rbind(filter(lk, file != f), data.frame(provisional_no = meta$no[q], file = f, figure = meta$figure[q],
              drawn_by = "analysis/36_supplement_group_headsize.R", sha256 = sha, locked = "2026-12-03"))
  cat("Wrote", f, "\n")
}
lk <- lk[order(as.integer(sub("S", "", lk$provisional_no))), ]   # keep the lock file in supplement order
write.csv(lk, file.path(sup, "LOCKED_figures.csv"), row.names = FALSE)
print(mutate(pint, p_int = round(p_int, 3)))
print(res %>% filter(grepl("Within|not adj", what)) %>% select(roi, what, r) %>% mutate(r = round(r, 2)) %>% tidyr::pivot_wider(names_from = what, values_from = r))
print(hs %>% select(roi, hd, pct) %>% mutate(pct = round(pct)) %>% tidyr::pivot_wider(names_from = hd, values_from = pct))
