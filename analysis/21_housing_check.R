# =============================================================================
# 21_housing_check.R  —  What drives the housing-domain association?
# Run from the project root. Jamie, 2026-12-02: "Check housing driver".
# Housing is the only STRAIN domain surviving max-T correction in the
# hippocampus (20_strain_expanded.R), but only 44% of the sample report any
# housing stressor, and exposure is far higher in the clinical groups. Checks,
# for housing count and severity x 6 ROIs (fixed covariates age, sex, puberty,
# eTIV unless stated):
#   1. Base model (reproduces 20).
#   2. + diagnostic group; + group, race, parental education (full covariates).
#   3. + all OTHER STRAIN stress (total severity minus housing): is housing
#      specific, or a marker of overall stress load?
#   4. Shape: any exposure (0/1); log(1 + score); dose among the exposed only.
#   5. Influence: robust MM regression; drop the 10% highest housing scores.
#   6. Acute (events) vs chronic (difficulties) housing stressors.
#   7. Within diagnostic group slopes (stratified partial r).
# =============================================================================

source("analysis/00_data.R")
suppressPackageStartupMessages({ library(robustbase) })
out_dir <- "output"

s <- read.delim("data/nda_raw/strain01.txt", stringsAsFactors = FALSE)[-1, ] %>%
  filter(visit == "T1") %>% distinct(src_subject_id, .keep_all = TRUE)
hv <- c("dhallct", "dhallth", "dhevntct", "dhevntth", "dhdiffct", "dhdiffth")
s[c(hv, "stressth")] <- lapply(s[c(hv, "stressth")], as.numeric)
d <- data_common %>% select(-any_of(hv)) %>%
  left_join(s[, c("src_subject_id", hv)], by = "src_subject_id") %>%
  mutate(other_stress = as.numeric(stressth) - dhallth)
stopifnot(nrow(d) == 187, all(complete.cases(d[, hv])))

rois <- c("Left.Amygdala", "Right.Amygdala", "Total.Amygdala",
          "Left.Hippocampus", "Right.Hippocampus", "Total.Hippocampus")
base <- c("interview_age", "sex", "puberty_mean", "eTIV")

pr_fit <- function(dd, x, y, covs, robust = FALSE) {
  dd <- dd[complete.cases(dd[, c(x, y, covs)]), ]
  dd$x_z <- as.numeric(scale(dd[[x]])); dd$y_z <- as.numeric(scale(dd[[y]]))
  f <- reformulate(c("x_z", covs), response = "y_z")
  m <- if (robust) lmrob(f, data = dd, setting = "KS2014") else lm(f, data = dd)
  tt <- summary(m)$coefficients["x_z", ]; dfr <- nobs(m) - length(coef(m))
  tibble(n = nobs(m), partial_r = tt[3] / sqrt(tt[3]^2 + dfr), p = tt[4])
}

# --- Descriptives -------------------------------------------------------------------
desc <- d %>% group_by(phenotype) %>% summarise(n = n(),
  pct_any_housing = 100 * mean(dhallct > 0), mean_count = mean(dhallct),
  mean_severity = mean(dhallth), mean_total_stress = mean(as.numeric(stressth)), .groups = "drop") %>%
  bind_rows(d %>% summarise(phenotype = "All", n = n(), pct_any_housing = 100 * mean(dhallct > 0),
    mean_count = mean(dhallct), mean_severity = mean(dhallth),
    mean_total_stress = mean(as.numeric(stressth))))
cors <- tibble(
  pair = c("housing severity ~ other stress (r)", "housing count ~ other stress (r)",
           "any housing ~ parental educ <= some college (phi)",
           "housing severity ~ diagnostic group (Kruskal-Wallis p)"),
  value = c(cor(d$dhallth, d$other_stress), cor(d$dhallct, d$other_stress),
            cor(d$dhallct > 0, d$parent_educ_3level != "4-yr or higher"),
            kruskal.test(dhallth ~ phenotype, d)$p.value))
write.csv(desc, file.path(out_dir, "housing_descriptives.csv"), row.names = FALSE)
write.csv(cors, file.path(out_dir, "housing_correlates.csv"), row.names = FALSE)
print(desc); print(cors)

# --- Model checks --------------------------------------------------------------------
d <- d %>% mutate(any_ct = as.numeric(dhallct > 0), log_ct = log1p(dhallct), log_th = log1p(dhallth))
top10 <- function(v) d[[v]] <= quantile(d[[v]], .9, type = 1)
checks <- list(
  list(check = "1. Base (age, sex, puberty, eTIV)",      sub = NULL, covs = base),
  list(check = "2a. + diagnostic group",                  sub = NULL, covs = c(base, "phenotype")),
  list(check = "2b. + group, race, parental education",   sub = NULL, covs = c(base, "phenotype", "race_cat", "parent_educ_3level")),
  list(check = "3. + other STRAIN stress",               sub = NULL, covs = c(base, "other_stress")),
  list(check = "3b. + other stress and diagnostic group", sub = NULL, covs = c(base, "other_stress", "phenotype")),
  list(check = "5a. Robust MM regression",                sub = NULL, covs = base, robust = TRUE),
  list(check = "5b. Top 10% housing scores dropped",      sub = "top10", covs = base),
  list(check = "4c. Exposed only (dose)",                 sub = "exposed", covs = base))
metric_var <- c(Count = "dhallct", Severity = "dhallth")

res <- map_dfr(names(metric_var), function(mt) {
  v <- metric_var[[mt]]
  main <- map_dfr(checks, function(ck) {
    dd <- switch(ck$sub %||% "all", all = d, top10 = d[top10(v), ], exposed = d[d$dhallct > 0, ])
    map_dfr(rois, ~ pr_fit(dd, v, .x, ck$covs, isTRUE(ck$robust)) %>% mutate(roi = .x)) %>%
      mutate(check = ck$check)
  })
  shape <- bind_rows(
    map_dfr(rois, ~ pr_fit(d, "any_ct", .x, base) %>% mutate(roi = .x)) %>% mutate(check = "4a. Any housing stressor (0/1)"),
    map_dfr(rois, ~ pr_fit(d, ifelse(mt == "Count", "log_ct", "log_th"), .x, base) %>% mutate(roi = .x)) %>%
      mutate(check = "4b. log(1 + score)"))
  ac <- bind_rows(
    map_dfr(rois, ~ pr_fit(d, sub("all", "evnt", v), .x, base) %>% mutate(roi = .x)) %>% mutate(check = "6a. Acute housing events only"),
    map_dfr(rois, ~ pr_fit(d, sub("all", "diff", v), .x, base) %>% mutate(roi = .x)) %>% mutate(check = "6b. Chronic housing difficulties only"))
  strat <- map_dfr(c("Control", "Anxiety", "Depression"), function(g)
    map_dfr(rois, ~ pr_fit(d[d$phenotype == g, ], v, .x, base) %>% mutate(roi = .x)) %>%
      mutate(check = paste0("7. Within ", g)))
  bind_rows(main, shape, ac, strat) %>% mutate(metric = mt)
}) %>% mutate(region = ifelse(grepl("Amygdala", roi), "Amygdala", "Hippocampus"),
              side = sub("\\..*", "", roi)) %>%
  arrange(metric, check, region, side)
write.csv(res, file.path(out_dir, "housing_check_results.csv"), row.names = FALSE)

wide <- res %>% mutate(cell = sprintf("%.2f%s", partial_r, ifelse(p < .05, "*", ""))) %>%
  select(metric, check, roi, cell) %>%
  mutate(roi = sub("Amygdala", "Amyg", sub("Hippocampus", "Hipp", roi))) %>%
  pivot_wider(names_from = roi, values_from = cell)
nmap <- res %>% group_by(metric, check) %>% summarise(n = paste(unique(range(n)), collapse = "-"), .groups = "drop")
wide <- wide %>% left_join(nmap, by = c("metric", "check")) %>% relocate(n, .after = check)
write.csv(wide, file.path(out_dir, "housing_check_summary.csv"), row.names = FALSE)
print(as.data.frame(wide))

# --- Figure: housing severity vs volume, by group -------------------------------------
suppressPackageStartupMessages(library(ggplot2))
resid_on <- function(y) residuals(lm(reformulate(base, response = y), data = d))
pd <- map_dfr(c("Left.Amygdala", "Total.Hippocampus"), function(r) tibble(
  roi = r, housing = d$dhallth, other = d$other_stress, phenotype = d$phenotype,
  vol_resid = as.numeric(scale(resid_on(r)))))
fig <- ggplot(pd, aes(housing, vol_resid)) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = .3) +
  geom_jitter(aes(shape = phenotype), width = .25, height = 0, size = 1.7, alpha = .7, colour = "grey25") +
  # step + slope: mean of the unexposed (0) vs a fit among the exposed only
  stat_summary(data = ~ subset(.x, housing == 0), aes(x = 0), fun.data = mean_cl_normal,
               colour = "#257de0", size = .5, linewidth = .9) +
  geom_smooth(data = ~ subset(.x, housing > 0), method = "lm", formula = y ~ x,
              colour = "#257de0", fill = "#257de0", alpha = .15, linewidth = .8) +
  facet_wrap(~ roi) +
  scale_shape_manual(values = c(Control = 1, Anxiety = 2, Depression = 16), name = NULL) +
  labs(x = "STRAIN housing severity (0 = no housing stressor; 56% of sample)",
       y = "Volume, residualized on age, sex, puberty, eTIV (z)",
       title = "Housing stress and volume",
       subtitle = paste0("Points jittered horizontally. Blue point at 0 = mean of the unexposed (95% CI);\n",
                         "blue line = linear fit among the exposed only (n = 82).")) +
  theme_bw(base_size = 9.5) + theme(legend.position = "top", panel.grid.minor = element_blank())
ggsave(file.path(out_dir, "housing_check.png"), fig, width = 8, height = 4.2, dpi = 300)
