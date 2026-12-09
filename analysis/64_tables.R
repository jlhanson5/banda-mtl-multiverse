# 64_tables.R — owner of main-text Table 2 and the 18 revised supplementary tables. Run from the project root.
# Jamie, 2026-12-04, walk-through of every table ("let's walk through each one"), then "Yes, rebuild them".
# Decisions: the authors' table decision log (not in this repository). Builds everything from output/*.csv; changes no analysis.
# Writes output/main_tables/table2.md (+ .docx), supplement/supplement_tables_revised.md (+ .docx) and
# supplement/supplement_tables_map.csv (old provisional letter -> new number). Table 1 is drawn by 14_table1.R.
# Supplementary numbers S1-S18 are provisional, in the order agreed on 2026-12-04; final numbers follow first citation.
# 2026-12-04, Jamie: "Apply all" (full table review) -> Table 2 F and sample sizes; S1 drops % negative; S2 split columns;
# S3 "< 0.1"; S6 row order; S8/S11/S13 labels; S17 panel B rebuilt at 3 decimals; S18 note.
# Landscape pages: run tools/build_table_docs.py after this script (it sets landscape on every table .docx).
# Table 2 F values are recomputed here from 00_data.R with the model 61 uses (61 owns locked figures, so it is not rerun).
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(knitr) })
o <- "output"; sup <- "supplement"; man <- "output/main_tables"
rd <- function(f) read.csv(file.path(o, f), check.names = FALSE)
fr <- function(x, d = 3) { x <- ifelse(!is.na(x) & round(x, d) == 0, 0, x)   # no "-.00"
  ifelse(is.na(x), "", sub("^(-?)0\\.", "\\1.", sprintf(paste0("%.", d, "f"), x)) |> sub(pattern = "^-", replacement = "−")) }
fp <- function(p) ifelse(is.na(p), "", ifelse(p < .001, "< .001", sub("^0", "", sprintf("%.3f", p))))
pc <- function(x) ifelse(is.na(x), "", paste0(round(x), "%"))
rs <- function(r, s) paste0(fr(r), " (", pc(s), ")")            # "median r (% p < .05)"
lab_tr <- c(raw = "Raw", winsor95 = "Winsorized 95th")
roi_lab <- function(region, side) paste(side, tolower(region))
out <- character(); map <- data.frame()
add <- function(no, title, note, d, old, panels = NULL) {
  body <- if (is.null(panels)) kable(d, format = "pipe", align = ifelse(sapply(d, is.numeric), "r", "l"))
          else unlist(lapply(names(panels), function(nm) c(paste0("*", nm, "*"), "",
                  kable(panels[[nm]], format = "pipe", align = ifelse(sapply(panels[[nm]], is.numeric), "r", "l")), "")))
  out <<- c(out, paste0("## Table ", no, ". ", title), "", body, "", note, "", "")
  map <<- rbind(map, data.frame(new = no, title = title, replaces = old))
}
wide2 <- function(d, key, val) d %>% select(all_of(c(key, "region", val))) %>% pivot_wider(names_from = region, values_from = all_of(val))

# ------------------------------------------------------------------ main-text Table 2 (clinical)
sq <- rd("symptom_severity_summary.csv") %>% filter(side != "All") %>% mutate(roi = roi_lab(region, side))
gw <- rd("group_within_between.csv")
e0 <- new.env(); suppressMessages(sys.source("analysis/00_data.R", envir = e0))   # stress x group F (same model as 61); own env so its objects don't clash
roi_vars <- e0$roi_vars
dg <- e0$data_common %>% mutate(s_z = as.numeric(scale(stressth)))
cv <- c("interview_age", "sex", "puberty_mean", "CAT12_Grade", "race_cat", "parent_educ_3level", "eTIV")
roil <- setNames(paste(sub("\\..*", "", roi_vars), tolower(sub(".*\\.", "", roi_vars))), roi_vars)
fint <- bind_rows(lapply(roi_vars, function(v) { dd <- mutate(dg, y = as.numeric(scale(.data[[v]])))
  a <- anova(lm(reformulate(c("s_z", cv, "phenotype"), "y"), dd), lm(reformulate(c("s_z * phenotype", cv), "y"), dd))
  data.frame(roi = roil[[v]], F = a$F[2], df1 = a$Df[2], df2 = a$Res.Df[2], p_chk = a$`Pr(>F)`[2]) }))
fint <- left_join(fint, distinct(gw, roi, p_int), by = "roi")
stopifnot(nrow(fint) == 6, max(abs(fint$p_chk - fint$p_int)) < 1e-8, length(unique(fint$df2)) == 1)
t2 <- sq %>% mutate(v = rs(median_pr, pct_sig)) %>% select(roi, adj, v) %>%
  pivot_wider(names_from = adj, values_from = v) %>%
  left_join(select(fint, roi, F, p_int), by = "roi") %>%
  left_join(gw %>% filter(grepl("^Within", what)) %>%
              mutate(g = sub("Within ", "", what), v = paste0(fr(r, 2), " [", fr(lo, 2), ", ", fr(hi, 2), "]")) %>%
              select(roi, g, v) %>% pivot_wider(names_from = g, values_from = v), by = "roi")
stopifnot(nrow(t2) == 6, !anyNA(t2))
t2 <- t2 %>% transmute(`Region of interest` = roi, `No clinical adjustment (N = 186)` = none, `Diagnostic group (N = 186)` = group,
                       `CBCL internalizing (N = 186)` = cbcl_int,
                       !!paste0("Stress × group, F(", fint$df1[1], ", ", fint$df2[1], ") (p)") := paste0(sprintf("%.2f", F), " (", fp(p_int), ")"),
                       `Within control (n = 59)` = Control, `Within anxiety (n = 69)` = Anxiety, `Within depression (n = 59)` = Depression)
t2_note <- paste0("Two samples: columns 2-4 use the 186 participants with a CBCL score, so all three clinical adjustments are compared on the same people; columns 5-8 use the full analytic sample (N = 187). ",
  "Columns 2-4: median partial r between stress and volume (% of specifications with p < .05) across the 96 primary ",
  "specifications per region of interest (head size × optional covariates × stress scaling), ",
  "with no clinical covariate, with diagnostic group (control, anxiety, depression), or with CBCL internalizing (parent report, raw score). ",
  "Stress × group: 2-df F test of the interaction in the reference specification (eTIV covariate; age, sex, puberty, CAT12, race, parental education; raw stress), N = 187. ",
  "Within-group columns: partial r [95% CI] in the reference specification fitted within each group, stress standardized within group; ",
  "shown to two decimals because the intervals are wide.")
writeLines(c("Table 2. Stress-volume associations and clinical status", "", kable(t2, format = "pipe", align = c("l", rep("r", 7))), "", t2_note),
           file.path(man, "table2.md"))

# ------------------------------------------------------------------ supplementary tables
reg <- rd("core_summary_by_region.csv"); perm <- rd("permutation_test_summary.csv")
stopifnot(all(reg$pct_neg == 100))
s1 <- reg %>% filter(sample == "common") %>% left_join(perm %>% select(region, n_sig_neg, p_median_pr, p_n_sig_neg), by = "region") %>%
  left_join(reg %>% filter(sample == "available") %>% transmute(region, av = rs(median_pr, pct_sig), av_n = n_range), by = "region") %>%
  transmute(Region = region, `Median r` = fr(median_pr), Range = paste(fr(min_pr), "to", fr(max_pr)),
            `p < .05` = paste0(n_sig_neg, " of ", n_specs, " (", pc(pct_sig), ")"), `Permutation p (median r)` = fp(p_median_pr),
            `Permutation p (number significant)` = fp(p_n_sig_neg), `Available-case median r (% p < .05)` = av)
add("S1", "Primary multiverse: summary and permutation test",
    paste0("576 specifications per region (3 regions of interest × 6 head-size methods × 8 optional-covariate sets × diagnostic group in/out × stress raw/winsorized), all fitted to the same 187 participants; ",
           "age, sex and puberty are in every model. Effect size = partial r; it was negative in all 576 specifications for both regions. Permutation: stress shuffled 2,000 times, the same shuffle applied to every specification (Simonsohn et al., 2020); ",
           "one-sided p = (1 + number of permutations at least as extreme) / 2,001. Available case: each model uses everyone with complete data on its own variables (N = 187-194)."),
    s1, "S-A, S-C")

fk <- c(side = "Region of interest", head_family = "Head-size family", head = "Head-size method", cat12 = "CAT12 image quality",
        race = "Race", parent_educ = "Parental education", clinical = "Diagnostic group", transform = "Stress scaling")
lv <- c(Left = "Left", Right = "Right", Total = "Total", `Brain tissue` = "Brain tissue (BrainSegVol, TotalGrayVol)",
        `None / intracranial (eTIV)` = "None or intracranial (eTIV)", none = "None", eTIV_cov = "eTIV covariate", residual = "Residualized on eTIV",
        proportion = "Proportion of eTIV", BrainSegVol_cov = "BrainSegVol covariate", TotalGrayVol_cov = "TotalGrayVol covariate",
        `FALSE` = "Out", `TRUE` = "In", raw = "Raw", winsor95 = "Winsorized 95th")
s2 <- rd("core_summary_by_fork.csv") %>% mutate(fork = factor(fk[fork], fk), level = factor(lv[as.character(level)], unique(lv)),
        r = paste0(fr(median_pr), " (", fr(min_pr), " to ", fr(max_pr), ")"), s = pc(pct_sig)) %>%
  arrange(fork, level) %>% select(fork, level, n_specs, region, r, s) %>%
  pivot_wider(names_from = region, values_from = c(r, s), names_glue = "{region}: {ifelse(.value == 'r', 'median r (range)', '% p < .05')}") %>%
  select(fork, level, n_specs, `Amygdala: median r (range)`, `Amygdala: % p < .05`, `Hippocampus: median r (range)`, `Hippocampus: % p < .05`) %>%
  mutate(fork = ifelse(duplicated(fork), "", as.character(fork))) %>%
  rename(`Decision node` = fork, Option = level, `Specifications per region` = n_specs)
stopifnot(nrow(s2) == 21)
add("S2", "Primary multiverse by option at each decision node",
    "Each row pools every specification that uses that option: median partial r (range across those specifications) and the % with p < .05. N = 187.",
    s2, "S-B")

hf <- rd("headsize_family_split.csv")
s3 <- rd("variance_decomposition.csv") %>% mutate(pct_variance = ifelse(pct_variance < 0.05, "< 0.1", sprintf("%.1f", pct_variance))) %>%
  pivot_wider(names_from = region, values_from = pct_variance) %>% mutate(node = sub("ROI \\(left/right/total\\)", "Region of interest (left/right/total)", sub("Stress transform", "Stress scaling", node))) %>% rename(`Decision node` = node)
add("S3", "Variance in partial r explained by each decision node (%)",
    paste0("Sequential sums of squares from a main-effects model of partial r across the 576 specifications per region; the design is fully crossed and balanced, so the main effects are orthogonal. ",
           "Interactions = variance left after all main effects. Of the variance due to head-size method, ", sprintf("%.0f%%", hf$between_families_pct[hf$region == "Amygdala"]),
           " (amygdala) and ", sprintf("%.0f%%", hf$between_families_pct[hf$region == "Hippocampus"]),
           " (hippocampus) lies between the two families (none or intracranial vs brain tissue) rather than among methods within a family."),
    s3, "S-D, S-D2")

s4 <- rd("laterality_tests.csv") %>% group_by(region, clinical, transform) %>%
  summarise(n = n(), bl = median(beta_left), br = median(beta_right), dd = median(diff_beta), mp = min(p), ps = 100 * mean(p < .05), .groups = "drop") %>%
  transmute(Region = region, `Diagnostic group` = ifelse(clinical, "In", "Out"), `Stress scaling` = lab_tr[transform], Specifications = n,
            `Median β left` = fr(bl), `Median β right` = fr(br), `Median difference (left − right)` = fr(dd), `Smallest p` = fp(mp), `% p < .05` = pc(ps))
add("S4", "Hemisphere differences in the stress association",
    "Difference-score models: z(adjusted left volume) − z(adjusted right volume) regressed on z(stress) and the specification's covariates. The stress coefficient equals β left − β right, and its test is equivalent to a hemisphere × stress interaction that lets covariate effects differ by hemisphere. N = 187.",
    s4, "S-E")

s5 <- rd("headsize_method_comparison.csv") %>% group_by(region, measure, approach) %>%
  summarise(v = rs(median(partial_r), 100 * mean(p < .05)), .groups = "drop") %>%
  mutate(measure = factor(measure, c("none", "eTIV", "BrainSegVol", "TotalGrayVol")), approach = factor(approach, c("none", "covariate", "residual", "proportion"))) %>%
  arrange(measure, approach) %>% mutate(measure = factor(c(none = "None", eTIV = "eTIV", BrainSegVol = "BrainSegVol", TotalGrayVol = "TotalGrayVol")[as.character(measure)], c("None", "eTIV", "BrainSegVol", "TotalGrayVol")), approach = c(none = "None", covariate = "Covariate", residual = "Residual", proportion = "Proportion")[as.character(approach)]) %>% pivot_wider(names_from = region, values_from = v) %>%
  mutate(measure = ifelse(duplicated(measure), "", as.character(measure))) %>% rename(Measure = measure, Approach = approach)
add("S5", "Head-size adjustment: residual method vs covariate for the same measure",
    "Cells: median partial r (% p < .05) across the 96 primary specifications that use each treatment. Covariate = the measure entered in the model; residual = volume residualized on the measure before analysis; proportion = volume / eTIV. N = 187.",
    s5, "S-F")

s6 <- rd("tail_alternatives_summary.csv") %>% mutate(v = paste0(fr(median_pr), " (", fr(q25_pr), " to ", fr(q75_pr), "); ", pc(pct_sig))) %>%
  select(stress_version, region, v) %>% pivot_wider(names_from = region, values_from = v) %>%
  mutate(stress_version = factor(stress_version, c("Raw (reference)", "Winsorized 95th", "Winsorized 90th", "log(x + 1)", "Rank-based normal",
                                                   "Tertiles (trend)", "Quintiles (trend)", "Top 20% vs rest"))) %>%
  arrange(stress_version) %>% rename(`Stress version` = stress_version)
stopifnot(!anyNA(s6$`Stress version`))
add("S6", "Handling the high-stress tail without excluding participants",
    "All N = 187; 288 raw-stress specifications per region in each row. Cells: median partial r (interquartile range); % p < .05. Top 20% vs rest is exploratory: its cut-point was chosen after inspecting stress-quintile means.",
    s6, "S-G")

rob <- rd("influence_robust_regression.csv") %>% filter(converged) %>% group_by(region, transform) %>%
  summarise(ols = rs(median(partial_r), 100 * mean(p < .05)), robust = rs(median(rob_pr), 100 * mean(rob_p < .05)), nc = n(), .groups = "drop")
trm <- rd("influence_trimming.csv") %>% filter(trim != "none") %>% mutate(v = rs(median_pr, pct_sig)) %>%
  select(trim, region, transform, v) %>% pivot_wider(names_from = trim, values_from = v)
s7 <- rob %>% left_join(trm, by = c("region", "transform")) %>%
  transmute(Region = region, `Stress scaling` = lab_tr[transform], `OLS (N = 187)` = ols, `Robust MM regression (N = 187)` = robust,
            `Top 5% of stress dropped (N = 177)` = top5, `Top 10% dropped (N = 168)` = top10)
add("S7", "Influence of outlying and high-stress participants across the multiverse",
    "Cells: median partial r (% p < .05) across the 288 specifications per region and stress scaling. Robust regression: robustbase::lmrob, setting KS2014 (one non-converged fit excluded). Dropping the highest stress scores also narrows the range of stress; Table S6 gives alternatives that keep everyone.",
    s7, "S-H, S-J")

s8 <- rd("influence_cooks.csv") %>% left_join(rd("tail_leave_one_out.csv"), by = c("region", "side")) %>% left_join(rd("influence_shape.csv"), by = c("region", "side")) %>%
  transmute(`Region of interest` = roi_lab(region, side), `Partial r (p)` = paste0(fr(pr_all), " (", fp(p_all), ")"),
            `Influential (Cook's D > 4/n)` = n_influential, `r without them (p)` = paste0(fr(pr_drop_infl), " (", fp(p_drop_infl), ")"),
            `Leave-one-out r range` = paste(fr(loo_r_min), "to", fr(loo_r_max)), `Single removals changing p < .05` = n_single_drops_flip_sig,
            `Non-linearity p (spline vs linear)` = fp(nonlinearity_p))
add("S8", "Influence, stability and shape in the reference specification",
    "Reference specification: eTIV covariate; age, sex, puberty, CAT12, race and parental education; raw stress; no diagnostic group; N = 187. Leave-one-out: each participant removed in turn. Non-linearity: natural spline (3 df) vs linear stress term, F test.",
    s8, "S-I, S-K, S-L")

pool <- function(f, col, keep) rd(f) %>% group_by(region, v = .data[[col]]) %>% summarise(r = median(partial_r), s = 100 * mean(p < .05), k = n(), n = max(n), .groups = "drop") %>% filter(v %in% keep)
rc <- rd("race_coding_summary.csv") %>% filter(sample == "common")
pe <- rd("parent_educ_coding_summary.csv"); iq <- rd("iq_summary.csv") %>% filter(side == "All")
pb <- pool("puberty_sensitivity_results.csv", "puberty_adj", c("with puberty (primary)", "without puberty"))
hd <- pool("handedness_results.csv", "analysis", c("without handedness", "with handedness (LI)", "right/mixed writers only"))
row <- function(check, ver, d, nspec) d %>% transmute(region, v = rs(median_pr, pct_sig), n = as.character(n)) %>%
  mutate(Check = check, Version = ver, Specs = nspec)
s9 <- bind_rows(
  row("Race coding", "Three categories: White, non-White, unknown (multiverse)", filter(rc, coding == "three"), 288),
  row("", "Two categories (unknown race excluded)", filter(rc, coding == "binary"), 288),
  row("", "Five categories", filter(rc, coding == "detailed"), 288),
  row("Parental education", "Three levels (multiverse)", filter(pe, coding == "three"), 288),
  row("", "Two levels (four-year degree or higher vs less)", filter(pe, coding == "binary"), 288),
  row("Puberty", "Adjusted (primary)", pb %>% filter(v == "with puberty (primary)") %>% rename(median_pr = r, pct_sig = s), 576),
  row("", "Not adjusted", pb %>% filter(v == "without puberty") %>% rename(median_pr = r, pct_sig = s), 576),
  row("IQ (WASI-II)", "Not adjusted (primary)", filter(iq, analysis == "without IQ (primary)"), 576),
  row("", "Adjusted", filter(iq, analysis == "with IQ"), 576),
  row("Handedness (Chapman)", "Not adjusted (primary)", hd %>% filter(v == "without handedness") %>% rename(median_pr = r, pct_sig = s), 576),
  row("", "Laterality index adjusted", hd %>% filter(v == "with handedness (LI)") %>% rename(median_pr = r, pct_sig = s), 576),
  row("", "Right- or mixed-hand writers only", hd %>% filter(v == "right/mixed writers only") %>% rename(median_pr = r, pct_sig = s), 576)) %>%
  pivot_wider(names_from = region, values_from = v) %>% select(Check, Version, N = n, `Specifications per region` = Specs, Amygdala, Hippocampus)
stopifnot(nrow(s9) == 12)
hl <- rd("handedness_laterality.csv")
add("S9", "Other covariate choices: coding and additional adjustment",
    paste0("Cells: median partial r (% p < .05). Race and parental education rows use the 288 primary specifications per region that adjust for that covariate; other rows use all 576. ",
           "Each block compares versions on the same participants, except two-category race, which excludes the 7 participants with unknown race. ",
           "IQ: sum of age-normed WASI-II Vocabulary and Matrix Reasoning T-scores. Handedness: Chapman Handedness Inventory laterality index. ",
           "Adjusting for handedness did not change the hemisphere-difference tests (Table S4): amygdala median difference ", fr(hl$median_diff[hl$region == "Amygdala" & hl$analysis == "with handedness (LI)"]),
           " with vs ", fr(hl$median_diff[hl$region == "Amygdala" & hl$analysis == "without handedness"]), " without; no hippocampal difference reached p < .05 either way."),
    s9, "S-M, S-N, S-O, S-V, S-W, S-X")

imp <- rd("imputed_covariates_summary.csv")
pr187 <- rd("permutation_by_roi_summary.csv"); pr197 <- rd("permutation_imputed_by_roi_summary.csv")
s10 <- imp %>% filter(analysis == "complete case") %>% select(region, side, r1 = median_pr, s1 = pct_sig) %>%
  left_join(imp %>% filter(analysis == "imputed") %>% select(region, side, r2 = median_pr, s2 = pct_sig, ch = n_sig_verdict_differs), by = c("region", "side")) %>%
  left_join(pr187 %>% select(region, side, p1 = p_median_pr), by = c("region", "side")) %>%
  left_join(pr197 %>% select(region, side, p2 = p_median_pr), by = c("region", "side")) %>%
  transmute(`Region of interest` = roi_lab(region, side), `N = 187: median r (% p < .05)` = rs(r1, s1), `N = 187: permutation p` = fp(p1),
            `N = 197: median r (% p < .05)` = rs(r2, s2), `N = 197: permutation p` = fp(p2), `Specifications changing p < .05` = paste(ch, "of 192"))
add("S10", "Complete case (N = 187) vs covariates imputed (N = 197)",
    "N = 197: everyone with stress, volumes, age and sex; race, parental education and puberty imputed with mice (m = 20; imputation model includes stress and hemispheric volumes); estimates pooled by Rubin's rules, partial r on the Fisher-z scale. 192 primary specifications per region of interest. Permutation p: one-sided, for the median r, 2,000 shuffles of stress (at N = 197, applied in every imputation). Figures S13-S15.",
    s10, "S-P, S-P2")

s11 <- rd("residual_diagnostics_summary.csv") %>%
  transmute(`Region of interest` = roi_lab(region, side), `Stress scaling` = lab_tr[transform], `Shapiro-Wilk p < .05` = pc(pct_sw_p_lt_05),
            `Median W` = sub("^0", "", sprintf("%.3f", median_sw_W)), `Median residual skew` = fr(median_resid_skew, 2), `Breusch-Pagan p < .05` = pc(pct_bp_p_lt_05),
            `% p < .05, OLS` = pc(pct_sig_ols), `% p < .05, HC3` = pc(pct_sig_hc3))
add("S11", "Residual diagnostics across the primary multiverse",
    "96 specifications per row. Shapiro-Wilk test of the OLS residuals; Koenker-Breusch-Pagan test of heteroskedasticity; share of specifications with stress p < .05 using OLS standard errors vs HC3 heteroskedasticity-consistent standard errors. Regression makes no assumption about the distribution of stress itself. N = 187.",
    s11, "S-R")

sd <- rd("strain_descriptives.csv"); cr <- rd("strain_correlations.csv"); names(cr)[1] <- "label"
s12 <- sd %>% mutate(no = seq_len(n())) %>% transmute(Score = paste0(no, ". ", label), Mean = sprintf("%.1f", mean), SD = sprintf("%.1f", sd),
             Range = paste(min, "to", max), Skew = sprintf("%.2f", skew)) %>%
  bind_cols(as.data.frame(lapply(cr[, -1], function(x) ifelse(x == 1, "—", sub("^0", "", sprintf("%.2f", x))))) %>% setNames(as.character(1:6)))
stopifnot(identical(sd$label, cr$label))
add("S12", "STRAIN lifetime scores: descriptives and intercorrelations",
    "N = 187. Severity scores weight each stressor by its rated severity; total = acute life events + chronic difficulties. Columns 1-6: correlations, Pearson below the diagonal, Spearman above (Figure S2). The scores are nested and correlate .71 to .98, so the secondary analysis (Table S13) tests scoring choices, not independent constructs.",
    s12, "S-S, S-T")

s13 <- rd("strain_secondary_summary.csv") %>% mutate(side = factor(side, c("All", "Left", "Right", "Total")), v = rs(median_pr, pct_sig),
         label = factor(label, unique(label))) %>% arrange(label, side) %>% select(label, side, region, v) %>%
  pivot_wider(names_from = region, values_from = v) %>% mutate(label = ifelse(duplicated(label), "", as.character(label)),
         side = as.character(side)) %>% rename(`STRAIN score` = label, `Region of interest` = side)
stopifnot(nrow(s13) == 24)
add("S13", "Secondary analysis: each STRAIN score through the primary multiverse",
    "Each score replaces total severity in all 576 primary specifications per region (192 per region of interest), same participants and models. Cells: median partial r (% p < .05). The total-severity rows are the primary analysis. N = 187.",
    s13, "S-U")

sx <- rd("sex_moderation_summary.csv") %>% mutate(side = factor(side, c("All", "Left", "Right", "Total"))) %>% arrange(region, side) %>%
  transmute(Region = region, `Region of interest` = ifelse(side == "All", "All", as.character(side)), `Girls (n = 119): median r (% p < .05)` = rs(median_pr_girls, pct_sig_girls),
            `Boys (n = 68): median r (% p < .05)` = rs(median_pr_boys, pct_sig_boys), `Median interaction β` = fr(median_beta_interaction),
            `Smallest interaction p` = fp(min_p_interaction), `Interaction p < .05` = pc(pct_p_interaction_lt_05))
add("S14", "Sex as a moderator of the stress-volume association (exploratory)",
    "Interaction model: volume ~ stress × sex + covariates, in every primary specification; negative interaction = more negative slope in boys. Partial r within each sex: the same specification fitted separately in girls and boys, without the sex covariate. Girls reported more stress than boys (mean 58 vs 38) and made up 80% of the depression group. The interaction test has limited power.",
    sx, "S-Y")

s15 <- rd("strain_expanded_measures.csv") %>% transmute(Score = label, Family = family, Metric = metric, `% exposed` = pc(pct_nonzero), `r with total severity` = fr(r_total_severity, 2))
add("S15", "Expanded STRAIN analysis: scores used",
    "Count and severity scores for the core summary (total, acute, chronic), 10 life domains and 5 social-psychological characteristics; N = 187. The work and reproduction domains were omitted because few participants were exposed (4% and 0.5%).",
    s15, "S-Z1")

s16 <- rd("strain_expanded_results.csv") %>% filter(p_fdr < .05) %>% arrange(region, p) %>%
  transmute(Region = region, Score = label, Metric = metric, `Region of interest` = side,
            `Partial r [95% CI]` = paste0(fr(partial_r), " [", fr(pr_ci_low), ", ", fr(pr_ci_high), "]"), p = fp(p), `FDR q` = fp(p_fdr))
add("S16", "Expanded STRAIN analysis: models surviving FDR correction",
    paste0("Benjamini-Hochberg FDR (q < .05) across the 108 models per region (36 scores × left, right, total); covariates age, sex, puberty and eTIV; N = 187. ",
           sum(s16$Region == "Amygdala"), " amygdala and ", sum(s16$Region == "Hippocampus"), " hippocampal models. Figure 4 and Figure S12 show all models."),
    s16, "S-Z4")

hdsc <- rd("housing_descriptives.csv") %>% transmute(Group = phenotype, n = as.character(n), `Any housing stressor` = pc(pct_any_housing),
          `Mean housing count` = sprintf("%.2f", mean_count), `Mean total stress severity` = sprintf("%.1f", mean_total_stress))
hdsc <- hdsc %>% mutate(Group = factor(Group, c("Control", "Anxiety", "Depression", "All"))) %>% arrange(Group)
stopifnot(nrow(hdsc) == 4, !anyNA(hdsc$Group))
hres <- rd("housing_check_results.csv") %>% filter(metric == "Count") %>%
  mutate(Model = sub("^[0-9]+[a-z]?\\. ", "", check), Model = sub("^Within ", "Within ", Model),
         ord = match(check, unique(check)), roi = roi_lab(region, side), v = paste0(fr(partial_r), " (", fp(p), ")"))
hck <- hres %>% select(ord, Model, N = n, roi, v) %>% pivot_wider(names_from = roi, values_from = v) %>%
  mutate(ord = ifelse(grepl("^Within", Model), min(ord[grepl("^Within", Model)]) + match(sub("Within ", "", Model), c("Control", "Anxiety", "Depression")) / 10, ord)) %>%
  arrange(ord) %>% select(-ord) %>% mutate(N = as.character(N)) %>%
  select(Model, N, `Left amygdala`, `Right amygdala`, `Total amygdala`, `Left hippocampus`, `Right hippocampus`, `Total hippocampus`)
stopifnot(nrow(hck) == 15, !anyNA(hck))
add("S17", "Housing-domain stress",
    "Panel B: partial r (p) between the STRAIN housing stressor count and each region of interest. Base covariates: age, sex, puberty, eTIV; each row adds to or changes the base model. Other STRAIN stress = total severity minus housing severity. Exposed only = participants with any housing stressor (tests dose among the exposed).",
    NULL, "S-Z5, S-Z6", panels = list(`A. Housing stress by diagnostic group (N = 187)` = hdsc, `B. Checks on the housing association (stressor count)` = hck))

s18 <- rd("strain_expanded_imputed_comparison.csv") %>%
  transmute(Region = region, Sample = ifelse(N == 187, "Complete case", "Puberty imputed"), N, `Median r` = fr(median_pr), `Permutation p (median)` = fp(p_median_pr),
            `Models p < .05` = paste(n_sig_neg, "of 108"), `Permutation p (count)` = fp(p_n_sig_neg), `Models FDR q < .05` = n_fdr, `Permutation p (FDR count)` = fp(p_n_fdr))
add("S18", "Expanded STRAIN analysis: permutation tests at N = 187 and N = 197",
    paste0("108 models per region (36 scores × 3 regions of interest), covariates age, sex, puberty and eTIV. N = 197: everyone with stress, volumes, age and sex, puberty imputed for 3 (m = 20, Rubin's rules). Permutation: all 36 scores shuffled together across participants (keeping their correlations), 2,000 times; one-sided p. ",
    "Permutation p (FDR count) = 1.000 for the hippocampus at N = 197 because no hippocampal model passed FDR, so every shuffle is at least as extreme as the observed count of 0."),
    s18, "S-Z7 (absorbs S-Z3)")

writeLines(c("# Supplementary tables (revised, 2026-12-04) — IMAG-26-0806", "",
             "Built by analysis/64_tables.R from output/. Numbers S1-S18 are provisional; final numbers follow first citation in the text. supplement_tables_map.csv maps each table to the provisional letters it replaces.", "", out),
           file.path(sup, "supplement_tables_revised.md"))
write.csv(map, file.path(sup, "supplement_tables_map.csv"), row.names = FALSE)
owd <- setwd(sup); system2("pandoc", c("supplement_tables_revised.md", "-o", "supplement_tables_revised.docx")); setwd(owd)
owd <- setwd(man); system2("pandoc", c("table2.md", "-o", "table2.docx")); setwd(owd)
print(map, row.names = FALSE)
cat("Wrote supplement_tables_revised.md/.docx and table2.md/.docx\n")
