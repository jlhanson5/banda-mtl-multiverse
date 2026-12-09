# =============================================================================
# 14_table1.R  —  Revised Table 1: analytic sample characteristics
# Run from the project root. Describes the common complete-case sample used in
# every primary model (N = 187), overall and by diagnostic group, with tests of
# group differences. Writes output/table1.{csv,md,docx}.
# 2026-12-04, Jamie: Table 1 "should have some info about clinical groups" -> added
# CBCL internalizing (parent report, T1) and current K-SADS diagnoses (T1).
# 2026-12-04, Jamie: "Apply all" (table review) -> full race categories, whole-number %, section headings,
# age to 1 decimal, K-SADS denominators and a group-rule placeholder in the note.
# 2026-12-04, Jamie: "Look it up" -> placeholder replaced with the BANDA rule (Hubbard et al., 2020) and the counts that fit it.
# =============================================================================

source("analysis/00_data.R")
suppressPackageStartupMessages({ library(readr); library(knitr) })
out_dir <- "output"
D <- "data/"

eth <- read_tsv(paste0(D, "demographics02_edited.txt"), show_col_types = FALSE) %>%
  filter(visit == "T1") %>% distinct(src_subject_id, .keep_all = TRUE) %>%
  transmute(src_subject_id, ethnicity = factor(ethnicity,
            c("Not Hispanic or Latino", "Hispanic or Latino")))
d <- data_common %>% left_join(eth, by = "src_subject_id") %>%
  mutate(age_years = interview_age / 12,
         sex = factor(sex, c("F", "M"), c("Female", "Male")),
         parent_educ_3level = factor(parent_educ_3level,
                                     rev(levels(parent_educ_3level))),
         eTIV_cm3 = eTIV / 1000)
groups <- c("Control", "Anxiety", "Depression")

# --- Clinical characteristics (added 2026-12-04) -------------------------------
FB <- "data/nda_raw/"
t1 <- function(file) { x <- read.delim(paste0(FB, file), stringsAsFactors = FALSE)[-1, ]
  x <- x[x$visit == "T1", ]; x[!duplicated(x$src_subject_id), ] }
cbcl <- t1("cbcl01.txt") %>% transmute(src_subject_id,
  cbcl_int = suppressWarnings(as.numeric(cbcl_internal_raw)), cbcl_int = ifelse(cbcl_int >= 999, NA, cbcl_int))
# K-SADS-PL current diagnoses, T1. NDA ksads_diagnoses01 dictionary (checked 2026-12-04): 0 = incomplete
# information (treated as missing), 1 = not present, 2 = sub-clinical, 3 = present, just meets criteria,
# 4 = present, severe. 3 and 4 both count as a current diagnosis.
dx_vars <- c(mdd = "mddcurrent", dysthymia = "dysthymiacurrent", depnos = "depnoscurrent", gad = "gadcurrent",
             social = "socialphobiacurrent", specific = "simplephobiacurrent", panic = "panicdisordercurrent",
             separation = "separationcurrent", ocd = "ocdcurrent", ptsd = "ptsdcurrent", adhd = "adhdcurrent")
ks <- t1("ksads_diagnoses01.txt")[, c("src_subject_id", dx_vars)]
for (v in dx_vars) { z <- suppressWarnings(as.numeric(ks[[v]])); ks[[v]] <- ifelse(is.na(z) | z == 0, NA, z >= 3) }
names(ks) <- c("src_subject_id", paste0("dx_", names(dx_vars)))
ks <- ks %>% mutate(dx_anyanx = dx_gad | dx_social | dx_specific | dx_panic | dx_separation,
                    dx_anydep = dx_mdd | dx_dysthymia | dx_depnos, dx_both = dx_anyanx & dx_anydep)
d <- d %>% left_join(cbcl, by = "src_subject_id") %>% left_join(ks, by = "src_subject_id")
dx_row <- function(var, label) { x <- d[[var]]; g <- d$phenotype
  f <- function(i) { k <- sum(x[i], na.rm = TRUE); n <- sum(!is.na(x[i]))
    sprintf("%d (%.0f%%)", k, 100 * k / n) }
  tibble(Characteristic = paste0("\u2003", label), Overall = f(TRUE), Control = f(g == "Control"),
         Anxiety = f(g == "Anxiety"), Depression = f(g == "Depression"), p = "") }

med <- function(x, dg = 2) { f <- paste0("%.", dg, "f")
  sprintf(paste0(f, " (", f, ", ", f, ")"), median(x, na.rm = TRUE),
          quantile(x, .25, na.rm = TRUE), quantile(x, .75, na.rm = TRUE)) }
pct <- function(x, lv) { k <- sum(x == lv, na.rm = TRUE); n <- sum(!is.na(x))
  sprintf("%d (%.0f%%)", k, 100 * k / n) }   # whole-number percentages (review, 2026-12-04)
head_row <- function(label) tibble(Characteristic = paste0("**", label, "**"), Overall = "", Control = "", Anxiety = "", Depression = "", p = "")
fmt_p <- function(p) ifelse(p < .001, "< .001", sub("^0", "", sprintf("%.3f", p)))

cont_row <- function(var, label, dg = 2) {
  cells <- c(med(d[[var]], dg), sapply(groups, function(g) med(d[[var]][d$phenotype == g], dg)))
  p <- kruskal.test(d[[var]] ~ d$phenotype)$p.value
  tibble(Characteristic = label, Overall = cells[1], Control = cells[2],
         Anxiety = cells[3], Depression = cells[4], p = fmt_p(p))
}
cat_rows <- function(var, label) {
  x <- droplevels(d[[var]]); tab <- table(x, d$phenotype)
  p <- if (any(suppressWarnings(chisq.test(tab))$expected < 5))
    fisher.test(tab, simulate.p.value = TRUE, B = 1e5)$p.value else chisq.test(tab)$p.value
  miss <- sum(is.na(x))
  bind_rows(
    tibble(Characteristic = paste0(label, if (miss) paste0(" (missing n = ", miss, ")")),
           Overall = "", Control = "", Anxiety = "", Depression = "", p = fmt_p(p)),
    map_dfr(levels(x), function(lv) tibble(
      Characteristic = paste0("\u2003", lv), Overall = pct(x, lv),
      Control = pct(x[d$phenotype == "Control"], lv),
      Anxiety = pct(x[d$phenotype == "Anxiety"], lv),
      Depression = pct(x[d$phenotype == "Depression"], lv), p = "")))
}

set.seed(20261202)
tab <- bind_rows(
  tibble(Characteristic = "N", Overall = as.character(nrow(d)),
         Control = as.character(sum(d$phenotype == "Control")),
         Anxiety = as.character(sum(d$phenotype == "Anxiety")),
         Depression = as.character(sum(d$phenotype == "Depression")), p = ""),
  head_row("Demographics"),
  cont_row("age_years", "Age, years", 1),
  cat_rows("sex", "Sex"),
  cat_rows("race_detail", "Race"),   # full categories shown; models use White / non-White / unknown (race_cat)
  cat_rows("ethnicity", "Ethnicity"),
  cat_rows("parent_educ_3level", "Parental education"),
  head_row("Development and stress"),
  cont_row("puberty_mean", "Pubertal stage (T1, mean of 4 items)"),
  cont_row("stressth", "STRAIN lifetime stressor severity", 0),
  cont_row("stressct", "STRAIN lifetime stressor count", 0),
  head_row("Clinical"),
  cont_row("cbcl_int", paste0("CBCL internalizing, raw (parent report)", if (any(is.na(d$cbcl_int))) paste0(" (missing n = ", sum(is.na(d$cbcl_int)), ")")), 0),
  tibble(Characteristic = paste0("Current K-SADS diagnosis (missing n = 0 to ", max(colSums(is.na(d[, grep("^dx_", names(d))]))), ")"),
         Overall = "", Control = "", Anxiety = "", Depression = "", p = ""),
  dx_row("dx_mdd", "Major depressive disorder"), dx_row("dx_dysthymia", "Persistent depressive disorder (dysthymia)"),
  dx_row("dx_gad", "Generalized anxiety disorder"), dx_row("dx_social", "Social anxiety disorder"),
  dx_row("dx_specific", "Specific phobia"), dx_row("dx_panic", "Panic disorder"),
  dx_row("dx_separation", "Separation anxiety disorder"), dx_row("dx_ocd", "Obsessive-compulsive disorder"),
  dx_row("dx_ptsd", "Posttraumatic stress disorder"), dx_row("dx_adhd", "ADHD"),
  dx_row("dx_anyanx", "Any anxiety disorder (GAD, social, specific, panic, separation)"),
  dx_row("dx_both", "Depressive and anxiety disorder (comorbid)"),
  head_row("Imaging"),
  cont_row("CAT12_Grade", "CAT12 image-quality grade", 3),
  cont_row("eTIV_cm3", "eTIV, cm\u00b3", 0))
names(tab)[names(tab) == "Overall"] <- paste0("Overall (N = ", nrow(d), ")")

dxn <- d[, grep("^dx_", names(d))]
den <- function(i) { n <- colSums(!is.na(dxn[i, , drop = FALSE])); if (min(n) == max(n)) min(n) else paste0(min(n), "-", max(n)) }
dx_den <- paste0("overall ", den(TRUE), "; control ", den(d$phenotype == "Control"), ", anxiety ", den(d$phenotype == "Anxiety"),
                 ", depression ", den(d$phenotype == "Depression"))
# BANDA group rule (Hubbard et al., 2020, NeuroImage: Clinical 27:102240, section 4.2; looked up 2026-12-04 at Jamie's request).
# The shared file has no adjustment-disorder ratings (column empty), so that qualifying diagnosis cannot be checked here.
dep <- d$phenotype == "Depression"; n_dep <- sum(dep)
n_dep_q <- sum(dep & (d$dx_mdd %in% TRUE | d$dx_dysthymia %in% TRUE | d$dx_depnos %in% TRUE))
n_dep_none <- sum(dep & d$dx_mdd %in% FALSE & d$dx_dysthymia %in% FALSE & d$dx_depnos %in% FALSE)
n_dep_miss <- n_dep - n_dep_q - n_dep_none
n_anx_dep <- sum(d$phenotype == "Anxiety" & d$dx_anydep %in% TRUE)
stopifnot(sum(d$phenotype == "Control" & (d$dx_anydep %in% TRUE | d$dx_anyanx %in% TRUE)) == 0)
note <- paste0(
  "Median (Q1, Q3) or n (%). Percentages among non-missing responses. p: Kruskal-Wallis ",
  "test (continuous) or chi-square test (categorical; Fisher's exact test with simulated p, ",
  "100,000 replicates, when any expected count < 5) across diagnostic groups. ",
  "Analytic sample = participants with usable structural MRI (N = ", nrow(data_all), ") ",
  "and complete data on stress, age, sex, CAT12 grade, race, parental education, puberty ",
  "and diagnostic group (N = ", nrow(d), "). Diagnostic group is the BANDA study classification. ",
  "Current diagnoses: K-SADS-PL at the first visit, counted when present (just meeting criteria or severe); ",
  "participants may have more than one; denominators are participants with a usable K-SADS rating (", dx_den, "). ",
  "Diagnoses are not tested across groups because groups were defined by them. ",
  "BANDA groups (Hubbard et al., 2020): depression = DSM-5 criteria for a current depressive disorder (major depressive disorder, ",
  "dysthymia, unspecified depressive disorder or adjustment disorder with depressed mood), with or without anxiety; anxiety = at least one ",
  "anxiety disorder and no current depressive disorder; control = no current DSM-5 disorder and no history of anxiety or depression. ",
  "In the first-visit K-SADS ratings, ", n_dep_q, " of ", n_dep, " participants in the depression group had a current depressive disorder, ",
  n_dep_none, " had none rated (adjustment disorder is not recorded in the shared data) and ", n_dep_miss, " had no usable rating; ",
  n_anx_dep, " in the anxiety group had a current depressive disorder. ",
  "Race is shown in full; models code race as White, non-White or unknown.")
write.csv(tab, file.path(out_dir, "table1.csv"), row.names = FALSE)
md <- c("Table 1. Characteristics of the analytic sample, overall and by diagnostic group", "",
        kable(tab, format = "pipe", align = c("l", rep("c", 5))), "", note)
writeLines(md, file.path(out_dir, "table1.md"))
if (nzchar(Sys.which("pandoc")))
  system2("pandoc", c(file.path(out_dir, "table1.md"), "-o", file.path(out_dir, "table1.docx")))
cat(md, sep = "\n")
