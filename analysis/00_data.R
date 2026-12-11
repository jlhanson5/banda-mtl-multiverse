# =============================================================================
# 00_data.R  —  Shared data preparation for the revised BANDA MTL multiverse
# Run all analysis scripts from the repository root.
# Produces two objects:
#   data_all    : every participant with usable structural MRI (N = 203)
#   data_common : complete cases on stress, all ROIs and head-size measures,
#                 age, sex, puberty, CAT12, race, parental education and
#                 diagnostic group (N = 187); the analytic sample
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(purrr); library(readr)
})

D <- "data/"

# --- Neuroimaging (FreeSurfer 7.1 aseg) + CAT12 image-quality grade ----------
aseg <- read.csv(paste0(D, "BANDA_aseg_stats.txt"), sep = "")
aseg$src_subject_id <- gsub("_MR", "", gsub("sub-", "", aseg$Measure.volume))

cat12 <- read.csv(paste0(D, "BANDA_CAT12_Grades.csv"))
cat12$src_subject_id <- cat12$BANDA_ID

strain <- read.csv(paste0(D, "strain01_edited.txt"))

# --- Demographics ------------------------------------------------------------
demo <- read_tsv(paste0(D, "demographics02_edited.txt"), show_col_types = FALSE) %>%
  group_by(src_subject_id) %>% slice(1) %>% ungroup() %>%
  mutate(
    # White (0) vs. non-White (1); "Unknown or not reported" -> NA
    race_binary = case_when(
      race == "White" ~ 0L,
      race %in% c("Asian", "Black or African American", "More than one race") ~ 1L,
      TRUE ~ NA_integer_),
    # Race as used in the multiverse: "Unknown or not
    # reported" kept as its own category so those participants are retained.
    # Only participants with no demographics record are missing.
    race_cat = factor(case_when(
      race == "White" ~ "White",
      race %in% c("Asian", "Black or African American", "More than one race") ~ "Non-White",
      race == "Unknown or not reported" ~ "Unknown/not reported",
      TRUE ~ NA_character_),
      levels = c("White", "Non-White", "Unknown/not reported")),
    # Detailed categories, used in the race-coding check (06) and Table 1 (13)
    race_detail = factor(ifelse(race == "Unknown or not reported",
                                "Unknown/not reported", race),
                         levels = c("White", "More than one race",
                                    "Black or African American", "Asian",
                                    "Unknown/not reported")),
    # Parental education, 3 levels. 0 = 8th grade or less -> NA (n = 2)
    parent_educ_3level = factor(
      case_when(demo_parent_educ %in% 1:4 ~ 1L,
                demo_parent_educ == 5     ~ 2L,
                demo_parent_educ %in% 6:8 ~ 3L,
                TRUE ~ NA_integer_),
      levels = 1:3,
      labels = c("<=HS/Vocational", "Some college", "4-yr or higher"))
  )

# --- Puberty: T1 (imaging visit), mean of the four stage items --------------
# The file is not ordered by visit, so the T1 row is selected explicitly (the
# submitted analysis took the first row, which was often a later visit).
# tsf3 ("how fast has your body changed in the past six months") is a rate,
# not a stage, and is dropped (alpha .58 with it, .72 without).
tanner <- read.csv(paste0(D, "tanner_sms01_edited.txt"), sep = "\t") %>%
  filter(visit == "T1") %>%
  group_by(src_subject_id) %>% slice(1) %>% ungroup() %>%
  mutate(across(c(tsf1, tsf2, tsftsg, tsftphg),
                ~ suppressWarnings(as.numeric(.x)))) %>%
  rowwise() %>%
  mutate(puberty_mean = mean(c(tsf1, tsf2, tsftsg, tsftphg), na.rm = TRUE),
         puberty_mean = ifelse(is.nan(puberty_mean), NA_real_, puberty_mean)) %>%
  ungroup()

# --- Clinical phenotype (Anxiety / Depression / Control) ---------------------
ndar_path <- paste0(D, "ndar_subject01_edited.txt")
ndar_sep  <- if (grepl("\t", readLines(ndar_path, n = 1))) "\t" else ","
ndar <- read.delim(ndar_path, sep = ndar_sep) %>%
  distinct(src_subject_id, .keep_all = TRUE) %>%
  select(src_subject_id, phenotype)

# --- Merge -------------------------------------------------------------------
data_all <- aseg %>%
  left_join(cat12  %>% select(src_subject_id, CAT12_Grade), by = "src_subject_id") %>%
  left_join(strain, by = "src_subject_id") %>%
  left_join(demo %>% select(src_subject_id, race_binary, race_cat, race_detail, parent_educ_3level),
            by = "src_subject_id") %>%
  left_join(tanner %>% select(src_subject_id, puberty_mean), by = "src_subject_id") %>%
  left_join(ndar, by = "src_subject_id") %>%
  mutate(
    Total.Amygdala    = Left.Amygdala    + Right.Amygdala,
    Total.Hippocampus = Left.Hippocampus + Right.Hippocampus,
    eTIV              = EstimatedTotalIntraCranialVol,
    sex               = factor(sex),
    # Diagnostic group; Control is the reference level
    phenotype         = factor(phenotype, levels = c("Control", "Anxiety", "Depression"))
  )

roi_vars    <- c("Left.Amygdala", "Right.Amygdala", "Total.Amygdala",
                 "Left.Hippocampus", "Right.Hippocampus", "Total.Hippocampus")
headsize    <- c("eTIV", "BrainSegVol", "TotalGrayVol")
fixed_covs  <- c("interview_age", "sex")
# Covariates required for the common sample (puberty is in every model, not a fork)
fork_covs   <- c("CAT12_Grade", "race_cat", "parent_educ_3level", "puberty_mean",
                 "phenotype")
strain_vars <- c("stressth", "stressct", "evntct", "diffct", "evntth", "diffth")

data_common <- data_all %>%
  filter(if_all(all_of(c("stressth", roi_vars, headsize, fixed_covs, fork_covs)),
                ~ !is.na(.x)))

message("data_all N = ", nrow(data_all), "; data_common N = ", nrow(data_common))
