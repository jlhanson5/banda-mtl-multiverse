suppressPackageStartupMessages({library(dplyr);library(tidyr);library(purrr);library(readr);library(broom)})
D <- "data/"
a <- read.csv(paste0(D,"BANDA_aseg_stats.txt"), sep="")
a$src_subject_id <- gsub("_MR","",gsub("sub-","",a$Measure.volume))
c12 <- read.csv(paste0(D,"BANDA_CAT12_Grades.csv")); c12$src_subject_id <- c12$BANDA_ID
s <- read.csv(paste0(D,"strain01_edited.txt"))
data <- left_join(a, c12, by="src_subject_id") %>% left_join(s, by="src_subject_id") %>%
  mutate(Total.Amygdala=Left.Amygdala+Right.Amygdala, Total.Hippocampus=Left.Hippocampus+Right.Hippocampus)
demo <- suppressMessages(read_tsv(paste0(D,"demographics02_edited.txt"), show_col_types=FALSE)) %>% group_by(src_subject_id) %>% slice(1) %>% ungroup() %>%
  mutate(race_binary=case_when(race=="White"~0L, race %in% c("Asian","Black or African American","More than one race")~1L, TRUE~NA_integer_),
         parent_educ_3level=factor(case_when(demo_parent_educ %in% 1:4~1L, demo_parent_educ==5~2L, demo_parent_educ %in% 6:8~3L, TRUE~NA_integer_), levels=1:3))
tan <- read.csv(paste0(D,"tanner_sms01_edited.txt"), sep="\t") %>% group_by(src_subject_id) %>% slice(1) %>% ungroup() %>%
  mutate(across(c(tsf1,tsf2,tsf3,tsftsg,tsftphg), as.numeric)) %>% rowwise() %>%
  mutate(puberty_mean=mean(c(tsf1,tsf2,tsf3,tsftsg,tsftphg),na.rm=TRUE), puberty_mean=ifelse(is.nan(puberty_mean),NA,puberty_mean)) %>% ungroup()
data <- data %>% left_join(demo %>% select(src_subject_id,race_binary,parent_educ_3level), by="src_subject_id") %>%
  left_join(tan %>% select(src_subject_id,puberty_mean), by="src_subject_id")
