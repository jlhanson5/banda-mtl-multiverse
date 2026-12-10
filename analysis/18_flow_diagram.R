# =============================================================================
# 18_flow_diagram.R  —  STROBE-style participant flow diagram (supplement)
# Run from the project root. Counts are computed from the data, not typed in.
# Writes output/flow_diagram.png and output/flow_counts.csv.
# =============================================================================

source("analysis/00_data.R")
suppressPackageStartupMessages(library(ggplot2))
out_dir <- "output"

nd <- read.delim("data/nda_raw/ndar_subject01.txt", stringsAsFactors = FALSE)[-1, ]
enrolled <- unique(nd$src_subject_id)
a  <- data_all
s0 <- length(enrolled)
s1 <- nrow(a)                                             # usable structural MRI
b1 <- a[complete.cases(a[, c("stressth", fixed_covs)]), ]  # stress, age, sex
b2 <- b1[!is.na(b1$race_cat), ]                           # demographics record
b3 <- b2[!is.na(b2$parent_educ_3level), ]                 # parental education
b4 <- b3[!is.na(b3$puberty_mean), ]                       # T1 puberty
stopifnot(nrow(b4) == nrow(data_common))
n_avail_max <- max(read.csv(file.path(out_dir, "core_multiverse_results.csv")) %>%
                     filter(sample == "available") %>% pull(n))

counts <- tibble(
  step = c("Enrolled", "Usable structural MRI", "STRAIN, age and sex",
           "Demographics record", "Parental education", "Pubertal stage at imaging visit"),
  n = c(s0, s1, nrow(b1), nrow(b2), nrow(b3), nrow(b4)))
counts$excluded <- c(NA, -diff(counts$n))
write.csv(counts, file.path(out_dir, "flow_counts.csv"), row.names = FALSE)
print(counts)

g <- table(data_common$phenotype)

# --- Layout ----------------------------------------------------------------------
main <- tibble(
  y = c(10, 8, 6, 4, 2, 0),
  label = c(
    sprintf("Enrolled in BANDA\nN = %d", s0),
    sprintf("Usable structural MRI (FreeSurfer 7.1 aseg)\nN = %d", s1),
    sprintf("STRAIN stress, age and sex available\nN = %d", nrow(b1)),
    sprintf("Demographics record available\nN = %d", nrow(b2)),
    sprintf("Parental education available\nN = %d", nrow(b3)),
    sprintf("Analytic sample: complete data on all variables\nN = %d\n(Control %d, Anxiety %d, Depression %d)",
            nrow(b4), g["Control"], g["Anxiety"], g["Depression"])))
excl <- tibble(
  y = c(9, 7, 5, 3, 1),
  label = c(
    sprintf("Excluded: n = %d\nunusable or missing structural MRI\n(motion / image quality)", s0 - s1),
    sprintf("Excluded: n = %d\nno STRAIN or demographic data\n(cannot be imputed: no stress score)", s1 - nrow(b1)),
    sprintf("Excluded: n = %d\nno demographics record\n(race and parental education missing)*", nrow(b1) - nrow(b2)),
    sprintf("Excluded: n = %d\nparental education missing*", nrow(b2) - nrow(b3)),
    sprintf("Excluded: n = %d\nno pubertal assessment at T1*", nrow(b3) - nrow(b4))))
side <- tibble(
  y = c(-2.3, -2.3),
  x = c(-1.6, 1.6),
  label = c(
    sprintf("Sensitivity: available-case\neach model uses everyone with its\nvariables (N = %d to %d)", nrow(b4), n_avail_max),
    sprintf("Sensitivity: multiple imputation\n*covariates imputed for these %d\n(N = %d; Table S14)", nrow(b1) - nrow(b4), nrow(b1))))

bw <- 3.1; bh <- .62; ex <- 3.7; ew <- 2.5
p <- ggplot() +
  # arrows down the main column
  geom_segment(data = tibble(y = main$y[-6] - bh, yend = main$y[-1] + c(rep(bh, 4), .8)),
               aes(x = 0, xend = 0, y = y, yend = yend),
               arrow = arrow(length = unit(2.2, "mm"), type = "closed"), colour = "grey30") +
  # arrows to exclusion boxes
  geom_segment(data = excl, aes(x = 0, xend = ex - ew / 2, y = y, yend = y),
               arrow = arrow(length = unit(2.2, "mm"), type = "closed"), colour = "grey30") +
  # arrows to sensitivity boxes
  geom_segment(data = side, aes(x = 0, xend = x, y = -bh - .05, yend = y + .62),
               arrow = arrow(length = unit(2.2, "mm"), type = "closed"),
               colour = "grey50", linetype = "22") +
  geom_rect(data = main, aes(xmin = -bw / 2, xmax = bw / 2, ymin = y - bh, ymax = y + bh),
            fill = "white", colour = "grey20", linewidth = .5) +
  geom_rect(data = main %>% slice(6), aes(xmin = -bw / 2, xmax = bw / 2, ymin = y - .8, ymax = y + .8),
            fill = "grey93", colour = "grey10", linewidth = .8) +
  geom_rect(data = excl, aes(xmin = ex - ew / 2, xmax = ex + ew / 2, ymin = y - bh, ymax = y + bh),
            fill = "grey97", colour = "grey45", linewidth = .4) +
  geom_rect(data = side, aes(xmin = x - 1.45, xmax = x + 1.45, ymin = y - .62, ymax = y + .62),
            fill = "white", colour = "grey55", linewidth = .4, linetype = "22") +
  geom_text(data = main, aes(0, y, label = label), size = 3.1, lineheight = .95) +
  geom_text(data = excl, aes(ex, y, label = label), size = 2.7, lineheight = .95, colour = "grey15") +
  geom_text(data = side, aes(x, y, label = label), size = 2.6, lineheight = .95, colour = "grey20") +
  coord_cartesian(xlim = c(-3.2, 5.1), ylim = c(-3.1, 10.8), expand = FALSE) +
  labs(title = "Participant flow") +
  theme_void(base_size = 10) +
  theme(plot.title = element_text(face = "bold", hjust = .02),
        plot.background = element_rect(fill = "white", colour = NA))
ggsave(file.path(out_dir, "flow_diagram.png"), p, width = 7.5, height = 8.5, dpi = 300)
message("Wrote ", file.path(out_dir, "flow_diagram.png"))
