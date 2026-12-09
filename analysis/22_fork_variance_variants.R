# =============================================================================
# 22_fork_variance_variants.R  —  Design variants of panel A of the fork
# variance figure (22). Jamie, 2026-12-02: "I like How much of the variation
# each fork causes. Can you give me a few variations of this?"
# Run from the project root after 01-02. Writes output/fork_variance_v1-v4.png.
#   v1  Small multiples: one sorted bar panel per region.
#   v2  Dumbbell: both regions on one line per fork.
#   v3  100% stacked bar per region (composition).
#   v4  In units of r: how far the median partial r moves when the fork
#       changes (range of the option medians), so the two regions' different
#       total spread is visible.
# =============================================================================

suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(ggplot2) })
o <- "output"
col <- c(Amygdala = "#257de0", Hippocampus = "#f47230")
core <- read.csv(file.path(o, "core_multiverse_results.csv")) %>% filter(sample == "common", primary)
vd   <- read.csv(file.path(o, "variance_decomposition.csv"))
sds  <- core %>% group_by(region) %>% summarise(sd = sd(partial_r))

fork_lab <- c("ROI (left/right/total)" = "ROI", "Head-size method" = "Head-size correction",
              "Diagnostic group" = "Diagnostic group", "Stress transform" = "Stress transform",
              "Parental education" = "Parental education", "CAT12" = "CAT12 quality",
              "Race" = "Race", "Interactions" = "Interactions among forks")
vd <- vd %>% mutate(fork = fork_lab[node])
ord <- vd %>% filter(node != "Interactions") %>% group_by(fork) %>% summarise(m = mean(pct_variance)) %>%
  arrange(desc(m)) %>% pull(fork)
ord <- c(ord, "Interactions among forks")
pct_lab <- function(x) ifelse(x >= .5, sprintf("%.0f%%", x), "<1%")
base_theme <- theme_minimal(base_size = 10) +
  theme(panel.grid.minor = element_blank(), plot.subtitle = element_text(size = 8.5, colour = "grey30"),
        plot.title = element_text(face = "bold"))
sub_sd <- sprintf("576 specifications per region. Total SD of partial r: amygdala %.3f, hippocampus %.3f.",
                  sds$sd[1], sds$sd[2])

# --- v1: small multiples, each region sorted ------------------------------------------
v1 <- vd %>% group_by(region) %>%
  mutate(fork_r = factor(paste(fork, region, sep = "___"),
                         rev(paste(c(setdiff(fork[order(-pct_variance)], "Interactions among forks"),
                                     "Interactions among forks"), region[1], sep = "___")))) %>% ungroup()
p1 <- ggplot(v1, aes(pct_variance, fork_r, fill = region,
                     alpha = fork == "Interactions among forks")) +
  geom_col(width = .7) +
  geom_text(aes(label = pct_lab(pct_variance)), hjust = -.15, size = 3, colour = "grey15", alpha = 1) +
  facet_wrap(~ region, scales = "free_y") +
  scale_y_discrete(labels = function(x) sub("___.*", "", x)) +
  scale_fill_manual(values = col, guide = "none") +
  scale_alpha_manual(values = c(`FALSE` = 1, `TRUE` = .35), guide = "none") +
  scale_x_continuous(limits = c(0, 75), labels = function(x) paste0(x, "%"), expand = expansion(mult = c(0, .02))) +
  labs(title = "How much of the variation in the estimate each fork causes",
       subtitle = paste0(sub_sd, "\nEach region sorted by its own largest source; pale bar = interactions."),
       x = "% of between-specification variance in partial r", y = NULL) +
  base_theme + theme(panel.grid.major.y = element_blank(), strip.text = element_text(face = "bold", size = 10.5),
                     panel.spacing.x = unit(2, "lines"))
ggsave(file.path(o, "fork_variance_v1_small_multiples.png"), p1, width = 9, height = 3.8, dpi = 300, bg = "white")

# --- v2: dumbbell -----------------------------------------------------------------------
v2 <- vd %>% mutate(fork = factor(fork, rev(ord)))
seg <- v2 %>% select(fork, region, pct_variance) %>% pivot_wider(names_from = region, values_from = pct_variance)
p2 <- ggplot(v2, aes(pct_variance, fork)) +
  geom_segment(data = seg, aes(x = Amygdala, xend = Hippocampus, y = fork, yend = fork),
               colour = "grey80", linewidth = 1.6) +
  geom_point(aes(colour = region), size = 3.4) +
  geom_text(data = v2 %>% group_by(fork) %>% mutate(right = pct_variance == max(pct_variance)) %>% ungroup() %>%
              filter(pct_variance >= 2),
            aes(label = pct_lab(pct_variance), hjust = ifelse(right, -.45, 1.45)), size = 2.9, colour = "grey15") +
  scale_colour_manual(values = col, name = NULL) +
  scale_x_continuous(limits = c(-4, 75), breaks = seq(0, 75, 25), labels = function(x) paste0(x, "%")) +
  labs(title = "How much of the variation in the estimate each fork causes",
       subtitle = paste0(sub_sd, "\nUnlabelled points < 2%."),
       x = "% of between-specification variance in partial r", y = NULL) +
  base_theme + theme(panel.grid.major.y = element_line(colour = "grey94"), legend.position = "top",
                     legend.justification = "left")
ggsave(file.path(o, "fork_variance_v2_dumbbell.png"), p2, width = 7.5, height = 4.2, dpi = 300, bg = "white")

# --- v3: 100% stacked ------------------------------------------------------------------
grp <- c("ROI", "Head-size correction", "Diagnostic group", "Interactions among forks")
v3 <- vd %>% mutate(part = ifelse(fork %in% grp, fork, "Other forks (transform, covariates)")) %>%
  group_by(region, part) %>% summarise(pct = sum(pct_variance), .groups = "drop") %>%
  mutate(part = factor(part, c(grp[1:3], "Other forks (transform, covariates)", grp[4])))
greys <- c("#2b2b2b", "#5e5e5e", "#8f8f8f", "#bdbdbd", "#e3e3e3")
# segments drawn as explicit rectangles so each label sits on its own segment
v3 <- v3 %>% arrange(region, part) %>% group_by(region) %>%
  mutate(xmax = cumsum(pct), xmin = xmax - pct, y = ifelse(region == "Amygdala", 2, 1)) %>% ungroup()
short <- c(ROI = "ROI", `Head-size correction` = "Head-size\ncorrection",
           `Diagnostic group` = "Diagnostic\ngroup", `Other forks (transform, covariates)` = "Other",
           `Interactions among forks` = "Interactions\namong forks")
p3 <- ggplot(v3) +
  geom_rect(aes(xmin = xmin, xmax = xmax, ymin = y - .3, ymax = y + .3, fill = part),
            colour = "white", linewidth = .8) +
  geom_text(aes(x = (xmin + xmax) / 2, y = y,
                label = case_when(pct >= 10 ~ sprintf("%s\n%.0f%%", short[as.character(part)], pct),
                                  pct >= 5 ~ sprintf("%.0f%%", pct), TRUE ~ ""),
                colour = as.integer(part) <= 2), size = 2.6, lineheight = .9) +
  scale_fill_manual(values = setNames(greys, levels(v3$part)), name = NULL) +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "grey10"), guide = "none") +
  scale_x_continuous(labels = function(x) paste0(x, "%"), expand = c(0, 0)) +
  scale_y_continuous(breaks = 1:2, labels = c("Hippocampus", "Amygdala")) +
  labs(title = "Where the variation in the estimate comes from",
       subtitle = paste0(sub_sd, "\nSegments under 10% named in the legend only."),
       x = "% of between-specification variance in partial r", y = NULL) +
  base_theme + theme(panel.grid = element_blank(), legend.position = "bottom",
                     axis.text.y = element_text(face = "bold", size = 10.5),
                     plot.margin = margin(5, 15, 5, 5)) +
  guides(fill = guide_legend(nrow = 2))
ggsave(file.path(o, "fork_variance_v3_stacked.png"), p3, width = 8.5, height = 3.4, dpi = 300, bg = "white")

# --- v4: in units of r ------------------------------------------------------------------
lv <- core %>% transmute(region, partial_r, ROI = side, `Head-size correction` = head,
  `Diagnostic group` = clinical, `Stress transform` = transform, `Parental education` = parent_educ,
  `CAT12 quality` = cat12, Race = race) %>%
  mutate(across(-c(region, partial_r), as.character)) %>%
  pivot_longer(-c(region, partial_r), names_to = "fork", values_to = "level") %>%
  group_by(region, fork, level) %>% summarise(med = median(partial_r), .groups = "drop") %>%
  group_by(region, fork) %>% summarise(lo = min(med), hi = max(med), shift = hi - lo, .groups = "drop") %>%
  mutate(fork = factor(fork, rev(setdiff(ord, "Interactions among forks"))))
lv <- lv %>% mutate(region = factor(region, c("Hippocampus", "Amygdala")))  # amygdala drawn on top
p4 <- ggplot(lv, aes(y = fork, colour = region)) +
  geom_vline(xintercept = 0, colour = "grey45", linewidth = .35) +
  geom_linerange(aes(xmin = lo, xmax = hi), position = position_dodge(width = .6), linewidth = 2.2) +
  # shift values in a column at the right, one line per region
  geom_text(aes(x = .035, label = sprintf("%.3f", shift), group = region), colour = "grey15",
            position = position_dodge(width = .6), hjust = 1, size = 2.9) +
  annotate("text", x = .035, y = length(levels(lv$fork)) + .6, label = "Shift in r", hjust = 1,
           size = 2.9, fontface = "bold", colour = "grey20") +
  scale_colour_manual(values = col, name = NULL, breaks = names(col)) +
  scale_x_continuous(limits = c(-.21, .037), breaks = seq(-.2, 0, .05)) +
  coord_cartesian(clip = "off") +
  labs(title = "How far each fork moves the estimate",
       subtitle = "Bar spans the median partial r of each option of the fork (e.g., left vs right vs total);\nshift = distance between the most and least negative option median.",
       x = "Median partial r across specifications using each option", y = NULL) +
  base_theme + theme(panel.grid.major.y = element_line(colour = "grey94"), legend.position = "top",
                     legend.justification = "left")
ggsave(file.path(o, "fork_variance_v4_r_units.png"), p4, width = 7.5, height = 4.2, dpi = 300, bg = "white")
write.csv(lv, file.path(o, "fork_variance_r_shift.csv"), row.names = FALSE)
message("Wrote fork_variance_v1-v4")
