# =============================================================================
# 24_fork_variance_small_multiples.R  —  Five variants of the small-multiples
# fork-variance figure (v1 in 23). Jamie, 2026-12-02: "I like: v1 small
# multiples. But can you give me 5 variations of that. Let's keep the vertical
# axis/categories consistent across ROI."
# Every variant uses ONE fork order for both regions (ordered by mean share
# across regions; interactions last). Run from the project root after 01-02.
#   sm1  Bars, shared order.
#   sm2  Lollipops.
#   sm3  Bars on a 100% track.
#   sm4  Bars labelled with share and shift in median r.
#   sm5  Bars grouped by type of fork (measurement / sample covariates /
#        stress scoring / interactions).
# =============================================================================

suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(ggplot2) })
o <- "output"
col <- c(Amygdala = "#c0392b", Hippocampus = "#f47230")   # Jamie, 2026-12-03: match Figures 1-2 (amygdala red, hippocampus orange)
vd  <- read.csv(file.path(o, "variance_decomposition.csv"))
sft <- read.csv(file.path(o, "fork_variance_r_shift.csv"))          # from 23
core <- read.csv(file.path(o, "core_multiverse_results.csv")) %>% filter(sample == "common", primary)
sds <- core %>% group_by(region) %>% summarise(sd = sd(partial_r))

fork_lab <- c("ROI (left/right/total)" = "ROI", "Head-size method" = "Head-size correction",
              "Diagnostic group" = "Diagnostic group", "Stress transform" = "Stress transform",
              "Parental education" = "Parental education", "CAT12" = "CAT12 quality",
              "Race" = "Race", "Interactions" = "Interactions among forks")
ord <- vd %>% filter(node != "Interactions") %>% group_by(node) %>% summarise(m = mean(pct_variance)) %>%
  arrange(desc(m)) %>% pull(node)
ord <- fork_lab[c(ord, "Interactions")]
# set the factor AFTER the join (joining on a character column drops the levels)
d <- vd %>% mutate(fork = unname(fork_lab[node]), inter = node == "Interactions") %>%
  left_join(sft %>% transmute(region, fork = as.character(fork), shift), by = c("region", "fork")) %>%
  mutate(fork = factor(fork, rev(unname(ord))))
stopifnot(!anyNA(d$fork), identical(levels(d$fork)[length(ord)], "ROI"))
pct_lab <- function(x) ifelse(x >= .5, sprintf("%.0f%%", x), "<1%")
sub_sd <- sprintf("576 specifications per region. Total SD of partial r: amygdala %.3f, hippocampus %.3f.",
                  sds$sd[1], sds$sd[2])
xlab <- "% of between-specification variance in partial r"
ttl  <- "How much of the variation in the estimate each fork causes"
th <- theme_minimal(base_size = 10) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(),
        plot.title = element_text(face = "bold"), plot.subtitle = element_text(size = 8.5, colour = "grey30"),
        strip.text = element_text(face = "bold", size = 10.5), panel.spacing.x = unit(1.5, "lines"))
xsc <- scale_x_continuous(limits = c(0, 78), breaks = seq(0, 75, 25), labels = function(x) paste0(x, "%"),
                          expand = expansion(mult = c(0, .02)))
save <- function(p, f, h = 3.8) ggsave(file.path(o, f), p, width = 9, height = h, dpi = 300, bg = "white")

# --- sm1: bars --------------------------------------------------------------------------
p1 <- ggplot(d, aes(pct_variance, fork, fill = region, alpha = inter)) +
  geom_col(width = .7) +
  geom_text(aes(label = pct_lab(pct_variance)), hjust = -.15, size = 3, colour = "grey15", alpha = 1) +
  facet_wrap(~ region) + xsc +
  scale_fill_manual(values = col, guide = "none") +
  scale_alpha_manual(values = c(`FALSE` = 1, `TRUE` = .35), guide = "none") +
  labs(title = ttl, subtitle = paste0(sub_sd, "\nPale bar = interactions among forks."), x = xlab, y = NULL) + th
save(p1, "fork_variance_sm1_bars.png")

# --- sm2: lollipops -----------------------------------------------------------------------
p2 <- ggplot(d, aes(pct_variance, fork, colour = region)) +
  geom_segment(aes(x = 0, xend = pct_variance, yend = fork), linewidth = .9,
               linetype = ifelse(d$inter, "22", "solid")) +
  geom_point(aes(shape = inter), size = 3.2, fill = "white", stroke = 1.1) +
  geom_text(aes(label = pct_lab(pct_variance)), hjust = -.45, size = 3, colour = "grey15") +
  facet_wrap(~ region) + xsc +
  scale_colour_manual(values = col, guide = "none") +
  scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 21), guide = "none") +
  labs(title = ttl, subtitle = paste0(sub_sd, "\nOpen point, dashed stem = interactions among forks."), x = xlab, y = NULL) +
  th + theme(panel.grid.major.y = element_line(colour = "grey95"))
save(p2, "fork_variance_sm2_lollipop.png")

# --- sm3: bars on a 100% track ---------------------------------------------------------------
p3 <- ggplot(d, aes(pct_variance, fork)) +
  geom_col(aes(x = 100), fill = "grey93", width = .62) +
  geom_col(aes(fill = region, alpha = inter), width = .62) +
  geom_text(aes(x = 99, label = pct_lab(pct_variance)), hjust = 1, size = 3, colour = "grey15") +
  facet_wrap(~ region) +
  scale_x_continuous(limits = c(0, 100), breaks = c(0, 50, 100), labels = function(x) paste0(x, "%"),
                     expand = c(0, 0)) +
  scale_fill_manual(values = col, guide = "none") +
  scale_alpha_manual(values = c(`FALSE` = 1, `TRUE` = .35), guide = "none") +
  labs(title = ttl, subtitle = paste0(sub_sd, "\nGrey track = 100% of the variance; pale bar = interactions."),
       x = xlab, y = NULL) +
  th + theme(panel.grid = element_blank(), plot.margin = margin(5, 12, 5, 5))
save(p3, "fork_variance_sm3_track.png")

# --- sm4: share + shift in r ------------------------------------------------------------------
p4 <- ggplot(d, aes(pct_variance, fork, fill = region, alpha = inter)) +
  geom_col(width = .7) +
  geom_text(aes(label = ifelse(inter, pct_lab(pct_variance),
                               sprintf("%s  (Δr %.3f)", pct_lab(pct_variance), shift))),
            hjust = -.08, size = 2.85, colour = "grey15", alpha = 1) +
  facet_wrap(~ region) +
  scale_x_continuous(limits = c(0, 95), breaks = seq(0, 75, 25), labels = function(x) paste0(x, "%"),
                     expand = expansion(mult = c(0, .02))) +
  scale_fill_manual(values = col, guide = "none") +
  scale_alpha_manual(values = c(`FALSE` = 1, `TRUE` = .35), guide = "none") +
  labs(title = ttl,
       subtitle = paste0(sub_sd, "\nΔr = how far the median partial r moves between the fork's options. Pale bar = interactions."),
       x = xlab, y = NULL) + th
save(p4, "fork_variance_sm4_share_shift.png")

# --- sm5: grouped by type of fork -----------------------------------------------------------
type <- c(ROI = "Measurement", `Head-size correction` = "Measurement",
          `Diagnostic group` = "Covariates", `Parental education` = "Covariates",
          `CAT12 quality` = "Covariates", Race = "Covariates",
          `Stress transform` = "Stress scoring", `Interactions among forks` = "Interactions")
d5 <- d %>% mutate(type = factor(type[as.character(fork)],
                                 c("Measurement", "Covariates", "Stress scoring", "Interactions")))
p5 <- ggplot(d5, aes(pct_variance, fork, fill = region, alpha = inter)) +
  geom_col(width = .7) +
  geom_text(aes(label = pct_lab(pct_variance)), hjust = -.15, size = 3, colour = "grey15", alpha = 1) +
  facet_grid(type ~ region, scales = "free_y", space = "free_y", switch = "y") + xsc +
  scale_fill_manual(values = col, guide = "none") +
  scale_alpha_manual(values = c(`FALSE` = 1, `TRUE` = .35), guide = "none") +
  labs(title = ttl, subtitle = paste0(sub_sd, "\nForks grouped by type."), x = xlab, y = NULL) +
  th + theme(strip.placement = "outside",
             strip.text.y.left = element_text(angle = 0, hjust = 1, face = "bold", size = 9, colour = "grey30"),
             panel.spacing.y = unit(.6, "lines"))
save(p5, "fork_variance_sm5_grouped.png", h = 4.4)
message("Wrote fork_variance_sm1-sm5")
# Jamie, 2026-12-03: "01_fork_variance_sm3_track.png is the next figure" -> main-text Figure 3
file.copy(file.path(o, "fork_variance_sm3_track.png"), file.path(o, "figure3_fork_variance.png"), overwrite = TRUE)
