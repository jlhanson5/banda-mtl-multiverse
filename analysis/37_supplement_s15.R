# 37_supplement_s15.R — owner of supplement S15 (figure_187_vs_197_curves.png): complete case (N = 187) vs covariates
# imputed (N = 197). Jamie, 2026-12-04: "I think S15_figure_187_vs_197_curves needs to be revised. Why do the permutations
# gray extend up so far? Can you remake this kind of matching [the] other figures?" -> picked "AA_s15_04" (design variants 62):
# observed curves on top, permutation p for each ROI's median r in a separate panel below; no null band over the curves.
# Replaces the writer in design variants 48 (retired). Writes output/, copies to supplement/ and figures/, refreshes both
# lock records (supplement/LOCKED_figures.csv, figures/INDEX.csv). Run from the project root.
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(ggplot2); library(patchwork) })
source("analysis/helpers/paths.R"); sup <- SUP_BUILD; figs_dir <- "figures"; rd <- function(f) read.csv(out_path(f))
fn <- "figure_187_vs_197_curves.png"
acc_col <- c(Amygdala = "#c0392b", Hippocampus = "#f47230"); sides <- c("Left", "Right", "Total")
tint <- function(c, k) unname(vapply(c, function(x) colorRampPalette(c("white", x))(10)[k], ""))
th <- theme_minimal(base_size = 11) + theme(panel.grid.minor = element_blank(),
  plot.title = element_text(face = "bold", size = 11.5), plot.subtitle = element_text(size = 9.5, colour = "grey25"),
  plot.caption = element_text(size = 8.8, colour = "grey40", hjust = 0),
  strip.text = element_text(face = "bold", hjust = 0), strip.text.y = element_text(angle = 0))

d <- bind_rows(rd("core_multiverse_results.csv") %>% filter(sample == "common", primary) %>% transmute(region, side, r = partial_r, N = "187"),
               rd("primary_imputed_results.csv") %>% filter(sample == "imputed", primary) %>% transmute(region, side, r = partial_r, N = "197")) %>%
  group_by(region, side, N) %>% arrange(r, .by_group = TRUE) %>% mutate(rank = row_number()) %>% ungroup() %>%
  mutate(side = factor(side, sides), region = factor(region, names(acc_col)))
stopifnot(nrow(d) == 2304, all(count(d, region, side, N)$n == 192))
ps <- bind_rows(rd("permutation_by_roi_summary.csv") %>% mutate(N = "187"), rd("permutation_imputed_by_roi_summary.csv") %>% mutate(N = "197")) %>%
  mutate(side = factor(side, sides), region = factor(region, names(acc_col)),
         roi = factor(paste(side, tolower(region)), paste(rep(sides, 2), rep(tolower(names(acc_col)), each = 3))))
stopifnot(nrow(ps) == 12)
chk <- d %>% group_by(region, side, N) %>% summarise(m = median(r), .groups = "drop") %>% inner_join(ps, by = c("region", "side", "N"))
stopifnot(max(abs(chk$m - chk$median_pr)) < 1e-6)   # curves and permutation summaries describe the same specifications
pt <- filter(d, N == "197", rank %% 6 == 1 | rank == 192)

top <- ggplot(d, aes(rank, r)) + geom_hline(yintercept = 0, colour = "grey45", linewidth = .35) +
  geom_line(data = filter(d, N == "187"), aes(colour = region), linewidth = .9) +
  geom_point(data = pt, aes(fill = region), shape = 21, colour = "white", size = 1.7, stroke = .3) +
  facet_grid(region ~ side) + scale_colour_manual(values = sapply(acc_col, tint, 6), guide = "none") + scale_fill_manual(values = acc_col, guide = "none") +
  scale_x_continuous(breaks = c(1, 96, 192), expand = expansion(add = 3)) + coord_cartesian(ylim = c(min(d$r) - .01, .02)) +
  labs(x = "Rank (of 192)", y = "Partial r") + th
bot <- ggplot(ps, aes(p_median_pr, roi)) + geom_vline(xintercept = .05, linetype = "dotted", colour = "grey40") +
  geom_line(aes(group = roi), colour = "grey70") + geom_point(aes(shape = N, colour = region), size = 2.6, stroke = 1) +
  scale_shape_manual(values = c(`187` = 16, `197` = 1), labels = c("N = 187", "N = 197"), name = NULL) + scale_colour_manual(values = acc_col, guide = "none") +
  scale_y_discrete(limits = rev) + scale_x_continuous(limits = c(0, .15)) + labs(x = "Permutation p for the median r (one-sided)", y = NULL) + th + theme(legend.position = "top")
g <- (top / bot) + plot_layout(heights = c(2.2, 1)) +
  plot_annotation(title = "Complete case (N = 187) vs covariates imputed (N = 197)",
    subtitle = "Top: line = N = 187, points = N = 197 (every 6th rank). Bottom: permutation p for each ROI's median r; dotted = .05.",
    caption = "N = 197: race, parental education and puberty imputed (m = 20), pooled by Rubin's rules.\nPermutation: stress shuffled 2,000 times (for N = 197, in every imputation); one-sided p for the median r.", theme = th)
ggsave(out_path(fn), g, width = 10, height = 9, dpi = 300, bg = "white")
file.copy(out_path(fn), file.path(sup, fn), overwrite = TRUE)
sha <- sub(" .*", "", system2("shasum", c("-a", "256", shQuote(file.path(sup, fn))), stdout = TRUE))
lk <- read.csv(file.path(sup, "LOCKED_figures.csv")); i <- which(lk$file == fn); stopifnot(length(i) == 1)
lk$sha256[i] <- sha; lk$drawn_by[i] <- "analysis/37_supplement_s15.R"; lk$figure[i] <- "N = 187 vs 197 curves (line vs points) with permutation p panel"; lk$locked[i] <- "2026-12-04"
write.csv(lk, file.path(sup, "LOCKED_figures.csv"), row.names = FALSE)
if (file.exists(file.path(figs_dir, "INDEX.csv"))) {   # keep the numbered copy in figures/ in step
  ix <- read.csv(file.path(figs_dir, "INDEX.csv")); j <- which(basename(ix$source) == fn); stopifnot(length(j) == 1)
  file.copy(file.path(sup, fn), ix$copy[j], overwrite = TRUE)
  ix$sha256[j] <- sha; ix$drawn_by[j] <- lk$drawn_by[i]; ix$title[j] <- lk$figure[i]
  write.csv(ix, file.path(figs_dir, "INDEX.csv"), row.names = FALSE)
}
print(ps %>% select(roi, N, median_pr, p_median_pr) %>% mutate(across(c(median_pr, p_median_pr), ~ round(.x, 3))) %>% arrange(roi, N))
cat("Wrote", fn, "\n")
