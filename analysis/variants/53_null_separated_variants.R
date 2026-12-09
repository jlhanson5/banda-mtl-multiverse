# 53: ten Figure 1-2 designs that keep the observed specification curve visually apart from the permutation null
# (variants only; locked Figures 1-2 untouched). Jamie, 2026-12-03: "I don't see how things don't overlap. Anyway
# to produce 10 variations of figures where a reader won't think the spec curve estimates are overlapping with the
# permutations". Uses saved 27 outputs only (lo/mid/hi envelope, 2,000 null medians and null counts). Tiles left off.
# Run from the project root.
suppressPackageStartupMessages({ library(dplyr); library(purrr); library(ggplot2); library(patchwork) })
o <- "output"; rd <- function(f) read.csv(file.path(o, f))
out <- "figures_review/3_variants"; F <- "R_sep"
acc_col <- c(Amygdala = "#c0392b", Hippocampus = "#f47230"); sides <- c("Left", "Right", "Total")
pf <- function(p) ifelse(p < .001, "p < .001", paste0("p = ", sub("^0", "", sprintf("%.3f", p))))
rf <- function(r) sub("^(-?)0", "\\1", sprintf("%.2f", r))
core <- rd("core_multiverse_results.csv") %>% filter(sample == "common", primary)
dfr <- median(core$df_resid); r_crit <- qt(.975, dfr) / sqrt(qt(.975, dfr)^2 + dfr)
th <- theme_minimal(base_size = 11.5) + theme(panel.grid.minor = element_blank(),
  plot.title = element_text(face = "bold", size = 12), plot.subtitle = element_text(size = 10, colour = "grey25"))
nullcol <- "grey55"; cap <- "Permutation: stress shuffled 2,000 times, each shuffle applied to every specification; one-sided p."

load_reg <- function(reg) {
  env <- rd("permutation_by_roi_curve.csv") %>% filter(region == reg)
  a <- core %>% filter(region == reg) %>% group_by(side) %>% arrange(partial_r, .by_group = TRUE) %>%
    mutate(rank = row_number()) %>% ungroup() %>% mutate(sig = p < .05) %>% left_join(env, by = c("region", "side", "rank"))
  list(a = a, ps = rd("permutation_by_roi_summary.csv") %>% filter(region == reg), nul = rd("permutation_by_roi_null.csv") %>% filter(region == reg))
}

fig <- function(reg, design) {
  L <- load_reg(reg); acc <- acc_col[[reg]]
  lim <- range(c(L$a$pr_ci_low, L$a$pr_ci_high, L$a$lo, L$a$hi)) + c(-.01, .01)
  pans <- map(sides, function(s) {
    d <- filter(L$a, side == s); q <- filter(L$ps, side == s); nn <- filter(L$nul, side == s)
    ttl <- paste(s, tolower(reg)); stl <- sprintf("median r = %s, %.0f%% p < .05", rf(q$median_pr), 100 * mean(d$sig))
    yl <- if (s == "Left") "Partial r (stress, volume)" else NULL
    obs <- function(xlab = "Rank (of 192)") ggplot(d, aes(rank)) +
      geom_linerange(aes(ymin = pr_ci_low, ymax = pr_ci_high, colour = sig), linewidth = .25, alpha = .3) +
      geom_hline(yintercept = 0, colour = "grey45", linewidth = .35) +
      geom_hline(yintercept = -r_crit, colour = "grey45", linetype = "dotted", linewidth = .45) +
      geom_hline(yintercept = q$median_pr, colour = acc, linewidth = .7, linetype = "dashed") +
      geom_point(aes(y = partial_r, colour = sig), size = .85) +
      scale_colour_manual(values = c(`TRUE` = acc, `FALSE` = "grey70"), guide = "none") +
      scale_x_continuous(breaks = c(1, 96, 192), expand = expansion(add = 1)) + coord_cartesian(ylim = lim) +
      labs(title = ttl, subtitle = stl, x = xlab, y = yl) + th
    nullp <- function(title, sub) ggplot(d, aes(rank)) + geom_ribbon(aes(ymin = lo, ymax = hi), fill = "grey85") +
      geom_line(aes(y = mid), colour = nullcol, linewidth = .5) + geom_hline(yintercept = 0, colour = "grey45", linewidth = .35) +
      scale_x_continuous(breaks = c(1, 96, 192), expand = expansion(add = 1)) + coord_cartesian(ylim = lim) +
      labs(title = title, subtitle = sub, x = "Rank (of 192)", y = NULL) + th
    nn <- mutate(nn, tail = median_pr <= q$median_pr)
    switch(design,
      # 01 observed and shuffled side by side, same y-axis
      facets = list(obs(), nullp("Shuffled", pf(q$p_median_pr)) +
                      theme(axis.text.y = element_blank())),
      # 02 observed on top, shuffled underneath
      stacked = list(obs(NULL) + theme(axis.text.x = element_blank()),
                     nullp(NULL, sprintf("Shuffled stress: 95%% of 2,000 curves · %s", pf(q$p_median_pr))) + labs(y = yl)),
      # 03 observed against the typical shuffled curve at each rank (Q-Q style)
      qq = list(ggplot(d, aes(mid)) + geom_abline(slope = 1, intercept = 0, colour = nullcol, linewidth = .5) +
                  geom_line(aes(y = lo), colour = nullcol, linetype = "dashed", linewidth = .4) +
                  geom_line(aes(y = hi), colour = nullcol, linetype = "dashed", linewidth = .4) +
                  geom_point(aes(y = partial_r, colour = sig), size = 1) +
                  scale_colour_manual(values = c(`TRUE` = acc, `FALSE` = "grey70"), guide = "none") +
                  coord_cartesian(xlim = c(-.065, .065), ylim = c(-.3, .15)) +
                  labs(title = ttl, subtitle = paste0(stl, "\n", pf(q$p_median_pr), " (median)"),
                       x = "Typical shuffled r at the same rank", y = if (s == "Left") "Observed partial r" else NULL) + th +
                  (if (s == "Left") list(annotate("text", x = .062, y = .13, label = "chance (diagonal)\n± 95% of shuffles", hjust = 1, vjust = 1, size = 2.8, colour = "grey40"),
                                         annotate("text", x = .062, y = -.28, label = "below = more negative\nthan chance", hjust = 1, vjust = 0, size = 2.8, colour = acc)))),
      # 04 one panel, two blocks: observed ranks, then shuffled ranks
      blocks = list(ggplot(d) +
        annotate("rect", xmin = 214, xmax = 406, ymin = -Inf, ymax = Inf, fill = "grey96") +
        geom_ribbon(aes(x = rank + 213, ymin = lo, ymax = hi), fill = "grey85") + geom_line(aes(rank + 213, mid), colour = nullcol, linewidth = .5) +
        geom_linerange(aes(rank, ymin = pr_ci_low, ymax = pr_ci_high, colour = sig), linewidth = .25, alpha = .3) +
        geom_point(aes(rank, partial_r, colour = sig), size = .8) +
        geom_hline(yintercept = 0, colour = "grey45", linewidth = .35) +
        geom_segment(x = 1, xend = 192, y = q$median_pr, yend = q$median_pr, colour = acc, linetype = "dashed", linewidth = .6) +
        annotate("text", x = c(96, 310), y = lim[2], label = c("Observed", "Shuffled (95% of 2,000)"), vjust = 1, size = 3.2, fontface = "bold", colour = c(acc, "grey35")) +
        scale_colour_manual(values = c(`TRUE` = acc, `FALSE` = "grey70"), guide = "none") +
        scale_x_continuous(breaks = c(1, 192, 214, 405), labels = c(1, 192, 1, 192), expand = expansion(add = 2)) + coord_cartesian(ylim = lim) +
        labs(title = ttl, subtitle = paste(stl, "·", pf(q$p_median_pr)), x = "Rank (of 192)", y = yl) + th + theme(panel.grid.major.x = element_blank())),
      # 05 clean curve; the null medians as a separate histogram below (r on the x-axis)
      hist_below = list(obs(), ggplot(nn, aes(median_pr, fill = tail)) +
        geom_histogram(bins = 40, colour = "white", linewidth = .1, boundary = q$median_pr) +
        geom_vline(xintercept = q$median_pr, colour = acc, linewidth = .7, linetype = "dashed") +
        scale_fill_manual(values = c(`TRUE` = acc, `FALSE` = "grey75"), guide = "none") +
        annotate("text", x = q$median_pr, y = Inf, label = paste0("observed\n", pf(q$p_median_pr)), hjust = 1.05, vjust = 1.2, size = 3, colour = acc) +
        labs(title = NULL, subtitle = "Medians of 2,000 shuffled curves", x = "Median partial r", y = NULL) + th +
        theme(axis.text.y = element_blank(), panel.grid = element_blank(), plot.subtitle = element_text(size = 9.5))),
      # 06 clean curve; beside it, observed median vs the 95% range of shuffled medians
      interval = { iv <- data.frame(x = c("Observed", "Shuffled"), y = c(q$median_pr, median(nn$median_pr)), lo = c(NA, q$null_median_lo), hi = c(NA, q$null_median_hi))
        list(obs(), ggplot(iv, aes(x, y)) + geom_hline(yintercept = 0, colour = "grey45", linewidth = .35) +
          geom_linerange(aes(ymin = lo, ymax = hi), colour = nullcol, linewidth = 2.2, na.rm = TRUE) +
          geom_point(aes(colour = x), size = 3.6) + scale_colour_manual(values = c(Observed = acc, Shuffled = "grey35"), guide = "none") +
          coord_cartesian(ylim = lim) + scale_x_discrete(labels = c(Observed = "Obs.", Shuffled = "Shuffled")) + labs(title = " ", subtitle = pf(q$p_median_pr), x = "Median r", y = NULL) + th +
          theme(axis.text.y = element_blank(), panel.grid.major.x = element_blank(), plot.subtitle = element_text(face = "bold", colour = "grey10"))) },
      # 07 clean curve; a strip underneath marks ranks where the observed r is beyond the lowest 2.5% of shuffles
      strip = list(obs(NULL) + theme(axis.text.x = element_blank()),
        ggplot(d, aes(rank, 1, fill = partial_r < lo)) + geom_tile(height = 1, width = 1) +
          scale_fill_manual(values = c(`TRUE` = acc, `FALSE` = "grey90"), guide = "none") +
          scale_x_continuous(breaks = c(1, 96, 192), expand = expansion(add = 1)) +
          labs(subtitle = sprintf("Beyond 97.5%% of shuffles: %d of 192 ranks · median %s", sum(d$partial_r < d$lo), pf(q$p_median_pr)),
               x = "Rank (of 192)", y = NULL) + th + theme(axis.text.y = element_blank(), panel.grid = element_blank(), plot.subtitle = element_text(size = 9))),
      # 08 overlay kept but with a clear layer order and direct labels
      labelled = list(ggplot(d, aes(rank)) + geom_ribbon(aes(ymin = lo, ymax = hi), fill = "grey93") +
        geom_line(aes(y = lo), colour = "grey75", linewidth = .3) + geom_line(aes(y = hi), colour = "grey75", linewidth = .3) +
        geom_hline(yintercept = 0, colour = "grey45", linewidth = .35) +
        geom_hline(yintercept = q$median_pr, colour = acc, linewidth = .6, linetype = "dashed") +
        geom_point(aes(y = partial_r), colour = "white", size = 2.4) + geom_point(aes(y = partial_r, colour = sig), size = 1.2) +
        scale_colour_manual(values = c(`TRUE` = acc, `FALSE` = "grey55"), guide = "none") +
        (if (s == "Left") list(annotate("label", x = 150, y = d$hi[150] - .03, label = "shuffled stress:\n95% of 2,000 curves", size = 2.9, colour = "grey35", fill = "grey93", border.colour = NA, vjust = 1),
                               annotate("label", x = 60, y = d$partial_r[60] - .04, label = "observed: 192 models", size = 2.9, colour = acc, fill = "white", border.colour = NA, vjust = 1))) +
        scale_x_continuous(breaks = c(1, 96, 192), expand = expansion(add = 1)) + coord_cartesian(ylim = lim) +
        labs(title = ttl, subtitle = paste(stl, "·", pf(q$p_median_pr)), x = "Rank (of 192)", y = yl) + th),
      # 09 clean curve; how many specifications reach p < .05 compared with the shuffles
      count = { obs_n <- q$n_sig_neg
        list(obs(), ggplot(nn, aes(100 * n_sig_neg / 192, fill = n_sig_neg >= obs_n)) + geom_histogram(binwidth = 2, colour = "white", linewidth = .1, boundary = 0) +
          geom_vline(xintercept = 100 * obs_n / 192, colour = acc, linewidth = .7, linetype = "dashed") +
          scale_fill_manual(values = c(`TRUE` = acc, `FALSE` = "grey75"), guide = "none") + scale_y_sqrt() +
          annotate("text", x = 100 * obs_n / 192, y = Inf, label = sprintf("observed %.0f%%\n%s", 100 * obs_n / 192, pf(q$p_n_sig_neg)), hjust = if (obs_n > 100) 1.05 else -.05, vjust = 1.2, size = 3, colour = acc) +
          coord_cartesian(xlim = c(0, 100)) + labs(subtitle = "% of specifications negative at p < .05: 2,000 shuffles", x = "% significant negative", y = NULL) + th +
          theme(axis.text.y = element_blank(), panel.grid = element_blank(), plot.subtitle = element_text(size = 9.5))) },
      # 10 no band: one labelled line for the typical shuffled curve
      ghost = list(obs() + geom_line(aes(y = mid), colour = nullcol, linewidth = .6, linetype = "longdash") +
        annotate("text", x = 190, y = d$mid[190] + .025, label = "typical shuffled\ncurve", hjust = 1, size = 2.8, colour = "grey40") +
        labs(subtitle = paste(stl, "·", pf(q$p_median_pr)))))
  })
  P <- unlist(pans, recursive = FALSE)
  lay <- switch(design,
    facets = wrap_plots(P, nrow = 1, widths = rep(c(3, 2), 3)),
    interval = wrap_plots(P, nrow = 1, widths = rep(c(4, 1.4), 3)),
    stacked = wrap_plots(P[c(1, 3, 5, 2, 4, 6)], nrow = 2),
    hist_below = wrap_plots(P[c(1, 3, 5, 2, 4, 6)], nrow = 2, heights = c(3, 1.3)),
    count = wrap_plots(P[c(1, 3, 5, 2, 4, 6)], nrow = 2, heights = c(3, 1.3)),
    strip = wrap_plots(P[c(1, 3, 5, 2, 4, 6)], nrow = 2, heights = c(3, .35)),
    wrap_plots(P, nrow = 1))
  lay + plot_annotation(title = paste0(reg, ": specification curves and their permutation nulls"), subtitle = SUB[[design]], caption = cap, theme = th)
}

SUB <- list(
  facets = "Left of each pair: the 192 observed specifications. Right: what 2,000 shuffles of stress give (band = middle 95%, line = typical). Same y-axis.",
  stacked = "Top: the 192 observed specifications. Bottom: what 2,000 shuffles of stress give at each rank (band = middle 95%, line = typical). Same y-axis.",
  qq = "Each point = one rank: observed r against the typical shuffled r at that rank. On the diagonal = chance; dashed = 95% of shuffles.",
  blocks = "Each panel: the 192 observed specifications (left block), then 2,000 shuffles of stress ranked the same way (right block).",
  hist_below = "Top: the 192 observed specifications. Below: the medians of 2,000 shuffled curves; coloured = as or more negative than observed (the p value).",
  interval = "Beside each curve: the observed median against the middle 95% of 2,000 shuffled medians.",
  strip = "Strip below each curve: ranks where the observed r is more negative than 97.5% of shuffled curves at that rank.",
  labelled = "Overlay kept, layered and labelled: grey band = middle 95% of 2,000 shuffled curves; points = observed specifications.",
  count = "Top: the 192 observed specifications. Below: % of specifications negative at p < .05 in each of 2,000 shuffles; coloured = as many or more than observed.",
  ghost = "No band: dashed grey line = the typical shuffled curve (median of 2,000 at each rank).")
H <- c(facets = 5, stacked = 7.6, qq = 5.6, blocks = 5, hist_below = 7, interval = 5, strip = 5.6, labelled = 5, count = 7, ghost = 5)
for (i in seq_along(SUB)) for (reg in c("Amygdala", "Hippocampus")) {
  dz <- names(SUB)[i]
  ggsave(file.path(out, sprintf("%s_%02d_%s_%s.png", F, i, dz, tolower(substr(reg, 1, 4)))), fig(reg, dz), width = 13, height = H[[dz]], dpi = 200, bg = "white")
}
cat("53 done\n")
