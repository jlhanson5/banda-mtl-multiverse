# 52: other ways to show the permutation null in Figures 1-2 (variants only; the locked figures are untouched).
# Jamie, 2026-12-03: "Figure 1 and Figure 2 — Is there a different way to show the permuted curves?"
# Uses only saved outputs of 27: the 2.5/50/97.5% envelope of the ranked permuted curves (lo/mid/hi) and
# the 2,000 null medians. Individual permuted curves are not saved, so spaghetti / multi-quantile fans
# would need 27 rerun. The tile panel is left off here to keep the comparison on the null display.
# Run from the project root.
suppressPackageStartupMessages({ library(dplyr); library(purrr); library(ggplot2); library(patchwork) })
o <- "output"; rd <- function(f) read.csv(file.path(o, f))
out <- "figures_review/3_variants"; F <- "Q_null"
acc_col <- c(Amygdala = "#c0392b", Hippocampus = "#f47230"); sides <- c("Left", "Right", "Total")
tint <- function(c, k) unname(vapply(c, function(x) colorRampPalette(c("white", x))(10)[k], ""))
pf <- function(p) ifelse(p < .001, "p < .001", paste0("p = ", sub("^0", "", sprintf("%.3f", p))))
rf <- function(r) sub("^(-?)0", "\\1", sprintf("%.2f", r))
core <- rd("core_multiverse_results.csv") %>% filter(sample == "common", primary)
dfr <- median(core$df_resid); r_crit <- qt(.975, dfr) / sqrt(qt(.975, dfr)^2 + dfr)
th <- theme_minimal(base_size = 12) + theme(panel.grid.minor = element_blank(),
  plot.title = element_text(face = "bold", size = 12.5), plot.subtitle = element_text(size = 10.5, colour = "grey25"))

load_reg <- function(reg) {
  env <- rd("permutation_by_roi_curve.csv") %>% filter(region == reg)
  a <- core %>% filter(region == reg) %>% group_by(side) %>% arrange(partial_r, .by_group = TRUE) %>%
    mutate(rank = row_number()) %>% ungroup() %>% mutate(sig = p < .05) %>% left_join(env, by = c("region", "side", "rank"))
  list(a = a, ps = rd("permutation_by_roi_summary.csv") %>% filter(region == reg),
       nul = rd("permutation_by_roi_null.csv") %>% filter(region == reg))
}

# style: how the permuted curves are drawn in the main panel; side: how the null medians are drawn beside it
fig <- function(reg, style, side = "hist", sub_txt) {
  L <- load_reg(reg); acc <- acc_col[[reg]]; pale <- tint(acc, 4)
  lim <- range(c(L$a$partial_r, L$a$lo, L$a$hi, L$nul$median_pr, L$a$pr_ci_low, L$a$pr_ci_high)) + c(-.01, .01)
  if (style == "diff") lim <- range(c(L$a$partial_r - L$a$mid, L$a$lo - L$a$mid, L$a$hi - L$a$mid)) + c(-.01, .01)
  pans <- map(sides, function(s) {
    d <- filter(L$a, side == s); q <- filter(L$ps, side == s); nn <- filter(L$nul, side == s)
    d$below <- d$partial_r < d$lo
    yv <- if (style == "diff") d$partial_r - d$mid else d$partial_r
    g <- ggplot(d, aes(rank))
    g <- g + switch(style,
      band    = list(geom_ribbon(aes(ymin = lo, ymax = hi), fill = "grey80", alpha = .25)),
      outline = list(geom_line(aes(y = lo), colour = "grey40", linetype = "longdash", linewidth = .45),
                     geom_line(aes(y = hi), colour = "grey40", linetype = "longdash", linewidth = .45)),
      midband = list(geom_ribbon(aes(ymin = lo, ymax = hi), fill = "grey85", alpha = .55),
                     geom_line(aes(y = mid), colour = "grey50", linewidth = .45)),
      lower   = list(geom_line(aes(y = lo), colour = "grey30", linewidth = .6)),
      tinted  = list(geom_ribbon(aes(ymin = lo, ymax = hi), fill = pale, alpha = .45),
                     geom_line(aes(y = mid), colour = tint(acc, 7), linewidth = .5)),
      gap     = list(geom_ribbon(aes(ymin = lo, ymax = hi), fill = "grey85", alpha = .45),
                     geom_ribbon(aes(ymin = pmin(partial_r, lo), ymax = lo), fill = acc, alpha = .3),
                     geom_line(aes(y = lo), colour = "grey45", linewidth = .35)),
      diff    = list(geom_ribbon(aes(ymin = lo - mid, ymax = hi - mid), fill = "grey80", alpha = .4)))
    g <- g + geom_hline(yintercept = 0, colour = "grey45", linewidth = .35) +
      (if (style != "diff") geom_hline(yintercept = -r_crit, colour = "grey45", linetype = "dotted", linewidth = .45)) +
      (if (style != "diff") geom_hline(yintercept = q$median_pr, colour = acc, linewidth = .7, linetype = "dashed")) +
      (if (style != "diff") geom_linerange(aes(ymin = pr_ci_low, ymax = pr_ci_high, colour = sig), linewidth = .25, alpha = .3)) +
      geom_point(aes(y = yv, colour = sig), size = .85) +
      scale_colour_manual(values = c(`TRUE` = acc, `FALSE` = "grey70"), guide = "none") +
      scale_x_continuous(breaks = c(1, 96, 192), expand = expansion(add = 1)) + coord_cartesian(ylim = lim) +
      labs(title = paste(s, tolower(reg)),
           subtitle = if (side == "none") sprintf("median r = %s, %.0f%% p < .05 · perm %s", rf(q$median_pr), 100 * mean(d$sig), pf(q$p_median_pr))
                      else sprintf("median r = %s, %.0f%% p < .05", rf(q$median_pr), 100 * mean(d$sig)),
           x = "Rank (of 192)", y = if (s == "Left") (if (style == "diff") "Observed minus typical shuffled r" else "Partial r (stress, volume)") else NULL) + th
    if (side == "rug") g <- g + geom_boxplot(data = nn, aes(x = 204, y = median_pr), inherit.aes = FALSE, width = 9, outlier.shape = NA,
                                            colour = "grey40", fill = "grey92", linewidth = .35) +
      annotate("point", x = 204, y = q$median_pr, shape = 23, size = 2.6, fill = acc, colour = "white") +
      scale_x_continuous(breaks = c(1, 96, 192), expand = expansion(add = c(1, 12)))
    if (side %in% c("none", "rug")) return(list(g))
    nn <- mutate(nn, tail = median_pr <= q$median_pr)
    h <- switch(side,
      hist = ggplot(nn, aes(y = median_pr, fill = tail)) +
        geom_histogram(bins = 40, colour = "white", linewidth = .1, boundary = q$median_pr) +
        scale_fill_manual(values = c(`TRUE` = acc, `FALSE` = "grey72"), guide = "none"),
      density = { dd <- density(nn$median_pr, n = 512); dd <- data.frame(y = dd$x, x = dd$y)
        ggplot(dd, aes(y = y)) + geom_area(aes(x = x), orientation = "y", fill = "grey80") +
          geom_area(data = filter(dd, y <= q$median_pr), aes(x = x), orientation = "y", fill = acc) },
      dots = { qq <- data.frame(y = quantile(nn$median_pr, (1:50 - .5) / 50)) %>% mutate(tail = y <= q$median_pr)
        ggplot(qq, aes(x = 1, y = y, fill = tail)) + geom_dotplot(binaxis = "y", stackdir = "up", binwidth = .016, dotsize = 1, stackratio = 1.1, colour = "white", stroke = .4) +
          scale_fill_manual(values = c(`TRUE` = acc, `FALSE` = "grey65"), guide = "none") })
    h <- h + geom_hline(yintercept = q$median_pr, colour = acc, linewidth = .7, linetype = "dashed") + coord_cartesian(ylim = lim) +
      labs(title = " ", subtitle = pf(q$p_median_pr), x = if (side == "dots") "Null medians\n(50 dots = 2,000)" else "Null medians", y = NULL) + th +
      theme(axis.text = element_blank(), panel.grid = element_blank(), axis.title.x = element_text(size = 9.5),
            plot.subtitle = element_text(size = 10.5, colour = "grey10", face = "bold"))
    list(g, h)
  })
  lay <- if (side %in% c("none", "rug")) wrap_plots(unlist(pans, recursive = FALSE), nrow = 1)
         else wrap_plots(unlist(pans, recursive = FALSE), nrow = 1, widths = rep(c(4, 1), 3))
  lay + plot_annotation(title = paste0(reg, ": specification curves against their permutation nulls"),
    subtitle = sub_txt, caption = "Permutation: stress shuffled 2,000 times, each shuffle applied to every specification; one-sided p for the median.", theme = th)
}

V <- list(
  list("band_hist", "band", "hist", "Locked version (for reference): grey band = middle 95% of 2,000 permuted curves; beside it, the 2,000 permuted medians."),
  list("outline", "outline", "hist", "Dashed lines = 2.5% and 97.5% of 2,000 permuted curves at each rank (no fill)."),
  list("median_band", "midband", "hist", "Grey line = the typical shuffled curve (median at each rank); band = middle 95% of 2,000 permuted curves."),
  list("lower_edge", "lower", "hist", "Grey line = the lowest 2.5% of 2,000 permuted curves at each rank: points below it are more negative than chance allows."),
  list("tinted_band", "tinted", "hist", "Band (region colour) = middle 95% of 2,000 permuted curves; line = typical shuffled curve."),
  list("gap_shaded", "gap", "hist", "Grey band = middle 95% of 2,000 permuted curves; coloured fill = where the observed curve falls below the band."),
  list("band_density", "midband", "density", "Band + typical shuffled curve; beside it, the 2,000 permuted medians as a smooth density (coloured tail = p)."),
  list("band_dots", "midband", "dots", "Band + typical shuffled curve; beside it, 50 dots each standing for 40 of the 2,000 permuted medians (coloured = as or more extreme)."),
  list("band_boxplot", "midband", "rug", "Band + typical shuffled curve; at the right edge, a boxplot of the 2,000 permuted medians and the observed median (diamond)."),
  list("difference", "diff", "none", "Each specification minus the typical shuffled curve at its rank; band = middle 95% of shuffles on the same scale (0 = what chance gives)."),
  list("band_only", "midband", "none", "Band + typical shuffled curve only; permutation p in each panel subtitle (no side panel)."))
for (i in seq_along(V)) for (reg in c("Amygdala", "Hippocampus")) {
  v <- V[[i]]; g <- fig(reg, v[[2]], v[[3]], v[[4]])
  ggsave(file.path(out, sprintf("%s_%02d_%s_%s.png", F, i, v[[1]], tolower(substr(reg, 1, 4)))), g, width = 12.5, height = 5, dpi = 200, bg = "white")
}
cat("52 done\n")
