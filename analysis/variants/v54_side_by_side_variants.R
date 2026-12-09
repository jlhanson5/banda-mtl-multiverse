# 54: ten variations of 53's design 01 (observed curve and its permutation null in side-by-side panels, same y-axis).
# Jamie, 2026-12-03: "The 1st one is promising... but let's keep working on variations". Variants only; the locked
# Figures 1-2 are untouched. Uses saved 27 outputs only. Run from the project root.
# Jamie, 2026-12-03: "for the amydgala, 7, but with bottom element that shows the specifications of a model" -> 11 hist_tiles.
suppressPackageStartupMessages({ library(dplyr); library(purrr); library(ggplot2); library(patchwork) })
o <- "output"; rd <- function(f) read.csv(file.path(o, f))
out <- "figures_review/3_variants"; F <- "S_side"
acc_col <- c(Amygdala = "#c0392b", Hippocampus = "#f47230"); sides <- c("Left", "Right", "Total")
tint <- function(c, k) unname(vapply(c, function(x) colorRampPalette(c("white", x))(10)[k], ""))
pf <- function(p) ifelse(p < .001, "p < .001", paste0("p = ", sub("^0", "", sprintf("%.3f", p))))
rf <- function(r) sub("^(-?)0", "\\1", sprintf("%.2f", r))
core <- rd("core_multiverse_results.csv") %>% filter(sample == "common", primary)
dfr <- median(core$df_resid); r_crit <- qt(.975, dfr) / sqrt(qt(.975, dfr)^2 + dfr)
th <- theme_minimal(base_size = 11.5) + theme(panel.grid.minor = element_blank(),
  plot.title = element_text(face = "bold", size = 12), plot.subtitle = element_text(size = 10, colour = "grey25"))
ng <- "grey55"; cap <- "Permutation: stress shuffled 2,000 times, each shuffle applied to every specification; one-sided p for the median."
tile_rows <- c("No head-size adjustment", "eTIV (covariate)", "Proportion of eTIV", "Residual on eTIV", "Brain volume (covariate)",
               "Grey matter (covariate)", "+ CAT12 quality", "+ Race", "+ Parental education", "+ Diagnostic group", "Stress winsorized")

load_reg <- function(reg) {
  env <- rd("permutation_by_roi_curve.csv") %>% filter(region == reg)
  a <- core %>% filter(region == reg) %>% group_by(side) %>% arrange(partial_r, .by_group = TRUE) %>%
    mutate(rank = row_number()) %>% ungroup() %>% mutate(sig = p < .05) %>% left_join(env, by = c("region", "side", "rank"))
  list(a = a, ps = rd("permutation_by_roi_summary.csv") %>% filter(region == reg), nul = rd("permutation_by_roi_null.csv") %>% filter(region == reg))
}
xs <- scale_x_continuous(breaks = c(1, 96, 192), expand = expansion(add = 1))

fig <- function(reg, v) {
  L <- load_reg(reg); acc <- acc_col[[reg]]
  lim <- range(c(L$a$pr_ci_low, L$a$pr_ci_high, L$a$lo, L$a$hi)) + c(-.01, .01)
  pans <- map(sides, function(s) {
    d <- filter(L$a, side == s); q <- filter(L$ps, side == s); nn <- filter(L$nul, side == s)
    first <- s == "Left"; rowlab <- v == "rows"
    # ---- observed panel (same in every version) ----
    g1 <- ggplot(d, aes(rank)) +
      geom_linerange(aes(ymin = pr_ci_low, ymax = pr_ci_high, colour = sig), linewidth = .25, alpha = .3) +
      geom_hline(yintercept = 0, colour = "grey45", linewidth = .35) +
      geom_hline(yintercept = -r_crit, colour = "grey45", linetype = "dotted", linewidth = .45) +
      geom_hline(yintercept = q$median_pr, colour = acc, linewidth = .7, linetype = "dashed") +
      geom_point(aes(y = partial_r, colour = sig), size = .85) +
      scale_colour_manual(values = c(`TRUE` = acc, `FALSE` = "grey70"), guide = "none") + xs + coord_cartesian(ylim = lim) +
      labs(title = if (rowlab) NULL else paste(s, tolower(reg)),
           subtitle = if (v == "joined") NULL else sprintf("median r = %s, %.0f%% p < .05", rf(q$median_pr), 100 * mean(d$sig)),
           x = "Rank (of 192)", y = if (first || rowlab) "Partial r (stress, volume)" else NULL) + th
    if (rowlab) g1 <- g1 + labs(y = paste0(s, "\npartial r"), subtitle = sprintf("median r = %s, %.0f%% p < .05", rf(q$median_pr), 100 * mean(d$sig)))
    # ---- null panel ----
    obsline <- geom_hline(yintercept = q$median_pr, colour = acc, linewidth = .7, linetype = "dashed")
    base <- ggplot(d, aes(rank)) + geom_hline(yintercept = 0, colour = "grey45", linewidth = .35)
    g2 <- switch(v,
      refined = , rows = , joined = , tiles = base + geom_ribbon(aes(ymin = lo, ymax = hi), fill = "grey85") + geom_line(aes(y = mid), colour = ng, linewidth = .5) + obsline,
      tinted = base + geom_ribbon(aes(ymin = lo, ymax = hi), fill = tint(acc, 2)) + geom_line(aes(y = mid), colour = tint(acc, 6), linewidth = .5) + obsline,
      lines = base + geom_line(aes(y = lo), colour = ng, linewidth = .5) + geom_line(aes(y = mid), colour = ng, linewidth = .5, linetype = "longdash") +
        geom_line(aes(y = hi), colour = ng, linewidth = .5) + obsline +
        annotate("text", x = 188, y = c(d$hi[188], d$mid[188], d$lo[188]) + .018, label = c("97.5%", "50%", "2.5%"), hjust = 1, size = 2.8, colour = "grey35"),
      lower = base + geom_ribbon(aes(ymin = lo, ymax = mid), fill = tint(acc, 3)) + geom_ribbon(aes(ymin = mid, ymax = hi), fill = "grey90") +
        geom_line(aes(y = mid), colour = ng, linewidth = .5) + obsline,
      medstrip = base + geom_ribbon(aes(ymin = lo, ymax = hi), fill = "grey90") + geom_line(aes(y = mid), colour = ng, linewidth = .5) +
        annotate("rect", xmin = -Inf, xmax = Inf, ymin = q$null_median_lo, ymax = q$null_median_hi, fill = "grey60", alpha = .25) + obsline +
        (if (first) annotate("text", x = 96, y = q$null_median_hi, label = "95% of shuffled medians", vjust = -.4, size = 2.7, colour = "grey30")),
      edge = base + geom_line(aes(y = lo), colour = "grey30", linewidth = .7) + geom_line(aes(y = mid), colour = ng, linewidth = .45, linetype = "longdash") + obsline +
        (if (first) annotate("text", x = 188, y = c(d$lo[188] - .02, d$mid[188] + .02), label = c("lowest 2.5%", "typical"), hjust = 1, size = 2.8, colour = "grey30")),
      hist = , hist_tiles = base + geom_ribbon(aes(ymin = lo, ymax = hi), fill = "grey85") + geom_line(aes(y = mid), colour = ng, linewidth = .5) + obsline)
    if (v %in% c("refined", "tinted", "tiles", "rows") && first) g2 <- g2 +
      annotate("text", x = 188, y = q$median_pr - .02, label = "observed median", hjust = 1, size = 2.8, colour = acc)
    g2 <- g2 + xs + coord_cartesian(ylim = lim) +
      labs(title = if (v %in% c("joined", "rows")) NULL else "Shuffled stress", subtitle = pf(q$p_median_pr), x = "Rank (of 192)", y = NULL) + th +
      theme(axis.text.y = element_blank(), plot.subtitle = element_text(face = "bold", colour = "grey10"))
    if (v == "joined") {
      g1 <- g1 + annotate("label", x = 96, y = lim[2], label = "Observed", vjust = 1, size = 3.3, fontface = "bold", colour = acc, fill = "white", border.colour = NA) +
        labs(title = paste(s, tolower(reg)), subtitle = sprintf("median r = %s, %.0f%% p < .05", rf(q$median_pr), 100 * mean(d$sig))) +
        theme(plot.margin = margin(5.5, 0, 5.5, 5.5))
      g2 <- g2 + annotate("label", x = 96, y = lim[2], label = "Shuffled", vjust = 1, size = 3.3, fontface = "bold", colour = "grey35", fill = "grey97", border.colour = NA) +
        scale_x_continuous(breaks = c(96, 192), expand = expansion(add = 1)) + labs(title = " ") + theme(plot.margin = margin(5.5, 5.5, 5.5, 0), panel.background = element_rect(fill = "grey97", colour = NA))
    }
    out <- list(g1, g2)
    if (v %in% c("hist", "hist_tiles")) out <- c(out, list(ggplot(mutate(nn, tail = median_pr <= q$median_pr), aes(y = median_pr, fill = tail)) +
      geom_histogram(bins = 40, colour = "white", linewidth = .1, boundary = q$median_pr) + obsline +
      scale_fill_manual(values = c(`TRUE` = acc, `FALSE` = "grey72"), guide = "none") + coord_cartesian(ylim = lim) +
      labs(title = " ", subtitle = " ", x = "Null\nmedians", y = NULL) + th + theme(axis.text = element_blank(), panel.grid = element_blank(), axis.title.x = element_text(size = 9))))
    if (v %in% c("tiles", "hist_tiles")) {
      tl <- d %>% transmute(rank, sig,
        `No head-size adjustment` = head == "none", `eTIV (covariate)` = head == "eTIV_cov", `Proportion of eTIV` = head == "proportion",
        `Residual on eTIV` = head == "residual", `Brain volume (covariate)` = head == "BrainSegVol_cov", `Grey matter (covariate)` = head == "TotalGrayVol_cov",
        `+ CAT12 quality` = cat12, `+ Race` = race, `+ Parental education` = parent_educ, `+ Diagnostic group` = clinical, `Stress winsorized` = transform == "winsor95") %>%
        tidyr::pivot_longer(-c(rank, sig), names_to = "row", values_to = "on") %>% filter(on) %>% mutate(row = factor(row, rev(tile_rows)))
      g3 <- ggplot(tl, aes(rank, row, fill = sig)) + geom_tile(height = .75, width = 1) + geom_hline(yintercept = 5.5, colour = "grey55", linewidth = .3) +
        scale_fill_manual(values = c(`TRUE` = acc, `FALSE` = "grey70"), guide = "none") + xs + scale_y_discrete(drop = FALSE) +
        labs(x = "Rank (of 192)", y = NULL) + th + theme(panel.grid = element_blank(), axis.text.y = if (first) element_text(size = 8) else element_blank())
      g1t <- g1 + labs(x = NULL) + theme(axis.text.x = element_blank())
      out <- if (v == "tiles") list(g1t, out[[2]], g3, plot_spacer()) else list(g1t, out[[2]], out[[3]], g3, plot_spacer(), plot_spacer())
    }
    out
  })
  P <- unlist(pans, recursive = FALSE)
  lay <- switch(v,
    hist = wrap_plots(P, nrow = 1, widths = rep(c(3, 1.6, .7), 3)),
    tiles = { top <- unlist(map(pans, ~ .x[1:2]), recursive = FALSE); bot <- unlist(map(pans, ~ .x[3:4]), recursive = FALSE)
      wrap_plots(c(top, bot), ncol = 6, widths = rep(c(3, 1.6), 3), heights = c(2.4, 1.25)) },
    hist_tiles = { top <- unlist(map(pans, ~ .x[1:3]), recursive = FALSE); bot <- unlist(map(pans, ~ .x[4:6]), recursive = FALSE)
      wrap_plots(c(top, bot), ncol = 9, widths = rep(c(3, 1.6, .7), 3), heights = c(2.4, 1.25)) },
    rows = wrap_plots(P, ncol = 2, widths = c(3, 1.6)) ,
    joined = wrap_plots(P, nrow = 1, widths = rep(c(3, 1.6), 3)) & theme(plot.background = element_blank()),
    wrap_plots(P, nrow = 1, widths = rep(c(3, 1.6), 3)))
  lay + plot_annotation(title = paste0(reg, ": specification curves and their permutation nulls"), subtitle = SUB[[v]], caption = cap, theme = th)
}

pair <- "Each ROI: the 192 observed specifications (left) and what 2,000 shuffles of stress give when ranked the same way (right), on the same y-axis."
SUB <- list(
  refined = paste(pair, "\nRight: band = middle 95%, grey line = typical shuffled curve; dashed = observed median carried across for comparison."),
  tinted  = paste(pair, "\nRight: band in the region colour; dashed = observed median carried across."),
  lines   = paste(pair, "\nRight: 2.5%, 50% and 97.5% of shuffled curves as lines; dashed = observed median."),
  lower   = paste(pair, "\nRight: tinted = lower half of the shuffles (2.5% to typical), the side the one-sided test is about; dashed = observed median."),
  medstrip = paste(pair, "\nRight: band = 95% of shuffled curves; darker strip = 95% of shuffled medians (the test); dashed = observed median."),
  edge    = paste(pair, "\nRight: only the lowest 2.5% and the typical shuffled curve; dashed = observed median."),
  hist    = paste(pair, "\nFar right: the 2,000 shuffled medians; coloured = as or more negative than observed (the p value)."),
  joined  = paste(pair, "\nPanels joined, the shuffled half shaded; dashed = observed median."),
  rows    = "Each row one ROI: the 192 observed specifications (left) and 2,000 shuffles of stress ranked the same way (right),\nsame y-axis; dashed = observed median.",
  tiles   = paste(pair, "\nBelow each curve: the choices in each specification, one column per specification in the same order (coloured = p < .05)."),
  hist_tiles = paste(pair, "\nFar right: the 2,000 shuffled medians; coloured = as or more negative than observed (the p value).\nBelow each curve: the choices in each specification, one column per specification in the same order (coloured = p < .05)."))
H <- c(refined = 5, tinted = 5, lines = 5, lower = 5, medstrip = 5, edge = 5, hist = 5, joined = 5, rows = 10, tiles = 8.6, hist_tiles = 8.9)
W <- c(rows = 9)
for (i in seq_along(SUB)) for (reg in c("Amygdala", "Hippocampus")) {
  v <- names(SUB)[i]
  ggsave(file.path(out, sprintf("%s_%02d_%s_%s.png", F, i, v, tolower(substr(reg, 1, 4)))), fig(reg, v),
         width = if (v %in% names(W)) W[[v]] else 13.5, height = H[[v]], dpi = 200, bg = "white")
}
cat("54 done\n")
