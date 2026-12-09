# 30_figure_speccurve_perm.R — final spec-curve figure: one curve per ROI against its
# permutation null, with the null medians drawn sideways on the same partial-r axis.
# Jamie, 2026-12-03: picked C v5 ("That last one is cool"), then "Yes, polish it"; then picked D v1 "shaded tail" (null tail in blue).
# Written as a function of region so the hippocampus version is one call (not made yet:
# Jamie said "Not yet"). Needs 01 (core results) and 27 (per-ROI permutation outputs).
# Run from the project root.
suppressPackageStartupMessages({ library(dplyr); library(purrr); library(ggplot2); library(patchwork) })
o <- "output"; rd <- function(f) read.csv(file.path(o, f))
red <- "#c0392b"
# Jamie, 2026-12-03: "the colors can all be coordinated" -> picked "A = one colour per figure (amygdala all red,
# hippocampus all orange)" ... "maybe make the permutation line dashed" (observed median line dashed; the
# approximate p = .05 line becomes dotted so the two differ).
acc_col <- c(Amygdala = "#c0392b", Hippocampus = "#f47230"); acc_name <- c(Amygdala = "red", Hippocampus = "orange"); sides <- c("Left", "Right", "Total")
pf <- function(p) ifelse(p < .001, "p < .001", paste0("p = ", sub("^0", "", sprintf("%.3f", p))))
rf <- function(r) sub("^(-?)0", "\\1", sprintf("%.2f", r))
core <- rd("core_multiverse_results.csv") %>% filter(sample == "common", primary)

# dat / pfx / title_sfx let 33_primary_imputed_perm.R draw the same figure for the
# imputed N = 197 multiverse (sourcing this file does not redraw the main figures).
tile_rows <- c("No head-size adjustment", "eTIV (covariate)", "Proportion of eTIV", "Residual on eTIV", "Brain volume (covariate)",
               "Grey matter (covariate)", "+ CAT12 quality", "+ Race", "+ Parental education", "+ Diagnostic group", "Stress winsorized")
speccurve_perm <- function(reg, dat = core, pfx = "permutation_by_roi", title_sfx = "", tiles = TRUE, sig = acc_col[[reg]], sig_nm = acc_name[[reg]], acc = acc_col[[reg]], an = acc_name[[reg]], ci = "none", fdr = "none", perm = TRUE,
                           cap = "Permutation: stress shuffled 2,000 times, each shuffle applied to every specification; one-sided p for the median.") {
  # sig = colour for p < .05 specifications; acc = colour for the observed median and the null tail
  # fdr: "none" (locked Figures 1-2), "roi" (BH across the 192 specs of each ROI) or "region" (BH across
  # all 576 specs of the region). With fdr, full colour = q < .05, pale = p < .05 only, grey = p >= .05.
  # perm = FALSE drops the permutation band and null histogram. Jamie, 2026-12-03: "can you make
  # figures 1 and 2 with FDR and then permutation (as different version)".
  tint <- grDevices::colorRampPalette(c("white", sig))(10)[5]
  tc <- c(fdr = sig, p = if (fdr == "none") sig else tint, ns = "grey60"); tt <- replace(tc, "ns", "grey70")
  dfr <- median(dat$df_resid); r_crit <- qt(.975, dfr) / sqrt(qt(.975, dfr)^2 + dfr)
  ps  <- rd(paste0(pfx, "_summary.csv")) %>% filter(region == reg)
  env <- rd(paste0(pfx, "_curve.csv")) %>% filter(region == reg)
  nul <- rd(paste0(pfx, "_null.csv")) %>% filter(region == reg)
  a <- dat %>% filter(region == reg) %>% group_by(side) %>% arrange(partial_r, .by_group = TRUE) %>%
    mutate(rank = row_number(), q_roi = p.adjust(p, "BH")) %>% ungroup() %>%
    mutate(q_reg = p.adjust(p, "BH"), sig = p < .05,
           q = switch(fdr, roi = q_roi, region = q_reg, none = p),
           tier = factor(ifelse(q < .05, "fdr", ifelse(sig, "p", "ns")), names(tc))) %>%
    left_join(env, by = c("region", "side", "rank"))
  stopifnot(nrow(a) == 576, !anyNA(a$mid), nrow(ps) == 3, nrow(nul) == 6000)
  # ci: "none" (locked Figures 1-2), "lines" (faint 95% CI per specification) or "band" (CI as a shaded band).
  # Jamie, 2026-12-03: "any way to have confidence intervals for each estimate... let's see"
  lim <- range(c(a$partial_r, a$lo, a$hi, nul$median_pr, if (ci != "none") c(a$pr_ci_low, a$pr_ci_high))) + c(-.01, .01)
  th <- theme_minimal(base_size = 12) + theme(panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold", size = 12.5), plot.subtitle = element_text(size = 10.5, colour = "grey25"))
  panels <- map(sides, function(s) {
    d <- filter(a, side == s); q <- filter(ps, side == s); nn <- filter(nul, side == s)
    g1 <- ggplot(d, aes(rank)) +
      (if (perm) geom_ribbon(aes(ymin = lo, ymax = hi), fill = "grey80", alpha = .25)) +
      (if (ci == "band") geom_ribbon(aes(ymin = pr_ci_low, ymax = pr_ci_high), fill = acc, alpha = .13)) +
      (if (ci == "lines") geom_linerange(aes(ymin = pr_ci_low, ymax = pr_ci_high, colour = tier), linewidth = .25, alpha = .3)) +
      geom_hline(yintercept = 0, colour = "grey45", linewidth = .35) +
      geom_hline(yintercept = -r_crit, colour = "grey45", linetype = "dotted", linewidth = .45) +
      geom_hline(yintercept = q$median_pr, colour = acc, linewidth = .7, linetype = "dashed") +
      geom_point(aes(y = partial_r, colour = tier), size = .85) +
      scale_colour_manual(values = tc, guide = "none", drop = FALSE) +
      scale_x_continuous(breaks = c(1, 96, 192)) + coord_cartesian(ylim = lim) +
      labs(title = paste(s, tolower(reg)), subtitle = paste0(sprintf("median r = %s, %.0f%% p < .05", rf(q$median_pr), 100 * mean(d$sig)),
                             if (fdr != "none") sprintf(", %.0f%% FDR", 100 * mean(d$tier == "fdr")) else ""),
           x = "Rank (of 192)", y = if (s == "Left") "Partial r (stress, volume)" else NULL) + th
    g2 <- ggplot(mutate(nn, tail = median_pr <= q$median_pr), aes(y = median_pr, fill = tail)) +
      geom_histogram(bins = 40, colour = "white", linewidth = .1, boundary = q$median_pr) +
      scale_fill_manual(values = c(`TRUE` = acc, `FALSE` = "grey72"), guide = "none") +
      geom_hline(yintercept = q$median_pr, colour = acc, linewidth = .7, linetype = "dashed") +
      coord_cartesian(ylim = lim) +
      labs(title = " ", subtitle = pf(q$p_median_pr), x = "Null\nmedians", y = NULL) + th +
      theme(axis.text = element_blank(), panel.grid = element_blank(),
            plot.subtitle = element_text(size = 10.5, colour = "grey10", face = "bold"))
    if (!perm) g2 <- plot_spacer()
    if (!tiles) return(list(g1 + g2 + plot_layout(widths = c(4, 1))))
    # Jamie, 2026-12-03: show each model's specification under the curve "so that you can
    # see which models are and aren't significant, perhaps because of certain factors"
    tl <- d %>% transmute(rank, sig = tier,
      `No head-size adjustment` = head == "none", `eTIV (covariate)` = head == "eTIV_cov",
      `Proportion of eTIV` = head == "proportion", `Residual on eTIV` = head == "residual",
      `Brain volume (covariate)` = head == "BrainSegVol_cov", `Grey matter (covariate)` = head == "TotalGrayVol_cov",
      `+ CAT12 quality` = cat12, `+ Race` = race, `+ Parental education` = parent_educ,
      `+ Diagnostic group` = clinical, `Stress winsorized` = transform == "winsor95") %>%
      tidyr::pivot_longer(-c(rank, sig), names_to = "row", values_to = "on") %>% filter(on) %>%
      mutate(row = factor(row, rev(tile_rows)))
    g3 <- ggplot(tl, aes(rank, row, fill = sig)) + geom_tile(height = .75, width = 1) +
      geom_hline(yintercept = 5.5, colour = "grey55", linewidth = .3) +
      scale_fill_manual(values = tt, guide = "none", drop = FALSE) +
      scale_x_continuous(breaks = c(1, 96, 192), expand = expansion(add = 1)) + scale_y_discrete(drop = FALSE) +
      labs(x = "Rank (of 192)", y = NULL) + th +
      theme(panel.grid = element_blank(), axis.text.y = if (s == "Left") element_text(size = 8.5) else element_blank(),
            axis.title.y = element_text(size = 9, colour = "grey30"))
    if (perm) g2 <- g2 + labs(x = "Null medians") + theme(axis.title.x = element_text(size = 9.5))
    list(g1 + labs(x = NULL) + theme(axis.text.x = element_blank()) + scale_x_continuous(breaks = c(1, 96, 192), expand = expansion(add = 1)),
         g2, g3, plot_spacer())
  })
  if (tiles) {
    top <- unlist(map(panels, ~ .x[1:2]), recursive = FALSE); bot <- unlist(map(panels, ~ .x[3:4]), recursive = FALSE)
    lay <- wrap_plots(c(top, bot), ncol = 6, widths = rep(c(4, if (perm) 1 else .1), 3), heights = c(2.4, 1.25))
  } else lay <- wrap_plots(map(panels, 1), nrow = 1)
  fam <- switch(fdr, roi = "the 192 specifications of each ROI", region = "all 576 specifications of the region", "")
  key <- if (fdr == "none") paste0(sig_nm, " = p < .05") else
    paste0("full ", sig_nm, " = survives FDR (q < .05, across ", fam, "); pale = p < .05 only; grey = p ≥ .05")
  k1 <- if (fdr == "none") paste0(" (", key, ")") else ""
  k2 <- if (fdr == "none") "" else paste0("Colour: ", key, ".\n")
  if (!perm) return(lay + plot_annotation(
    title = paste0(reg, ": specification curves, FDR-corrected", title_sfx),
    subtitle = paste0(k2, "Each panel: 192 specifications ranked by partial r", k1,
                      switch(ci, lines = "; faint lines = 95% CIs", ""), ".\nDotted = approximate p = .05 (uncorrected). ",
                      tools::toTitleCase(an), " dashed line = observed median.",
                      if (tiles) "\nBelow each curve: the choices in each specification, one column per specification in the same order." else ""),
    caption = "Benjamini-Hochberg FDR; no permutation test.", theme = th))
  lay + plot_annotation(
    title = paste0(reg, ": specification curves against their permutation nulls", title_sfx),
    subtitle = paste0(k2, "Each panel: 192 specifications ranked by partial r", k1,
                      switch(ci, lines = "; faint lines = 95% CIs", band = "; shading = 95% CI of each specification", ""), ". Grey band = middle 95% of 2,000 permuted curves. Dotted = approximate p = .05.\n",
                      tools::toTitleCase(an), " dashed line = observed median; beside it, the 2,000 permuted medians on the same axis. ", tools::toTitleCase(an), " bars = as or more extreme than observed (the p value).",
                      if (tiles) paste0("\nBelow each curve: the choices in each specification, one column per specification in the same order", if (fdr == "none") paste0(" (", sig_nm, " = p < .05)") else "", ".") else ""),
    caption = cap, theme = th)
}
# Jamie, 2026-12-03: "Yes, both" (new side-by-side design for Figures 1-2) -> main figures now drawn by
# 55_figures_1_2.R; this block is retired so it cannot overwrite them. speccurve_perm() stays for 33 and 38.
if (FALSE && sys.nframe() == 0) {   # (retired) run directly: draw the main-text figures
f <- speccurve_perm("Amygdala", ci = "lines")   # Jamie, 2026-12-03: "Use the lines version"
ggsave(file.path(o, "figure_speccurve_perm_amygdala.png"), f, width = 12.5, height = 8.6, dpi = 300, bg = "white")
cat("Wrote", file.path(o, "figure_speccurve_perm_amygdala.png"), "\n")
# Hippocampus: Jamie, 2026-12-03: "do it for the hippocampus, but make different colors from the amygdala"
# (since superseded: one colour per figure, amygdala red, hippocampus orange; see the note at the top).
f <- speccurve_perm("Hippocampus", ci = "lines")   # Jamie, 2026-12-03: "Use the lines version"
ggsave(file.path(o, "figure_speccurve_perm_hippocampus.png"), f, width = 12.5, height = 8.6, dpi = 300, bg = "white")
cat("Wrote", file.path(o, "figure_speccurve_perm_hippocampus.png"), "\n")
# Jamie, 2026-12-03: "Commit those as the main first two figures" -> first two results figures:
# Figure 3 = amygdala, Figure 4 = hippocampus (Figures 1-2 stay the decision-node diagrams).
# Then: "Actually, put the decision-node diagrams in the supplement" -> Figure 1 = amygdala, Figure 2 = hippocampus.
file.copy(file.path(o, "figure_speccurve_perm_amygdala.png"), file.path(o, "figure1_speccurve_amygdala.png"), overwrite = TRUE)
file.copy(file.path(o, "figure_speccurve_perm_hippocampus.png"), file.path(o, "figure2_speccurve_hippocampus.png"), overwrite = TRUE)
cat("Main text: Figure 1 = amygdala, Figure 2 = hippocampus\n")
}
