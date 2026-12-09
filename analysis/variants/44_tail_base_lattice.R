# 44: the tail-alternatives boxplot (supplement figure 3) in base R graphics and in lattice.
# Jamie, 2026-12-03: "just give me different version, like from a different graphics package or something".
# Same data as 39/42/43. Run from the project root.
suppressPackageStartupMessages(library(lattice))
o <- "output"; out <- "figures_review/3_variants"
reg_col <- c(Amygdala = "#c0392b", Hippocampus = "#f47230")
alts <- c("raw", "winsor95", "winsor90", "log", "rankit", "tertile", "quintile", "top20")
lab <- c(raw = "Raw (reference)", winsor95 = "Winsorized 95th", winsor90 = "Winsorized 90th", log = "log(x + 1)",
         rankit = "Rank-based normal", tertile = "Tertiles (trend)", quintile = "Quintiles (trend)", top20 = "Top 20% vs rest")
d <- read.csv(file.path(o, "tail_alternatives_results.csv"))
stopifnot(all(table(d$region, d$stress_version) == 288))
d$method <- factor(lab[d$stress_version], rev(lab[alts]))
d$region <- factor(d$region, names(reg_col))
dfr <- 187 - 9; rc <- qt(.975, dfr) / sqrt(qt(.975, dfr)^2 + dfr)
pct <- with(d, tapply(p < .05, list(method, region), mean)) * 100
al <- function(c, a) vapply(a, function(x) adjustcolor(c, alpha.f = x), "")
lbl <- function(x) sub("^(-?)0\\.", "\\1.", format(x))
ttl <- "Handling the high-stress tail without dropping participants"
sub1 <- "Each box: 288 specifications (ROI × head size × covariates × diagnostic group). N = 187."
sub2 <- "Darker = raw stress (reference). Dotted = approximate p = .05. Right: % of specifications with p < .05."

# b1: base R graphics: notched boxes, points behind
png(file.path(out, "J_tail_r1_base_graphics.png"), width = 10, height = 5.6, units = "in", res = 220)
par(mfrow = c(1, 2), oma = c(0, 8.5, 4.2, 0), mar = c(4, .5, 2, 2.6), family = "Helvetica", las = 1, cex.axis = .85)
for (rg in names(reg_col)) {
  s <- d[d$region == rg, ]; col <- reg_col[[rg]]
  plot(NA, xlim = c(-.27, .03), ylim = c(.5, 8.5), yaxt = "n", xaxt = "n", xlab = "Partial r (stress, volume)", ylab = "", bty = "n")
  abline(v = seq(-.25, 0, .05), col = "grey92"); abline(v = 0, col = "grey45"); abline(v = -rc, col = "grey50", lty = 3)
  set.seed(1); points(s$partial_r, as.numeric(s$method) + runif(nrow(s), -.25, .25), pch = 16, cex = .3, col = al(col, .25))
  boxplot(partial_r ~ method, data = s, horizontal = TRUE, add = TRUE, yaxt = "n", xaxt = "n", outline = FALSE, notch = TRUE,
          col = al(col, c(rep(.25, 7), .65)), border = col, boxwex = .6, medlwd = 2.2, medcol = "black", staplewex = 0)
  axis(1, at = seq(-.25, 0, .05), labels = lbl(seq(-.25, 0, .05)), col = "grey60")
  if (rg == "Amygdala") axis(2, at = 1:8, labels = levels(d$method), tick = FALSE, outer = TRUE, line = -.5, cex.axis = .9)
  text(.03, 1:8, sprintf("%.0f%%", pct[, rg]), adj = 1, cex = .8, font = c(rep(1, 7), 2), col = "grey20", xpd = TRUE)
  mtext(rg, 3, .3, font = 2, cex = 1.05)
}
mtext(ttl, 3, 2.6, outer = TRUE, adj = 0, at = -.08, font = 2, cex = 1.15)
mtext(paste0(sub1, " Notch = rough 95% CI of the median."), 3, 1.4, outer = TRUE, adj = 0, at = -.08, cex = .8, col = "grey30")
mtext(sub2, 3, .45, outer = TRUE, adj = 0, at = -.08, cex = .8, col = "grey30")
dev.off()

# b2: lattice bwplot with jittered points, panel per region
p <- bwplot(method ~ partial_r | region, data = d, layout = c(2, 1), xlim = c(-.27, .03),
  par.settings = list(fontsize = list(text = 10), strip.background = list(col = "grey95"),
                      box.rectangle = list(col = "grey25"), box.umbrella = list(col = "grey25", lty = 1), plot.symbol = list(col = NA)),
  scales = list(x = list(at = seq(-.25, 0, .05), labels = lbl(seq(-.25, 0, .05)), alternating = 1), y = list(tck = 0)),
  xlab = "Partial r (stress, volume)", main = list(ttl, font = 2, cex = 1.05),
  sub = list(paste(sub1, sub2), cex = .7, col = "grey30"),
  panel = function(x, y, ...) {
    rg <- names(reg_col)[panel.number()]; col <- reg_col[[rg]]
    panel.abline(v = seq(-.25, 0, .05), col = "grey92"); panel.abline(v = 0, col = "grey45"); panel.abline(v = -rc, col = "grey50", lty = 3)
    panel.stripplot(x, y, jitter.data = TRUE, factor = .6, pch = 16, cex = .3, col = al(col, .3))
    fills <- al(col, c(rep(.25, 7), .65))
    for (i in 1:8) { v <- x[as.numeric(y) == i]; q <- quantile(v, c(.25, .5, .75))
      panel.rect(q[1], i - .28, q[3], i + .28, col = fills[i], border = col)
      panel.segments(q[2], i - .28, q[2], i + .28, lwd = 2.2)
      w <- boxplot.stats(v)$stats; panel.segments(w[1], i, q[1], i, col = col); panel.segments(q[3], i, w[5], i, col = col) }
    panel.text(.03, 1:8, sprintf("%.0f%%", pct[, rg]), adj = 1, cex = .75, col = "grey20")
  })
png(file.path(out, "J_tail_r2_lattice.png"), width = 10, height = 5.6, units = "in", res = 220); print(p); dev.off()
cat("44 done\n")
