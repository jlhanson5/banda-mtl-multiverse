# 32_decision_nodes.R — supplementary decision-node diagrams S10 (primary multiverse) and S11 (secondary analysis).
# Jamie, 2026-12-03: "Draw them"; then, from the style rounds (design variants 50, 51): "Let's go with 03 B. Network with
# curves (refined 10): node-coloured links, dots, labels above — plain ... but maybe track the multiplying amounts
# more?" -> network of every option joined to every option at the next node, no highlighted path, with the running
# number of specifications under each node. Nodes are read from the fns.R grid and checked against the saved results,
# so the diagrams cannot drift from the analysis. Run from the project root.
source("analysis/00_data.R")
source("analysis/helpers/fns.R")
suppressPackageStartupMessages(library(ggplot2))
source("analysis/helpers/paths.R"); rd <- function(f) read.csv(out_path(f))

# ---- checks: the grid and the saved results agree with the diagrams -----------------------------
pg <- filter(grid, primary)
stopifnot(nrow(pg) == 1152, all(count(pg, region)$n == 576), n_distinct(pg$head) == 6,
          setequal(unique(pg$transform), c("raw", "winsor95")), all(pg$puberty), identical(fixed_covs, c("interview_age", "sex")))
stopifnot(nrow(filter(rd("core_multiverse_results.csv"), sample == "common", primary)) == 1152)
ss <- rd("strain_secondary_results.csv"); stopifnot(nrow(ss) == 6912, all(count(ss, region)$n == 3456))

red <- "#c0392b"; ora <- "#f47230"; ink <- "grey15"; mute <- "grey45"
P7 <- list(c("Region of interest", "Left", "Right", "Total"),
           c("Head size", "None", "eTIV covariate", "Proportion of eTIV", "Residual on eTIV", "Brain volume covariate", "Grey matter covariate"),
           c("CAT12 quality", "Out", "In"), c("Race", "Out", "In"), c("Parental education", "Out", "In"),
           c("Diagnostic group", "Out", "In"), c("Stress scaling", "Raw", "Winsorized (95th)"))
S6 <- c("STRAIN score", "Total severity (primary)", "Total count", "Acute severity", "Acute count", "Chronic severity", "Chronic count")
stopifnot(prod(sapply(P7, length) - 1) == 576)
th <- theme_void(base_size = 10) + theme(plot.title = element_text(face = "bold", size = 13, colour = ink, margin = margin(b = 3)),
  plot.subtitle = element_text(size = 9.5, colour = mute, margin = margin(b = 10)), plot.caption = element_text(size = 8.8, colour = mute, hjust = 0),
  plot.margin = margin(14, 16, 12, 16))
cur <- function(x0, y0, x1, y1, n = 40) { t <- seq(0, 1, length.out = n); s <- t * t * (3 - 2 * t); data.frame(x = x0 + (x1 - x0) * t, y = y0 + (y1 - y0) * s) }
f0 <- function(x) format(x, big.mark = ",", trim = TRUE)

net_fig <- function(N, title, subtitle, caption, per_region_note) {
  k <- sapply(N, length) - 1; L <- length(N); nc <- colorRampPalette(c(red, ora))(L); sp <- .55
  d <- bind_rows(lapply(seq_len(L), function(l) data.frame(lev = l, opt = N[[l]][-1], j = seq_len(k[l])))) %>%
    group_by(lev) %>% mutate(y = (j - (n() + 1) / 2) * sp) %>% ungroup()
  e <- bind_rows(lapply(2:L, function(l) { a <- filter(d, lev == l - 1); b <- filter(d, lev == l); ee <- expand.grid(i = seq_len(nrow(a)), q = seq_len(nrow(b)))
    bind_rows(lapply(seq_len(nrow(ee)), function(r) cbind(cur(l - 1, a$y[ee$i[r]], l, b$y[ee$q[r]]), id = paste(l, r), l = l))) }))
  cp <- cumprod(k); top <- max(d$y) + .5; bot <- min(d$y) - .3
  ggplot() +
    geom_path(data = e, aes(x, y, group = id, colour = factor(l)), linewidth = .4, alpha = .45) + scale_colour_manual(values = nc[-1], guide = "none") +
    geom_point(data = d, aes(lev, y), size = 3.6, colour = nc[d$lev]) +
    geom_label(data = d, aes(lev, y + .19, label = opt), size = 2.7, text.colour = ink, fill = alpha("white", .92), border.colour = NA,
               label.padding = unit(c(.08, .2, .08, .2), "lines"), label.r = unit(.2, "lines")) +
    annotate("text", x = seq_len(L), y = top + .45, label = sapply(N, `[`, 1), fontface = "bold", size = 3.25, colour = nc) +
    annotate("text", x = seq_len(L), y = top + .17, label = paste(k, "options"), size = 2.9, colour = mute) +
    # running count: specifications so far, with the multiplier on the arrow between nodes
    annotate("segment", x = seq_len(L - 1) + .2, xend = seq_len(L - 1) + .8, y = bot - .35, yend = bot - .35, colour = "grey70", linewidth = .35,
             arrow = arrow(length = unit(.12, "cm"), type = "closed")) +
    annotate("text", x = seq_len(L - 1) + .5, y = bot - .2, label = paste0("× ", k[-1]), size = 2.8, colour = mute) +
    annotate("text", x = seq_len(L), y = bot - .35, label = f0(cp), size = c(rep(3.9, L - 1), 5.2), fontface = "bold", colour = nc) +
    annotate("text", x = seq_len(L), y = bot - .62, label = c(rep("so far", L - 1), per_region_note), size = 2.7, colour = mute) +
    coord_cartesian(xlim = c(.55, L + .45), ylim = c(bot - .75, top + .55)) +
    labs(title = title, subtitle = subtitle, caption = caption) + th
}

g1 <- net_fig(P7, "Decision nodes of the primary multiverse",
  "Every option is joined to every option at the next node; any route from left to right is one specification. Numbers below: specifications so far.",
  "Age, sex and puberty are in every model · effect = partial r for stress · amygdala and hippocampus analysed separately (1,152 in all) · N = 187",
  "per region")
ggsave(out_path("decision_nodes_primary.png"), g1, width = 12, height = 6.4, dpi = 300, bg = "white")

g2 <- net_fig(c(list(S6), P7), "Decision nodes of the secondary analysis",
  "Each of six STRAIN scores replaces total severity in every primary specification. Numbers below: specifications so far.",
  "Scores are nested (total = acute + chronic), so the six are not independent tests · same participants and model as the primary analysis · N = 187",
  "per region")
ggsave(out_path("decision_nodes_secondary.png"), g2, width = 13.5, height = 6.6, dpi = 300, bg = "white")
cat("49 done\n")
