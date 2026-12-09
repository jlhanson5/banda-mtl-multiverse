# 51: ten decision-node diagrams inspired by 50's 01 (tree) and 10 (network): five designs, each plain and with the
# reference specification highlighted. Jamie, 2026-12-03: "I like: 01 Decision tree ... 10 Network ... give me 10
# variations inspired by those... perhaps without the one strong highlight... or do a non-highlighted and
# highlighted path version". Run from the project root.
suppressPackageStartupMessages({ library(dplyr); library(ggplot2) })
out <- "figures_review/3_variants"; F <- "P_tree"
vs <- function(g, k, nm, w = 12, h = 6.2) ggsave(file.path(out, sprintf("%s_%02d_%s.png", F, k, nm)), g, width = w, height = h, dpi = 200, bg = "white")
red <- "#c0392b"; ora <- "#f47230"; ink <- "grey15"; mute <- "grey45"
nc <- colorRampPalette(c(red, ora))(7)
tint <- function(c, k) unname(vapply(c, function(x) colorRampPalette(c("white", x))(10)[k], ""))
N7 <- list(c("Region", "Left", "Right", "Total"),
           c("Head size", "None", "eTIV covariate", "Proportion of eTIV", "Residual on eTIV", "Brain volume", "Grey matter"),
           c("CAT12 quality", "Out", "In"), c("Race", "Out", "In"), c("Parental education", "Out", "In"),
           c("Diagnostic group", "Out", "In"), c("Stress", "Raw", "Winsorized"))
k7 <- sapply(N7, length) - 1; stopifnot(prod(k7) == 576)
refj <- c(1, 2, 2, 2, 2, 1, 1)   # reference: left, eTIV covariate, CAT12/race/parental education in, diagnostic group out, raw
sp <- .55
d <- bind_rows(lapply(1:7, function(l) data.frame(lev = l, opt = N7[[l]][-1], j = seq_len(k7[l])))) %>%
  group_by(lev) %>% mutate(y = (j - (n() + 1) / 2) * sp, on = j == refj[lev]) %>% ungroup() %>% mutate(col = nc[lev])
cur <- function(x0, y0, x1, y1, n = 40) { t <- seq(0, 1, length.out = n); s <- t * t * (3 - 2 * t); data.frame(x = x0 + (x1 - x0) * t, y = y0 + (y1 - y0) * s) }
net <- function(x0off = 0, x1off = 0, straight = FALSE) bind_rows(lapply(2:7, function(l) { a <- filter(d, lev == l - 1); b <- filter(d, lev == l)
  ee <- expand.grid(i = seq_len(nrow(a)), k = seq_len(nrow(b)))
  bind_rows(lapply(seq_len(nrow(ee)), function(q) cbind(cur(l - 1 + x0off, a$y[ee$i[q]], l - x1off, b$y[ee$k[q]], if (straight) 2 else 40),
    id = paste(l, q), on = a$on[ee$i[q]] & b$on[ee$k[q]], l = l))) }))
tree <- function() { r <- filter(d, on); bind_rows(
  bind_rows(lapply(seq_len(3), function(i) cbind(cur(0, 0, 1, d$y[i]), id = paste0("r", i), on = d$on[i], l = 1))),
  bind_rows(lapply(2:7, function(l) { b <- filter(d, lev == l); a <- filter(r, lev == l - 1)
    bind_rows(lapply(seq_len(nrow(b)), function(q) cbind(cur(l - 1, a$y, l, b$y[q]), id = paste(l, q), on = b$on[q], l = l))) }))) }
ttl <- "Decision nodes of the primary multiverse"
foot <- "576 specifications per region (amygdala, hippocampus) · age, sex and puberty in every model · effect = partial r for stress · N = 187"
th <- theme_void(base_size = 10) + theme(plot.title = element_text(face = "bold", size = 13, colour = ink, margin = margin(b = 3)),
  plot.subtitle = element_text(size = 9.5, colour = mute, margin = margin(b = 10)), plot.caption = element_text(size = 8.8, colour = mute, hjust = 0),
  plot.margin = margin(14, 16, 12, 16))
hdr <- function(y = 2.05, x = 1:7) list(annotate("text", x = x, y = y, label = sapply(N7, `[`, 1), fontface = "bold", size = 3.25, colour = nc),
                                        annotate("text", x = x, y = y - .28, label = paste0("× ", k7), size = 3, colour = mute))
subH <- "Highlighted: the reference specification (left ROI, eTIV covariate, CAT12, race and parental education in, diagnostic group out, raw stress)."
pl <- function(H, plain, high) if (H) high else plain
k <- 0

# A: tree (refined 01): edges coloured by node, white pills with node-coloured borders
for (H in c(FALSE, TRUE)) {
  e <- tree(); k <- k + 1
  g <- ggplot() + geom_path(data = e, aes(x, y, group = id), colour = tint(nc[e$l], 5)[!duplicated(e$id)][match(e$id, unique(e$id))], linewidth = .55) +
    { if (H) geom_path(data = filter(e, on), aes(x, y, group = id), colour = red, linewidth = 1.1) } +
    geom_label(data = d, aes(lev, y, label = opt), fill = if (H) ifelse(d$on, red, "white") else "white", border.colour = d$col,
               text.colour = if (H) ifelse(d$on, "white", ink) else ink, size = 2.85, label.r = unit(.5, "lines"), linewidth = .45) +
    annotate("point", x = 0, y = 0, size = 3.4, colour = ink) + hdr() +
    coord_cartesian(xlim = c(-.2, 7.5), ylim = c(-1.7, 2.15)) +
    labs(title = ttl, subtitle = pl(H, "Each choice splits again at the next node (one branch shown splitting at each step).", subH), caption = foot) + th
  vs(g, k, paste0("tree_", pl(H, "plain", "highlight")))
}

# B: network with curves coloured by node; dots and labels above (refined 10)
for (H in c(FALSE, TRUE)) {
  e <- net(); k <- k + 1
  g <- ggplot() + geom_path(data = e, aes(x, y, group = id, colour = factor(l)), linewidth = .4, alpha = if (H) .25 else .45) +
    scale_colour_manual(values = nc[-1], guide = "none") +
    { if (H) geom_path(data = filter(e, on), aes(x, y, group = id), colour = ink, linewidth = 1.05) } +
    geom_point(data = d, aes(lev, y), size = 3.6, colour = d$col) +
    { if (H) geom_point(data = filter(d, on), aes(lev, y), size = 1.6, colour = "white") } +
    geom_text(data = d, aes(lev, y, label = opt), nudge_y = .19, size = 2.7, colour = ink) + hdr() +
    coord_cartesian(xlim = c(.6, 7.4), ylim = c(-1.6, 2.15)) +
    labs(title = ttl, subtitle = pl(H, "Any route from left to right is one specification: 576 routes per region.", subH), caption = foot) + th
  vs(g, k, paste0("network_curves_", pl(H, "plain", "highlight")))
}

# C: network with straight lines and pills on top
for (H in c(FALSE, TRUE)) {
  e <- net(straight = TRUE); k <- k + 1
  g <- ggplot() + geom_path(data = e, aes(x, y, group = id), colour = "grey78", linewidth = .35) +
    { if (H) geom_path(data = filter(e, on), aes(x, y, group = id), colour = red, linewidth = 1.1) } +
    geom_label(data = d, aes(lev, y, label = opt), fill = if (H) ifelse(d$on, red, tint(d$col, 2)) else tint(d$col, 2), border.colour = NA,
               text.colour = if (H) ifelse(d$on, "white", ink) else ink, size = 2.85, label.r = unit(.6, "lines"), label.padding = unit(c(.3, .55, .3, .55), "lines")) +
    hdr() + coord_cartesian(xlim = c(.5, 7.5), ylim = c(-1.6, 2.15)) +
    labs(title = ttl, subtitle = pl(H, "Any route from left to right is one specification: 576 routes per region.", subH), caption = foot) + th
  vs(g, k, paste0("network_straight_", pl(H, "plain", "highlight")))
}

# D: vertical network: nodes as rows top to bottom, options spread across
for (H in c(FALSE, TRUE)) {
  e <- net(); k <- k + 1; dv <- d %>% mutate(x = y * 1.9, yy = -lev)
  ev <- e %>% mutate(xx = y * 1.9, yy = -x)
  g <- ggplot() + geom_path(data = ev, aes(xx, yy, group = id, colour = factor(l)), linewidth = .4, alpha = if (H) .22 else .4) +
    scale_colour_manual(values = nc[-1], guide = "none") +
    { if (H) geom_path(data = filter(ev, on), aes(xx, yy, group = id), colour = ink, linewidth = 1.05) } +
    geom_label(data = dv, aes(x, yy, label = opt), fill = if (H) ifelse(dv$on, ink, "white") else "white", border.colour = dv$col,
               text.colour = if (H) ifelse(dv$on, "white", ink) else ink, size = 2.8, label.r = unit(.5, "lines"), linewidth = .45) +
    annotate("text", x = -3.55, y = -(1:7), label = sapply(N7, `[`, 1), hjust = 1, fontface = "bold", size = 3.2, colour = nc) +
    annotate("text", x = -3.55, y = -(1:7) - .22, label = paste0("× ", k7), hjust = 1, size = 2.9, colour = mute) +
    coord_cartesian(xlim = c(-5.2, 3.2), ylim = c(-7.35, -.65)) +
    labs(title = ttl, subtitle = pl(H, "Any route from top to bottom is one specification: 576 routes per region.", sub("\\.$", ".", subH)), caption = foot) + th
  vs(g, k, paste0("network_vertical_", pl(H, "plain", "highlight")), w = 10, h = 7.6)
}

# E: network into shaded node columns (each node a soft band holding its options)
for (H in c(FALSE, TRUE)) {
  e <- net(x0off = .3, x1off = .3); k <- k + 1
  band <- d %>% group_by(lev) %>% summarise(ymin = min(y) - .3, ymax = max(y) + .3, col = first(col))
  g <- ggplot() + geom_path(data = e, aes(x, y, group = id, colour = factor(l)), linewidth = .4, alpha = if (H) .25 else .5) +
    scale_colour_manual(values = nc[-1], guide = "none") +
    { if (H) geom_path(data = filter(e, on), aes(x, y, group = id), colour = red, linewidth = 1.1) } +
    geom_rect(data = band, aes(xmin = lev - .3, xmax = lev + .3, ymin = ymin, ymax = ymax), fill = tint(band$col, 2), colour = NA) +
    { if (H) geom_rect(data = filter(d, on), aes(xmin = lev - .3, xmax = lev + .3, ymin = y - .2, ymax = y + .2), fill = red, colour = NA) } +
    geom_text(data = d, aes(lev, y, label = opt), size = 2.85, colour = if (H) ifelse(d$on, "white", ink) else ink,
              fontface = if (H) ifelse(d$on, "bold", "plain") else "plain") + hdr() +
    coord_cartesian(xlim = c(.6, 7.4), ylim = c(-1.75, 2.15)) +
    labs(title = ttl, subtitle = pl(H, "Any route from left to right is one specification: 576 routes per region.", subH), caption = foot) + th
  vs(g, k, paste0("network_bands_", pl(H, "plain", "highlight")))
}
cat("51 done\n")
