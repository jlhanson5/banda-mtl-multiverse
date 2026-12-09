# 50: ten styles for the primary decision-node diagram (supplement S1).
# Jamie, 2026-12-03: "the decision-node diagrams don't look very elegant, can you give me 10 variations that look
# cooler than that". Same content as 49 (nodes checked against the fns.R grid there). The chosen style is then
# applied to the secondary diagram (S2). Run from the project root.
suppressPackageStartupMessages({ library(dplyr); library(ggplot2) })
out <- "figures_review/3_variants"; F <- "O_nodes"
vs <- function(g, k, nm, w = 12, h = 6.2) ggsave(file.path(out, sprintf("%s_%02d_%s.png", F, k, nm)), g, width = w, height = h, dpi = 200, bg = "white")
red <- "#c0392b"; ora <- "#f47230"; ink <- "grey15"; mute <- "grey45"
grad <- colorRampPalette(c(red, ora))
tint <- function(c, k) unname(vapply(c, function(x) colorRampPalette(c("white", x))(10)[k], ""))
# five nodes (covariates as one 2^3 node) and seven nodes (covariates split into three binary choices)
N5 <- list(
  list(t = "Region of interest", n = "3", o = c("Left", "Right", "Total")),
  list(t = "Head-size adjustment", n = "6", o = c("None", "eTIV covariate", "Proportion of eTIV", "Residual on eTIV", "Brain volume covariate", "Grey matter covariate")),
  list(t = "Optional covariates", n = "8", o = c("CAT12 quality", "Race", "Parental education"), note = "each in or out"),
  list(t = "Diagnostic group", n = "2", o = c("Out", "In")),
  list(t = "Stress scaling", n = "2", o = c("Raw", "Winsorized (95th)")))
N7 <- list(c("Region", "Left", "Right", "Total"),
           c("Head size", "None", "eTIV covariate", "Proportion of eTIV", "Residual on eTIV", "Brain volume", "Grey matter"),
           c("CAT12 quality", "Out", "In"), c("Race", "Out", "In"), c("Parental education", "Out", "In"),
           c("Diagnostic group", "Out", "In"), c("Stress", "Raw", "Winsorized"))
k7 <- sapply(N7, length) - 1; stopifnot(prod(k7) == 576, prod(as.numeric(sapply(N5, `[[`, "n"))) == 576)
ttl <- "Decision nodes of the primary multiverse"
foot <- "576 specifications per region (amygdala, hippocampus) · age, sex and puberty in every model · effect = partial r for stress · N = 187"
thv <- theme_void(base_size = 10) + theme(plot.title = element_text(face = "bold", size = 13, colour = ink, margin = margin(b = 3)),
  plot.subtitle = element_text(size = 9.5, colour = mute, margin = margin(b = 10)), plot.caption = element_text(size = 8.8, colour = mute, hjust = 0),
  plot.margin = margin(14, 16, 12, 16))
nc5 <- grad(5); nc7 <- grad(7)
pill <- function(d, fill, col, size = 3.1, tcol = ink, r = .5) geom_label(data = d, aes(x, y, label = lab), fill = fill, colour = col,
  label.r = unit(r, "lines"), label.padding = unit(c(.35, .7, .35, .7), "lines"), size = size, text.colour = tcol, linewidth = .4)

# 01: decision tree that fans out from one branch per level (the reference path), siblings greyed
lv <- lapply(seq_along(N7), function(i) data.frame(lev = i, opt = N7[[i]][-1], j = seq_len(k7[i])))
d1 <- bind_rows(lv) %>% group_by(lev) %>% mutate(y = (j - (n() + 1) / 2) * .62, on = j == c(1, 2, 2, 2, 2, 1, 1)[lev]) %>% ungroup()
ref <- d1 %>% filter(on) %>% arrange(lev)
par1 <- d1 %>% filter(lev > 1) %>% left_join(ref %>% transmute(lev = lev + 1, py = y), by = "lev") %>% mutate(px = lev - 1)
cur <- function(x0, y0, x1, y1, n = 40) { t <- seq(0, 1, length.out = n); s <- t * t * (3 - 2 * t); data.frame(x = x0 + (x1 - x0) * t, y = y0 + (y1 - y0) * s) }
e1 <- bind_rows(lapply(seq_len(nrow(par1)), function(i) with(par1[i, ], cbind(cur(px, py, lev, y), id = i, on = on, lev = lev))))
e0 <- bind_rows(lapply(seq_len(3), function(i) cbind(cur(-.35, 0, 1, d1$y[i]), id = 100 + i, on = d1$on[i], lev = 1)))
g <- ggplot() + geom_path(data = bind_rows(e0, e1), aes(x, y, group = id, colour = on, linewidth = on)) +
  scale_colour_manual(values = c(`TRUE` = red, `FALSE` = "grey80"), guide = "none") + scale_linewidth_manual(values = c(`TRUE` = .9, `FALSE` = .4), guide = "none") +
  geom_label(data = d1, aes(lev, y, label = opt, fill = on, colour = on), label.r = unit(.45, "lines"), size = 2.75, linewidth = .35,
             text.colour = ifelse(d1$on, "white", ink)) +
  scale_fill_manual(values = c(`TRUE` = red, `FALSE` = "white"), guide = "none") +
  annotate("point", x = -.35, y = 0, size = 3.2, colour = ink) +
  annotate("text", x = seq_along(N7), y = 2.15, label = sapply(N7, `[`, 1), fontface = "bold", size = 3.2, colour = ink) +
  annotate("text", x = seq_along(N7), y = 1.8, label = paste0("× ", k7), size = 3, colour = mute) +
  coord_cartesian(xlim = c(-.5, 7.6), ylim = c(-2, 2.3)) +
  labs(title = ttl, subtitle = "Every branch splits again at the next node; the highlighted path is the reference specification (left amygdala/hippocampus, eTIV covariate, all covariates in).",
       caption = foot) + thv
vs(g, 1, "fan_tree")

# 02: columns of rounded pills under colour-graded headers
d2 <- bind_rows(lapply(seq_along(N5), function(i) data.frame(i = i, x = i * 2.4, y = -seq_along(N5[[i]]$o) * .75 - .4, lab = N5[[i]]$o)))
h2 <- data.frame(x = seq_along(N5) * 2.4, y = .35, lab = sapply(N5, `[[`, "t"), n = sapply(N5, `[[`, "n"), col = nc5)
g <- ggplot() +
  geom_label(data = h2, aes(x, y, label = lab, fill = col), colour = NA, text.colour = "white", fontface = "bold", size = 3.3, label.r = unit(.6, "lines"),
             label.padding = unit(c(.5, .9, .5, .9), "lines")) + scale_fill_identity() +
  annotate("text", x = h2$x, y = -.25, label = paste(h2$n, "options"), size = 2.9, colour = mute) +
  geom_label(data = d2, aes(x, y, label = lab), fill = "white", colour = tint(nc5[d2$i], 6), text.colour = ink, size = 3,
             label.r = unit(.6, "lines"), linewidth = .5, label.padding = unit(c(.35, .7, .35, .7), "lines")) +
  annotate("text", x = h2$x[-5] + 1.2, y = .35, label = "×", size = 6, colour = "grey60") +
  annotate("text", x = sum(range(h2$x)) / 2, y = -5.55, label = "3 × 6 × 8 × 2 × 2 = 576", size = 5.2, fontface = "bold", colour = red) +
  annotate("text", x = d2$x[d2$i == 3][3], y = -3.05, label = "each in or out", size = 2.7, fontface = "italic", colour = mute) +
  coord_cartesian(xlim = c(1.1, 13.1), ylim = c(-5.9, .8)) + labs(title = ttl, caption = foot) + thv
vs(g, 2, "pills_graded_headers")

# 03: one row per node: number badge, name, options as pills along the row
d3 <- bind_rows(lapply(seq_along(N5), function(i) { o <- N5[[i]]$o; w <- nchar(o) * .068 + .5
  data.frame(i = i, y = -i, lab = o, x = 3.6 + cumsum(w) - w / 2 + (seq_along(o) - 1) * .15) }))
g <- ggplot() +
  annotate("segment", x = .45, xend = .45, y = -1, yend = -5, colour = "grey85", linewidth = 2.5) +
  annotate("point", x = .45, y = -(1:5), size = 11, colour = nc5) +
  annotate("text", x = .45, y = -(1:5), label = sapply(N5, `[[`, "n"), colour = "white", fontface = "bold", size = 4.4) +
  annotate("text", x = .95, y = -(1:5), label = sapply(N5, `[[`, "t"), hjust = 0, fontface = "bold", size = 3.5, colour = ink) +
  geom_label(data = d3, aes(x, y, label = lab), fill = tint(nc5[d3$i], 2), colour = NA, text.colour = ink, size = 3, label.r = unit(.6, "lines"),
             label.padding = unit(c(.3, .6, .3, .6), "lines")) +
  annotate("text", x = 3.55, y = -3 - .32, label = "each in or out", hjust = 0, size = 2.7, fontface = "italic", colour = mute) +
  annotate("text", x = .45, y = -5.85, label = "= 576", hjust = .3, size = 5.4, fontface = "bold", colour = red) +
  annotate("text", x = 1.25, y = -5.85, label = "specifications per region", hjust = 0, size = 3.4, colour = ink) +
  coord_cartesian(xlim = c(0, 13), ylim = c(-6.2, -.5)) + labs(title = ttl, caption = foot) + thv
vs(g, 3, "rows_with_badges", h = 5.8)

# 04: garden of forking paths: every path drawn, 1 -> 3 -> 18 -> ... -> 576
cp <- cumprod(k7); P <- c(1, cp); pos <- function(n) if (n == 1) 0 else seq(-1, 1, length.out = n)
e4 <- bind_rows(lapply(seq_along(k7), function(l) { yc <- pos(P[l + 1]); yp <- pos(P[l]); par <- ceiling(seq_len(P[l + 1]) / k7[l])
  bind_rows(lapply(seq_along(yc), function(i) cbind(cur(l - 1, yp[par[i]], l, yc[i], 24), id = paste(l, i), l = l))) }))
g <- ggplot(e4, aes(x, y, group = id, colour = factor(l))) + geom_path(linewidth = .18, alpha = .55) +
  scale_colour_manual(values = nc7, guide = "none") +
  annotate("point", x = 0, y = 0, size = 3, colour = ink) +
  annotate("text", x = 1:7 - .5, y = 1.32, label = sapply(N7, `[`, 1), fontface = "bold", size = 3.1, colour = ink) +
  annotate("text", x = 1:7 - .5, y = 1.14, label = paste0("× ", k7), size = 3, colour = mute) +
  annotate("text", x = 1:7, y = -1.18, label = format(cp, big.mark = ","), size = 3.3, fontface = "bold", colour = nc7) +
  annotate("text", x = 7.12, y = 0, label = "576\nspecifications\nper region", hjust = 0, size = 3.6, fontface = "bold", colour = ora, lineheight = .9) +
  coord_cartesian(xlim = c(-.1, 8), ylim = c(-1.25, 1.4)) +
  labs(title = ttl, subtitle = "Every path through the seven choices is one specification. Numbers below: paths so far.", caption = foot) + thv
vs(g, 4, "forking_paths")

# 05: typographic: no boxes, big counts, hairline rules
x5 <- seq(0, by = 2.45, length.out = 5)
o5 <- bind_rows(lapply(1:5, function(i) data.frame(x = x5[i], y = -1.25 - seq_along(N5[[i]]$o) * .38, lab = N5[[i]]$o)))
g <- ggplot() +
  annotate("segment", x = x5[-1] - .25, xend = x5[-1] - .25, y = .45, yend = -3.85, colour = "grey85", linewidth = .3) +
  annotate("text", x = x5, y = 0, label = sapply(N5, `[[`, "n"), hjust = 0, size = 13, fontface = "bold", colour = nc5) +
  annotate("text", x = x5, y = -.8, label = sapply(N5, `[[`, "t"), hjust = 0, size = 3.5, fontface = "bold", colour = ink) +
  geom_text(data = o5, aes(x, y, label = lab), hjust = 0, size = 3.15, colour = "grey30") +
  annotate("text", x = x5[3], y = -2.75, label = "each in or out", hjust = 0, size = 2.8, fontface = "italic", colour = mute) +
  annotate("text", x = x5[-1] - .25, y = 0, label = "×", size = 6, colour = "grey55") +
  annotate("text", x = 0, y = -4.15, label = "= 576 specifications per region", hjust = 0, size = 5, fontface = "bold", colour = ink) +
  coord_cartesian(xlim = c(0, 12.2), ylim = c(-4.4, .6)) + labs(title = ttl, caption = foot) + thv
vs(g, 5, "typographic", h = 5.4)

# 06: sunburst: rings from the centre out, one ring per choice; segments = paths so far
s6 <- bind_rows(lapply(seq_along(k7), function(l) { n <- cp[l]; j <- seq_len(n)
  data.frame(l = l, xmin = (j - 1) / n, xmax = j / n, opt = ((j - 1) %% k7[l]) + 1) })) %>%
  mutate(fill = mapply(function(l, o) tint(nc7[l], c(10, 6)[(o - 1) %% 2 + 1]), l, opt))
lab6 <- bind_rows(lapply(1:1, function(l) { n <- cp[l]; j <- seq_len(n); data.frame(l = l, x = (j - .5) / n, lab = rep(N7[[l]][-1], length.out = n)) }))
g <- ggplot() + geom_rect(data = s6, aes(xmin = xmin, xmax = xmax, ymin = l + 1.3, ymax = l + 2.25, fill = fill), colour = "white", linewidth = .15) +
  scale_fill_identity() +
  annotate("text", x = 0, y = 0, label = "576", size = 9, fontface = "bold", colour = ink) +
  annotate("text", x = .5, y = 0, label = "", size = 1) +
  coord_polar(start = 0) + scale_y_continuous(limits = c(0, 9.25)) + thv
leg6 <- ggplot() + annotate("point", x = 0, y = -(1:7), size = 4.5, colour = nc7) +
  annotate("text", x = .15, y = -(1:7), label = paste0(sapply(N7, `[`, 1), "  (", sub("Residual on eTIV / ", "Residual on eTIV /\n", sapply(N7, function(v) paste(v[-1], collapse = " / "))), ")"), hjust = 0, size = 3.1, colour = ink) +
  annotate("text", x = -.05, y = -.1, label = "Rings, inside out", hjust = 0, size = 3.4, fontface = "bold", colour = ink) +
  annotate("text", x = -.05, y = -8.1, label = "Each ring splits every segment of the ring inside it;\nthe outer ring has 576 segments, one per specification.", hjust = 0, size = 3, colour = mute, lineheight = .95) +
  coord_cartesian(xlim = c(-.1, 3), ylim = c(-8.6, .3)) + thv
suppressPackageStartupMessages(library(patchwork))
g <- (g | leg6) + plot_layout(widths = c(1, 1.15)) + plot_annotation(title = ttl, caption = foot, theme = thv)
vs(g, 6, "sunburst", h = 6.4)

# 07: cards with a big number, options listed underneath
x7 <- seq(0, by = 2.5, length.out = 5)
o7 <- bind_rows(lapply(1:5, function(i) data.frame(i = i, x = x7[i] + .15, y = -1.35 - seq_along(N5[[i]]$o) * .36, lab = N5[[i]]$o)))
g <- ggplot() +
  annotate("rect", xmin = x7, xmax = x7 + 2.1, ymin = -3.75, ymax = .55, fill = "grey97", colour = NA) +
  annotate("rect", xmin = x7, xmax = x7 + 2.1, ymin = .47, ymax = .55, fill = nc5, colour = NA) +
  annotate("text", x = x7 + .15, y = -.05, label = sapply(N5, `[[`, "n"), hjust = 0, size = 12, fontface = "bold", colour = nc5) +
  annotate("text", x = x7 + .15, y = -.85, label = sapply(N5, `[[`, "t"), hjust = 0, size = 3.3, fontface = "bold", colour = ink) +
  geom_text(data = o7, aes(x, y, label = paste("·", lab)), hjust = 0, size = 3, colour = "grey30") +
  annotate("text", x = x7[3] + .15, y = -2.8, label = "each in or out", hjust = 0, size = 2.7, fontface = "italic", colour = mute) +
  annotate("text", x = x7[-1] - .2, y = -1.6, label = "×", size = 6, colour = "grey60") +
  annotate("text", x = x7[5] + 2.1, y = -4.25, label = "= 576 per region", hjust = 1, size = 5, fontface = "bold", colour = red) +
  coord_cartesian(xlim = c(0, 12.2), ylim = c(-4.5, .7)) + labs(title = ttl, caption = foot) + thv
vs(g, 7, "cards", h = 5.4)

# 08: the equation itself, large, with the options as footnotes under each factor
x8 <- c(0, 1.7, 3.4, 5.1, 6.8, 8.5)
o8 <- bind_rows(lapply(1:5, function(i) data.frame(x = x8[i + 1], y = -1.05 - seq_along(N5[[i]]$o) * .3, lab = N5[[i]]$o)))
g <- ggplot() +
  annotate("text", x = x8[1], y = 0, label = "576", size = 20, fontface = "bold", colour = ink) +
  annotate("text", x = (x8[1] + x8[2]) / 2 + .1, y = 0, label = "=", size = 12, colour = "grey60") +
  annotate("text", x = x8[-1], y = 0, label = sapply(N5, `[[`, "n"), size = 20, fontface = "bold", colour = nc5) +
  annotate("text", x = (x8[2:5] + x8[3:6]) / 2, y = 0, label = "×", size = 10, colour = "grey60") +
  annotate("text", x = x8[1], y = -.75, label = "specifications\nper region", size = 3.2, colour = mute, lineheight = .9) +
  annotate("text", x = x8[-1], y = -.75, label = sapply(N5, `[[`, "t"), size = 3.2, fontface = "bold", colour = nc5) +
  geom_text(data = o8, aes(x, y, label = lab), size = 2.85, colour = "grey30") +
  annotate("text", x = x8[4], y = -2.12, label = "(each in or out)", size = 2.7, fontface = "italic", colour = mute) +
  coord_cartesian(xlim = c(-.8, 9.4), ylim = c(-2.95, .7)) + labs(title = ttl, caption = foot) + thv
vs(g, 8, "equation", h = 5.2)

# 09: the full factorial as a tile matrix: 576 columns, one row per option (as under the spec curves)
sp <- expand.grid(rev(lapply(k7, seq_len))); sp <- sp[, rev(seq_along(k7))]; names(sp) <- paste0("n", 1:7); sp$col <- seq_len(nrow(sp))
rows <- bind_rows(lapply(1:7, function(l) data.frame(l = l, o = seq_len(k7[l]), lab = N7[[l]][-1], node = N7[[l]][1]))) %>% mutate(r = -row_number() - (l - 1) * .6)
t9 <- bind_rows(lapply(1:7, function(l) data.frame(l = l, o = sp[[l]], col = sp$col))) %>% left_join(rows, by = c("l", "o"))
g <- ggplot(t9, aes(col, r, fill = factor(l))) + geom_tile(height = .78, width = 1) + scale_fill_manual(values = nc7, guide = "none") +
  geom_text(data = rows, aes(x = -6, y = r, label = lab), inherit.aes = FALSE, hjust = 1, size = 2.8, colour = ink) +
  geom_text(data = rows %>% group_by(l, node) %>% summarise(r = mean(r), .groups = "drop"), aes(x = -150, y = r, label = node), inherit.aes = FALSE,
            hjust = 0, size = 3, fontface = "bold", colour = nc7) +
  annotate("text", x = c(1, 576), y = -26.6, label = c("1", "576"), size = 2.9, colour = mute) +
  coord_cartesian(xlim = c(-150, 580), ylim = c(-26.8, -.3)) +
  labs(title = ttl, subtitle = "Each column is one specification; filled tiles mark its choices. Read down a column to get one model.", caption = foot) + thv
vs(g, 9, "tile_matrix", h = 6.4)

# 10: network: every option connected to every option at the next node; reference path highlighted
d10 <- d1 %>% mutate(y = (j - (ave(j, lev, FUN = length) + 1) / 2) * .55)
e10 <- bind_rows(lapply(2:7, function(l) { a <- filter(d10, lev == l - 1); b <- filter(d10, lev == l)
  ee <- expand.grid(i = seq_len(nrow(a)), k = seq_len(nrow(b)))
  bind_rows(lapply(seq_len(nrow(ee)), function(q) cbind(cur(l - 1, a$y[ee$i[q]], l, b$y[ee$k[q]], 30), id = paste(l, q), on = a$on[ee$i[q]] & b$on[ee$k[q]], l = l))) }))
g <- ggplot() + geom_path(data = filter(e10, !on), aes(x, y, group = id, colour = factor(l)), linewidth = .35, alpha = .35) +
  geom_path(data = filter(e10, on), aes(x, y, group = id), colour = ink, linewidth = 1) + scale_colour_manual(values = nc7[-1], guide = "none") +
  geom_point(data = d10, aes(lev, y), size = ifelse(d10$on, 4, 3.2), colour = nc7[d10$lev]) +
  geom_point(data = filter(d10, on), aes(lev, y), size = 1.6, colour = "white") +
  geom_text(data = d10, aes(lev, y, label = opt), nudge_y = .2, size = 2.6, colour = ink) +
  annotate("text", x = 1:7, y = 2.1, label = sapply(N7, `[`, 1), fontface = "bold", size = 3.1, colour = nc7) +
  annotate("text", x = 1:7, y = 1.82, label = paste0("× ", k7), size = 2.9, colour = mute) +
  coord_cartesian(xlim = c(.6, 7.4), ylim = c(-1.75, 2.2)) +
  labs(title = ttl, subtitle = "Any route from left to right is one specification (576 routes per region). Dark route = the reference specification.", caption = foot) + thv
vs(g, 10, "network")
cat("50 done\n")
