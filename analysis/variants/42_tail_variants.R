# 42: variations on the tail-alternatives supplementary figure (39, section 09).
# Jamie, 2026-12-03: "Give me some variations of #3... it doesn't look very good IMO".
# Same data: 8 ways of scaling stress x 288 specifications per region (ROI x head size x covariates x
# diagnostic group), all N = 187, from tail_alternatives_results.csv. Run from the project root.
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(ggplot2); library(patchwork) })
o <- "output"; rd <- function(f) read.csv(file.path(o, f))
out <- "figures_review/3_variants"; F <- "I_tail"
vs <- function(g, k, nm, w = 9, h = 5.2) ggsave(file.path(out, sprintf("%s_v%d_%s.png", F, k, nm)), g, width = w, height = h, dpi = 200, bg = "white")
reg_col <- c(Amygdala = "#c0392b", Hippocampus = "#f47230")
tint <- function(c, k = 4) unname(vapply(c, function(x) grDevices::colorRampPalette(c("white", x))(10)[k], ""))
f2 <- function(x) sub("^(-?)0\\.", "\\1.", sprintf("%.2f", x))
alts <- c("raw", "winsor95", "winsor90", "log", "rankit", "tertile", "quintile", "top20")
lab <- c(raw = "Raw (reference)", winsor95 = "Winsorized at 95th pct", winsor90 = "Winsorized at 90th pct",
         log = "log(x + 1)", rankit = "Rank-based normal", tertile = "Tertiles (linear trend)",
         quintile = "Quintiles (linear trend)", top20 = "Top 20% vs rest")
grp <- c(raw = "Reference", winsor95 = "Cap the tail", winsor90 = "Cap the tail", log = "Compress the tail",
         rankit = "Compress the tail", tertile = "Group stress", quintile = "Group stress", top20 = "Group stress")
ta <- rd("tail_alternatives_results.csv") %>%
  mutate(sv = factor(stress_version, rev(alts), lab[rev(alts)]), ref = stress_version == "raw",
         grp = factor(grp[stress_version], c("Reference", "Cap the tail", "Compress the tail", "Group stress")),
         side = factor(side, c("Left", "Right", "Total")))
stopifnot(all(count(ta, region, stress_version)$n == 288))
sm <- ta %>% group_by(region, sv, grp, ref) %>% summarise(m = median(partial_r), q1 = quantile(partial_r, .25),
  q3 = quantile(partial_r, .75), lo = quantile(partial_r, .05), hi = quantile(partial_r, .95), pct = 100 * mean(p < .05), .groups = "drop")
dfr <- 187 - 9; rc <- qt(.975, dfr) / sqrt(qt(.975, dfr)^2 + dfr)
ttl <- "Handling the high-stress tail without dropping participants"
sub0 <- "Eight ways of scaling STRAIN stress, each run over 288 specifications per region (ROI × head size × covariates × diagnostic group). N = 187."
th <- theme_minimal(base_size = 10) + theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(),
  plot.title = element_text(face = "bold", size = 11.5), plot.subtitle = element_text(size = 9, colour = "grey30"),
  strip.text = element_text(face = "bold", size = 10), strip.text.y = element_text(angle = 0), legend.position = "top")
refs <- list(geom_vline(xintercept = 0, colour = "grey45", linewidth = .35),
             geom_vline(xintercept = -rc, colour = "grey55", linetype = "dotted", linewidth = .45))
xs <- scale_x_continuous(breaks = c(-.2, -.1, 0), labels = c("-.2", "-.1", "0"))

# v1: point-and-interval (median, middle 50%, middle 90%) grouped by kind of fix, % p < .05 as a column
g <- ggplot(sm, aes(m, sv)) + refs +
  geom_linerange(aes(xmin = lo, xmax = hi, colour = region), linewidth = .5, alpha = .45) +
  geom_linerange(aes(xmin = q1, xmax = q3, colour = region), linewidth = 2.4, alpha = .6) +
  geom_point(aes(fill = region, size = ref), shape = 21, colour = "white", stroke = .6) +
  geom_text(aes(x = .055, label = sprintf("%.0f%%", pct), fontface = ifelse(ref, "bold", "plain")), size = 3, colour = "grey20", hjust = 1) +
  facet_grid(grp ~ region, scales = "free_y", space = "free_y") +
  scale_colour_manual(values = reg_col, guide = "none") + scale_fill_manual(values = reg_col, guide = "none") +
  scale_size_manual(values = c(`TRUE` = 3.4, `FALSE` = 2.6), guide = "none") +
  scale_x_continuous(breaks = c(-.2, -.1, 0), labels = c("-.2", "-.1", "0"), limits = c(NA, .06)) +
  labs(x = "Partial r across 288 specifications", y = NULL, title = ttl,
       subtitle = paste0(sub0, "\nPoint = median; thick bar = middle 50%; thin bar = middle 90%. Dotted = approximate p = .05. Right: % with p < .05.")) +
  th + theme(strip.text.y = element_text(angle = 0, hjust = 0, size = 8.5, colour = "grey30"))
vs(g, 1, "point_interval_grouped", h = 5.6)

# v2: % of specifications with p < .05, horizontal bars, raw marked
g <- ggplot(sm, aes(pct, sv)) +
  geom_col(aes(fill = ifelse(ref, region, paste0(region, "_t"))), width = .7) +
  geom_vline(data = filter(sm, ref), aes(xintercept = pct), colour = "grey25", linetype = "dashed", linewidth = .4) +
  geom_text(aes(label = sprintf("%.0f%%  (median r %s)", pct, f2(m))), hjust = -.08, size = 2.9, colour = "grey20") +
  facet_wrap(~ region) +
  scale_fill_manual(values = c(reg_col, Amygdala_t = tint("#c0392b", 5), Hippocampus_t = tint("#f47230", 5)), guide = "none") +
  scale_x_continuous(limits = c(0, 125), breaks = seq(0, 100, 25), labels = function(x) paste0(x, "%")) +
  labs(x = "Specifications with p < .05 (of 288)", y = NULL, title = ttl,
       subtitle = paste0(sub0, "\nDark bar and dashed line = raw stress (reference).")) + th + theme(panel.grid.major.x = element_line(colour = "grey92"))
vs(g, 2, "pct_sig_bars", w = 10)

# v3: heatmap: method x ROI, cell = median partial r (region shade), with % p < .05
sm3 <- ta %>% group_by(region, side, sv, ref) %>% summarise(m = median(partial_r), pct = 100 * mean(p < .05), .groups = "drop") %>%
  mutate(fill = mapply(function(r, rg) grDevices::colorRampPalette(c("#f2f2f2", reg_col[[rg]]))(31)[pmin(31, pmax(1, round(-r / .25 * 30) + 1))], m, as.character(region)),
         ink = ifelse(m < -.17 & region == "Amygdala", "white", "grey10"))
g <- ggplot(sm3, aes(side, sv)) + geom_tile(aes(fill = fill), colour = "white", linewidth = .8) +
  geom_tile(data = filter(sm3, ref), fill = NA, colour = "grey15", linewidth = .6, width = .96, height = .9) +
  geom_text(aes(label = paste0(f2(m), "\n", sprintf("%.0f%%", pct)), colour = ink), size = 2.7, lineheight = .9) +
  facet_wrap(~ region) + scale_fill_identity() + scale_colour_identity() + scale_x_discrete(position = "top") +
  labs(x = NULL, y = NULL, title = ttl,
       subtitle = paste0("Eight ways of scaling stress × ROI; 96 specifications per cell. N = 187.\n",
                         "Cell: median partial r (darker = more negative) and % of specifications with p < .05. Outlined = raw stress (reference).")) +
  th + theme(panel.grid = element_blank(), axis.text.x.top = element_text(face = "bold"))
vs(g, 3, "heatmap_by_roi", w = 8.5, h = 5.4)

# v4: change from raw stress, specification by specification
pr <- ta %>% filter(ref) %>% select(roi, head, cat12, race, parent_educ, puberty, clinical, r_raw = partial_r, p_raw = p)
dd <- ta %>% filter(!ref) %>% inner_join(pr, by = c("roi", "head", "cat12", "race", "parent_educ", "puberty", "clinical")) %>%
  mutate(delta = partial_r - r_raw)
stopifnot(nrow(dd) == 7 * 576)
g <- ggplot(dd, aes(delta, sv)) +
  geom_vline(xintercept = 0, colour = "grey45", linewidth = .35) +
  geom_jitter(aes(colour = region), height = .22, size = .45, alpha = .35) +
  stat_summary(fun = median, geom = "point", shape = 23, size = 2.8, fill = "white", colour = "grey10", stroke = .6) +
  facet_wrap(~ region) + scale_colour_manual(values = reg_col, guide = "none") +
  scale_x_continuous(labels = f2) +
  labs(x = "Change in partial r from raw stress (same specification)", y = NULL, title = ttl,
       subtitle = paste0(sub0, "\nEach dot: one specification's partial r minus its raw-stress value; diamond = median. Left of zero = stronger than raw.")) + th
vs(g, 4, "change_from_raw")

# v5: dot strip of every specification with the median, compact (no boxes)
g <- ggplot(ta, aes(partial_r, sv)) + refs +
  geom_jitter(aes(colour = region, alpha = ref), height = .25, size = .5) +
  geom_point(data = sm, aes(m, sv), shape = 124, size = 7, colour = "grey10") +
  geom_text(data = sm, aes(x = .045, label = sprintf("%.0f%%", pct)), size = 3, colour = "grey20", hjust = 1) +
  facet_wrap(~ region) + scale_colour_manual(values = reg_col, guide = "none") +
  scale_alpha_manual(values = c(`TRUE` = .7, `FALSE` = .3), guide = "none") +
  scale_x_continuous(breaks = c(-.2, -.1, 0), labels = c("-.2", "-.1", "0"), limits = c(NA, .05)) +
  labs(x = "Partial r across 288 specifications", y = NULL, title = ttl,
       subtitle = paste0(sub0, "\nDots = specifications; black tick = median; raw stress darker. Dotted = approximate p = .05. Right: % with p < .05.")) + th
vs(g, 5, "dot_strip")

# v6: ranked specification curves, one line per method, raw highlighted
d6 <- ta %>% group_by(region, sv) %>% arrange(partial_r, .by_group = TRUE) %>% mutate(rank = row_number()) %>% ungroup()
end6 <- d6 %>% group_by(region, sv, ref) %>% filter(rank == max(rank)) %>% ungroup()
g <- ggplot(d6, aes(rank, partial_r, group = sv)) +
  geom_hline(yintercept = 0, colour = "grey45", linewidth = .35) + geom_hline(yintercept = -rc, colour = "grey55", linetype = "dotted") +
  geom_line(data = filter(d6, !ref), colour = "grey70", linewidth = .5) +
  geom_line(data = filter(d6, ref), aes(colour = region), linewidth = 1.1) +
  ggrepel::geom_text_repel(data = end6, aes(label = sv, colour = ifelse(ref, as.character(region), "grey50")), hjust = 0,
    nudge_x = 18, direction = "y", size = 2.5, segment.size = .2, segment.colour = "grey70", min.segment.length = 0, box.padding = .12) +
  facet_wrap(~ region) + scale_colour_manual(values = c(reg_col, grey50 = "grey45"), guide = "none") +
  scale_x_continuous(breaks = c(1, 144, 288), expand = expansion(mult = c(.02, .45))) +
  scale_y_continuous(labels = f2) +
  labs(x = "Rank (of 288), each method ranked on its own", y = "Partial r", title = ttl,
       subtitle = paste0(sub0, "\nColoured = raw stress (reference); grey = the seven alternatives. Dotted = approximate p = .05.")) + th +
  theme(panel.grid.major.y = element_line(colour = "grey92"))
vs(g, 6, "ranked_curves", w = 10)
cat("42 done\n")
