# 28_figure4_strain_core.R — main-text Figure 4: core STRAIN scores (Total, Acute, Chronic; count
# and severity) against each ROI, partial r with 95% CI. Needs 19_strain_expanded.R outputs.
# Jamie, 2026-12-03: "split this one into core (for the main manuscript). and then whole things for
# the supplement"; picked the forest plot ("#3 of 5"), then "v1 stacked" (35 v1). "let's not worry
# about max T": the ring marks FDR q < .05 (across all 108 expanded models per region) only.
# Run from the project root.
suppressPackageStartupMessages({ library(dplyr); library(ggplot2) })
source("analysis/helpers/paths.R")
reg_col <- c(Amygdala = "#c0392b", Hippocampus = "#f47230")
cr <- read.csv(out_path("strain_expanded_results.csv")) %>% filter(family == "Core") %>% mutate(
  type = factor(label, c("Total", "Acute", "Chronic")), metric = factor(metric, c("Count", "Severity")),
  side = factor(side, c("Left", "Right", "Total")), region = factor(region, names(reg_col)),
  sig = p < .05, corr = p_fdr < .05, key = ifelse(sig, as.character(region), "ns"),
  score = factor(paste0(type, " (", tolower(metric), ")"),
                 rev(paste0(rep(c("Total", "Acute", "Chronic"), each = 2), c(" (count)", " (severity)")))))
stopifnot(nrow(cr) == 36, all(cr$n == 187))
dfr <- 187 - 5 - 1                                          # stress + age, sex, puberty, eTIV
rc <- qt(.975, dfr) / sqrt(qt(.975, dfr)^2 + dfr)
pal <- c(reg_col, ns = "grey65")
g <- ggplot(cr, aes(partial_r, score)) +
  geom_vline(xintercept = 0, colour = "grey45", linewidth = .35) +
  geom_vline(xintercept = -rc, colour = "grey45", linetype = "dotted", linewidth = .45) +
  geom_linerange(aes(xmin = pr_ci_low, xmax = pr_ci_high, colour = key), linewidth = .7) +
  geom_point(data = filter(cr, corr), shape = 21, size = 4.6, fill = NA, colour = "grey10", stroke = .8) +
  geom_point(aes(fill = key), shape = 21, size = 2.6, colour = "white", stroke = .4) +
  facet_grid(region ~ side) +
  scale_colour_manual(values = pal, guide = "none") + scale_fill_manual(values = pal, guide = "none") +
  scale_x_continuous(breaks = c(-.4, -.2, 0, .2), labels = c("-.4", "-.2", "0", ".2")) +
  labs(x = "Partial r (95% CI)", y = NULL,
       title = "Childhood stress (STRAIN core scores) and amygdala and hippocampal volume",
       subtitle = paste0("Partial r with 95% CI, adjusted for age, sex, puberty and eTIV. N = 187. Dotted = approximate p = .05.\n",
                         "Coloured = p < .05; grey = p ≥ .05; ringed = also survives FDR (across all 108 expanded-STRAIN models per region).")) +
  theme_minimal(base_size = 10) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_line(colour = "grey93"),
        plot.title = element_text(face = "bold", size = 11.5), plot.subtitle = element_text(size = 9, colour = "grey30"),
        strip.text = element_text(face = "bold", size = 9.5), strip.text.y = element_text(angle = 0),
        panel.spacing = unit(.9, "lines"))
ggsave(out_path("figure4_strain_core_forest.png"), g, width = 9, height = 6, dpi = 300, bg = "white")
cat("Wrote", out_path("figure4_strain_core_forest.png"), "\n")
