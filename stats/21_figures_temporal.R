#!/usr/bin/env Rscript
# S21 - the temporal figure.
#
# One composite carrying the temporal argument, including the part of it that is about the
# data rather than about resistance:
#
#   A  genomes per year, with the sparse and the well-sampled windows marked
#   B  observed yearly carriage with Wilson intervals, and the fitted spline
#   C  odds ratio per year in each window, by outcome
#   D  change between 2018-2020 and 2023-2025 split into lineage mix and within lineage
#
# Inputs are the tables written by S19; nothing is recomputed here.

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(stringr); library(purrr)
  library(ggplot2); library(patchwork); library(forcats)
})

ROOT <- Sys.getenv("PA_PROJECT", ".")
OUT  <- file.path(ROOT, "stats", "outputs")
DATA <- file.path(OUT, "data")
TAB  <- Sys.getenv("PA_TAB_DIR", file.path(OUT, "tables"))
source(file.path(ROOT, "stats", "R", "theme_pub.R"))
theme_set(theme_pub(base_size = 7))

SPARSE <- c(2005, 2017.5); DENSE <- c(2017.5, 2025)
SHADE  <- "grey93"

# Four outcomes carry the argument: one summary, the steepest mechanism, the lineage
# vehicle, and the chromosomal comparator that does not rise.
SHOW <- c("Any acquired determinant", "Acquired carbapenemase (any)",
          "Class 1 integron (IntI1)", "Fluoroquinolone QRDR mutation (chromosomal)")
SHORT <- c("Any acquired determinant"                    = "Any acquired",
           "Acquired carbapenemase (any)"                = "Acquired carbapenemase",
           "Acquired metallo-beta-lactamase"             = "Metallo-beta-lactamase",
           "Acquired aminoglycoside-modifying enzyme"    = "AME",
           "Acquired sulfonamide resistance"             = "Sulfonamide",
           ">=3 acquired antimicrobial classes"          = "Three or more classes",
           "Class 1 integron (IntI1)"                    = "Class 1 integron",
           "Fluoroquinolone QRDR mutation (chromosomal)" = "QRDR mutation (chromosomal)")
# Colours are Paul Tol's qualitative schemes, built for colour-vision deficiency and shared
# with the integron figure so that a role keeps one colour across both: navy for the summary
# measure, orange for the steepest mechanism, teal for the class 1 integron, and black for
# the chromosomal comparator, which also takes the finest dash so it reads as the reference
# rather than as a fourth finding. The set holds a minimum CIE76 distance of 42.2 across
# normal vision and all three dichromacies, measured with stats/check_figure_quality.py,
# against a threshold of 20.
#
# Grey cannot be the fourth colour here: beside teal it falls to 8.8 under deuteranopia.
# Line type and point shape repeat the grouping, so the panel also reads in greyscale.
COLS <- c("Any acquired" = "#004488", "Acquired carbapenemase" = "#EE7733",
          "Class 1 integron" = "#44AA99", "QRDR mutation (chromosomal)" = "#000000")
LINETYPES <- c("Any acquired" = "solid", "Acquired carbapenemase" = "22",
               "Class 1 integron" = "4212", "QRDR mutation (chromosomal)" = "11")
SHAPES <- c("Any acquired" = 21, "Acquired carbapenemase" = 24,
            "Class 1 integron" = 22, "QRDR mutation (chromosomal)" = 25)
COL_EARLY <- "#999999"   # the sparse window, 52.0 from navy
COL_MIX <- "#DDAA33"     # gold, the lineage-mix part of the decomposition

by_year <- read_csv(file.path(TAB, "table28_temporal_by_year.csv"), show_col_types = FALSE)
pred    <- read_csv(file.path(DATA, "temporal_spline_predictions.csv"), show_col_types = FALSE)
win     <- read_csv(file.path(TAB, "table30_temporal_windows.csv"), show_col_types = FALSE)
dec     <- read_csv(file.path(TAB, "table32_temporal_decomposition.csv"), show_col_types = FALSE)

message("=== S21: temporal composite")

shade <- function() list(
  annotate("rect", xmin = SPARSE[1], xmax = SPARSE[2], ymin = -Inf, ymax = Inf,
           fill = SHADE, colour = NA),
  annotate("rect", xmin = DENSE[1], xmax = DENSE[2], ymin = -Inf, ymax = Inf,
           fill = "white", colour = NA))

# ---------------------------------------------------------------------------
# A. Genomes per year
# ---------------------------------------------------------------------------
a_dat <- by_year %>% filter(outcome == SHOW[1], year != "before 2005") %>%
  mutate(year = as.integer(year)) %>% filter(year <= 2025)
# The two labels sat at 92% of the tallest bar, which put them on top of the 2019 and 2023
# bars. They are now placed in headroom added above every bar, so the annotation cannot
# collide with the data at any figure size or for any future year's counts.
TOP <- max(a_dat$n)
pA <- ggplot(a_dat, aes(year, n)) +
  shade() +
  geom_col(fill = "#004488", width = 0.74) +
  annotate("text", x = 2011, y = TOP * 1.17, label = "Sparse\n14 to 183 per year",
           size = 2.1, colour = "grey35", lineheight = 0.95, vjust = 0.5) +
  annotate("text", x = 2021.5, y = TOP * 1.17, label = "Well sampled\n324 to 833 per year",
           size = 2.1, colour = "grey25", lineheight = 0.95, vjust = 0.5) +
  scale_x_continuous(NULL, breaks = seq(2005, 2025, 5), limits = c(2004.3, 2025.7),
                     expand = expansion(mult = 0)) +
  scale_y_continuous("Genomes", limits = c(0, TOP * 1.34),
                     breaks = scales::pretty_breaks(4),
                     expand = expansion(mult = c(0, 0))) +
  labs(subtitle = "Collection year of the analysis set")

# ---------------------------------------------------------------------------
# B. Observed carriage and the fitted spline
# ---------------------------------------------------------------------------
b_obs <- by_year %>% filter(outcome %in% SHOW, year != "before 2005") %>%
  mutate(year = as.integer(year)) %>% filter(year <= 2025, n >= 30) %>%
  mutate(label = factor(SHORT[outcome], levels = names(COLS)))
b_fit <- pred %>% filter(outcome %in% SHOW) %>%
  mutate(label = factor(SHORT[outcome], levels = names(COLS)))

pB <- ggplot(b_obs, aes(year, percent, colour = label, fill = label)) +
  shade() +
  geom_ribbon(data = b_fit, aes(y = predicted, ymin = lo, ymax = hi), alpha = 0.16,
              colour = NA) +
  geom_line(data = b_fit, aes(y = predicted, linetype = label), linewidth = 0.55) +
  geom_point(aes(size = n, shape = label), fill = "white", stroke = 0.45) +
  scale_size_area(max_size = 1.9, guide = "none") +
  scale_colour_manual(NULL, values = COLS) +
  scale_fill_manual(NULL, values = COLS) +
  scale_linetype_manual(NULL, values = LINETYPES) +
  scale_shape_manual(NULL, values = SHAPES) +
  scale_x_continuous(NULL, breaks = seq(2005, 2025, 5), limits = c(2004.3, 2025.7),
                     expand = expansion(mult = 0)) +
  scale_y_continuous("Genomes carrying (%)", limits = c(0, NA),
                     expand = expansion(mult = c(0, 0.05))) +
  labs(subtitle = "Observed carriage and fitted spline") +
  guides(colour = guide_legend(nrow = 2, byrow = TRUE),
         fill = guide_legend(nrow = 2, byrow = TRUE)) +
  theme(legend.position = "bottom", legend.margin = margin(t = -3))

# ---------------------------------------------------------------------------
# C. Odds ratio per year, by window
# ---------------------------------------------------------------------------
c_dat <- win %>%
  mutate(label = fct_rev(factor(SHORT[outcome], levels = SHORT)),
         window = factor(window, levels = c("2010-2017", "2018-2025")))
pC <- ggplot(c_dat, aes(or_per_year, label, colour = window)) +
  geom_vline(xintercept = 1, linewidth = 0.35, colour = "grey45") +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, linewidth = 0.45,
                orientation = "y", position = position_dodge(width = 0.58)) +
  geom_point(size = 1.5, position = position_dodge(width = 0.58)) +
  scale_x_continuous("Odds ratio per calendar year", trans = "log10",
                     breaks = c(0.9, 1, 1.1, 1.3, 1.5)) +
  scale_colour_manual(NULL, values = c("2010-2017" = COL_EARLY, "2018-2025" = "#004488")) +
  labs(y = NULL, subtitle = "Adjusted trend within each window") +
  theme(legend.position = "bottom", legend.margin = margin(t = -3))

# ---------------------------------------------------------------------------
# D. Where the change came from
# ---------------------------------------------------------------------------
d_dat <- dec %>%
  mutate(label = fct_rev(factor(SHORT[outcome], levels = SHORT))) %>%
  select(label, `Lineage mix` = composition, `Within lineage` = within_lineage,
         crude_change, crude_lo, crude_hi) %>%
  pivot_longer(c(`Lineage mix`, `Within lineage`), names_to = "part", values_to = "pts") %>%
  mutate(part = factor(part, levels = c("Lineage mix", "Within lineage")))

pD <- ggplot(d_dat, aes(pts, label, fill = part)) +
  geom_vline(xintercept = 0, linewidth = 0.35, colour = "grey45") +
  geom_col(width = 0.68) +
  geom_point(aes(x = crude_change, y = label), shape = 18, size = 1.7, colour = "grey15",
             inherit.aes = FALSE, data = distinct(d_dat, label, crude_change)) +
  scale_x_continuous("Change, 2018-2020 to 2023-2025 (percentage points)") +
  scale_fill_manual(NULL, values = c("Lineage mix" = COL_MIX, "Within lineage" = "#004488")) +
  labs(y = NULL, subtitle = "Diamond is the total change") +
  theme(legend.position = "bottom", legend.margin = margin(t = -3))

fig <- (pA / pB + plot_layout(heights = c(0.45, 1))) | (pC / pD)
fig <- fig + plot_annotation(tag_levels = "A")

save_fig(fig, "fig11_temporal_windows", width = FIG_W["double"], height = 125)
message("  done")
