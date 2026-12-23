#!/usr/bin/env Rscript
# S20 - the integron-lineage figure.
#
# One composite carrying the argument that class 1 integron carriage is a lineage trait that
# is acquired and then retained, and that the vehicle it sits on differs between lineages:
#
#   A  carriage by sequence type, with the two ICCs for scale
#   B  vehicle of the integrase-bearing elements, by sequence type
#   C  the three within-lineage trees, tips coloured by carriage, with the gain count
#   D  observed changes against the permutation null, per lineage
#
# Inputs are the tables written by S18 and PH02; nothing is recomputed here, so the figure
# cannot disagree with the text.

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(purrr); library(stringr)
  library(ggplot2); library(patchwork); library(forcats); library(ape); library(ggtree)
})

ROOT <- Sys.getenv("PA_PROJECT", ".")
OUT  <- file.path(ROOT, "stats", "outputs")
DATA <- file.path(OUT, "data")
TAB  <- Sys.getenv("PA_TAB_DIR", file.path(OUT, "tables"))
source(file.path(ROOT, "stats", "R", "theme_pub.R"))
theme_set(theme_pub(base_size = 7))
OI <- unname(OKABE_ITO)

# Colours are Paul Tol's qualitative schemes, which are built for colour-vision deficiency
# and are the set the khroma R package provides. They replace the Okabe-Ito choices used in
# the first draft of this figure: the separation is wider and the hues carry more contrast on
# the page. Every pair below was measured with stats/check_figure_quality.py, which simulates
# deuteranopia, protanopia and tritanopia and reports the CIE76 distance that survives; 20 is
# the distance at which two colours stop reading as the same ink.
#
# One role, one colour, across both new figures:
#   navy   primary result, and the chromosome in a vehicle contrast
#   teal   class 1 integron
#   gold   plasmid, and the secondary part of a decomposition
#   grey   a null distribution or an imprecise early window
COL_POS <- "#44AA99"   # teal, integron present
COL_NEG <- "grey85"
COL_CHR <- "#004488"   # navy, chromosome
COL_PLA <- "#DDAA33"   # gold, plasmid, 115.8 from navy under every simulation
COL_OBS <- "#004488"   # navy, the observed value against a grey null, 55.7 apart
COL_NULL <- "#999999"

by_st <- read_csv(file.path(TAB, "table23_integron_by_st.csv"), show_col_types = FALSE)
loc   <- read_csv(file.path(TAB, "table24_integron_location_by_st.csv"), show_col_types = FALSE)
mods  <- read_csv(file.path(TAB, "table26_integron_models.csv"), show_col_types = FALSE)
anc   <- read_csv(file.path(TAB, "table33_integron_ancestral_states.csv"), show_col_types = FALSE)

message("=== S20: integron-lineage composite")

# ---------------------------------------------------------------------------
# A. Carriage by sequence type
# ---------------------------------------------------------------------------
TOP_N <- 16L
# The number of genomes is carried in the axis label rather than printed on the panel. Drawn
# inside the bar it sat on the fill for short bars and collided with the confidence interval
# for long ones; in the label it cannot overlap anything at any figure size.
a_dat <- by_st %>%
  slice_max(n, n = TOP_N) %>%
  mutate(label = sprintf("%s (n=%d)", mlst_st_std, n),
         st = fct_reorder(label, pct_intI1),
         lo = as.numeric(str_extract(intI1_ci, "(?<=\\()[0-9.]+")),
         hi = as.numeric(str_extract(intI1_ci, "(?<=-)[0-9.]+(?=\\))")))
icc_int <- mods$icc_sequence_type[mods$outcome == "integron_intI1"]

pA <- ggplot(a_dat, aes(pct_intI1, st)) +
  geom_col(fill = COL_POS, width = 0.72) +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = 0.28, linewidth = 0.3, colour = "grey25",
                orientation = "y") +
  scale_x_continuous("Genomes carrying a class 1 integron (%)",
                     limits = c(0, 104), expand = expansion(mult = c(0, 0.02))) +
  labs(y = NULL, subtitle = sprintf(
    "Carriage by lineage (ICC %.2f at sequence-type level)", icc_int))

# ---------------------------------------------------------------------------
# B. Vehicle of the integrase-bearing elements
# ---------------------------------------------------------------------------
b_dat <- loc %>%
  filter(n_elements >= 20, mlst_st != "Unknown") %>%
  slice_max(n_elements, n = 12) %>%
  mutate(st = fct_reorder(mlst_st, pct_elements_chromosome)) %>%
  select(st, n_elements, Chromosome = elements_chromosome, Plasmid = elements_plasmid) %>%
  pivot_longer(c(Chromosome, Plasmid), names_to = "vehicle", values_to = "n") %>%
  # chromosome first so the stack reads in the same direction as the sort
  mutate(vehicle = factor(vehicle, levels = c("Plasmid", "Chromosome")))

pB <- ggplot(b_dat, aes(n, st, fill = vehicle)) +
  geom_col(position = "fill", width = 0.72) +
  geom_vline(xintercept = 0.5, linewidth = 0.3, linetype = "22", colour = "grey30") +
  scale_x_continuous("Integrase-bearing elements (proportion)",
                     labels = scales::percent_format(accuracy = 1),
                     breaks = c(0, 0.25, 0.5, 0.75, 1), expand = expansion(mult = c(0, 0))) +
  scale_fill_manual(NULL, values = c(Chromosome = COL_CHR, Plasmid = COL_PLA),
                    breaks = c("Chromosome", "Plasmid")) +
  labs(y = NULL, subtitle = "Vehicle differs between lineages") +
  theme(legend.position = "bottom", legend.margin = margin(t = -3))

# ---------------------------------------------------------------------------
# C. Within-lineage trees
# ---------------------------------------------------------------------------
# Branches are coloured by the reconstructed probability that the ancestor at the lower end
# of the branch carried a class 1 integron, so a clade that acquired the element once and
# kept it reads as one continuous coloured block rather than as scattered tips.
tree_panel <- function(st, indent = 2) {
  o  <- readRDS(file.path(DATA, paste0("integron_tree_", st, ".rds")))
  tr <- o$tree
  a  <- anc[anc$lineage == st, ]
  nd <- tibble(node = seq_along(o$prob_intI1), prob = as.numeric(o$prob_intI1))
  ggtree(tr, layout = "rectangular", linewidth = 0.22) %<+% nd +
    aes(colour = prob) +
    geom_tippoint(size = 0.45, stroke = 0) +
    scale_colour_gradient("Reconstructed probability of class 1 integron carriage",
                          low = COL_NEG, high = COL_POS, limits = c(0, 1),
                          breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1")) +
    labs(subtitle = sprintf("%s, %d genomes\n%d gains, %d losses",
                            st, a$n_tips, a$gains, a$losses)) +
    theme_tree() +
    theme(plot.subtitle = element_text(size = 6.5, colour = "grey20", hjust = 0),
          plot.margin = margin(2, 2, 2, indent))
}
# the first tree is indented so the composite's panel letter does not sit on its subtitle
trees <- imap(anc$lineage, function(st, i) tree_panel(st, indent = if (i == 1) 16 else 2))
# the three trees are one argument, so they are wrapped into a single element and carry one
# panel letter between them rather than three
pC <- wrap_plots(trees, nrow = 1) +
  plot_layout(guides = "collect") &
  guides(colour = guide_colourbar(title.position = "top", barwidth = unit(28, "mm"),
                                  barheight = unit(1.8, "mm"))) &
  theme(legend.position = "bottom", legend.margin = margin(t = -2),
        legend.title = element_text(size = 6.5), legend.text = element_text(size = 6.5))

# ---------------------------------------------------------------------------
# D. Observed changes against the permutation null
# ---------------------------------------------------------------------------
d_dat <- anc %>%
  mutate(lineage = factor(lineage, levels = rev(anc$lineage)))
pD <- ggplot(d_dat, aes(y = lineage)) +
  geom_segment(aes(x = fitch_perm_min, xend = fitch_perm_median, yend = lineage),
               linewidth = 1.6, colour = "grey80", lineend = "round") +
  geom_point(aes(x = fitch_perm_median), size = 1.5, shape = 21,
             fill = COL_NULL, colour = "grey30", stroke = 0.25) +
  geom_point(aes(x = fitch_changes), size = 2.1, colour = COL_OBS) +
  geom_text(aes(x = fitch_changes, label = fitch_changes), vjust = -1.1, size = 2.1,
            colour = COL_OBS) +
  scale_x_continuous("State changes on the tree", limits = c(0, NA),
                     expand = expansion(mult = c(0.02, 0.12))) +
  labs(y = NULL,
       subtitle = "Observed (navy) against 1,000 permutations (grey, minimum to median)")

# ---------------------------------------------------------------------------
# Assemble
# ---------------------------------------------------------------------------
fig <- (pA | pB) / wrap_elements(full = pC) / pD +
  plot_layout(heights = c(1, 0.95, 0.5)) +
  plot_annotation(tag_levels = c("A"))

save_fig(fig, "fig10_integron_lineage", width = FIG_W["double"], height = 185)
message("  done")
