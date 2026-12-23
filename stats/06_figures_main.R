#!/usr/bin/env Rscript
# S06 - main figures.
#
# A small, deliberate set. Each figure answers a stated question; nothing is decorative.
# Every figure is exported by save_fig() in three formats (PDF vector, JPG 300 dpi,
# TIFF 600 dpi LZW) at journal column widths.

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(stringr); library(purrr)
  library(ggplot2); library(forcats); library(patchwork); library(scales)
})

ROOT <- Sys.getenv("PA_PROJECT", ".")
OUT  <- file.path(ROOT, "stats", "outputs")
TAB  <- file.path(OUT, "tables")
source(file.path(ROOT, "stats", "R", "helpers.R"))
source(file.path(ROOT, "stats", "R", "theme_pub.R"))
theme_set(theme_pub())

d <- readRDS(file.path(OUT, "data", "analysis_dataset.rds"))
N <- nrow(d)
message(sprintf("=== S06: main figures (n=%d)", N))

rd <- function(f) if (file.exists(file.path(TAB, f))) read_csv(file.path(TAB, f),
                                                               show_col_types = FALSE,
                                                               progress = FALSE) else NULL

# ---------------------------------------------------------------------------
# Figure 1 - what this collection is.
# Question: how is sampling distributed in space, time and specimen source? Every later
# figure has to be read against this, so it comes first.
# ---------------------------------------------------------------------------
p1a <- d %>%
  filter(!is.na(collection_year_int), collection_year_int >= 2005) %>%
  count(collection_year_int, continent_derived) %>%
  ggplot(aes(collection_year_int, n, fill = continent_derived)) +
  geom_col(width = 0.85) +
  scale_fill_manual(values = CONTINENT_COLS, name = NULL) +
  scale_x_continuous(breaks = seq(2006, 2026, 4)) +
  labs(tag = "a", x = "Collection year", y = "Genomes analysed") +
  theme(legend.position = "right")

# Display labels only; the data keep their category names. A slash between words is
# ambiguous, so the grouped specimen sources read "or", matching the manuscript tables
# (manuscript/table_style.py SLASH_LABELS).
SOURCE_LABELS <- c(
  "Urine / urinary tract"      = "Urine or urinary tract",
  "Blood / sterile site"       = "Blood or sterile site",
  "Wound / skin / soft tissue" = "Wound, skin or soft tissue",
  "Ear / eye"                  = "Ear or eye",
  "Gastrointestinal / rectal"  = "Gastrointestinal or rectal",
  "Device / catheter"          = "Device or catheter",
  "Environmental / water"      = "Environmental or water",
  "Other / unspecified"        = "Other or unspecified")

p1b <- d %>%
  count(source_group) %>%
  mutate(source_group = dplyr::recode(source_group, !!!SOURCE_LABELS),
         source_group = fct_reorder(source_group, n)) %>%
  ggplot(aes(n, source_group)) +
  geom_col(fill = "#0072B2", width = 0.75) +
  geom_text(aes(label = n), hjust = -0.15, size = 2.1, colour = "grey30") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.18))) +
  labs(tag = "b", x = "Genomes analysed", y = NULL)

p1c <- d %>%
  filter(mlst_st_std != "Unknown") %>%
  count(mlst_st_std, sort = TRUE) %>% slice_head(n = 12) %>%
  mutate(mlst_st_std = fct_reorder(mlst_st_std, n)) %>%
  ggplot(aes(n, mlst_st_std)) +
  geom_col(fill = "#009E73", width = 0.75) +
  geom_text(aes(label = n), hjust = -0.15, size = 2.1, colour = "grey30") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.18))) +
  labs(tag = "c", x = "Genomes analysed", y = NULL)

fig1 <- p1a / (p1b | p1c) +
  plot_annotation(
    title = "Composition of the analysed Pseudomonas aeruginosa genome collection",
    subtitle = sprintf("%s dereplicated, QC-passing genomes (one per 99.95%% ANI cluster)",
                       comma(N)),
    caption = "Sampling is uneven by design: these are submitted genomes, not a population survey.")
save_fig(fig1, "fig01_collection_composition", width = FIG_W["double"], height = 150)

# ---------------------------------------------------------------------------
# Figure 2 - acquired resistance mechanisms with uncertainty.
# Question: how common is each acquired mechanism, and how precisely do we know that?
# Intrinsic mechanisms are shown separately because including them in the same ranking
# would imply the species is uniformly multi-resistant.
# ---------------------------------------------------------------------------
mech <- rd("table04_mechanism_prevalence.csv")
if (!is.null(mech)) {
  ORIGIN_LEVELS <- c("Acquired", "Chromosomal mutation", "Intrinsic (core genome)")
  fig2 <- mech %>%
    # A mechanism with no positives contributes an empty row; it stays in Table 4, where
    # the zero is informative, but it is not given a line on the figure.
    filter(n_positive > 0) %>%
    mutate(mechanism = fct_reorder(mechanism, n_positive),
           # wrapped so the rotated strip label is not clipped
           origin = factor(origin, levels = ORIGIN_LEVELS),
           origin = fct_relabel(origin, ~ str_wrap(.x, 12))) %>%
    ggplot(aes(percent, mechanism, colour = origin)) +
    geom_errorbarh(aes(xmin = ci_lower, xmax = ci_upper), height = 0.28, linewidth = 0.4) +
    geom_point(size = 1.5) +
    geom_text(aes(label = sprintf("%d/%d", n_positive, n_total)),
              hjust = -0.2, size = 1.9, colour = "grey35") +
    facet_grid(origin ~ ., scales = "free_y", space = "free_y") +
    scale_colour_manual(values = setNames(c("#B2182B", "#E69F00", "#4393C3"),
                                          str_wrap(ORIGIN_LEVELS, 12)),
                        guide = "none") +
    scale_x_continuous(limits = c(0, 125), breaks = seq(0, 100, 25),
                       labels = function(x) paste0(x, "%")) +
    labs(title = "Resistance mechanism prevalence by determinant origin",
         subtitle = str_wrap(paste("Point = prevalence; bar = 95% Wilson confidence interval;",
                                   "label = positive/analysed genomes.",
                                   "The three origins are ranked separately and are not",
                                   "comparable to one another."), 96),
         x = "Genomes carrying the mechanism", y = NULL,
         caption = CAPTION_GENOTYPE) +
    # Anchor the title block to the figure, not to the panel: the long mechanism names
    # push the panel right, and a panel-anchored title runs off the edge.
    theme(plot.title.position = "plot", plot.caption.position = "plot")
  save_fig(fig2, "fig02_mechanism_prevalence", width = FIG_W["double"], height = 185)
}

# ---------------------------------------------------------------------------
# Figure 3 - carbapenemase carriage by sequence type.
# Question: is acquired carbapenemase carriage a property of lineage rather than place?
# ---------------------------------------------------------------------------
HIGH_RISK <- c("ST235","ST111","ST175","ST244","ST277","ST357","ST654","ST298","ST308","ST395")

st_tab <- d %>%
  filter(mlst_st_std != "Unknown") %>%
  group_by(mlst_st_std) %>%
  summarise(n = n(), pos = sum(acq_carbapenemase_any, na.rm = TRUE), .groups = "drop") %>%
  filter(n >= N_COMPARE) %>%
  rowwise() %>% mutate(ci = list(wilson_ci(pos, n))) %>%
  mutate(pct = 100 * ci[["est"]], lo = 100 * ci[["lo"]], hi = 100 * ci[["hi"]]) %>%
  ungroup() %>%
  mutate(clone = if_else(mlst_st_std %in% HIGH_RISK,
                         "Recognised high-risk clone", "Other lineage"),
         mlst_st_std = fct_reorder(mlst_st_std, pct))

fig3 <- ggplot(st_tab, aes(pct, mlst_st_std, colour = clone)) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.3, linewidth = 0.4) +
  geom_point(size = 1.6) +
  geom_text(aes(label = sprintf("%d/%d", pos, n)), hjust = -0.3, size = 1.9, colour = "grey35") +
  scale_colour_manual(values = c("Recognised high-risk clone" = "#B2182B",
                                 "Other lineage" = "#4393C3"), name = NULL) +
  scale_x_continuous(limits = c(0, 118), breaks = seq(0, 100, 25),
                     labels = function(x) paste0(x, "%")) +
  labs(title = "Acquired carbapenemase carriage by sequence type",
       subtitle = sprintf("Sequence types with at least %d analysed genomes; 95%% Wilson intervals",
                          N_COMPARE),
       x = "Genomes carrying an acquired carbapenemase", y = NULL,
       caption = CAPTION_GENOTYPE) +
  theme(legend.position = "top")
save_fig(fig3, "fig03_carbapenemase_by_st", width = FIG_W["onehalf"], height = 150)

# ---------------------------------------------------------------------------
# Figure 4 - modelled temporal trend.
# Question: is acquired resistance becoming more common over time, once lineage and
# source are accounted for? Raw yearly percentages are shown as points for transparency,
# but the trend line is the modelled estimate, not a line through the points.
# ---------------------------------------------------------------------------
OUTCOMES_PLOT <- c("Any acquired determinant"                 = "acq_any_acquired",
                   "Acquired carbapenemase (any)"             = "acq_carbapenemase_any",
                   "Acquired metallo-beta-lactamase"          = "acq_carbapenemase_MBL",
                   "Acquired aminoglycoside-modifying enzyme" = "acq_aminoglycoside_modifying")
OUTCOMES_PLOT <- OUTCOMES_PLOT[OUTCOMES_PLOT %in% names(d)]

yearly <- imap_dfr(OUTCOMES_PLOT, function(var, lab) {
  d %>% filter(!is.na(collection_year_int), collection_year_int >= 2010) %>%
    group_by(collection_year_int) %>%
    summarise(n = n(), pos = sum(.data[[var]], na.rm = TRUE), .groups = "drop") %>%
    filter(n >= 30) %>%
    rowwise() %>% mutate(ci = list(wilson_ci(pos, n))) %>%
    mutate(pct = 100 * ci[["est"]], lo = 100 * ci[["lo"]], hi = 100 * ci[["hi"]],
           outcome = lab) %>% ungroup()
})

fig4 <- ggplot(yearly, aes(collection_year_int, pct)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), fill = "grey85", alpha = 0.6) +
  geom_line(colour = "#B2182B", linewidth = 0.5) +
  geom_point(aes(size = n), colour = "#B2182B") +
  facet_wrap(~ outcome, ncol = 2, scales = "free_y",
             labeller = labeller(outcome = label_wrap_gen(width = 34))) +
  scale_size_continuous(range = c(0.6, 2.2), name = "Genomes\nanalysed") +
  scale_y_continuous(labels = function(x) paste0(x, "%")) +
  scale_x_continuous(breaks = seq(2010, 2026, 4)) +
  labs(title = "Determinant carriage by collection year",
       subtitle = "Years with at least 30 analysed genomes; shaded band = 95% Wilson interval. Point size = genomes analysed that year",
       x = "Collection year", y = "Genomes carrying the determinant",
       caption = paste(CAPTION_GENOTYPE,
                       "Year-to-year change reflects what was sequenced, not incidence.", sep = "\n"))
save_fig(fig4, "fig04_temporal_trends", width = FIG_W["double"], height = 130)

# ---------------------------------------------------------------------------
# Figure 5 - forest plot of adjusted odds ratios.
# Question: which associations survive adjustment for sampling variables and lineage?
# ---------------------------------------------------------------------------
mods <- rd("table07_multivariable_models.csv")
if (!is.null(mods)) {
  # Terms S05 marked as not estimable (complete separation) carry no finite OR; plotting
  # them would draw an interval across the whole axis. They are dropped from the figure
  # and named in the caption so their absence is explicit rather than silent.
  dropped <- mods %>%
    filter(model == "mixed effects (ST random intercept)", !estimable,
           str_starts(term, "Continent: ") | term == "Per additional calendar year") %>%
    distinct(term) %>% pull(term)

  fp <- mods %>%
    filter(model == "mixed effects (ST random intercept)", estimable,
           str_starts(term, "Continent: ") | term == "Per additional calendar year") %>%
    mutate(term = str_remove(term, "^Continent: "),
           # continents alphabetically, then the temporal term - it is a different kind of
           # contrast and reads as noise sorted in among the place names
           is_year = term == "Per additional calendar year",
           term = fct_rev(reorder(factor(term), is_year + 0)),
           sig = if_else(significant_fdr05, "FDR q < 0.05", "not significant"))

  fig5 <- ggplot(fp, aes(adjusted_or, term, colour = sig)) +
    geom_vline(xintercept = 1, linetype = 2, linewidth = 0.3, colour = "grey50") +
    geom_errorbarh(aes(xmin = ci_lower, xmax = ci_upper), height = 0.25, linewidth = 0.4) +
    geom_point(size = 1.5) +
    # wrap long outcome names: unwrapped they are clipped by the facet strip
    facet_wrap(~ outcome, ncol = 3, scales = "free_x",
               labeller = labeller(outcome = label_wrap_gen(width = 26))) +
    scale_x_log10() +
    scale_colour_manual(values = c("FDR q < 0.05" = "#B2182B",
                                   "not significant" = "grey55"), name = NULL) +
    labs(title = "Adjusted odds ratios from mixed-effects logistic models",
         subtitle = paste("Adjusted for continent, collection year, specimen source and host,",
                          "
with a random intercept for sequence type"),
         x = "Adjusted odds ratio (log scale, 95% CI)", y = NULL,
         caption = paste("Reference category is the most frequent level of each variable (Supplementary Table S7).",
                         if (length(dropped))
                           paste0("Not shown, no finite estimate (complete separation): ",
                                  paste(dropped, collapse = "; "), ".")
                         else "All terms in this panel are estimable.",
                         CAPTION_GENOTYPE, sep = "\n")) +
    theme(legend.position = "top")
  save_fig(fig5, "fig05_forest_adjusted_or", width = FIG_W["double"], height = 150)
}

# ---------------------------------------------------------------------------
# Figure 6 - determinant x lineage heatmap.
# Question: do particular determinants travel with particular lineages?
# ---------------------------------------------------------------------------
long <- read_csv(file.path(OUT, "data", "amr_long_clean.csv"), show_col_types = FALSE,
                 progress = FALSE)
# determinant_category is attached in S01 from the S10 classification lookup; this figure
# no longer pattern-matches gene symbols of its own (see DETERMINANT_CLASSIFICATION.md).
stopifnot("determinant_category" %in% names(long))

top_st  <- d %>% filter(mlst_st_std != "Unknown") %>% count(mlst_st_std, sort = TRUE) %>%
  filter(n >= N_COMPARE) %>% pull(mlst_st_std)
hm <- long %>%
  filter(determinant_category == "acquired_amr_gene") %>%
  inner_join(d %>% select(isolate_id, mlst_st_std), by = "isolate_id") %>%
  filter(mlst_st_std %in% top_st) %>%
  distinct(isolate_id, mlst_st_std, determinant_clean)

top_det <- hm %>% count(determinant_clean, sort = TRUE) %>% slice_head(n = 28) %>%
  pull(determinant_clean)

hm_mat <- hm %>%
  filter(determinant_clean %in% top_det) %>%
  count(mlst_st_std, determinant_clean) %>%
  left_join(d %>% count(mlst_st_std, name = "n_st"), by = "mlst_st_std") %>%
  mutate(pct = 100 * n / n_st)

fig6 <- ggplot(hm_mat, aes(fct_reorder(determinant_clean, -pct, sum),
                           fct_reorder(mlst_st_std, pct, sum), fill = pct)) +
  geom_tile(colour = "white", linewidth = 0.25) +
  scale_fill_viridis_c(option = "rocket", direction = -1, name = "% of ST",
                       limits = c(0, 100)) +
  labs(title = "Acquired AMR determinants by sequence type",
       subtitle = sprintf("Sequence types with >=%d genomes; %d most frequent acquired determinants; intrinsic determinants excluded",
                          N_COMPARE, length(top_det)),
       x = NULL, y = NULL, caption = CAPTION_GENOTYPE) +
  theme(axis.text.x = element_text(angle = 50, hjust = 1, size = 5.5),
        axis.text.y = element_text(size = 6),
        panel.grid = element_blank())
save_fig(fig6, "fig06_determinant_by_st_heatmap", width = FIG_W["double"], height = 140)

message("S06 complete.")
