#!/usr/bin/env Rscript
# S08 - supplementary figures: QC, missingness, sampling and sensitivity.
#
# These exist so a reader can audit the main results rather than take them on trust:
# what the assemblies look like, what is missing, how uneven the sampling is, and whether
# the modelling choices changed the conclusions.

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

d   <- readRDS(file.path(OUT, "data", "analysis_dataset.rds"))
all <- readRDS(file.path(OUT, "data", "all_genomes_standardised.rds"))
rd  <- function(f) if (file.exists(file.path(TAB, f)))
  read_csv(file.path(TAB, f), show_col_types = FALSE, progress = FALSE) else NULL

message(sprintf("=== S08: supplementary figures (n=%d)", nrow(d)))

# ---------------------------------------------------------------------------
# S1 - assembly QC distributions, with the thresholds drawn on
# ---------------------------------------------------------------------------
qc_long <- d %>%
  transmute(`Genome size (Mb)` = genome_size_bp_quast / 1e6,
            `Contigs (n)` = n_contigs,
            `N50 (kb)` = n50 / 1e3,
            `GC content (%)` = gc_percent_quast,
            `CheckM2 completeness (%)` = completeness,
            `CheckM2 contamination (%)` = contamination) %>%
  pivot_longer(everything(), names_to = "metric", values_to = "value") %>%
  filter(!is.na(value))

thresholds <- tibble(
  metric = c("Genome size (Mb)", "Genome size (Mb)", "Contigs (n)", "N50 (kb)",
             "CheckM2 completeness (%)", "CheckM2 contamination (%)"),
  value  = c(6.0, 7.5, 500, 50, 95, 5))

figS1 <- ggplot(qc_long, aes(value)) +
  geom_histogram(bins = 60, fill = "#4393C3", colour = NA) +
  geom_vline(data = thresholds, aes(xintercept = value),
             linetype = 2, linewidth = 0.35, colour = "#B2182B") +
  facet_wrap(~ metric, scales = "free", ncol = 3) +
  scale_y_continuous(labels = comma) +
  labs(title = "Assembly quality metrics of the analysed genomes",
       subtitle = "Dashed red lines mark the QC thresholds applied before analysis",
       x = NULL, y = "Genomes")
save_fig(figS1, "figS01_qc_distributions", width = FIG_W["double"], height = 120)

# ---------------------------------------------------------------------------
# S2 - missingness
# ---------------------------------------------------------------------------
miss <- rd("tableS01_missingness.csv")
if (!is.null(miss)) {
  figS2 <- miss %>%
    mutate(variable = fct_reorder(variable, pct_missing, max)) %>%
    ggplot(aes(pct_missing, variable, fill = dataset)) +
    geom_col(position = position_dodge(width = 0.75), width = 0.7) +
    scale_fill_manual(values = c("all genomes" = "#999999", "analysis set" = "#0072B2"),
                      name = NULL) +
    scale_x_continuous(labels = function(x) paste0(x, "%")) +
    labs(title = "Missing metadata by variable",
         subtitle = "Missing values are retained as an explicit category; no record is dropped",
         x = "Records missing the variable", y = NULL)
  save_fig(figS2, "figS02_missingness", width = FIG_W["onehalf"], height = 110)
}

# ---------------------------------------------------------------------------
# S3 - sampling effort per country, with the comparison threshold shown
# ---------------------------------------------------------------------------
cty <- d %>% count(country_std, name = "n") %>%
  mutate(class = factor(sample_size_class(n), levels = SAMPLE_CLASS_LEVELS),
         country_std = fct_reorder(country_std, n))

figS3 <- ggplot(cty, aes(n, country_std, fill = class)) +
  geom_col(width = 0.75) +
  geom_vline(xintercept = N_COMPARE, linetype = 2, linewidth = 0.35, colour = "grey30") +
  scale_fill_manual(values = c("Estimate shown (n>=30)" = "#1B7837",
                               "Small sample (n=10-29)" = "#A6DBA0",
                               "Insufficient data (n<10)" = "#F4A582"),
                    name = NULL, drop = FALSE) +
  scale_x_continuous(trans = "log10", labels = comma) +
  labs(title = "Genomes analysed per country",
       subtitle = sprintf("Dashed line = the n>=%d threshold required for statistical comparison (log scale)",
                          N_COMPARE),
       x = "Genomes analysed (log scale)", y = NULL)
save_fig(figS3, "figS03_sampling_by_country", width = FIG_W["onehalf"], height = 150)

# ---------------------------------------------------------------------------
# S4 - rare determinants: shown rather than discarded, because emerging carbapenemases
# live in this tail
# ---------------------------------------------------------------------------
rare <- rd("tableS05_rare_determinants.csv")
if (!is.null(rare)) {
  figS4 <- rare %>%
    # determinant_category comes from the S10 lookup via S01/S03, not from the genomics
    # stage's coarser determinant_type.
    filter(determinant_category == "acquired_amr_gene", n_positive >= 3) %>%
    slice_max(n_positive, n = 35) %>%
    mutate(determinant = fct_reorder(determinant, n_positive)) %>%
    ggplot(aes(n_positive, determinant)) +
    geom_col(fill = "#D55E00", width = 0.7) +
    geom_text(aes(label = n_positive), hjust = -0.3, size = 1.9, colour = "grey30") +
    scale_x_continuous(expand = expansion(mult = c(0, 0.12))) +
    labs(title = "Rare acquired AMR determinants (<1% of analysed genomes)",
         subtitle = "Detected in at least 3 genomes; the tail where emerging determinants appear first",
         x = "Genomes carrying the determinant", y = NULL, caption = CAPTION_GENOTYPE)
  save_fig(figS4, "figS04_rare_determinants", width = FIG_W["onehalf"], height = 150)
}

# ---------------------------------------------------------------------------
# S5 - sensitivity: mixed-effects vs fixed-effects estimates
# ---------------------------------------------------------------------------
mods <- rd("table07_multivariable_models.csv")
if (!is.null(mods) && n_distinct(mods$model) > 1) {
  wide <- mods %>%
    select(outcome, term, model, adjusted_or) %>%
    pivot_wider(names_from = model, values_from = adjusted_or) %>%
    rename(mixed = `mixed effects (ST random intercept)`,
           fixed = `fixed effects (sensitivity)`) %>%
    filter(!is.na(mixed), !is.na(fixed))

  figS5 <- ggplot(wide, aes(fixed, mixed)) +
    geom_abline(slope = 1, intercept = 0, linetype = 2, linewidth = 0.35, colour = "grey50") +
    geom_point(aes(colour = outcome), size = 1.4, alpha = 0.85) +
    scale_x_log10() + scale_y_log10() +
    scale_colour_manual(values = unname(OKABE_ITO), name = NULL) +
    labs(title = "Sensitivity analysis: does adjusting for lineage change the estimates?",
         subtitle = "Each point is one model term. Points off the diagonal are terms whose effect was partly lineage structure",
         x = "Adjusted OR, fixed-effects model (log scale)",
         y = "Adjusted OR, mixed-effects model (log scale)") +
    theme(legend.position = "right")
  save_fig(figS5, "figS05_sensitivity_mixed_vs_fixed", width = FIG_W["double"], height = 110)
}

# ---------------------------------------------------------------------------
# S6 - determinant burden by continent: the distribution behind the regional ORs
# ---------------------------------------------------------------------------
figS6 <- d %>%
  filter(!is.na(n_acquired_genes)) %>%
  mutate(continent_derived = fct_reorder(continent_derived, n_acquired_genes, median)) %>%
  ggplot(aes(n_acquired_genes, continent_derived)) +
  geom_boxplot(outlier.size = 0.25, linewidth = 0.3, fill = "#56B4E9", alpha = 0.6) +
  labs(title = "Acquired AMR determinant burden per genome, by continent",
       subtitle = "Acquired determinants only; intrinsic determinants and chromosomal mutations are excluded",
       x = "Acquired AMR determinants per genome (n)", y = NULL,
       caption = CAPTION_GENOTYPE)
save_fig(figS6, "figS06_burden_by_continent", width = FIG_W["onehalf"], height = 95)

message("S08 complete.")
