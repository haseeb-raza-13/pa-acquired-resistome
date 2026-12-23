#!/usr/bin/env Rscript
# S02 - descriptive statistics (Table 1 and its supplements).
#
# Research question: what exactly is this collection, and where are its sampling biases?
# Every later association must be read against this description, because a determinant
# that looks "global" may simply follow wherever sequencing happened.
#
# Continuous variables: the distribution is tested first and the summary statistic is
# chosen on that evidence (median [IQR] when skewed, mean (SD) when not). The choice is
# printed in the table so a reader never has to guess which was used.

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(stringr); library(purrr)
})

ROOT <- Sys.getenv("PA_PROJECT", ".")
OUT  <- file.path(ROOT, "stats", "outputs")
source(file.path(ROOT, "stats", "R", "helpers.R"))

d   <- readRDS(file.path(OUT, "data", "analysis_dataset.rds"))
all <- readRDS(file.path(OUT, "data", "all_genomes_standardised.rds"))
message(sprintf("=== S02: descriptives (analysis set n=%d; full collection n=%d)",
                nrow(d), nrow(all)))

N <- nrow(d)
pct <- function(x, n = N) sprintf("%d (%.1f%%)", x, 100 * x / n)

# ---------------------------------------------------------------------------
# Table 1 - cohort description
# ---------------------------------------------------------------------------
cat_block <- function(df, var, label, top = NULL) {
  tb <- df %>% count(level = .data[[var]], sort = TRUE, name = "n") %>%
    mutate(level = as.character(level))
  if (!is.null(top) && nrow(tb) > top) {
    other <- tb %>% slice((top + 1):n()) %>% summarise(n = sum(n)) %>% pull(n)
    tb <- tb %>% slice(1:top) %>%
      bind_rows(tibble(level = sprintf("Other (%d further categories)", nrow(tb) - top),
                       n = other))
  }
  tb %>% transmute(characteristic = label, level,
                   value = pct(n), n_raw = n,
                   type = "categorical, n (%)")
}

t1 <- bind_rows(
  tibble(characteristic = "Genomes in analysis set", level = "",
         value = as.character(N), n_raw = N, type = "count"),
  tibble(characteristic = "Genomes in full collection", level = "",
         value = as.character(nrow(all)), n_raw = nrow(all), type = "count"),
  tibble(characteristic = "Clonal duplicates collapsed", level = "",
         value = as.character(sum(!all$in_analysis_set & all$qc_pass, na.rm = TRUE)),
         n_raw = NA_integer_, type = "count"),
  cat_block(d, "continent_derived", "Continent"),
  cat_block(d, "country_std", "Country", top = 15),
  cat_block(d, "year_period", "Collection period"),
  cat_block(d, "source_group", "Specimen source"),
  cat_block(d, "host_group", "Host"),
  cat_block(d, "epi_type_std", "Epidemiological type"),
  tibble(characteristic = "Sequence types (MLST)", level = "distinct STs observed",
         value = as.character(n_distinct(d$mlst_st_std[d$mlst_st_std != "Unknown"])),
         n_raw = NA_integer_, type = "count"),
  tibble(characteristic = "Sequence types (MLST)", level = "untypeable",
         value = pct(sum(d$mlst_st_std == "Unknown")),
         n_raw = sum(d$mlst_st_std == "Unknown"), type = "categorical, n (%)"),
  cat_block(d %>% filter(mlst_st_std != "Unknown"), "mlst_st_std", "Top sequence types", top = 10)
)

# Continuous block, with the distribution check attached
cont_vars <- c(genome_size_bp_quast = "Genome size (bp)",
               gc_percent_quast     = "GC content (%)",
               n_contigs            = "Contigs (n)",
               n50                  = "N50 (bp)",
               completeness         = "CheckM2 completeness (%)",
               contamination        = "CheckM2 contamination (%)",
               ani_percent          = "ANI to closest reference (%)",
               # These three are the S10-classified counts attached in S01 and are never
               # pooled: acquired, intrinsic core genome, and chromosomal mutation are
               # different biology and are described separately.
               n_acquired_genes         = "Acquired AMR determinants per genome (n)",
               n_acquired_classes       = "Antimicrobial classes with an acquired determinant (n)",
               n_intrinsic_determinants = "Intrinsic resistance determinants per genome (n)",
               n_point_mutations        = "Resistance-associated chromosomal mutations per genome (n)")

cont <- imap_dfr(cont_vars, function(label, var) {
  if (!var %in% names(d)) return(NULL)
  describe_continuous(d[[var]], label)
})

t1_cont <- cont %>%
  transmute(characteristic = variable,
            level = sprintf("n = %d; %s", n, distribution),
            value = summary_text, n_raw = n,
            type = paste0("continuous, ", summary_used))

table1 <- bind_rows(t1, t1_cont)
save_table(table1, "table01_cohort_description",
           title = "Table 1. Description of the analysed Pseudomonas aeruginosa genome collection",
           note = paste("Analysis set: one genome per 99.95% ANI cluster, QC-passing.",
                        "Percentages use the analysis set (n =", N, ") as denominator.",
                        "Summary statistic for continuous variables chosen by distribution test; see 'type' column.",
                        "This is a convenience sample of submitted genomes, not a population-based survey."))

save_table(cont, "tableS03_continuous_distributions",
           title = "Supplementary Table S3. Distribution tests for continuous variables",
           note = "Skewness and Shapiro-Wilk (on a random subsample where n > 5000) determine whether median [IQR] or mean (SD) is reported in Table 1.")

# ---------------------------------------------------------------------------
# Per-country table with the sampling-size class used in maps and comparisons
# ---------------------------------------------------------------------------
by_country <- d %>%
  group_by(country_std, iso3, continent_derived) %>%
  summarise(n_genomes = n(),
            n_carbapenemase = sum(acq_carbapenemase_any, na.rm = TRUE),
            first_year = suppressWarnings(min(collection_year_int, na.rm = TRUE)),
            last_year  = suppressWarnings(max(collection_year_int, na.rm = TRUE)),
            n_sequence_types = n_distinct(mlst_st_std[mlst_st_std != "Unknown"]),
            .groups = "drop") %>%
  rowwise() %>%
  mutate(ci = list(prop_row(n_carbapenemase, n_genomes))) %>%
  unnest(ci) %>%
  ungroup() %>%
  mutate(sample_class = factor(sample_size_class(n_genomes), levels = SAMPLE_CLASS_LEVELS),
         across(c(first_year, last_year), ~ ifelse(is.finite(.x), .x, NA_integer_))) %>%
  select(country = country_std, iso3, continent = continent_derived, n_genomes,
         n_sequence_types, first_year, last_year,
         n_carbapenemase, pct_carbapenemase = percent,
         ci_lower, ci_upper, carbapenemase_ci = ci_text, sample_class) %>%
  arrange(desc(n_genomes))

save_table(by_country, "table02_by_country",
           title = "Table 2. Genomes analysed and acquired carbapenemase carriage by country",
           note = paste("Denominator is genomes analysed from that country, shown explicitly.",
                        "Countries with n < 30 are not compared statistically; n < 10 are reported as insufficient data.",
                        "Absence of genomes from a country means no data, not absence of resistance."))

message(sprintf("  countries: %d total; %d with n>=30; %d with n=10-29; %d with n<10",
                nrow(by_country),
                sum(by_country$n_genomes >= 30), sum(by_country$n_genomes >= 10 & by_country$n_genomes < 30),
                sum(by_country$n_genomes < 10)))

# ---------------------------------------------------------------------------
# Year x continent sampling matrix - makes the sampling bias explicit
# ---------------------------------------------------------------------------
by_year <- d %>%
  filter(!is.na(collection_year_int)) %>%
  count(collection_year_int, continent_derived, name = "n_genomes") %>%
  pivot_wider(names_from = continent_derived, values_from = n_genomes, values_fill = 0) %>%
  arrange(collection_year_int) %>%
  rename(collection_year = collection_year_int)
save_table(by_year, "tableS04_sampling_by_year_continent",
           title = "Supplementary Table S4. Genomes analysed by collection year and continent",
           note = "Sampling effort is uneven across years and regions; all temporal comparisons are conditioned on this.")

message("S02 complete.")
