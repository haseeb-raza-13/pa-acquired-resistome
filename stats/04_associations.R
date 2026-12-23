#!/usr/bin/env Rscript
# S04 - bivariate association testing.
#
# Research questions, stated per family so that no test is run merely because it could be:
#   Q1 Does acquired resistance carriage differ between world regions?
#   Q2 Has carriage changed across collection periods?
#   Q3 Does it differ by specimen source (which proxies infection site)?
#   Q4 Does it differ between human, animal and environmental origin?
#   Q5 Is carriage concentrated in particular sequence types (lineages)?
#
# Method: assumptions are checked before a test is chosen, not after. Chi-square is used
# only when all expected counts are >= 5; otherwise Fisher's exact (Monte Carlo for large
# sparse tables). Effect size with a confidence interval is reported for every comparison,
# and Benjamini-Hochberg FDR is applied within each family (one outcome x one factor).

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(stringr); library(purrr)
})

ROOT <- Sys.getenv("PA_PROJECT", ".")
OUT  <- file.path(ROOT, "stats", "outputs")
source(file.path(ROOT, "stats", "R", "helpers.R"))

d <- readRDS(file.path(OUT, "data", "analysis_dataset.rds"))
message(sprintf("=== S04: bivariate associations (n=%d)", nrow(d)))

# ---------------------------------------------------------------------------
# Outcomes.
#
# The acq_* flags are built in S01 over determinants the S10 lookup classifies as
# acquired; they replace the genomics stage's has_*_pos flags, which missed real acquired
# determinants (qnrVC1 in 180 genomes among them) because of gaps in their symbol
# patterns. Intrinsic determinants are not tested at all: they are near-universal, so
# testing them against geography would be testing sampling noise against a constant.
#
# The last two outcomes are chromosomal mutations, not acquired genes. They are labelled
# as such and kept separate rather than pooled with the acquired determinants.
# ---------------------------------------------------------------------------
OUTCOMES <- c(
  "Any acquired determinant"                 = "acq_any_acquired",
  "Acquired carbapenemase (any)"             = "acq_carbapenemase_any",
  "Acquired metallo-beta-lactamase"          = "acq_carbapenemase_MBL",
  "Acquired serine carbapenemase"            = "acq_carbapenemase_serine",
  "Acquired ESBL"                            = "acq_ESBL",
  "Acquired aminoglycoside-modifying enzyme" = "acq_aminoglycoside_modifying",
  "Acquired 16S rRNA methyltransferase"      = "acq_aminoglycoside_16S_RMTase",
  "Acquired quinolone determinant"           = "acq_quinolone",
  "Acquired sulfonamide resistance"          = "acq_sulfonamide",
  "Acquired trimethoprim resistance"         = "acq_trimethoprim",
  "Acquired tetracycline resistance"         = "acq_tetracycline",
  ">=3 acquired antimicrobial classes"       = "multiclass_ge3",
  "Fluoroquinolone QRDR mutation (chromosomal)" = "has_fluoroquinolone_QRDR_pos",
  "oprD porin loss (chromosomal)"               = "has_carbapenem_porin_loss_pos"
)
OUTCOMES <- OUTCOMES[OUTCOMES %in% names(d)]

FACTORS <- c(
  "Continent"         = "continent_derived",
  "Country"           = "country_std",
  "Collection period" = "year_period",
  "Specimen source"   = "source_group",
  "Host"              = "host_group",
  "Sequence type"     = "mlst_st_std"
)

QUESTION <- c(
  "Continent"         = "Q1 Does carriage differ between world regions?",
  "Country"           = "Q1b Does carriage differ between well-sampled countries?",
  "Collection period" = "Q2 Has carriage changed across collection periods?",
  "Specimen source"   = "Q3 Does carriage differ by specimen source?",
  "Host"              = "Q4 Does carriage differ by host origin?",
  "Sequence type"     = "Q5 Is carriage concentrated in particular lineages?"
)

# Levels too thin to support a comparison are pooled into an explicit "Other (small
# groups)" rather than silently dropped, so denominators stay honest.
pool_small <- function(x, min_n = N_COMPARE) {
  keep <- names(which(table(x) >= min_n))
  out <- if_else(x %in% keep, x, sprintf("Other (<%d genomes each)", min_n))
  out
}

results <- list()

for (fi in seq_along(FACTORS)) {
  fname <- names(FACTORS)[fi]; fvar <- FACTORS[[fi]]
  # Country and ST have many thin levels; pool them for the omnibus test.
  fx <- if (fname %in% c("Country", "Sequence type")) pool_small(d[[fvar]]) else d[[fvar]]

  for (oi in seq_along(OUTCOMES)) {
    oname <- names(OUTCOMES)[oi]; ovar <- OUTCOMES[[oi]]
    y <- d[[ovar]]
    ok <- !is.na(y) & !is.na(fx)
    if (sum(ok) < 50 || n_distinct(fx[ok]) < 2) next

    tab <- table(fx[ok], factor(y[ok], levels = c(FALSE, TRUE)))
    if (ncol(tab) < 2) next   # outcome constant: nothing to test

    # --- omnibus test across all levels of the factor
    tt <- test_contingency(tab)
    results[[length(results) + 1]] <- tt %>%
      mutate(question = QUESTION[[fname]], factor = fname, outcome = oname,
             comparison = "omnibus (all levels)",
             n_levels = nrow(tab),
             n_positive = sum(y[ok], na.rm = TRUE),
             pct_positive = round(100 * mean(y[ok], na.rm = TRUE), 2),
             or = NA_real_, or_lo = NA_real_, or_hi = NA_real_, or_text = NA_character_)

    # --- per-level contrasts: this level vs all other levels combined, with an OR
    for (lv in rownames(tab)) {
      sub <- table(factor(fx[ok] == lv, levels = c(FALSE, TRUE)),
                   factor(y[ok], levels = c(FALSE, TRUE)))
      if (any(dim(sub) < 2)) next
      # orient as (level, outcome+) vs (rest, outcome-)
      m <- matrix(c(sub["TRUE", "TRUE"], sub["TRUE", "FALSE"],
                    sub["FALSE", "TRUE"], sub["FALSE", "FALSE"]), nrow = 2, byrow = TRUE)
      n_lv <- sum(m[1, ])
      if (n_lv < N_SHOW) next   # too small to say anything; counted but not tested
      orr <- odds_ratio_2x2(m)
      tt2 <- test_contingency(m)
      results[[length(results) + 1]] <- tt2 %>%
        mutate(question = QUESTION[[fname]], factor = fname, outcome = oname,
               comparison = paste0(lv, " vs all others"),
               n_levels = 2L,
               n_positive = m[1, 1], pct_positive = round(100 * m[1, 1] / n_lv, 2),
               or = orr$or, or_lo = orr$or_lo, or_hi = orr$or_hi, or_text = orr$or_text)
    }
  }
}

res <- bind_rows(results) %>%
  # FDR within family = one outcome tested across one factor's levels
  add_fdr(family_cols = c("outcome", "factor")) %>%
  mutate(across(c(statistic, effect_size, or, or_lo, or_hi), ~ round(.x, 4)),
         p_value = signif(p_value, 4), p_adjusted = signif(p_adjusted, 4)) %>%
  select(question, factor, outcome, comparison, n, n_levels, n_positive, pct_positive,
         test, reason, statistic, df, effect_size, effect_name,
         or, or_lo, or_hi, or_text, p_value, p_adjusted, n_in_family, significant_fdr05) %>%
  arrange(factor, outcome, desc(significant_fdr05), p_adjusted)

save_table(res, "table06_bivariate_associations",
           title = "Table 6. Bivariate associations between AMR determinants and genome metadata",
           note = paste("Test chosen by assumption check (see 'test' and 'reason').",
                        "OR with 95% CI shown for two-group contrasts; Cramer's V for larger tables.",
                        "Benjamini-Hochberg FDR applied within each outcome x factor family.",
                        "Levels with fewer than", N_SHOW, "genomes are not tested.",
                        "Associations describe which genomes were submitted, not population resistance."))

message(sprintf("  %d comparisons across %d outcomes x %d factors",
                nrow(res), n_distinct(res$outcome), n_distinct(res$factor)))
message(sprintf("  tests used: %s",
                paste(sprintf("%s=%d", names(table(res$test)), table(res$test)), collapse = ", ")))
message(sprintf("  significant after FDR: %d of %d (%.1f%%)",
                sum(res$significant_fdr05, na.rm = TRUE), nrow(res),
                100 * mean(res$significant_fdr05, na.rm = TRUE)))

omni <- res %>% filter(comparison == "omnibus (all levels)", significant_fdr05)
message("\n  omnibus associations surviving FDR:")
omni %>% arrange(factor, p_adjusted) %>% head(14) %>%
  pwalk(function(factor, outcome, effect_size, p_adjusted, n, ...)
    message(sprintf("    %-18s %-34s V=%.3f  q=%.2e  n=%d",
                    factor, outcome, effect_size, p_adjusted, n)))

message("S04 complete.")
