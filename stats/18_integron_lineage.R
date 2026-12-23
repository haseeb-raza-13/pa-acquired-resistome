#!/usr/bin/env Rscript
# S18 - integron carriage as a lineage trait.
#
# Research question: is class 1 integron carriage structured by lineage to the same degree
# as the acquired determinants it carries, and does the vehicle it sits on (chromosome or
# plasmid) differ between lineages?
#
# This stage adds three things the mobile-element stage (P03) did not measure:
#   1. an ICC for integron carriage, from the same mixed model and the same model frame as
#      S05, so it reads directly against the acquired (0.53-0.57) and QRDR (0.32) ICCs;
#   2. integron location by lineage, from the mob_recon assignment of the element's contig;
#   3. cassette-array conservation within lineages: if a lineage acquired its integron once
#      and kept it, its genomes should share one array across countries and decades.
#
# Inputs: analysis_dataset.rds (S01), integron_per_genome.csv and integron_elements.csv
# (P07), integrase_class.csv (P08). The phylogenetic test is PH02, not this stage.
#
# Outputs (stats/outputs/tables/):
#   table23_integron_by_st.csv
#   table24_integron_location_by_st.csv
#   table25_integron_arrays_by_st.csv
#   table26_integron_models.csv
#   table27_st235_integron_by_period_continent.csv
# Log: stats/outputs/logs/18_integron_lineage.log

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(stringr); library(purrr)
  library(lme4); library(broom.mixed)
})

ROOT <- Sys.getenv("PA_PROJECT", ".")
OUT  <- file.path(ROOT, "stats", "outputs")
source(file.path(ROOT, "stats", "R", "helpers.R"))

LOG <- file.path(OUT, "logs", "18_integron_lineage.log")
log_lines <- character(0)
say <- function(...) { s <- sprintf(...); message(s); log_lines <<- c(log_lines, s) }

d   <- readRDS(file.path(OUT, "data", "analysis_dataset.rds"))
ipg <- read_csv(file.path(OUT, "data", "integron_per_genome.csv"), show_col_types = FALSE)
iel <- read_csv(file.path(OUT, "data", "integron_elements.csv"), show_col_types = FALSE,
                col_types = cols(.default = col_character()))
icl <- read_csv(file.path(OUT, "data", "integrase_class.csv"), show_col_types = FALSE,
                col_types = cols(.default = col_character()))

# A genome carries a class 1 integron when at least one of its integrases is IntI1 (P08).
intI1_genomes <- unique(icl$isolate_id[icl$integrase_class == "IntI1"])
ipg <- ipg %>% mutate(integron_intI1 = as.integer(isolate_id %in% intI1_genomes))

d <- d %>% left_join(ipg, by = "isolate_id")
stopifnot(!any(is.na(d$integron_any)))
say("=== S18: integron carriage as a lineage trait")
say("  genomes: %d; any integron element %d (%.1f%%); class 1 integrase (IntI1) %d (%.1f%%)",
    nrow(d), sum(d$integron_any), 100 * mean(d$integron_any),
    sum(d$integron_intI1), 100 * mean(d$integron_intI1))

# ---------------------------------------------------------------------------
# 1. Carriage by sequence type
# ---------------------------------------------------------------------------
ST_TABLE_MIN <- 20L
by_st <- d %>%
  filter(!is.na(mlst_st_std), mlst_st_std != "Unknown") %>%
  group_by(mlst_st_std) %>%
  summarise(n = n(), integron_any = sum(integron_any), integron_intI1 = sum(integron_intI1),
            acquired_positive = sum(acquired_positive), .groups = "drop") %>%
  filter(n >= ST_TABLE_MIN) %>%
  mutate(
    pct_integron_any = round(100 * integron_any / n, 1),
    pct_intI1 = round(100 * integron_intI1 / n, 1),
    intI1_ci = map2_chr(integron_intI1, n, ~ prop_row(.x, .y)$ci_text),
    pct_acquired_positive = round(100 * acquired_positive / n, 1)) %>%
  arrange(desc(pct_intI1))
write_csv(by_st, file.path(OUT, "tables", "table23_integron_by_st.csv"))

share <- d %>% filter(integron_intI1 == 1) %>% count(mlst_st_std, sort = TRUE) %>%
  mutate(pct = 100 * n / sum(n))
say("  class 1 integron carriage by ST (n >= %d): highest %s %.1f%%, lowest %s %.1f%%; %d STs",
    ST_TABLE_MIN, by_st$mlst_st_std[1], by_st$pct_intI1[1],
    by_st$mlst_st_std[nrow(by_st)], by_st$pct_intI1[nrow(by_st)], nrow(by_st))
say("  integron-positive genomes span %d STs; ST235 holds %.1f%% of them, the top five %.1f%%",
    nrow(share), share$pct[share$mlst_st_std == "ST235"], sum(head(share$pct, 5)))

# Correlation across lineages between integron carriage and acquired-positive carriage
ct <- cor.test(by_st$pct_intI1, by_st$pct_acquired_positive, method = "spearman", exact = FALSE)
say("  across %d STs, class 1 integron carriage vs acquired-positive carriage: Spearman rho = %.2f, p = %.2g",
    nrow(by_st), ct$estimate, ct$p.value)

# ---------------------------------------------------------------------------
# 2. Mixed models: ICC for integron carriage, same frame as S05
# ---------------------------------------------------------------------------
ST_MIN <- 5L
md <- d %>%
  mutate(
    year_c       = collection_year_int - 2015,
    continent    = forcats::fct_infreq(factor(continent_derived)),
    source_group = forcats::fct_infreq(factor(source_group)),
    host_group   = forcats::fct_infreq(factor(host_group)),
    st           = factor(if_else(mlst_st_std %in% names(which(table(mlst_st_std) >= ST_MIN)),
                                  mlst_st_std, "Other (rare ST)")))
YEAR_SD <- sd(md$year_c)
md$year_z <- md$year_c / YEAR_SD
fixed_form <- "~ continent + year_z + source_group + host_group"

fit_mixed <- function(y) {
  md$y <- md[[y]]
  # levels with no events have no finite estimate; dropped from this model only, as in S05
  keep <- rep(TRUE, nrow(md))
  for (v in c("continent", "source_group", "host_group")) {
    ev <- tapply(md$y, md[[v]], sum)
    keep <- keep & !(as.character(md[[v]]) %in% names(ev)[ev == 0])
  }
  mf <- droplevels(md[keep, ])
  f  <- as.formula(paste("y", fixed_form, "+ (1 | st)"))
  fit <- glmer(f, data = mf, family = binomial,
               control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5)))
  if (!is.null(fit@optinfo$conv$lme4$messages))
    fit <- glmer(f, data = mf, family = binomial,
                 control = glmerControl(optimizer = "Nelder_Mead", optCtrl = list(maxfun = 2e5)))
  v_st <- as.data.frame(VarCorr(fit))$vcov[1]
  yr <- broom.mixed::tidy(fit, effects = "fixed", conf.int = TRUE, conf.method = "Wald") %>%
    filter(term == "year_z")
  tibble(outcome = y, n_obs = nrow(mf), n_positive = sum(mf$y), n_dropped = sum(!keep),
         st_variance = round(v_st, 4), icc_sequence_type = round(v_st / (v_st + pi^2 / 3), 3),
         or_per_year = round(exp(yr$estimate / YEAR_SD), 3),
         or_per_year_lo = round(exp(yr$conf.low / YEAR_SD), 3),
         or_per_year_hi = round(exp(yr$conf.high / YEAR_SD), 3),
         p_year = signif(yr$p.value, 3),
         converged = is.null(fit@optinfo$conv$lme4$messages))
}
mods <- bind_rows(fit_mixed("integron_intI1"), fit_mixed("integron_any"))
write_csv(mods, file.path(OUT, "tables", "table26_integron_models.csv"))
for (i in seq_len(nrow(mods)))
  say("  %-15s ICC(ST) = %.3f  OR/yr = %.3f (%.3f-%.3f), p = %.2g  converged=%s",
      mods$outcome[i], mods$icc_sequence_type[i], mods$or_per_year[i],
      mods$or_per_year_lo[i], mods$or_per_year_hi[i], mods$p_year[i], mods$converged[i])

# ---------------------------------------------------------------------------
# 3. Location by sequence type (integrase-bearing elements, MOB-typed genomes)
# ---------------------------------------------------------------------------
el_int <- iel %>%
  filter(has_integrase == "1", location %in% c("chromosome", "plasmid"))
loc_el <- el_int %>% count(mlst_st, location) %>%
  pivot_wider(names_from = location, values_from = n, values_fill = 0) %>%
  rename(elements_chromosome = chromosome, elements_plasmid = plasmid)
loc_g <- el_int %>% group_by(mlst_st, isolate_id) %>%
  summarise(chr = any(location == "chromosome"), pla = any(location == "plasmid"),
            .groups = "drop") %>%
  mutate(where = case_when(chr & pla ~ "both", chr ~ "chromosome_only", TRUE ~ "plasmid_only")) %>%
  count(mlst_st, where) %>%
  pivot_wider(names_from = where, values_from = n, values_fill = 0, names_prefix = "genomes_")
loc <- loc_el %>% left_join(loc_g, by = "mlst_st") %>%
  mutate(n_elements = elements_chromosome + elements_plasmid,
         pct_elements_chromosome = round(100 * elements_chromosome / n_elements, 1),
         dominant_vehicle = case_when(pct_elements_chromosome >= 60 ~ "chromosome",
                                      pct_elements_chromosome <= 40 ~ "plasmid",
                                      TRUE ~ "mixed")) %>%
  filter(n_elements >= 15) %>%
  arrange(desc(n_elements))
# Plasmid clusters carrying the plasmid-borne integrases of each lineage
top_cl <- el_int %>% filter(location == "plasmid", !is.na(plasmid_cluster), plasmid_cluster != "") %>%
  count(mlst_st, plasmid_cluster) %>% group_by(mlst_st) %>% slice_max(n, n = 1, with_ties = FALSE) %>%
  ungroup() %>% transmute(mlst_st, top_plasmid_cluster = sprintf("%s (%d)", plasmid_cluster, n))
loc <- loc %>% left_join(top_cl, by = "mlst_st")
write_csv(loc, file.path(OUT, "tables", "table24_integron_location_by_st.csv"))
tot <- colSums(loc_el[, c("elements_chromosome", "elements_plasmid")])
say("  integrase-bearing elements in MOB-typed genomes: %d chromosome-assigned, %d plasmid-assigned (%.1f%% plasmid)",
    tot[1], tot[2], 100 * tot[2] / sum(tot))
for (v in c("chromosome", "plasmid", "mixed"))
  say("    mostly %-10s: %s", v,
      paste(sprintf("%s (%.0f%% chr)", loc$mlst_st[loc$dominant_vehicle == v],
                    loc$pct_elements_chromosome[loc$dominant_vehicle == v]), collapse = ", "))

# ---------------------------------------------------------------------------
# 4. Cassette-array conservation within lineages
# ---------------------------------------------------------------------------
# Complete elements only (integrase plus attC sites), with at least one acquired cassette.
arr <- iel %>%
  filter(type == "complete", as.integer(n_acquired_in_array) > 0) %>%
  left_join(d %>% select(isolate_id, country_std, collection_year_int), by = "isolate_id")
simpson <- function(x) { p <- table(x) / length(x); 1 - sum(p^2) }
arr_st <- arr %>% group_by(mlst_st) %>%
  summarise(
    n_elements = n(), n_genomes = n_distinct(isolate_id),
    n_distinct_arrays = n_distinct(array),
    simpson_diversity = round(simpson(array), 3),
    top_array = names(sort(table(array), decreasing = TRUE))[1],
    top_array_elements = max(table(array)),
    .groups = "drop") %>%
  filter(n_elements >= 10)
top_spread <- arr %>% semi_join(arr_st, by = c("mlst_st", "array" = "top_array")) %>%
  group_by(mlst_st) %>%
  summarise(top_array_countries = n_distinct(country_std, na.rm = TRUE),
            top_array_first_year = min(collection_year_int, na.rm = TRUE),
            top_array_last_year = max(collection_year_int, na.rm = TRUE), .groups = "drop")
arr_st <- arr_st %>% left_join(top_spread, by = "mlst_st") %>%
  mutate(pct_top_array = round(100 * top_array_elements / n_elements, 1)) %>%
  arrange(desc(n_elements))
# Is the same array found in other lineages? A lineage-specific array is evidence of
# vertical inheritance; an array shared across many lineages is evidence of transfer.
arr_st$top_array_n_other_sts <- map2_int(arr_st$top_array, arr_st$mlst_st, function(a, s)
  n_distinct(arr$mlst_st[arr$array == a & arr$mlst_st != s]))
write_csv(arr_st, file.path(OUT, "tables", "table25_integron_arrays_by_st.csv"))
say("  cassette arrays (complete elements with >=1 acquired cassette), lineages with >=10 elements:")
for (i in seq_len(min(nrow(arr_st), 10)))
  with(arr_st[i, ], say("    %-7s %3d elements, %3d arrays, top '%s' %.0f%% across %d countries %d-%d, also in %d other STs",
                        mlst_st, n_elements, n_distinct_arrays, top_array, pct_top_array,
                        top_array_countries, top_array_first_year, top_array_last_year,
                        top_array_n_other_sts))

# ---------------------------------------------------------------------------
# 5. ST235: carriage across periods and continents
# ---------------------------------------------------------------------------
st235 <- d %>% filter(mlst_st_std == "ST235")
t27 <- bind_rows(
  st235 %>% group_by(stratum = as.character(year_period)) %>%
    summarise(n = n(), x = sum(integron_intI1), .groups = "drop") %>% mutate(dimension = "period"),
  st235 %>% group_by(stratum = continent_derived) %>%
    summarise(n = n(), x = sum(integron_intI1), .groups = "drop") %>% mutate(dimension = "continent")) %>%
  mutate(ci = map2_chr(x, n, ~ prop_row(.x, .y)$ci_text)) %>%
  select(dimension, stratum, n, intI1_positive = x, pct_ci = ci)
write_csv(t27, file.path(OUT, "tables", "table27_st235_integron_by_period_continent.csv"))
say("  ST235 class 1 integron carriage by period: %s",
    paste(sprintf("%s %s", t27$stratum[t27$dimension == "period"],
                  t27$pct_ci[t27$dimension == "period"]), collapse = "; "))
say("  ST235 by continent (n >= 10): %s",
    paste(with(filter(t27, dimension == "continent", n >= 10), sprintf("%s %s", stratum, pct_ci)),
          collapse = "; "))

# ---------------------------------------------------------------------------
# 6. What the acquired-negative genomes carry, and carriage by continent
# ---------------------------------------------------------------------------
# The separation between acquired-positive and acquired-negative genomes is the paper's
# discriminator, so what the few acquired-negative carriers actually hold is worth stating:
# a cassette cluster without an integrase is a remnant, not a working platform.
neg <- d %>% filter(acquired_positive == 0)
neg_el <- iel %>% semi_join(neg, by = "isolate_id")
t34 <- tibble(
  group = c("acquired-positive", "acquired-negative"),
  n_genomes = c(sum(d$acquired_positive == 1), nrow(neg)),
  with_any_element = c(sum(d$integron_any[d$acquired_positive == 1]), sum(neg$integron_any)),
  with_integrase = c(sum(d$integron_with_integrase[d$acquired_positive == 1]),
                     sum(neg$integron_with_integrase)),
  with_intI1 = c(sum(d$integron_intI1[d$acquired_positive == 1]), sum(neg$integron_intI1))) %>%
  mutate(pct_any = round(100 * with_any_element / n_genomes, 1),
         pct_integrase = round(100 * with_integrase / n_genomes, 1),
         pct_intI1 = round(100 * with_intI1 / n_genomes, 1))
neg_types <- neg_el %>% count(type)
say("  acquired-negative genomes: %d of %d (%.1f%%) carry any element, but only %d (%.1f%%) carry an integrase",
    t34$with_any_element[2], t34$n_genomes[2], t34$pct_any[2],
    t34$with_integrase[2], t34$pct_integrase[2])
say("    their elements: %s",
    paste(sprintf("%s %d", neg_types$type, neg_types$n), collapse = ", "))

cont <- d %>% group_by(continent_derived) %>%
  summarise(n = n(), x = sum(integron_intI1), .groups = "drop") %>%
  filter(n >= 30) %>%
  mutate(ci = map2_chr(x, n, ~ prop_row(.x, .y)$ci_text)) %>%
  arrange(desc(x / n))
write_csv(bind_rows(t34 %>% mutate(dimension = "acquired status", stratum = group) %>%
                      select(dimension, stratum, n_genomes, with_any_element, with_integrase,
                             with_intI1, pct_any, pct_integrase, pct_intI1),
                    cont %>% transmute(dimension = "continent", stratum = continent_derived,
                                       n_genomes = n, with_intI1 = x, pct_intI1 = round(100 * x / n, 1))),
          file.path(OUT, "tables", "table34_integron_by_group_and_continent.csv"))
say("  class 1 integron carriage by continent (n >= 30): %s",
    paste(sprintf("%s %s", cont$continent_derived, cont$ci), collapse = "; "))

writeLines(log_lines, LOG)
message("  -> ", LOG)
