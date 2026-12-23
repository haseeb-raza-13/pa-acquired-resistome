#!/usr/bin/env Rscript
# S19 - temporal structure of acquired resistance, and how much of it the data can resolve.
#
# S05 fits one linear year term per outcome over the whole collection. This stage asks
# three narrower questions:
#   1. How many genomes does each year contribute, and how precise is each yearly estimate?
#   2. Is the year effect linear, or does a natural spline fit better?
#   3. Within the well-sampled window (2018-2025) is there a trend, and how much of the
#      change between the start and end of that window is explained by a change in the
#      lineage mix rather than by change within lineages?
#
# Outputs (stats/outputs/tables/):
#   table28_temporal_by_year.csv
#   table29_temporal_spline.csv, plus data/temporal_spline_predictions.csv
#   table30_temporal_windows.csv
#   table31_temporal_sensitivity.csv
#   table32_temporal_decomposition.csv
# Log: stats/outputs/logs/19_temporal_windows.log

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(purrr)
  library(lme4); library(splines)
})

ROOT <- Sys.getenv("PA_PROJECT", ".")
OUT  <- file.path(ROOT, "stats", "outputs")
source(file.path(ROOT, "stats", "R", "helpers.R"))

LOG <- file.path(OUT, "logs", "19_temporal_windows.log")
log_lines <- character(0)
say <- function(...) { s <- sprintf(...); message(s); log_lines <<- c(log_lines, s) }

d <- readRDS(file.path(OUT, "data", "analysis_dataset.rds"))
icl <- read_csv(file.path(OUT, "data", "integrase_class.csv"), show_col_types = FALSE,
                col_types = cols(.default = col_character()))
d$integron_intI1 <- as.integer(d$isolate_id %in% icl$isolate_id[icl$integrase_class == "IntI1"])

OUTCOMES <- c(
  "Any acquired determinant"                    = "acq_any_acquired",
  "Acquired carbapenemase (any)"                = "acq_carbapenemase_any",
  "Acquired metallo-beta-lactamase"             = "acq_carbapenemase_MBL",
  "Acquired aminoglycoside-modifying enzyme"    = "acq_aminoglycoside_modifying",
  "Acquired sulfonamide resistance"             = "acq_sulfonamide",
  ">=3 acquired antimicrobial classes"          = "multiclass_ge3",
  "Fluoroquinolone QRDR mutation (chromosomal)" = "has_fluoroquinolone_QRDR_pos",
  "Class 1 integron (IntI1)"                    = "integron_intI1")
for (v in OUTCOMES) d[[v]] <- as.integer(d[[v]])

say("=== S19: temporal windows")

# ---------------------------------------------------------------------------
# 1. Genomes per year and yearly precision
# ---------------------------------------------------------------------------
yr <- d %>%
  mutate(year = if_else(collection_year_int < 2005, "before 2005",
                        as.character(collection_year_int))) %>%
  group_by(year) %>%
  summarise(n = n(), n_usa = sum(country_std == "United States", na.rm = TRUE),
            across(all_of(unname(OUTCOMES)), sum), .groups = "drop")
by_year <- yr %>%
  pivot_longer(all_of(unname(OUTCOMES)), names_to = "variable", values_to = "x") %>%
  mutate(outcome = names(OUTCOMES)[match(variable, OUTCOMES)]) %>%
  rowwise() %>%
  mutate(ci = list(wilson_ci(x, n))) %>%
  ungroup() %>%
  mutate(percent = round(100 * map_dbl(ci, "est"), 1),
         ci_lower = round(100 * map_dbl(ci, "lo"), 1),
         ci_upper = round(100 * map_dbl(ci, "hi"), 1),
         ci_width = round(ci_upper - ci_lower, 1),
         pct_usa = round(100 * n_usa / n, 1)) %>%
  select(year, n, pct_usa, outcome, positive = x, percent, ci_lower, ci_upper, ci_width)
write_csv(by_year, file.path(OUT, "tables", "table28_temporal_by_year.csv"))

w <- by_year %>% filter(outcome == "Any acquired determinant", year != "before 2005") %>%
  mutate(y = as.integer(year))
say("  genomes per year 2005-2017: %d-%d; 2018-2025: %d-%d; 2026: %d",
    min(w$n[w$y <= 2017]), max(w$n[w$y <= 2017]),
    min(w$n[w$y %in% 2018:2025]), max(w$n[w$y %in% 2018:2025]), w$n[w$y == 2026])
say("  median 95%% CI width, any acquired determinant: 2005-2017 %.1f points; 2018-2025 %.1f points",
    median(w$ci_width[w$y <= 2017]), median(w$ci_width[w$y %in% 2018:2025]))
say("  2018-2025 hold %d of %d genomes (%.1f%%)",
    sum(w$n[w$y %in% 2018:2025]), nrow(d), 100 * sum(w$n[w$y %in% 2018:2025]) / nrow(d))

# ---------------------------------------------------------------------------
# Model frame, as in S05: ST random intercept (STs with <5 genomes pooled), adjusted for
# continent, specimen source and host. Year is centred on 2015.
# ---------------------------------------------------------------------------
ST_MIN <- 5L
frame <- function(x) {
  x %>% mutate(
    year_c       = collection_year_int - 2015,
    continent    = forcats::fct_infreq(factor(continent_derived)),
    source_group = forcats::fct_infreq(factor(source_group)),
    host_group   = forcats::fct_infreq(factor(host_group)),
    country      = factor(country_std),
    st           = factor(if_else(mlst_st_std %in% names(which(table(mlst_st_std) >= ST_MIN)),
                                  mlst_st_std, "Other (rare ST)")))
}
COVARS <- c("continent", "source_group", "host_group")

# Drop covariate levels with no events (or no non-events) for this outcome: they have no
# finite estimate. As in S05 they are removed from this model only.
usable <- function(x, y) {
  keep <- rep(TRUE, nrow(x))
  for (v in COVARS) {
    ev <- tapply(x[[y]], x[[v]], function(z) c(sum(z), sum(1 - z)))
    bad <- names(ev)[vapply(ev, function(e) any(e == 0), logical(1))]
    keep <- keep & !(as.character(x[[v]]) %in% bad)
  }
  droplevels(x[keep, ])
}
# A covariate left with a single level after that step (in 2010-2017, host is all-human once
# the four environmental genomes are dropped) cannot enter the model; it is constant in that
# subset, so leaving it out changes nothing else. Which covariates entered is recorded.
covars_for <- function(x) COVARS[vapply(COVARS, function(v) nlevels(factor(x[[v]])) >= 2, logical(1))]

fit_glmer <- function(f, x) {
  ctl <- function(o) glmerControl(optimizer = o, optCtrl = list(maxfun = 2e5))
  m <- tryCatch(glmer(f, data = x, family = binomial, control = ctl("bobyqa")),
                error = function(e) NULL)
  if (is.null(m) || !is.null(m@optinfo$conv$lme4$messages)) {
    m2 <- tryCatch(glmer(f, data = x, family = binomial, control = ctl("Nelder_Mead")),
                   error = function(e) NULL)
    if (!is.null(m2) && is.null(m2@optinfo$conv$lme4$messages)) m <- m2
  }
  m
}
converged <- function(m) !is.null(m) && is.null(m@optinfo$conv$lme4$messages)

# ---------------------------------------------------------------------------
# 2. Linear vs natural-spline year term (pre-specified in stats/PLAN.md, not run until now)
# ---------------------------------------------------------------------------
# Fitted on 2005-2025: before 2005 there are 48 genomes over 19 years, and 2026 has 13, so
# the spline's boundary knots would otherwise sit on almost no data.
SPL_DF <- 3L
sp <- frame(d %>% filter(collection_year_int >= 2005, collection_year_int <= 2025))
YRS <- 2005:2025
set.seed(2015)
NSIM <- 500L

spline_rows <- list(); pred_rows <- list()
for (i in seq_along(OUTCOMES)) {
  oname <- names(OUTCOMES)[i]; y <- OUTCOMES[[i]]
  x <- usable(sp, y)
  rhs <- paste(covars_for(x), collapse = " + ")
  m_lin <- fit_glmer(as.formula(sprintf("%s ~ year_c + %s + (1 | st)", y, rhs)), x)
  m_spl <- fit_glmer(as.formula(sprintf("%s ~ ns(year_c, df = %d) + %s + (1 | st)", y, SPL_DF, rhs)), x)
  if (is.null(m_lin) || is.null(m_spl)) { say("  %s: spline comparison not fitted", oname); next }
  a <- anova(m_lin, m_spl)
  spline_rows[[oname]] <- tibble(
    outcome = oname, n_obs = nrow(x), aic_linear = round(AIC(m_lin), 1),
    aic_spline = round(AIC(m_spl), 1), lrt_chisq = round(a$Chisq[2], 2), lrt_df = a$Df[2],
    lrt_p = signif(a$`Pr(>Chisq)`[2], 3),
    converged = converged(m_lin) && converged(m_spl))

  # Predicted probability by year, standardised to the observed mix of covariates AND of
  # lineages: every genome in the window is predicted at each year carrying its own
  # covariates and its own fitted lineage intercept, and the predictions are averaged. The
  # curve is therefore on the same scale as the observed yearly proportions it is drawn
  # against. Setting the random effect to zero instead would give the curve for a genome of
  # a median lineage, which in a collection dominated by a few high-carriage lineages sits
  # far below the observed points. Uncertainty is from 500 draws of the fixed effects, so
  # it does not include uncertainty in the lineage intercepts.
  beta <- fixef(m_spl); V <- as.matrix(vcov(m_spl))
  re <- ranef(m_spl)$st[, 1]; names(re) <- rownames(ranef(m_spl)$st)
  b_i <- unname(re[as.character(x$st)]); b_i[is.na(b_i)] <- 0
  draws <- MASS::mvrnorm(NSIM, beta, V)
  tt <- delete.response(terms(m_spl, fixed.only = TRUE))
  pr <- map_dfr(YRS, function(yy) {
    nd <- x; nd$year_c <- yy - 2015
    X <- model.matrix(tt, model.frame(tt, nd, xlev = m_spl@frame %>% lapply(levels) %>% compact()))
    X <- X[, names(beta), drop = FALSE]
    p_hat <- mean(plogis(as.vector(X %*% beta) + b_i))
    p_sim <- colMeans(plogis(X %*% t(draws) + b_i))
    tibble(outcome = oname, year = yy, predicted = p_hat,
           lo = quantile(p_sim, 0.025), hi = quantile(p_sim, 0.975))
  })
  pred_rows[[oname]] <- pr
  say("  %-44s LRT spline vs linear: chi2 = %6.2f, df = %d, p = %.2g; predicted 2018 %.1f%% -> 2025 %.1f%%",
      oname, a$Chisq[2], a$Df[2], a$`Pr(>Chisq)`[2],
      100 * pr$predicted[pr$year == 2018], 100 * pr$predicted[pr$year == 2025])
}
write_csv(bind_rows(spline_rows), file.path(OUT, "tables", "table29_temporal_spline.csv"))
write_csv(bind_rows(pred_rows) %>% mutate(across(c(predicted, lo, hi), ~ round(100 * .x, 2))),
          file.path(OUT, "data", "temporal_spline_predictions.csv"))
writeLines(log_lines, LOG)

# ---------------------------------------------------------------------------
# 3. Window models: 2010-2017 (sparse) and 2018-2025 (well sampled)
# ---------------------------------------------------------------------------
# Year is standardised within each fit for numerical stability and back-transformed, as in
# S05, so every OR reads "per additional calendar year".
year_or <- function(x, y, extra_re = "") {
  x <- usable(x, y)
  if (sum(x[[y]]) < 20) return(NULL)
  s <- sd(x$year_c); x$year_z <- x$year_c / s
  cv <- covars_for(x)
  f <- as.formula(sprintf("%s ~ %s + (1 | st)%s", y, paste(c("year_z", cv), collapse = " + "), extra_re))
  m <- fit_glmer(f, x)
  if (is.null(m)) return(NULL)
  b <- fixef(m)[["year_z"]]; se <- sqrt(vcov(m)["year_z", "year_z"])
  tibble(n_obs = nrow(x), n_positive = sum(x[[y]]), covariates = paste(cv, collapse = "+"),
         or_per_year = exp(b / s), lo = exp((b - 1.96 * se) / s), hi = exp((b + 1.96 * se) / s),
         p = 2 * pnorm(-abs(b / se)), converged = converged(m))
}

WINDOWS <- list("2010-2017" = 2010:2017, "2018-2025" = 2018:2025)
win_rows <- list()
for (wn in names(WINDOWS)) for (i in seq_along(OUTCOMES)) {
  r <- year_or(frame(d %>% filter(collection_year_int %in% WINDOWS[[wn]])), OUTCOMES[[i]])
  if (!is.null(r)) win_rows[[length(win_rows) + 1]] <- mutate(r, window = wn, outcome = names(OUTCOMES)[i])
}
win <- bind_rows(win_rows) %>%
  group_by(window) %>% mutate(q = p.adjust(p, "BH")) %>% ungroup() %>%
  mutate(or_text = sprintf("%.2f (%.2f-%.2f)", or_per_year, lo, hi)) %>%
  select(window, outcome, n_obs, n_positive, covariates, or_per_year, lo, hi, or_text, p, q, converged)
write_csv(win, file.path(OUT, "tables", "table30_temporal_windows.csv"))
for (i in seq_len(nrow(win)))
  say("  %s  %-44s OR/yr %s  q = %.2g%s", win$window[i], win$outcome[i], win$or_text[i], win$q[i],
      if (win$converged[i]) "" else "  [convergence flagged]")
writeLines(log_lines, LOG)

# ---------------------------------------------------------------------------
# 4. Sensitivity of the 2018-2025 trend
# ---------------------------------------------------------------------------
# (a) without the United States, which contributes 48% of the collection and a share that
#     varies between years; (b) with a country random intercept added, so that a change in
#     which countries deposit genomes cannot pass for a trend; (c) leaving out one year at a time.
late <- frame(d %>% filter(collection_year_int %in% 2018:2025))
sens_rows <- list()
for (i in seq_along(OUTCOMES)) {
  y <- OUTCOMES[[i]]; on <- names(OUTCOMES)[i]
  a <- year_or(late %>% filter(country_std != "United States") %>% droplevels(), y)
  b <- year_or(late %>% filter(!is.na(country)), y, " + (1 | country)")
  loo <- map_dfr(2018:2025, function(yy) {
    r <- year_or(late %>% filter(collection_year_int != yy) %>% droplevels(), y)
    if (is.null(r)) NULL else mutate(r, left_out = yy)
  })
  for (nm in c("without United States", "country random intercept")) {
    r <- if (nm == "without United States") a else b
    if (!is.null(r)) sens_rows[[length(sens_rows) + 1]] <- mutate(r, outcome = on, analysis = nm)
  }
  if (nrow(loo)) sens_rows[[length(sens_rows) + 1]] <- tibble(
    outcome = on, analysis = "leave one year out (range)", n_obs = NA, n_positive = NA,
    or_per_year = NA, lo = min(loo$or_per_year), hi = max(loo$or_per_year),
    p = max(loo$p), converged = all(loo$converged))
  say("  sensitivity %-44s noUSA %s | country RE %s | LOYO %.2f-%.2f",
      on,
      if (is.null(a)) "n/a" else sprintf("%.2f (%.2f-%.2f)", a$or_per_year, a$lo, a$hi),
      if (is.null(b)) "n/a" else sprintf("%.2f (%.2f-%.2f)", b$or_per_year, b$lo, b$hi),
      min(loo$or_per_year), max(loo$or_per_year))
}
write_csv(bind_rows(sens_rows) %>% select(outcome, analysis, everything()),
          file.path(OUT, "tables", "table31_temporal_sensitivity.csv"))
writeLines(log_lines, LOG)

# ---------------------------------------------------------------------------
# 5. Lineage-mix versus within-lineage change, 2018-2020 against 2023-2025
# ---------------------------------------------------------------------------
# Kitagawa decomposition of the crude change in prevalence:
#   change = sum_j (w2j - w1j) * (p1j + p2j) / 2     lineage mix (composition)
#          + sum_j (p2j - p1j) * (w1j + w2j) / 2     within lineage
# where w is the share of genomes in lineage j and p its prevalence. Lineages with at least
# 10 genomes in both periods are kept separate; all others are pooled, so every lineage has
# a prevalence in both periods. Three-year blocks rather than single years keep each
# lineage-period cell large enough to estimate. 95% intervals from 1,000 bootstrap
# resamples of genomes within each period.
EARLY <- 2018:2020; LATE <- 2023:2025
dd <- d %>% filter(collection_year_int %in% c(EARLY, LATE)) %>%
  mutate(period = if_else(collection_year_int %in% EARLY, "early", "late"))
keep_st <- dd %>% count(mlst_st_std, period) %>%
  pivot_wider(names_from = period, values_from = n, values_fill = 0) %>%
  filter(early >= 10, late >= 10, mlst_st_std != "Unknown") %>% pull(mlst_st_std)
dd <- dd %>% mutate(lineage = if_else(mlst_st_std %in% keep_st, mlst_st_std, "pooled"))

kitagawa <- function(x, y) {
  g <- x %>% group_by(period, lineage) %>% summarise(n = n(), p = mean(.data[[y]]), .groups = "drop") %>%
    group_by(period) %>% mutate(w = n / sum(n)) %>% ungroup() %>%
    select(-n) %>% pivot_wider(names_from = period, values_from = c(p, w), values_fill = 0)
  c(crude = sum(g$w_late * g$p_late) - sum(g$w_early * g$p_early),
    composition = sum((g$w_late - g$w_early) * (g$p_early + g$p_late) / 2),
    within = sum((g$p_late - g$p_early) * (g$w_early + g$w_late) / 2))
}
set.seed(2018)
idx_e <- which(dd$period == "early"); idx_l <- which(dd$period == "late")
dec_rows <- list()
for (i in seq_along(OUTCOMES)) {
  y <- OUTCOMES[[i]]
  est <- kitagawa(dd, y)
  bs <- replicate(1000, kitagawa(dd[c(sample(idx_e, replace = TRUE), sample(idx_l, replace = TRUE)), ], y))
  ci <- apply(bs, 1, quantile, c(0.025, 0.975))
  dec_rows[[i]] <- tibble(
    outcome = names(OUTCOMES)[i],
    crude_change = 100 * est[["crude"]], crude_lo = 100 * ci[1, "crude"], crude_hi = 100 * ci[2, "crude"],
    composition = 100 * est[["composition"]], composition_lo = 100 * ci[1, "composition"],
    composition_hi = 100 * ci[2, "composition"],
    within_lineage = 100 * est[["within"]], within_lo = 100 * ci[1, "within"], within_hi = 100 * ci[2, "within"],
    pct_of_change_from_composition = 100 * est[["composition"]] / est[["crude"]])
  r <- dec_rows[[i]]
  say("  decomposition %-44s crude %+.1f pts (%.1f to %.1f): lineage mix %+.1f (%.1f to %.1f), within lineage %+.1f (%.1f to %.1f)",
      r$outcome, r$crude_change, r$crude_lo, r$crude_hi, r$composition, r$composition_lo,
      r$composition_hi, r$within_lineage, r$within_lo, r$within_hi)
}
dec <- bind_rows(dec_rows) %>% mutate(across(where(is.double), ~ round(.x, 2)),
                                      n_early = length(idx_e), n_late = length(idx_l),
                                      n_lineages_kept = length(keep_st))
write_csv(dec, file.path(OUT, "tables", "table32_temporal_decomposition.csv"))
say("  decomposition: %d genomes 2018-2020, %d genomes 2023-2025, %d lineages kept separate",
    length(idx_e), length(idx_l), length(keep_st))

# Which lineages changed share most between the two periods
shift <- dd %>% count(period, lineage) %>% group_by(period) %>% mutate(w = 100 * n / sum(n)) %>%
  select(-n) %>% pivot_wider(names_from = period, values_from = w, values_fill = 0) %>%
  mutate(change = late - early) %>% arrange(desc(abs(change)))
say("  largest lineage-share shifts (percentage points): %s",
    paste(sprintf("%s %+.1f", head(shift$lineage, 6), head(shift$change, 6)), collapse = "; "))
writeLines(log_lines, LOG)
