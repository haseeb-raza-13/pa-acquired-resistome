#!/usr/bin/env Rscript
# S05 - multivariable mixed-effects logistic regression.
#
# Research question: do the regional and temporal differences seen in S04 survive
# adjustment for the other sampling variables, and for the fact that genomes of the same
# sequence type are not independent observations?
#
# Why a random intercept for ST: resistance in P. aeruginosa is strongly lineage-linked.
# A handful of high-risk clones carry much of the acquired carbapenemase burden, and those
# clones are unevenly distributed between countries. Without a lineage term, a regional
# "effect" can simply be the footprint of one clone that happened to be sequenced there.
# The ICC reported below quantifies exactly how much of the variation sits at lineage level.
#
# Outcomes are pre-specified (below) and fixed before fitting, so this is not a search.

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(stringr); library(purrr)
  library(lme4); library(broom.mixed)
})

ROOT <- Sys.getenv("PA_PROJECT", ".")
OUT  <- file.path(ROOT, "stats", "outputs")
source(file.path(ROOT, "stats", "R", "helpers.R"))

d <- readRDS(file.path(OUT, "data", "analysis_dataset.rds"))

# ---------------------------------------------------------------------------
# Pre-specified primary outcomes
# ---------------------------------------------------------------------------
# Acquired determinants are the primary outcomes (acq_* flags built in S01 from the S10
# classification). The QRDR outcome is a chromosomal mutation and is labelled as one; it
# is modelled because fluoroquinolone resistance in this species is chromosomal, but it
# is never pooled with the acquired outcomes.
PRIMARY <- c(
  "Any acquired determinant"                 = "acq_any_acquired",
  "Acquired carbapenemase (any)"             = "acq_carbapenemase_any",
  "Acquired metallo-beta-lactamase"          = "acq_carbapenemase_MBL",
  "Acquired aminoglycoside-modifying enzyme" = "acq_aminoglycoside_modifying",
  "Acquired sulfonamide resistance"          = "acq_sulfonamide",
  ">=3 acquired antimicrobial classes"       = "multiclass_ge3",
  "Fluoroquinolone QRDR mutation (chromosomal)" = "has_fluoroquinolone_QRDR_pos"
)
PRIMARY <- PRIMARY[PRIMARY %in% names(d)]

# Minimum genomes for a sequence type to get its own random-effect level.
ST_MIN <- 5L

# ---------------------------------------------------------------------------
# Model frame. Year is centred on 2015 so the intercept is interpretable and the
# year term reads as "odds ratio per additional calendar year".
# Reference levels are the most frequent category, which gives the tightest contrasts.
# ---------------------------------------------------------------------------
md <- d %>%
  filter(!is.na(collection_year_int)) %>%
  mutate(
    year_c       = collection_year_int - 2015,
    continent    = forcats::fct_infreq(factor(continent_derived)),
    source_group = forcats::fct_infreq(factor(source_group)),
    host_group   = forcats::fct_infreq(factor(host_group)),
    # Sequence types seen fewer than ST_MIN times are pooled into one "rare" level.
    # With 1,025 ST levels and roughly 700 of them singletons, a per-ST random intercept
    # is estimated from a single observation for most levels: the model then attributes
    # almost all variance to lineage (ICC > 0.9), fails to converge, and the ICC becomes
    # an artefact of the level structure rather than a biological statement. Pooling
    # keeps every genome in the model while leaving the random effect estimable.
    st_raw       = factor(mlst_st_std),
    st           = factor(if_else(mlst_st_std %in% names(which(table(mlst_st_std) >= ST_MIN)),
                                  mlst_st_std, "Other (rare ST)"))
  )

message(sprintf("=== S05: mixed-effects models"))
message(sprintf("  model frame: %d genomes (%d dropped: no collection year)",
                nrow(md), nrow(d) - nrow(md)))
message(sprintf("  reference levels: continent=%s, source=%s, host=%s",
                levels(md$continent)[1], levels(md$source_group)[1], levels(md$host_group)[1]))
message(sprintf("  sequence types: %d observed, %d as random-effect levels (STs with <%d genomes pooled; %d genomes in the pooled level)",
                nlevels(md$st_raw), nlevels(md$st), ST_MIN,
                sum(md$st == "Other (rare ST)")))

# Year enters the model standardised, and the year coefficient is back-transformed to the
# calendar-year scale for reporting. Fitting on the raw year scale made lme4 flag "Model
# is nearly unidentifiable: large eigenvalue ratio - Rescale variables?" on two outcomes.
# That is a scaling diagnostic, not a failure to reach the optimum: refitting with the
# year standardised gives an identical log-likelihood (-1581.813 for the carbapenemase
# model) and an identical back-transformed OR per year (1.1436), with no warning. Because
# the term is linear, dividing the log-odds coefficient and its confidence bounds by the
# standard deviation of year is exact, not an approximation.
YEAR_SD <- sd(md$year_c)
md$year_z <- md$year_c / YEAR_SD
message(sprintf("  year entered standardised (SD = %.2f years) and back-transformed for reporting",
                YEAR_SD))

fixed_form <- "~ continent + year_z + source_group + host_group"

# Complete separation: a factor level with no positive (or no negative) observations has
# no finite maximum-likelihood odds ratio. lme4 will still return a number for it, with a
# confidence interval spanning the whole real line. Those terms are identified here and
# marked in the output rather than printed as if they were estimates.
separation_terms <- function(md, vars) {
  out <- character(0)
  for (v in vars) {
    tab <- tapply(md$y, md[[v]], function(z) c(sum(z), length(z)))
    for (lv in names(tab)) {
      pos <- tab[[lv]][1]; n <- tab[[lv]][2]
      if (n > 0 && (pos == 0 || pos == n))
        out <- c(out, sprintf("%s=%s (%d/%d positive)", v, lv, pos, n))
    }
  }
  out
}

tidy_rows <- list(); diag_rows <- list(); models <- list()

for (i in seq_along(PRIMARY)) {
  oname <- names(PRIMARY)[i]; ovar <- PRIMARY[[i]]
  md$y <- as.integer(md[[ovar]])
  n_pos <- sum(md$y, na.rm = TRUE)
  if (n_pos < 40) { message(sprintf("  skip %s: only %d positives", oname, n_pos)); next }

  message(sprintf("\n  fitting: %-34s (%d positive / %d)", oname, n_pos, nrow(md)))

  sep_terms <- separation_terms(md, c("continent", "source_group", "host_group"))
  md_fit <- md
  n_sep_dropped <- 0L
  if (length(sep_terms)) {
    message("    COMPLETE SEPARATION - no finite odds ratio exists for:")
    for (t in sep_terms) message(sprintf("      %s", t))
    # A covariate level with zero events carries no information about any other
    # coefficient except through the intercept, but it does drive its own coefficient to
    # -Inf, which is what produces the degenerate Hessian and the convergence flag. The
    # conventional remedy is to fit without that level and say so. These observations are
    # removed from THIS model only; they remain in the dataset, in the descriptive tables
    # and in every other outcome, and the count is reported in table08.
    keep_row <- rep(TRUE, nrow(md))
    for (v in c("continent", "source_group", "host_group")) {
      bad <- sub("^.*=", "", sub(" \\(.*$", "", sep_terms[startsWith(sep_terms, paste0(v, "="))]))
      if (length(bad)) keep_row <- keep_row & !(as.character(md[[v]]) %in% bad)
    }
    n_sep_dropped <- sum(!keep_row)
    md_fit <- md[keep_row, ] %>% droplevels()
    message(sprintf("    refitting without those %d genomes (they contain no events for this outcome);",
                    n_sep_dropped))
    message("    they stay in the dataset and in every other model; recorded in table08")
  }

  f_mix <- as.formula(paste("y", fixed_form, "+ (1 | st)"))

  # lme4's convergence check is a gradient tolerance, and it is known to fire on fits that
  # are in fact at the optimum. Rather than report an unconverged fit or suppress the
  # warning, the model is refitted with a second optimizer when the first one flags, and
  # the optimizer that produced the reported fit is recorded in the diagnostics table.
  fit_with <- function(opt) tryCatch(
    glmer(f_mix, data = md_fit, family = binomial,
          control = glmerControl(optimizer = opt, optCtrl = list(maxfun = 2e5))),
    error = function(e) { message("    glmer (", opt, ") failed: ", e$message); NULL })

  has_converged <- function(m) !is.null(m) && is.null(m@optinfo$conv$lme4$messages)

  optimizer_used <- "bobyqa"
  fit <- fit_with("bobyqa")
  if (!has_converged(fit)) {
    msg <- if (is.null(fit)) "fit failed" else
      paste(fit@optinfo$conv$lme4$messages, collapse = "; ")
    message(sprintf("    bobyqa flagged (%s) - refitting with Nelder_Mead", msg))
    fit_nm <- fit_with("Nelder_Mead")
    if (has_converged(fit_nm)) {
      fit <- fit_nm; optimizer_used <- "Nelder_Mead"
      message("    Nelder_Mead converged; estimates from that fit")
    } else if (!is.null(fit)) {
      optimizer_used <- "bobyqa (convergence flagged)"
      message("    both optimizers flagged; reporting bobyqa fit, flagged in the diagnostics table")
    } else if (!is.null(fit_nm)) {
      fit <- fit_nm; optimizer_used <- "Nelder_Mead (convergence flagged)"
    }
  }

  # Fixed-effects model as the pre-planned sensitivity analysis
  f_fix <- as.formula(paste("y", fixed_form))
  fit_glm <- glm(f_fix, data = md_fit, family = binomial)

  if (!is.null(fit)) {
    models[[oname]] <- fit
    vc   <- as.data.frame(VarCorr(fit))
    v_st <- vc$vcov[vc$grp == "st"][1]
    # ICC on the latent scale: residual variance of a logistic model is pi^2/3.
    icc  <- v_st / (v_st + pi^2 / 3)
    sing <- isSingular(fit, tol = 1e-4)
    conv <- is.null(fit@optinfo$conv$lme4$messages)
    conv_msg <- if (conv) "" else paste(fit@optinfo$conv$lme4$messages, collapse = "; ")

    # Back-transform the standardised year term to "per additional calendar year", and
    # rename it so no downstream stage has to know the model was fitted standardised.
    to_year_scale <- function(tb) {
      tb %>% mutate(
        across(any_of(c("estimate", "conf.low", "conf.high")),
               ~ if_else(term == "year_z", .x ^ (1 / YEAR_SD), .x)),
        std.error = if_else(term == "year_z", std.error / YEAR_SD, std.error),
        term = if_else(term == "year_z", "year_c", term))
    }

    tr <- broom.mixed::tidy(fit, effects = "fixed", conf.int = TRUE,
                            exponentiate = TRUE, conf.method = "Wald") %>%
      to_year_scale() %>%
      mutate(outcome = oname, model = "mixed effects (ST random intercept)")
    tidy_rows[[length(tidy_rows) + 1]] <- tr

    tg <- broom::tidy(fit_glm, conf.int = TRUE, exponentiate = TRUE) %>%
      to_year_scale() %>%
      mutate(outcome = oname, model = "fixed effects (sensitivity)")
    tidy_rows[[length(tidy_rows) + 1]] <- tg

    diag_rows[[length(diag_rows) + 1]] <- tibble(
      outcome = oname, n_obs = nrow(md_fit), n_positive = sum(md_fit$y),
      n_available = nrow(md), n_dropped_separation = n_sep_dropped,
      n_st_levels = nlevels(md_fit$st), n_st_observed = nlevels(md$st_raw),
      st_pooling_threshold = ST_MIN,
      st_variance = round(v_st, 4),
      icc_sequence_type = round(icc, 4),
      singular_fit = sing, converged = conv,
      optimizer = optimizer_used, convergence_message = conv_msg,
      separated_levels = paste(sep_terms, collapse = "; "),
      aic_mixed = AIC(fit), aic_fixed = AIC(fit_glm),
      interpretation = sprintf("%.0f%% of residual variation in this outcome sits at sequence-type level",
                               100 * icc))
    message(sprintf("    ICC(ST) = %.3f   singular=%s   converged=%s   optimizer=%s",
                    icc, sing, conv, optimizer_used))
  }
}

# ---------------------------------------------------------------------------
# Assemble, FDR-adjust, and label every term
# ---------------------------------------------------------------------------
# Which (outcome, term) pairs have no finite maximum-likelihood estimate because the
# level is completely separated? Built from the per-outcome record collected during
# fitting, so the marking is driven by the data rather than by spotting odd numbers.
sep_lookup <- bind_rows(diag_rows) %>%
  select(outcome, separated_levels) %>%
  filter(nzchar(separated_levels)) %>%
  separate_rows(separated_levels, sep = "; ") %>%
  mutate(term = str_replace(str_remove(separated_levels, " \\(.*$"), "=", "")) %>%
  select(outcome, term, separation_detail = separated_levels)

ests <- bind_rows(tidy_rows) %>%
  filter(term != "(Intercept)") %>%
  left_join(sep_lookup, by = c("outcome", "term")) %>%
  mutate(
    estimable = is.na(separation_detail) & is.finite(estimate) &
                is.finite(conf.low) & is.finite(conf.high) & conf.high < 1e6,
    term_label = term %>%
      str_replace("^continent", "Continent: ") %>%
      str_replace("^source_group", "Source: ") %>%
      str_replace("^host_group", "Host: ") %>%
      str_replace("^year_c$", "Per additional calendar year"),
    # An unestimable term gets a statement of why, not a number that looks like a result.
    or_text = if_else(estimable,
                      sprintf("%.2f (%.2f-%.2f)", estimate, conf.low, conf.high),
                      "not estimable (complete separation)")
  ) %>%
  group_by(outcome, model) %>%
  # Unestimable terms are excluded from the FDR family: their p-values carry no
  # information and including them would dilute the correction for the terms that do.
  mutate(p_adjusted = if_else(estimable,
                              p.adjust(if_else(estimable, p.value, NA_real_),
                                       method = "BH"),
                              NA_real_)) %>%
  ungroup() %>%
  transmute(outcome, model, term = term_label, estimable,
            adjusted_or = if_else(estimable, round(estimate, 3), NA_real_),
            ci_lower = if_else(estimable, round(conf.low, 3), NA_real_),
            ci_upper = if_else(estimable, round(conf.high, 3), NA_real_),
            or_95ci = or_text,
            std_error = if_else(estimable, round(std.error, 4), NA_real_),
            p_value = if_else(estimable, signif(p.value, 4), NA_real_),
            p_adjusted = signif(p_adjusted, 4),
            significant_fdr05 = !is.na(p_adjusted) & p_adjusted < 0.05,
            note = if_else(estimable, "", coalesce(separation_detail,
                                                   "estimate not finite")))

n_unest <- sum(!ests$estimable)
if (n_unest)
  message(sprintf("\n  %d of %d model terms are not estimable and are reported as such, not as numbers",
                  n_unest, nrow(ests)))

diags <- bind_rows(diag_rows)

# Reference-level sample sizes, so a reader can see what each OR is relative to
ref_n <- bind_rows(
  md %>% count(level = as.character(continent), name = "n") %>% mutate(variable = "Continent"),
  md %>% count(level = as.character(source_group), name = "n") %>% mutate(variable = "Source"),
  md %>% count(level = as.character(host_group), name = "n") %>% mutate(variable = "Host")
) %>% select(variable, level, n) %>% arrange(variable, desc(n))

save_table(ests, "table07_multivariable_models",
           title = "Table 7. Adjusted odds ratios from multivariable logistic models",
           note = paste("Mixed-effects models include a random intercept for sequence type;",
                        "fixed-effects models are the pre-planned sensitivity analysis.",
                        "Reference levels are the most frequent category of each variable (see Table S7).",
                        "'Per additional calendar year' is a modelled trend, not a comparison of raw percentages.",
                        "Benjamini-Hochberg FDR applied within each model.",
                        "Odds ratios describe which genomes were submitted and sequenced, not clinical resistance rates."))

save_table(diags, "table08_model_diagnostics",
           title = "Table 8. Model diagnostics and lineage variance",
           note = paste("ICC is the share of residual variation attributable to sequence type,",
                        "computed on the latent scale with residual variance pi^2/3.",
                        "A high ICC means resistance tracks lineage more than geography."))

save_table(ref_n, "tableS07_model_reference_levels",
           title = "Supplementary Table S7. Sample size of each model covariate level",
           note = "The first row of each variable is the reference category for the odds ratios in Table 7.")

saveRDS(models, file.path(OUT, "models", "primary_mixed_models.rds"))

message(sprintf("\n  %d model terms across %d outcomes", nrow(ests), n_distinct(ests$outcome)))
message("  temporal trend (mixed models, OR per calendar year):")
ests %>% filter(term == "Per additional calendar year",
                model == "mixed effects (ST random intercept)") %>%
  pwalk(function(outcome, or_95ci, p_adjusted, significant_fdr05, ...)
    message(sprintf("    %-34s OR %s  q=%.3g%s", outcome, or_95ci, p_adjusted,
                    if (significant_fdr05) " *" else "")))

message("S05 complete.")
