# Statistical helpers shared across the analysis stage.
#
# The guiding rule: a number is never reported without its denominator, its uncertainty,
# and (where a test was run) the reason that test was chosen.

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
})

# ---------------------------------------------------------------------------
# Proportions with Wilson confidence intervals.
# Wilson rather than Wald: Wald intervals are badly behaved near 0% and 100%, which is
# exactly where many AMR determinants sit.
# ---------------------------------------------------------------------------
wilson_ci <- function(x, n, conf = 0.95) {
  if (n == 0) return(c(est = NA_real_, lo = NA_real_, hi = NA_real_))
  z  <- stats::qnorm(1 - (1 - conf) / 2)
  p  <- x / n
  d  <- 1 + z^2 / n
  c(est = p,
    lo = max(0, (p + z^2 / (2 * n) - z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2))) / d),
    hi = min(1, (p + z^2 / (2 * n) + z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2))) / d))
}

prop_row <- function(x, n, label = NULL, digits = 1) {
  ci <- wilson_ci(x, n)
  tibble(
    label = label %||% NA_character_,
    n_positive = x, n_total = n,
    percent = round(100 * ci[["est"]], digits),
    ci_lower = round(100 * ci[["lo"]], digits),
    ci_upper = round(100 * ci[["hi"]], digits),
    ci_text = sprintf("%.1f (%.1f-%.1f)", 100 * ci[["est"]], 100 * ci[["lo"]], 100 * ci[["hi"]])
  )
}

`%||%` <- function(a, b) if (is.null(a)) b else a

# ---------------------------------------------------------------------------
# Contingency testing with the assumption check made explicit.
#
# chi-square is valid when expected counts are large enough; Fisher's exact is used when
# they are not. The returned row records which was used AND why, so a reader can see the
# decision rather than trust it.
# ---------------------------------------------------------------------------
test_contingency <- function(tab, min_expected = 5, workspace = 2e7) {
  tab <- as.matrix(tab)
  if (any(dim(tab) < 2) || sum(tab) == 0) {
    return(tibble(test = "not testable", reason = "table has an empty margin",
                  statistic = NA_real_, df = NA_real_, p_value = NA_real_,
                  effect_size = NA_real_, effect_name = NA_character_, n = sum(tab)))
  }

  exp_counts <- suppressWarnings(stats::chisq.test(tab)$expected)
  min_exp    <- min(exp_counts)
  prop_small <- mean(exp_counts < min_expected)

  # Cramer's V for tables larger than 2x2; odds ratio is added separately for 2x2.
  cramers_v <- function(tb) {
    chi <- suppressWarnings(stats::chisq.test(tb, correct = FALSE)$statistic)
    n <- sum(tb)
    sqrt(as.numeric(chi) / (n * (min(dim(tb)) - 1)))
  }

  if (min_exp >= min_expected) {
    ct <- suppressWarnings(stats::chisq.test(tab, correct = FALSE))
    tibble(test = "Chi-square",
           reason = sprintf("all expected counts >= %g (min %.1f)", min_expected, min_exp),
           statistic = as.numeric(ct$statistic), df = as.numeric(ct$parameter),
           p_value = ct$p.value,
           effect_size = cramers_v(tab), effect_name = "Cramers V", n = sum(tab))
  } else {
    # Exact where the table is small enough; otherwise Monte Carlo, which is still exact
    # in expectation and avoids the workspace blow-up on large sparse tables.
    ft <- tryCatch(stats::fisher.test(tab, workspace = workspace),
                   error = function(e) stats::fisher.test(tab, simulate.p.value = TRUE, B = 1e5))
    tibble(test = if (isTRUE(grepl("simulated", ft$method))) "Fisher exact (Monte Carlo)" else "Fisher exact",
           reason = sprintf("%.0f%% of expected counts < %g (min %.2f)",
                            100 * prop_small, min_expected, min_exp),
           statistic = NA_real_, df = NA_real_, p_value = ft$p.value,
           effect_size = cramers_v(tab), effect_name = "Cramers V", n = sum(tab))
  }
}

# Odds ratio with CI for a 2x2 table, Haldane-Anscombe corrected when a cell is zero
# (otherwise the OR is undefined and the comparison silently disappears).
odds_ratio_2x2 <- function(tab) {
  tab <- as.matrix(tab)
  if (!all(dim(tab) == 2)) return(tibble(or = NA_real_, or_lo = NA_real_, or_hi = NA_real_,
                                         or_text = NA_character_, zero_cell = NA))
  zero <- any(tab == 0)
  m <- if (zero) tab + 0.5 else tab
  or <- (m[1, 1] * m[2, 2]) / (m[1, 2] * m[2, 1])
  se <- sqrt(sum(1 / m))
  lo <- exp(log(or) - 1.96 * se); hi <- exp(log(or) + 1.96 * se)
  tibble(or = or, or_lo = lo, or_hi = hi,
         or_text = sprintf("%.2f (%.2f-%.2f)", or, lo, hi),
         zero_cell = zero)
}

# ---------------------------------------------------------------------------
# Multiple testing. Applied within families, never across the whole study at once:
# a family is one AMR outcome tested across the levels of one explanatory factor.
# ---------------------------------------------------------------------------
add_fdr <- function(df, p_col = "p_value", family_cols = c("outcome", "factor")) {
  df %>%
    group_by(across(all_of(family_cols))) %>%
    mutate(p_adjusted = stats::p.adjust(.data[[p_col]], method = "BH"),
           n_in_family = sum(!is.na(.data[[p_col]]))) %>%
    ungroup() %>%
    mutate(significant_fdr05 = !is.na(p_adjusted) & p_adjusted < 0.05)
}

# ---------------------------------------------------------------------------
# Distribution check, so the choice between median [IQR] and mean (SD) is made on
# evidence and recorded rather than assumed.
# ---------------------------------------------------------------------------
describe_continuous <- function(x, name, skew_cut = 0.5) {
  x <- x[!is.na(x)]
  if (!length(x)) return(tibble(variable = name, n = 0))
  m <- mean(x); s <- stats::sd(x)
  skew <- mean((x - m)^3) / s^3
  # Shapiro-Wilk is capped at 5000 observations, so test a random subsample when larger.
  sw_p <- if (length(x) >= 3) {
    xs <- if (length(x) > 5000) sample(x, 5000) else x
    tryCatch(stats::shapiro.test(xs)$p.value, error = function(e) NA_real_)
  } else NA_real_
  skewed <- abs(skew) > skew_cut || (!is.na(sw_p) && sw_p < 0.05)
  tibble(
    variable = name, n = length(x),
    median = stats::median(x), q1 = stats::quantile(x, .25), q3 = stats::quantile(x, .75),
    mean = m, sd = s, min = min(x), max = max(x),
    skewness = round(skew, 3), shapiro_p = sw_p,
    distribution = if (skewed) "skewed" else "approximately normal",
    summary_used = if (skewed) "median [IQR]" else "mean (SD)",
    summary_text = if (skewed)
      sprintf("%.2f [%.2f-%.2f]", stats::median(x), stats::quantile(x, .25), stats::quantile(x, .75))
    else sprintf("%.2f (%.2f)", m, s)
  )
}

# ---------------------------------------------------------------------------
# Missing values are made explicit, never dropped. Every categorical variable keeps a
# "Not recorded" level so that row totals stay constant through every table.
# ---------------------------------------------------------------------------
NOT_RECORDED <- "Not recorded"

explicit_missing <- function(x, label = NOT_RECORDED) {
  x <- as.character(x)
  x[is.na(x) | trimws(x) == "" | x %in% c("NA", "NULL", "unknown", "Unknown")] <- label
  x
}

missingness_table <- function(df, vars = names(df)) {
  purrr::map_dfr(vars, function(v) {
    x <- df[[v]]
    miss <- is.na(x) | (is.character(x) & trimws(as.character(x)) %in%
                          c("", "NA", "NULL", NOT_RECORDED))
    tibble(variable = v, n_total = nrow(df), n_missing = sum(miss),
           pct_missing = round(100 * mean(miss), 2),
           class = paste(class(x), collapse = "/"))
  }) %>% arrange(desc(pct_missing))
}

# ---------------------------------------------------------------------------
# Sample-size gating for country-level comparison, as agreed:
#   n >= 30 compared, 10-29 shown but flagged, < 10 insufficient, 0 = no genomes.
# ---------------------------------------------------------------------------
N_COMPARE <- 30L
N_SHOW    <- 10L

sample_size_class <- function(n) {
  dplyr::case_when(
    is.na(n) | n == 0 ~ "No genomes submitted",
    n < N_SHOW        ~ "Insufficient data (n<10)",
    n < N_COMPARE     ~ "Small sample (n=10-29)",
    TRUE              ~ "Estimate shown (n>=30)"
  )
}

SAMPLE_CLASS_LEVELS <- c("Estimate shown (n>=30)", "Small sample (n=10-29)",
                         "Insufficient data (n<10)", "No genomes submitted")

# ---------------------------------------------------------------------------
# Table export: CSV + XLSX sheet + formatted DOCX, from one call.
# ---------------------------------------------------------------------------
TAB_DIR <- Sys.getenv("PA_TAB_DIR", unset = "outputs/tables")

save_table <- function(df, name, title = NULL, note = NULL, dir = TAB_DIR) {
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  readr::write_csv(df, file.path(dir, paste0(name, ".csv")))
  if (requireNamespace("writexl", quietly = TRUE)) {
    writexl::write_xlsx(df, file.path(dir, paste0(name, ".xlsx")))
  }
  if (requireNamespace("flextable", quietly = TRUE) &&
      requireNamespace("officer", quietly = TRUE)) {
    ft <- flextable::flextable(df)
    ft <- flextable::autofit(ft)
    ft <- flextable::fontsize(ft, size = 8, part = "all")
    ft <- flextable::theme_booktabs(ft)
    if (!is.null(title)) ft <- flextable::set_caption(ft, title)
    if (!is.null(note))  ft <- flextable::add_footer_lines(ft, note)
    doc <- officer::read_docx()
    doc <- flextable::body_add_flextable(doc, ft)
    print(doc, target = file.path(dir, paste0(name, ".docx")))
  }
  message(sprintf("  table %-34s %d rows", name, nrow(df)))
  invisible(df)
}
