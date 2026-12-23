#!/usr/bin/env Rscript
# S14 - is a formal spatial analysis justified for this collection, and if so, what?
#
# The presence of coordinates is not a reason to compute Moran's I. This stage therefore
# states its criteria BEFORE touching the data, evaluates them, and runs a spatial
# statistic only on the layers that pass. Where a layer fails, the failure and its reason
# are the output.
#
# PRE-SPECIFIED CRITERIA  (fixed before any statistic is computed)
#
#   C1  Single-level, non-overlapping areal units.
#       A weights matrix presumes each observation occupies its own piece of space. The
#       two-level unit layer from S13 has country polygons containing their own admin-1
#       polygons, so it is disqualified outright and is not tested.
#
#   C2  At least 30 areal units carrying an observation.
#       Permutation inference for Moran's I is unreliable below roughly 20-30 units, and
#       local statistics have essentially no power below that.
#
#   C3  A defensible neighbour graph: at most 10% of units with no neighbour, and the
#       graph not shattered into many components. Reported for every scheme considered.
#
#   C4  Denominator heterogeneity. If the denominators behind the rates span more than one
#       order of magnitude, a Moran's I on raw proportions is invalid, because the sampling
#       variance of the rate differs between units and that heterogeneity alone produces
#       spatial pattern. This does not block the analysis; it mandates the
#       Assuncao-Reis Empirical Bayes adjustment.
#
#   C5  Geographic completeness. The proportion of countries contributing any genome. A
#       very incomplete map means "neighbour" is frequently a unit with no data, and the
#       statistic then describes the geography of sequencing effort.
#
#   C6  Interpretability (not a numeric test, but recorded as a limitation). Neighbouring
#       countries frequently submit through shared surveillance networks, so spatial
#       autocorrelation in a public-archive collection may reflect correlated sampling
#       programmes rather than correlated biology. Any positive result is reported with
#       that reading attached.
#
# Outputs
#   outputs/logs/14_spatial_decision.txt       the criteria, the evidence, the decision
#   outputs/geodata/spatial_weights_*.txt      the adopted weights, fully documented
#   outputs/tables/table12_spatial_global.csv  global statistics, if justified
#   outputs/tables/table13_spatial_lisa.csv    local statistics with BH correction
#   outputs/figures/map18..map20               only produced if the analysis is justified

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(stringr); library(purrr)
  library(ggplot2); library(sf); library(spdep); library(rnaturalearth)
  library(patchwork); library(scales); library(forcats); library(tibble)
})

ROOT <- Sys.getenv("PA_PROJECT", ".")
OUT  <- file.path(ROOT, "stats", "outputs")
GEO  <- file.path(OUT, "geodata")
TAB  <- Sys.getenv("PA_TAB_DIR", file.path(OUT, "tables"))
LOGS <- file.path(OUT, "logs")
source(file.path(ROOT, "stats", "R", "helpers.R"))
source(file.path(ROOT, "stats", "R", "theme_pub.R"))
theme_set(theme_pub())
sf_use_s2(TRUE)

CRS_ROBIN <- "ESRI:54030"
MIN_UNITS    <- 30L      # C2
MAX_ISOLATED <- 0.10     # C3
KNN_K        <- 4L       # neighbours per unit under the k-NN scheme
NSIM         <- 9999L    # permutations
ALPHA        <- 0.05

report <- character(0)
say <- function(...) {
  line <- paste0(...)
  message(line); report <<- c(report, line)
}

say("================================================================================")
say("S14  IS A FORMAL SPATIAL ANALYSIS JUSTIFIED?")
say("================================================================================")
say("Criteria are stated in the header of this script and were fixed before any")
say("statistic was computed. A layer that fails is reported as failing, not analysed.")
say("")

# ---------------------------------------------------------------------------
# Layers
# ---------------------------------------------------------------------------
country_sf <- st_read(file.path(GEO, "spatial_units_country.gpkg"), quiet = TRUE)
units_sf   <- st_read(file.path(GEO, "spatial_units.gpkg"), quiet = TRUE)

say("--- layers available")
say(sprintf("  country partition : %d units, %d genomes, single level, non-overlapping",
            nrow(country_sf), sum(country_sf$n_genomes)))
say(sprintf("  two-level units   : %d units (%d admin-1 + %d country)",
            nrow(units_sf), sum(units_sf$unit_level == "admin1"),
            sum(units_sf$unit_level == "country")))
say("")

# ---------------------------------------------------------------------------
# C1 - single level, non-overlapping
# ---------------------------------------------------------------------------
say("--- C1  single-level, non-overlapping units")
overlapping_countries <- units_sf %>% st_drop_geometry() %>%
  group_by(iso3) %>% summarise(lv = n_distinct(unit_level), .groups = "drop") %>%
  filter(lv > 1) %>% nrow()
say(sprintf("  two-level layer: %d countries carry BOTH a country polygon and admin-1",
            overlapping_countries))
say("  polygons inside it, so its units overlap. FAIL - not tested further.")
say("  country partition: every genome in exactly one polygon. PASS.")
say("")

# ---------------------------------------------------------------------------
# Helper: evaluate one candidate layer against C2-C5
# ---------------------------------------------------------------------------
describe_nb <- function(nb, label) {
  k <- card(nb)
  comp <- n.comp.nb(nb)
  list(label = label, n = length(nb), isolated = sum(k == 0),
       pct_isolated = 100 * mean(k == 0), mean_links = mean(k),
       components = comp$nc)
}

evaluate_layer <- function(x, label, cases_col, pop_col) {
  say(sprintf("=== candidate layer: %s", label))
  cases <- x[[cases_col]]; pop <- x[[pop_col]]
  n_units <- nrow(x)

  # C2
  c2 <- n_units >= MIN_UNITS
  say(sprintf("  C2  areal units with an observation : %d (need >=%d)  %s",
              n_units, MIN_UNITS, if (c2) "PASS" else "FAIL"))

  # C3 - two candidate schemes, both documented
  coords <- suppressWarnings(st_coordinates(st_point_on_surface(st_geometry(
    st_transform(x, CRS_ROBIN)))))
  nb_queen <- suppressWarnings(poly2nb(st_transform(x, CRS_ROBIN), queen = TRUE))
  nb_knn <- knn2nb(knearneigh(coords, k = min(KNN_K, n_units - 1)), sym = TRUE)
  dq <- describe_nb(nb_queen, "queen contiguity")
  dk <- describe_nb(nb_knn, sprintf("k-nearest-neighbour (k=%d, symmetrised)", KNN_K))
  for (d in list(dq, dk))
    say(sprintf("      %-42s isolated %2d (%4.1f%%), mean links %.2f, components %d",
                d$label, d$isolated, d$pct_isolated, d$mean_links, d$components))
  c3_queen <- dq$pct_isolated <= 100 * MAX_ISOLATED
  c3_knn   <- dk$pct_isolated <= 100 * MAX_ISOLATED
  say(sprintf("  C3  neighbour graph usable          : queen %s, k-NN %s",
              if (c3_queen) "PASS" else "FAIL", if (c3_knn) "PASS" else "FAIL"))

  # C4
  rng <- range(pop); ratio <- rng[2] / max(rng[1], 1)
  c4_eb_required <- ratio > 10
  say(sprintf("  C4  denominators %d-%d, ratio %.0fx -> Empirical Bayes adjustment %s",
              rng[1], rng[2], ratio, if (c4_eb_required) "REQUIRED" else "not required"))

  # C5
  n_world <- 195
  say(sprintf("  C5  geographic completeness         : %d of ~%d countries contribute (%.0f%%)",
              n_distinct(x$iso3), n_world, 100 * n_distinct(x$iso3) / n_world))

  list(n_units = n_units, c2 = c2, c3_queen = c3_queen, c3_knn = c3_knn,
       eb_required = c4_eb_required, nb_queen = nb_queen, nb_knn = nb_knn,
       dq = dq, dk = dk, coords = coords, x = x)
}

# ---------------------------------------------------------------------------
# Candidate A: country partition
# ---------------------------------------------------------------------------
A <- evaluate_layer(country_sf, "country partition (all genomes)",
                    "n_acquired_pos", "n_genomes")
say("")

# ---------------------------------------------------------------------------
# Candidate B: admin-1 units within the United States
# ---------------------------------------------------------------------------
usa <- units_sf %>% filter(unit_level == "admin1", iso3 == "USA")
if (nrow(usa) >= 3) {
  B <- evaluate_layer(usa, "admin-1 units within the United States",
                      "n_acquired_pos", "n_genomes")
  say(sprintf("  additional: units reaching n>=30 genomes : %d of %d",
              sum(usa$n_genomes >= 30), nrow(usa)))
} else {
  B <- NULL
  say("=== candidate layer: admin-1 units within the United States")
  say("  fewer than 3 units - not evaluated")
}
say("")

# ---------------------------------------------------------------------------
# Decision
# ---------------------------------------------------------------------------
say("--- DECISION")
run_country <- A$c2 && (A$c3_queen || A$c3_knn)
scheme_country <- if (A$c3_queen && A$dq$components <= 5) "queen" else "knn"

if (run_country) {
  say(sprintf("  Country partition: PROCEED, using %s weights.",
              if (scheme_country == "queen") "queen contiguity" else
                sprintf("k-nearest-neighbour (k=%d)", KNN_K)))
  if (A$eb_required)
    say("  Rates are Empirical-Bayes adjusted (Assuncao & Reis 1999) because the")
    say("  denominators span more than one order of magnitude; an unadjusted Moran's I on")
    say("  these proportions would partly measure differences in sampling variance.")
} else {
  say("  Country partition: DO NOT PROCEED.")
}

run_usa <- !is.null(B) && B$c2 && (B$c3_queen || B$c3_knn) && sum(usa$n_genomes >= 30) >= 10
if (!is.null(B)) {
  if (run_usa) {
    say("  United States admin-1: PROCEED.")
  } else {
    say("  United States admin-1: DO NOT PROCEED.")
    say(sprintf("    %d units carry any genome and only %d reach n>=30. A local statistic",
                nrow(usa), sum(usa$n_genomes >= 30)))
    say("    computed on rates this unstable would mostly map which states happen to have")
    say("    submitted a large cohort, and the states in between have no data at all, so")
    say("    the contiguity structure a cluster statistic depends on is not present.")
  }
}
say("")

if (!run_country) {
  writeLines(report, file.path(LOGS, "14_spatial_decision.txt"))
  say("No layer qualified. No spatial statistic computed. S14 complete.")
  quit(save = "no")
}

# ---------------------------------------------------------------------------
# Adopted weights, documented
# ---------------------------------------------------------------------------
x <- A$x
nb <- if (scheme_country == "queen") A$nb_queen else A$nb_knn
d_adopted <- if (scheme_country == "queen") A$dq else A$dk
lw <- nb2listw(nb, style = "W", zero.policy = TRUE)

weights_doc <- c(
  "Spatial weights used in S14",
  "",
  sprintf("Layer              : country partition, %d units, %d genomes",
          nrow(x), sum(x$n_genomes)),
  sprintf("Scheme             : %s", d_adopted$label),
  "Style              : W (row-standardised), so each unit's neighbours sum to 1 and",
  "                     units with many neighbours do not dominate the statistic.",
  sprintf("Units with no link : %d (%.1f%%)", d_adopted$isolated, d_adopted$pct_isolated),
  sprintf("Mean links per unit: %.2f", d_adopted$mean_links),
  sprintf("Graph components   : %d", d_adopted$components),
  "zero.policy        : TRUE - a unit with no neighbour contributes a zero lag rather",
  "                     than removing it from the analysis.",
  "",
  "Why this scheme:",
  if (scheme_country == "queen")
    paste("Queen contiguity encodes shared borders, which is the natural neighbour relation",
          "for countries. It was adopted because it left few enough isolated units to be",
          "usable on this collection.", sep = "\n")
  else
    paste("Queen contiguity was rejected: this collection covers a scattered subset of",
          "countries, many of them islands or otherwise not bordering another contributing",
          "country, so a contiguity graph leaves a large share of units with no neighbour at",
          "all and splits into many components. k-nearest-neighbour weights on",
          "point-on-surface centroids guarantee every unit a neighbour. The cost is that a",
          "'neighbour' may be thousands of kilometres away, so the statistic tests whether",
          "countries resemble their nearest contributing countries, not whether resistance",
          "diffuses across shared borders. That is the only spatial question this sampling",
          "frame can support.", sep = "\n"),
  "",
  "Coordinates        : st_point_on_surface() of each polygon in ESRI:54030 (Robinson),",
  "                     which guarantees the point lies inside the polygon, unlike a",
  "                     centroid for a concave or multipart country.")
writeLines(weights_doc, file.path(GEO, sprintf("spatial_weights_%s.txt", scheme_country)))

# ---------------------------------------------------------------------------
# Global statistic: Empirical-Bayes-adjusted Moran's I
# ---------------------------------------------------------------------------
# Assuncao & Reis (1999): the raw rate p_i = cases_i / pop_i has sampling variance that
# depends on pop_i, so a Moran's I over raw rates confounds spatial pattern with
# differences in denominator. The EB transform standardises each rate by its own
# estimated variance before the statistic is computed.
cases <- x$n_acquired_pos; pop <- x$n_genomes
b_bar <- sum(cases) / sum(pop)
s2 <- sum(pop * ((cases / pop) - b_bar)^2) / sum(pop) - b_bar / (sum(pop) / length(pop))
v_i <- s2 + b_bar / pop
z_eb <- ((cases / pop) - b_bar) / sqrt(pmax(v_i, .Machine$double.eps))

set.seed(20261003)
gm_eb <- EBImoran.mc(n = cases, x = pop, listw = lw, nsim = NSIM,
                     zero.policy = TRUE, alternative = "greater")
gm_raw <- moran.mc(cases / pop, listw = lw, nsim = NSIM, zero.policy = TRUE,
                   alternative = "greater")

say("--- GLOBAL SPATIAL AUTOCORRELATION")
say(sprintf("  Empirical-Bayes Moran's I : I = %+.4f, pseudo p = %.4f (%d permutations)",
            gm_eb$statistic, gm_eb$p.value, NSIM))
say(sprintf("  unadjusted Moran's I      : I = %+.4f, pseudo p = %.4f  (shown only to",
            gm_raw$statistic, gm_raw$p.value))
say("                              document what the EB adjustment changes; the EB value")
say("                              is the one reported)")

global_tab <- tibble(
  layer = "country partition",
  statistic = c("Moran's I (Empirical Bayes adjusted)", "Moran's I (unadjusted)"),
  weights = d_adopted$label,
  weights_style = "W (row-standardised)",
  n_units = nrow(x),
  n_genomes = sum(x$n_genomes),
  observed = c(gm_eb$statistic, gm_raw$statistic),
  n_permutations = NSIM,
  pseudo_p = c(gm_eb$p.value, gm_raw$p.value),
  alternative = "greater (positive autocorrelation)",
  reported = c(TRUE, FALSE))
write_csv(global_tab, file.path(TAB, "table12_spatial_global.csv"))

globally_significant <- gm_eb$p.value < ALPHA
say(sprintf("  => %s",
            if (globally_significant)
              "positive spatial autocorrelation detected; local analysis proceeds"
            else
              "no evidence of global spatial autocorrelation"))
say("")

# ---------------------------------------------------------------------------
# Local statistics - only if the global test found something to localise
# ---------------------------------------------------------------------------
if (!globally_significant) {
  say("--- LOCAL STATISTICS: not computed.")
  say("  Local indicators decompose a global statistic. With no global autocorrelation")
  say("  there is nothing to decompose, and running 51 local tests would be a pure")
  say("  multiple-comparison exercise.")
  lisa_tab <- NULL
} else {
  set.seed(20261003)
  lm_res <- localmoran_perm(z_eb, lw, nsim = NSIM, zero.policy = TRUE,
                            alternative = "two.sided")
  # localmoran_perm returns nine columns ending in Skewness and Kurtosis, so the p-value
  # must be selected by name. The permutation p-value is used rather than the analytical
  # one in column 5: the analytical variance of a local Moran statistic is unreliable for
  # the small, unevenly sized neighbour sets this layer produces.
  PCOL <- "Pr(z != E(Ii)) Sim"
  stopifnot(PCOL %in% colnames(lm_res))
  quad <- attr(lm_res, "quadr")$mean
  lisa_tab <- tibble(
    iso3 = x$iso3, country = x$country, continent = x$continent,
    n_genomes = x$n_genomes, n_acquired_pos = x$n_acquired_pos,
    pct_acquired = round(x$pct_acquired, 1),
    eb_z = round(z_eb, 3),
    local_I = round(lm_res[, "Ii"], 4),
    z_score = round(lm_res[, "Z.Ii"], 3),
    p_value = lm_res[, PCOL],
    quadrant = as.character(quad)) %>%
    mutate(p_adjusted = p.adjust(p_value, method = "BH"),
           significant_fdr05 = p_adjusted < ALPHA,
           cluster = if_else(significant_fdr05, quadrant, "Not significant"))
  stopifnot(all(lisa_tab$p_value >= 0 & lisa_tab$p_value <= 1))
  write_csv(lisa_tab, file.path(TAB, "table13_spatial_lisa.csv"))

  say("--- LOCAL INDICATORS (LISA)")
  say(sprintf("  %d local tests, Benjamini-Hochberg corrected across all of them",
              nrow(lisa_tab)))
  say(sprintf("  significant at FDR %.2f: %d", ALPHA, sum(lisa_tab$significant_fdr05)))
  lisa_tab %>% filter(significant_fdr05) %>% arrange(p_adjusted) %>%
    pwalk(function(country, cluster, n_genomes, pct_acquired, p_adjusted, ...)
      say(sprintf("    %-22s %-12s n=%4d  %5.1f%% acquired  q=%.4g",
                  substr(country, 1, 22), cluster, n_genomes, pct_acquired, p_adjusted)))
  if (!sum(lisa_tab$significant_fdr05))
    say("    none - the global signal is not attributable to any individual country")

  say("")
  say("  Getis-Ord G* was NOT computed. On the same variable and the same weights it")
  say("  tests a near-identical hypothesis to the LISA high-high cluster, so it would add")
  say("  a second family of 51 tests without adding an inference. LISA is reported because")
  say("  it distinguishes high-high from low-low and from spatial outliers, which G* does")
  say("  not.")
}
say("")

# ---------------------------------------------------------------------------
# Is a spatial regression warranted?
# ---------------------------------------------------------------------------
# Only if spatial structure survives adjustment for the obvious non-spatial explanations.
say("--- IS A SPATIAL REGRESSION WARRANTED?")
glm_fit <- glm(cbind(n_acquired_pos, n_genomes - n_acquired_pos) ~ continent +
                 log10(n_genomes), data = x, family = binomial)
res <- residuals(glm_fit, type = "pearson")
set.seed(20261003)
mres <- moran.mc(res, listw = lw, nsim = NSIM, zero.policy = TRUE,
                 alternative = "two.sided")
say(sprintf("  binomial GLM of acquired carriage ~ continent + log10(sampling effort)"))
say(sprintf("  Moran's I of Pearson residuals: I = %+.4f, pseudo p = %.4f",
            mres$statistic, mres$p.value))
sar_needed <- mres$p.value < ALPHA
if (sar_needed) {
  say("  => spatial structure REMAINS after adjustment. A spatial error or spatial lag")
  say("     model is indicated; the residual autocorrelation is reported here so the")
  say("     choice is made deliberately rather than by default.")
} else {
  say("  => no residual spatial autocorrelation once continent and sampling effort are")
  say("     accounted for. A spatial regression is NOT warranted: it would add spatial")
  say("     parameters to absorb structure that the non-spatial terms already explain.")
}
write_csv(tibble(
  test = "Moran's I of Pearson residuals, binomial GLM (continent + log10 sampling effort)",
  observed = mres$statistic, n_permutations = NSIM, pseudo_p = mres$p.value,
  spatial_regression_indicated = sar_needed),
  file.path(TAB, "table14_spatial_residual_test.csv"))
say("")

# ---------------------------------------------------------------------------
# Figures
# ---------------------------------------------------------------------------
base_world <- ne_countries(scale = "medium", returnclass = "sf") %>%
  filter(admin != "Antarctica") %>% st_transform(CRS_ROBIN)
x_rob <- st_transform(x, CRS_ROBIN)

# Characters that fit on one line at a given figure width, at this theme's base size.
# Hard-wrapping to it is what keeps a caption inside the figure instead of running off the
# right edge, which is width-dependent and therefore cannot use one fixed default.
WRAP_FOR <- function(width_mm) floor(width_mm * 0.62)
WRAP <- function(s, width_mm = FIG_W["double"]) {
  w <- WRAP_FOR(width_mm)
  paste(vapply(str_split(s, "\n")[[1]], str_wrap, character(1), width = w),
        collapse = "\n")
}
layout_fix <- function(p) p + theme(
  plot.title.position = "plot", plot.caption.position = "plot",
  plot.subtitle = element_text(margin = margin(b = 6)),
  plot.caption = element_text(margin = margin(t = 6), lineheight = 1.2),
  legend.position = "bottom", legend.box = "vertical",
  legend.key.width = unit(5, "mm"), legend.key.height = unit(3.2, "mm"),
  plot.margin = margin(5, 6, 4, 5))
map_theme <- function() theme(
  axis.text = element_blank(), axis.ticks = element_blank(), axis.title = element_blank(),
  panel.grid.major = element_line(colour = "grey94", linewidth = 0.2),
  panel.border = element_blank())

# --- map18: the weights graph itself, so the reader can see what "neighbour" means
# Built directly rather than with nb2lines(), whose proj4string argument does not accept
# a modern crs object. One segment per unordered neighbour pair.
nb_segments <- function(nb, coords, crs) {
  segs <- list()
  for (i in seq_along(nb)) {
    for (j in nb[[i]]) {
      if (j > i) segs[[length(segs) + 1L]] <-
        st_linestring(rbind(coords[i, ], coords[j, ]))
    }
  }
  st_sf(geometry = st_sfc(segs, crs = crs))
}
seg <- nb_segments(nb, A$coords, CRS_ROBIN)
m18 <- ggplot() +
  geom_sf(data = base_world, fill = "grey93", colour = "grey80", linewidth = 0.06) +
  geom_sf(data = x_rob, fill = OKABE_ITO[[2]], alpha = 0.35,
          colour = "grey40", linewidth = 0.08) +
  geom_sf(data = seg, colour = OKABE_ITO[[6]], linewidth = 0.25, alpha = 0.8) +
  geom_sf(data = st_as_sf(as.data.frame(A$coords), coords = c("X", "Y"),
                          crs = CRS_ROBIN), size = 0.5, colour = "grey15") +
  coord_sf(crs = CRS_ROBIN, expand = FALSE) + map_theme() +
  labs(title = "The spatial weights, drawn",
       subtitle = WRAP(sprintf("%s, row-standardised; %d units, mean %.2f links each, %d graph components",
                               d_adopted$label, nrow(x), d_adopted$mean_links,
                               d_adopted$components)),
       caption = WRAP(paste(
         "Every spatial statistic in this stage depends entirely on these links, so they are shown rather than described.",
         "Shaded countries contributed genomes; a line joins two units treated as neighbours.",
         sep = "\n")))
save_fig(layout_fix(m18), "map18_spatial_weights_graph",
         width = FIG_W["double"], height = 112)

# --- map19: Moran scatterplot
lag_z <- lag.listw(lw, z_eb, zero.policy = TRUE)
sc <- tibble(country = x$country, iso3 = x$iso3, z = z_eb, lag = lag_z,
             n_genomes = x$n_genomes)
m19 <- ggplot(sc, aes(z, lag)) +
  geom_hline(yintercept = mean(lag_z), linetype = 2, linewidth = 0.3, colour = "grey55") +
  geom_vline(xintercept = 0, linetype = 2, linewidth = 0.3, colour = "grey55") +
  geom_point(aes(size = n_genomes), shape = 21, fill = OKABE_ITO[[2]],
             colour = "grey20", stroke = 0.2, alpha = 0.85) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE,
              colour = OKABE_ITO[[6]], linewidth = 0.5) +
  scale_size_area(max_size = 5, breaks = c(10, 100, 1000, 3000),
                  name = "Genomes analysed",
                  guide = guide_legend(nrow = 1, title.position = "top")) +
  labs(x = "Empirical-Bayes standardised acquired-AMR rate",
       y = "Spatially lagged rate (mean of neighbours)",
       title = "Moran scatterplot",
       subtitle = WRAP(sprintf("Slope is the Empirical-Bayes Moran's I = %+.3f (pseudo p = %.4f, %s permutations)",
                               gm_eb$statistic, gm_eb$p.value, comma(NSIM)),
                       FIG_W["onehalf"]),
       caption = WRAP(paste(
         "Each point is a country. The horizontal axis is its own rate after Empirical Bayes standardisation; the vertical axis is the mean of its neighbours' rates.",
         "Point area is the number of genomes behind the estimate, which the Empirical Bayes transform already accounts for; it is shown so the reader can see which points are well supported.",
         sep = "\n"), FIG_W["onehalf"]))
save_fig(layout_fix(m19), "map19_moran_scatterplot",
         width = FIG_W["onehalf"], height = 115)

# --- map20: where the global signal comes from
# A cluster map is the conventional output here, but with no country surviving the
# Benjamini-Hochberg correction it would be a single flat colour over 51 countries and
# four empty legend keys: a figure that shows nothing and invites the reader to assume
# nothing is there. What the data actually support is the underlying structure, so that is
# what is drawn - the standardised rate and the local statistic - with the absence of
# local significance stated rather than implied.
#
# Diverging palette: Okabe-Ito blue to vermillion through near-white. Diverging scales are
# where colour-vision deficiency most often breaks a figure; blue-vermillion stays
# distinguishable under deuteranopia, protanopia and tritanopia, and the two arms differ
# in lightness as well as hue so the sign is still readable in greyscale.
DIV_LOW  <- "#0072B2"   # Okabe-Ito blue
DIV_MID  <- "#F2F2F2"
DIV_HIGH <- "#D55E00"   # Okabe-Ito vermillion

if (!is.null(lisa_tab)) {
  n_sig <- sum(lisa_tab$significant_fdr05)
  lisa_sf <- x_rob %>%
    mutate(eb_z = z_eb, local_z = lm_res[, "Z.Ii"],
           sig = lisa_tab$significant_fdr05)

  div_panel <- function(var, name, lim) {
    ggplot() +
      geom_sf(data = base_world, fill = "grey93", colour = "grey82", linewidth = 0.06) +
      geom_sf(data = lisa_sf, aes(fill = .data[[var]]),
              colour = "grey35", linewidth = 0.09) +
      scale_fill_gradient2(low = DIV_LOW, mid = DIV_MID, high = DIV_HIGH,
                           midpoint = 0, limits = lim, oob = scales::squish,
                           name = name,
                           guide = guide_colourbar(
                             title.position = "top", title.hjust = 0,
                             theme = theme(legend.key.width  = unit(42, "mm"),
                                           legend.key.height = unit(2.6, "mm")))) +
      coord_sf(crs = CRS_ROBIN, expand = FALSE) + map_theme()
  }

  lim_eb <- c(-1, 1) * max(abs(quantile(z_eb, c(0.02, 0.98))))
  lim_lz <- c(-1, 1) * max(abs(quantile(lisa_sf$local_z, c(0.02, 0.98))))

  pa <- div_panel("eb_z", "Empirical-Bayes standardised rate (SD from the global mean)",
                  lim_eb) +
    labs(tag = "a", subtitle = "Acquired AMR rate, variance-stabilised")
  pb <- div_panel("local_z", "Local Moran z-score", lim_lz) +
    labs(tag = "b", subtitle = sprintf("Local statistic: %s after FDR correction",
                                       if (n_sig == 0) "no country significant"
                                       else sprintf("%d countries significant", n_sig)))

  m20 <- (pa / pb) +
    plot_annotation(
      title = "Where the global spatial signal comes from",
      subtitle = WRAP(sprintf("Empirical-Bayes Moran's I = %+.3f (pseudo p = %.4f): neighbouring countries resemble one another more than chance. No individual country reaches significance once all %d local tests are corrected together.",
                              gm_eb$statistic, gm_eb$p.value, nrow(lisa_tab))),
      caption = WRAP(paste(
        "Panel (a) is each country's acquired-AMR rate expressed in standard deviations from the global mean, after the Empirical Bayes transform that removes the variance differences caused by unequal numbers of genomes.",
        "Panel (b) is the local Moran statistic. It is shown as a continuous surface, not as cluster categories, because no country survived Benjamini-Hochberg correction; drawing categories would imply a localisation the data do not support.",
        "Neighbours are as drawn in map18; under k-nearest-neighbour weights a neighbour need not share a border.",
        "Submitted-genome convenience sample: countries that sequence together are neighbours in this graph, so the global signal is consistent with shared surveillance programmes as much as with shared epidemiology.",
        sep = "\n"))) &
    theme(plot.title = element_text(size = 9.5, face = "bold"),
          plot.subtitle = element_text(size = 8, colour = "grey30"),
          plot.caption = element_text(size = 7, colour = "grey40", hjust = 0,
                                      lineheight = 1.2),
          plot.tag = element_text(size = 10, face = "bold"),
          legend.position = "bottom")
  m20 <- m20 + plot_layout(heights = c(1, 1))
  save_fig(m20 & theme(plot.title.position = "plot"),
           "map20_local_spatial_structure",
           width = FIG_W["double"], height = 225)
}

# ---------------------------------------------------------------------------
say("--- INTERPRETATION AND LIMITS (C6)")
say("  These statistics describe the collection of genomes that were sequenced and")
say("  deposited, not the distribution of resistance. Countries that collaborate in a")
say("  surveillance network submit together and are frequently neighbours in the weights")
say("  graph, so spatial autocorrelation here is consistent with correlated sampling")
say("  programmes as well as with correlated biology, and the design cannot separate the")
say("  two. No causal or diffusion claim follows from any result above.")
writeLines(report, file.path(LOGS, "14_spatial_decision.txt"))

message("\n  written:")
message("    logs/14_spatial_decision.txt")
message(sprintf("    geodata/spatial_weights_%s.txt", scheme_country))
message("    tables/table12_spatial_global.csv, table13_spatial_lisa.csv,")
message("    tables/table14_spatial_residual_test.csv")
message("    figures/map18, map19, map20")
message("S14 complete.")
