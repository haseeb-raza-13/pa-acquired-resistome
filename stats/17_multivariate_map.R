#!/usr/bin/env Rscript
# ===========================================================================
# S17 - multivariate global map of acquired resistance
#
# One map carrying four quantities at once, replacing the four separate panels of the old
# composite figure:
#
#   bivariate fill (3x3)  sampling intensity (log10 genomes) x acquired AMR positivity
#   glyph area            rarefied determinant richness (Hurlbert, m = 20)
#   glyph colour          dominant acquired antimicrobial class
#   companion panel       odds ratio per calendar year, where estimable
#
# Why the fill pairs sampling with positivity. The paper's central caveat is that apparent
# prevalence in a public archive is confounded by who sequences. Putting those two on the
# same colour grid makes the confound readable rather than stated: dark blue is heavily
# sampled AND high positivity, so it is trustworthy; magenta is high positivity on thin
# sampling, so it is not; teal is well sampled and genuinely low.
#
# Why temporal is a side panel and not a fifth channel. A per-country trend needs n >= 30
# and at least 5 distinct collection years. Only 13 of 51 countries qualify. Drawn on the
# map, the other 38 would read as missing data.
#
# Style follows the author's own bivariate climate maps: biscale DkBlue, Fisher-Jenks
# breaks, theme_minimal, white background, no graticule, grey20 hairline boundaries, and a
# hand-built 3x3 legend inset with cowplot. The DkBlue hex values are hardcoded so the
# script does not depend on biscale being installed.
#
# Outputs (stats/outputs/figures/):
#   fig09_multivariate_global_map
# Table: stats/outputs/tables/table22_country_multivariate.csv
# ===========================================================================

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(stringr); library(purrr)
  library(ggplot2); library(sf); library(rnaturalearth); library(classInt)
  library(cowplot); library(patchwork); library(forcats)
})

ROOT <- Sys.getenv("PA_PROJECT", ".")
OUT  <- file.path(ROOT, "stats", "outputs")
GEO  <- file.path(OUT, "geodata")
TAB  <- Sys.getenv("PA_TAB_DIR", file.path(OUT, "tables"))
source(file.path(ROOT, "stats", "R", "theme_pub.R"))
source(file.path(ROOT, "stats", "R", "helpers.R"))

sf::sf_use_s2(TRUE)

CRS_ROBIN <- "ESRI:54030"
MIN_MAP   <- 10L    # countries below this are drawn grey, never as zero
RAREFY_M  <- 20L
MIN_TREND_N <- 30L
MIN_TREND_Y <- 5L

# Bivariate fill, dim = 3. x = sampling class, y = positivity class.
#
# This was biscale "DkBlue", which matches the author's own bivariate climate maps. That
# palette runs teal against magenta, and the two axes collapse for the commonest forms of
# colour-vision deficiency: checked with stats/check_figure_quality.py, its worst pair falls
# to a CIE76 distance of 3.4 under deuteranopia, and even cells two classes apart, which must
# be clearly different for the map to be readable, fall to 6.2 against a threshold of 20.
#
# Blue against orange keeps the same bivariate logic while avoiding the red-green axis that
# deuteranopia and protanopia compress. Cells two classes apart stay at least 57.2 apart under
# all three simulated deficiencies, and adjacent cells at 12.4, which is appropriate because
# adjacent classes are meant to read as similar on an ordinal scale.
BIVAR <- c("1-1" = "#f2f2f2", "2-1" = "#a9c9e0", "3-1" = "#2c7bb6",
           "1-2" = "#f6c79a", "2-2" = "#9f9f9f", "3-2" = "#28527a",
           "1-3" = "#e66101", "2-3" = "#8c4a12", "3-3" = "#1a1a1a")

message("=== S17: multivariate global map")

# ---------------------------------------------------------------------------
# 1. Per-country quantities, recomputed from isolate level.
#
# Not read from map_data_spatial_units.csv: its country rows hold only genomes whose
# sub-national location could not be resolved, so Australia appears there as 194 against a
# true national total of 434.
# ---------------------------------------------------------------------------
iso <- read_csv(file.path(GEO, "map_data_isolate_level.csv"),
                show_col_types = FALSE, progress = FALSE) %>%
  filter(!is.na(iso3), iso3 != "")

acq <- read_csv(file.path(OUT, "data", "acquired_amr_long.csv"),
                show_col_types = FALSE, progress = FALSE) %>%
  select(isolate_id, determinant, antimicrobial_class) %>%
  inner_join(iso %>% select(isolate_id, iso3), by = "isolate_id")

base_tab <- iso %>%
  group_by(iso3, country, continent) %>%
  summarise(n_genomes = n(),
            n_acq_pos = sum(acquired_positive, na.rm = TRUE),
            .groups = "drop") %>%
  mutate(pct_acquired = 100 * n_acq_pos / n_genomes)

# Hurlbert rarefaction, identical to 13_spatial_units.R: the number of distinct acquired
# determinants expected had only RAREFY_M genomes been sequenced. Raw richness rises with
# effort, so raw counts are not comparable between countries.
rarefied_richness <- function(gene_counts, n_genomes, m = RAREFY_M) {
  gene_counts <- gene_counts[!is.na(gene_counts)]
  if (is.na(n_genomes) || n_genomes < m) return(NA_real_)
  if (!length(gene_counts)) return(0)
  sum(1 - exp(lchoose(n_genomes - gene_counts, m) - lchoose(n_genomes, m)))
}

rich <- acq %>%
  distinct(iso3, isolate_id, determinant) %>%
  count(iso3, determinant, name = "k") %>%
  left_join(base_tab %>% select(iso3, n_genomes), by = "iso3") %>%
  group_by(iso3) %>%
  summarise(richness_rarefied = rarefied_richness(k, dplyr::first(n_genomes)),
            n_unique_genes = n(), .groups = "drop")

# dominant acquired class = the class carried by the most genomes in that country
dom_class <- acq %>%
  filter(!is.na(antimicrobial_class), antimicrobial_class != "") %>%
  distinct(iso3, isolate_id, antimicrobial_class) %>%
  count(iso3, antimicrobial_class, name = "n_car") %>%
  group_by(iso3) %>%
  slice_max(n_car, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  transmute(iso3,
            dominant_class = str_to_sentence(str_replace_all(antimicrobial_class, "_", " ")),
            dominant_class_n = n_car)

# ---------------------------------------------------------------------------
# 2. Temporal trend per country, where estimable
# ---------------------------------------------------------------------------
trend_for <- function(code) {
  s <- iso %>% filter(iso3 == code, !is.na(collection_year))
  none <- tibble(or_per_year = NA_real_, or_lo = NA_real_, or_hi = NA_real_,
                 trend_p = NA_real_)
  if (nrow(s) < MIN_TREND_N || n_distinct(s$collection_year) < MIN_TREND_Y ||
      n_distinct(s$acquired_positive) < 2) return(none)
  m <- try(suppressWarnings(
    glm(acquired_positive ~ collection_year, data = s, family = binomial)), silent = TRUE)
  if (inherits(m, "try-error")) return(none)
  cf <- summary(m)$coefficients
  if (!"collection_year" %in% rownames(cf)) return(none)
  est <- cf["collection_year", "Estimate"]; se <- cf["collection_year", "Std. Error"]
  if (!is.finite(est) || !is.finite(se) || se > 5) return(none)
  tibble(or_per_year = exp(est), or_lo = exp(est - 1.96 * se), or_hi = exp(est + 1.96 * se),
         trend_p = cf["collection_year", "Pr(>|z|)"])
}
trends <- map_dfr(base_tab$iso3, trend_for) %>% mutate(iso3 = base_tab$iso3) %>%
  mutate(trend_q = p.adjust(trend_p, method = "BH"))

ctab <- base_tab %>%
  left_join(rich, by = "iso3") %>%
  # a country large enough to rarefy but carrying no acquired determinant has richness 0,
  # not missing; the left join alone would leave it NA
  mutate(richness_rarefied = if_else(n_genomes >= RAREFY_M & is.na(richness_rarefied),
                                     0, richness_rarefied),
         n_unique_genes = tidyr::replace_na(n_unique_genes, 0L)) %>%
  left_join(dom_class, by = "iso3") %>%
  left_join(trends, by = "iso3")

# ---------------------------------------------------------------------------
# 3. Bivariate classification, Fisher-Jenks, 3 x 3
#
# set.seed first: Fisher estimates breaks from a random sample on large inputs, so without
# a seed the classes move between runs.
# ---------------------------------------------------------------------------
shown <- ctab %>% filter(n_genomes >= MIN_MAP)
set.seed(2026)
bx <- classIntervals(log10(shown$n_genomes), n = 3, style = "fisher")$brks
by <- classIntervals(shown$pct_acquired,     n = 3, style = "fisher")$brks

ctab <- ctab %>%
  mutate(cx = if_else(n_genomes >= MIN_MAP,
                      as.integer(cut(log10(n_genomes), bx, include.lowest = TRUE)), NA_integer_),
         cy = if_else(n_genomes >= MIN_MAP,
                      as.integer(cut(pct_acquired, by, include.lowest = TRUE)), NA_integer_),
         bi_class = if_else(!is.na(cx) & !is.na(cy), paste0(cx, "-", cy), NA_character_),
         # resolved here rather than through scale_fill_identity(na.value = ), which is
         # not honoured by an identity scale: "no estimate shown" must be a visible
         # category, never confused with a low value
         bi_fill  = dplyr::coalesce(unname(BIVAR[bi_class]), "grey93"))

message(sprintf("  %d countries, %d mapped (n >= %d), %d with an estimable trend",
                nrow(ctab), sum(!is.na(ctab$bi_class)), MIN_MAP,
                sum(!is.na(ctab$or_per_year))))

write_csv(ctab, file.path(TAB, "table22_country_multivariate.csv"))

# ---------------------------------------------------------------------------
# 4. Geometry. adm0_a3 fallback because Natural Earth gives iso_a3 == "-99" for France
#    and Norway, which would otherwise drop 539 genomes into the no-data class.
# ---------------------------------------------------------------------------
world <- ne_countries(scale = "medium", returnclass = "sf") %>%
  filter(admin != "Antarctica") %>%
  mutate(iso_a3 = if_else(is.na(iso_a3) | iso_a3 %in% c("-99", ""), adm0_a3, iso_a3)) %>%
  select(iso_a3, admin, geometry)

stopifnot(all(c("FRA", "NOR") %in% world$iso_a3))

wmap <- world %>%
  left_join(ctab, by = c("iso_a3" = "iso3")) %>%
  # a country absent from ctab submitted no genomes at all, so it is still NA after the
  # join; resolve it to the same grey as "too few to show"
  mutate(bi_fill = dplyr::coalesce(bi_fill, "grey93")) %>%
  st_transform(CRS_ROBIN)

# glyph points at polygon centroids, only where a value is shown
pts <- wmap %>%
  filter(!is.na(bi_class), !is.na(richness_rarefied), richness_rarefied > 0) %>%
  st_point_on_surface() %>%
  mutate(dominant_class = fct_lump_n(factor(dominant_class), n = 5, other_level = "Other"))

# The glyph must not be confusable with the country fill beneath it. The fill now runs blue
# against orange, so the glyph palette avoids both: purple, green, white and black are far
# from every cell of the bivariate grid under normal vision and under all three simulated
# colour-vision deficiencies. Shape carries the same information as colour, so a reader who
# cannot separate two glyph colours can still read the class, and a dark outline keeps the
# glyph visible on the near-black cell of the grid.
CLASS_COLS <- setNames(c("#CC79A7", "#009E73", "#000000", "#7570B3", "#999999",
                         "#666666")[seq_len(nlevels(pts$dominant_class))],
                       c(levels(pts$dominant_class)[seq_len(min(5, nlevels(pts$dominant_class)))],
                         "Other")[seq_len(nlevels(pts$dominant_class))])
# Solid shapes, because the country fill already occupies the fill aesthetic.
CLASS_SHAPES <- setNames(c(16, 17, 15, 18, 8, 16)[seq_len(nlevels(pts$dominant_class))],
                         names(CLASS_COLS))

# ---------------------------------------------------------------------------
# 5. The map
# ---------------------------------------------------------------------------
map_theme <- function() {
  theme_minimal(base_size = 8) +
    theme(axis.title = element_blank(), axis.text = element_blank(),
          axis.ticks = element_blank(),
          panel.grid = element_blank(),            # the graticule the old maps inherited
          panel.border = element_blank(),
          panel.background = element_rect(fill = "white", colour = NA),
          plot.background  = element_rect(fill = "white", colour = NA),
          # legends on the right as a single column: along the bottom they sat directly
          # under the inset bivariate key and the axis labels of the two collided
          legend.position = "right",
          legend.direction = "vertical",
          legend.box = "vertical",
          legend.box.just = "left",
          legend.justification = "top",
          legend.key.size = unit(3, "mm"),
          legend.spacing.y = unit(2.5, "mm"),
          legend.text = element_text(size = 6),
          legend.title = element_text(size = 6.5, face = "bold"),
          plot.margin = unit(c(2, 2, 2, 2), "pt"))
}

p_map <- ggplot() +
  geom_sf(data = wmap, aes(fill = bi_fill), colour = "grey20", linewidth = 0.2) +
  scale_fill_identity() +
  geom_sf(data = pts, aes(size = richness_rarefied, colour = dominant_class,
                          shape = dominant_class), alpha = 0.95) +
  scale_size_area(max_size = 3.4, breaks = c(5, 15, 30),
                  name = "Determinant richness\n(rarefied per 20 genomes)") +
  scale_colour_manual(values = CLASS_COLS, name = "Dominant acquired class",
                      guide = guide_legend(order = 1, ncol = 1,
                                           override.aes = list(size = 2))) +
  scale_shape_manual(values = CLASS_SHAPES, name = "Dominant acquired class",
                     guide = guide_legend(order = 1, ncol = 1,
                                          override.aes = list(size = 2))) +
  guides(size = guide_legend(order = 2, ncol = 1)) +
  coord_sf(crs = CRS_ROBIN, expand = FALSE) +
  map_theme()

# ---------------------------------------------------------------------------
# 6. Hand-built 3x3 legend (bi_legend is unavailable without biscale)
# ---------------------------------------------------------------------------
leg_df <- expand_grid(cx = 1:3, cy = 1:3) %>%
  mutate(fill = unname(BIVAR[paste0(cx, "-", cy)]))

# Axis arrows sit outside the tile block and the labels outside the arrows, with the
# drawing area widened to hold both. Placing either inside the block makes the two labels
# collide at the origin.
p_leg <- ggplot(leg_df, aes(cx, cy, fill = fill)) +
  geom_tile(colour = "white", linewidth = 0.6) +
  scale_fill_identity() +
  annotate("segment", x = 0.5, xend = 3.5, y = 0.1, yend = 0.1,
           arrow = arrow(length = unit(1.3, "mm"), type = "closed"),
           linewidth = 0.3, colour = "grey25") +
  annotate("segment", x = 0.1, xend = 0.1, y = 0.5, yend = 3.5,
           arrow = arrow(length = unit(1.3, "mm"), type = "closed"),
           linewidth = 0.3, colour = "grey25") +
  annotate("text", x = 2.35, y = -0.7, label = "Genomes sequenced",
           size = 1.9, colour = "grey20", vjust = 1) +
  annotate("text", x = -0.7, y = 2.05, label = "Acquired AMR positivity",
           size = 1.9, colour = "grey20", angle = 90, vjust = 0) +
  coord_equal(xlim = c(-1.3, 3.6), ylim = c(-1.3, 3.6), clip = "off") +
  theme_void() +
  theme(plot.margin = unit(c(0, 0, 0, 0), "mm"),
        plot.background = element_rect(fill = "white", colour = NA))

map_with_legend <- cowplot::ggdraw() +
  cowplot::draw_plot(p_map, x = 0, y = 0, width = 1, height = 1) +
  cowplot::draw_plot(p_leg, x = 0.005, y = 0.04, width = 0.22, height = 0.22)

# ---------------------------------------------------------------------------
# 7. Companion panel: the countries with an estimable temporal trend
# ---------------------------------------------------------------------------
tr <- ctab %>%
  filter(!is.na(or_per_year)) %>%
  mutate(country = fct_reorder(country, or_per_year),
         sig = if_else(!is.na(trend_q) & trend_q < 0.05, "q < 0.05", "not significant"))

p_tr <- ggplot(tr, aes(or_per_year, country, colour = sig)) +
  geom_vline(xintercept = 1, linetype = 2, linewidth = 0.25, colour = "grey55") +
  geom_linerange(aes(xmin = or_lo, xmax = or_hi), linewidth = 0.35) +
  geom_point(size = 1.1) +
  scale_x_log10() +
  scale_colour_manual(values = c("q < 0.05" = "#3b4994", "not significant" = "grey55"),
                      name = NULL, guide = guide_legend(nrow = 1)) +
  labs(x = "Odds of acquired carriage per calendar year (log scale, 95% CI)", y = NULL,
       subtitle = sprintf("Temporal trend, the %d countries with >= %d genomes across >= %d years",
                          nrow(tr), MIN_TREND_N, MIN_TREND_Y)) +
  theme_minimal(base_size = 8) +
  theme(panel.grid.major.y = element_blank(),
        panel.grid.minor = element_blank(),
        panel.grid.major.x = element_line(colour = "grey93", linewidth = 0.2),
        panel.background = element_rect(fill = "white", colour = NA),
        plot.background  = element_rect(fill = "white", colour = NA),
        legend.position = "bottom", legend.text = element_text(size = 6.5),
        plot.subtitle = element_text(size = 7, colour = "grey30"))

fig9 <- map_with_legend / p_tr +
  plot_layout(heights = c(2.5, 1)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = 9, face = "bold"))

save_fig(fig9, "fig09_multivariate_global_map", width = FIG_W["double"], height = 165)

message("S17 complete.")
