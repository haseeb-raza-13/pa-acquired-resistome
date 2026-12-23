#!/usr/bin/env Rscript
# S13 - a spatial-unit object for every usable administrative region in the study,
#       with per-unit acquired-AMR metrics, and the choropleths built from it.
#
# Scope: acquired AMR determinants only (see DETERMINANT_CLASSIFICATION.md). Intrinsic
# determinants and chromosomal resistance mutations are excluded from every metric here.
#
# What a "unit" is
# ----------------
# A genome is placed in a first-level administrative unit ONLY when its recorded region
# string matches that country's admin-1 name or postal code exactly. Otherwise it stays at
# country level. Nothing is geocoded by inference: a bare city name is not resolved to the
# state that contains it.
#
# The resulting layer holds two kinds of row, flagged by `unit_level`:
#   * admin1  - the polygon of that state/province/region
#   * country - the polygon of the whole country, holding the genomes from that country
#               whose sub-national location was never recorded
#
# IMPORTANT: this layer is NOT a partition of the Earth. A country unit geometrically
# contains the admin-1 units of the same country, because a genome recorded only as
# "Germany" could have come from anywhere in Germany. The layer is correct for description
# and for mapping (admin-1 is drawn over country), but it must not be handed to a spatial
# autocorrelation statistic as one set: overlapping units break the neighbour structure
# those statistics assume. Section 6 builds a single-level country partition, which is
# what S14 evaluates.
#
# Outputs
#   outputs/geodata/spatial_units.gpkg            the sf object, both levels
#   outputs/geodata/spatial_units_country.gpkg    country-level partition (input to S14)
#   outputs/geodata/map_data_spatial_units.csv    every attribute, no geometry
#   outputs/figures/map11..map16                  choropleths, PDF + JPG + TIFF
#
# Figure rules enforced throughout:
#   * Every palette is colour-vision-deficiency safe: viridis for continuous scales,
#     Okabe-Ito for categorical ones. No rainbow scale, no red/green pairing, and both
#     families stay monotonic in lightness so the figures survive greyscale printing.
#   * Titles, subtitles and captions are anchored to the figure and hard-wrapped to the
#     figure width, so no text can run over a panel, a legend or another label.
#   * Legends sit below the panel with the title above the key and wrap onto further rows
#     rather than extending past the figure edge.

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(stringr); library(purrr)
  library(ggplot2); library(sf); library(rnaturalearth); library(patchwork)
  library(scales); library(forcats); library(tibble)
})

ROOT <- Sys.getenv("PA_PROJECT", ".")
OUT  <- file.path(ROOT, "stats", "outputs")
DATA <- file.path(OUT, "data")
GEO  <- file.path(OUT, "geodata")
dir.create(GEO, recursive = TRUE, showWarnings = FALSE)
source(file.path(ROOT, "stats", "R", "helpers.R"))
source(file.path(ROOT, "stats", "R", "theme_pub.R"))
theme_set(theme_pub())
sf_use_s2(TRUE)

CRS_WGS84 <- 4326
CRS_ROBIN <- "ESRI:54030"
MIN_N     <- 30L   # denominator required to colour a proportion
MIN_SHOW  <- 10L   # below this a unit gets no frequency at all
RAREFY_M  <- 20L   # sample size for rarefied determinant richness

message("=== S13: spatial units and per-unit acquired-AMR metrics")

# ---------------------------------------------------------------------------
# Layout and palette enforcement
# ---------------------------------------------------------------------------
WRAP_FOR <- function(width_mm) floor(width_mm * 0.62)

# legend_type "bar" gives a wide, shallow colourbar; "key" gives discrete keys. Setting
# the dimensions through the theme rather than through guide_colourbar() avoids the
# barwidth/barheight arguments deprecated in ggplot2 4.0.
# A colourbar is sized on its own guide (the ggplot2 >= 3.5 `theme` argument), never
# through the global legend.key.width: that is shared with discrete keys, and setting it
# wide enough for a bar pushes the legend title off the figure.
BAR_GUIDE <- function(title)
  guide_colourbar(title = title, title.position = "top", title.hjust = 0,
                  theme = theme(legend.key.width  = unit(46, "mm"),
                                legend.key.height = unit(2.6, "mm")))

enforce_layout <- function(p, legend_type = c("bar", "key"), width_mm = FIG_W["double"]) {
  legend_type <- match.arg(legend_type)
  p + theme(
    plot.title.position   = "plot",
    plot.caption.position = "plot",
    plot.title    = element_text(margin = margin(b = 2)),
    plot.subtitle = element_text(margin = margin(b = 6)),
    plot.caption  = element_text(margin = margin(t = 6), lineheight = 1.2),
    legend.position = "bottom",
    legend.box      = "vertical",
    legend.box.just = "left",
    legend.margin   = margin(t = 2, b = 0),
    legend.title    = element_text(size = 7.5),
    legend.text     = element_text(size = 7),
    legend.key.width  = unit(5, "mm"),
    legend.key.height = unit(3.2, "mm"),
    plot.margin = margin(5, 6, 4, 5))
}

lab_wrapped <- function(width_mm, title, subtitle = NULL, caption = NULL) {
  w <- WRAP_FOR(width_mm)
  labs(title = str_wrap(title, w),
       subtitle = if (is.null(subtitle)) NULL else str_wrap(subtitle, w),
       caption = if (is.null(caption)) NULL else
         paste(vapply(str_split(caption, "\n")[[1]], str_wrap, character(1), width = w),
               collapse = "\n"))
}

CAT_COLS <- unname(OKABE_ITO)

map_theme <- function()
  theme(axis.text = element_blank(), axis.ticks = element_blank(),
        axis.title = element_blank(),
        panel.grid.major = element_line(colour = "grey94", linewidth = 0.2),
        panel.border = element_blank())

NOTE_BASE <- paste(
  "Grey = no genomes from that unit: absence of evidence, not absence of resistance.",
  "Every frequency is acquired-determinant-positive genomes / genomes analysed from that unit.",
  "Submitted-genome convenience sample, not population prevalence; genotype, not phenotype.",
  sep = "\n")

# ---------------------------------------------------------------------------
# 1. Data
# ---------------------------------------------------------------------------
iso <- read_csv(file.path(DATA, "master_analytic_isolates.csv"), show_col_types = FALSE,
                progress = FALSE) %>% filter(in_analysis_set == 1)
acq <- read_csv(file.path(DATA, "acquired_amr_long.csv"), show_col_types = FALSE,
                progress = FALSE)

acq_carrier <- acq %>% distinct(isolate_id) %>% mutate(acquired_positive = TRUE)
iso <- iso %>% left_join(acq_carrier, by = "isolate_id") %>%
  mutate(acquired_positive = replace_na(acquired_positive, FALSE))

CARBAPENEMASE <- c("blaVIM", "blaIMP", "blaNDM", "blaKPC", "blaGES", "blaSPM",
                   "blaAIM", "blaFIM")
acq <- acq %>%
  mutate(is_carbapenemase = str_detect(
    determinant, paste0("^(", paste(CARBAPENEMASE, collapse = "|"), ")(-|$)")))

per_genome <- acq %>%
  group_by(isolate_id) %>%
  summarise(n_acquired_genes = n_distinct(determinant),
            n_acq_classes_g = n_distinct(antimicrobial_class[antimicrobial_class != ""]),
            carbapenemase = any(is_carbapenemase), .groups = "drop")

iso <- iso %>% left_join(per_genome, by = "isolate_id") %>%
  mutate(across(c(n_acquired_genes, n_acq_classes_g), ~ replace_na(.x, 0L)),
         carbapenemase = replace_na(carbapenemase, FALSE))

message(sprintf("  analysis genomes: %d; acquired-positive: %d (%.1f%%)",
                nrow(iso), sum(iso$acquired_positive), 100 * mean(iso$acquired_positive)))

# ---------------------------------------------------------------------------
# 2. Boundaries, validated and repaired
# ---------------------------------------------------------------------------
validate_fix <- function(x, label) {
  bad <- sum(!st_is_valid(x), na.rm = TRUE)
  if (bad > 0) {
    x <- st_make_valid(x)
    still <- sum(!st_is_valid(x), na.rm = TRUE)
    message(sprintf("  %s: %d invalid repaired with st_make_valid(); %d remain",
                    label, bad, still))
    if (still > 0) x <- x[st_is_valid(x), ]
  } else message(sprintf("  %s: all %d geometries valid", label, nrow(x)))
  keep <- st_geometry_type(x) %in% c("POLYGON", "MULTIPOLYGON")
  if (any(!keep)) {
    message(sprintf("    dropped %d non-polygon features", sum(!keep)))
    x <- x[keep, ]
  }
  x
}

message("\n--- geometry validation")
# Natural Earth records iso_a3 = "-99" for a number of countries, France and Norway among
# them, because the field is reserved for undisputed assignments. Joining on it silently
# drops those countries: in this collection that is 394 French and 145 Norwegian genomes,
# which would then be drawn as "no data" on every map despite having been analysed. The
# adm0_a3 field carries the correct code, so it is used wherever iso_a3 is unusable.
world <- ne_countries(scale = "medium", returnclass = "sf") %>%
  filter(admin != "Antarctica") %>%
  mutate(iso_a3 = if_else(is.na(iso_a3) | iso_a3 %in% c("-99", ""), adm0_a3, iso_a3)) %>%
  select(iso_a3, admin, geometry) %>%
  validate_fix("country boundaries (Natural Earth 1:50m)")

admin1 <- st_read(file.path(ROOT, "stats", "geodata",
                            "ne_10m_admin_1_states_provinces.shp"), quiet = TRUE) %>%
  select(adm1_name = name, adm1_postal = postal, adm0_a3 = adm0_a3,
         admin_country = admin, geometry) %>%
  validate_fix("admin-1 boundaries (Natural Earth 1:10m)")

# ---------------------------------------------------------------------------
# 3. Resolve region strings, conservatively (identical rule to S11)
# ---------------------------------------------------------------------------
a1_lookup <- admin1 %>% st_drop_geometry() %>%
  transmute(adm0_a3, key = str_to_lower(str_trim(adm1_name)), adm1_name) %>%
  bind_rows(admin1 %>% st_drop_geometry() %>%
              filter(!is.na(adm1_postal), adm1_postal != "") %>%
              transmute(adm0_a3, key = str_to_lower(str_trim(adm1_postal)), adm1_name)) %>%
  distinct(adm0_a3, key, .keep_all = TRUE)

resolve_adm1 <- function(iso3, region) {
  if (is.na(region) || region == "" || is.na(iso3)) return(NA_character_)
  toks <- str_trim(str_split(region, ",")[[1]])
  cand <- a1_lookup %>% filter(adm0_a3 == iso3)
  if (!nrow(cand)) return(NA_character_)
  hit <- cand$adm1_name[match(str_to_lower(toks), cand$key)]
  hit <- hit[!is.na(hit)]
  if (length(hit) >= 1) hit[1] else NA_character_
}

iso <- iso %>%
  mutate(adm1_matched = map2_chr(iso3, region_or_state, resolve_adm1),
         unit_level = if_else(is.na(adm1_matched), "country", "admin1"),
         unit_id = if_else(unit_level == "admin1",
                           paste0(iso3, "::", adm1_matched),
                           paste0(iso3, "::<country>")),
         unit_name = if_else(unit_level == "admin1", adm1_matched, country))

message(sprintf("\n--- unit assignment: %d admin-1 units, %d country units, %d genomes",
                n_distinct(iso$unit_id[iso$unit_level == "admin1"]),
                n_distinct(iso$unit_id[iso$unit_level == "country"]), nrow(iso)))

# ---------------------------------------------------------------------------
# 4. Per-unit metrics
# ---------------------------------------------------------------------------
# Hurlbert rarefaction: the number of distinct acquired determinants expected if only
# RAREFY_M genomes had been sequenced from this unit. Raw richness rises with sampling
# effort - a unit with 900 genomes will always show more determinants than one with 30 -
# so raw counts cannot be compared between units. The rarefied value can, for units that
# reach the threshold.
rarefied_richness <- function(gene_counts, n_genomes, m = RAREFY_M) {
  gene_counts <- gene_counts[!is.na(gene_counts)]
  if (is.na(n_genomes) || n_genomes < m) return(NA_real_)
  if (!length(gene_counts)) return(0)
  sum(1 - exp(lchoose(n_genomes - gene_counts, m) - lchoose(n_genomes, m)))
}

acq_unit <- acq %>% inner_join(iso %>% select(isolate_id, unit_id), by = "isolate_id")

gene_tab <- acq_unit %>% distinct(unit_id, isolate_id, determinant) %>%
  count(unit_id, determinant, name = "k")

class_tab <- acq_unit %>%
  filter(!is.na(antimicrobial_class), antimicrobial_class != "") %>%
  distinct(unit_id, isolate_id, antimicrobial_class) %>%
  count(unit_id, antimicrobial_class, name = "k")

top_k <- function(name, count, k = 3) {
  o <- order(-count)
  n <- min(k, length(o))
  paste(sprintf("%s (%d)", name[o][seq_len(n)], count[o][seq_len(n)]), collapse = "; ")
}

base_tab <- iso %>%
  group_by(unit_id, unit_level, unit_name, iso3, country, continent) %>%
  summarise(
    n_genomes        = n(),
    n_acquired_pos   = sum(acquired_positive),
    n_carbapenemase  = sum(carbapenemase),
    mean_acquired_genes = round(mean(n_acquired_genes), 2),
    n_sequence_types = n_distinct(mlst_st[!is.na(mlst_st) & mlst_st != "" &
                                            mlst_st != "Unknown"]),
    dominant_st = {
      s <- mlst_st[!is.na(mlst_st) & mlst_st != "" & mlst_st != "Unknown"]
      if (!length(s)) NA_character_ else {
        tb <- sort(table(s), decreasing = TRUE)
        sprintf("%s (%d)", names(tb)[1], as.integer(tb)[1])
      }
    },
    n_with_year = sum(!is.na(collection_year)),
    year_min    = suppressWarnings(min(collection_year, na.rm = TRUE)),
    year_median = suppressWarnings(stats::median(collection_year, na.rm = TRUE)),
    year_max    = suppressWarnings(max(collection_year, na.rm = TRUE)),
    .groups = "drop") %>%
  mutate(across(c(year_min, year_median, year_max),
                ~ if_else(is.finite(.x), as.numeric(.x), NA_real_)),
         year_span = year_max - year_min)

gene_summary <- gene_tab %>%
  group_by(unit_id) %>%
  summarise(n_unique_acquired_genes = n(),
            dominant_determinants = top_k(determinant, k), .groups = "drop")

class_summary <- class_tab %>%
  group_by(unit_id) %>%
  summarise(n_acquired_classes = n(),
            major_classes = top_k(antimicrobial_class, k), .groups = "drop")

rare_summary <- gene_tab %>%
  left_join(base_tab %>% select(unit_id, n_genomes), by = "unit_id") %>%
  group_by(unit_id) %>%
  summarise(richness_rarefied = rarefied_richness(k, dplyr::first(n_genomes)),
            .groups = "drop")

unit_tab <- base_tab %>%
  left_join(gene_summary, by = "unit_id") %>%
  left_join(class_summary, by = "unit_id") %>%
  left_join(rare_summary, by = "unit_id") %>%
  mutate(n_unique_acquired_genes = replace_na(n_unique_acquired_genes, 0L),
         n_acquired_classes      = replace_na(n_acquired_classes, 0L),
         dominant_determinants   = replace_na(dominant_determinants, "none detected"),
         major_classes           = replace_na(major_classes, "none detected"),
         richness_rarefied = if_else(n_genomes >= RAREFY_M,
                                     replace_na(richness_rarefied, 0), NA_real_)) %>%
  rowwise() %>%
  mutate(pct_acquired = 100 * wilson_ci(n_acquired_pos, n_genomes)[["est"]],
         pct_acq_lo   = 100 * wilson_ci(n_acquired_pos, n_genomes)[["lo"]],
         pct_acq_hi   = 100 * wilson_ci(n_acquired_pos, n_genomes)[["hi"]],
         pct_carbapenemase = 100 * wilson_ci(n_carbapenemase, n_genomes)[["est"]]) %>%
  ungroup() %>%
  mutate(genes_per_genome = round(n_unique_acquired_genes / n_genomes, 3),
         reliability = case_when(
           n_genomes >= MIN_N    ~ sprintf("Estimate shown (n>=%d)", MIN_N),
           n_genomes >= MIN_SHOW ~ sprintf("Too few genomes (n=%d-%d)", MIN_SHOW, MIN_N - 1),
           TRUE                  ~ sprintf("Too few genomes (n<%d)", MIN_SHOW)),
         pct_shown = if_else(n_genomes >= MIN_N, pct_acquired, NA_real_))

# Per-unit temporal trend: a modelled slope where the data can carry one, never a
# comparison of a first-year percentage with a last-year percentage.
trend_for <- function(id) {
  d <- iso %>% filter(unit_id == id, !is.na(collection_year))
  none <- tibble(or_per_year = NA_real_, trend_p = NA_real_)
  if (nrow(d) < MIN_N || n_distinct(d$collection_year) < 5 ||
      n_distinct(d$acquired_positive) < 2) return(none)
  m <- try(suppressWarnings(glm(acquired_positive ~ collection_year, data = d,
                                family = binomial)), silent = TRUE)
  if (inherits(m, "try-error")) return(none)
  s <- summary(m)$coefficients
  if (!"collection_year" %in% rownames(s)) return(none)
  tibble(or_per_year = exp(s["collection_year", "Estimate"]),
         trend_p = s["collection_year", "Pr(>|z|)"])
}
trends <- map_dfr(unit_tab$unit_id, trend_for) %>% mutate(unit_id = unit_tab$unit_id)
unit_tab <- unit_tab %>% left_join(trends, by = "unit_id") %>%
  mutate(trend_q = p.adjust(trend_p, method = "BH"),
         or_per_year = round(or_per_year, 3))

message(sprintf("  temporal trend modelled for %d units (n>=%d and >=5 distinct years)",
                sum(!is.na(unit_tab$or_per_year)), MIN_N))

# ---------------------------------------------------------------------------
# 5. Attach geometry
# ---------------------------------------------------------------------------
adm1_geom <- admin1 %>%
  mutate(unit_id = paste0(adm0_a3, "::", adm1_name)) %>%
  select(unit_id) %>% group_by(unit_id) %>% summarise(.groups = "drop")

ctry_geom <- world %>%
  mutate(unit_id = paste0(iso_a3, "::<country>")) %>% select(unit_id)

geom_all <- bind_rows(adm1_geom, ctry_geom)
geom_keys <- geom_all %>% st_drop_geometry() %>% distinct(unit_id)

unmatched <- unit_tab %>% anti_join(geom_keys, by = "unit_id")
if (nrow(unmatched)) {
  message(sprintf("\n  %d units have no matching polygon and are absent from the spatial",
                  nrow(unmatched)))
  message("  layer; they remain in the attribute CSV so nothing is lost silently:")
  unmatched %>% arrange(desc(n_genomes)) %>% head(10) %>%
    pwalk(function(unit_id, n_genomes, ...)
      message(sprintf("    %-30s n=%d", unit_id, n_genomes)))
}

units_sf <- unit_tab %>%
  inner_join(geom_all, by = "unit_id") %>%
  st_as_sf(sf_column_name = "geometry") %>%
  validate_fix("assembled study units")

message(sprintf("\n--- spatial units assembled: %d (%d admin-1, %d country)",
                nrow(units_sf), sum(units_sf$unit_level == "admin1"),
                sum(units_sf$unit_level == "country")))
message(sprintf("  genomes represented: %d of %d", sum(units_sf$n_genomes), nrow(iso)))

st_write(units_sf, file.path(GEO, "spatial_units.gpkg"), delete_dsn = TRUE, quiet = TRUE)

# ---------------------------------------------------------------------------
# 6. Country-level partition - the single-level layer S14 evaluates
# ---------------------------------------------------------------------------
ctry_metrics <- iso %>%
  group_by(iso3, country, continent) %>%
  summarise(n_genomes = n(), n_acquired_pos = sum(acquired_positive),
            n_carbapenemase = sum(carbapenemase),
            n_sequence_types = n_distinct(mlst_st[!is.na(mlst_st) & mlst_st != "" &
                                                    mlst_st != "Unknown"]),
            .groups = "drop")

ctry_rare <- acq %>%
  select(-any_of("iso3")) %>%
  inner_join(iso %>% select(isolate_id, iso3), by = "isolate_id") %>%
  distinct(iso3, isolate_id, determinant) %>%
  count(iso3, determinant, name = "k") %>%
  left_join(ctry_metrics %>% select(iso3, n_genomes), by = "iso3") %>%
  group_by(iso3) %>%
  summarise(n_unique_acquired_genes = n(),
            richness_rarefied = rarefied_richness(k, dplyr::first(n_genomes)),
            .groups = "drop")

country_sf <- ctry_metrics %>%
  left_join(ctry_rare, by = "iso3") %>%
  mutate(n_unique_acquired_genes = replace_na(n_unique_acquired_genes, 0L)) %>%
  rowwise() %>%
  mutate(pct_acquired = 100 * wilson_ci(n_acquired_pos, n_genomes)[["est"]]) %>%
  ungroup() %>%
  inner_join(world %>% select(iso_a3), by = c("iso3" = "iso_a3")) %>%
  st_as_sf(sf_column_name = "geometry") %>%
  validate_fix("country partition")

st_write(country_sf, file.path(GEO, "spatial_units_country.gpkg"),
         delete_dsn = TRUE, quiet = TRUE)
message(sprintf("  country partition: %d units covering %d genomes (%d countries had no",
                nrow(country_sf), sum(country_sf$n_genomes),
                nrow(ctry_metrics) - nrow(country_sf)))
message("  matching Natural Earth polygon and are listed in the attribute export)")

# ---------------------------------------------------------------------------
# 7. Choropleths
# ---------------------------------------------------------------------------
# The world maps are drawn from the COUNTRY PARTITION, not from the two-level unit layer.
# Painting both levels on one map gives a country two different colours at once - the
# country-level value over its whole area, and the admin-1 value over the states that
# resolved - and leaves grey holes wherever a state fell below the display threshold even
# though the country-level estimate still covers it. The partition assigns every genome to
# exactly one non-overlapping polygon, which is what a choropleth needs.
#
# The admin-1 metrics are not lost: they are in spatial_units.gpkg, in map16, and in the
# national admin-1 maps produced by S11.
ctry_rob <- country_sf %>%
  mutate(pct_shown = if_else(n_genomes >= MIN_N, pct_acquired, NA_real_),
         richness_shown = if_else(n_genomes >= RAREFY_M, richness_rarefied, NA_real_),
         reliability = case_when(
           n_genomes >= MIN_N    ~ sprintf("Estimate shown (n>=%d)", MIN_N),
           n_genomes >= MIN_SHOW ~ sprintf("Too few genomes (n=%d-%d)", MIN_SHOW, MIN_N - 1),
           TRUE                  ~ sprintf("Too few genomes (n<%d)", MIN_SHOW))) %>%
  st_transform(CRS_ROBIN)

base_world <- world %>% st_transform(CRS_ROBIN)

world_map <- function(fill_var, name, option = "viridis", transform = "identity",
                      labels = waiver(), limits = NULL) {
  ggplot() +
    geom_sf(data = base_world, fill = "grey90", colour = "grey65", linewidth = 0.07) +
    geom_sf(data = ctry_rob, aes(fill = .data[[fill_var]]),
            colour = "grey45", linewidth = 0.08) +
    scale_fill_viridis_c(option = option, direction = -1, na.value = "grey90",
                         transform = transform, labels = labels, limits = limits,
                         guide = BAR_GUIDE(name)) +
    coord_sf(crs = CRS_ROBIN, expand = FALSE) +
    map_theme()
}

N_Q <- sum(country_sf$n_genomes >= MIN_N)

# --- map11: sampling effort
m11 <- world_map("n_genomes", "Genomes analysed (log scale)", "mako",
                 transform = "log10", labels = label_number(accuracy = 1)) +
  lab_wrapped(FIG_W["double"],
    "Genomes analysed per country",
    sprintf("%s genomes from %d countries; sub-national detail for the %d first-level administrative units that resolved is in map16 and in spatial_units.gpkg",
            comma(sum(country_sf$n_genomes)), nrow(country_sf),
            sum(units_sf$unit_level == "admin1")),
    "Sampling effort differs between countries by more than three orders of magnitude; read every later map against this one.")
save_fig(enforce_layout(m11, "bar"), "map11_units_sampling_effort",
         width = FIG_W["double"], height = 108)

# --- map12: proportion acquired, gated on denominator
m12 <- world_map("pct_shown", "Genomes carrying an acquired determinant (%)",
                 "rocket", limits = c(0, 100)) +
  lab_wrapped(FIG_W["double"],
    "Proportion of genomes carrying an acquired AMR determinant",
    sprintf("Coloured only where the country holds at least %d analysed genomes; %d of %d countries qualify",
            MIN_N, N_Q, nrow(country_sf)),
    NOTE_BASE)
save_fig(enforce_layout(m12, "bar"), "map12_units_proportion_acquired",
         width = FIG_W["double"], height = 114)

# --- map13: rarefied determinant richness
m13 <- world_map("richness_shown",
                 sprintf("Expected distinct acquired determinants per %d genomes", RAREFY_M),
                 "viridis") +
  lab_wrapped(FIG_W["double"],
    "Diversity of acquired AMR determinants, corrected for sampling effort",
    sprintf("Hurlbert rarefaction to %d genomes; shown only for the %d countries that reach that size",
            RAREFY_M, sum(country_sf$n_genomes >= RAREFY_M)),
    paste("Raw determinant counts rise with the number of genomes sequenced, so they cannot be compared between countries.",
          "This is the number of distinct acquired determinants expected if every country had contributed the same number of genomes.",
          sep = "\n"))
save_fig(enforce_layout(m13, "bar"), "map13_units_rarefied_richness",
         width = FIG_W["double"], height = 114)

# --- map14: evidence class, categorical, Okabe-Ito
EV_LEVELS <- c(sprintf("Estimate shown (n>=%d)", MIN_N),
               sprintf("Too few genomes (n=%d-%d)", MIN_SHOW, MIN_N - 1),
               sprintf("Too few genomes (n<%d)", MIN_SHOW),
               "No genomes (no data)")
EV_COLS <- setNames(c(CAT_COLS[3], CAT_COLS[1], CAT_COLS[4], "grey90"), EV_LEVELS)

m14 <- ggplot() +
  geom_sf(data = base_world, aes(fill = "No genomes (no data)"),
          colour = "grey65", linewidth = 0.07) +
  geom_sf(data = ctry_rob %>% mutate(ev = factor(reliability, levels = EV_LEVELS)),
          aes(fill = ev), colour = "grey45", linewidth = 0.08) +
  scale_fill_manual(values = EV_COLS, name = NULL, drop = FALSE,
                    guide = guide_legend(nrow = 2, byrow = TRUE)) +
  coord_sf(crs = CRS_ROBIN, expand = FALSE) +
  map_theme() +
  lab_wrapped(FIG_W["double"],
    "What evidence each country can actually support",
    "The denominator behind every frequency estimate, mapped directly",
    paste("A country is coloured on a frequency scale only in the first category.",
          "The thin categories are mapped rather than left blank, so a reader can see where the collection is sparse instead of inferring it.",
          sep = "\n"))
save_fig(enforce_layout(m14, "key"), "map14_units_evidence_class",
         width = FIG_W["double"], height = 112)

# --- map15: sequence-type diversity
m15 <- world_map("n_sequence_types", "Distinct sequence types observed", "mako") +
  lab_wrapped(FIG_W["double"],
    "Lineage diversity per country",
    "Distinct MLST sequence types among analysed genomes",
    paste("Unlike the determinant-richness map, this count is NOT rarefied: it rises with the number of genomes sequenced.",
          "It describes what was sampled and is not a comparison of lineage diversity between countries.",
          sep = "\n"))
save_fig(enforce_layout(m15, "bar"), "map15_units_sequence_type_diversity",
         width = FIG_W["double"], height = 114)

# --- map16: every unit with an interpretable denominator, ranked, BOTH levels
# Not a map: a ranked interval plot, where the two unit levels can appear together
# without the overlap problem that rules them out of a choropleth.
top_units <- units_sf %>% st_drop_geometry() %>%
  filter(n_genomes >= MIN_N) %>%
  mutate(label = if_else(unit_level == "admin1",
                         paste0(unit_name, ", ", country), unit_name))

m16 <- ggplot(top_units, aes(x = pct_acquired, y = fct_reorder(label, pct_acquired))) +
  geom_linerange(aes(xmin = pct_acq_lo, xmax = pct_acq_hi),
                 linewidth = 0.4, colour = "grey55") +
  geom_point(aes(fill = unit_level, size = n_genomes), shape = 21,
             colour = "grey20", stroke = 0.2) +
  scale_fill_manual(values = setNames(CAT_COLS[c(2, 6)], c("admin1", "country")),
                    labels = c(admin1 = "First-level administrative unit",
                               country = "Country (sub-national location not recorded)"),
                    name = NULL,
                    guide = guide_legend(nrow = 2, order = 1,
                                         override.aes = list(size = 2.6))) +
  scale_size_area(max_size = 4.4, breaks = c(30, 100, 300, 1000),
                  name = "Genomes analysed",
                  guide = guide_legend(nrow = 1, order = 2, title.position = "top")) +
  scale_x_continuous(limits = c(0, 100), breaks = seq(0, 100, 25),
                     labels = function(x) paste0(x, "%"),
                     expand = expansion(mult = c(0.01, 0.03))) +
  labs(x = "Genomes carrying an acquired AMR determinant", y = NULL) +
  lab_wrapped(FIG_W["double"],
    "Acquired AMR frequency in every unit with an interpretable denominator",
    sprintf("All %d units with at least %d analysed genomes; bars are 95%% Wilson confidence intervals. A country row holds only the genomes whose sub-national location was not recorded, so it does not double-count the administrative units listed separately.",
            nrow(top_units), MIN_N),
    paste("Every frequency is acquired-determinant-positive genomes / genomes analysed from that unit.",
          "Units below the threshold are omitted here and reported in map_data_spatial_units.csv with their denominators.",
          "Submitted-genome convenience sample, not population prevalence; genotype, not phenotype.",
          sep = "\n")) +
  theme(panel.grid.major.y = element_blank(),
        axis.text.y = element_text(size = 6.3))
save_fig(enforce_layout(m16, "key"), "map16_units_ranked_frequency",
         width = FIG_W["double"], height = 155)

# --- map17: how far sub-national resolution actually reaches
cover <- iso %>%
  group_by(country, iso3) %>%
  summarise(n_genomes = n(),
            n_resolved = sum(unit_level == "admin1"),
            n_units = n_distinct(unit_id[unit_level == "admin1"]),
            .groups = "drop") %>%
  filter(n_genomes >= MIN_N) %>%
  mutate(pct_resolved = 100 * n_resolved / n_genomes) %>%
  arrange(desc(pct_resolved))

m17 <- ggplot(cover, aes(x = pct_resolved, y = fct_reorder(country, pct_resolved))) +
  geom_col(aes(fill = n_units > 0), width = 0.72) +
  geom_text(aes(label = sprintf("%d/%d", n_resolved, n_genomes)),
            hjust = -0.18, size = 2.1, colour = "grey30") +
  scale_fill_manual(values = setNames(c(CAT_COLS[2], "grey75"), c("TRUE", "FALSE")),
                    labels = c(`TRUE` = "at least one administrative unit resolved",
                               `FALSE` = "no sub-national detail available"),
                    name = NULL, guide = guide_legend(nrow = 2)) +
  scale_x_continuous(limits = c(0, 100), breaks = seq(0, 100, 25),
                     labels = function(x) paste0(x, "%"),
                     expand = expansion(mult = c(0.01, 0.1))) +
  labs(x = "Genomes resolved to an administrative unit", y = NULL) +
  lab_wrapped(FIG_W["onehalf"],
    "How far sub-national resolution reaches",
    sprintf("Countries with at least %d analysed genomes; label is resolved / analysed", MIN_N),
    paste("A genome is placed in an administrative unit only when its recorded region string matches that unit's name or postal code exactly.",
          "City and hospital names are left at country level rather than being geocoded to the state that contains them.",
          sep = "\n")) +
  theme(panel.grid.major.y = element_blank())
save_fig(enforce_layout(m17, "key", FIG_W["onehalf"]), "map17_admin1_coverage",
         width = FIG_W["onehalf"], height = 120)

# ---------------------------------------------------------------------------
# 8. Export the exact data behind every map
# ---------------------------------------------------------------------------
write_csv(unit_tab %>%
            select(unit_id, unit_level, unit_name, iso3, country, continent,
                   n_genomes, n_acquired_pos, pct_acquired, pct_acq_lo, pct_acq_hi,
                   n_carbapenemase, pct_carbapenemase, mean_acquired_genes,
                   n_unique_acquired_genes, genes_per_genome, richness_rarefied,
                   n_acquired_classes, major_classes, dominant_determinants,
                   n_sequence_types, dominant_st,
                   n_with_year, year_min, year_median, year_max, year_span,
                   or_per_year, trend_p, trend_q, reliability),
          file.path(GEO, "map_data_spatial_units.csv"))

message("\n--- units with the largest denominators")
units_sf %>% st_drop_geometry() %>% arrange(desc(n_genomes)) %>% head(12) %>%
  pwalk(function(unit_name, unit_level, n_genomes, pct_acquired,
                 n_unique_acquired_genes, n_sequence_types, ...)
    message(sprintf("    %-26s %-8s n=%4d  acquired %5.1f%%  genes %3d  STs %3d",
                    substr(unit_name, 1, 26), unit_level, n_genomes, pct_acquired,
                    n_unique_acquired_genes, n_sequence_types)))

message("\n  written:")
message("    geodata/spatial_units.gpkg, spatial_units_country.gpkg")
message("    geodata/map_data_spatial_units.csv")
message("    figures/map11 .. map16  (PDF + JPG + TIFF)")
message("S13 complete.")
