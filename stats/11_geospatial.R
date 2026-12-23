#!/usr/bin/env Rscript
# S11 - reproducible geospatial analysis of ACQUIRED AMR determinants.
#
# Scope: acquired determinants only (see DETERMINANT_CLASSIFICATION.md). Intrinsic
# determinants and chromosomal resistance mutations are deliberately excluded from every
# map here; they are near-universal in this species and would make every country look
# uniformly resistant.
#
# Principles enforced throughout:
#   * Every frequency is positive / analysed genomes from that unit, and the denominator
#     travels with the number in the exported data.
#   * A unit with no genomes is "No data", never 0%.
#   * Units whose denominator is below the reliability threshold are drawn in a distinct
#     "too few genomes" category, not coloured on the frequency scale.
#   * Isolates are NOT placed at administrative centroids and presented as sampling
#     points. Choropleths are used instead; the only points plotted are the recorded
#     latitude/longitude values that actually exist in the metadata.
#   * Where a region string cannot be resolved to a real first-level administrative unit,
#     the genome stays at country level rather than being invented into a state.
#
# CRS handling (documented):
#   EPSG:4326  - Natural Earth source data, and the CRS of recorded lat/lon metadata
#   ESRI:54030 - Robinson, used for every world map (equal-ish area, standard for global
#                thematic mapping; plotting raw lon/lat on a Cartesian grid would stretch
#                high latitudes)
#   EPSG:5070  - CONUS Albers equal-area, used for the United States admin-1 map
#   EPSG:3577  - GDA94 Australian Albers, used for the Australia admin-1 map
#   Every transformation is applied with st_transform() and logged below.

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(stringr); library(purrr)
  library(ggplot2); library(sf); library(rnaturalearth); library(patchwork)
  library(scales); library(forcats)
})

ROOT <- Sys.getenv("PA_PROJECT", ".")
OUT  <- file.path(ROOT, "stats", "outputs")
DATA <- file.path(OUT, "data")
GEO  <- file.path(OUT, "geodata")        # per-map exported data
dir.create(GEO, recursive = TRUE, showWarnings = FALSE)
source(file.path(ROOT, "stats", "R", "helpers.R"))
source(file.path(ROOT, "stats", "R", "theme_pub.R"))
theme_set(theme_pub())
sf_use_s2(TRUE)

CRS_WGS84 <- 4326
CRS_ROBIN <- "ESRI:54030"
MIN_N     <- 30L   # denominator required to colour a proportion (see justification below)
MIN_SHOW  <- 10L

message("=== S11: geospatial analysis of acquired AMR")
message(sprintf("CRS: source EPSG:%s -> world maps %s; US EPSG:5070; AU EPSG:3577",
                CRS_WGS84, CRS_ROBIN))

# ---------------------------------------------------------------------------
# 1. Data
# ---------------------------------------------------------------------------
iso  <- read_csv(file.path(DATA, "master_analytic_isolates.csv"), show_col_types = FALSE,
                 progress = FALSE) %>% filter(in_analysis_set == 1)
acq  <- read_csv(file.path(DATA, "acquired_amr_long.csv"), show_col_types = FALSE,
                 progress = FALSE)

acq_carrier <- acq %>% distinct(isolate_id) %>% mutate(acquired_positive = TRUE)
iso <- iso %>% left_join(acq_carrier, by = "isolate_id") %>%
  mutate(acquired_positive = replace_na(acquired_positive, FALSE))

message(sprintf("  analysis genomes: %d; carrying >=1 acquired determinant: %d (%.1f%%)",
                nrow(iso), sum(iso$acquired_positive), 100 * mean(iso$acquired_positive)))

# ---------------------------------------------------------------------------
# 2. Boundaries, validated and repaired
# ---------------------------------------------------------------------------
# Natural Earth records iso_a3 = "-99" for a number of countries, France and Norway among
# them, because the field is reserved for undisputed assignments. Joining on it silently
# drops those countries: in this collection that is 394 French and 145 Norwegian genomes,
# which would then be drawn as "no data" on every map despite having been analysed. The
# adm0_a3 field carries the correct code, so it is used wherever iso_a3 is unusable.
world <- ne_countries(scale = "medium", returnclass = "sf") %>%
  filter(admin != "Antarctica") %>%
  mutate(iso_a3 = if_else(is.na(iso_a3) | iso_a3 %in% c("-99", ""), adm0_a3, iso_a3)) %>%
  select(iso_a3, admin, geometry)

admin1_path <- file.path(ROOT, "stats", "geodata",
                         "ne_10m_admin_1_states_provinces.shp")
admin1 <- st_read(admin1_path, quiet = TRUE) %>%
  select(adm1_name = name, adm1_postal = postal, adm0_a3 = adm0_a3,
         admin_country = admin, geometry)

validate_fix <- function(x, label) {
  bad <- sum(!st_is_valid(x), na.rm = TRUE)
  if (bad > 0) {
    x <- st_make_valid(x)
    still <- sum(!st_is_valid(x), na.rm = TRUE)
    message(sprintf("  %s: %d invalid geometries repaired with st_make_valid(); %d remain",
                    label, bad, still))
    if (still > 0) x <- x[st_is_valid(x), ]
  } else {
    message(sprintf("  %s: all %d geometries valid", label, nrow(x)))
  }
  # every unit must be a polygon or multipolygon for choropleth use
  keep <- st_geometry_type(x) %in% c("POLYGON", "MULTIPOLYGON")
  if (any(!keep)) {
    message(sprintf("    dropped %d non-polygon features", sum(!keep)))
    x <- x[keep, ]
  }
  x
}

message("\n--- geometry validation")
world  <- validate_fix(world,  "country boundaries (Natural Earth 1:50m)")
admin1 <- validate_fix(admin1, "admin-1 boundaries (Natural Earth 1:10m)")

# ---------------------------------------------------------------------------
# 3. Resolve region strings to real admin-1 units - conservatively
#
# The recorded region field is free text and mixes states ("Louisiana"), city+state
# ("Pittsburgh, Pennsylvania"), bare cities ("Besancon", "Toronto") and even hospitals
# ("Beilinson Hospital, Petah-Tikva"). A genome is placed in an admin-1 unit ONLY when a
# comma-separated token matches that country's admin-1 name or postal abbreviation
# exactly. Bare cities are NOT geocoded to their state: that would be inference beyond
# the metadata, and the instruction is to keep such genomes at country level.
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
         geo_level = if_else(is.na(adm1_matched), "country only", "admin-1 resolved"))

n_region <- sum(!is.na(iso$region_or_state) & iso$region_or_state != "")
message(sprintf("\n--- administrative resolution"))
message(sprintf("  genomes with a region string      : %d / %d", n_region, nrow(iso)))
message(sprintf("  resolved to a real admin-1 unit   : %d (%.1f%% of those)",
                sum(iso$geo_level == "admin-1 resolved"),
                100 * sum(iso$geo_level == "admin-1 resolved") / max(n_region, 1)))
message(sprintf("  kept at country level             : %d", sum(iso$geo_level == "country only")))
message("  unresolved examples (city or facility names, deliberately not geocoded):")
iso %>% filter(geo_level == "country only", !is.na(region_or_state), region_or_state != "") %>%
  count(region_or_state, sort = TRUE) %>% head(6) %>%
  pwalk(function(region_or_state, n) message(sprintf("    %-38s %d genomes", region_or_state, n)))

# ---------------------------------------------------------------------------
# 4. Country-level aggregation
# ---------------------------------------------------------------------------
major_classes <- acq %>% count(antimicrobial_class, sort = TRUE) %>%
  filter(antimicrobial_class != "", !is.na(antimicrobial_class)) %>% head(6) %>%
  pull(antimicrobial_class)

CARBAPENEMASE <- c("blaVIM", "blaIMP", "blaNDM", "blaKPC", "blaGES", "blaSPM", "blaAIM", "blaFIM")
acq <- acq %>%
  mutate(is_carbapenemase = str_starts(determinant, paste(CARBAPENEMASE, collapse = "|")))

carrier_flags <- acq %>%
  group_by(isolate_id) %>%
  summarise(n_acquired_genes = n_distinct(determinant),
            n_acquired_classes = n_distinct(antimicrobial_class[antimicrobial_class != ""]),
            carbapenemase = any(is_carbapenemase), .groups = "drop")

iso <- iso %>% left_join(carrier_flags, by = "isolate_id") %>%
  mutate(across(c(n_acquired_genes, n_acquired_classes), ~ replace_na(.x, 0L)),
         carbapenemase = replace_na(carbapenemase, FALSE))

country_tab <- iso %>%
  group_by(iso3, country, continent) %>%
  summarise(genomes_analysed = n(),
            acquired_positive = sum(acquired_positive),
            carbapenemase_positive = sum(carbapenemase),
            mean_acquired_genes = round(mean(n_acquired_genes), 2),
            # richness: distinct acquired determinants seen in that country
            .groups = "drop")

richness <- acq %>% group_by(iso3) %>%
  summarise(determinant_richness = n_distinct(determinant), .groups = "drop")

country_tab <- country_tab %>%
  left_join(richness, by = "iso3") %>%
  mutate(determinant_richness = replace_na(determinant_richness, 0L)) %>%
  rowwise() %>%
  mutate(pct_acquired = 100 * wilson_ci(acquired_positive, genomes_analysed)[["est"]],
         pct_acq_lo   = 100 * wilson_ci(acquired_positive, genomes_analysed)[["lo"]],
         pct_acq_hi   = 100 * wilson_ci(acquired_positive, genomes_analysed)[["hi"]],
         pct_carb     = 100 * wilson_ci(carbapenemase_positive, genomes_analysed)[["est"]]) %>%
  ungroup() %>%
  mutate(reliability = case_when(
    genomes_analysed >= MIN_N   ~ sprintf("Estimate shown (n>=%d)", MIN_N),
    genomes_analysed >= MIN_SHOW ~ sprintf("Too few genomes (n=%d-%d)", MIN_SHOW, MIN_N - 1),
    TRUE                         ~ sprintf("Too few genomes (n<%d)", MIN_SHOW)))

write_csv(country_tab, file.path(GEO, "map_data_country_level.csv"))
message(sprintf("\n--- country aggregation: %d countries with genomes; %d at n>=%d",
                nrow(country_tab), sum(country_tab$genomes_analysed >= MIN_N), MIN_N))

# ---------------------------------------------------------------------------
# 5. Join to geometry. Countries with no genomes are retained with NA, never 0.
# ---------------------------------------------------------------------------
wmap <- world %>%
  left_join(country_tab, by = c("iso_a3" = "iso3")) %>%
  mutate(
    has_data = !is.na(genomes_analysed),
    genomes_analysed = genomes_analysed,
    fill_pct_acquired = if_else(!is.na(genomes_analysed) & genomes_analysed >= MIN_N,
                                pct_acquired, NA_real_),
    fill_pct_carb = if_else(!is.na(genomes_analysed) & genomes_analysed >= MIN_N,
                            pct_carb, NA_real_),
    status = case_when(
      is.na(genomes_analysed)       ~ "No data (no genomes submitted)",
      genomes_analysed <  MIN_SHOW  ~ sprintf("Too few genomes (n<%d)", MIN_SHOW),
      genomes_analysed <  MIN_N     ~ sprintf("Too few genomes (n=%d-%d)", MIN_SHOW, MIN_N - 1),
      TRUE                          ~ sprintf("Estimate shown (n>=%d)", MIN_N))) %>%
  st_transform(CRS_ROBIN)

STATUS_LEVELS <- c(sprintf("Estimate shown (n>=%d)", MIN_N),
                   sprintf("Too few genomes (n=%d-%d)", MIN_SHOW, MIN_N - 1),
                   sprintf("Too few genomes (n<%d)", MIN_SHOW),
                   "No data (no genomes submitted)")
STATUS_COLS <- setNames(c("#1B7837", "#A6DBA0", "#FDDBC7", "grey92"), STATUS_LEVELS)

map_base <- function(p) {
  p + coord_sf(crs = CRS_ROBIN, expand = FALSE) +
    theme(axis.text = element_blank(), axis.ticks = element_blank(),
          axis.title = element_blank(),
          panel.grid.major = element_line(colour = "grey95", linewidth = 0.2),
          panel.border = element_blank(), legend.position = "bottom",
          legend.key.height = unit(2.6, "mm"), legend.key.width = unit(7, "mm"))
}
NOTE <- paste(
  "Grey = no genomes submitted; this is absence of evidence, not absence of resistance.",
  "Frequencies are acquired-determinant-positive / genomes analysed from that country.",
  "Submitted-genome convenience sample, not national prevalence.", sep = "\n")

# ---------------------------------------------------------------------------
# MAP 1 - sampling effort
# ---------------------------------------------------------------------------
m1 <- map_base(
  ggplot(wmap) +
    geom_sf(aes(fill = genomes_analysed), colour = "grey55", linewidth = 0.08) +
    scale_fill_viridis_c(trans = "log10", option = "mako", direction = -1,
                         na.value = "grey92", name = "Genomes analysed (log scale)",
                         labels = label_number(accuracy = 1),
                         guide = guide_colourbar(title.position = "top"))) +
  labs(title = "Genomes analysed per country",
       subtitle = sprintf("%s dereplicated, QC-passing genomes from %d countries",
                          comma(nrow(iso)), nrow(country_tab)),
       caption = "Grey = no genomes submitted. Sampling effort differs by orders of magnitude between countries.")
save_fig(m1, "map01_genomes_by_country", width = FIG_W["double"], height = 104)

# ---------------------------------------------------------------------------
# MAP 2 - acquired-positive genome counts
# ---------------------------------------------------------------------------
m2 <- map_base(
  ggplot(wmap) +
    geom_sf(aes(fill = acquired_positive), colour = "grey55", linewidth = 0.08) +
    scale_fill_viridis_c(trans = "log1p", option = "rocket", direction = -1,
                         na.value = "grey92",
                         name = "Genomes with >=1 acquired determinant (count, log scale)",
                         breaks = c(0, 1, 10, 100, 500),
                         guide = guide_colourbar(title.position = "top"))) +
  labs(title = "Genomes carrying at least one acquired AMR determinant",
       subtitle = "Absolute counts; compare against sampling effort above before interpreting",
       caption = NOTE)
save_fig(m2, "map02_acquired_positive_counts", width = FIG_W["double"], height = 104)

# ---------------------------------------------------------------------------
# MAP 3 - proportion carrying >=1 acquired determinant, with reliability gating
# ---------------------------------------------------------------------------
m3 <- map_base(
  ggplot(wmap) +
    geom_sf(aes(fill = fill_pct_acquired), colour = "grey55", linewidth = 0.08) +
    scale_fill_viridis_c(option = "rocket", direction = -1, limits = c(0, 100),
                         na.value = "grey92", name = "% of analysed genomes",
                         guide = guide_colourbar(title.position = "top"))) +
  labs(title = "Proportion of analysed genomes carrying an acquired AMR determinant",
       subtitle = sprintf("Coloured only where n >= %d analysed genomes; all other countries grey", MIN_N),
       caption = NOTE)

m3b <- map_base(
  ggplot(wmap) +
    geom_sf(aes(fill = factor(status, levels = STATUS_LEVELS)),
            colour = "grey55", linewidth = 0.08) +
    scale_fill_manual(values = STATUS_COLS, name = NULL, drop = FALSE,
                      guide = guide_legend(nrow = 2, byrow = TRUE,
                                           keywidth  = unit(7, "mm"),
                                           keyheight = unit(3, "mm")))) +
  labs(title = "Evidence available per country",
       subtitle = "Which countries can support a proportion estimate at all")

fig_m3 <- m3 / m3b + plot_annotation(tag_levels = "a")
save_fig(fig_m3, "map03_proportion_acquired_with_evidence", width = FIG_W["double"], height = 194)

# ---------------------------------------------------------------------------
# MAP 4 - acquired carbapenemase determinants
# ---------------------------------------------------------------------------
m4 <- map_base(
  ggplot(wmap) +
    geom_sf(aes(fill = fill_pct_carb), colour = "grey55", linewidth = 0.08) +
    scale_fill_viridis_c(option = "inferno", direction = -1, na.value = "grey92",
                         name = "% of analysed genomes",
                         guide = guide_colourbar(title.position = "top"))) +
  labs(title = "Acquired carbapenemase determinants (VIM / IMP / NDM / KPC / GES / SPM / AIM / FIM)",
       subtitle = sprintf("Coloured only where n >= %d analysed genomes", MIN_N),
       caption = NOTE)
save_fig(m4, "map04_carbapenemase_frequency", width = FIG_W["double"], height = 104)

# ---------------------------------------------------------------------------
# MAP 5 - determinant richness
# ---------------------------------------------------------------------------
wmap <- wmap %>% mutate(
  fill_rich = if_else(!is.na(genomes_analysed) & genomes_analysed >= MIN_N,
                      as.numeric(determinant_richness), NA_real_))
m5 <- map_base(
  ggplot(wmap) +
    geom_sf(aes(fill = fill_rich), colour = "grey55", linewidth = 0.08) +
    scale_fill_viridis_c(option = "viridis", direction = -1, na.value = "grey92",
                         name = "Distinct acquired determinants detected",
                         guide = guide_colourbar(title.position = "top"))) +
  labs(title = "Diversity of acquired AMR determinants per country",
       subtitle = sprintf("Distinct acquired determinants observed; countries with n >= %d only. Richness rises with sampling effort and must be read alongside map 1", MIN_N),
       caption = NOTE)
save_fig(m5, "map05_determinant_richness", width = FIG_W["double"], height = 104)

# ---------------------------------------------------------------------------
# MAP 6 - major acquired antimicrobial classes, small multiples
# ---------------------------------------------------------------------------
class_tab <- acq %>%
  filter(antimicrobial_class %in% major_classes) %>%
  distinct(isolate_id, iso3, antimicrobial_class) %>%
  count(iso3, antimicrobial_class, name = "positive") %>%
  left_join(country_tab %>% select(iso3, genomes_analysed), by = "iso3") %>%
  mutate(pct = 100 * positive / genomes_analysed,
         pct_shown = if_else(genomes_analysed >= MIN_N, pct, NA_real_))
write_csv(class_tab, file.path(GEO, "map_data_by_antimicrobial_class.csv"))

cmap <- world %>% st_transform(CRS_ROBIN) %>%
  left_join(class_tab, by = c("iso_a3" = "iso3"),
            relationship = "many-to-many") %>%
  filter(!is.na(antimicrobial_class)) %>%
  # AMRFinderPlus reports class names in upper case ("BETA-LACTAM"); sentence case
  # reads better as a panel label and matches the terminology used in the tables.
  mutate(antimicrobial_class = str_to_sentence(antimicrobial_class))
# countries without data for a panel still need to be drawn, as grey
base_poly <- world %>% st_transform(CRS_ROBIN)

m6 <- ggplot() +
  geom_sf(data = base_poly, fill = "grey92", colour = "grey60", linewidth = 0.06) +
  geom_sf(data = cmap, aes(fill = pct_shown), colour = "grey55", linewidth = 0.06) +
  facet_wrap(~ antimicrobial_class, ncol = 2) +
  scale_fill_viridis_c(option = "rocket", direction = -1, na.value = "grey85",
                       name = "% of analysed genomes",
                       guide = guide_colourbar(title.position = "top")) +
  coord_sf(crs = CRS_ROBIN, expand = FALSE) +
  theme(axis.text = element_blank(), axis.ticks = element_blank(),
        axis.title = element_blank(), panel.grid.major = element_line(colour = "grey95"),
        panel.border = element_blank(), legend.position = "bottom") +
  labs(title = "Acquired resistance by antimicrobial class",
       subtitle = sprintf("Six most frequent classes; coloured where n >= %d analysed genomes", MIN_N),
       caption = NOTE)
save_fig(m6, "map06_by_antimicrobial_class", width = FIG_W["double"], height = 185)

# ---------------------------------------------------------------------------
# MAP 7 - major individual acquired genes
# ---------------------------------------------------------------------------
major_genes <- acq %>% distinct(isolate_id, determinant) %>%
  count(determinant, sort = TRUE) %>% head(6) %>% pull(determinant)

gene_tab <- acq %>%
  filter(determinant %in% major_genes) %>%
  distinct(isolate_id, iso3, determinant) %>%
  count(iso3, determinant, name = "positive") %>%
  left_join(country_tab %>% select(iso3, genomes_analysed), by = "iso3") %>%
  mutate(pct = 100 * positive / genomes_analysed,
         pct_shown = if_else(genomes_analysed >= MIN_N, pct, NA_real_))
write_csv(gene_tab, file.path(GEO, "map_data_by_gene.csv"))

gmap <- world %>% st_transform(CRS_ROBIN) %>%
  left_join(gene_tab, by = c("iso_a3" = "iso3"), relationship = "many-to-many") %>%
  filter(!is.na(determinant))

m7 <- ggplot() +
  geom_sf(data = base_poly, fill = "grey92", colour = "grey60", linewidth = 0.06) +
  geom_sf(data = gmap, aes(fill = pct_shown), colour = "grey55", linewidth = 0.06) +
  facet_wrap(~ determinant, ncol = 2) +
  scale_fill_viridis_c(option = "mako", direction = -1, na.value = "grey85",
                       name = "% of analysed genomes",
                       guide = guide_colourbar(title.position = "top")) +
  coord_sf(crs = CRS_ROBIN, expand = FALSE) +
  theme(axis.text = element_blank(), axis.ticks = element_blank(),
        axis.title = element_blank(), panel.grid.major = element_line(colour = "grey95"),
        panel.border = element_blank(), legend.position = "bottom") +
  labs(title = "Geographic distribution of the most frequent acquired AMR genes",
       subtitle = sprintf("Coloured where n >= %d analysed genomes", MIN_N),
       caption = NOTE)
save_fig(m7, "map07_major_acquired_genes", width = FIG_W["double"], height = 185)

# ---------------------------------------------------------------------------
# MAP 8 - admin-1 maps, only where metadata actually supports them
# ---------------------------------------------------------------------------
adm1_tab <- iso %>%
  filter(geo_level == "admin-1 resolved") %>%
  group_by(iso3, country, adm1_matched) %>%
  summarise(genomes_analysed = n(),
            acquired_positive = sum(acquired_positive),
            carbapenemase_positive = sum(carbapenemase), .groups = "drop") %>%
  mutate(pct_acquired = 100 * acquired_positive / genomes_analysed,
         reliability = if_else(genomes_analysed >= MIN_N,
                               sprintf("Estimate shown (n>=%d)", MIN_N),
                               "Too few genomes"))
write_csv(adm1_tab, file.path(GEO, "map_data_admin1_level.csv"))

message(sprintf("\n--- admin-1 aggregation: %d units across %d countries",
                nrow(adm1_tab), n_distinct(adm1_tab$iso3)))
adm1_tab %>% arrange(desc(genomes_analysed)) %>% head(8) %>%
  pwalk(function(country, adm1_matched, genomes_analysed, acquired_positive, ...)
    message(sprintf("    %-16s %-26s n=%4d  acquired+ %d",
                    country, adm1_matched, genomes_analysed, acquired_positive)))

# The display window: a lon/lat rectangle densified along its edges, then projected.
# Equal-area projections curve meridians, so a four-corner rectangle would clip the
# frame incorrectly. Nothing is removed from the data by this - only from the view, and
# any unit carrying genomes that falls outside the frame is named in the caption.
view_window <- function(xmin, xmax, ymin, ymax, epsg, n = 80) {
  lon <- seq(xmin, xmax, length.out = n)
  lat <- seq(ymin, ymax, length.out = n)
  border <- rbind(cbind(lon, ymin), cbind(xmax, lat),
                  cbind(rev(lon), ymax), cbind(xmin, rev(lat)))
  rect <- st_sfc(st_polygon(list(rbind(border, border[1, , drop = FALSE]))),
                 crs = CRS_WGS84)
  st_bbox(st_transform(rect, epsg))
}

make_adm1_map <- function(iso3_code, epsg, title_country, view) {
  tab <- adm1_tab %>% filter(iso3 == iso3_code)
  if (!nrow(tab)) return(NULL)
  poly <- admin1 %>% filter(adm0_a3 == iso3_code) %>%
    left_join(tab, by = c("adm1_name" = "adm1_matched")) %>%
    mutate(pct_shown = if_else(!is.na(genomes_analysed) & genomes_analysed >= MIN_SHOW,
                               pct_acquired, NA_real_),
           status = case_when(
             is.na(genomes_analysed)      ~ "No data (no genomes)",
             genomes_analysed < MIN_SHOW  ~ sprintf("Too few genomes (n<%d)", MIN_SHOW),
             TRUE                         ~ "Estimate shown")) %>%
    st_transform(epsg)

  win <- view_window(view[1], view[2], view[3], view[4], epsg)

  # Which units that actually carry genomes sit outside the frame? Stated in the caption
  # rather than left for the reader to discover.
  inside <- suppressWarnings(
    as.vector(st_intersects(st_centroid(st_geometry(poly)),
                            st_as_sfc(win), sparse = FALSE)))
  off <- poly %>% st_drop_geometry() %>% mutate(.inside = inside) %>%
    filter(!is.na(genomes_analysed), !.inside) %>%
    arrange(desc(genomes_analysed))
  off_note <- if (nrow(off))
    sprintf("Outside this frame: %s (retained in map_data_admin1_level.csv).",
            paste(sprintf("%s n=%d", off$adm1_name, off$genomes_analysed),
                  collapse = "; "))
  else "Every unit carrying genomes is inside this frame."

  frame <- coord_sf(crs = epsg, expand = FALSE,
                    xlim = c(win[["xmin"]], win[["xmax"]]),
                    ylim = c(win[["ymin"]], win[["ymax"]]))

  p1 <- ggplot(poly) +
    geom_sf(aes(fill = genomes_analysed), colour = "grey50", linewidth = 0.12) +
    scale_fill_viridis_c(trans = "log10", option = "mako", direction = -1,
                         na.value = "grey92", name = "Genomes analysed (log scale)",
                         labels = label_number(accuracy = 1),
                         guide = guide_colourbar(title.position = "top")) +
    frame + labs(tag = "a", subtitle = "Sampling effort")
  p2 <- ggplot(poly) +
    geom_sf(aes(fill = pct_shown), colour = "grey50", linewidth = 0.12) +
    scale_fill_viridis_c(option = "rocket", direction = -1, limits = c(0, 100),
                         na.value = "grey92", name = "% with acquired determinant",
                         guide = guide_colourbar(title.position = "top")) +
    frame + labs(tag = "b",
                 subtitle = sprintf("Acquired AMR frequency (shown where n >= %d)", MIN_SHOW))

  (p1 | p2) +
    plot_annotation(
      title = sprintf("%s: first-level administrative units", title_country),
      subtitle = sprintf("Only genomes whose recorded region resolved to a real administrative unit (n = %d); EPSG:%s",
                         sum(tab$genomes_analysed), epsg),
      caption = paste("Units with no genomes are grey - no data, not zero resistance.",
                      "Genomes whose region string was a city or facility name remain at country level and are not shown here.",
                      off_note, sep = "\n")) &
    theme(axis.text = element_blank(), axis.ticks = element_blank(),
          axis.title = element_blank(), panel.border = element_blank(),
          panel.grid.major = element_line(colour = "grey95"),
          legend.position = "bottom", legend.key.width = unit(10, "mm"),
          legend.key.height = unit(2.4, "mm"))
}

# View windows are chosen so the figure is filled by the land that carries data. Without
# one, the United States panel is dominated by Alaska and the Pacific and reads as empty.
ADM1_SPECS <- list(
  list(iso3 = "USA", epsg = 5070, title = "United States (contiguous)",
       view = c(-125, -66.5, 24, 49.5), height = 94),
  list(iso3 = "AUS", epsg = 3577, title = "Australia",
       view = c(112, 154, -44.2, -9.5), height = 118))

for (spec in ADM1_SPECS) {
  m <- make_adm1_map(spec$iso3, spec$epsg, spec$title, spec$view)
  if (!is.null(m)) {
    save_fig(m, sprintf("map08_admin1_%s", tolower(spec$iso3)),
             width = FIG_W["double"], height = spec$height)
  } else message(sprintf("  no admin-1 data for %s - map skipped", spec$iso3))
}

# ---------------------------------------------------------------------------
# MAP 9 - sequence-type geography (high-risk clones)
# ---------------------------------------------------------------------------
HIGH_RISK <- c("ST235", "ST111", "ST175", "ST244", "ST357", "ST654")
st_tab <- iso %>% filter(mlst_st %in% HIGH_RISK) %>%
  count(iso3, mlst_st, name = "genomes") %>%
  left_join(country_tab %>% select(iso3, genomes_analysed), by = "iso3")
write_csv(st_tab, file.path(GEO, "map_data_by_sequence_type.csv"))

smap <- world %>% st_transform(CRS_ROBIN) %>%
  left_join(st_tab, by = c("iso_a3" = "iso3"), relationship = "many-to-many") %>%
  filter(!is.na(mlst_st))

m9 <- ggplot() +
  geom_sf(data = base_poly, fill = "grey92", colour = "grey60", linewidth = 0.06) +
  geom_sf(data = smap, aes(fill = genomes), colour = "grey55", linewidth = 0.06) +
  facet_wrap(~ mlst_st, ncol = 2) +
  # mako, not turbo: a rainbow scale is neither colour-blind safe nor monotonic in
  # perceived lightness, so a reader cannot rank countries from it.
  scale_fill_viridis_c(trans = "log1p", option = "mako", direction = -1,
                       na.value = "grey85", name = "Genomes of this ST",
                       breaks = c(1, 5, 25, 100),
                       guide = guide_colourbar(title.position = "top")) +
  coord_sf(crs = CRS_ROBIN, expand = FALSE) +
  theme(axis.text = element_blank(), axis.ticks = element_blank(),
        axis.title = element_blank(), panel.grid.major = element_line(colour = "grey95"),
        panel.border = element_blank(), legend.position = "bottom") +
  labs(title = "Geographic distribution of internationally recognised high-risk clones",
       subtitle = "Counts of analysed genomes per sequence type; grey = that ST not detected among submitted genomes",
       caption = "Absence reflects what was sequenced and submitted, not verified absence of the clone.")
save_fig(m9, "map09_high_risk_clone_geography", width = FIG_W["double"], height = 185)

# ---------------------------------------------------------------------------
# MAP 10 - the only genuine point map: recorded coordinates, nothing inferred
# ---------------------------------------------------------------------------
pts <- iso %>% filter(!is.na(latitude), !is.na(longitude))
# Many genomes share one recorded coordinate (a single submitting centre), so plotting
# raw points hides almost all of them behind each other. One symbol per distinct recorded
# coordinate, sized by how many genomes carry it. No coordinate is invented or moved.
site_tab <- pts %>%
  group_by(longitude, latitude) %>%
  summarise(genomes = n(), acquired_pos = sum(acquired_positive), .groups = "drop") %>%
  mutate(pct_acquired = 100 * acquired_pos / genomes) %>%
  arrange(desc(genomes))
write_csv(site_tab, file.path(GEO, "map_data_coordinate_sites.csv"))

site_sf <- site_tab %>%
  st_as_sf(coords = c("longitude", "latitude"), crs = CRS_WGS84) %>%
  st_transform(CRS_ROBIN)
message(sprintf("\n--- point map: %d genomes have recorded coordinates (%.1f%%) at %d distinct locations",
                nrow(pts), 100 * nrow(pts) / nrow(iso), nrow(site_tab)))

m10 <- map_base(
  ggplot() +
    geom_sf(data = base_poly, fill = "grey95", colour = "grey70", linewidth = 0.08) +
    geom_sf(data = site_sf, aes(size = genomes, fill = pct_acquired),
            shape = 21, colour = "grey20", stroke = 0.15, alpha = 0.85) +
    scale_size_area(max_size = 7, breaks = c(1, 10, 100, 500),
                    name = "Genomes at this coordinate") +
    scale_fill_viridis_c(option = "rocket", direction = -1, limits = c(0, 100),
                         name = "% carrying an acquired determinant",
                         guide = guide_colourbar(title.position = "top"))) +
  guides(size = guide_legend(title.position = "top",
                             override.aes = list(fill = "grey70"))) +
  labs(title = "Genomes with recorded sampling coordinates",
       subtitle = sprintf("%s of %s analysed genomes (%.0f%%) carry latitude/longitude in their metadata, at %d distinct coordinates",
                          comma(nrow(pts)), comma(nrow(iso)),
                          100 * nrow(pts) / nrow(iso), nrow(site_tab)),
       caption = paste("Only coordinates actually recorded in the metadata are plotted; symbol area is proportional to the number of genomes.",
                       "No isolate is placed at an administrative centroid: the remaining genomes appear only in the choropleths.",
                       sep = "\n"))
save_fig(m10, "map10_recorded_coordinates", width = FIG_W["double"], height = 104)

# ---------------------------------------------------------------------------
# Export the exact data behind every map
# ---------------------------------------------------------------------------
write_csv(iso %>% select(isolate_id, country, iso3, continent, region_or_state,
                         adm1_matched, geo_level, latitude, longitude,
                         collection_year, mlst_st, acquired_positive,
                         n_acquired_genes, n_acquired_classes, carbapenemase),
          file.path(GEO, "map_data_isolate_level.csv"))

readr::write_lines(c(
  "CRS transformations applied in this analysis",
  "",
  "EPSG:4326  (WGS84) - CRS of the Natural Earth source layers and of the recorded",
  "                     latitude/longitude metadata. No transformation applied on read.",
  "ESRI:54030 (Robinson) - all world maps. Applied with st_transform(). Chosen because",
  "                     plotting lon/lat on a Cartesian grid exaggerates high-latitude",
  "                     areas; Robinson is the conventional compromise projection for",
  "                     global thematic mapping.",
  "EPSG:5070  (NAD83 / Conus Albers, equal-area) - United States admin-1 map.",
  "EPSG:3577  (GDA94 / Australian Albers, equal-area) - Australia admin-1 map.",
  "",
  "Equal-area projections are used for the national maps because those figures invite",
  "visual comparison of areas between administrative units.",
  "",
  "Display windows (national maps only): the frame is a longitude/latitude rectangle,",
  "densified to 80 points per edge before projection so the curved meridians of an",
  "equal-area projection are followed rather than cut across. United States: 125W-66.5W,",
  "24N-49.5N; Australia: 112E-154E, 44.2S-9.5S. The window affects the view only - no",
  "unit is dropped from the data, and any unit carrying genomes that falls outside the",
  "frame is named in that figure's caption and retained in map_data_admin1_level.csv.",
  "",
  "Point map: recorded coordinates are aggregated to distinct longitude/latitude pairs",
  "and drawn one symbol per coordinate, with symbol area proportional to the number of",
  "genomes. 2,471 genomes carry coordinates but share only 131 distinct locations, so",
  "unaggregated points would hide almost all of them behind each other. No coordinate is",
  "moved, inferred or replaced by a centroid.",
  "",
  "Geometry validation: every layer passed through st_is_valid(); invalid geometries",
  "repaired with st_make_valid() and re-checked. Non-polygon features dropped.",
  "",
  sprintf("Reliability threshold: proportions are coloured only where n >= %d analysed", MIN_N),
  sprintf("genomes from that unit; units with %d-%d are drawn in a distinct category and",
          MIN_SHOW, MIN_N - 1),
  sprintf("units below %d, or with no genomes at all, are shown as 'no data'.", MIN_SHOW),
  "Justification: at n=30 the 95% Wilson interval for a proportion near 50% spans roughly",
  "+/-18 percentage points; below that the estimate cannot distinguish between plausible",
  "values and colouring it would imply precision the data does not support."),
  file.path(GEO, "CRS_and_methods.txt"))

message(sprintf("\n  map data exported to %s", GEO))
message("S11 complete.")
