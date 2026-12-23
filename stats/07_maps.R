#!/usr/bin/env Rscript
# S07 - world maps.
#
# Two maps, always shown together:
#   (a) how many genomes each country contributed  -> sampling intensity
#   (b) determinant-positive / genomes analysed     -> AMR frequency among those genomes
#
# Shown together because (b) alone invites the reader to compare countries that
# contributed 2,600 genomes with countries that contributed six.
#
# Fill states are kept strictly distinct and are never conflated:
#   "No genomes submitted"      - nothing was sequenced; we know nothing about that country
#   "Insufficient data (n<10)"  - too few genomes to estimate a frequency
#   "Small sample (n=10-29)"    - estimate shown but explicitly unreliable
#   "Estimate shown (n>=30)"    - the only countries compared statistically
#
# A country with no submitted genomes is never drawn as 0% resistance.
#
# Projection: Robinson (ESRI:54030). Plotting raw longitude/latitude on a Cartesian grid
# would exaggerate high-latitude countries and misrepresent relative areas.

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(stringr); library(purrr)
  library(ggplot2); library(sf); library(rnaturalearth); library(patchwork)
  library(scales)
})

ROOT <- Sys.getenv("PA_PROJECT", ".")
OUT  <- file.path(ROOT, "stats", "outputs")
source(file.path(ROOT, "stats", "R", "helpers.R"))
source(file.path(ROOT, "stats", "R", "theme_pub.R"))
theme_set(theme_pub())

d <- readRDS(file.path(OUT, "data", "analysis_dataset.rds"))
message(sprintf("=== S07: maps (n=%d genomes)", nrow(d)))

ROBIN <- "+proj=robin +lon_0=0 +x_0=0 +y_0=0 +datum=WGS84 +units=m +no_defs"

world <- ne_countries(scale = "medium", returnclass = "sf") %>%
  filter(iso_a3 != "ATA") %>%                       # Antarctica carries no signal here
  select(iso_a3, admin, geometry) %>%
  st_transform(ROBIN)

# ---------------------------------------------------------------------------
# Country summary. Joined on ISO3, never on country name: name matching silently loses
# countries that spell differently between sources.
# ---------------------------------------------------------------------------
cs <- d %>%
  filter(!is.na(iso3)) %>%
  group_by(iso3) %>%
  summarise(n_genomes = n(),
            n_carb = sum(acq_carbapenemase_any, na.rm = TRUE),
            n_mbl = sum(acq_carbapenemase_MBL, na.rm = TRUE),
            n_fq  = sum(has_fluoroquinolone_QRDR_pos, na.rm = TRUE),
            .groups = "drop") %>%
  rowwise() %>%
  mutate(pct_carb = 100 * wilson_ci(n_carb, n_genomes)[["est"]],
         lo_carb  = 100 * wilson_ci(n_carb, n_genomes)[["lo"]],
         hi_carb  = 100 * wilson_ci(n_carb, n_genomes)[["hi"]]) %>%
  ungroup() %>%
  mutate(sample_class = factor(sample_size_class(n_genomes), levels = SAMPLE_CLASS_LEVELS))

message(sprintf("  countries with genomes: %d (n>=30: %d)",
                nrow(cs), sum(cs$n_genomes >= N_COMPARE)))

mp <- world %>%
  left_join(cs, by = c("iso_a3" = "iso3")) %>%
  mutate(
    n_genomes = replace_na(n_genomes, 0L),
    sample_class = factor(sample_size_class(n_genomes), levels = SAMPLE_CLASS_LEVELS),
    # Frequency is shown ONLY where the sample supports it. Everything else keeps its
    # own category rather than being coloured as if it were a low value.
    pct_display = if_else(n_genomes >= N_SHOW, pct_carb, NA_real_)
  )

n_nodata <- sum(mp$n_genomes == 0)
message(sprintf("  map polygons: %d; %d countries with no submitted genomes (drawn as 'no data')",
                nrow(mp), n_nodata))

base_map <- function(p) {
  p + coord_sf(crs = ROBIN, expand = FALSE) +
    theme(axis.text = element_blank(), axis.ticks = element_blank(),
          axis.title = element_blank(), panel.grid.major = element_line(colour = "grey94"),
          panel.border = element_blank(), legend.position = "bottom",
          legend.key.height = unit(2.6, "mm"), legend.key.width = unit(8, "mm"))
}

# ---------------------------------------------------------------------------
# (a) sampling intensity
# ---------------------------------------------------------------------------
pa <- base_map(
  ggplot(mp) +
    geom_sf(aes(fill = ifelse(n_genomes == 0, NA_real_, n_genomes)),
            colour = "grey55", linewidth = 0.08) +
    scale_fill_viridis_c(trans = "log10", option = "mako", direction = -1,
                         name = "Genomes analysed (log scale)",
                         na.value = "grey92",
                         labels = label_number(accuracy = 1),
                         guide = guide_colourbar(title.position = "top"))) +
  labs(tag = "a", title = "Sampling intensity",
       subtitle = "Genomes contributed to this analysis, by country. Grey = no genomes submitted")

# ---------------------------------------------------------------------------
# (b) AMR frequency among analysed genomes
# ---------------------------------------------------------------------------
pb <- base_map(
  ggplot(mp) +
    geom_sf(aes(fill = pct_display), colour = "grey55", linewidth = 0.08) +
    scale_fill_viridis_c(option = "rocket", direction = -1,
                         name = "Acquired carbapenemase among analysed genomes (%)",
                         na.value = "grey92", limits = c(0, 100),
                         guide = guide_colourbar(title.position = "top"))) +
  labs(tag = "b", title = "Acquired carbapenemase frequency",
       subtitle = sprintf("Determinant-positive / genomes analysed. Grey = no genomes submitted or fewer than %d analysed",
                          N_SHOW))

fig7 <- pa / pb +
  plot_annotation(
    title = "Global sampling and acquired carbapenemase frequency",
    caption = paste(
      "Grey countries have no submitted genomes or too few to estimate a frequency; they are NOT low-resistance countries.",
      "Frequencies are among sequenced genomes submitted to public archives - a convenience sample, not national prevalence.",
      CAPTION_GENOTYPE, sep = "\n"))
save_fig(fig7, "fig07_global_maps", width = FIG_W["double"], height = 210)

# ---------------------------------------------------------------------------
# Companion map: the data-quality layer made the primary message.
# This is the honest version of a resistance map - it shows what we can and cannot say.
# ---------------------------------------------------------------------------
fig8 <- base_map(
  ggplot(mp) +
    geom_sf(aes(fill = sample_class), colour = "grey55", linewidth = 0.08) +
    scale_fill_manual(values = c("Estimate shown (n>=30)"   = "#1B7837",
                                 "Small sample (n=10-29)"   = "#A6DBA0",
                                 "Insufficient data (n<10)" = "#FDDBC7",
                                 "No genomes submitted"     = "grey92"),
                      name = NULL, drop = FALSE)) +
  labs(title = "Evidence available by country",
       subtitle = "Which countries can support a frequency estimate at all",
       caption = paste("Only countries with at least 30 analysed genomes are compared statistically.",
                       "Absence of genomes is absence of evidence, not evidence of absence.", sep = "\n"))
save_fig(fig8, "fig08_evidence_by_country", width = FIG_W["double"], height = 120)

# ---------------------------------------------------------------------------
# The numbers behind the maps, with denominators
# ---------------------------------------------------------------------------
map_tab <- cs %>%
  left_join(d %>% distinct(iso3, country_std, continent_derived), by = "iso3") %>%
  transmute(country = country_std, iso3, continent = continent_derived,
            genomes_analysed = n_genomes,
            carbapenemase_positive = n_carb,
            carbapenemase_pct = round(pct_carb, 1),
            carbapenemase_ci = sprintf("%.1f-%.1f", lo_carb, hi_carb),
            mbl_positive = n_mbl,
            fluoroquinolone_qrdr_positive = n_fq,
            sample_class) %>%
  arrange(desc(genomes_analysed))

save_table(map_tab, "table09_country_map_data",
           title = "Table 9. Country-level data underlying the global maps",
           note = paste("Denominator is genomes analysed from that country.",
                        "Countries absent from this table submitted no genomes and are shown as 'no data' on the maps.",
                        "Percentages are among sequenced genomes, not national resistance prevalence."))

message("S07 complete.")
