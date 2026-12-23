#!/usr/bin/env Rscript
# S16 - multi-panel composite figures assembled with patchwork.
#
# Three composites, each answering one question with panels that belong together:
#
#   Figure 1  The global acquired AMR landscape
#             A sampling density | B acquired AMR positivity
#             C acquired determinant richness | D major acquired classes by region
#
#   Figure 2  Acquired resistance epidemiology
#             A mechanism prevalence | B temporal trend
#             C adjusted odds ratios | D carbapenemase carriage by lineage
#
#   Figure 3  Mobile resistance architecture
#             A determinant-class chord | B integron marker co-occurrence
#             C determinant burden by integron status | D same-contig co-location
#
# Panels are tagged automatically with plot_annotation(tag_levels = "A"), so the letters
# follow the layout and cannot drift out of step with it.
#
# Every panel is rebuilt here from the exported data rather than being re-read from a
# saved image, so a composite can never show a figure that a later run has changed.
#
# Design rules, same as the rest of the project:
#   * viridis for continuous scales, Okabe-Ito for categorical, never more than eight
#     encoded categories; safe under all three common colour-vision deficiencies and
#     monotonic in lightness so the figures survive greyscale.
#   * one title and one caption per composite, not per panel, and both hard-wrapped to the
#     figure width, so no text can run over a panel or off the edge.
#   * panel text is set smaller than a standalone figure's, because a panel occupies
#     roughly half the width.

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(stringr); library(purrr)
  library(ggplot2); library(sf); library(patchwork); library(scales); library(forcats)
  library(circlize); library(ggplotify); library(tibble)
})

ROOT <- Sys.getenv("PA_PROJECT", ".")
OUT  <- file.path(ROOT, "stats", "outputs")
DATA <- file.path(OUT, "data")
GEO  <- file.path(OUT, "geodata")
TAB  <- Sys.getenv("PA_TAB_DIR", file.path(OUT, "tables"))
source(file.path(ROOT, "stats", "R", "helpers.R"))
source(file.path(ROOT, "stats", "R", "theme_pub.R"))
theme_set(theme_pub(base_size = 7))
sf_use_s2(TRUE)

CRS_ROBIN <- "ESRI:54030"
MIN_N <- 30L
OI <- unname(OKABE_ITO)

message("=== S16: composite multi-panel figures")

# ---------------------------------------------------------------------------
# Shared layout
# ---------------------------------------------------------------------------
WRAP_FOR <- function(width_mm) floor(width_mm * 0.72)   # base_size 7 fits more per line
wrap_at <- function(s, width_mm = FIG_W["double"])
  paste(vapply(str_split(s, "\n")[[1]], str_wrap, character(1),
               width = WRAP_FOR(width_mm)), collapse = "\n")

compose <- function(p, title, subtitle, caption, width_mm = FIG_W["double"]) {
  p + plot_annotation(
    tag_levels = "A",
    title = wrap_at(title, width_mm),
    subtitle = wrap_at(subtitle, width_mm),
    caption = wrap_at(caption, width_mm),
    theme = theme(
      plot.title = element_text(size = 9.5, face = "bold", hjust = 0,
                                margin = margin(b = 2)),
      plot.subtitle = element_text(size = 7.5, colour = "grey30", hjust = 0,
                                   margin = margin(b = 5)),
      plot.caption = element_text(size = 6.2, colour = "grey40", hjust = 0,
                                  lineheight = 1.25, margin = margin(t = 5)),
      plot.title.position = "plot", plot.caption.position = "plot",
      plot.margin = margin(5, 6, 4, 5))) &
    theme(plot.tag = element_text(size = 9, face = "bold"),
          plot.tag.position = "topleft",
          # Draw the tag in the margin, not in the plot region. With the default
          # ("panel"/"plot") location the tag and the panel subtitle both sit at the
          # top-left corner and overprint each other wherever a panel has no y-axis
          # labels to push its subtitle rightwards - which is every map panel.
          plot.tag.location = "margin",
          plot.margin = margin(t = 11, r = 4, b = 2, l = 2),
          legend.position = "bottom",
          legend.margin = margin(t = 0, b = 0),
          legend.box.spacing = unit(2, "mm"),
          legend.title = element_text(size = 6.5),
          legend.text = element_text(size = 6),
          legend.key.height = unit(2.2, "mm"),
          plot.subtitle = element_text(size = 6.8, colour = "grey30"))
}

map_theme <- function()
  theme(axis.text = element_blank(), axis.ticks = element_blank(),
        axis.title = element_blank(),
        panel.grid.major = element_line(colour = "grey94", linewidth = 0.15),
        panel.border = element_blank())

BAR_GUIDE <- function(title)
  guide_colourbar(title = title, title.position = "top", title.hjust = 0,
                  theme = theme(legend.key.width = unit(26, "mm"),
                                legend.key.height = unit(2.2, "mm")))

CAP_SAMPLE <- paste(
  "Submitted-genome convenience sample, not population prevalence; genotype, not measured susceptibility.",
  "Acquired determinants only: intrinsic determinants and chromosomal resistance mutations are excluded throughout (see DETERMINANT_CLASSIFICATION.md).",
  sep = "\n")

# ---------------------------------------------------------------------------
# Data
# ---------------------------------------------------------------------------
d <- readRDS(file.path(DATA, "analysis_dataset.rds"))
acq <- read_csv(file.path(DATA, "acquired_amr_long.csv"), show_col_types = FALSE,
                progress = FALSE) %>%
  distinct(isolate_id, determinant, .keep_all = TRUE)
country_sf <- st_read(file.path(GEO, "spatial_units_country.gpkg"), quiet = TRUE)
base_world <- rnaturalearth::ne_countries(scale = "medium", returnclass = "sf") %>%
  filter(admin != "Antarctica") %>% st_transform(CRS_ROBIN)
ctry <- country_sf %>%
  mutate(pct_shown = if_else(n_genomes >= MIN_N, pct_acquired, NA_real_),
         rich_shown = if_else(n_genomes >= 20, richness_rarefied, NA_real_)) %>%
  st_transform(CRS_ROBIN)

message(sprintf("  %d genomes, %d acquired-positive, %d countries",
                nrow(d), sum(d$acquired_positive), nrow(country_sf)))

# ===========================================================================
# FIGURE 1 - the global acquired AMR landscape
# ===========================================================================
message("\n--- Figure 1: global acquired AMR landscape")

world_panel <- function(var, name, option, transform = "identity", limits = NULL,
                        labels = waiver()) {
  ggplot() +
    geom_sf(data = base_world, fill = "grey90", colour = "grey70", linewidth = 0.05) +
    geom_sf(data = ctry, aes(fill = .data[[var]]), colour = "grey45", linewidth = 0.06) +
    scale_fill_viridis_c(option = option, direction = -1, na.value = "grey90",
                         transform = transform, limits = limits, labels = labels,
                         guide = BAR_GUIDE(name)) +
    coord_sf(crs = CRS_ROBIN, expand = FALSE) + map_theme()
}

f1a <- world_panel("n_genomes", "Genomes analysed (log)", "mako",
                   transform = "log10", labels = label_number(accuracy = 1)) +
  labs(subtitle = "Sampling density")

f1b <- world_panel("pct_shown", "Acquired-positive (%)", "rocket", limits = c(0, 100)) +
  labs(subtitle = sprintf("Acquired AMR positivity (n >= %d)", MIN_N))

f1c <- world_panel("rich_shown", "Determinants per 20 genomes", "viridis") +
  labs(subtitle = "Determinant richness, rarefied")

# D - major acquired antimicrobial classes by region, with the regional denominator
denom <- d %>% count(continent_derived, name = "n_region")
major_classes <- acq %>% count(antimicrobial_class, sort = TRUE) %>%
  filter(!is.na(antimicrobial_class), antimicrobial_class != "") %>%
  head(6) %>% pull(antimicrobial_class)

class_region <- acq %>%
  filter(antimicrobial_class %in% major_classes) %>%
  inner_join(d %>% select(isolate_id, continent_derived), by = "isolate_id") %>%
  distinct(isolate_id, continent_derived, antimicrobial_class) %>%
  count(continent_derived, antimicrobial_class, name = "n_pos") %>%
  left_join(denom, by = "continent_derived") %>%
  filter(n_region >= MIN_N) %>%
  mutate(pct = 100 * n_pos / n_region,
         antimicrobial_class = str_to_sentence(antimicrobial_class),
         antimicrobial_class = fct_reorder(antimicrobial_class, pct, .fun = max))

f1d <- ggplot(class_region,
              aes(pct, antimicrobial_class, colour = continent_derived)) +
  geom_point(aes(size = n_region), alpha = 0.9) +
  scale_colour_manual(values = OI[seq_len(n_distinct(class_region$continent_derived))],
                      name = NULL, guide = guide_legend(nrow = 2, order = 1)) +
  scale_size_area(max_size = 3.2, breaks = c(100, 500, 2000),
                  name = "Genomes in region",
                  guide = guide_legend(nrow = 1, order = 2, title.position = "top")) +
  scale_x_continuous(labels = function(x) paste0(x, "%"), limits = c(0, NA)) +
  labs(x = "Genomes carrying an acquired determinant of that class", y = NULL,
       subtitle = "Major acquired classes, by region") +
  theme(panel.grid.major.y = element_line(colour = "grey93", linewidth = 0.2),
        legend.box = "vertical", legend.box.just = "left")

fig1 <- compose(
  (f1a | f1b) / (f1c | f1d),
  "The global acquired AMR landscape",
  sprintf("%s dereplicated QC-passing genomes from %d countries; %s (%.0f%%) carry at least one acquired AMR determinant",
          comma(nrow(d)), nrow(country_sf), comma(sum(d$acquired_positive)),
          100 * mean(d$acquired_positive)),
  paste("Grey = no genomes from that country: absence of evidence, not absence of resistance. Proportions are coloured only where a country contributed at least 30 analysed genomes.",
        "Determinant richness is rarefied by Hurlbert's method to a common 20 genomes, because raw counts rise with sequencing effort and cannot be compared between countries.",
        "Panel D denominators are all analysed genomes from that region, so a point is the share of that region's genomes carrying any acquired determinant of the class.",
        CAP_SAMPLE, sep = "\n"))

save_fig(fig1, "figure1_global_acquired_amr_landscape",
         width = FIG_W["double"], height = 165)

# ===========================================================================
# FIGURE 2 - acquired resistance epidemiology
# ===========================================================================
message("--- Figure 2: acquired resistance epidemiology")

# A - acquired mechanism prevalence
mech <- read_csv(file.path(TAB, "table04_mechanism_prevalence.csv"),
                 show_col_types = FALSE, progress = FALSE) %>%
  filter(origin == "Acquired", n_positive > 0) %>%
  slice_max(percent, n = 12) %>%
  mutate(mechanism = fct_reorder(mechanism, n_positive))

f2a <- ggplot(mech, aes(percent, mechanism)) +
  geom_linerange(aes(xmin = ci_lower, xmax = ci_upper), linewidth = 0.35,
                 colour = "grey60") +
  geom_point(size = 1.1, colour = OI[6]) +
  scale_x_continuous(labels = function(x) paste0(x, "%"), limits = c(0, NA)) +
  labs(x = "Genomes carrying the mechanism", y = NULL,
       subtitle = "Acquired mechanism prevalence (95% Wilson CI)") +
  theme(panel.grid.major.y = element_blank())

# B - temporal trend: observed yearly proportions, with the modelled OR quoted
mods <- read_csv(file.path(TAB, "table07_multivariable_models.csv"),
                 show_col_types = FALSE, progress = FALSE)
# Four outcomes, not two. Carbapenemase is the steepest trend in the collection but it is
# only the third most prevalent acquired mechanism, behind aminoglycoside-modifying enzymes
# and sulfonamide resistance. Plotting it alone implied it was the dominant burden; plotting
# it alongside the two that are larger shows what it actually is, a small and fast-rising
# component.
B_OUTCOMES <- c("Any acquired"  = "acquired_positive",
                "AME"           = "acq_aminoglycoside_modifying",
                "Sulfonamide"   = "acq_sulfonamide",
                "Carbapenemase" = "acq_carbapenemase_any")

MODEL_NAME <- c("Any acquired"  = "Any acquired determinant",
                "AME"           = "Acquired aminoglycoside-modifying enzyme",
                "Sulfonamide"   = "Acquired sulfonamide resistance",
                "Carbapenemase" = "Acquired carbapenemase (any)")

yr_or <- mods %>%
  filter(model == "mixed effects (ST random intercept)",
         term == "Per additional calendar year",
         outcome %in% unname(MODEL_NAME)) %>%
  select(outcome, adjusted_or, ci_lower, ci_upper) %>%
  mutate(short = names(MODEL_NAME)[match(outcome, MODEL_NAME)])

yearly <- imap_dfr(B_OUTCOMES, function(var, lab) {
  d %>% filter(!is.na(collection_year_int), collection_year_int >= 2010) %>%
    group_by(year = collection_year_int) %>%
    summarise(n = n(), pos = sum(.data[[var]], na.rm = TRUE), .groups = "drop") %>%
    mutate(outcome = lab)
}) %>%
  mutate(outcome = factor(outcome, levels = names(B_OUTCOMES))) %>%
  filter(n >= MIN_N) %>%
  rowwise() %>%
  mutate(pct = 100 * wilson_ci(pos, n)[["est"]],
         lo = 100 * wilson_ci(pos, n)[["lo"]],
         hi = 100 * wilson_ci(pos, n)[["hi"]]) %>%
  ungroup()

or_lab <- yr_or %>%
  arrange(match(short, names(B_OUTCOMES))) %>%
  mutate(lab = sprintf("%s adjusted OR %.2f per year (%.2f-%.2f)",
                       short, adjusted_or, ci_lower, ci_upper)) %>%
  pull(lab) %>% paste(collapse = "; ")

f2b <- ggplot(yearly, aes(year, pct, colour = outcome, fill = outcome)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.16, colour = NA) +
  geom_line(linewidth = 0.45) +
  geom_point(aes(size = n), shape = 21, colour = "grey25", stroke = 0.15) +
  scale_colour_manual(values = unname(OI[c(5, 1, 3, 6)]), name = NULL,
                      guide = guide_legend(nrow = 2, order = 1)) +
  scale_fill_manual(values = unname(OI[c(5, 1, 3, 6)]), guide = "none") +
  scale_size_area(max_size = 2.6, breaks = c(50, 200, 500),
                  name = "Genomes in year",
                  guide = guide_legend(nrow = 1, order = 2, title.position = "top")) +
  scale_y_continuous(labels = function(x) paste0(x, "%"), limits = c(0, NA)) +
  labs(x = "Collection year", y = "Genomes carrying",
       subtitle = "Observed yearly carriage (n >= 30 per year)") +
  theme(legend.box = "vertical", legend.box.just = "left")

# C - adjusted odds ratios, continent terms
fp <- mods %>%
  filter(model == "mixed effects (ST random intercept)", estimable,
         str_starts(term, "Continent: "),
         outcome %in% c("Any acquired determinant",
                        "Acquired aminoglycoside-modifying enzyme",
                        "Acquired sulfonamide resistance")) %>%
  mutate(term = str_remove(term, "^Continent: "),
         # the two most prevalent acquired mechanisms, plus the composite outcome; short
         # strip labels because the full names do not fit a one-third-width strip
         outcome = recode(outcome,
                          "Any acquired determinant" = "Any acquired",
                          "Acquired aminoglycoside-modifying enzyme" = "AME",
                          "Acquired sulfonamide resistance" = "Sulfonamide"),
         outcome = factor(outcome, levels = c("Any acquired", "AME", "Sulfonamide")),
         sig = if_else(significant_fdr05, "FDR q < 0.05", "not significant"))

f2c <- ggplot(fp, aes(adjusted_or, fct_rev(term), colour = sig)) +
  geom_vline(xintercept = 1, linetype = 2, linewidth = 0.25, colour = "grey55") +
  geom_linerange(aes(xmin = ci_lower, xmax = ci_upper), linewidth = 0.35) +
  geom_point(size = 1.1) +
  facet_wrap(~ outcome, nrow = 1, scales = "free_x") +
  scale_x_log10() +
  scale_colour_manual(values = c("FDR q < 0.05" = OI[6], "not significant" = "grey55"),
                      name = NULL, guide = guide_legend(nrow = 1)) +
  labs(x = "Adjusted odds ratio (log scale, 95% CI)", y = NULL,
       subtitle = "Adjusted for continent, year, source, host and lineage") +
  theme(panel.grid.major.y = element_blank(), strip.text = element_text(size = 6))

# D - acquired carbapenemase carriage by sequence type
st_carb <- d %>%
  filter(mlst_st_std != "Unknown", !is.na(mlst_st_std)) %>%
  count(mlst_st_std, name = "n_st") %>%
  filter(n_st >= 20) %>%
  left_join(d %>% group_by(mlst_st_std) %>%
              summarise(pos = sum(multiclass_ge3), .groups = "drop"),
            by = "mlst_st_std") %>%
  rowwise() %>%
  mutate(pct = 100 * wilson_ci(pos, n_st)[["est"]],
         lo = 100 * wilson_ci(pos, n_st)[["lo"]],
         hi = 100 * wilson_ci(pos, n_st)[["hi"]]) %>%
  ungroup() %>% slice_max(pct, n = 12) %>%
  mutate(mlst_st_std = fct_reorder(mlst_st_std, pct))

f2d <- ggplot(st_carb, aes(pct, mlst_st_std)) +
  geom_linerange(aes(xmin = lo, xmax = hi), linewidth = 0.35, colour = "grey60") +
  geom_point(aes(size = n_st), colour = OI[2]) +
  scale_size_area(max_size = 3, breaks = c(25, 100, 300), name = "Genomes of this ST",
                  guide = guide_legend(nrow = 1, title.position = "top")) +
  scale_x_continuous(labels = function(x) paste0(x, "%"), limits = c(0, 100)) +
  labs(x = "Genomes carrying >= 3 acquired classes", y = NULL,
       subtitle = "Multiclass resistance by lineage (ST n >= 20)") +
  theme(panel.grid.major.y = element_blank())

fig2 <- compose(
  (f2a | f2b) / (f2c | f2d),
  "Acquired resistance epidemiology",
  paste0("Who carries acquired resistance, where, when and in which lineages. ", or_lab),
  paste("Panel B shows observed yearly carriage with 95% Wilson intervals; the trend quoted in the subtitle is the modelled odds ratio from the mixed-effects model, not a line fitted to these points.",
        "Panel C reference category is North America, the most frequent level; terms with no finite estimate are excluded and listed in Table 7.",
        "Panel D is a lineage property, not a geographic one: roughly half the residual variation in carriage sits at sequence-type level (ICC 0.53-0.57, Table 8).",
        "Panels B to D report the mechanisms that dominate this collection. Aminoglycoside-modifying enzymes (23.5%) and sulfonamide resistance (21.6%) are each roughly twice as prevalent as any acquired carbapenemase (13.3%); carbapenemase is retained in panel B because it is the steepest trend, not the largest burden.",
        CAP_SAMPLE, sep = "\n"))

save_fig(fig2, "figure2_acquired_resistance_epidemiology",
         width = FIG_W["double"], height = 170)

# ===========================================================================
# FIGURE 3 - mobile resistance architecture
# ===========================================================================
message("--- Figure 3: mobile resistance architecture")

# Integron 3'-CS marker status per genome
marker_iso <- read_csv(file.path(DATA, "master_analytic_long.csv"),
                       col_select = c(isolate_id, determinant),
                       show_col_types = FALSE, progress = FALSE) %>%
  filter(determinant %in% c("qacEdelta1", "qacE", "sul1")) %>%
  distinct(isolate_id) %>% mutate(integron_marker = TRUE)

dm <- d %>% left_join(marker_iso, by = "isolate_id") %>%
  mutate(integron_marker = replace_na(integron_marker, FALSE),
         marker_lab = if_else(integron_marker,
                              "Class 1 integron marker present",
                              "No integron marker"))

# A - chord: determinant <-> antimicrobial class, compact
TOP_A <- 15L
gene_n <- acq %>% count(determinant, name = "n") %>% arrange(desc(n))
keepA <- head(gene_n$determinant, TOP_A)
clsA <- acq %>% count(antimicrobial_class, sort = TRUE) %>% head(6) %>%
  pull(antimicrobial_class)
dchord <- acq %>%
  mutate(g = if_else(determinant %in% keepA, determinant,
                     sprintf("Other (n=%d)", nrow(gene_n) - TOP_A)),
         cl = if_else(antimicrobial_class %in% clsA, antimicrobial_class,
                      "Other classes")) %>%
  count(g, cl, name = "n") %>% filter(n >= 3)
colA <- c(setNames(OI[seq_along(clsA)], clsA), `Other classes` = "grey70")
genesA <- dchord %>% filter(str_detect(g, "^Other \\(", negate = TRUE)) %>%
  group_by(g) %>% summarise(s = sum(n), .groups = "drop") %>% arrange(desc(s)) %>% pull(g)
otherA <- sprintf("Other (n=%d)", nrow(gene_n) - TOP_A)
clsOrd <- dchord %>% group_by(cl) %>% summarise(s = sum(n), .groups = "drop") %>%
  arrange(s) %>% pull(cl)
ordA <- c(genesA, otherA, clsOrd)
gridA <- c(setNames(rep("grey82", length(genesA)), genesA),
           setNames("grey70", otherA), colA[clsOrd])
gapA <- rep(1.6, length(ordA)); gapA[length(genesA) + 1] <- 10; gapA[length(ordA)] <- 10

draw_chordA <- function() {
  # the radial sector labels extend past the circle, so the margin has to hold them;
  # at mar 0.2 the longest class name was clipped at the left edge
  par(mar = c(1.6, 1.6, 1.6, 1.6))
  circos.clear()
  circos.par(gap.after = gapA, start.degree = 90, points.overflow.warning = FALSE,
             cell.padding = c(0, 0, 0, 0), track.margin = c(0.004, 0.004))
  chordDiagram(dchord %>% select(g, cl, n), order = ordA, grid.col = gridA,
               col = unname(colA[dchord$cl]), directional = 0,
               annotationTrack = "grid",
               preAllocateTracks = list(track.height = 0.30),
               transparency = 0.3, link.sort = TRUE, link.decreasing = TRUE,
               link.lwd = 0.2, link.border = "white")
  circos.track(track.index = 1, bg.border = NA, panel.fun = function(x, y)
    circos.text(CELL_META$xcenter, CELL_META$ylim[1] + mm_y(0.8),
                CELL_META$sector.index, facing = "clockwise", niceFacing = TRUE,
                adj = c(0, 0.5), cex = 0.36, col = "grey15"))
  circos.clear()
}
f3a <- as.ggplot(draw_chordA) +
  labs(subtitle = sprintf("Determinant and antimicrobial class (%d commonest)", TOP_A)) +
  theme(plot.subtitle = element_text(size = 6.8, colour = "grey30"))

# B - integron marker co-occurrence
mb <- dm %>% count(acquired_positive, marker_lab, name = "n") %>%
  mutate(group = if_else(acquired_positive, "Acquired-positive", "No acquired determinant"))
f3b <- ggplot(mb, aes(n, group, fill = marker_lab)) +
  geom_col(width = 0.6) +
  # only segments wide enough to hold a label get one; the rest are read from the axis
  geom_text(aes(label = if_else(n >= 200, comma(n), "")),
            position = position_stack(vjust = 0.5),
            size = 1.9, colour = "white", fontface = "bold") +
  scale_fill_manual(values = c("Class 1 integron marker present" = OI[6],
                               "No integron marker" = "grey72"), name = NULL,
                    guide = guide_legend(nrow = 2)) +
  scale_x_continuous(labels = comma, expand = expansion(mult = c(0, 0.04))) +
  labs(x = "Genomes", y = NULL, subtitle = "Integron 3'-CS marker co-occurrence") +
  theme(panel.grid.major.y = element_blank())

# C - determinant burden by integron marker status
f3c <- dm %>% filter(acquired_positive) %>%
  mutate(nb = pmin(n_acquired_genes, 12)) %>%
  count(nb, marker_lab, name = "n") %>%
  ggplot(aes(nb, n, fill = marker_lab)) +
  geom_col(width = 0.82) +
  scale_fill_manual(values = c("Class 1 integron marker present" = OI[6],
                               "No integron marker" = "grey72"), name = NULL,
                    guide = guide_legend(nrow = 2)) +
  scale_x_continuous(breaks = c(1, 3, 5, 7, 9, 12),
                     labels = c("1", "3", "5", "7", "9", "12+")) +
  labs(x = "Acquired determinants per genome", y = NULL,
       subtitle = "Determinant burden by integron status")

# D - same-contig co-location
colo <- read_csv(file.path(TAB, "table11_acquired_gene_colocation.csv"),
                 show_col_types = FALSE, progress = FALSE) %>%
  slice_max(n_observations, n = 14) %>%
  mutate(determinant = fct_reorder(determinant, pct_same_contig))

f3d <- ggplot(colo, aes(pct_same_contig, determinant)) +
  geom_col(fill = OI[2], width = 0.72) +
  geom_text(aes(label = sprintf("%.0f%%", pct_same_contig)), hjust = -0.2,
            size = 1.8, colour = "grey35") +
  scale_x_continuous(limits = c(0, 72), labels = function(x) paste0(x, "%"),
                     expand = expansion(mult = c(0.01, 0.06))) +
  labs(x = "Observations on the same contig as the integron marker", y = NULL,
       subtitle = "Physical co-location with the integron") +
  theme(panel.grid.major.y = element_blank())

fig3 <- compose(
  (f3a | ((f3b / f3c) + plot_layout(guides = "collect"))) / f3d +
    plot_layout(heights = c(1.45, 1)),
  "Mobile resistance architecture",
  "What carries acquired resistance in this collection, as far as the existing data can show",
  paste("NO PLASMID OR REPLICON TYPING HAS BEEN RUN. MOB-suite, PlasmidFinder and equivalent tools were not executed on this collection, so no panel here assigns a determinant to a plasmid, and none should be read as doing so.",
        "Panels B-D use the class 1 integron 3'-conserved segment (qacEdelta1, qacE, sul1) as a marker that an integron is present. The marker says an integron is there; it does not say whether that integron sits on a plasmid, in an integrative conjugative element, or in the chromosome.",
        "Panel D: draft assemblies fragment, so a determinant on a different contig may still be linked and the same-contig percentage is a lower bound. Fragmentation affects every determinant alike, so the differences between determinants are the informative part, not the absolute values.",
        "Chords in panel A have no direction and no arrowheads: they record co-occurrence within single genomes and do not indicate gene transfer or transmission.",
        CAP_SAMPLE, sep = "\n"))

save_fig(fig3, "figure3_mobile_resistance_architecture",
         width = FIG_W["double"], height = 205)

message("\n  written: figures/figure1..figure3 (PDF + JPG + TIFF)")
message("S16 complete.")
