#!/usr/bin/env Rscript
# S15 - chord diagrams of acquired AMR determinant relationships.
#
# WHAT A CHORD MEANS HERE
# A chord joins a determinant to a category and its width is the NUMBER OF ISOLATES whose
# genome carries that determinant and falls in that category. Nothing else. It is a
# co-occurrence count within single genomes:
#
#   * it is NOT a flow, a transfer, a transmission or a direction. Every diagram is drawn
#     with directional = 0 and no arrowheads, and each caption says so.
#   * it is NOT a count of gene copies. The source table is at hit level - 16,632 rows for
#     8,247 distinct isolate-determinant pairs, because a repeated element such as the
#     class 1 integron is routinely split across contigs in a draft assembly. Every count
#     here is built after deduplicating to one row per isolate per determinant.
#
# RELATIONSHIPS
#   1. determinant <-> antimicrobial class      (built)
#   2. determinant <-> geographic region        (built)
#   3. determinant <-> MLST sequence type       (built)
#   4. determinant <-> plasmid / replicon type  (NOT BUILT - no plasmid typing exists in
#      this project. See the note printed by this script and in the methods file. A chord
#      diagram of predicted replicons cannot be drawn from data that was never generated.)
#
# INCLUSION THRESHOLD
# Stated once, applied to every diagram, and reported with the fraction of the data it
# retains. Determinants below it are not discarded: they are pooled into an explicit
# "other determinants" sector so the diagram still sums to the true total, and they are
# listed individually in the supplementary tables, which carry no threshold at all.

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(stringr); library(purrr)
  library(circlize); library(forcats); library(tibble)
})

ROOT <- Sys.getenv("PA_PROJECT", ".")
OUT  <- file.path(ROOT, "stats", "outputs")
DATA <- file.path(OUT, "data")
TAB  <- Sys.getenv("PA_TAB_DIR", file.path(OUT, "tables"))
LOGS <- file.path(OUT, "logs")
source(file.path(ROOT, "stats", "R", "theme_pub.R"))

# ---------------------------------------------------------------------------
# Thresholds - declared here, reported everywhere
# ---------------------------------------------------------------------------
# A rank-based rule rather than a bare count, because the binding constraint is how many
# sectors a circle can label legibly, not how many determinants clear some prevalence. The
# count each rule implies is computed below and reported with the figures, so the threshold
# stays fully transparent either way.
TOP_N_GENES       <- 25L   # determinants drawn, by number of isolates carrying them
TOP_N_CLASSES     <- 7L    # antimicrobial classes given their own sector and colour
MIN_ISOLATES_ST   <- 25L   # an ST is drawn if >= this many acquired-positive isolates
MIN_LINK          <- 3L    # a chord is drawn if it joins >= this many isolates

report <- character(0)
say <- function(...) { l <- paste0(...); message(l); report <<- c(report, l) }

say("=== S15: chord diagrams of acquired AMR determinant relationships")

# ---------------------------------------------------------------------------
# Data - deduplicated to one row per isolate per determinant
# ---------------------------------------------------------------------------
acq_raw <- read_csv(file.path(DATA, "acquired_amr_long.csv"), show_col_types = FALSE,
                    progress = FALSE)
acq <- acq_raw %>%
  distinct(isolate_id, determinant, .keep_all = TRUE) %>%
  mutate(antimicrobial_class = if_else(is.na(antimicrobial_class) |
                                         antimicrobial_class == "",
                                       "Not assigned", antimicrobial_class),
         continent = if_else(is.na(continent) | continent == "",
                             "Not recorded", continent),
         mlst_st = if_else(is.na(mlst_st) | mlst_st == "" | mlst_st == "Unknown",
                           NA_character_, mlst_st))

say(sprintf("  source rows (hit level)        : %s", format(nrow(acq_raw), big.mark = ",")))
say(sprintf("  isolate-determinant pairs      : %s", format(nrow(acq), big.mark = ",")))
say(sprintf("  acquired-positive isolates     : %s",
            format(n_distinct(acq$isolate_id), big.mark = ",")))
say(sprintf("  distinct acquired determinants : %d", n_distinct(acq$determinant)))

gene_n <- acq %>% count(determinant, name = "n_isolates") %>% arrange(desc(n_isolates))
KEEP_GENES <- head(gene_n$determinant, TOP_N_GENES)
MIN_ISOLATES_GENE <- min(gene_n$n_isolates[gene_n$determinant %in% KEEP_GENES])
cov_pairs <- sum(gene_n$n_isolates[gene_n$determinant %in% KEEP_GENES])

say("")
say(sprintf("--- inclusion threshold: the %d commonest determinants, i.e. every determinant",
            TOP_N_GENES))
say(sprintf("    carried by >= %d isolates", MIN_ISOLATES_GENE))
say(sprintf("    determinants drawn   : %d of %d (%.1f%%)", length(KEEP_GENES),
            nrow(gene_n), 100 * length(KEEP_GENES) / nrow(gene_n)))
say(sprintf("    pairs retained       : %s of %s (%.1f%%)",
            format(cov_pairs, big.mark = ","), format(nrow(acq), big.mark = ","),
            100 * cov_pairs / nrow(acq)))
say(sprintf("    determinants pooled into the 'other' sector : %d",
            nrow(gene_n) - length(KEEP_GENES)))
say("    every determinant, above and below threshold, is listed in the supplementary")
say("    tables, which apply no threshold.")

gene_label <- function(x) if_else(x %in% KEEP_GENES, x,
                                  sprintf("Other determinants (n=%d)",
                                          nrow(gene_n) - length(KEEP_GENES)))
OTHER_LAB <- sprintf("Other determinants (n=%d)", nrow(gene_n) - length(KEEP_GENES))

# ---------------------------------------------------------------------------
# Palette - Okabe-Ito only, never more than eight encoded categories
# ---------------------------------------------------------------------------
# Okabe-Ito carries eight colours that stay distinguishable under deuteranopia,
# protanopia and tritanopia. A chord diagram can easily need more categories than that, so
# rather than extend the palette with colours that collide, only the seven commonest
# categories are given a colour and the remainder share one neutral grey. No information is
# lost: every sector is still drawn and labelled individually on the circle.
OI <- unname(OKABE_ITO)
GREY_LINK <- "grey72"
GREY_GENE <- "grey82"

colour_by <- function(values, k = 7) {
  tb <- sort(table(values), decreasing = TRUE)
  top <- names(tb)[seq_len(min(k, length(tb)))]
  setNames(c(OI[seq_along(top)], GREY_LINK), c(top, ".other"))
}
col_for <- function(values, map)
  unname(ifelse(values %in% names(map), map[values], map[[".other"]]))

# ---------------------------------------------------------------------------
# Drawing helper - one layout, so text can never land on the circle
# ---------------------------------------------------------------------------
# The figure is split into a plotting panel and a separate panel for the legend and the
# caption. Reserving the space rather than overlaying guarantees no overlap regardless of
# how long a label or caption becomes.
draw_chord <- function(df, order_sectors, grid.col, link.col, gap_after,
                       title, subtitle, legend_items, legend_cols, legend_title,
                       caption, label_cex = 0.44, n_legend_cols = 4) {
  # With PA_BARE_FIGS=1 the title, subtitle and caption are omitted: for journal
  # submission that text belongs in the manuscript, not burned into the image. The
  # legend stays, because the panel cannot be read without it.
  bare <- identical(Sys.getenv("PA_BARE_FIGS"), "1")
  layout(matrix(c(1, 2), nrow = 2),
         heights = if (bare) c(0.87, 0.13) else c(0.78, 0.22))

  par(mar = c(0.4, 0.4, if (bare) 0.4 else 3.2, 0.4), xpd = NA)
  circos.clear()
  circos.par(gap.after = gap_after, start.degree = 90,
             track.margin = c(0.004, 0.004), points.overflow.warning = FALSE,
             cell.padding = c(0, 0, 0, 0))
  chordDiagram(df, order = order_sectors, grid.col = grid.col, col = link.col,
               directional = 0,                     # no direction: this is co-occurrence
               annotationTrack = "grid",
               preAllocateTracks = list(track.height = 0.28),
               transparency = 0.3, link.sort = TRUE, link.decreasing = TRUE,
               link.lwd = 0.2, link.border = "white")
  circos.track(track.index = 1, bg.border = NA, panel.fun = function(x, y) {
    circos.text(CELL_META$xcenter, CELL_META$ylim[1] + mm_y(1.1),
                CELL_META$sector.index, facing = "clockwise", niceFacing = TRUE,
                adj = c(0, 0.5), cex = label_cex, col = "grey15")
  })
  circos.clear()
  # Title and subtitle are hard-wrapped to the figure width before being drawn; mtext does
  # not wrap, so an unwrapped subtitle simply runs off the right edge.
  if (!bare) {
    ttl <- strwrap(title, width = 92)
    sub <- strwrap(subtitle, width = 118)
    for (i in seq_along(ttl))
      mtext(ttl[i], side = 3, line = 2.4 - (i - 1) * 0.95, adj = 0, cex = 0.78, font = 2)
    for (i in seq_along(sub))
      mtext(sub[i], side = 3, line = 1.1 - (i - 1) * 0.72, adj = 0, cex = 0.58,
            col = "grey30")
  }

  par(mar = c(0.2, 0.4, 0.2, 0.4))
  plot.new()
  plot.window(xlim = c(0, 1), ylim = c(0, 1))
  legend("top", legend = legend_items, fill = legend_cols, border = "grey40",
         title = legend_title, title.adj = 0, ncol = n_legend_cols, bty = "n",
         cex = 0.58, pt.cex = 0.8, x.intersp = 0.7, text.width = NA)
  # Caption lines are spaced to fill the remaining panel height exactly, so the block can
  # never overflow the figure however many lines the caption runs to.
  cap <- unlist(lapply(strsplit(caption, "\n")[[1]], strwrap, width = 132))
  top <- 0.46; bottom <- 0.02
  dy <- if (length(cap) > 1) (top - bottom) / (length(cap) - 1) else 0
  if (!bare)
    text(x = 0, y = top - (seq_along(cap) - 1) * dy, labels = cap, adj = c(0, 0.5),
         cex = 0.50, col = "grey35")
  layout(1)
}

CAPTION_COMMON <- paste(
  "A chord joins a determinant to a category; its width is the number of isolates whose genome carries that determinant and falls in that category.",
  "Chords have no direction and no arrowheads: they record co-occurrence within single genomes and do not indicate gene transfer, flow or transmission.",
  "Counts are isolates, not gene copies - the source table is deduplicated to one record per isolate per determinant before counting.",
  sep = "\n")

CAPTION_SAMPLE <- "Submitted-genome convenience sample, not population prevalence; genotype, not measured susceptibility."

# ===========================================================================
# 1. determinant <-> antimicrobial class
# ===========================================================================
say("")
say("--- figure 1: determinant <-> antimicrobial class")

# The 15 classes include several long compound names carried by a handful of isolates.
# Drawn individually they produce unreadable overlapping labels around the bottom of the
# circle, so the classes outside the commonest TOP_N_CLASSES are pooled into one labelled
# sector. tableS09 lists every class separately with no pooling.
cls_rank <- acq %>% count(antimicrobial_class, name = "n") %>% arrange(desc(n))
TOP_CLASSES <- head(cls_rank$antimicrobial_class, TOP_N_CLASSES)
OTHER_CLS <- sprintf("Other classes (n=%d)", nrow(cls_rank) - length(TOP_CLASSES))
class_label <- function(x) if_else(x %in% TOP_CLASSES, x, OTHER_CLS)

d1 <- acq %>%
  mutate(gene = gene_label(determinant),
         antimicrobial_class = class_label(antimicrobial_class)) %>%
  count(gene, antimicrobial_class, name = "n_isolates") %>%
  filter(n_isolates >= MIN_LINK)

cls_map <- c(setNames(OI[seq_along(TOP_CLASSES)], TOP_CLASSES),
             setNames(GREY_LINK, OTHER_CLS), .other = GREY_LINK)
genes1 <- d1 %>% filter(gene != OTHER_LAB) %>% group_by(gene) %>%
  summarise(n = sum(n_isolates), .groups = "drop") %>% arrange(desc(n)) %>% pull(gene)
cls1 <- d1 %>% group_by(antimicrobial_class) %>%
  summarise(n = sum(n_isolates), .groups = "drop") %>% arrange(n) %>%
  pull(antimicrobial_class)
ord1 <- c(genes1, OTHER_LAB, cls1)
ord1 <- ord1[ord1 %in% c(d1$gene, d1$antimicrobial_class)]

grid1 <- c(setNames(rep(GREY_GENE, length(genes1)), genes1),
           setNames(GREY_LINK, OTHER_LAB),
           setNames(col_for(cls1, cls_map), cls1))
gap1 <- rep(1, length(ord1))
gap1[length(genes1) + 1] <- 9      # after the "other" sector, before the classes
gap1[length(ord1)] <- 9            # after the last class, back to the first gene

say(sprintf("    sectors %d (%d determinants + other + %d classes), chords %d",
            length(ord1), length(genes1), length(cls1), nrow(d1)))

save_fig_grid(function() draw_chord(
  d1 %>% select(gene, antimicrobial_class, n_isolates),
  ord1, grid1, col_for(d1$antimicrobial_class, cls_map), gap1,
  "Acquired AMR determinants and the antimicrobial classes they act on",
  sprintf("The %d commonest determinants (each carried by >=%d isolates, together %.0f%% of all isolate-determinant pairs); %d rarer determinants pooled into one sector",
          length(genes1), MIN_ISOLATES_GENE, 100 * cov_pairs / nrow(acq),
          nrow(gene_n) - length(KEEP_GENES)),
  TOP_CLASSES, unname(cls_map[TOP_CLASSES]),
  sprintf("Antimicrobial class (%d commonest shown; %d rarer classes pooled, grey)",
          TOP_N_CLASSES, nrow(cls_rank) - length(TOP_CLASSES)),
  paste("The determinant-to-class assignment is the AMRFinderPlus class annotation, not an inference from these data; every determinant in this collection maps to exactly one class.",
        CAPTION_COMMON, CAPTION_SAMPLE, sep = "\n")),
  "chord01_determinant_by_class", width = FIG_W["double"], height = 188)

# ===========================================================================
# 2. determinant <-> geographic region
# ===========================================================================
say("")
say("--- figure 2: determinant <-> geographic region (continent)")

d2 <- acq %>%
  mutate(gene = gene_label(determinant)) %>%
  count(gene, continent, name = "n_isolates") %>%
  filter(n_isolates >= MIN_LINK)

reg_map <- colour_by(acq$continent, k = 7)
genes2 <- d2 %>% filter(gene != OTHER_LAB) %>% group_by(gene) %>%
  summarise(n = sum(n_isolates), .groups = "drop") %>% arrange(desc(n)) %>% pull(gene)
reg2 <- d2 %>% group_by(continent) %>% summarise(n = sum(n_isolates), .groups = "drop") %>%
  arrange(n) %>% pull(continent)
ord2 <- c(genes2, OTHER_LAB, reg2)
ord2 <- ord2[ord2 %in% c(d2$gene, d2$continent)]
grid2 <- c(setNames(rep(GREY_GENE, length(genes2)), genes2),
           setNames(GREY_LINK, OTHER_LAB),
           setNames(col_for(reg2, reg_map), reg2))
gap2 <- rep(1, length(ord2)); gap2[length(genes2) + 1] <- 9; gap2[length(ord2)] <- 9

say(sprintf("    sectors %d (%d determinants + other + %d regions), chords %d",
            length(ord2), length(genes2), length(reg2), nrow(d2)))

save_fig_grid(function() draw_chord(
  d2 %>% select(gene, continent, n_isolates),
  ord2, grid2, col_for(d2$continent, reg_map), gap2,
  "Acquired AMR determinants and the world regions they were sequenced in",
  sprintf("The %d commonest determinants (each carried by >=%d isolates); chords joining fewer than %d isolates are not drawn",
          length(genes2), MIN_ISOLATES_GENE, MIN_LINK),
  names(reg_map)[names(reg_map) != ".other"], unname(reg_map[names(reg_map) != ".other"]),
  "World region",
  paste("Chord width reflects how many genomes a region contributed as much as how common the determinant is there: North America contributed 57% of the collection. Read this figure with the per-country denominators in map12 and table09.",
        CAPTION_COMMON, CAPTION_SAMPLE, sep = "\n"),
  n_legend_cols = 6),
  "chord02_determinant_by_region", width = FIG_W["double"], height = 188)

# ===========================================================================
# 3. determinant <-> MLST sequence type
# ===========================================================================
say("")
say("--- figure 3: determinant <-> MLST sequence type")

st_n <- acq %>% filter(!is.na(mlst_st)) %>% distinct(isolate_id, mlst_st) %>%
  count(mlst_st, name = "n_isolates") %>% arrange(desc(n_isolates))
KEEP_ST <- st_n %>% filter(n_isolates >= MIN_ISOLATES_ST) %>% pull(mlst_st)
say(sprintf("    sequence types drawn : %d of %d (>=%d acquired-positive isolates), covering %d of %d isolates",
            length(KEEP_ST), nrow(st_n), MIN_ISOLATES_ST,
            sum(st_n$n_isolates[st_n$mlst_st %in% KEEP_ST]), sum(st_n$n_isolates)))

d3 <- acq %>%
  filter(!is.na(mlst_st), mlst_st %in% KEEP_ST, determinant %in% KEEP_GENES) %>%
  count(determinant, mlst_st, antimicrobial_class, name = "n_isolates") %>%
  group_by(determinant, mlst_st) %>%
  summarise(n_isolates = sum(n_isolates),
            antimicrobial_class = first(antimicrobial_class), .groups = "drop") %>%
  filter(n_isolates >= MIN_LINK)

genes3 <- d3 %>% group_by(determinant) %>% summarise(n = sum(n_isolates), .groups = "drop") %>%
  arrange(desc(n)) %>% pull(determinant)
st3 <- d3 %>% group_by(mlst_st) %>% summarise(n = sum(n_isolates), .groups = "drop") %>%
  arrange(n) %>% pull(mlst_st)
ord3 <- c(genes3, st3)
grid3 <- c(setNames(rep(GREY_GENE, length(genes3)), genes3),
           setNames(rep("grey55", length(st3)), st3))
gap3 <- rep(1, length(ord3)); gap3[length(genes3)] <- 9; gap3[length(ord3)] <- 9

say(sprintf("    sectors %d (%d determinants + %d STs), chords %d",
            length(ord3), length(genes3), length(st3), nrow(d3)))
say(sprintf("    isolate-determinant pairs shown: %s", format(sum(d3$n_isolates),
                                                              big.mark = ",")))

save_fig_grid(function() draw_chord(
  d3 %>% select(determinant, mlst_st, n_isolates),
  ord3, grid3, col_for(class_label(d3$antimicrobial_class), cls_map), gap3,
  "Acquired AMR determinants and the lineages carrying them",
  sprintf("The %d commonest determinants (>=%d isolates each) and %d sequence types (>=%d acquired-positive isolates each); chords below %d isolates not drawn",
          length(genes3), MIN_ISOLATES_GENE, length(st3), MIN_ISOLATES_ST, MIN_LINK),
  TOP_CLASSES, unname(cls_map[TOP_CLASSES]),
  "Antimicrobial class of the determinant (chord colour)",
  paste("A chord means isolates of that sequence type carry that determinant. It does not mean the determinant moved into or out of that lineage, and nothing here dates or directs an acquisition.",
        CAPTION_COMMON, CAPTION_SAMPLE, sep = "\n")),
  "chord03_determinant_by_sequence_type", width = FIG_W["double"], height = 188)

# ===========================================================================
# 4. determinant <-> plasmid / replicon type - NOT BUILT
# ===========================================================================
say("")
say("--- figure 4: determinant <-> plasmid / replicon type: NOT BUILT")
say("    No plasmid or replicon typing has been run on this collection. MOB-suite,")
say("    PlasmidFinder and equivalent tools have not been executed, so there is no")
say("    replicon assignment to put on the other side of the diagram. A chord diagram")
say("    could only be produced by inventing the category, so it is not produced.")
say("    What does exist is in S12: class 1 integron 3'-CS markers co-occur with 82.7% of")
say("    acquired-positive genomes, and same-contig co-location separates integron-cassette")
say("    determinants from determinants carried by something else. That is evidence that")
say("    more than one vehicle is present; it is not a replicon assignment.")

# ===========================================================================
# Supplementary tables - complete, no threshold
# ===========================================================================
sup1 <- acq %>% count(determinant, antimicrobial_class, name = "n_isolates") %>%
  arrange(desc(n_isolates)) %>%
  mutate(drawn_in_chord01 = determinant %in% KEEP_GENES)
write_csv(sup1, file.path(TAB, "tableS09_determinant_by_class_complete.csv"))

sup2 <- acq %>% count(determinant, continent, name = "n_isolates") %>%
  arrange(desc(n_isolates)) %>%
  mutate(drawn_in_chord02 = determinant %in% KEEP_GENES & n_isolates >= MIN_LINK)
write_csv(sup2, file.path(TAB, "tableS10_determinant_by_region_complete.csv"))

sup3 <- acq %>% filter(!is.na(mlst_st)) %>%
  count(determinant, mlst_st, name = "n_isolates") %>%
  arrange(desc(n_isolates)) %>%
  mutate(drawn_in_chord03 = determinant %in% KEEP_GENES & mlst_st %in% KEEP_ST &
           n_isolates >= MIN_LINK)
write_csv(sup3, file.path(TAB, "tableS11_determinant_by_sequence_type_complete.csv"))

say("")
say(sprintf("--- supplementary tables (no threshold applied)"))
say(sprintf("    tableS09 determinant x class : %d rows", nrow(sup1)))
say(sprintf("    tableS10 determinant x region: %d rows (%d drawn)", nrow(sup2),
            sum(sup2$drawn_in_chord02)))
say(sprintf("    tableS11 determinant x ST    : %d rows (%d drawn)", nrow(sup3),
            sum(sup3$drawn_in_chord03)))

writeLines(report, file.path(LOGS, "15_chord_diagrams.txt"))
message("\n  written: figures/chord01..chord03, tables/tableS09..tableS11,")
message("           logs/15_chord_diagrams.txt")
message("S15 complete.")
