#!/usr/bin/env Rscript
# Stage 15 - figures from the AMR tables.
#
# Run:  conda run -n pa_stats Rscript 15_figures.R <results_dir> <figures_dir>
#
# Every figure is built from the TSVs written by stages 12-14; this script computes no
# new resistance calls. Figures are genotype summaries and are labelled as such -
# a determinant detected in an assembly is not a measured susceptibility result.
#
# Produced:
#   01_gene_class_frequency.{pdf,png}   determinant frequency by antibiotic class
#   02_mechanism_by_country.{pdf,png}   mechanism prevalence, countries with n >= 10
#   03_amr_heatmap.png                  genomes x determinants (ComplexHeatmap)
#   04_st_carbapenemase.{pdf,png}       carbapenemase carriage by sequence type
#   05_temporal_trend.{pdf,png}         mechanism prevalence over time
#   06_tree_amr_annotated.png           mashtree + AMR annotation (ggtree)

suppressPackageStartupMessages({
  library(readr); library(dplyr); library(tidyr); library(ggplot2)
  library(scales); library(patchwork)
})

args <- commandArgs(trailingOnly = TRUE)
res_dir <- if (length(args) >= 1) args[1] else "results"
fig_dir <- if (length(args) >= 2) args[2] else file.path(res_dir, "figures")
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

message("results: ", res_dir)
message("figures: ", fig_dir)

read_if <- function(name) {
  p <- file.path(res_dir, name)
  if (!file.exists(p)) { message("  (missing) ", name); return(NULL) }
  suppressWarnings(read_tsv(p, show_col_types = FALSE, progress = FALSE))
}

save_plot <- function(p, name, w = 10, h = 7) {
  ggsave(file.path(fig_dir, paste0(name, ".pdf")), p, width = w, height = h)
  ggsave(file.path(fig_dir, paste0(name, ".png")), p, width = w, height = h, dpi = 200)
  message("  wrote ", name)
}

# Shared look: genotype caption on every figure so a plot lifted out of context
# still carries the qualification.
GENOTYPE_NOTE <- "Genotype: determinants detected in assemblies, not measured susceptibility"
theme_amr <- theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold"),
        plot.caption = element_text(colour = "grey35", hjust = 0))

profiles <- read_if("amr_isolate_profiles.tsv")
genes    <- read_if("gene_prevalence_overall.tsv")
by_ctry  <- read_if("amr_by_country.tsv")
by_st    <- read_if("amr_by_sequence_type.tsv")
by_year  <- read_if("amr_by_year.tsv")

reps <- if (!is.null(profiles)) filter(profiles, is_representative == "yes") else NULL
n_reps <- if (is.null(reps)) 0 else nrow(reps)
message("representatives: ", n_reps)

# --------------------------------------------------------------- 1. class frequency
if (!is.null(genes) && nrow(genes) > 0) {
  d <- genes %>%
    filter(!is.na(drug_class), drug_class != "", n_representatives > 0) %>%
    mutate(drug_class = gsub("/", " / ", drug_class)) %>%
    group_by(drug_class, determinant_type) %>%
    summarise(n_determinants = n(),
              max_prev = max(pct_representatives, na.rm = TRUE), .groups = "drop") %>%
    arrange(desc(n_determinants)) %>% head(28)

  p <- ggplot(d, aes(reorder(drug_class, n_determinants), n_determinants,
                     fill = determinant_type)) +
    geom_col() + coord_flip() +
    scale_fill_manual(values = c(acquired_gene = "#2c7fb8", point_mutation = "#d95f0e"),
                      name = NULL) +
    labs(title = "AMR determinants by antibiotic class",
         subtitle = paste0("distinct determinants detected across ", n_reps,
                           " dereplicated genomes"),
         x = NULL, y = "distinct determinants", caption = GENOTYPE_NOTE) +
    theme_amr
  save_plot(p, "01_gene_class_frequency", 10, 8)

  top <- genes %>% filter(n_representatives > 0) %>%
    arrange(desc(pct_representatives)) %>% head(30)
  p2 <- ggplot(top, aes(reorder(determinant, pct_representatives), pct_representatives,
                        fill = determinant_type)) +
    geom_col() + coord_flip() +
    scale_fill_manual(values = c(acquired_gene = "#2c7fb8", point_mutation = "#d95f0e"),
                      name = NULL) +
    labs(title = "Most frequent AMR determinants",
         subtitle = "note: several are intrinsic to P. aeruginosa (blaPDC, mex*, fosA, catB7)",
         x = NULL, y = "% of dereplicated genomes", caption = GENOTYPE_NOTE) +
    theme_amr
  save_plot(p2, "01b_top_determinants", 10, 8)
}

# --------------------------------------------------------------- 2. by country
if (!is.null(by_ctry) && nrow(by_ctry) > 0) {
  mech_cols <- grep("^pct_has_", names(by_ctry), value = TRUE)
  d <- by_ctry %>%
    filter(small_sample == "no", country != "unknown") %>%
    select(country, n_representatives, all_of(mech_cols)) %>%
    pivot_longer(all_of(mech_cols), names_to = "mechanism", values_to = "pct") %>%
    mutate(mechanism = gsub("^pct_has_", "", mechanism)) %>%
    filter(!is.na(pct)) %>%
    group_by(mechanism) %>% filter(max(pct, na.rm = TRUE) > 5) %>% ungroup()

  if (nrow(d) > 0) {
    p <- ggplot(d, aes(mechanism, reorder(country, n_representatives), fill = pct)) +
      geom_tile(colour = "white", linewidth = 0.3) +
      scale_fill_viridis_c(option = "magma", direction = -1, name = "% of\ngenomes",
                           limits = c(0, 100)) +
      labs(title = "AMR mechanism prevalence by country",
           subtitle = "countries with >= 10 dereplicated genomes; clonal duplicates removed",
           x = NULL, y = NULL, caption = paste0(GENOTYPE_NOTE,
             "\nSubmission bias: these are sequenced isolates, not national prevalence")) +
      theme_amr +
      theme(axis.text.x = element_text(angle = 45, hjust = 1))
    save_plot(p, "02_mechanism_by_country", 12, 9)
  }
}

# --------------------------------------------------------------- 3. heatmap
ok_ch <- requireNamespace("ComplexHeatmap", quietly = TRUE)
mat_p <- file.path(res_dir, "amr_binary_matrix.tsv")
if (ok_ch && file.exists(mat_p) && !is.null(reps)) {
  m <- read_tsv(mat_p, show_col_types = FALSE, progress = FALSE)
  m <- m %>% filter(isolate_id %in% reps$isolate_id)
  ids <- m$isolate_id
  mm <- as.matrix(m[, -1]); rownames(mm) <- ids

  # Drop determinants present in nearly every genome (intrinsic) or almost none:
  # neither carries information in a presence/absence heatmap.
  freq <- colMeans(mm)
  keep <- freq > 0.02 & freq < 0.98
  mm <- mm[, keep, drop = FALSE]

  # Cap rows so the figure stays legible and rendering stays quick.
  if (nrow(mm) > 1500) {
    set.seed(42)
    mm <- mm[sample(nrow(mm), 1500), , drop = FALSE]
  }
  message("  heatmap matrix: ", nrow(mm), " x ", ncol(mm))

  ann_df <- reps %>% filter(isolate_id %in% rownames(mm)) %>%
    select(isolate_id, continent, carbapenemase_positive) %>%
    as.data.frame()
  rownames(ann_df) <- ann_df$isolate_id
  ann_df <- ann_df[rownames(mm), c("continent", "carbapenemase_positive"), drop = FALSE]

  ha <- ComplexHeatmap::rowAnnotation(
    continent = ann_df$continent,
    carbapenemase = ann_df$carbapenemase_positive,
    col = list(carbapenemase = c(yes = "#b2182b", no = "grey85")),
    annotation_name_gp = grid::gpar(fontsize = 8))

  png(file.path(fig_dir, "03_amr_heatmap.png"), width = 2000, height = 2400, res = 200)
  ComplexHeatmap::draw(ComplexHeatmap::Heatmap(
    mm, name = "present",
    col = c("0" = "grey94", "1" = "#08519c"),
    show_row_names = FALSE,
    column_names_gp = grid::gpar(fontsize = 7),
    clustering_distance_rows = "binary",
    clustering_distance_columns = "binary",
    left_annotation = ha,
    column_title = "AMR determinant presence/absence (variable determinants only)",
    row_title = paste0(nrow(mm), " dereplicated genomes"),
    heatmap_legend_param = list(title = "detected")))
  dev.off()
  message("  wrote 03_amr_heatmap.png")
} else if (!ok_ch) {
  message("  ComplexHeatmap not installed - skipping heatmap")
}

# --------------------------------------------------------------- 4. ST carbapenemase
if (!is.null(by_st) && nrow(by_st) > 0) {
  d <- by_st %>%
    filter(small_sample == "no", mlst_st != "unknown") %>%
    arrange(desc(n_representatives)) %>% head(25) %>%
    mutate(label = paste0("ST", mlst_st),
           clone = ifelse(high_risk_clone == "yes", "high-risk clone", "other"))
  p <- ggplot(d, aes(reorder(label, n_representatives), pct_carbapenemase_reps,
                     fill = clone)) +
    geom_col() +
    geom_text(aes(label = paste0("n=", n_representatives)), hjust = -0.15, size = 3,
              colour = "grey30") +
    coord_flip(clip = "off") +
    scale_fill_manual(values = c(`high-risk clone` = "#b2182b", other = "#4393c3"),
                      name = NULL) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
    labs(title = "Acquired carbapenemase carriage by sequence type",
         subtitle = "dereplicated genomes; STs with >= 10 representatives",
         x = NULL, y = "% carrying an acquired carbapenemase",
         caption = GENOTYPE_NOTE) +
    theme_amr
  save_plot(p, "04_st_carbapenemase", 10, 8)
}

# --------------------------------------------------------------- 5. temporal
if (!is.null(by_year) && nrow(by_year) > 0) {
  d <- by_year %>%
    mutate(year = suppressWarnings(as.integer(collection_year))) %>%
    filter(!is.na(year), year >= 2010, n_representatives >= 20)
  if (nrow(d) > 2) {
    p <- ggplot(d, aes(year, pct_carbapenemase_reps)) +
      geom_col(aes(y = n_representatives / max(n_representatives) * 100),
               fill = "grey88") +
      geom_line(colour = "#b2182b", linewidth = 1) +
      geom_point(colour = "#b2182b", size = 2) +
      scale_y_continuous(name = "% with acquired carbapenemase",
                         sec.axis = sec_axis(~ . / 100 * max(d$n_representatives),
                                             name = "genomes sequenced (bars)")) +
      labs(title = "Acquired carbapenemase carriage over time",
           subtitle = "years with >= 20 dereplicated genomes",
           x = NULL,
           caption = paste0(GENOTYPE_NOTE,
             "\nReflects what was sequenced each year, not incidence")) +
      theme_amr
    save_plot(p, "05_temporal_trend", 10, 6)
  }
}

# --------------------------------------------------------------- 6. annotated tree
tree_p <- file.path(res_dir, "collection_mashtree.newick")
if (requireNamespace("ggtree", quietly = TRUE) && file.exists(tree_p) && !is.null(reps)) {
  suppressPackageStartupMessages({ library(ggtree); library(ape) })
  tr <- read.tree(tree_p)
  message("  tree tips: ", length(tr$tip.label))

  dat <- reps %>%
    mutate(label = isolate_id,
           ST = ifelse(mlst_st %in% names(sort(table(mlst_st), decreasing = TRUE))[1:8],
                       paste0("ST", mlst_st), "other")) %>%
    select(label, continent, ST, carbapenemase_positive, n_acquired_genes)

  p <- ggtree(tr, layout = "circular", size = 0.15) %<+% dat +
    geom_tippoint(aes(colour = carbapenemase_positive), size = 0.5) +
    scale_colour_manual(values = c(yes = "#b2182b", no = "grey80"),
                        name = "acquired\ncarbapenemase", na.value = "grey90") +
    labs(title = "Collection phylogeny (Mash distance, neighbour-joining)",
         subtitle = paste0(length(tr$tip.label), " dereplicated genomes"),
         caption = paste0(GENOTYPE_NOTE,
           "\nMash-distance tree: lineage overview, not a substitute for core-SNP phylogeny"))
  ggsave(file.path(fig_dir, "06_tree_amr_annotated.png"), p,
         width = 11, height = 11, dpi = 220)
  message("  wrote 06_tree_amr_annotated.png")
} else {
  message("  ggtree or tree file unavailable - skipping tree figure")
}

message("figures complete: ", fig_dir)
