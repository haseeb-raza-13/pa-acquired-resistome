#!/usr/bin/env Rscript
# S03 - catalogue of AMR determinants and mechanisms.
#
# Research question: what resistance determinants are present in this collection, how
# common is each, and how much of that is acquired rather than intrinsic to the species?
#
# The intrinsic/acquired split is the point of this table. P. aeruginosa carries blaPDC
# (AmpC), an OXA-50-family oxacillinase, fosA, catB7, aph(3')-IIb and the mex/opr efflux
# systems in its core genome. Those appear in ~100% of genomes and say nothing about
# acquired resistance; reporting them in the same list as blaVIM or blaNDM would make the
# collection look uniformly resistant.

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(stringr); library(purrr)
})

ROOT <- Sys.getenv("PA_PROJECT", ".")
OUT  <- file.path(ROOT, "stats", "outputs")
source(file.path(ROOT, "stats", "R", "helpers.R"))

d    <- readRDS(file.path(OUT, "data", "analysis_dataset.rds"))
long <- read_csv(file.path(OUT, "data", "amr_long_clean.csv"), show_col_types = FALSE,
                 progress = FALSE)
N <- nrow(d)
message(sprintf("=== S03: AMR catalogue (n=%d genomes, %d determinant observations)",
                N, nrow(long)))

# ---------------------------------------------------------------------------
# 1. Determinant-level prevalence
# ---------------------------------------------------------------------------
# determinant_category is attached in S01 from the S10 lookup. Carrying it into the
# catalogue means a reader can see which rows are acquired without consulting a second
# file, and that no row is silently treated as acquired by default.
stopifnot("determinant_category" %in% names(long))

det <- long %>%
  distinct(isolate_id, determinant_clean, determinant_type, determinant_category,
           drug_class_std, is_partial) %>%
  group_by(determinant = determinant_clean, determinant_type, determinant_category,
           drug_class = drug_class_std) %>%
  summarise(n_positive = n_distinct(isolate_id),
            n_partial_calls = sum(is_partial, na.rm = TRUE), .groups = "drop") %>%
  rowwise() %>%
  mutate(ci = list(prop_row(n_positive, N) %>% select(-label, -n_positive, -n_total))) %>%
  unnest(ci) %>% ungroup() %>%
  mutate(n_total = N) %>%
  select(determinant, determinant_category, determinant_type, drug_class,
         n_positive, n_total,
         percent, ci_lower, ci_upper, prevalence_ci = ci_text, n_partial_calls) %>%
  arrange(desc(n_positive))

common <- det %>% filter(percent >= 1)
rare   <- det %>% filter(percent < 1)

save_table(common, "table03_determinant_prevalence",
           title = "Table 3. Prevalence of AMR determinants detected in >=1% of analysed genomes",
           note = paste("Denominator n =", N, "dereplicated QC-passing genomes.",
                        "95% CI by the Wilson method. Genotype only: a determinant detected in an",
                        "assembly is not a measured susceptibility result.",
                        "Determinants below 1% are reported in Supplementary Table S5."))
save_table(rare, "tableS05_rare_determinants",
           title = "Supplementary Table S5. AMR determinants detected in <1% of analysed genomes",
           note = "Reported in full rather than discarded; rare determinants include the emerging carbapenemase alleles of greatest surveillance interest.")

message(sprintf("  determinants: %d total, %d at >=1%%, %d rare (<1%%)",
                nrow(det), nrow(common), nrow(rare)))

# ---------------------------------------------------------------------------
# 2. Mechanism-level prevalence, intrinsic separated
# ---------------------------------------------------------------------------
# Three origins, never two. The previous version of this table had only "Acquired" and
# "Intrinsic", which put the chromosomal mutation mechanisms - QRDR substitutions, oprD
# loss, mexR/nalC de-repression, ampC regulators - in the acquired group. They are
# resistance determinants, but they arise by mutation of a resident gene, so they are
# their own category throughout this analysis.
ACQ_LABELS <- c(
  acq_carbapenemase_MBL         = "Carbapenemase, metallo-beta-lactamase",
  acq_carbapenemase_serine      = "Carbapenemase, serine",
  acq_ESBL                      = "Extended-spectrum beta-lactamase",
  acq_narrow_betalactamase      = "Narrow-spectrum beta-lactamase",
  acq_other_betalactamase       = "Beta-lactamase, other family",
  acq_aminoglycoside_16S_RMTase = "16S rRNA methyltransferase",
  acq_aminoglycoside_modifying  = "Aminoglycoside-modifying enzyme",
  acq_quinolone                 = "Quinolone determinant (qnr/qep/crpP)",
  acq_tigecycline_efflux        = "Tigecycline efflux (tmexCD-toprJ)",
  acq_phenicol                  = "Phenicol resistance",
  acq_sulfonamide               = "Sulfonamide resistance",
  acq_trimethoprim              = "Trimethoprim resistance",
  acq_tetracycline              = "Tetracycline resistance",
  acq_macrolide                 = "Macrolide resistance",
  acq_rifampicin                = "Rifampicin resistance (arr)",
  acq_fosfomycin                = "Fosfomycin resistance (acquired fos)",
  acq_bleomycin                 = "Bleomycin resistance (ble)",
  acq_colistin                  = "Mobile colistin resistance (mcr)")

MUT_LABELS <- c(
  has_fluoroquinolone_QRDR_pos  = "Fluoroquinolone QRDR substitution",
  has_carbapenem_porin_loss_pos = "oprD porin loss",
  has_efflux_regulator_pos      = "Efflux regulator mutation (mexR/nalC/nalD/mexZ)",
  has_AmpC_regulator_pos        = "AmpC regulator mutation (ampD/ampR/dacB)",
  has_polymyxin_associated_pos  = "Polymyxin-associated mutation")

INT_LABELS <- c(
  has_AmpC_intrinsic_pos             = "Intrinsic AmpC (blaPDC)",
  has_oxacillinase_intrinsic_pos     = "Intrinsic oxacillinase (OXA-50 family)",
  has_aminoglycoside_intrinsic_pos   = "Intrinsic aminoglycoside phosphotransferase",
  has_chloramphenicol_intrinsic_pos  = "Intrinsic chloramphenicol acetyltransferase (catB7)",
  has_fosfomycin_intrinsic_pos       = "Intrinsic fosfomycin resistance (fosA)",
  has_efflux_component_intrinsic_pos = "Intrinsic RND efflux components (mex/opr)")

mech_block <- function(labels, origin_label) {
  present <- labels[names(labels) %in% names(d)]
  if (!length(present)) return(NULL)
  imap_dfr(present, function(lab, col) {
    prop_row(sum(d[[col]], na.rm = TRUE), N, label = lab) %>%
      mutate(origin = origin_label, variable = col)
  })
}

mech <- bind_rows(
  mech_block(ACQ_LABELS, "Acquired"),
  mech_block(MUT_LABELS, "Chromosomal mutation"),
  mech_block(INT_LABELS, "Intrinsic (core genome)")
) %>%
  select(mechanism = label, origin, variable, n_positive, n_total, percent,
         ci_lower, ci_upper, prevalence_ci = ci_text) %>%
  mutate(origin = factor(origin, levels = c("Acquired", "Chromosomal mutation",
                                            "Intrinsic (core genome)"))) %>%
  arrange(origin, desc(percent))

save_table(mech, "table04_mechanism_prevalence",
           title = "Table 4. Prevalence of resistance mechanisms by determinant origin",
           note = paste("Three origins, reported separately and never pooled. Acquired mechanisms are",
                        "built from determinants the S10 lookup classifies as acquired. Chromosomal",
                        "mutation mechanisms come from the AMRFinderPlus organism-specific point",
                        "mutation screen: they are resistance determinants, but they arise by mutation",
                        "of a resident gene, not by acquisition. Intrinsic mechanisms are part of the",
                        "P. aeruginosa core genome and are near-universal by definition; they are shown",
                        "for completeness and are not evidence of acquired resistance.",
                        "95% CI by the Wilson method."))

message("  acquired mechanism prevalence (top 8):")
mech %>% filter(origin == "Acquired") %>% head(8) %>%
  pwalk(function(mechanism, origin, variable, n_positive, n_total, percent,
                 ci_lower, ci_upper, prevalence_ci)
    message(sprintf("    %-40s %5d  %s%%", mechanism, n_positive, prevalence_ci)))

# ---------------------------------------------------------------------------
# 3. Antimicrobial class coverage
# ---------------------------------------------------------------------------
# The primary number is ACQUIRED carriage per class. The all-determinant count is kept
# beside it rather than replacing it, because the gap between the two columns is itself
# the point: beta-lactam and aminoglycoside approach 100% on intrinsic genes alone.
class_counts <- function(df) {
  df %>%
    filter(drug_class_std != NOT_RECORDED) %>%
    distinct(isolate_id, drug_class_std) %>%
    count(drug_class = drug_class_std, name = "n_positive")
}
cls_all <- class_counts(long) %>% rename(n_any_determinant = n_positive)
cls <- long %>%
  filter(determinant_category == "acquired_amr_gene") %>%
  class_counts() %>%
  full_join(cls_all, by = "drug_class") %>%
  mutate(n_positive = replace_na(n_positive, 0L),
         n_any_determinant = replace_na(n_any_determinant, 0L)) %>%
  rowwise() %>%
  mutate(ci = list(prop_row(n_positive, N) %>% select(-label, -n_positive, -n_total))) %>%
  unnest(ci) %>% ungroup() %>%
  mutate(n_total = N,
         pct_any_determinant = round(100 * n_any_determinant / N, 1)) %>%
  select(drug_class, n_positive, n_total, percent, ci_lower, ci_upper,
         prevalence_ci = ci_text, n_any_determinant, pct_any_determinant) %>%
  arrange(desc(n_positive))

save_table(cls, "table05_class_prevalence",
           title = "Table 5. Genomes carrying at least one ACQUIRED determinant per antimicrobial class",
           note = paste("Classes are taken from the AMRFinderPlus class vocabulary, not reassigned.",
                        "n_positive and percent count acquired determinants only, classified by the",
                        "S10 lookup (see DETERMINANT_CLASSIFICATION.md). n_any_determinant is the same",
                        "count with intrinsic determinants and chromosomal mutations included, shown",
                        "for comparison: beta-lactam and aminoglycoside approach 100% on intrinsic",
                        "genes alone, which is why they are not the primary number.",
                        "A genome may appear under several classes."))

message("  acquired carriage by class (top 8):")
cls %>% head(8) %>%
  pwalk(function(drug_class, n_positive, n_total, percent, ci_lower, ci_upper,
                 prevalence_ci, n_any_determinant, pct_any_determinant)
    message(sprintf("    %-22s acquired %5d (%4.1f%%)   any determinant %5d (%4.1f%%)",
                    drug_class, n_positive, percent, n_any_determinant, pct_any_determinant)))

# ---------------------------------------------------------------------------
# 4. Determinant burden per genome
# ---------------------------------------------------------------------------
burden <- bind_rows(
  describe_continuous(d$n_acquired_genes, "Acquired AMR determinants per genome"),
  describe_continuous(d$n_acquired_classes, "Antimicrobial classes with an acquired determinant"),
  describe_continuous(d$n_intrinsic_determinants, "Intrinsic resistance determinants per genome"),
  describe_continuous(d$n_point_mutations, "Resistance-associated chromosomal mutations per genome"),
  describe_continuous(d$n_amr_determinants_all, "All AMR determinants reported per genome")
)
save_table(burden, "tableS06_determinant_burden",
           title = "Supplementary Table S6. Determinant burden per genome, by determinant category",
           note = paste("Categories are assigned by the S10 classification lookup and are never pooled:",
                        "acquired determinants, intrinsic core-genome determinants and chromosomal",
                        "resistance mutations are counted separately. The final row is every AMR",
                        "determinant AMRFinderPlus reported, shown so the three categories can be",
                        "reconciled against the raw output.",
                        "Carriage is presence per genome, not number of hits: a repeated element such",
                        "as the class 1 integron is routinely split across contigs in a draft assembly."))

# ---------------------------------------------------------------------------
# 5. The classification itself, as a reportable table
# ---------------------------------------------------------------------------
# Nothing is assumed acquired: this is the audit trail for how each determinant was
# categorised, summarised to the level a supplementary table can carry.
class_tab <- read_csv(file.path(OUT, "data", "determinant_classification.csv"),
                      show_col_types = FALSE, progress = FALSE)
class_summary <- class_tab %>%
  count(classification, rule_applied, classification_confidence,
        name = "n_determinants") %>%
  arrange(classification, rule_applied)
save_table(class_summary, "tableS08_determinant_classification",
           title = "Supplementary Table S8. Determinant classification, by rule applied",
           note = paste("Every determinant detected in the collection is assigned to exactly one",
                        "category by the first matching rule. R1 non-AMR stress/virulence; R2",
                        "chromosomal point mutation; R3 curated core-genome symbol; R3b AMRFinderPlus",
                        "Element name family annotation; R4 prevalence >=95%; R5 uncertain 50-95%;",
                        "R6 acquired. The per-determinant lookup with rationale and evidence is",
                        "outputs/data/determinant_classification.csv; the methodology is in",
                        "DETERMINANT_CLASSIFICATION.md."))

message("\n  determinant classification:")
class_tab %>% count(classification, sort = TRUE) %>%
  pwalk(function(classification, n)
    message(sprintf("    %-36s %5d determinants", classification, n)))

message("S03 complete.")
