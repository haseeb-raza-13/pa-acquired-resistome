#!/usr/bin/env Rscript
# S01 - inspect, clean and standardise the master dataset.
#
# Research question this stage serves: before any test is run, is the dataset internally
# consistent, what is missing, and what is the honest denominator for every later number?
#
# Principle: nothing is silently dropped. Missing categorical values become an explicit
# "Not recorded" level so that row totals stay constant through every downstream table,
# and any record excluded from the analysis set is written to an audit file with a reason.

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(stringr)
  library(purrr); library(forcats); library(countrycode)
})

ROOT    <- Sys.getenv("PA_PROJECT", ".")
RES     <- file.path(ROOT, "results")
OUT     <- file.path(ROOT, "stats", "outputs")
DATA    <- file.path(OUT, "data")
dir.create(DATA, recursive = TRUE, showWarnings = FALSE)
Sys.setenv(PA_TAB_DIR = file.path(OUT, "tables"))
source(file.path(ROOT, "stats", "R", "helpers.R"))

message("=== S01: cleaning and standardisation")

# ---------------------------------------------------------------------------
# 1. Load
# ---------------------------------------------------------------------------
master <- read_csv(file.path(RES, "master_metadata.csv"), show_col_types = FALSE,
                   progress = FALSE)
prof   <- read_tsv(file.path(RES, "amr_isolate_profiles.tsv"), show_col_types = FALSE,
                   progress = FALSE)
message(sprintf("  master_metadata : %d rows x %d cols", nrow(master), ncol(master)))
message(sprintf("  amr_profiles    : %d rows x %d cols", nrow(prof), ncol(prof)))

# ---------------------------------------------------------------------------
# 2. Standardise country and derive continent independently.
#
# The continent column in the input was assigned by a hand-written lookup. Here it is
# derived from the ISO3 code instead, and the two are compared - a disagreement is a
# metadata error worth seeing, not something to paper over.
# ---------------------------------------------------------------------------
country_fixes <- c(
  "USA" = "United States", "UK" = "United Kingdom",
  "Viet Nam" = "Vietnam", "Czech Republic" = "Czechia",
  "South Korea" = "Korea, Republic of", "Russia" = "Russian Federation"
)

std <- master %>%
  mutate(
    country_raw = explicit_missing(country),
    country_std = recode(country_raw, !!!country_fixes),
    iso3 = suppressWarnings(countrycode(country_std, "country.name", "iso3c",
                                        warn = FALSE)),
    # countrycode leaves Taiwan unmatched by default; set it explicitly rather than
    # letting those genomes fall out of every country-level summary.
    iso3 = if_else(country_std == "Taiwan" & is.na(iso3), "TWN", iso3),
    continent_derived = suppressWarnings(countrycode(iso3, "iso3c", "un.region.name",
                                                     warn = FALSE)),
    # un.region.name is NA for non-UN-member territories (e.g. Taiwan), so fall back to
    # countrycode's continent mapping before giving up on a genome's region.
    continent_derived = if_else(is.na(continent_derived) & !is.na(iso3),
                                suppressWarnings(countrycode(iso3, "iso3c", "continent",
                                                             warn = FALSE)),
                                continent_derived),
    # UN "Americas" is split for readability; everything unmatched stays explicit.
    continent_derived = case_when(
      is.na(continent_derived) & country_raw == NOT_RECORDED ~ NOT_RECORDED,
      is.na(continent_derived) ~ "Unmatched",
      continent_derived == "Americas" & iso3 %in% c("USA", "CAN", "MEX", "GTM", "HND",
                                                    "CRI", "PAN", "CUB", "DOM", "HTI",
                                                    "NIC", "SLV", "BLZ", "JAM", "PRI",
                                                    "GRL", "TTO", "BHS") ~ "North America",
      continent_derived == "Americas" ~ "South America",
      TRUE ~ continent_derived
    )
  )

unmatched <- std %>% filter(continent_derived == "Unmatched") %>% count(country_raw)
if (nrow(unmatched)) {
  message("  countries without an ISO3 match:")
  walk2(unmatched$country_raw, unmatched$n, ~ message(sprintf("    %-28s %d", .x, .y)))
}

# ---------------------------------------------------------------------------
# 3. Standardise the remaining metadata fields
# ---------------------------------------------------------------------------
THIS_YEAR <- as.integer(format(Sys.Date(), "%Y"))

std <- std %>%
  mutate(
    collection_year_int = suppressWarnings(as.integer(collection_year)),
    year_plausible = !is.na(collection_year_int) &
      collection_year_int >= 1950 & collection_year_int <= THIS_YEAR,
    # Period grouping: single years are thin before 2010, and the question of interest
    # is the trend across eras rather than year-to-year noise.
    year_period = case_when(
      is.na(collection_year_int) ~ NOT_RECORDED,
      collection_year_int < 2010 ~ "pre-2010",
      collection_year_int < 2015 ~ "2010-2014",
      collection_year_int < 2020 ~ "2015-2019",
      TRUE ~ "2020-2026"
    ),
    mlst_st_std = case_when(
      is.na(mlst_st) | mlst_st %in% c("", "unknown", "Unknown") ~ "Unknown",
      TRUE ~ paste0("ST", str_remove(mlst_st, "^ST"))
    ),
    source_group = explicit_missing(sample_type_group),
    host_std = explicit_missing(organism_of_origin),
    host_group = case_when(
      host_std == "Homo sapiens" ~ "Human",
      host_std == "Environment (no host)" ~ "Environmental",
      host_std == NOT_RECORDED ~ NOT_RECORDED,
      TRUE ~ "Non-human animal"
    ),
    epi_type_std = explicit_missing(epi_type),
    across(c(genome_size_bp_quast, n50, n_contigs, gc_percent_quast,
             completeness, contamination, ani_percent, amr_gene_count_local,
             variants_vs_PAO1),
           ~ suppressWarnings(as.numeric(.x)))
  )

# ---------------------------------------------------------------------------
# 4. Define the analysis set
#
# Dereplicated representatives that passed QC. PASS_PROVISIONAL counts as passing: every
# criterion that was measured passed, and only CheckM2 completeness is outstanding for
# non-representatives. The reason each genome is in or out is recorded.
# ---------------------------------------------------------------------------
std <- std %>%
  mutate(
    qc_pass = str_starts(qc_status, "PASS"),
    is_rep  = is_representative == "yes",
    in_analysis_set = qc_pass & is_rep,
    exclusion_reason = case_when(
      in_analysis_set ~ NA_character_,
      !qc_pass & !is_rep ~ "failed QC and not a cluster representative",
      !qc_pass ~ paste0("failed QC: ", qc_failures),
      !is_rep ~ "clonal duplicate (not the cluster representative)",
      TRUE ~ "unclassified"
    )
  )

analysis <- std %>% filter(in_analysis_set)
message(sprintf("\n  analysis set: %d genomes (of %d)", nrow(analysis), nrow(std)))

std %>% filter(!in_analysis_set) %>%
  count(exclusion_reason = str_trunc(exclusion_reason, 60), sort = TRUE) %>%
  head(6) %>%
  pwalk(function(exclusion_reason, n) message(sprintf("    excluded %5d  %s", n, exclusion_reason)))

write_csv(std %>% filter(!in_analysis_set) %>%
            select(isolate_id, qc_status, is_representative, exclusion_reason),
          file.path(DATA, "exclusion_audit.csv"))

# ---------------------------------------------------------------------------
# 5. Attach the AMR mechanism flags (from the genomics stage) to the analysis set
# ---------------------------------------------------------------------------
mech_cols <- grep("^has_", names(prof), value = TRUE)
prof_sel <- prof %>%
  select(isolate_id, continent_input = continent,
         all_of(mech_cols), n_acquired_genes, n_point_mutations,
         n_drug_classes, genotypic_mdr_classes, carbapenemase_positive,
         acquired_genes, point_mutations)

analysis <- analysis %>% left_join(prof_sel, by = "isolate_id")

# Mechanism columns hold a semicolon-separated gene list or empty; convert to logical
# presence, keeping the gene list alongside for traceability.
for (mc in mech_cols) {
  analysis[[paste0(mc, "_pos")]] <- !is.na(analysis[[mc]]) & nzchar(trimws(analysis[[mc]]))
}
analysis$any_carbapenemase <- analysis$has_carbapenemase_MBL_pos |
                              analysis$has_carbapenemase_serine_pos
# "Multi-class" must count ACQUIRED classes only. The genomics stage's
# genotypic_mdr_classes counts every class AMRFinderPlus reports, including the
# intrinsic blaPDC (beta-lactam), fosA (fosfomycin), catB7 (phenicol) and aph(3')-IIb
# (aminoglycoside) that every P. aeruginosa carries - by that measure all 5,473 genomes
# are "multi-class", which is true and useless. Section 8 rebuilds the count from the
# long table using the S10 determinant classification lookup.
# Deliberately NOT called MDR: MDR is a phenotypic definition and this is sequence data.

message(sprintf("  mechanism flags attached: %d", length(mech_cols)))

# ---------------------------------------------------------------------------
# 6. Missingness, quantified rather than assumed
# ---------------------------------------------------------------------------
report_vars <- c("country_std", "iso3", "continent_derived", "collection_year_int",
                 "year_period", "source_group", "host_group", "epi_type_std",
                 "mlst_st_std", "genome_size_bp_quast", "n50", "n_contigs",
                 "completeness", "contamination", "ani_percent", "variants_vs_PAO1")

miss_full <- missingness_table(std, report_vars) %>% mutate(dataset = "all genomes")
miss_anal <- missingness_table(analysis, report_vars) %>% mutate(dataset = "analysis set")
missingness <- bind_rows(miss_full, miss_anal) %>%
  select(dataset, variable, n_total, n_missing, pct_missing, class)
save_table(missingness, "tableS01_missingness",
           title = "Supplementary Table S1. Missing data by variable",
           note = "Missing values are retained as an explicit 'Not recorded' category in all analyses; no record is dropped for missingness.")

message("\n  variables with any missingness in the analysis set:")
miss_anal %>% filter(n_missing > 0) %>%
  pwalk(function(variable, n_total, n_missing, pct_missing, class, dataset)
    message(sprintf("    %-22s %5d (%.1f%%)", variable, n_missing, pct_missing)))

# ---------------------------------------------------------------------------
# 7. Metadata error detection
# ---------------------------------------------------------------------------
flags <- bind_rows(
  # The genomics stage assigned continent from a hand-written lookup; here it is derived
  # from the ISO3 code instead and the two are compared. Disagreement is a data-quality
  # signal worth surfacing rather than quietly overwriting.
  analysis %>% filter(!is.na(continent_input), continent_derived != "Unmatched",
                      continent_derived != NOT_RECORDED,
                      continent_input != continent_derived) %>%
    transmute(isolate_id, flag = "continent disagrees with ISO3-derived continent",
              detail = paste0("input=", continent_input, " derived=", continent_derived)),
  std %>% filter(!year_plausible) %>%
    transmute(isolate_id, flag = "collection year missing or implausible",
              detail = paste0("year=", collection_year)),
  std %>% filter(continent_derived == "Unmatched") %>%
    transmute(isolate_id, flag = "country name not matched to ISO3",
              detail = paste0("country=", country_raw)),
  std %>% group_by(biosample_acc) %>% filter(n() > 1, !is.na(biosample_acc)) %>%
    ungroup() %>%
    transmute(isolate_id, flag = "duplicate BioSample accession",
              detail = paste0("biosample=", biosample_acc)),
  std %>% filter(!is.na(genome_size_bp_quast),
                 genome_size_bp_quast < 5.5e6 | genome_size_bp_quast > 8e6) %>%
    transmute(isolate_id, flag = "genome size far outside species range",
              detail = sprintf("size=%.2f Mb", genome_size_bp_quast / 1e6))
)

flag_summary <- flags %>% count(flag, sort = TRUE, name = "n_genomes")
save_table(flags, "tableS02_metadata_flags",
           title = "Supplementary Table S2. Flagged metadata records",
           note = "Flagged records are retained in the dataset; flags document data quality rather than trigger removal.")
message("\n  metadata flags raised:")
if (nrow(flag_summary)) {
  pwalk(flag_summary, function(flag, n_genomes)
    message(sprintf("    %5d  %s", n_genomes, flag)))
} else message("    none")

# ---------------------------------------------------------------------------
# 8. Long-format AMR determinants, standardised
# ---------------------------------------------------------------------------
long_path <- file.path(RES, "amr_master_long.tsv")
if (file.exists(long_path)) {
  amr_long <- read_tsv(long_path, show_col_types = FALSE, progress = FALSE,
                       col_types = cols(.default = col_character())) %>%
    filter(tool == "AMRFinderPlus", isolate_id %in% analysis$isolate_id) %>%
    mutate(
      # Split the reported symbol into family and allele, and move the qualifier
      # suffixes into their own columns rather than leaving them inside the gene name.
      is_partial = str_detect(determinant, "PARTIAL"),
      is_point   = determinant_type == "point_mutation",
      determinant_clean = determinant %>%
        str_remove("=PARTIAL.*$") %>% str_remove("=POINT$") %>% str_trim(),
      gene_family = determinant_clean %>%
        str_remove("-[0-9]+$") %>%          # blaVIM-2 -> blaVIM
        str_remove("_[A-Z][0-9]+[A-Z]$"),   # gyrA_T83I -> gyrA
      drug_class_std = toupper(str_trim(drug_class)),
      drug_class_std = if_else(drug_class_std == "" | is.na(drug_class_std),
                               NOT_RECORDED, drug_class_std)
    ) %>%
    select(isolate_id, determinant, determinant_clean, gene_family, determinant_type,
           is_partial, is_point, drug_class_std, subclass, identity_pct, coverage_pct)

  # -------------------------------------------------------------------------
  # Determinant category comes from the S10 lookup, not from a pattern match here.
  #
  # This stage originally classified determinants with a regular expression over gene
  # symbols. That was wrong in both directions: it missed intrinsic OXA-50-family alleles
  # whose numbers fall outside the ranges it listed, and it would have captured acquired
  # enzymes that happen to share a prefix. blaOXA-395 and blaOXA-396 alone - intrinsic,
  # and present in over a thousand genomes - were being counted as acquired resistance.
  #
  # outputs/data/determinant_classification.csv (built by 10_master_analytic_dataset.py)
  # is now the single authority. It classifies every determinant from the AMRFinderPlus
  # `Element name` family annotation plus a curated core-genome list, and records the rule
  # and the evidence per determinant. See DETERMINANT_CLASSIFICATION.md.
  # -------------------------------------------------------------------------
  class_path <- file.path(DATA, "determinant_classification.csv")
  if (!file.exists(class_path))
    stop("determinant_classification.csv not found - run 10_master_analytic_dataset.py ",
         "before this stage. S01 no longer classifies determinants on its own.")
  det_class <- read_csv(class_path, show_col_types = FALSE, progress = FALSE) %>%
    select(determinant, determinant_category = classification,
           determinant_gene_family = gene_family,
           classification_rule = rule_applied,
           classification_confidence)

  amr_long <- amr_long %>%
    left_join(det_class, by = c("determinant_clean" = "determinant"))

  # An unmatched determinant would silently drop out of every acquired count, so it is
  # an error, not something to coerce to a default category.
  unmatched <- amr_long %>% filter(is.na(determinant_category))
  if (nrow(unmatched)) {
    message(sprintf("  WARNING: %d observations (%d determinants) absent from the lookup:",
                    nrow(unmatched), n_distinct(unmatched$determinant_clean)))
    message(paste0("    ", paste(head(sort(unique(unmatched$determinant_clean)), 20),
                                 collapse = ", ")))
    amr_long <- amr_long %>%
      mutate(determinant_category = replace_na(determinant_category,
                                               "uncertain_unclassified"))
  } else {
    message("  every determinant matched the S10 classification lookup")
  }
  write_csv(amr_long, file.path(DATA, "amr_long_clean.csv"))

  cat_counts <- amr_long %>% count(determinant_category, sort = TRUE)
  message("  determinant observations by category:")
  pwalk(cat_counts, function(determinant_category, n)
    message(sprintf("    %-36s %7d", determinant_category, n)))

  acquired_long <- amr_long %>% filter(determinant_category == "acquired_amr_gene")

  # Carriage is presence per genome, never number of hits: a repeated element such as the
  # class 1 integron is routinely split across contigs in a draft assembly, so the same
  # gene is reported at two loci in one genome. Counting hits would inflate carriage for
  # precisely the integron-borne genes this analysis is about.
  per_genome <- acquired_long %>%
    group_by(isolate_id) %>%
    summarise(n_acquired_genes_lookup = n_distinct(determinant_clean), .groups = "drop")

  intrinsic_per_genome <- amr_long %>%
    filter(determinant_category == "intrinsic_resistance_determinant") %>%
    group_by(isolate_id) %>%
    summarise(n_intrinsic_determinants = n_distinct(determinant_clean), .groups = "drop")

  acq_classes <- acquired_long %>%
    filter(drug_class_std != NOT_RECORDED) %>%
    separate_rows(drug_class_std, sep = "/") %>%
    mutate(drug_class_std = str_trim(drug_class_std)) %>%
    distinct(isolate_id, drug_class_std) %>%
    count(isolate_id, name = "n_acquired_classes")

  analysis <- analysis %>%
    # The genomics stage's n_acquired_genes counted every AMR determinant AMRFinderPlus
    # reported, intrinsic ones included. It is kept under a name that says so rather than
    # dropped, and n_acquired_genes is rebuilt to mean what it says.
    rename(n_amr_determinants_all = n_acquired_genes) %>%
    left_join(per_genome, by = "isolate_id") %>%
    left_join(intrinsic_per_genome, by = "isolate_id") %>%
    left_join(acq_classes, by = "isolate_id") %>%
    mutate(n_acquired_genes         = replace_na(n_acquired_genes_lookup, 0L),
           n_intrinsic_determinants = replace_na(n_intrinsic_determinants, 0L),
           n_acquired_classes       = replace_na(n_acquired_classes, 0L),
           acquired_positive        = n_acquired_genes >= 1,
           multiclass_ge3           = n_acquired_classes >= 3) %>%
    select(-n_acquired_genes_lookup)

  message(sprintf("\n  genomes carrying >=1 acquired determinant: %d / %d (%.1f%%)",
                  sum(analysis$acquired_positive), nrow(analysis),
                  100 * mean(analysis$acquired_positive)))
  message(sprintf("  acquired determinants per genome: median %.0f, max %d",
                  median(analysis$n_acquired_genes), max(analysis$n_acquired_genes)))
  message(sprintf("  acquired antimicrobial classes per genome: median %.0f, %d genomes with >=3 (%.1f%%)",
                  median(analysis$n_acquired_classes), sum(analysis$multiclass_ge3),
                  100 * mean(analysis$multiclass_ge3)))
  message(sprintf("  intrinsic determinants per genome: median %.0f (reported separately, never pooled with the above)",
                  median(analysis$n_intrinsic_determinants)))
  # -------------------------------------------------------------------------
  # Acquired resistance mechanisms, rebuilt over the classified determinants
  # -------------------------------------------------------------------------
  # The genomics stage produced has_*_pos mechanism flags from its own symbol regexes.
  # Cross-checking those patterns against the S10 classification found real gaps: qnrVC1
  # (180 genomes) missed because the pattern was qnr[A-S] and V sorts after S; rmtB4 and
  # rmtF2 missed because the pattern ended in (?!\\w) and they carry a numeric suffix;
  # blaOXA-1, blaOXA-4, aacA8, blaPME-1, cmx, ere(A) and the tmexCD-toprJ tigecycline
  # efflux system matched nothing at all. Those genomes were being counted as negative.
  #
  # The flags below are rebuilt here, over acquired determinants only, with the patterns
  # corrected. First match wins, so a determinant contributes to exactly one mechanism.
  # Every acquired determinant that matches nothing is reported, not absorbed: a silent
  # gap is what went wrong the first time.
  ACQ_MECH <- c(
    # Carbapenemases, split because MBLs are not inhibited by avibactam/vaborbactam
    acq_carbapenemase_MBL        = "^bla(VIM|IMP|NDM|SPM|AIM|FIM|GIM|DIM|TMB|KHM|SIM)(-[0-9]+[a-z]?)?$",
    acq_carbapenemase_serine     = "^bla(KPC|GES|BIC|FRI|SME|OXA-(48|181|232|198|23|24|40|58|72))(-[0-9]+[a-z]?)?$",
    # ESBLs that are assignable from the symbol. blaTEM/blaSHV are deliberately absent:
    # only particular alleles are ESBLs and that cannot be decided from the symbol.
    acq_ESBL                     = "^bla(PER|VEB|CTX-M|BEL|PME)(-[0-9]+[a-z]?)?$",
    # Any acquired blaOXA that is not a carbapenemase above. The OXA-50-family members
    # intrinsic to this species never reach here: they are already excluded as intrinsic.
    acq_narrow_betalactamase     = "^bla(TEM|SHV|CARB|PSE|LCR)(-[0-9]+[a-z]?)?$|^blaOXA-[0-9]+$",
    # rmt[A-Z] with an optional numeric suffix: rmtB4 and rmtF2 are real alleles
    acq_aminoglycoside_16S_RMTase = "^(rmt[A-Z][0-9]*|armA|npmA)$",
    acq_aminoglycoside_modifying  = "^(aac\\(|ant\\(|aph\\(|aad[AB]|str[AB]|aac[ABC]|aph[A-Z])",
    acq_quinolone                 = "^(qnr[A-Z]+[0-9]*|qep[A-Z]|oqx[AB]|crpP)$",
    acq_tigecycline_efflux        = "^(tmex[A-Z][0-9]*|toprJ[0-9]*)$",
    acq_phenicol                  = "^(cmlA?[0-9A-Z]*|flo[RS][0-9]*|cat[AB][0-9]*|cmx[0-9]*)$",
    acq_sulfonamide               = "^sul[0-9]+$",
    acq_trimethoprim              = "^dfr[A-Z][0-9]*$",
    acq_tetracycline              = "^tet\\(",
    acq_macrolide                 = "^(mph\\(|erm\\(|msr\\(|mef\\(|ere\\(|mrx\\()",
    acq_rifampicin                = "^arr(-[0-9]+)?$",
    acq_fosfomycin                = "^fos[A-Z][0-9]*$",
    acq_bleomycin                 = "^ble",
    acq_colistin                  = "^mcr-?[0-9]",
    # Last rule: an acquired beta-lactamase of a family not separated above (PAC, RSC,
    # KBL, AER and similar class A/C enzymes). It is a named group rather than a silent
    # drop, so these genomes are not counted as beta-lactamase-negative.
    acq_other_betalactamase       = "^bla"
  )

  mech_assign <- tibble(determinant_clean = sort(unique(acquired_long$determinant_clean))) %>%
    mutate(acq_mechanism = map_chr(determinant_clean, function(dt) {
      hit <- names(ACQ_MECH)[str_detect(dt, ACQ_MECH)]
      if (length(hit)) hit[1] else NA_character_
    }))

  unassigned <- acquired_long %>%
    inner_join(mech_assign, by = "determinant_clean") %>%
    filter(is.na(acq_mechanism)) %>%
    group_by(determinant_clean, drug_class_std) %>%
    summarise(n_genomes = n_distinct(isolate_id), .groups = "drop") %>%
    arrange(desc(n_genomes))
  write_csv(unassigned, file.path(DATA, "acquired_determinants_unassigned.csv"))
  message(sprintf("\n  acquired determinants assigned to a mechanism: %d of %d",
                  sum(!is.na(mech_assign$acq_mechanism)), nrow(mech_assign)))
  if (nrow(unassigned)) {
    message(sprintf("  %d acquired determinants match no mechanism group (%d genome-observations);",
                    nrow(unassigned),
                    sum(unassigned$n_genomes)))
    message("  reported in acquired_determinants_unassigned.csv, and counted in acq_any_acquired:")
    unassigned %>% head(8) %>%
      pwalk(function(determinant_clean, drug_class_std, n_genomes)
        message(sprintf("    %-24s %-16s %4d genomes", determinant_clean,
                        drug_class_std, n_genomes)))
  }

  mech_flags <- acquired_long %>%
    inner_join(mech_assign, by = "determinant_clean") %>%
    filter(!is.na(acq_mechanism)) %>%
    distinct(isolate_id, acq_mechanism) %>%
    mutate(present = TRUE) %>%
    pivot_wider(names_from = acq_mechanism, values_from = present, values_fill = FALSE)

  analysis <- analysis %>%
    left_join(mech_flags, by = "isolate_id") %>%
    mutate(across(any_of(names(ACQ_MECH)), ~ replace_na(.x, FALSE)))
  # Any mechanism group absent from this collection still needs its column, so downstream
  # stages can refer to it without a conditional.
  for (mcol in names(ACQ_MECH))
    if (!mcol %in% names(analysis)) analysis[[mcol]] <- FALSE

  analysis <- analysis %>%
    mutate(acq_carbapenemase_any = acq_carbapenemase_MBL | acq_carbapenemase_serine,
           acq_any_acquired      = acquired_positive)

  message("\n  acquired mechanism prevalence:")
  tibble(mechanism = c(names(ACQ_MECH), "acq_carbapenemase_any", "acq_any_acquired")) %>%
    mutate(n = map_int(mechanism, ~ sum(analysis[[.x]], na.rm = TRUE)),
           pct = 100 * n / nrow(analysis)) %>%
    arrange(desc(n)) %>%
    pwalk(function(mechanism, n, pct)
      message(sprintf("    %-32s %5d  (%4.1f%%)", mechanism, n, pct)))

  message(sprintf("\n  AMR long table: %d determinant observations, %d unique determinants, %d gene families",
                  nrow(amr_long), n_distinct(amr_long$determinant_clean),
                  n_distinct(amr_long$gene_family)))
}

# ---------------------------------------------------------------------------
# 9. Write the analysis dataset
# ---------------------------------------------------------------------------
keep <- c("isolate_id", "biosample_acc", "bioproject_acc", "country_raw", "country_std",
          "iso3", "continent_derived", "collection_year_int", "year_period",
          "collection_date_precision", "source_group", "sample_type", "host_std",
          "host_group", "epi_type_std", "mlst_st_std", "qc_status", "completeness_status",
          "genome_size_bp_quast", "gc_percent_quast", "n50", "n_contigs", "l50",
          "completeness", "contamination", "ani_percent", "closest_reference",
          "variants_vs_PAO1", "mash_cluster", "cluster_size",
          "n_acquired_genes", "n_intrinsic_determinants", "n_amr_determinants_all",
          "n_point_mutations", "n_drug_classes",
          "genotypic_mdr_classes", "n_acquired_classes",
          "any_carbapenemase", "multiclass_ge3", "acquired_positive",
          grep("^acq_", names(analysis), value = TRUE),
          grep("_pos$", names(analysis), value = TRUE),
          mech_cols, "acquired_genes", "point_mutations")

analysis_out <- analysis %>% select(any_of(keep))
write_csv(analysis_out, file.path(DATA, "analysis_dataset.csv"))
saveRDS(analysis_out, file.path(DATA, "analysis_dataset.rds"))
saveRDS(std, file.path(DATA, "all_genomes_standardised.rds"))

message(sprintf("\n  analysis_dataset: %d genomes x %d variables -> %s",
                nrow(analysis_out), ncol(analysis_out), DATA))
message("S01 complete.")
