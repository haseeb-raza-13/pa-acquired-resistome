# Code for: The global acquired resistome of *Pseudomonas aeruginosa* is shaped by lineage inheritance rather than geography

Haseeb Raza, Mohammad Adan, Qurat Ul Ain Luqman, Atika Hashmi, Tayyaba Bint Tariq,
Shakira Ghazanfar and Umer Zeeshan Ijaz (corresponding author)

This repository holds the code that downloaded the genomes, analysed them and drew the
figures. It does not hold the code that typeset the manuscript.

## What the code does

5,473 dereplicated, quality-controlled public *P. aeruginosa* genomes from 51 countries are
analysed. Every detected resistance determinant is classified as acquired, intrinsic,
chromosomal mutation or non-AMR by an ordered rule cascade with automated control
assertions. Only the acquired fraction is compared across geography, time and lineage.
Mobile element typing and within-lineage phylogenies then test whether the class 1
integron carrying that fraction is inherited within lineages or repeatedly reacquired.

## Layout

The folders keep the layout of the working project, because the scripts call one another
by relative path.

| Folder | Role | Scripts |
| --- | --- | --- |
| `scripts/` | **Download** the genomes and build the curated isolate table | `build_dataset.py`, `download_fasta.py`, `verify_fasta_files.py`, `verify_rows.py`, `summarize_dataset.py` |
| `pipeline/` | **Genomic analysis**: assembly QC, species ANI, CheckM2, MLST, AMRFinderPlus, RGI, Mash dereplication, reference mapping | `00`–`16`, `Snakefile`, `config.sh`, `config.yaml`, `run_all.sh` |
| `stats/` | **Statistical analysis**: cleaning, the determinant classification, prevalence, mixed-effects models, spatial statistics, integron inheritance, temporal windows, the accession table | `01`–`05`, `08`–`14`, `18`, `19`, `22`, `R/helpers.R` |
| `stats/` | **Figures** | `06`, `07`, `15`, `16`, `17`, `20`, `21`, `R/theme_pub.R`, `run_bare_figures.sh` |
| `plasmid/` | **Mobile element typing**: MOB-suite, IntegronFinder, vehicle assignment, integrase class; the plasmid figures | `01`–`08` |
| `phylo/` | **Phylogenetics**: core-SNP trees for ST235, ST111 and ST175, and the Fitch permutation test with ancestral state reconstruction | `01`, `02` |
| `environments/` | Exact software versions, one conda environment per tool group | `pa_*.yml` |

## Input data

All genomes are public. **Supplementary Data S17** of the paper lists all 16,036 curated
genomes with their GenBank assembly, BioSample, BioProject and read-run accessions, and
whether each was analysed or excluded and why. It is the definitive list of the genomes
used.

`scripts/build_dataset.py` reads three public tables, placed in `raw/` before it runs:

| File | Source |
| --- | --- |
| `PDG000000036.1791.amr.metadata.tsv` | NCBI Pathogen Detection, *P. aeruginosa* isolate and AMRFinderPlus table, release PDG000000036.1791: `https://ftp.ncbi.nlm.nih.gov/pathogen/Results/Pseudomonas_aeruginosa/` |
| `assembly_summary_pa.txt` | GenBank assembly index: `https://ftp.ncbi.nlm.nih.gov/genomes/genbank/bacteria/Pseudomonas_aeruginosa/assembly_summary.txt` |
| `ena_runs_pa.tsv` | ENA read-run report: `https://www.ebi.ac.uk/ena/portal/api/search?result=read_run&query=tax_tree(287)` |

NCBI replaces Pathogen Detection releases over time, and release 1791 is no longer served.
Every genome is fixed by its assembly accession in Data S17, so the set can always be
retrieved even though the release table cannot.

`plasmid/analysis_set_fasta.tsv` lists the 5,473 analysed genomes and their FASTA file
names. It is read by the plasmid and phylogeny stages, and is included here because no
script writes it.

## Software

Create the environments from `environments/` before running anything:

```bash
for f in environments/*.yml; do conda env create -f "$f"; done
```

The key versions are AMRFinderPlus 4.2.7, MOB-suite 3.1.9, IntegronFinder 2.0.6, snippy
4.4.5, IQ-TREE 3.1.3, CheckM2 1.1.0, MLST 2.35.0, RGI 6.0.8, QUAST 5.3.0, Mash 2.3, and
R 4.5.3 with lme4. The exact version of every package is in the `.yml` files.

The pipeline ran on Linux (Ubuntu 22.04 under WSL2) with 18 CPU cores.

## Paths

Two environment variables set where the code reads and writes. If they are not set, the
code uses the defaults shown.

| Variable | Meaning | Default |
| --- | --- | --- |
| `PA_PROJECT` | the project root, the folder holding `scripts/`, `stats/` and the rest | the current directory |
| `PA_WORK` | a scratch directory for per-genome tool output, best on a local Linux disk | `~/pa_work` |

Run every command from the project root. `pipeline/config.yaml` is the Snakemake
configuration and holds placeholder paths (`/path/to/...`) to edit before use.

## Run order

```bash
# 1. download
python scripts/build_dataset.py          # curated isolate table, 16,036 genomes
python scripts/download_fasta.py 8       # assemblies, each checked against its byte size
python scripts/verify_fasta_files.py     # gzip integrity, contig count, genome size
python scripts/verify_rows.py 50         # re-checks random rows against live NCBI and ENA

# 2. genomic analysis (each stage resumes if interrupted)
bash pipeline/run_all.sh --test 150      # the whole chain on 150 genomes first
bash pipeline/run_full.sh                # all genomes, as run for the paper: stages 02 to 16
                                         # in concurrent waves, CheckM2 off the critical path

# 3. statistical analysis
python3 stats/09_inventory_idmap.py      # identifier crosswalk
python3 stats/10_master_analytic_dataset.py   # determinant classification; must precede 01
bash stats/run_stats.sh                  # stages 01 to 08
Rscript stats/11_geospatial.R
python3 stats/12_mge_evidence.py
Rscript stats/13_spatial_units.R
Rscript stats/14_spatial_statistics.R

# 4. mobile elements and phylogenetics
bash plasmid/05_run_all.sh               # MOB-suite and IntegronFinder
python3 plasmid/03_assign_vehicles.py
python3 plasmid/06_positive_vs_negative.py
python3 plasmid/07_integron_elements.py
python3 plasmid/08_integrase_class.py
bash phylo/01_core_trees.sh              # ST235, ST111, ST175 core-SNP trees
Rscript phylo/02_ancestral_states.R      # Fitch permutation test, ancestral states

# 5. integron inheritance, temporal analysis, accession table
Rscript stats/18_integron_lineage.R
Rscript stats/19_temporal_windows.R
python3 stats/22_accession_table.py

# 6. figures, without titles or captions burned into the image
bash stats/run_bare_figures.sh
Rscript stats/20_figures_integron_lineage.R
Rscript stats/21_figures_temporal.R
python3 plasmid/04_figures_plasmid.py    # in the pa_circos environment
```

## Figures

| Figure | Script |
| --- | --- |
| 1 Collection composition | `stats/06_figures_main.R` |
| 2 Multivariate global map | `stats/17_multivariate_map.R` |
| 3 Acquired resistance epidemiology | `stats/16_composite_figures.R` |
| 4 Determinant by sequence type | `stats/06_figures_main.R` |
| 5 Integron carriage and the lineage phylogenies | `stats/20_figures_integron_lineage.R` |
| 6 Sampling density and temporal windows | `stats/21_figures_temporal.R` |
| 7 Vehicle composition | `plasmid/04_figures_plasmid.py` |
| 8 Determinant vehicles | `plasmid/04_figures_plasmid.py` |

Supplementary figures come from `stats/07`, `08`, `11`, `13`, `14`, `15` and `16`.

## Outputs

Tables are written to `stats/outputs/tables/`, figures to `stats/outputs/figures/` (PDF,
600 dpi TIFF and JPG), analysis datasets to `stats/outputs/data/`, and logs, including R
session and package versions, to `stats/outputs/logs/`.

## Licence

MIT. See `LICENSE`.
