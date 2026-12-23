#!/usr/bin/env bash
# Stage 00b - tooling for the AMR analysis layer: RGI + CARD, and R packages.
#
# RGI is the complementary caller. AMRFinderPlus stays primary (NCBI reference gene
# catalogue, curated for surveillance); RGI adds what AMRFinderPlus does not carry -
# the CARD Antibiotic Resistance Ontology: resistance mechanism, drug class and AMR
# gene family for every hit. Running both and reporting the intersection is more
# defensible than trusting either alone.

source "$(dirname "$0")/config.sh"
need_dirs
# shellcheck disable=SC1090
source "$CONDA_SH"

log "=== Stage 00b: AMR analysis tooling"

# ---------------------------------------------------------------- RGI + CARD
if conda env list | awk '{print $1}' | grep -qx "$ENV_RGI"; then
    log "RGI env '$ENV_RGI' already present"
else
    log "creating '$ENV_RGI' (rgi) - this takes several minutes"
    conda create -y -n "$ENV_RGI" -c conda-forge -c bioconda rgi \
        >"$LOGS/00b_rgi_env.log" 2>&1 || { log "RGI env creation FAILED"; exit 1; }
fi

if [[ -s "$CARD_DIR/card.json" ]]; then
    log "CARD data already present in $CARD_DIR"
else
    log "downloading CARD database"
    mkdir -p "$CARD_DIR"
    ( cd "$CARD_DIR" \
      && curl -sSL -o card-data.tar.bz2 https://card.mcmaster.ca/latest/data \
      && tar -xjf card-data.tar.bz2 ) >>"$LOGS/00b_card.log" 2>&1 \
      || { log "CARD download FAILED"; exit 1; }
fi

# RGI keeps its loaded database inside the env, so load it once here.
if [[ -s "$CARD_DIR/card.json" ]]; then
    ver="$(python3 -c "import json;print(json.load(open('$CARD_DIR/card.json'))['_version'])" 2>/dev/null || echo unknown)"
    log "CARD version: $ver"
    echo "$ver" > "$CARD_DIR/CARD_VERSION.txt"
    conda run -n "$ENV_RGI" rgi load --card_json "$CARD_DIR/card.json" --local \
        >>"$LOGS/00b_card.log" 2>&1 || log "rgi load reported an issue - see log"
    conda run -n "$ENV_RGI" rgi database --version --local 2>&1 | sed 's/^/  rgi db: /' || true
fi

# ---------------------------------------------------------------- tree builder
# mashtree gives a whole-collection tree in minutes where a core-genome alignment of
# thousands of genomes would take days.
if conda run -n "$ENV_TREE" which mashtree >/dev/null 2>&1; then
    log "mashtree already present in '$ENV_TREE'"
else
    log "installing mashtree + fasttree into '$ENV_TREE'"
    conda create -y -n "$ENV_TREE" -c conda-forge -c bioconda mashtree fasttree \
        >"$LOGS/00b_tree_env.log" 2>&1 || log "tree env creation FAILED (non-fatal)"
fi

# ---------------------------------------------------------------- R packages
# pa_stats already carries ggplot2, ComplexHeatmap, ggtree, ape, dplyr, tidyr, readr,
# patchwork and scales. Only ggtreeExtra is missing for the annotated-tree figure.
if [[ -d "$(conda info --base)/envs/$ENV_R/lib/R/library/ggtreeExtra" ]]; then
    log "ggtreeExtra already present"
else
    log "installing ggtreeExtra into '$ENV_R' (non-fatal if it fails)"
    conda install -y -n "$ENV_R" -c conda-forge -c bioconda bioconductor-ggtreeextra \
        >"$LOGS/00b_r_pkgs.log" 2>&1 || log "ggtreeExtra install failed - figures fall back to ggtree alone"
fi

log "Stage 00b complete"
stage_done 00b
