#!/usr/bin/env Rscript
# Build a neighbour-joining tree from a `mash triangle` lower-triangular matrix.
#
# Usage: Rscript nj_from_mash_triangle.R <triangle.tsv> <out.newick>
#
# mash triangle output:
#   line 1      : number of genomes
#   line i+1    : <path>\t<d_i1>\t<d_i2>\t...\t<d_i(i-1)>
# Tip labels are reduced to the isolate id so the tree joins to the metadata tables.

suppressPackageStartupMessages(library(ape))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) stop("need <triangle.tsv> <out.newick>")

lines <- readLines(args[1])
n <- as.integer(trimws(lines[1]))
message("genomes in matrix: ", n)

labels <- character(n)
m <- matrix(0, n, n)

for (i in seq_len(n)) {
  parts <- strsplit(lines[i + 1], "\t", fixed = TRUE)[[1]]
  labels[i] <- sub("\\.fna$", "", basename(parts[1]))
  if (i > 1) {
    d <- suppressWarnings(as.numeric(parts[2:i]))
    d[is.na(d)] <- 0
    m[i, 1:(i - 1)] <- d
    m[1:(i - 1), i] <- d
  }
}
dimnames(m) <- list(labels, labels)

tr <- nj(as.dist(m))
# Negative branch lengths are a known NJ artefact on near-identical genomes; clamp them
# so downstream plotting and any distance-based use stay well defined.
if (any(tr$edge.length < 0)) {
  message("clamping ", sum(tr$edge.length < 0), " negative branch lengths to 0")
  tr$edge.length[tr$edge.length < 0] <- 0
}
tr <- ladderize(tr)
write.tree(tr, args[2])
message("tips written: ", length(tr$tip.label), " -> ", args[2])
