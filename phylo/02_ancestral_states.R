#!/usr/bin/env Rscript
# PH02 - was the class 1 integron acquired once and retained, or acquired repeatedly?
#
# Reads the within-lineage core-SNP trees from PH01 and the per-genome class 1 integron call
# (P07/P08), and asks three things of each lineage:
#
#   1. Phylogenetic clustering. The Fitch parsimony score (minimum number of state changes
#      needed to explain the tips) is compared with 1,000 random permutations of the tip
#      states over the same tree. Far fewer changes than chance means integron carriage
#      follows descent; as many as chance means it is scattered across the tree.
#   2. Gains and losses. A Markov model of trait evolution (ape::ace, equal-rates and
#      all-rates-different, compared by likelihood ratio) gives the probability of carriage
#      at every internal node. A branch whose parent is more likely negative and whose child
#      is more likely positive counts as a gain; the reverse as a loss.
#   3. Root state: whether the reconstructed common ancestor of the sampled lineage carried
#      a class 1 integron.
#
# Rooting: midpoint, on the branch that contains the midpoint of the longest tip-to-tip path.
# Limits, repeated in the manuscript: recombination is not removed; trees are not dated, so
# "retained" means conserved across clades of one lineage, not over a measured time span.
#
# Outputs:
#   stats/outputs/tables/table33_integron_ancestral_states.csv
#   stats/outputs/data/integron_tree_states.csv   (node probabilities, for the figure)
#   stats/outputs/logs/PH02_ancestral_states.log

suppressPackageStartupMessages({ library(ape); library(dplyr); library(readr) })

ROOT <- Sys.getenv("PA_PROJECT", ".")
OUT  <- file.path(ROOT, "stats", "outputs")
STS  <- c("ST235", "ST111", "ST175")
NPERM <- 1000L

LOG <- file.path(OUT, "logs", "PH02_ancestral_states.log")
log_lines <- character(0)
say <- function(...) { s <- sprintf(...); message(s); log_lines <<- c(log_lines, s) }

icl <- read_csv(file.path(OUT, "data", "integrase_class.csv"), show_col_types = FALSE,
                col_types = cols(.default = col_character()))
ipg <- read_csv(file.path(OUT, "data", "integron_per_genome.csv"), show_col_types = FALSE,
                col_types = cols(.default = col_character()))
intI1 <- unique(icl$isolate_id[icl$integrase_class == "IntI1"])

midpoint_root <- function(tr) {
  D <- cophenetic.phylo(tr)
  ij <- which(D == max(D), arr.ind = TRUE)[1, ]
  path <- nodepath(tr, ij[1], ij[2])
  half <- max(D) / 2
  dn <- dist.nodes(tr)
  along <- dn[path[1], path]
  k <- which(along >= half)[1]                     # first node past the midpoint
  # root on the branch between path[k-1] and path[k]: the child of that branch is whichever
  # of the two is further from the original root
  a <- path[k - 1]; b <- path[k]
  child <- if (any(tr$edge[, 1] == a & tr$edge[, 2] == b)) b else a
  # when the midpoint falls on a terminal branch, root() needs the tip as an outgroup
  if (child <= Ntip(tr)) root(tr, outgroup = tr$tip.label[child], resolve.root = TRUE)
  else root(tr, node = child, resolve.root = TRUE)
}

fitch <- function(tr, x) {
  # x: named 0/1 vector over tips. Returns the minimum number of changes.
  n <- Ntip(tr); sets <- vector("list", n + tr$Nnode)
  for (i in seq_len(n)) sets[[i]] <- x[tr$tip.label[i]]
  score <- 0L
  po <- tr$edge[postorder(tr), ]
  for (nd in unique(po[, 1])) {
    kids <- tr$edge[tr$edge[, 1] == nd, 2]
    s <- Reduce(intersect, sets[kids])
    if (length(s)) sets[[nd]] <- s else { sets[[nd]] <- Reduce(union, sets[kids]); score <- score + 1L }
  }
  score
}

rows <- list(); node_rows <- list()
for (st in STS) {
  f <- file.path(ROOT, "phylo", paste0(st, "_core.treefile"))
  if (!file.exists(f)) { say("  %s: no tree at %s", st, f); next }
  tr <- read.tree(f)
  # snippy-core adds the PAO1 reference as a tip; it lies far outside every lineage and would
  # take the midpoint root with it, so it is removed before rooting
  tr <- drop.tip(tr, intersect(tr$tip.label, "Reference"))
  tr <- multi2di(midpoint_root(tr), random = FALSE)
  tr$edge.length[tr$edge.length <= 0] <- 1e-8      # ace needs positive branch lengths
  x <- setNames(as.integer(tr$tip.label %in% intI1), tr$tip.label)

  obs <- fitch(tr, x)
  set.seed(235)
  perm <- replicate(NPERM, fitch(tr, setNames(sample(x), names(x))))
  p_clust <- (sum(perm <= obs) + 1) / (NPERM + 1)

  er  <- ace(x, tr, type = "discrete", model = "ER")
  ard <- ace(x, tr, type = "discrete", model = "ARD")
  lrt <- 2 * (ard$loglik - er$loglik)
  p_lrt <- pchisq(lrt, df = 1, lower.tail = FALSE)
  best <- if (p_lrt < 0.05) ard else er
  model <- if (p_lrt < 0.05) "ARD" else "ER"

  # probability of carrying a class 1 integron at every node (tips are observed)
  pn <- c(x, setNames(best$lik.anc[, "1"], Ntip(tr) + seq_len(tr$Nnode)))
  par <- pn[tr$edge[, 1]]; chi <- pn[tr$edge[, 2]]
  gains  <- sum(par < 0.5 & chi >= 0.5)
  losses <- sum(par >= 0.5 & chi < 0.5)
  root_p <- best$lik.anc[1, "1"]

  rows[[st]] <- tibble(
    lineage = st, n_tips = Ntip(tr), n_intI1_tips = sum(x), pct_intI1 = round(100 * mean(x), 1),
    fitch_changes = obs, fitch_perm_median = median(perm), fitch_perm_min = min(perm),
    p_phylogenetic_clustering = signif(p_clust, 3),
    model = model, lrt_ard_vs_er = round(lrt, 2), p_lrt = signif(p_lrt, 3),
    root_prob_intI1 = round(root_p, 3), gains = gains, losses = losses,
    tips_per_gain = round(sum(x) / max(gains, 1), 1))
  node_rows[[st]] <- tibble(lineage = st, node = seq_along(pn), label = c(tr$tip.label, rep(NA, tr$Nnode)),
                            prob_intI1 = round(pn, 4))
  write.tree(tr, file.path(ROOT, "phylo", paste0(st, "_rooted.nwk")))
  # Newick does not preserve internal node numbering, so the tree and its node
  # probabilities are kept together for the figure
  saveRDS(list(tree = tr, prob_intI1 = pn),
          file.path(OUT, "data", paste0("integron_tree_", st, ".rds")))
  say("  %s: %d tips, %d IntI1 (%.0f%%); Fitch %d changes vs permutation median %d (min %d), p = %.3g; %s model; root P(IntI1) = %.2f; %d gains, %d losses",
      st, Ntip(tr), sum(x), 100 * mean(x), obs, median(perm), min(perm), p_clust, model,
      root_p, gains, losses)
}

write_csv(bind_rows(rows), file.path(OUT, "tables", "table33_integron_ancestral_states.csv"))
write_csv(bind_rows(node_rows), file.path(OUT, "data", "integron_tree_states.csv"))
writeLines(log_lines, LOG)
