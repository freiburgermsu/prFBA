#!/usr/bin/env Rscript
# castor max-parsimony HSP exactly as PICRUSt2 2.6.3's castor_hsp.R (mp branch):
#   hsp_max_parsimony(transition_costs="proportional", edge_exponent=0.5,
#                     weight_by_scenarios=TRUE, check_input=FALSE); zero edges -> 1e-5;
#   trait values + 1 (states start at 1).
# Writes P(present) = likelihood of state 2 for every unknown tip and trait; the caller
# applies PICRUSt2's argmax (ties at exactly 0.5 broken by a seeded coin).
#
# Usage: Rscript hsp_wrap.R <manifest.tsv> <big_tree|NONE>
#   manifest columns (tab, header): id  tree  traits  out  keep
#     tree   : Newick path (ignored when big_tree is given)
#     traits : TSV, first column = tip label, other columns = 0/1 traits (known tips only)
#     out    : output TSV path (rows = unknown tips, columns = traits, values = P(present))
#     keep   : with big_tree, comma-separated tip labels to keep (known + unknown), or ALL to use
#              the whole tree unpruned; else "-"
suppressPackageStartupMessages(library(castor, quietly = TRUE))
args <- commandArgs(TRUE)
man <- read.delim(args[1], header = TRUE, stringsAsFactors = FALSE, colClasses = "character")
big <- NULL
if (args[2] != "NONE") big <- read_tree(file = args[2], check_label_uniqueness = TRUE)

for (i in seq_len(nrow(man))) {
  t0 <- proc.time()[["elapsed"]]
  tr <- read.delim(man$traits[i], check.names = FALSE, row.names = 1)
  if (is.null(big)) {
    tree <- read_tree(file = man$tree[i], check_label_uniqueness = TRUE)
  } else {
    if (man$keep[i] == "ALL") {
      tree <- big
    } else {
      keep <- strsplit(man$keep[i], ",", fixed = TRUE)[[1]]
      tree <- get_subtree_with_tips(big, only_tips = keep, collapse_monofurcations = TRUE)$subtree
    }
  }
  tree$edge.length[which(tree$edge.length == 0)] <- 0.00001
  unknown <- setdiff(tree$tip.label, rownames(tr))
  ui <- match(unknown, tree$tip.label)
  na_df <- as.data.frame(matrix(NA, nrow = length(unknown), ncol = ncol(tr)))
  rownames(na_df) <- unknown
  colnames(na_df) <- colnames(tr)
  vals <- rbind(tr, na_df)
  vals <- vals[tree$tip.label, , drop = FALSE] + 1
  P <- matrix(NA_real_, nrow = length(unknown), ncol = ncol(vals))
  nerr <- 0
  for (j in seq_len(ncol(vals))) {
    res <- tryCatch(hsp_max_parsimony(tree = tree, tip_states = vals[[j]], check_input = FALSE,
                                      transition_costs = "proportional", edge_exponent = 0.5,
                                      weight_by_scenarios = TRUE),
                    error = function(e) NULL)
    if (is.null(res) || is.null(res$likelihoods)) { nerr <- nerr + 1; next }
    L <- res$likelihoods[ui, , drop = FALSE]
    P[, j] <- if (ncol(L) >= 2) L[, 2] else 0
  }
  out <- data.frame(tip = unknown, P, check.names = FALSE)
  colnames(out) <- c("tip", colnames(vals))
  write.table(out, file = man$out[i], sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
  cat(sprintf("%s\t%d\t%d\t%d\t%d\t%.2f\n", man$id[i], length(tree$tip.label), length(unknown),
              ncol(vals), nerr, proc.time()[["elapsed"]] - t0))
}
