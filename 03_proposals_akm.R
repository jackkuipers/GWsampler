# Expected proposals per draw of the rejection sampler of Wang and Carvalho (2010) with the proposal of
# Atay-Kayis and Massam (2005), with D as given or completed (Introduction and Section 5; benchmark
# details in the supplement).
#
# For p in {10, 20, 30, 40}, the ten posterior examples of simulate_examples.R (seed 42), as in
# Table 1. A proposal with penalty f is accepted with probability exp(-f/2), so the proposals per draw are estimated by the inverse of
# the mean of exp(-f/2) over 2 x 10^4 proposals, using the C routine of BDgraph that computes f for
# gnorm (log_exp_mc_real). Values far above 2 x 10^4 are therefore orders of magnitude only.
#
# Requires BDgraph (with log_exp_mc_real and gwish_sampler) and GWnorm >= 1.1.0 (for PD_complete).
# Output: proposals_akm.rds

suppressPackageStartupMessages({library(BDgraph); library(GWnorm); library(igraph, warn.conflicts = FALSE)})
source("simulate_examples.R")

# log10 of 1 / mean(exp(-f/2)) over iter proposals
log10_proposals <- function(A, b, D, iter = 2e4) {
  G <- A; G[lower.tri(G, diag = TRUE)] <- 0; p <- nrow(G)
  Ti <- BDgraph:::wishart_scale_factor(D, p); H <- sweep(Ti, 2L, diag(Ti), "/")
  r <- .C("log_exp_mc_real", as.integer(G), as.integer(rowSums(G)), as.double(b), as.double(H),
          as.integer(all(H[upper.tri(H)] == 0)), as.integer(iter), as.integer(p), f_T = double(iter),
          PACKAGE = "BDgraph")
  lw <- -r$f_T / 2; m <- max(lw)
  -(m + log(mean(exp(lw - m)))) / log(10)
}

out <- NULL
for (ex in posterior_examples(10*1:4, reps = 10, seed = 42)) {
  A <- ex$A; b <- ex$b; D <- ex$D
  Dc <- PD_complete(graph_from_adjacency_matrix(A, mode = "undirected"), D)
  set.seed(1000 * ex$p + ex$graph)
  out <- rbind(out, data.frame(p = ex$p, graph = ex$graph, log10_given = log10_proposals(A, b, D),
                               log10_completed = log10_proposals(A, b, Dc)))
}
print(out, digits = 3, row.names = FALSE)
med <- aggregate(cbind(log10_given, log10_completed) ~ p, out, stats::median)
med$completed <- signif(10^med$log10_completed, 2)
print(med, digits = 3, row.names = FALSE)
saveRDS(out, "proposals_akm.rds")
print(sessionInfo())
