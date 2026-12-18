# gnorm() as in CRAN BDgraph 2.75: the Monte Carlo estimator of Atay-Kayis and Massam (2005) with D as
# given and the natural vertex order, calling the C routine log_exp_mc_real of the installed BDgraph.
# Returns log C_G(b, D).
gnorm_v275 <- function(adj, b, D, iter) {
  G <- unclass(adj); G[lower.tri(G, diag = TRUE)] <- 0; p <- nrow(G)
  Ti <- BDgraph:::wishart_scale_factor(D, p); nu <- rowSums(G); size_graph <- sum(nu); diag_Ti <- diag(Ti)
  log_prefactor <- size_graph / 2 * log(pi) + (p * (b / 2) + size_graph) * log(2) + sum(lgamma((b + nu) / 2)) +
    sum((b + nu + colSums(G)) * log(diag_Ti))
  H <- sweep(Ti, 2L, diag_Ti, "/"); check_H <- all(H[upper.tri(H)] == 0)
  r <- .C("log_exp_mc_real", as.integer(G), as.integer(nu), as.double(b), as.double(H), as.integer(check_H),
          as.integer(iter), as.integer(p), f_T = double(iter), PACKAGE = "BDgraph")
  lw <- -r$f_T / 2; m <- max(lw); log_prefactor + m + log(mean(exp(lw - m)))
}
