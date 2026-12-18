# Posterior examples used throughout (Section 5 of the note).
#
# For each p, `reps` random connected prime graphs needing fill (Erdos-Renyi with edge probability
# 3 / (p - 1)), for each K0 ~ W_G(3, I), n = 2p observations X from N(0, K0^{-1}), b = 3 + n and
# D = I + X'X. The random number generator is seeded with seed + p for each p, so the examples for a
# given p do not depend on which other values of p are generated, and every script that calls
# posterior_examples() with the same seed works with the same graphs.
#
# Requires a version of BDgraph with rgwish(sampler = "exact").

random_prime <- function(p, deg = 3) {
  repeat {
    A <- matrix(0, p, p)
    A[upper.tri(A)] <- stats::runif(p * (p - 1) / 2) < deg / (p - 1)
    A <- A + t(A)
    s <- BDgraph::gwish_sampler(adj = A, ordering = "mcsm")
    if (s$n_atoms == 1L && s$n_fill[1L] > 0L) return(A)
  }
}

posterior_examples <- function(ps = c(10, 20, 30, 40), reps = 5, seed = 42) {
  out <- list()
  for (p in ps) {
    set.seed(seed + p)
    for (k in seq_len(reps)) {
      A <- random_prime(p)
      K0 <- BDgraph::rgwish(adj = A, b = 3, sampler = "exact")
      n <- 2 * p
      X <- matrix(stats::rnorm(n * p), n, p) %*% chol(solve(K0))
      out[[sprintf("p%d_g%d", p, k)]] <- list(p = p, graph = k, A = A, b = 3 + n,
                                              D = diag(p) + crossprod(X))
    }
  }
  out
}
