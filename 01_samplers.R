# Table 1 and the paragraph "Speed and accuracy" of Section 5.
#
# For each p in {10, 20, 30, 40}, the ten posterior examples of simulate_examples.R (seed 42). For
# each graph, 10,000 draws from
#   exact     rgwish(sampler = "exact"): completion, ordering search, rejection on the fill rows
#   direct    rgwish(sampler = "projection"): the direct sampler of Lenkoski (2013), not exact
#   WC        the rejection sampler of Wang and Carvalho (2010) with D as given, one draw at a time
#             with 10^6 proposals per draw, until 10,000 draws or 60 seconds
# Accuracy: tr(KD) ~ chi^2 with p b + 2|E| degrees of freedom exactly.
#
# Requires a version of BDgraph with rgwish(sampler = "exact"). The WC sampler is called through the
# internal BDgraph:::call_akm_gwish, without the zeroing of D at missing edges that
# rgwish(sampler = "AKM") may apply; adapt this call if the internal changes.
#
# Output: table1_results.rds (per graph and sampler), table1.tex (Table 1 for the note).

suppressMessages(library(BDgraph))
source("simulate_examples.R")
stopifnot("exact" %in% eval(formals(BDgraph::rgwish)$sampler))
quick <- FALSE #TRUE #nzchar(Sys.getenv("QUICK"))

trace_stats <- function(K, D, df) {
  tr <- apply(K, 3L, function(k) sum(k * D))
  n <- length(tr)
  c(n = n, rel_err = mean(tr) / df - 1, z = (mean(tr) - df) / sqrt(2 * df / n),
    var_ratio = stats::var(tr) / (2 * df),
    ks_p = suppressWarnings(stats::ks.test(tr, "pchisq", df = df)$p.value))
}

run <- function(ps, reps, ndraw, wc_budget = 60, wc_attempts = 1e6, seed = 42) {
  examples <- posterior_examples(ps, reps, seed)
  set.seed(seed)
  out <- NULL
  for (ex in examples) {
    p <- ex$p; k <- ex$graph; A <- ex$A; b <- ex$b; D <- ex$D
    df <- p * b + sum(A)

    prep <- system.time(s <- gwish_sampler(adj = A, b = b, D = D))[3]
    fill_mcs <- gwish_sampler(adj = A, ordering = "mcsm")$n_fill
    t_ex <- system.time(K <- rgwish(n = ndraw, adj = s, max_attempts = 1e7))[3]
    # gain of Algorithm 1 over the maximum cardinality search ordering, both on the completed D
    gain <- sum(s$start_log_Z - s$log_Z) / log(10)
    row <- data.frame(p = p, graph = k, fill_mcs = fill_mcs, fill_search = sum(s$n_fill),
                      log10_search_gain = gain, sampler = "exact", prep_ms = 1000 * prep, ms_per_draw = 1000 * t_ex / ndraw,
                      t(trace_stats(K, D, df)))

    t_le <- system.time(K <- rgwish(n = ndraw, adj = A, b = b, D = D, sampler = "projection"))[3]
    row <- rbind(row, data.frame(p = p, graph = k, fill_mcs = fill_mcs, fill_search = sum(s$n_fill),
                                 log10_search_gain = gain, sampler = "direct", prep_ms = 0, ms_per_draw = 1000 * t_le / ndraw,
                                 t(trace_stats(K, D, df))))

    Ti <- BDgraph:::wishart_scale_factor(D, p)
    draws <- list(); used <- 0
    while (sum(vapply(draws, function(x) dim(x)[3], 0)) < ndraw && used < wc_budget) {
      tt <- system.time(chunk <- tryCatch(BDgraph:::call_akm_gwish(A, Ti, b, 1L, wc_attempts),
                                          error = function(e) NULL))[3]
      used <- used + tt
      if (is.null(chunk)) break
      draws[[length(draws) + 1L]] <- chunk
    }
    nwc <- sum(vapply(draws, function(x) dim(x)[3], 0))
    st <- if (nwc > 1) trace_stats(array(unlist(draws), c(p, p, nwc)), D, df) else
      c(n = nwc, rel_err = NA, z = NA, var_ratio = NA, ks_p = NA)
    row <- rbind(row, data.frame(p = p, graph = k, fill_mcs = fill_mcs, fill_search = sum(s$n_fill),
                                 log10_search_gain = gain, sampler = "WC", prep_ms = 0,
                                 ms_per_draw = if (nwc > 0) 1000 * used / nwc else NA, t(st)))
    out <- rbind(out, row)
    cat(sprintf("p = %d, graph %d done\n", p, k)); flush.console()
  }
  out
}

# Table 1, one row per p
table1 <- function(res) {
  do.call(rbind, lapply(split(res, res$p), function(x) {
    ex <- x[x$sampler == "exact", ]; di <- x[x$sampler == "direct", ]; wc <- x[x$sampler == "WC", ]
    data.frame(p = x$p[1], fill = stats::median(ex$fill_mcs), prep_ms = stats::median(ex$prep_ms),
               ms_exact = stats::median(ex$ms_per_draw), ms_direct = stats::median(di$ms_per_draw),
               z_mean_exact = mean(ex$z), z_sd_exact = stats::sd(ex$z),
               z_mean_direct = mean(di$z), z_sd_direct = stats::sd(di$z),
               var_exact = paste(sprintf("%.2f", range(ex$var_ratio)), collapse = "-"),
               var_direct = paste(sprintf("%.2f", range(di$var_ratio)), collapse = "-"),
               ks_mean_exact = mean(ex$ks_p),
               ks_exact = paste(sprintf("%.2f", range(ex$ks_p)), collapse = "-"),
               ks_max_direct = max(di$ks_p),
               wc_graphs = sprintf("%d/%d", sum(wc$n > 0), nrow(wc)))
  }))
}

# Table 1 as LaTeX for the note (booktabs); written to `file` if given, and returned invisibly
table1_latex <- function(res, file = NULL) {
  num <- function(x, d = 2) trimws(sub("\\.$", "", formatC(signif(x, d), format = "fg", digits = d, flag = "#")))
  plain <- function(x, d = 2) format(signif(x, d), trim = TRUE)   # no trailing zeros: 9, 38.5, 0.5
  rng <- function(x) paste(sprintf("%.2f", range(x)), collapse = "--")
  sgn <- function(x) sub("^-", "$-$", sprintf("%.2f", x))
  zcol <- function(z) sprintf("%s (%.2f)", sgn(mean(z)), stats::sd(z))
  sci <- function(x) {
    if (x >= 0.01) return(sprintf("%.2f", x))
    if (x < 1e-15) return("$<10^{-15}$")
    e <- floor(log10(x)); m <- round(x / 10^e)
    if (m == 10) { m <- 1; e <- e + 1 }
    if (m == 1) sprintf("$10^{%d}$", e) else sprintf("$%d\\times10^{%d}$", m, e)
  }
  rows <- vapply(split(res, res$p), function(x) {
    ex <- x[x$sampler == "exact", ]; di <- x[x$sampler == "direct", ]; wc <- x[x$sampler == "WC", ]
    paste(x$p[1], plain(stats::median(ex$fill_mcs), 3), plain(stats::median(ex$prep_ms)),
          num(stats::median(ex$ms_per_draw)), num(stats::median(di$ms_per_draw)),
          zcol(ex$z), zcol(di$z),
          rng(ex$var_ratio), rng(di$var_ratio),
          sprintf("%.2f (%s)", mean(ex$ks_p), rng(ex$ks_p)), sci(max(di$ks_p)),
          sprintf("%d/%d", sum(wc$n > 0), nrow(wc)), sep = " & ")
  }, "")
  ex <- res[res$sampler == "exact", ]
  reps <- nrow(ex) / length(unique(ex$p)); ndraw <- max(ex$n)
  words <- c("one", "two", "three", "four", "five", "six", "seven", "eight", "nine", "ten")
  reps_txt <- if (reps <= 10) words[reps] else as.character(reps)
  out <- c(
    "\\begin{table}[t]",
    "\\centering\\small",
    sprintf(paste0("\\caption{We sample %s draws per graph and sampler for %s graphs per $p$ with posterior scale matrices. ",
                   "Median fill and preprocessing time for the exact sampler, and the median time per draw for both. ",
                   "For the accuracy of $\\tr(KD)\\sim\\chi^2_{k}$, $k=pb+2|E|$, we show the $z$-standardised error of its mean over the $n$ draws, ",
                   "$z=(\\overline{\\tr(KD)}-k)/\\sqrt{2k/n}$, with its mean and standard deviation (SD) over the graphs, ",
                   "along with the range of the ratio of its variance to $2k$. For the Kolmogorov--Smirnov (KS) test against the $\\chi^2$ distribution, ",
                   "we show the mean and range of the $p$-values (exact) or the largest $p$-value (direct). ",
                   "The WC column shows the fraction of graphs on which the sampler of \\citet{wang2010} produced a draw within $10^6$ proposals.}",
                   "\\label{tab:speed}"),
            formatC(ndraw, format = "d", big.mark = ","), reps_txt),
    "\\setlength{\\tabcolsep}{3.5pt}",
    "\\begin{tabular}{rrrrrccccccr}",
    "\\toprule",
    paste0(" & & Prep. & \\multicolumn{2}{c}{ms per draw} & \\multicolumn{2}{c}{Mean, $z$ (SD)} & ",
           "\\multicolumn{2}{c}{Variance ratio} & \\multicolumn{2}{c}{KS $p$-value} & WC\\\\"),
    "\\cmidrule(lr){4-5}\\cmidrule(lr){6-7}\\cmidrule(lr){8-9}\\cmidrule(lr){10-11}",
    "$p$ & Fill & (ms) & exact & direct & exact & direct & exact & direct & exact & direct & graphs\\\\",
    "\\midrule",
    paste0(rows, "\\\\"),
    "\\bottomrule",
    "\\end{tabular}",
    "\\end{table}")
  if (!is.null(file)) writeLines(out, file)
  invisible(out)
}

# Numbers quoted in the text of Section 5
text_numbers <- function(res) {
  ex <- res[res$sampler == "exact", ]; di <- res[res$sampler == "direct", ]; wc <- res[res$sampler == "WC", ]
  cat(sprintf("exact: z of the mean: mean %.2f, SD %.2f, range %.2f to %.2f over %d graphs; largest |error of mean| %.3f%%; variance ratio %.3f to %.3f\n",
              mean(ex$z), stats::sd(ex$z), min(ex$z), max(ex$z), nrow(ex), 100 * max(abs(ex$rel_err)),
              min(ex$var_ratio), max(ex$var_ratio)))
  cat(sprintf("exact: KS test of the %d p-values against uniformity: p = %.2f\n", nrow(ex),
              stats::ks.test(ex$ks_p, "punif")$p.value))
  cat(sprintf("direct: z of the mean: mean %.2f, SD %.2f; variance %.0f-%.0f%% too large; largest KS p-value %.1e\n",
              mean(di$z), stats::sd(di$z), 100 * (min(di$var_ratio) - 1), 100 * (max(di$var_ratio) - 1), max(di$ks_p)))
  cat(sprintf("WC: a draw on %d of %d graphs (p = %s), %d draws in total\n", sum(wc$n > 0), nrow(wc),
              paste(unique(wc$p[wc$n > 0]), collapse = ", "), sum(wc$n)))
  ratio <- di$ms_per_draw / ex$ms_per_draw
  cat(sprintf("exact faster per draw on %d of %d graphs; speed-up per draw: median %.1f, range %.1f to %.1f\n",
              sum(ratio > 1), length(ratio), stats::median(ratio), min(ratio), max(ratio)))
  for (q in sort(unique(ex$p))) {
    e <- ex[ex$p == q, ]; d <- di[di$p == q, ]
    cat(sprintf("p = %d: Algorithm 1 reduced Z relative to maximum cardinality search by 10^%.1f to 10^%.1f; preprocessing = median %.0f exact or %.1f direct draws\n",
                q, min(e$log10_search_gain), max(e$log10_search_gain),
                stats::median(e$prep_ms / e$ms_per_draw), stats::median(e$prep_ms / d$ms_per_draw)))
  }
}

if (sys.nframe() == 0) {
  res <- if (quick) run(ps = c(10, 20), reps = 2, ndraw = 500, wc_budget = 2) else
    run(ps = c(10, 20, 30, 40), reps = 10, ndraw = 10000)
  saveRDS(res, "table1_results.rds")
  print(table1(res), digits = 3, row.names = FALSE)
  table1_latex(res, "table1.tex")
  text_numbers(res)
  print(sessionInfo())
}
