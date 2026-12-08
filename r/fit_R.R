# R side of the MATLAB pipeline: S (Rocke) and MM scatter (rrcov), projection-pursuit CCA (ccaPP).
# Usage: Rscript fit_R.R in.bin n d p K methods out.bin
#   in.bin : n x d matrix Z = [X Y], float64, row-major
#   methods: comma list of S, MM, ccaS (ccaGrid, Spearman), ccaM (ccaGrid, M-association)
#   out.bin: for each method in order: elapsed seconds, then
#            S/MM : location (d), scatter (d*d, column-major)
#            ccaS/ccaM: A (p*K), B (q*K), rho (K)      -- NaN on failure
# The random number generator is reset before each fit, to the seed in the environment variable RCCA_R_SEED
# (default 20261203), so that the subsampling of CovSest and CovMMest is reproducible. See README.md for the
# results that were computed before this seed was added.
suppressMessages({library(rrcov)})
a <- commandArgs(TRUE); n <- as.integer(a[2]); d <- as.integer(a[3]); p <- as.integer(a[4])
K <- as.integer(a[5]); meth <- strsplit(a[6], ",")[[1]]; q <- d - p
con <- file(a[1], "rb"); Z <- matrix(readBin(con, "double", n * d), n, d, byrow = TRUE); close(con)
seed <- as.integer(Sys.getenv("RCCA_R_SEED", "20261203"))
res <- c()
for (m in meth) {
  set.seed(seed)
  t0 <- proc.time()[["elapsed"]]
  if (m %in% c("S", "MM")) {
    v <- tryCatch({
      o <- if (m == "S") CovSest(Z, method = "rocke") else CovMMest(Z)
      c(getCenter(o), as.vector(getCov(o)))
    }, error = function(e) rep(NaN, d + d * d))
  } else {
    suppressMessages(library(ccaPP))
    v <- tryCatch({
      fit <- ccaGrid(Z[, 1:p, drop = FALSE], Z[, (p + 1):d, drop = FALSE], k = K,
                     method = if (m == "ccaS") "spearman" else "M")
      c(as.vector(fit$A), as.vector(fit$B), fit$cor)
    }, error = function(e) rep(NaN, p * K + q * K + K))
  }
  res <- c(res, proc.time()[["elapsed"]] - t0, v)
}
con <- file(a[7], "wb"); writeBin(as.double(res), con); close(con)
