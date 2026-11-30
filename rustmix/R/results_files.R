# SuperMix's results files for two-level categorical models (Manual 3.5; formats read from the
# files mixrega.exe writes): name.est (estimates), name.ba2 (empirical Bayes means and posterior
# variances), name_res2.bay2 (EB means and posterior covariances, one row per unit) and
# name_params.acm (the covariance matrix of the estimates, then their standard errors). Lines end
# in CR-LF, as the engine writes them.

# Fortran's G15.6 edit descriptor, as SuperMix uses for the .acm file
.fortran_g <- function(x, w = 15L, d = 6L) {
  vapply(x, function(v) {
    a <- abs(v)
    if (v != 0 && (a < 0.1 || a >= 10^d)) {
      e <- floor(log10(a)) + 1; m <- a / 10^e
      if (round(m, d) >= 1) { m <- m / 10; e <- e + 1 }
      s <- sprintf("%s0.%0*.0fE%s%02d", if (v < 0) "-" else "", d, round(m * 10^d), if (e < 0) "-" else "+", abs(e))
      formatC(s, width = w)
    } else {
      k <- if (v == 0) 0 else floor(log10(a)) + 1   # 10^(k-1) <= |x| < 10^k: d - k decimals
      paste0(formatC(sprintf("%.*f", max(d - k, 0), v), width = w - 4), "    ")
    }
  }, "")
}

.crlf <- function(lines, path) { con <- file(path, "wb"); on.exit(close(con)); writeBin(charToRaw(paste0(paste0(lines, "\r\n"), collapse = "")), con) }

# the order SuperMix lists the parameters in the .est file: regression coefficients, ScalFac,
# the level-2 (co)variances, then the thresholds
.est_rows <- function(fit) {
  nf <- fit$nf; th <- grepl("^Threshold", fit$fnames[seq_len(nf)])
  nm <- sub("_[0-9]+$", "", fit$fnames[seq_len(nf)])
  Q <- fit$Q; vi <- nf + seq_len(Q * (Q + 1) / 2)
  rs <- unlist(lapply(seq_len(Q), function(r) rep(r, r))); cs <- unlist(lapply(seq_len(Q), seq_len))
  list(names = c(nm[!th], "ScalFac", sprintf("VarCov(%2d,%2d) Level-2", rs, cs), nm[th]),
       values = c(fit$theta[seq_len(nf)][!th], 1, fit$theta[vi], fit$theta[seq_len(nf)][th]))
}

#' Write SuperMix's results files for a fit
#'
#' Writes `stem.est`, `stem.ba2`, `stem_res2.bay2` and `stem_params.acm` in the layouts SuperMix's
#' categorical engine uses, for two-level models.
#' @param fit a fit from [smx_fit()] (categorical outcome, two levels).
#' @param stem path and file name without extension.
#' @return the paths written, invisibly.
#' @export
smx_write_results <- function(fit, stem) {
  if (inherits(fit, "smx_fit_linear")) stop("results files are written for categorical models so far")
  e <- .est_rows(fit)
  p_est <- paste0(stem, ".est"); .crlf(sprintf(" %-24s%19.6f", e$names, e$values), p_est)
  Q <- fit$Q; J <- ncol(fit$eb_mean); ids <- as.numeric(fit$unit_ids)
  rn <- sub("_[0-9]+$", "", fit$rnames)
  pv <- fit$eb_cov[cbind(rep((seq_len(Q) - 1) * Q + seq_len(Q), J), rep(seq_len(J), each = Q))]
  p_ba2 <- paste0(stem, ".ba2")
  .crlf(sprintf("%15.2f%8d%13.7f%13.7f  %-16s", rep(ids, each = Q), rep(seq_len(Q), J), c(fit$eb_mean), pv, rep(rn, J)), p_ba2)
  lt <- unlist(lapply(seq_len(Q), function(r) (seq_len(r) - 1) * Q + r))   # (r, s), s <= r, column-major index
  hdr <- paste0("     Level-3 ID     Level-2 ID", paste0(sprintf("       Uij%02d   ", seq_len(Q)), collapse = ""),
                paste0(unlist(lapply(seq_len(Q), function(r) sprintf("     Cov(%02d,%02d)", r, seq_len(r)))), collapse = ""))
  rows <- vapply(seq_len(J), function(j) paste0(sprintf("%15.2f%15.2f", 1, ids[j]), paste0(sprintf("%15.6f", c(fit$eb_mean[, j], fit$eb_cov[lt, j])), collapse = "")), "")
  p_bay <- paste0(stem, "_res2.bay2"); .crlf(c(hdr, rows), p_bay)
  # the free parameters (equality constraints and fixed values taken out), as SuperMix lists them
  V <- if (!is.null(fit$vcov_free)) as.matrix(fit$vcov_free) else fit$vcov; k <- nrow(V)
  acm <- unlist(lapply(seq_len(k), function(i) { g <- .fortran_g(V[i, seq_len(i)]); vapply(split(g, ceiling(seq_along(g) / 10)), paste0, "", collapse = "") }))
  p_acm <- paste0(stem, "_params.acm")
  .crlf(c(acm, "", "    Parameter Number    Standard Deviation", "    ----------------    ------------------",
          sprintf("%14d%25.5f", seq_len(k), sqrt(pmax(diag(V), 0)))), p_acm)
  invisible(c(p_est, p_ba2, p_bay, p_acm))
}
