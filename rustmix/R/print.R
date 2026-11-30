#' @export
print.smx_fit <- function(x, ...) {
  cat("rustmix fit:", x$family, " -2lnL =", format(-2 * x$ll, nsmall = 5), " iterations:", x$iter, "\n")
  est <- data.frame(Estimate = x$theta, SE = x$se)
  rownames(est) <- c(x$fnames, if (!is.null(x$vnames)) x$vnames else .vech_names(x$rnames))
  print(round(est, 4))
  invisible(x)
}
