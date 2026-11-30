#' @export
print.smx_fit <- function(x, ...) {
  cat("rustmix fit:", x$family, " -2lnL =", format(-2 * x$ll, nsmall = 5), " iterations:", x$iter, "\n")
  est <- data.frame(Estimate = x$theta, SE = x$se)
  rownames(est) <- c(x$fnames, .vech_names(x$rnames))
  print(round(est, 4))
  invisible(x)
}
smx_fit_linear <- function(...) stop("continuous outcomes are not implemented yet")
