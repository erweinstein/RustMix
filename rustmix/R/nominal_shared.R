# Nominal models with SuperMix's "Independent" covariance pattern (found Nov 30 by evaluating the
# likelihood at SuperMix's own estimates). SuperMix doesn't fit independent random effects per
# category: each random term has ONE effect per unit, theta ~ N(0, 1), shared by the categories,
# each scaled by its own coefficient (Hedeker's MIXNO formulation):
#   eta_ijc = x_ij' beta_c + sum_r z_ijr t_rc theta_jr        (and t3_rc theta3_kr at level 3)
# SuperMix prints t_rc^2 as the "variance" of term r in category c, with zero covariances, although
# the category effects are perfectly correlated (|correlation| 1). Its deviance is the
# non-adaptive Gauss-Hermite value with NQuadPTS points even when Method=ADAP, so that is what
# is computed here. On the NHIS model (three levels, 8 points) this gives SuperMix's 14733.40967.

.fit_nominal_shared <- function(spec, data, threads = 1L, trace = FALSE) {
  fam <- "nominal"; ds <- smx_design(spec, data); ch <- .channels(fam, ds, spec)
  three <- length(spec$level3id) > 0 && length(spec$l3random) > 0
  C1 <- ch$nch; nf <- ch$nf; n <- length(ch$y)
  ind2 <- identical(.or(spec$cov2pattype, "correlated"), "independent")
  ind3 <- three && identical(.or(spec$cov3pattype, "correlated"), "independent")
  if (three && ind2 != ind3) stop("a nominal model with the independent pattern at one level only isn't supported yet")
  Z2 <- ds$Z2; Z3 <- if (three) ds$Z3 else NULL; q2 <- ncol(Z2); q3 <- if (three) ncol(Z3) else 0L
  if (three) {
    key2 <- paste(ds$id3, ds$id2, sep = "\r"); run2 <- .runs(key2)
  } else run2 <- .runs(ds$id2)
  J <- max(run2); ptr <- c(0L, cumsum(tabulate(run2, J)))
  if (three) { id3u <- ds$id3[ptr[-1]]; run3 <- .runs(id3u); K <- max(run3); ptr3 <- c(0L, cumsum(tabulate(run3, K))) }
  w2 <- if (!is.null(ds$w2v)) { w <- ds$w2v[ptr[-1]]; w * J / sum(w) } else rep(1, J)
  w3 <- if (three) rep(1, K) else NULL
  o <- spec$options; conv <- as.numeric(.or(o$converge, 1e-4)); maxit <- as.integer(.or(o$maxiter, 100))
  nq <- as.integer(.or(o$nquadpts, 10)); g <- .gh(nq)
  # jv for scales t (q x C1 matrix): channel c of record i gets z_ir t_rc on effect r
  jvof <- function(Z, t) { q <- ncol(Z); a <- array(0, c(q, C1, n)); for (r in seq_len(q)) for (cc in seq_len(C1)) a[r, cc, ] <- Z[, r] * t[r, cc]; c(a) }
  np2 <- q2 * C1; np3 <- q3 * C1
  unpack <- function(u) list(b = u[seq_len(nf)], t2 = matrix(u[nf + seq_len(np2)], q2), t3 = if (three) matrix(u[nf + np2 + seq_len(np3)], q3) else NULL)
  eval1 <- function(u, need = 0L) {
    p <- unpack(u)
    if (!three) {
      r <- rs_glmm2(.fam_code(fam), .link_code(spec), 1, C1, nf, q2, ch$y, ds$nt, ch$kind, ds$w1, ch$c0, ch$jf, jvof(Z2, p$t2), as.integer(ptr), w2,
        c(p$b, .vech(diag(q2))), g$x, g$w, numeric(J * q2), rep(c(diag(q2)), J), as.integer(need), as.integer(threads))
    } else {
      r <- rs_glmm3(.fam_code(fam), .link_code(spec), 1, C1, nf, q2, q3, ch$y, ds$nt, ch$kind, ds$w1, ch$c0, ch$jf, jvof(Z2, p$t2), jvof(Z3, p$t3),
        as.integer(ptr), w2, as.integer(ptr3), w3, c(p$b, .vech(diag(q2)), .vech(diag(q3))), g$x, g$w,
        numeric(J * q2), rep(c(diag(q2)), J), numeric(K * q3), rep(c(diag(q3)), K), as.integer(need), as.integer(threads))
    }
    r
  }
  ntot <- nf + np2 + np3
  grad <- function(u) {   # analytic for the fixed part, central differences for the scales
    r <- eval1(u, 1L); gr <- numeric(ntot); gr[seq_len(nf)] <- r$grad[seq_len(nf)]
    for (k in nf + seq_len(np2 + np3)) { h <- 1e-5 * max(1, abs(u[k])); up <- u; um <- u; up[k] <- up[k] + h; um[k] <- um[k] - h
      gr[k] <- (eval1(up)$ll - eval1(um)$ll) / (2 * h) }
    gr
  }
  # starting values: the model without random effects, then scales of 0.5
  sp0 <- spec; sp0$level3id <- NULL; sp0$l3random <- NULL; sp0$l2random <- character()
  th0 <- .start_fixed(fam, ch, ds, spec)
  nr0 <- .newton(function(t, need) rs_glmm2(.fam_code(fam), .link_code(spec), 1, C1, nf, 0L, ch$y, ds$nt, ch$kind, ds$w1, ch$c0, ch$jf, numeric(0),
    as.integer(ptr), w2, t, g$x, g$w, numeric(0), numeric(0), as.integer(need), as.integer(threads)), th0, conv, maxit)
  u <- c(nr0$theta, rep(0.5, np2 + np3))
  opt <- stats::nlminb(u, function(u) -eval1(u)$ll, function(u) -grad(u), control = list(eval.max = 1000, iter.max = 500, rel.tol = 1e-12))
  u <- opt$par
  # SuperMix reports t > 0; the sign of each term's scales is arbitrary (flip a term's row if its first category's scale is negative)
  p <- unpack(u); for (r in seq_len(q2)) if (p$t2[r, 1] < 0) p$t2[r, ] <- -p$t2[r, ]; if (three) for (r in seq_len(q3)) if (p$t3[r, 1] < 0) p$t3[r, ] <- -p$t3[r, ]
  u <- c(p$b, c(p$t2), if (three) c(p$t3))
  H <- matrix(0, ntot, ntot)
  for (k in seq_len(ntot)) { h <- 1e-4 * max(1, abs(u[k])); up <- u; um <- u; up[k] <- up[k] + h; um[k] <- um[k] - h; H[, k] <- (grad(up) - grad(um)) / (2 * h) }
  H <- (H + t(H)) / 2; Vu <- .safe_inv(-H)
  # report t^2 (SuperMix's "variances") with delta-method SEs
  tv <- u[nf + seq_len(np2 + np3)]; D <- diag(c(rep(1, nf), 2 * tv), ntot)
  V <- D %*% Vu %*% D
  theta <- c(u[seq_len(nf)], tv^2)
  vn <- c(paste0(rep(colnames(Z2), C1), rep(seq_len(C1), each = q2), "/", rep(colnames(Z2), C1), rep(seq_len(C1), each = q2), if (three) " (2)" else ""),
          if (three) paste0(rep(colnames(Z3), C1), rep(seq_len(C1), each = q3), "/", rep(colnames(Z3), C1), rep(seq_len(C1), each = q3), " (3)"))
  r <- eval1(u, 0L)
  structure(list(spec = spec, family = fam, link = .link_code(spec), design = ds, channels = ch, theta = theta, vcov = V, se = sqrt(pmax(diag(V), 0)),
    ll = r$ll, nfree = ntot, iter = opt$iterations, fnames = ch$fnames, vnames = vn, nf = nf, J = J, K = if (three) K, nq = nq, method = "NADAP",
    scales = list(level2 = p$t2, level3 = p$t3), shared = TRUE, levels = if (three) 3L else 2L, quad = g), class = "smx_fit")
}
