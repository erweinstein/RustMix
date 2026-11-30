# Continuous (normal) outcomes: SuperMix's continuous module. Two- and three-level linear mixed
# models with random effects at levels 1-3, fitted by maximum likelihood with Fisher scoring
# (Manual 10.1): the fixed effects by generalized least squares given the variance parameters,
# and the variance parameters (the non-duplicated elements of Phi(3), Phi(2) and Phi(1),
# row-wise) by scoring steps with the expected information, with step-halving.
#
# For a level-3 unit i (a level-2 unit in a two-level model),
#   V_i = Z3 Phi3 Z3' + blockdiag_j(Z2_ij Phi2 Z2_ij') + diag_k(z1_ijk' Phi1 z1_ijk).

.dvech <- function(q) {   # derivative matrices of a q x q symmetric matrix w.r.t. its vech elements
  out <- list(); for (r in seq_len(q)) for (s in seq_len(r)) { m <- matrix(0, q, q); m[r, s] <- m[s, r] <- 1; out[[length(out) + 1L]] <- m }; out }

smx_fit_linear <- function(spec, data, threads = 1L, trace = FALSE) {
  ds <- smx_design(spec, data)
  X0 <- ds$X; y <- ds$y; n <- length(y)
  # aliased fixed effects (a predictor that is a linear combination of earlier ones) are fixed at
  # 0, as SuperMix's stepwise (Jennrich-Sampson) inverse does
  qx <- qr(X0, tol = 1e-9); aliasedX <- if (qx$rank < ncol(X0)) sort(qx$pivot[(qx$rank + 1):ncol(X0)]) else integer()
  X <- X0[, setdiff(seq_len(ncol(X0)), aliasedX), drop = FALSE]; p <- ncol(X)
  Z1 <- if (length(spec$l1random)) { m <- do.call(cbind, lapply(spec$l1random, function(v) as.numeric(ds$data[[v]]))); colnames(m) <- spec$l1random; m } else matrix(1, n, 1, dimnames = list(NULL, "intercept"))
  Z2 <- ds$Z2; Z3 <- ds$Z3
  three <- !is.null(ds$id3) && ncol(Z3) > 0
  top <- if (three) .runs(ds$id3) else .runs(ds$id2)
  lev2 <- .runs(ds$id2)
  q1 <- ncol(Z1); q2 <- ncol(Z2); q3 <- if (three) ncol(Z3) else 0L
  np1 <- q1 * (q1 + 1) / 2; np2 <- q2 * (q2 + 1) / 2; np3 <- q3 * (q3 + 1) / 2
  w1 <- ds$w1
  units <- split(seq_len(n), top)
  D3 <- .dvech(q3); D2 <- .dvech(q2); D1 <- .dvech(q1)
  # derivative of V_i with respect to every variance parameter, per unit (fixed structure)
  dV <- lapply(units, function(ix) {
    ni <- length(ix); L <- list()
    for (m in D3) L[[length(L) + 1L]] <- Z3[ix, , drop = FALSE] %*% m %*% t(Z3[ix, , drop = FALSE])
    g2 <- lev2[ix]
    for (m in D2) { A <- matrix(0, ni, ni); for (g in unique(g2)) { k <- which(g2 == g); A[k, k] <- Z2[ix[k], , drop = FALSE] %*% m %*% t(Z2[ix[k], , drop = FALSE]) }; L[[length(L) + 1L]] <- A }
    for (m in D1) L[[length(L) + 1L]] <- diag(rowSums((Z1[ix, , drop = FALSE] %*% m) * Z1[ix, , drop = FALSE]) / w1[ix], ni)
    L
  })
  nv <- np3 + np2 + np1
  build <- function(tv, i) { V <- 0; for (k in seq_len(nv)) V <- V + tv[k] * dV[[i]][[k]]; V }
  gls <- function(tv) {
    A <- matrix(0, p, p); b <- numeric(p); ok <- TRUE; Vi <- vector("list", length(units)); ld <- numeric(length(units))
    for (i in seq_along(units)) {
      ix <- units[[i]]; V <- build(tv, i); ch <- tryCatch(chol(V), error = function(e) NULL)
      if (is.null(ch)) return(NULL)
      Vinv <- chol2inv(ch); Vi[[i]] <- Vinv; ld[i] <- 2 * sum(log(diag(ch)))
      Xi <- X[ix, , drop = FALSE]; A <- A + t(Xi) %*% Vinv %*% Xi; b <- b + t(Xi) %*% Vinv %*% y[ix]
    }
    beta <- drop(solve(A, b)); ll <- 0; sc <- numeric(nv); info <- matrix(0, nv, nv)
    for (i in seq_along(units)) {
      ix <- units[[i]]; r <- y[ix] - drop(X[ix, , drop = FALSE] %*% beta); Vinv <- Vi[[i]]; u <- drop(Vinv %*% r)
      ll <- ll - 0.5 * (length(ix) * log(2 * pi) + ld[i] + sum(r * u))
      VD <- lapply(dV[[i]], function(D) Vinv %*% D)
      for (a in seq_len(nv)) {
        sc[a] <- sc[a] - 0.5 * sum(diag(VD[[a]])) + 0.5 * drop(t(u) %*% dV[[i]][[a]] %*% u)
        for (b2 in seq_len(a)) { v <- 0.5 * sum(VD[[a]] * t(VD[[b2]])); info[a, b2] <- info[a, b2] + v; if (b2 != a) info[b2, a] <- info[b2, a] + v }
      }
    }
    list(beta = beta, ll = ll, score = sc, info = info, XVX = A)
  }
  # starting values: OLS for the fixed part; variances split from the OLS residual variance
  ols <- stats::lm.fit(X, y); s2 <- sum(ols$residuals^2) / (n - p)
  tv <- c(.vech(diag(s2 / 4, q3)), .vech(diag(if (three) s2 / 4 else s2 / 2, q2)), .vech(diag(s2 / 2, q1)))[seq_len(nv)]
  if (!is.null(spec$errstart)) tv[np3 + np2 + seq_along(spec$errstart)] <- spec$errstart
  if (!is.null(spec$cov2start)) tv[np3 + seq_along(spec$cov2start)] <- spec$cov2start
  if (!is.null(spec$cov3start)) tv[seq_along(spec$cov3start)] <- spec$cov3start
  # patterns on the variance parameters
  codes <- seq_len(nv)
  pat <- function(type, pv, off, q, np) {
    cc <- off + seq_len(np); if (!np) return(cc)
    rows <- unlist(lapply(seq_len(q), function(r) rep(r, r))); cols <- unlist(lapply(seq_len(q), seq_len))
    if (identical(type, "independent")) cc[rows != cols] <- 0
    if (identical(type, "user-defined") && length(pv)) cc <- ifelse(pv == 0, 0, off + pv)
    cc }
  codes[seq_len(np3)] <- pat(spec$cov3pattype, spec[["cov3pat"]], 0, q3, np3)
  codes[np3 + seq_len(np2)] <- pat(spec$cov2pattype, spec[["cov2pat"]], np3, q2, np2)
  codes[np3 + np2 + seq_len(np1)] <- pat(spec$cov1pattype, spec[["cov1pat"]], np3 + np2, q1, np1)
  fixedv <- codes == 0
  tv[fixedv & !(seq_len(nv) %in% c(if (!is.null(spec$cov2start)) np3 + seq_along(spec$cov2start), if (!is.null(spec$cov3start)) seq_along(spec$cov3start)))] <- 0
  free <- unique(codes[codes > 0]); A <- matrix(0, nv, length(free)); for (k in seq_along(free)) A[codes == free[k], k] <- 1
  b0 <- ifelse(fixedv, tv, 0); fv <- tv[match(free, codes)]
  conv <- as.numeric(.or(spec$options$converge, 1e-4)); maxit <- as.integer(.or(spec$options$maxiter, 100))
  cur <- gls(drop(A %*% fv + b0)); iter <- 0L
  # variance parameters that the data cannot separate (e.g. a random slope for a level-2
  # variable) are fixed at 0, as SuperMix's stepwise inverse leaves them
  I0 <- crossprod(A, cur$info %*% A); dI <- diag(I0); keepv <- rep(TRUE, ncol(A)); M <- I0
  for (k in seq_len(ncol(A))) {   # sweep in order; a pivot that has lost (almost) all its information is aliased
    if (M[k, k] <= 1e-8 * dI[k]) { keepv[k] <- FALSE; next }
    piv <- M[k, k]; rk <- M[k, ]; M <- M - outer(M[, k], rk) / piv; M[k, ] <- 0; M[, k] <- 0
  }
  aliasedV <- integer()
  if (!all(keepv)) {
    aliasedV <- which(rowSums(A[, !keepv, drop = FALSE]) > 0)
    b0[aliasedV] <- 0; A <- A[, keepv, drop = FALSE]; fv <- fv[keepv]; cur <- gls(drop(A %*% fv + b0))
  }
  repeat {
    iter <- iter + 1L
    g <- drop(crossprod(A, cur$score)); I <- crossprod(A, cur$info %*% A)
    step <- solve(I, g); t <- 1
    for (h in 0:30) { new <- gls(drop(A %*% (fv + t * step) + b0)); if (!is.null(new) && new$ll >= cur$ll - 1e-10) break; t <- t / 2 }
    if (is.null(new)) break
    d <- max(abs(t * step)); fv <- fv + t * step; cur <- new
    if (trace) cat(sprintf("%3d  -2lnL %.6f  max change %.6g\n", iter, -2 * cur$ll, d))
    if (d < conv || iter >= maxit) break
  }
  tv <- drop(A %*% fv + b0)
  Vb <- solve(cur$XVX); I <- crossprod(A, cur$info %*% A); Vv <- A %*% solve(I) %*% t(A)
  beta <- numeric(ncol(X0)); beta[setdiff(seq_len(ncol(X0)), aliasedX)] <- cur$beta
  seb <- numeric(ncol(X0)); seb[setdiff(seq_len(ncol(X0)), aliasedX)] <- sqrt(diag(Vb))
  vn <- c(if (q3) paste0(.vech_names(colnames(Z3)), " (3)"), if (q2) paste0(.vech_names(colnames(Z2)), " (2)"), paste0(.vech_names(colnames(Z1)), " (1)"))
  structure(list(spec = spec, family = "normal", design = ds, theta = c(beta, tv), se = c(seb, sqrt(pmax(diag(Vv), 0))), aliased = list(fixed = aliasedX, variance = aliasedV),
    vcov_fixed = Vb, vcov_var = Vv, ll = cur$ll, nfree = p + ncol(A), iter = iter, fnames = colnames(X0), vnames = vn,
    rnames = character(), nf = p, q = c(q1, q2, q3), J = length(unique(lev2)), K = if (three) length(units) else NA,
    n = n, levels = if (three) 3L else 2L), class = c("smx_fit_linear", "smx_fit"))
}
