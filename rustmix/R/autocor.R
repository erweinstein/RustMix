# Autocorrelated level-1 errors in two-level models for continuous outcomes (SuperMix's AutoCor=,
# ErrorForm= and TimeVar=; Manual 3.2.6 and 10.6). For level-2 unit i,
#   V_i = Z_i Phi(2) Z_i' + sigma^2 Omega_i(alpha),
# where Omega_i is built from the time points t_ij of the TimeVar variable (integers; lags are
# time differences, so missing occasions are allowed):
#   AR1     Omega_jk = rho^|t_j - t_k| / (1 - rho^2)
#   MA1     Omega_jj = 1 + theta^2, Omega_jk = -theta at lag 1, 0 beyond
#   ARMA11  Omega_jj = g0, Omega_jk = g1 rho^(lag - 1), divided by 1 - rho^2, with
#           g0 = 1 + theta^2 - 2 rho theta and g1 = (1 - rho theta)(rho - theta)
#   NSAR1   over each unit's own occasions in time order: v_1 = 1 at its first occasion,
#           v_j = 1 + rho^(2 (t_j - t_(j-1))) v_(j-1), and Omega_jk = rho^|t_j - t_k| v_min(j,k)
#           (an AR(1) process started at the unit's first occasion, with one disturbance per
#           observed occasion; SuperMix's form, which reproduces its -2lnL and estimates)
#   GENERAL Toeplitz: Omega_jk = rho_lag (rho_0 = 1), as many lags as starting values
# sigma^2 is the variance of the disturbances (SuperMix's "Residual variance"). Estimation is by
# maximum likelihood with Fisher scoring on (Phi(2), sigma^2, alpha); AutoCor=Fixed holds alpha at
# its starting values.

.omega <- function(form, a, t, tmin) {
  n <- length(t); lag <- abs(outer(t, t, "-"))
  switch(form,
    ar1 = a[1]^lag / (1 - a[1]^2),
    ma1 = { O <- matrix(0, n, n); O[lag == 0] <- 1 + a[1]^2; O[lag == 1] <- -a[1]; O },
    arma11 = { r <- a[1]; th <- a[2]; g0 <- 1 + th^2 - 2 * r * th; g1 <- (1 - r * th) * (r - th)
               O <- ifelse(lag == 0, g0, g1 * r^pmax(lag - 1, 0)); O / (1 - r^2) },
    nsar1 = { o <- order(t); ts <- t[o]; v <- numeric(n); v[1] <- 1
              if (n > 1) for (j in 2:n) v[j] <- 1 + a[1]^(2 * (ts[j] - ts[j - 1])) * v[j - 1]
              vt <- numeric(n); vt[o] <- v
              lo <- outer(seq_len(n), seq_len(n), function(i, j) ifelse(t[i] <= t[j], i, j))
              matrix(vt[lo], n, n) * a[1]^lag },
    general = { r <- c(1, a); O <- matrix(0, n, n); ok <- lag < length(r); O[ok] <- r[lag[ok] + 1]; O },
    stop("unknown error form: ", form))
}

.ac_count <- function(form, start) switch(form, arma11 = 2L, general = max(1L, length(start)), 1L)

smx_fit_linear_ar <- function(spec, data, trace = FALSE) {
  ds <- smx_design(spec, data)
  if (!is.null(ds$id3) && ncol(ds$Z3) > 0) stop("autocorrelated errors are for two-level models (as in SuperMix)")
  if (length(spec$l1random) > 1 || (length(spec$l1random) == 1 && spec$l1random != "intercept"))
    stop("autocorrelated errors need a level-1 random intercept only")
  form <- gsub("_", "", tolower(.or(spec$errorform, "ar1")))
  tv <- spec$timevar; if (!length(tv)) stop("TimeVar= is needed for autocorrelated errors")
  tt <- as.numeric(ds$data[[tv]]); tmin <- min(tt)
  # aliased fixed effects (a predictor that is a linear combination of earlier ones) are fixed at 0,
  # as in the model without autocorrelation (linear.R)
  X0 <- ds$X; qx <- qr(X0, tol = 1e-9); aliasedX <- if (qx$rank < ncol(X0)) sort(qx$pivot[(qx$rank + 1):ncol(X0)]) else integer()
  keepX <- setdiff(seq_len(ncol(X0)), aliasedX)
  X <- X0[, keepX, drop = FALSE]; y <- ds$y; n <- length(y); p <- ncol(X); Z2 <- ds$Z2; q2 <- ncol(Z2); np2 <- q2 * (q2 + 1) / 2
  units <- split(seq_len(n), .runs(ds$id2))
  na <- .ac_count(form, spec$autostart)
  a <- if (length(spec$autostart)) rep_len(spec$autostart, na) else rep(0.1, na)
  estimate_ac <- !identical(tolower(.or(spec$autocor, "all")), "fixed")
  D2 <- .dvech(q2); w1 <- ds$w1
  # starting values: OLS fixed effects; Phi(2) and sigma^2 split from the residual variance
  ols <- stats::lm.fit(X, y); s2 <- sum(ols$residuals^2) / (n - p)
  ph <- .vech(diag(s2 / 2, q2)); sg <- s2 / 2
  if (!is.null(spec$cov2start)) ph[seq_along(spec$cov2start)] <- spec$cov2start
  if (!is.null(spec$errstart)) sg <- spec$errstart[1]
  par <- c(ph, sg, a); nv <- length(par); iac <- np2 + 1 + seq_len(na)
  Vparts <- function(par, i) {
    ix <- units[[i]]; Zi <- Z2[ix, , drop = FALSE]; ph <- par[seq_len(np2)]; sg <- par[np2 + 1]; a <- par[iac]
    O <- .omega(form, a, tt[ix], tmin) / sqrt(outer(w1[ix], w1[ix]))
    dl <- c(lapply(D2, function(m) Zi %*% m %*% t(Zi)), list(O))
    V <- Reduce(`+`, Map(`*`, dl, c(ph, 1)), 0) + 0; V <- V - O + sg * O
    # derivatives for the autocorrelation parameters, numerically (central differences)
    for (k in seq_len(na)) { h <- 1e-6; ap <- a; am <- a; ap[k] <- ap[k] + h; am[k] <- am[k] - h
      dl[[length(dl) + 1L]] <- sg * (.omega(form, ap, tt[ix], tmin) - .omega(form, am, tt[ix], tmin)) / (2 * h) / sqrt(outer(w1[ix], w1[ix])) }
    list(V = V, dV = dl)
  }
  gls <- function(par) {
    A <- matrix(0, p, p); b <- numeric(p); Vi <- vector("list", length(units)); ld <- numeric(length(units)); dVs <- Vi
    for (i in seq_along(units)) {
      ix <- units[[i]]; vp <- Vparts(par, i); ch <- tryCatch(chol(vp$V), error = function(e) NULL)
      if (is.null(ch)) return(NULL)
      Vinv <- chol2inv(ch); Vi[[i]] <- Vinv; dVs[[i]] <- vp$dV; ld[i] <- 2 * sum(log(diag(ch)))
      Xi <- X[ix, , drop = FALSE]; A <- A + t(Xi) %*% Vinv %*% Xi; b <- b + t(Xi) %*% Vinv %*% y[ix]
    }
    beta <- drop(solve(A, b)); ll <- 0; sc <- numeric(nv); info <- matrix(0, nv, nv)
    for (i in seq_along(units)) {
      ix <- units[[i]]; r <- y[ix] - drop(X[ix, , drop = FALSE] %*% beta); Vinv <- Vi[[i]]; u <- drop(Vinv %*% r)
      ll <- ll - 0.5 * (length(ix) * log(2 * pi) + ld[i] + sum(r * u))
      VD <- lapply(dVs[[i]], function(D) Vinv %*% D)
      for (k in seq_len(nv)) {
        sc[k] <- sc[k] - 0.5 * sum(diag(VD[[k]])) + 0.5 * drop(t(u) %*% dVs[[i]][[k]] %*% u)
        for (l in seq_len(k)) { v <- 0.5 * sum(VD[[k]] * t(VD[[l]])); info[k, l] <- info[k, l] + v; if (l != k) info[l, k] <- info[l, k] + v }
      }
    }
    list(beta = beta, ll = ll, score = sc, info = info, XVX = A)
  }
  free <- if (estimate_ac) seq_len(nv) else seq_len(np2 + 1)
  ok_ac <- function(a) switch(form, ar1 = , nsar1 = abs(a[1]) < 0.999, ma1 = abs(a[1]) < 0.999, arma11 = all(abs(a) < 0.999), general = all(abs(a) < 0.999))
  conv <- as.numeric(.or(spec$options$converge, 1e-4)); maxit <- as.integer(.or(spec$options$maxiter, 100))
  # SuperMix's Maxiter counts the engine's EM iterations, which come before Fisher scoring; with 0 EM
  # iterations it still scores to convergence (the Manual's REISBY_AR2 setup has Maxiter=0)
  if (maxit == 0L) maxit <- 100L
  cur <- gls(par); if (is.null(cur)) stop("the starting values give a covariance matrix that isn't positive definite")
  iter <- 0L
  repeat {
    iter <- iter + 1L
    g <- cur$score[free]; I <- cur$info[free, free, drop = FALSE]
    step <- solve(I, g); t <- 1; new <- NULL
    for (h in 0:30) {
      pn <- par; pn[free] <- par[free] + t * step
      if (ok_ac(pn[iac])) { new <- gls(pn); if (!is.null(new) && new$ll >= cur$ll - 1e-10) break }
      new <- NULL; t <- t / 2
    }
    if (is.null(new)) break
    d <- max(abs(t * step)); par <- pn; cur <- new
    if (trace) cat(sprintf("%3d  -2lnL %.6f  max change %.6g\n", iter, -2 * cur$ll, d))
    if (d < conv * 1e-2 || iter >= maxit) break
  }
  Vb <- matrix(0, ncol(X0), ncol(X0), dimnames = list(colnames(X0), colnames(X0))); Vb[keepX, keepX] <- solve(cur$XVX)
  beta <- stats::setNames(numeric(ncol(X0)), colnames(X0)); beta[keepX] <- cur$beta
  Vv <- matrix(0, nv, nv); Vv[free, free] <- solve(cur$info[free, free, drop = FALSE])
  vn <- c(paste0(.vech_names(colnames(Z2)), " (2)"), "Residual", paste0("AutoCor", seq_len(na)))
  structure(list(spec = spec, family = "normal", design = ds, theta = c(beta, par), se = c(sqrt(diag(Vb)), sqrt(pmax(diag(Vv), 0))),
    aliased = list(fixed = aliasedX, variance = integer()), vcov_fixed = Vb, vcov_var = Vv, ll = cur$ll,
    nfree = p + length(free), iter = iter, fnames = colnames(X0), vnames = vn, rnames = character(), nf = ncol(X0),
    q = c(1L, q2, 0L), J = length(units), K = NA, n = n, levels = 2L, errorform = form, autocor = par[iac]),
    class = c("smx_fit_linear", "smx_fit"))
}
