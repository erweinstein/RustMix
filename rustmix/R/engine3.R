# Three-level models for categorical outcomes: marginal ML by nested adaptive Gauss-Hermite
# quadrature (src/rust/src/glmm3.rs), Newton-Raphson with the exact Hessian and step-halving.
# Starting values come from the two-level model without the level-3 random effects.

# codes for the (co)variance elements of one level, given its pattern type
.cov_codes <- function(q, type, user, offset) {
  rows <- unlist(lapply(seq_len(q), function(r) rep(r, r))); cols <- unlist(lapply(seq_len(q), seq_len))
  pc <- offset + seq_along(rows)
  if (identical(type, "independent")) pc[rows != cols] <- 0
  if (identical(type, "user-defined") && length(user)) pc <- ifelse(user == 0, 0, offset + user)
  pc
}

.fit3 <- function(spec, data, threads = 1L, trace = FALSE) {
  fam <- .family_of(spec); ds <- smx_design(spec, data)
  alpha <- .or(spec$dispersion, 1); if (fam == "nbin" && alpha <= 0) fam <- "poisson"
  ch2 <- .channels(fam, ds, spec)
  ds3 <- ds; ds3$Z2 <- ds$Z3; ch3 <- .channels(fam, ds3, spec)
  # level-2 units: runs of (level-3 id, level-2 id); level-3 units: runs of the level-3 id
  key2 <- paste(ds$id3, ds$id2, sep = "\r")
  run2 <- .runs(key2); J <- max(run2); ptr <- c(0L, cumsum(tabulate(run2, J)))
  id3u <- ds$id3[ptr[-1]]; run3 <- .runs(id3u); K <- max(run3); ptr3 <- c(0L, cumsum(tabulate(run3, K)))
  mult <- .or(ch2$qmult, 1L)
  Q2 <- ncol(ds$Z2) * mult; Q3 <- ncol(ds$Z3) * mult
  rn <- function(nm) if (fam == "nominal") unlist(lapply(ch2$others, function(o) paste0(nm, "_", ch2$cats[o]))) else nm
  r2 <- rn(colnames(ds$Z2)); r3 <- rn(colnames(ds$Z3))
  nf <- ch2$nf; np2 <- Q2 * (Q2 + 1L) / 2L; np3 <- Q3 * (Q3 + 1L) / 2L; nt <- nf + np2 + np3
  w2 <- if (!is.null(ds$w2v)) { w <- ds$w2v[ptr[-1]]; w * J / sum(w) } else rep(1, J)
  w3 <- if (length(spec$weight3)) { w <- as.numeric(ds$data[[spec$weight3]])[ptr[ptr3[-1]]]; w * K / sum(w) } else rep(1, K)
  o <- spec$options; conv <- as.numeric(.or(o$converge, 1e-4)); maxit <- as.integer(.or(o$maxiter, 100))
  nq <- as.integer(.or(o$nquadpts, 10)); method <- toupper(.or(o$method, "ADAP")); g <- .gh(nq)
  eng <- function(theta, mu2, cl2, mu3, cl3, need)
    rs_glmm3(.fam_code(fam), .link_code(spec), alpha, ch2$nch, nf, Q2, Q3, ch2$y, ds$nt, ch2$kind, ds$w1, ch2$c0, ch2$jf, ch2$jv, ch3$jv,
      as.integer(ptr), w2, as.integer(ptr3), w3, theta, g$x, g$w, mu2, cl2, mu3, cl3, as.integer(need), as.integer(threads))
  # 1. the two-level model without the level-3 random effects gives the starting values
  sp2 <- spec; sp2$level3id <- NULL; sp2$l3random <- NULL; sp2$weight3 <- NULL; sp2$cov3pattype <- NULL
  sp2$options$maxiter <- 20L; sp2$options$converge <- max(conv, 1e-3)
  f2 <- smx_fit(sp2, data, threads = threads)
  P2 <- .unvech(f2$theta[nf + seq_len(np2)], Q2)
  # split each level-2 variance between levels 2 and 3 where the effect is random at both
  share <- intersect(r2, r3)
  P3 <- diag(0.05, Q3)
  for (nm in share) { i <- match(nm, r2); i3 <- match(nm, r3); P3[i3, i3] <- max(P2[i, i] / 2, 0.01) }
  if (length(share)) P2 <- P2 / 2
  e <- eigen(P2, symmetric = TRUE); P2 <- e$vectors %*% diag(pmax(e$values, 0.01), Q2) %*% t(e$vectors)   # keep it positive definite
  th <- c(f2$theta[seq_len(nf)], .vech(P2), .vech(P3))
  if (!is.null(spec$cov2start)) th[nf + seq_along(spec$cov2start)] <- spec$cov2start
  if (!is.null(spec$cov3start)) th[nf + np2 + seq_along(spec$cov3start)] <- spec$cov3start
  # pattern map over (fixed, Phi2, Phi3)
  codes <- seq_len(nt)
  fp <- spec[["fixpat"]]; if (identical(spec$fixpattype, "user-defined") && length(fp)) codes[seq_len(nf)] <- fp
  codes[nf + seq_len(np2)] <- .cov_codes(Q2, .or(spec$cov2pattype, "correlated"), spec[["cov2pat"]], nf)
  codes[nf + np2 + seq_len(np3)] <- .cov_codes(Q3, .or(spec$cov3pattype, "correlated"), spec[["cov3pat"]], nf + np2)
  free <- unique(codes[codes > 0]); A <- matrix(0, nt, length(free)); for (k in seq_along(free)) A[codes == free[k], k] <- 1
  b <- ifelse(codes == 0, th, 0); th[codes == 0 & (seq_len(nt) > nf)] <- 0; b <- ifelse(codes == 0, th, 0)
  cholv <- function(cv, n, q) unlist(lapply(seq_len(n), function(j) { m <- matrix(cv[(j - 1) * q * q + seq_len(q * q)], q)
    l <- tryCatch(t(chol(m)), error = function(e) diag(sqrt(pmax(diag(m), 1e-8)), q)); c(l) }))
  adaptive <- method != "NADAP"
  ce <- list(mu2 = c(f2$eb_mean), cl2 = cholv(c(f2$eb_cov), J, Q2), mu3 = numeric(K * Q3), cl3 = rep(c(t(chol(P3))), K))
  if (!adaptive) ce <- NULL
  centers <- function(theta, cen) if (adaptive) cen else {
    P2 <- .unvech(theta[nf + seq_len(np2)], Q2); P3 <- .unvech(theta[nf + np2 + seq_len(np3)], Q3)
    list(mu2 = numeric(J * Q2), cl2 = rep(c(t(chol(P2))), J), mu3 = numeric(K * Q3), cl3 = rep(c(t(chol(P3))), K)) }
  f <- function(fr, need, cen = ce) {
    theta <- drop(A %*% fr + b); c0 <- centers(theta, cen)
    r <- tryCatch(eng(theta, c0$mu2, c0$cl2, c0$mu3, c0$cl3, need), error = function(e) { if (trace) message(conditionMessage(e)); NULL })
    if (is.null(r)) return(list(ll = -Inf))
    if (need >= 1) r$grad <- drop(crossprod(A, r$grad))
    if (need >= 2) r$hess <- crossprod(A, matrix(r$hess, nt) %*% A)
    r
  }
  adapt <- function(r) list(mu2 = r$mu2, cl2 = cholv(r$cov2, J, Q2), mu3 = r$mu3, cl3 = cholv(r$cov3, K, Q3))
  # a trial point is evaluated with its own adapted nodes: with nodes left where the previous point's
  # posterior was, a 10-point rule can be several units off when a covariance matrix is nearly singular
  fa <- function(fr, need) {
    if (!adaptive) return(f(fr, need))
    r <- f(fr, 0); if (!is.finite(r$ll)) return(r)
    c1 <- adapt(r); r <- f(fr, 0, c1); if (!is.finite(r$ll)) return(r)
    c2 <- adapt(r); r <- f(fr, need, c2); r$cen <- c2; r
  }
  fr <- th[match(free, codes)]
  cur <- f(fr, 2)
  if (!is.finite(cur$ll)) stop("the starting values give a likelihood that can't be computed")
  if (adaptive) { cur <- fa(fr, 2); ce <- cur$cen }
  # Stage 1: quasi-Newton (nlminb) on the fixed effects and the Cholesky factors of Phi2 and Phi3
  # (log diagonal), which keeps both positive definite; the likelihood can have a second maximum near
  # the boundary (a nearly singular Phi2) that Newton steps on Phi itself run into. Then Newton steps
  # on Phi (below) for the exact Hessian. Only for free covariance matrices (correlated or
  # independent patterns, free fixed effects).
  ctype <- c(.or(spec$cov2pattype, "correlated"), .or(spec$cov3pattype, "correlated"))
  if (all(ctype %in% c("correlated", "independent")) && !identical(spec$fixpattype, "user-defined")) {
    lpar <- function(P, q, ind) { L <- t(chol(P)); if (ind) return(log(diag(L)))
      u <- numeric(); for (r in seq_len(q)) for (c in seq_len(r)) u <- c(u, if (r == c) log(L[r, r]) else L[r, c]); u }
    lmat <- function(u, q, ind) { L <- matrix(0, q, q); if (ind) { diag(L) <- exp(u); return(L) }
      k <- 0; for (r in seq_len(q)) for (c in seq_len(r)) { k <- k + 1; L[r, c] <- if (r == c) exp(u[k]) else u[k] }; L }
    ind <- ctype == "independent"
    n2 <- if (ind[1]) Q2 else np2; n3 <- if (ind[2]) Q3 else np3
    to_theta <- function(u) { L2 <- lmat(u[nf + seq_len(n2)], Q2, ind[1]); L3 <- lmat(u[nf + n2 + seq_len(n3)], Q3, ind[2])
      c(u[seq_len(nf)], .vech(L2 %*% t(L2)), .vech(L3 %*% t(L3))) }
    # d theta / d u (columns u), for the chain rule
    jac <- function(u) {
      Jm <- matrix(0, nt, length(u)); Jm[seq_len(nf), seq_len(nf)] <- diag(nf)
      blk <- function(uu, q, ind, roff, coff) {
        L <- lmat(uu, q, ind); rows <- unlist(lapply(seq_len(q), function(r) rep(r, r))); cols <- unlist(lapply(seq_len(q), seq_len))
        k <- 0
        for (a in seq_len(q)) for (bb in seq_len(a)) {
          if (ind && a != bb) next
          k <- k + 1; dL <- matrix(0, q, q); dL[a, bb] <- if (a == bb) L[a, a] else 1
          dP <- dL %*% t(L) + L %*% t(dL); Jm[roff + seq_along(rows), coff + k] <<- dP[cbind(rows, cols)]
        }
      }
      blk(u[nf + seq_len(n2)], Q2, ind[1], nf, nf); blk(u[nf + n2 + seq_len(n3)], Q3, ind[2], nf + np2, nf + n2)
      Jm
    }
    P2s <- .unvech(th[nf + seq_len(np2)], Q2); P3s <- .unvech(th[nf + np2 + seq_len(np3)], Q3)
    if (ind[1]) P2s <- diag(diag(P2s), Q2); if (ind[2]) P3s <- diag(diag(P3s), Q3)
    u0 <- c(th[seq_len(nf)], lpar(P2s, Q2, ind[1]), lpar(P3s, Q3, ind[2]))
    cen_u <- ce; last <- NULL
    obj <- function(u) { th_u <- to_theta(u); fr_u <- th_u[match(free, codes)]
      r <- tryCatch({ if (adaptive) { r0 <- f(fr_u, 0, cen_u); if (is.finite(r0$ll)) { cen_u <<- adapt(r0); r0 <- f(fr_u, 1, cen_u) }; r0 } else f(fr_u, 1) }, error = function(e) list(ll = -Inf))
      last <<- r; if (!is.finite(r$ll)) Inf else -r$ll }
    grd <- function(u) { th_u <- to_theta(u); g <- drop(A %*% last$grad)   # gradient w.r.t. theta (A maps free -> theta; free = theta here)
      -drop(crossprod(jac(u), g)) }
    opt <- stats::nlminb(u0, obj, grd, control = list(eval.max = 400, iter.max = 200, rel.tol = 1e-12))
    if (trace) cat(sprintf("quasi-Newton: -2lnL %.6f after %d iterations (%s)\n", 2 * opt$objective, opt$iterations, opt$message))
    th1 <- to_theta(opt$par); fr <- th1[match(free, codes)]; ce <- cen_u
    cur <- fa(fr, 2); if (adaptive) ce <- cur$cen
  }
  iter <- 0L; hist <- list(); lam <- 0
  repeat {
    iter <- iter + 1L
    # Newton steps; when they have to be cut back much (near the boundary of the parameter space, or
    # where the Hessian isn't negative definite), Levenberg-Marquardt damping takes over
    H <- -cur$hess; sc <- max(abs(diag(H)))
    for (tries in 1:12) {
      step <- tryCatch(solve(H + diag(lam * sc, nrow(H)), cur$grad), error = function(e) NULL)
      if (is.null(step) || any(!is.finite(step))) { lam <- max(lam * 10, 1e-6); next }
      t <- 1; halves <- 0L
      repeat {
        nfr <- fr + t * step; new <- fa(nfr, 2)
        if (is.finite(new$ll) && new$ll >= cur$ll - 1e-10 * abs(cur$ll)) break
        t <- t / 2; halves <- halves + 1L; if (halves > 3) break
      }
      if (halves <= 3) break
      lam <- max(lam * 10, 1e-6)
    }
    if (halves == 0L) lam <- lam / 10
    hist[[iter]] <- c(F_old = -cur$ll, F_new = -new$ll, grad = sqrt(sum(cur$grad^2)), iter = iter, halves = halves)
    if (trace) cat(sprintf("%4d  %.6f  %.6f  %d  lambda %.2g\n", iter, -cur$ll, -new$ll, halves, lam))
    if (!(is.finite(new$ll) && new$ll >= cur$ll - 1e-10 * abs(cur$ll))) break
    dmax <- max(abs(nfr - fr)); fr <- nfr; cur <- new
    if (adaptive) ce <- cur$cen
    if (dmax < conv || -hist[[iter]]["F_new"] + hist[[iter]]["F_old"] < 1e-9 * abs(cur$ll) || iter >= maxit) break
  }
  theta <- drop(A %*% fr + b)
  Vf <- .safe_inv(-cur$hess); V <- A %*% Vf %*% t(A)
  vn <- c(paste0(.vech_names(r2), " (2)"), paste0(.vech_names(r3), " (3)"))
  structure(list(spec = spec, family = fam, link = .link_code(spec), design = ds, channels = ch2, theta = theta, vcov = V, vcov_free = Vf,
    se = sqrt(pmax(diag(V), 0)), ll = cur$ll, ll_units = cur$ll_units, nfree = ncol(A), iter = iter, fnames = ch2$fnames,
    rnames = r2, r3names = r3, vnames = vn, nf = nf, Q = Q2, Q3 = Q3, J = J, K = K, ptr = ptr, ptr3 = ptr3, nq = nq, method = method,
    eb_mean = matrix(cur$mu2, Q2), eb_cov = matrix(cur$cov2, Q2 * Q2), eb3_mean = matrix(cur$mu3, Q3), eb3_cov = matrix(cur$cov3, Q3 * Q3),
    history = do.call(rbind, hist), unit_ids = ds$id2[ptr[-1]], unit3_ids = id3u[ptr3[-1]], levels = 3L, quad = g, alpha = alpha,
    env = if (isTRUE(getOption("rustmix.debug"))) environment()), class = "smx_fit")
}
