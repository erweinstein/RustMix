# Model building and estimation for categorical outcomes (SuperMix's "categorical" module):
# binary/binomial, ordinal, count (Poisson, negative binomial) and nominal outcomes with normal
# random effects, fitted by marginal maximum likelihood with (adaptive) Gauss-Hermite quadrature
# and Newton-Raphson steps with step-halving, as in SuperMix.

.rs_ok <- function() isTRUE(tryCatch(rs_ok(), error = function(e) FALSE))

.gh <- function(n) {
  # Gauss-Hermite nodes and weights (weight function exp(-x^2)) by the Golub-Welsch method
  if (n == 1) return(list(x = 0, w = sqrt(pi)))
  b <- sqrt(seq_len(n - 1) / 2)
  J <- matrix(0, n, n); J[cbind(1:(n - 1), 2:n)] <- b; J[cbind(2:n, 1:(n - 1))] <- b
  e <- eigen(J, symmetric = TRUE)
  o <- order(e$values)
  list(x = e$values[o], w = sqrt(pi) * e$vectors[1, o]^2)
}

.vech_names <- function(nm) { q <- length(nm); out <- character()
  for (r in seq_len(q)) for (s in seq_len(r)) out <- c(out, paste0(nm[r], "/", nm[s])); out }
.unvech <- function(v, q) { m <- matrix(0, q, q); k <- 0
  for (r in seq_len(q)) for (s in seq_len(r)) { k <- k + 1; m[r, s] <- m[s, r] <- v[k] }; m }
.vech <- function(m) { q <- nrow(m); out <- numeric(); for (r in seq_len(q)) for (s in seq_len(r)) out <- c(out, m[r, s]); out }

# Consecutive runs of equal ids (SuperMix, like Hedeker's MIXOR family, treats each run of
# records with the same level-2 id as one unit).
.runs <- function(id) { n <- length(id); if (!n) return(integer()); s <- c(TRUE, id[-1] != id[-n]); cumsum(s) }

#' Prepare the data for a model specification
#'
#' Drops records with a missing value (the dependent variable's or the global missing-value
#' code) in any variable the model uses, as SuperMix does, and builds the design matrices.
#' @param spec A model specification.
#' @param data A data frame with the variables named in \code{spec$varnames}.
#' @keywords internal
smx_design <- function(spec, data) {
  vn <- spec$varnames
  for (v in intersect(c("intercept", "intcept"), vn)) if (!v %in% names(data)) data[[v]] <- 1
  used <- unique(c(spec$level3id, spec$level2id, spec$dependent, spec$predictors, spec$l1random, spec$l2random,
    spec$l3random, spec$offset, spec$ntrials, spec$censor, spec$weight1, spec$weight2, spec$weight3, spec$timevar))
  miss <- setdiff(used, names(data)); if (length(miss)) stop("variables not in the data: ", paste(miss, collapse = ", "))
  keep <- rep(TRUE, nrow(data))
  for (v in used) {
    x <- data[[v]]; keep <- keep & !is.na(x)
    if (!is.null(spec$global_miss)) keep <- keep & (x != spec$global_miss)
  }
  if (!is.null(spec$dependent_miss)) keep <- keep & data[[spec$dependent]] != spec$dependent_miss
  d <- data[keep, , drop = FALSE]
  num <- function(v) as.numeric(d[[v]])
  mat <- function(vs) if (length(vs)) do.call(cbind, setNames(lapply(vs, num), vs)) else matrix(0, nrow(d), 0)
  list(data = d, n_all = nrow(data), y = num(spec$dependent), X = mat(spec$predictors), Z2 = mat(spec$l2random),
    Z3 = mat(spec$l3random), id2 = if (length(spec$level2id)) num(spec$level2id) else seq_len(nrow(d)),
    id3 = if (length(spec$level3id)) num(spec$level3id) else NULL,
    # SuperMix's offset is an exposure: log(exposure) enters the linear predictor
    off = if (length(spec$offset)) log(num(spec$offset)) else rep(0, nrow(d)),
    nt = if (length(spec$ntrials)) num(spec$ntrials) else rep(1, nrow(d)),
    cens = if (length(spec$censor)) num(spec$censor) else NULL,
    # design weights are rescaled to sum to the number of units at their level, as SuperMix does
    w1 = if (length(spec$weight1)) { w <- num(spec$weight1); w * length(w) / sum(w) } else rep(1, nrow(d)),
    w2v = if (length(spec$weight2)) num(spec$weight2) else NULL)
}

# Channels (see src/rust/src/fam.rs) for a family; returns c0 (n*nch), jf (n*nch*nf), jv
# (n*nch*q), y coded for the engine, kind, and the names of the fixed parameters.
.channels <- function(fam, ds, spec, q_names) {
  X <- ds$X; Z <- ds$Z2; n <- nrow(X); p <- ncol(X); q <- ncol(Z)
  if (fam %in% c("binary", "poisson", "nbin")) {
    nch <- 1L; nf <- p
    jf <- t(X); jv <- t(Z)
    y <- ds$y
    if (fam == "binary" && is.null(spec$ntrials)) { cats <- .or(spec$categories, sort(unique(y))); y <- as.numeric(y == max(cats)) }
    c0 <- ds$off
    return(list(nch = nch, nf = nf, c0 = c0, jf = c(jf), jv = c(jv), y = y, kind = integer(n), fnames = colnames(X), nthr = 0L))
  }
  if (fam == "ordinal") {
    cats <- .or(spec$categories, sort(unique(ds$y))); C <- length(cats)
    yc <- match(ds$y, cats); if (anyNA(yc)) stop("the dependent variable has values not among the categories")
    cens <- ds$cens; hasc <- !is.null(cens)
    nthr <- if (hasc) C else C - 1L
    k <- .or(spec$interactions, 0L)
    sgn <- if (identical(tolower(.or(spec$options$modelterms, "subtract")), "add")) 1 else -1
    nf <- nthr + p + k * (nthr - 1L)
    fn <- c(paste0("Threshold", seq_len(nthr)), colnames(X))
    if (k) for (cc in 2:nthr) fn <- c(fn, paste0(colnames(X)[seq_len(k)], "*Thresh", cc))
    nch <- 2L; jf <- array(0, c(nf, nch, n)); jv <- array(0, c(q, nch, n)); kind <- integer(n)
    arg <- function(i, cc, slot) {
      jf[cc, slot, i] <<- 1
      jf[nthr + seq_len(p), slot, i] <<- sgn * X[i, ]
      if (k && cc >= 2) jf[nthr + p + (cc - 2L) * k + seq_len(k), slot, i] <<- sgn * X[i, seq_len(k)]
      jv[, slot, i] <<- sgn * Z[i, ]
    }
    for (i in seq_len(n)) {
      cc <- yc[i]; ev <- !hasc || cens[i] == 1
      if (!ev) { kind[i] <- 2L; arg(i, cc, 2L) }
      else if (cc == 1) { kind[i] <- 0L; arg(i, 1L, 1L) }
      else if (cc == C && !hasc) { kind[i] <- 2L; arg(i, C - 1L, 2L) }
      else { kind[i] <- 1L; arg(i, cc, 1L); arg(i, cc - 1L, 2L) }
    }
    c0 <- rep(sgn * ds$off, each = nch)
    return(list(nch = nch, nf = nf, c0 = c0, jf = c(jf), jv = c(jv), y = yc, kind = kind, fnames = fn, nthr = nthr, cats = cats, sgn = sgn))
  }
  if (fam == "nominal") {
    cats <- .or(spec$categories, sort(unique(ds$y))); C <- length(cats)
    last <- identical(tolower(.or(spec$options$refcat, "first")), "last")
    ref <- if (last) C else 1L; others <- setdiff(seq_len(C), ref)
    yc <- match(ds$y, cats); y <- match(yc, others); y[is.na(y)] <- 0
    nch <- C - 1L; nf <- p * nch; Q <- q * nch
    jf <- array(0, c(nf, nch, n)); jv <- array(0, c(Q, nch, n))
    for (cc in seq_len(nch)) { jf[(cc - 1L) * p + seq_len(p), cc, ] <- t(X); jv[(cc - 1L) * q + seq_len(q), cc, ] <- t(Z) }
    fn <- unlist(lapply(seq_len(nch), function(cc) paste0(colnames(X), "_", cats[others[cc]])))
    return(list(nch = nch, nf = nf, c0 = rep(0, n * nch), jf = c(jf), jv = c(jv), y = y, kind = integer(n), fnames = fn, nthr = 0L,
      cats = cats, ref = ref, others = others, qmult = nch))
  }
  stop("unsupported family: ", fam)
}

.family_of <- function(spec) {
  m <- spec$model
  if (m == "binary") return("binary")
  if (m == "ordinal") return("ordinal")
  if (m == "nominal") return("nominal")
  if (m == "count") return(if (tolower(.or(spec$distribution, "poi")) == "nbin") "nbin" else "poisson")
  stop("model type not handled by the categorical engine: ", m)
}
.link_code <- function(spec) {
  l <- tolower(.or(spec$link, "logistic"))
  switch(l, logistic = 0L, logit = 0L, probit = 1L, "comp_log-log" = 2L, cloglog = 2L, "log-log" = 3L, loglog = 3L, 0L)
}
.fam_code <- function(f) switch(f, binary = 0L, ordinal = 1L, poisson = 2L, nbin = 3L, nominal = 4L)

# Map from free parameters to the full vector: theta = A %*% free + b (FixPat / CovPat patterns)
.pattern_map <- function(nf, np, q, spec, start) {
  n <- nf + np; codes <- seq_len(n)
  fp <- spec[["fixpat"]]
  if (identical(spec$fixpattype, "user-defined") && length(fp)) { if (length(fp) != nf) stop("FixPat needs ", nf, " values"); codes[seq_len(nf)] <- fp }
  ct <- .or(spec$cov2pattype, "correlated")
  if (np) {
    pr <- which(lower.tri(diag(q), TRUE) & TRUE, arr.ind = TRUE)
    rows <- unlist(lapply(seq_len(q), function(r) rep(r, r))); cols <- unlist(lapply(seq_len(q), seq_len))
    pc <- nf + seq_len(np)
    if (ct == "independent") pc[rows != cols] <- 0
    if (ct == "user-defined" && length(spec[["cov2pat"]])) { cp <- spec[["cov2pat"]]; pc <- ifelse(cp == 0, 0, nf + cp) }
    codes[nf + seq_len(np)] <- pc
  }
  free <- unique(codes[codes > 0]); A <- matrix(0, n, length(free))
  for (k in seq_along(free)) A[codes == free[k], k] <- 1
  fixed <- codes == 0
  b <- ifelse(fixed, start, 0)
  list(A = A, b = b, free_index = match(free, codes))
}

#' Fit a SuperMix model for a categorical outcome
#'
#' @param spec A model specification (from \code{read_inp}, \code{read_mum} or built by hand).
#'   \code{spec$compat <- TRUE} reproduces SuperMix 2.1 where its own rule is wrong: at present its
#'   non-adaptive quadrature for count models (\code{Method=NADAP}; the internals document, 4.2).
#' @param data A data frame; defaults to the data attached to \code{spec}, or the file named in
#'   its \code{datafile} (read with the column names in \code{varnames}).
#' @param threads Number of threads for the quadrature.
#' @param trace Print the iteration history.
#' @return An object of class \code{smx_fit}.
#' @export
smx_fit <- function(spec, data = attr(spec, "data"), threads = 1L, trace = FALSE) {
  if (!.rs_ok()) stop("rustmix was installed without its Rust core, which model fitting needs")
  if (is.null(data)) data <- read_dat(spec)
  if (spec$model == "continuous") {
    if (!is.null(spec$autocor) && spec$autocor != "none") return(smx_fit_linear_ar(spec, data, trace = trace))
    return(smx_fit_linear(spec, data, threads = threads, trace = trace))
  }
  if (identical(spec$model, "nominal") && identical(.or(spec$cov2pattype, "correlated"), "independent") && length(spec$l2random))
    return(.fit_nominal_shared(spec, data, threads = threads, trace = trace))
  if (length(spec$level3id) && length(spec$l3random)) return(.fit3(spec, data, threads = threads, trace = trace))
  fam <- .family_of(spec); ds <- smx_design(spec, data)
  if (fam == "nbin" && .or(spec$dispersion, 1) <= 0) fam <- "poisson"
  ch <- .channels(fam, ds, spec)
  run <- .runs(ds$id2); J <- max(run); ptr <- c(0L, cumsum(tabulate(run, J)))
  q0 <- ncol(ds$Z2); Q <- q0 * .or(ch$qmult, 1L)
  rnames <- colnames(ds$Z2); if (fam == "nominal") rnames <- unlist(lapply(ch$others, function(o) paste0(rnames, "_", ch$cats[o])))
  np <- Q * (Q + 1L) / 2L; nf <- ch$nf
  w2 <- if (!is.null(ds$w2v)) { w <- ds$w2v[ptr[-1]]; w * J / sum(w) } else rep(1, J)
  alpha <- .or(spec$dispersion, 1)
  # SuperMix 2.1 returns NaN for everything when the dispersion is 0; the limit is the Poisson model
  if (fam == "nbin" && alpha <= 0) fam <- "poisson"
  o <- spec$options; conv <- as.numeric(.or(o$converge, 1e-4)); maxit <- as.integer(.or(o$maxiter, 100))
  nq <- as.integer(.or(o$nquadpts, 10)); method <- toupper(.or(o$method, "ADAP"))
  g <- .gh(nq)
  eng <- function(theta, qq, mu, cl, need, jv = ch$jv, z = TRUE) {
    rs_glmm2(.fam_code(fam), .link_code(spec), alpha, ch$nch, nf, qq, ch$y, ds$nt, ch$kind, ds$w1, ch$c0, ch$jf, jv,
      as.integer(ptr), w2, theta, g$x, g$w, mu, cl, as.integer(need), as.integer(threads))
  }
  # 1. the model without random effects (also SuperMix's first printed model)
  th0 <- .start_fixed(fam, ch, ds, spec)
  nr0 <- .newton(function(t, need) eng(t, 0L, numeric(), numeric(), need, jv = numeric(length(ch$y) * 0)), th0, conv, maxit, trace)
  fixed0 <- list(theta = nr0$theta, ll = nr0$ll, vcov = .safe_inv(-nr0$hess), iter = nr0$iter)
  # 2. starting values for the variance components (SuperMix uses its MAP procedure here)
  start_full <- c(nr0$theta, .vech(diag(0.1, Q)))
  if (!is.null(spec$fixstart)) start_full[nf - length(spec$fixstart) + seq_along(spec$fixstart)] <- spec$fixstart
  if (!is.null(spec$thresholdstart) && ch$nthr) start_full[seq_along(spec$thresholdstart)] <- spec$thresholdstart
  if (!is.null(spec$cov2start)) start_full[nf + seq_along(spec$cov2start)] <- spec$cov2start
  pm <- .pattern_map(nf, np, Q, spec, start_full)
  th <- start_full
  mu <- numeric(J * Q); cv <- rep(c(diag(0.1, Q)), J)
  unit_of_row <- rep(seq_len(J), diff(ptr))
  jvm <- array(ch$jv, c(Q, ch$nch, length(ch$y)))
  for (it in 1:30) {   # MAP (Manual 10.4): posterior modes given (beta, Phi); beta given the modes; Phi from the modes
    md <- rs_modes2(.fam_code(fam), .link_code(spec), alpha, ch$nch, nf, Q, ch$y, ds$nt, ch$kind, ds$w1, ch$c0, ch$jf, ch$jv, as.integer(ptr), w2, th, mu, as.integer(threads))
    mu <- md$mu; cv <- md$cov
    M <- matrix(mu, Q)
    shift <- c(vapply(seq_along(ch$y), function(i) drop(crossprod(matrix(jvm[, , i], Q), M[, unit_of_row[i]])), numeric(ch$nch)))
    fx <- .newton(function(t, need) rs_glmm2(.fam_code(fam), .link_code(spec), alpha, ch$nch, nf, 0L, ch$y, ds$nt, ch$kind, ds$w1, ch$c0 + shift, ch$jf,
      numeric(0), as.integer(ptr), w2, t, g$x, g$w, numeric(0), numeric(0), as.integer(need), as.integer(threads)), th[seq_len(nf)], conv, 10L)
    S <- (M %*% t(M) + matrix(rowSums(matrix(cv, Q * Q)), Q)) / J
    newp <- .vech(S)
    fr <- nf + seq_len(np); keepfixed <- rowSums(pm$A[fr, , drop = FALSE]) == 0
    newp[keepfixed] <- th[fr][keepfixed]
    if (identical(.or(spec$cov2pattype, "correlated"), "independent")) newp[keepfixed] <- 0
    newf <- fx$theta; keepf <- rowSums(pm$A[seq_len(nf), , drop = FALSE]) == 0; newf[keepf] <- th[seq_len(nf)][keepf]
    dlt <- max(abs(c(newp - th[fr], newf - th[seq_len(nf)])))
    th[fr] <- newp; th[seq_len(nf)] <- newf
    if (trace) cat(sprintf("MAP %2d  max change %.6f\n", it, dlt))
    if (dlt < max(conv, 1e-3)) break
  }
  map <- list(theta = th, iter = it)
  cholcov <- function(cv) unlist(lapply(seq_len(J), function(j) { m <- matrix(cv[(j - 1) * Q * Q + seq_len(Q * Q)], Q)
    l <- tryCatch(t(chol(m)), error = function(e) diag(sqrt(pmax(diag(m), 1e-8)), Q)); c(l) }))
  adaptive <- method != "NADAP"
  # SuperMix 2.1's non-adaptive rule for count models (spec$compat only): the Gauss-Hermite nodes taken as
  # standard-normal points, weights w exp(x^2) phi(x), i.e. the adaptive formula with centre 0 and scale
  # 1/sqrt(2); its weights don't sum to 1 (internals doc 4.2)
  na_scale <- if (!adaptive && isTRUE(spec$compat) && identical(tolower(spec$model), "count")) 1 / sqrt(2) else 1
  na_cent <- function(theta) list(mu = numeric(J * Q), cl = na_scale * rep(c(t(chol(.unvech(theta[nf + seq_len(np)], Q)))), J))
  # Non-adaptive nodes sit at chol(Phi) of the current estimates and, like the adaptive centres, are held
  # fixed within a Newton step and moved after it (as SuperMix does: its estimates are where the score
  # with the nodes held is zero; moving the nodes inside the line search stopped short with few points)
  cent <- if (adaptive) list(mu = mu, cl = cholcov(cv)) else na_cent(th)
  centers <- function(theta) cent
  f <- function(free, need) {
    theta <- drop(pm$A %*% free + pm$b); ce <- centers(theta)
    r <- tryCatch(eng(theta, Q, ce$mu, ce$cl, need), error = function(e) NULL)
    if (is.null(r)) return(list(ll = -Inf))
    if (need >= 1) r$grad <- drop(crossprod(pm$A, r$grad))
    if (need >= 2) r$hess <- crossprod(pm$A, matrix(r$hess, nf + np) %*% pm$A)
    r
  }
  free0 <- th[pm$free_index]
  hist <- list(); iter <- 0L; free <- free0; cur <- f(free, 2)
  if (adaptive) { cent <- list(mu = cur$mu, cl = cholcov(cur$cov)); cur <- f(free, 2) }
  repeat {
    iter <- iter + 1L
    H <- -cur$hess; step <- tryCatch(solve(H, cur$grad), error = function(e) NULL)
    if (is.null(step) || any(!is.finite(step))) step <- cur$grad * 1e-3
    t <- 1; halves <- 0L
    repeat {
      nf_ <- free + t * step; new <- f(nf_, 2)
      if (is.finite(new$ll) && new$ll >= cur$ll - 1e-8 * abs(cur$ll)) break
      t <- t / 2; halves <- halves + 1L; if (halves > 20) break
    }
    hist[[iter]] <- c(F_old = -cur$ll, F_new = -new$ll, grad = sqrt(sum(cur$grad^2)), iter = iter, halves = halves)
    if (trace) cat(sprintf("%4d  %.6f  %.6f  %d\n", iter, -cur$ll, -new$ll, halves))
    dmax <- max(abs(nf_ - free)); free <- nf_; cur <- new
    if (adaptive) { cent <- list(mu = cur$mu, cl = cholcov(cur$cov)); cur <- f(free, 2) }
    else { nc <- tryCatch(na_cent(drop(pm$A %*% free + pm$b)), error = function(e) NULL); if (!is.null(nc)) { cent <- nc; cur <- f(free, 2) } }
    if (dmax < conv || iter >= maxit) break
  }
  theta <- drop(pm$A %*% free + pm$b)
  Vf <- .safe_inv(-cur$hess); V <- pm$A %*% Vf %*% t(pm$A)
  structure(list(spec = spec, family = fam, link = .link_code(spec), design = ds, channels = ch, theta = theta,
    vcov = V, vcov_free = Vf, se = sqrt(pmax(diag(V), 0)), ll = cur$ll, ll_units = cur$ll_units, nfree = ncol(pm$A), iter = iter,
    fnames = ch$fnames, rnames = rnames, nf = nf, Q = Q, J = J, ptr = ptr, run = run, nq = nq, method = method,
    eb_mean = matrix(cur$mu, Q), eb_cov = matrix(cur$cov, Q * Q), fixed0 = fixed0, history = do.call(rbind, hist),
    unit_ids = ds$id2[ptr[-1]], pattern = pm, quad = g, alpha = alpha), class = "smx_fit")
}

.safe_inv <- function(m) { m <- as.matrix(m); r <- tryCatch(solve(m), error = function(e) NULL)
  if (is.null(r)) { e <- eigen((m + t(m)) / 2, symmetric = TRUE); r <- e$vectors %*% diag(ifelse(e$values > 1e-10, 1 / e$values, 0), nrow(m)) %*% t(e$vectors) }
  r }

.newton <- function(f, theta, conv, maxit, trace = FALSE) {
  cur <- f(theta, 2); iter <- 0L
  repeat {
    iter <- iter + 1L
    step <- tryCatch(solve(-matrix(cur$hess, length(theta)), cur$grad), error = function(e) cur$grad * 1e-3)
    t <- 1
    for (h in 0:30) { new <- f(theta + t * step, 2); if (is.finite(new$ll) && new$ll >= cur$ll - 1e-10) break; t <- t / 2 }
    d <- max(abs(t * step)); theta <- theta + t * step; cur <- new
    if (d < conv * 1e-2 || iter >= maxit) break
  }
  list(theta = theta, ll = cur$ll, hess = matrix(cur$hess, length(theta)), grad = cur$grad, iter = iter)
}

# Starting values for the model without random effects
.start_fixed <- function(fam, ch, ds, spec) {
  p <- ncol(ds$X)
  if (fam == "ordinal") {
    cats <- ch$cats; C <- length(cats); cp <- cumsum(tabulate(ch$y, C)) / length(ch$y)
    F_inv <- switch(as.character(.link_code(spec)), "1" = qnorm, "2" = function(p) log(-log1p(-p)), "3" = function(p) -log(-log(p)), qlogis)
    thr <- F_inv(pmin(pmax(cp[seq_len(ch$nthr)], 1e-4), 1 - 1e-4))
    return(c(thr, rep(0, ch$nf - ch$nthr)))
  }
  th <- rep(0, ch$nf)
  if (fam %in% c("poisson", "nbin")) { i <- match(TRUE, apply(ds$X, 2, function(x) all(x == 1))); if (!is.na(i)) th[i] <- log(max(mean(ds$y), 1e-3)) - mean(ds$off) }
  th
}
