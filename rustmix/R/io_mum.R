# SuperMix model-setup files (.mum): an INI file holding the choices made in the model-setup
# window, with columns given by number (1-based) in the spreadsheet named in [Main] DataFile.

#' Read a SuperMix INI-style file (.mum) into a list of sections
#' @param path Path to the file.
#' @return A named list of sections, each a named character vector.
#' @export
read_ini <- function(path) {
  x <- gsub("\r", "", readLines(path, warn = FALSE, encoding = "latin1"))
  out <- list(); sec <- ""
  for (ln in x) {
    if (grepl("^\\s*\\[.*\\]\\s*$", ln)) { sec <- sub("^\\s*\\[(.*)\\]\\s*$", "\\1", ln); out[[sec]] <- character(); next }
    if (!grepl("=", ln)) next
    k <- sub("=.*$", "", ln); v <- sub("^[^=]*=", "", ln)
    out[[sec]][[k]] <- v
  }
  out
}

.ints <- function(v) { if (is.null(v) || is.na(v)) return(integer()); w <- trimws(strsplit(v, ",")[[1]]); as.integer(w[nzchar(w)]) }
.nums_blank0 <- function(v) { w <- trimws(strsplit(v, ",")[[1]]); w[!nzchar(w)] <- "0"; as.numeric(w) }

#' Read a SuperMix model-setup file (.mum)
#'
#' Turns the choices saved by SuperMix's model-setup window into a model specification, the same
#' one \code{read_inp} gives for the syntax file SuperMix would write. Column numbers are resolved
#' against the spreadsheet named in the file (or \code{data}).
#' @param path Path to the .mum file.
#' @param data The data (a data frame), or \code{NULL} to read the .ss3 file the setup names,
#'   looked for next to the .mum file when its saved path does not exist.
#' @return A model specification (class \code{smx_spec}) with the data attached as
#'   attribute \code{"data"}.
#' @export
read_mum <- function(path, data = NULL) {
  m <- read_ini(path)
  g <- function(sec, key, default = NULL) { v <- m[[sec]][key]; if (is.null(v) || is.na(v)) default else unname(v) }
  gi <- function(sec, key, default = NA_integer_) { v <- g(sec, key); if (is.null(v) || !nzchar(v)) default else as.integer(v) }
  if (is.null(data)) {
    df <- g("Main", "DataFile", "")
    cand <- c(df, file.path(dirname(path), basename(gsub("\\\\", "/", df))))
    hit <- cand[file.exists(cand)]
    if (!length(hit)) {   # case-insensitive match next to the .mum
      fs <- list.files(dirname(path), full.names = TRUE)
      hit <- fs[tolower(basename(fs)) == tolower(basename(gsub("\\\\", "/", df)))]
    }
    if (!length(hit)) stop("cannot find the data file ", df, " for ", path)
    data <- read_ss3(hit[1])
  }
  nm <- names(data); col <- function(i) if (length(i) && !is.na(i[1]) && i[1] >= 1) nm[i] else character()
  mt <- tolower(g("Main", "ModelType", "continuous"))
  model <- switch(mt, ordered = "ordinal", mt)
  sp <- list(model = model, options = list(), transforms = list())
  cfg <- "Configuration"
  sp$options$output <- switch(as.character(gi(cfg, "OutputType", 0L)), "1" = "detailed", "standard")
  sp$options$converge <- g(cfg, "ConvCritera", "0.0001")
  sp$options$maxiter <- g(cfg, "EMiterations", "100")
  sp$options$bayes <- if (identical(gi(cfg, "WriteBayes", 0L), 1L)) "Cov_Means" else "No"
  adv <- "Advanced"
  if (model == "ordinal") sp$options$modelterms <- if (identical(gi(adv, "ModelTerms", 0L), 1L)) "add" else "subtract"
  if (model != "continuous") {
    sp$options$method <- switch(as.character(gi(cfg, "OptMeth", 1L)), "0" = "MAP", "2" = "NADAP", "ADAP")
    sp$options$nquadpts <- g(cfg, "NumQuad", "10")
  }
  if (model == "nominal") sp$options$refcat <- if (identical(gi(adv, "RefCat", 0L), 1L)) "last" else "first"
  links <- c("probit", "logistic", "comp_log-log", "log-log")
  fm <- gi(cfg, "FuncModel", 1L)
  sp$link <- switch(model, continuous = if (gi(adv, "DistModelCont", 0L) == 0L) "identity" else "log",
    count = "log", nominal = "logistic", links[fm + 1L])
  if (model == "continuous") sp$distribution <- c("nor", "gam", "invg")[gi(adv, "DistModelCont", 0L) + 1L]
  if (model == "count") {
    nb <- identical(gi(adv, "DistModelCount", 0L), 1L)
    sp$distribution <- if (nb) "nbin" else "Poi"
    if (nb) sp$dispersion <- as.numeric(g(adv, "Dispersion", "1")) else sp$scale <- c("none", "deviance", "pearson")[gi(adv, "EstScaleCount", 0L) + 1L]
  }
  if (model == "binary") {
    bin <- identical(gi(adv, "DistModelBinary", 0L), 1L)
    sp$distribution <- if (bin) "bin" else "ber"
    if (bin) { sp$scale <- c("none", "deviance", "pearson")[gi(adv, "EstScaleBinary", 0L) + 1L]; sp$ntrials <- col(gi(adv, "NumTrials")) }
  }
  if (model == "ordinal") {
    sp$thrandom2 <- identical(gi(adv, "RandomThresh2", 0L), 1L)
    if (gi(cfg, "Level3ID", -1L) >= 1) sp$thrandom3 <- identical(gi(adv, "RandomThresh3", 0L), 1L)
  }
  sp$varnames <- c(nm, "intercept")
  sp$title1 <- g(cfg, "Title1"); sp$title2 <- g(cfg, "Title2")
  sp$datafile <- sub("\\.[Mm][Uu][Mm]$", ".dat", basename(path))
  sp$level2id <- col(gi(cfg, "Level2ID")); sp$level3id <- col(gi(cfg, "Level3ID"))
  sp$dependent <- col(gi(cfg, "DepVar"))
  miss <- identical(gi("MissingValues", "Missing", 0L), 1L)
  dmiss <- if (miss) as.numeric(g("MissingValues", "DepVar", NA)) else NA
  gmiss <- if (miss) as.numeric(g("MissingValues", "Global", NA)) else NA
  if (model %in% c("ordinal", "nominal", "binary")) {
    y <- data[[sp$dependent]]; y <- y[!is.na(y) & !(y %in% c(dmiss, gmiss))]
    sp$categories <- sort(unique(y))
    if (identical(gi("Variables", "GenerateCrossTab", 0L), 1L)) sp$crosstab <- col(gi("Variables", "CrossTabCol"))
  }
  if (model %in% c("continuous", "count") && identical(gi("Variables", "GenerateMeans", 0L), 1L)) sp$meanstable <- col(gi("Variables", "MeansCol"))
  if (miss) { sp$dependent_miss <- dmiss; sp$global_miss <- gmiss }
  v <- "Variables"
  fx <- col(.ints(g(v, "Fixed", "")))
  sp$predictors <- c(if (identical(gi(v, "FixedInt", 1L), 1L) && model != "ordinal") "intercept", fx)
  if (model == "continuous") sp$l1random <- "intercept"
  r2 <- col(.ints(g(v, "Random2", ""))); r3 <- col(.ints(g(v, "Random3", "")))
  sp$l2random <- c(if (identical(gi(v, "Rand2Int", 1L), 1L)) "intercept", r2)
  if (length(sp$level3id)) sp$l3random <- c(if (identical(gi(v, "Rand3Int", 1L), 1L)) "intercept", r3)
  for (k in 1:3) { w <- col(gi(cfg, paste0("WeightCol", k))); if (length(w)) sp[[paste0("weight", k)]] <- w }
  if (model == "ordinal" && identical(gi(adv, "RightCensor", 0L), 1L)) sp$censor <- col(gi(adv, "CensorCol"))
  if (model == "ordinal" && gi(adv, "ExpVarInter", 0L) > 0L && identical(gi(adv, "ExpVarExts", 0L), 1L)) sp$interactions <- gi(adv, "ExpVarInter")
  if (identical(gi("StartingValues", "Starting", 0L), 1L)) {
    s <- "StartingValues"
    sp$fixstart <- .nums_blank0(g(s, "StartFixed", ""))
    if (model == "continuous") sp$errstart <- as.numeric(g(s, "ErrorVariance", "1"))
    sp$cov2start <- .nums_blank0(g(s, "StartCov2", ""))
    if (length(sp$level3id)) sp$cov3start <- .nums_blank0(g(s, "StartCov3", ""))
    if (model == "ordinal") sp$thresholdstart <- .nums_blank0(g(s, "StartThresh", ""))[seq_len(length(sp$categories) - 1L)]
  }
  pat <- "Patterns"
  pt <- c("correlated", "independent", "unidimensional", "user-defined")
  if (identical(gi(pat, "ExpVar", 0L), 1L)) { sp$fixpattype <- "user-defined"; sp$fixpat <- .nums_blank0(g(pat, "FixPat", "")) } else sp$fixpattype <- "free"
  sp$cov2pattype <- pt[gi(pat, "Random2", 0L) + 1L]
  if (sp$cov2pattype == "user-defined") sp$cov2pat <- .nums_blank0(g(pat, "Cov2Pat", ""))
  if (length(sp$level3id)) { sp$cov3pattype <- pt[gi(pat, "Random3", 0L) + 1L]
    if (sp$cov3pattype == "user-defined") sp$cov3pat <- .nums_blank0(g(pat, "Cov3Pat", "")) }
  if (model == "count" && identical(gi(adv, "TimeOffset", 0L), 1L)) sp$offset <- col(gi(adv, "OffsetCol"))
  if (model == "continuous") {
    sp$autocor <- c("none", "fixed", "all")[gi(cfg, "AutoCor", 0L) + 1L]
    if (sp$autocor != "none") {
      # the setup window's Error Form list (Manual Table 2.8a): stationary AR1, non-stationary AR1,
      # stationary MA1, stationary ARMA(1,1), general autocorrelation; the engine's keywords are AR1,
      # NSAR1, MA1, ARMA11 and GENERAL
      sp$errorform <- c("ar1", "nsar1", "ma1", "arma11", "general")[gi(cfg, "ErrorForm", 0L) + 1L]
      sp$timevar <- col(gi(v, "TimeCol"))
      na <- max(1L, gi(cfg, "AutoTerms", 1L)); st <- .nums_blank0(g("StartingValues", "StartAuto", ""))
      if (length(st) && any(st != 0)) sp$autostart <- st[seq_len(min(length(st), if (sp$errorform == "arma11") 2L else na))]
    }
  }
  tr <- "Transforms"; ntr <- gi(tr, "Number", 0L)
  if (ntr > 0L) {
    # Each table is "transforms, ?, cells, ?, cell, cell, ..."; blank cells are zeros.
    cells <- function(key, n) { w <- trimws(strsplit(g(tr, key, ""), ",")[[1]]); w <- w[-(1:4)]
      out <- matrix(0, n, ntr); w[!nzchar(w)] <- "0"; w <- as.numeric(w)
      for (j in seq_len(ntr)) for (i in seq_len(n)) { k <- (j - 1L) * n + i; if (k <= length(w)) out[i, j] <- w[k] }
      out }
    np <- length(sp$predictors); q2 <- length(sp$l2random)
    fx_m <- cells("ExpVar", np); c2 <- cells("Random2", q2 * (q2 + 1L) / 2L)
    th <- if (model == "ordinal") cells("Thresholds", length(sp$categories) - 1L)
    for (j in seq_len(ntr)) sp$transforms[[j]] <- list(name = g(tr, paste0("Name", j), paste0("T", j)),
      fix = fx_m[, j], cov2 = c2[, j], thresh = if (!is.null(th)) th[, j])
  }
  sp <- sp[!vapply(sp, is.null, NA)]
  class(sp) <- "smx_spec"
  attr(sp, "data") <- data
  sp
}

#' Write the data file SuperMix's engines read (.dat)
#'
#' Tab-separated values in the order of the specification's \code{varnames}, with the
#' \code{intercept} column of ones that SuperMix appends, numbers written in their shortest form,
#' CR-LF line ends. Empty cells are written as the global missing-value code.
#' @param spec A model specification with data attached (from \code{read_mum}) or \code{data}.
#' @param path Output path.
#' @param data A data frame (defaults to the specification's attached data).
#' @export
write_dat <- function(spec, path, data = attr(spec, "data")) {
  vn <- spec$varnames
  cols <- lapply(vn, function(v) if (v %in% c("intercept", "intcept") && !(v %in% names(data))) rep(1, nrow(data)) else data[[v]])
  miss <- .or(spec$global_miss, -9)
  txt <- lapply(cols, function(x) { s <- .fmtnum(as.numeric(x)); s[is.na(x)] <- .fmtnum(miss); s })
  writeLines(do.call(paste, c(txt, sep = "\t")), path, sep = "\r\n")
  invisible(path)
}

#' Read the data file a specification names (.dat), with its variable names
#' @param spec A model specification.
#' @param path The data file (defaults to the specification's \code{datafile}).
#' @export
read_dat <- function(spec, path = spec$datafile) {
  path <- gsub("\\\\", "/", path)
  if (!file.exists(path) && !is.null(attr(spec, "dir"))) path <- file.path(attr(spec, "dir"), basename(path))
  d <- utils::read.table(path, header = FALSE, col.names = spec$varnames, check.names = FALSE)
  d
}
