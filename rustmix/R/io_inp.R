# SuperMix syntax (.inp) files: parsing into a model specification and writing one back out in the
# layout SuperMix's model-setup window uses.
#
# A specification is a plain list (class "smx_spec"); every field is optional except model,
# dependent and (for all but ordinal models) predictors. Field names follow the syntax commands.

.smx_models <- c(continuous = "Continuous", ordinal = "Ordinal", nominal = "Nominal", count = "Count", binary = "Binary")

# Split a syntax file into commands. Commands end with ';'; text inside single quotes is kept
# whole (variable names such as 'Tx*SWeek').
.inp_commands <- function(txt) {
  txt <- paste(gsub("\r", "", txt), collapse = "\n")
  ch <- strsplit(txt, "")[[1]]; out <- character(); cur <- character(); q <- FALSE
  for (c in ch) {
    if (c == "'") q <- !q
    if (c == ";" && !q) { out <- c(out, paste(cur, collapse = "")); cur <- character() } else cur <- c(cur, c)
  }
  rest <- trimws(paste(cur, collapse = ""))
  if (nzchar(rest)) out <- c(out, rest)
  out <- trimws(gsub("[[:space:]]+", " ", out))
  out[nzchar(out)]
}

# Words of a value, keeping quoted names together and dropping the quotes.
.inp_words <- function(x) {
  if (is.null(x) || !nzchar(trimws(x))) return(character())
  m <- gregexpr("'[^']*'|[^[:space:]]+", x)[[1]]
  w <- regmatches(x, list(m))[[1]]
  gsub("^'|'$", "", w)
}

#' Read a SuperMix syntax (.inp) file
#'
#' @param path Path to a .inp file (or \code{text} with its contents).
#' @param text Character vector with the file's contents.
#' @return A model specification (class \code{smx_spec}).
#' @export
read_inp <- function(path, text = readLines(path, warn = FALSE, encoding = "latin1")) {
  cmds <- .inp_commands(text)
  sp <- list(options = list(), transforms = list())
  cur_tr <- NULL
  num <- function(v) as.numeric(.inp_words(v))
  for (cm in cmds) {
    if (grepl("^options\\b", cm, ignore.case = TRUE)) {
      rest <- sub("^options\\s*=?\\s*", "", cm, ignore.case = TRUE)
      kv <- regmatches(rest, gregexpr("[A-Za-z_]+\\s*=\\s*[^[:space:]=]+", rest))[[1]]
      for (p in kv) {
        k <- tolower(trimws(sub("=.*", "", p))); v <- trimws(sub("^[^=]*=", "", p))
        sp$options[[k]] <- v
      }
      next
    }
    k <- tolower(trimws(sub("=.*$", "", cm))); v <- if (grepl("=", cm)) trimws(sub("^[^=]*=", "", cm)) else ""
    switch(k,
      model = sp$model <- tolower(v),
      link = sp$link <- tolower(v),
      distribution = sp$distribution <- tolower(v),
      scale = sp$scale <- tolower(v),
      dispersion = sp$dispersion <- as.numeric(v),
      varnames = sp$varnames <- .inp_words(v),
      title1 = sp$title1 <- v, title2 = sp$title2 <- v,
      datafile = sp$datafile <- v,
      level2id = sp$level2id <- .inp_words(v),
      level3id = sp$level3id <- .inp_words(v),
      dependent = sp$dependent <- .inp_words(v),
      categories = sp$categories <- num(v),
      crosstab = sp$crosstab <- .inp_words(v),
      meanstable = sp$meanstable <- .inp_words(v),
      dependent_miss = sp$dependent_miss <- as.numeric(v),
      global_miss = sp$global_miss <- as.numeric(v),
      predictors = sp$predictors <- .inp_words(v),
      l1random = sp$l1random <- .inp_words(v),
      l2random = sp$l2random <- .inp_words(v),
      l3random = sp$l3random <- .inp_words(v),
      thrandom2 = sp$thrandom2 <- tolower(v) == "yes",
      thrandom3 = sp$thrandom3 <- tolower(v) == "yes",
      fixpattype = sp$fixpattype <- tolower(v),
      fixpat = sp$fixpat <- num(v),
      cov1pattype = sp$cov1pattype <- tolower(v),
      cov2pattype = sp$cov2pattype <- tolower(v),
      cov3pattype = sp$cov3pattype <- tolower(v),
      cov1pat = sp$cov1pat <- num(v), cov2pat = sp$cov2pat <- num(v), cov3pat = sp$cov3pat <- num(v),
      fixstart = sp$fixstart <- num(v),
      errstart = sp$errstart <- num(v),
      cov1start = sp$cov1start <- num(v), cov2start = sp$cov2start <- num(v), cov3start = sp$cov3start <- num(v),
      thresholdstart = sp$thresholdstart <- num(v),
      autostart = sp$autostart <- num(v),
      autocor = sp$autocor <- tolower(v),
      errorform = sp$errorform <- tolower(v),
      timevar = sp$timevar <- .inp_words(v),
      offset = sp$offset <- .inp_words(v),
      ntrials = sp$ntrials <- .inp_words(v),
      censor = sp$censor <- .inp_words(v),
      interactions = sp$interactions <- as.integer(v),
      weight1 = sp$weight1 <- .inp_words(v), weight2 = sp$weight2 <- .inp_words(v), weight3 = sp$weight3 <- .inp_words(v),
      weighting = sp$weighting <- v,
      transformnames = sp$transformnames <- .inp_words(v),
      transf_start = { cur_tr <- list(name = v) },
      fixtransf = cur_tr$fix <- num(v),
      cov1transf = cur_tr$cov1 <- num(v), cov2transf = cur_tr$cov2 <- num(v), cov3transf = cur_tr$cov3 <- num(v),
      threshtransf = cur_tr$thresh <- num(v),
      fixbythresh = cur_tr$fixbythresh <- num(v),
      transf_end = { if (!is.null(cur_tr)) sp$transforms[[length(sp$transforms) + 1L]] <- cur_tr; cur_tr <- NULL },
      { sp$unknown <- c(sp$unknown, cm) }
    )
  }
  if (identical(sp$model, "ordered")) sp$model <- "ordinal"
  class(sp) <- "smx_spec"
  sp
}

.q <- function(x) ifelse(grepl("^[A-Za-z_][A-Za-z0-9_]*$", x), x, paste0("'", x, "'"))
.fmtnum <- function(x) {
  s <- formatC(x, digits = 15, format = "g"); s <- trimws(s)
  sub("\\.?0+(e|$)", "\\1", sub("(\\.[0-9]*?)0+(e|$)", "\\1\\2", s))
}
.fmtnum <- function(x) vapply(x, function(v) { s <- format(v, digits = 15, scientific = FALSE, trim = TRUE)
  if (grepl("\\.", s)) s <- sub("\\.$", "", sub("0+$", "", s)); s }, "")

# Wrap a list of words the way the setup window does: lines of at most ~120 characters,
# continuation lines indented by four spaces.
.wrap_words <- function(head, words, width = 119L) {
  lines <- character(); cur <- head
  for (w in words) {
    if (nchar(cur) + 1L + nchar(w) > width && nchar(cur) > nchar(head)) { lines <- c(lines, cur); cur <- paste0("    ", w) }
    else cur <- if (identical(cur, head)) paste0(cur, " ", w) else paste(cur, w)
  }
  c(lines, cur)
}

#' Write a model specification as a SuperMix syntax (.inp) file
#'
#' Writes the commands in the order and spelling that SuperMix's model-setup window uses, so the
#' file runs in SuperMix and in this package alike.
#' @param spec A model specification (from \code{read_inp}, \code{read_mum} or \code{smx_spec}).
#' @param path Output path, or \code{NULL} to return the lines.
#' @export
write_inp <- function(spec, path = NULL) {
  s <- spec; o <- s$options; L <- character()
  add <- function(...) L <<- c(L, paste0(...))
  add("Model=", .smx_models[[s$model]], ";")
  opt <- character()
  for (k in names(o)) opt <- c(opt, paste0(.opt_name(k), "=", o[[k]]))
  add("Options ", paste(opt, collapse = " "), ";")
  if (!is.null(s$link)) add("Link=", s$link, ";")
  if (!is.null(s$distribution)) add("Distribution=", s$distribution, ";")
  if (!is.null(s$dispersion)) add("Dispersion=", .fmtnum(s$dispersion), ";")
  if (!is.null(s$scale)) add("Scale=", s$scale, ";")
  if (!is.null(s$thrandom2)) add("ThRandom2=", if (isTRUE(s$thrandom2)) "yes" else "no", ";")
  if (!is.null(s$thrandom3)) add("ThRandom3=", if (isTRUE(s$thrandom3)) "yes" else "no", ";")
  L <- c(L, .wrap_words("Varnames= ", .q(s$varnames))); L[length(L)] <- paste0(L[length(L)], ";")
  # a semicolon would end the command early (SuperMix 2.1 writes it and its engine then stops)
  if (!is.null(s$title1)) add("Title1=", gsub(";", ",", s$title1), ";")
  if (!is.null(s$title2)) add("Title2=", gsub(";", ",", s$title2), ";")
  add("DataFile=", s$datafile, ";")
  w1 <- function(k, v) if (length(v)) add(k, "= ", paste(.q(v), collapse = " "), ";")
  w1("Level2ID", s$level2id); w1("Level3ID", s$level3id)
  w1("Dependent", s$dependent)
  if (length(s$categories)) add("Categories= ", paste(.fmtnum(s$categories), collapse = " "), ";")
  w1("Crosstab", s$crosstab); w1("MeansTable", s$meanstable)
  if (!is.null(s$dependent_miss)) add("Dependent_Miss=", .fmtnum(s$dependent_miss), ";")
  if (!is.null(s$global_miss)) add("Global_Miss=", .fmtnum(s$global_miss), ";")
  if (length(s$predictors)) { P <- .wrap_words("Predictors=", .q(s$predictors)); P[length(P)] <- paste0(P[length(P)], ";"); L <- c(L, P) }
  w1("L1Random", s$l1random); w1("L2Random", s$l2random); w1("L3Random", s$l3random)
  w1("Weight1", s$weight1); w1("Weight2", s$weight2); w1("Weight3", s$weight3)
  w1("Censor", s$censor); w1("NTrials", s$ntrials)
  if (!is.null(s$interactions)) add("Interactions= ", s$interactions, ";")
  if (length(s$fixstart)) add("FixStart= ", paste(.fmtnum(s$fixstart), collapse = " "), ";")
  if (length(s$errstart)) add("ErrStart= ", paste(.fmtnum(s$errstart), collapse = " "), ";")
  if (length(s$cov2start)) add("Cov2Start= ", paste(.fmtnum(s$cov2start), collapse = " "), ";")
  if (length(s$cov3start)) add("Cov3Start= ", paste(.fmtnum(s$cov3start), collapse = " "), ";")
  if (length(s$thresholdstart)) add("ThresholdStart= ", paste(.fmtnum(s$thresholdstart), collapse = " "), ";")
  pt <- function(x) switch(x, free = "Free", correlated = "Correlated", independent = "Independent",
    unidimensional = "Unidimensional", "user-defined" = "User-Defined", x)
  add("FixPatType=", pt(.or(s$fixpattype, "free")), ";")
  if (length(s[["fixpat"]])) add("FixPat= ", paste(.fmtnum(s[["fixpat"]]), collapse = " "), ";")
  if (length(s$l1random) && !is.null(s$cov1pattype)) add("Cov1PatType=", pt(s$cov1pattype), ";")
  if (length(s$l2random)) add("Cov2PatType=", pt(.or(s$cov2pattype, "correlated")), ";")
  if (length(s[["cov2pat"]])) add("Cov2Pat= ", paste(.fmtnum(s[["cov2pat"]]), collapse = " "), ";")
  if (length(s$l3random)) add("Cov3PatType=", pt(.or(s$cov3pattype, "correlated")), ";")
  if (length(s[["cov3pat"]])) add("Cov3Pat= ", paste(.fmtnum(s[["cov3pat"]]), collapse = " "), ";")
  w1("Offset", s$offset)
  if (!is.null(s$autocor)) add("AutoCor=", switch(s$autocor, none = "None", fixed = "Fixed", all = "All", s$autocor), ";")
  if (!is.null(s$errorform)) add("ErrorForm=", toupper(s$errorform), ";")
  w1("TimeVar", s$timevar)
  if (length(s$autostart)) add("AutoStart= ", paste(.fmtnum(s$autostart), collapse = " "), ";")
  if (length(s$transforms)) {
    add("TransformNames= ", paste(vapply(s$transforms, `[[`, "", "name"), collapse = " "), ";")
    for (tr in s$transforms) {
      add("Transf_Start= ", tr$name, ";")
      if (!is.null(tr$fix)) add("FixTransf= ", paste(.fmtnum(tr$fix), collapse = " "), ";")
      if (!is.null(tr$cov2)) add("Cov2Transf= ", paste(.fmtnum(tr$cov2), collapse = " "), ";")
      if (!is.null(tr$cov3)) add("Cov3Transf= ", paste(.fmtnum(tr$cov3), collapse = " "), ";")
      if (!is.null(tr$thresh)) add("ThreshTransf= ", paste(.fmtnum(tr$thresh), collapse = " "), ";")
      if (!is.null(tr$fixbythresh)) add("FixbyThresh= ", paste(.fmtnum(tr$fixbythresh), collapse = " "), ";")
      add("Transf_End= ", tr$name, ";")
    }
  }
  if (is.null(path)) return(L)
  writeLines(L, path, sep = "\r\n", useBytes = TRUE)
  invisible(path)
}

.opt_name <- function(k) switch(k, output = "Output", converge = "Converge", maxiter = "Maxiter", bayes = "Bayes",
  method = "Method", nquadpts = "NQuadPTS", modelterms = "ModelTerms", refcat = "RefCat", acm = "ACM",
  summary = "Summary", deviance = "Deviance", nfree = "NFree", k)

.or <- function(a, b) if (is.null(a)) b else a
