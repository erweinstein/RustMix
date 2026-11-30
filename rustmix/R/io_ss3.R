# Reading and writing SuperMix's .ss3 spreadsheet files.
#
# Layout (worked out from the example files that ship with SuperMix): a 20-byte header (4-byte
# tag, u16, u16 25, u32 14, u32 number of columns, u32 number of rows), then a stream of records,
# each a u16 type and a u16 total length (header included), all little-endian:
#   0x37 number   u16 0, u32 column (1-based), u32 row (1-based), f64 value
#   0x38 text     u16 0, u32 column, u32 row (row 0 holds the column name as "(A)_Name"), text, NUL
#   0x5b, 0x60    column display settings (width, number format); column 0 is the whole sheet
# Empty cells have no record.

#' Read a SuperMix spreadsheet (.ss3) file
#'
#' @param path Path to the .ss3 file.
#' @return A data frame, one column per spreadsheet column (numeric unless a column holds text).
#'   Empty cells are \code{NA}.
#' @export
read_ss3 <- function(path) {
  con <- file(path, "rb"); on.exit(close(con))
  b <- readBin(con, "raw", file.info(path)$size)
  if (length(b) < 20) stop("not a SuperMix .ss3 file: ", path)
  bi <- as.integer(b)
  u16 <- function(i) bi[i] + 256L * bi[i + 1L]
  u32 <- function(i) u16(i) + 65536 * u16(i + 2L)
  n <- length(b); cap <- n %/% 4L; off <- integer(cap); typ <- integer(cap); len <- integer(cap); k <- 0L; i <- 21L
  while (i + 3L <= n) {   # walk the record stream (lengths vary), then decode by type all at once
    l <- bi[i + 2L] + 256L * bi[i + 3L]
    if (l < 4L || i + l - 1L > n) stop(sprintf("corrupt .ss3 record at byte %d of %s", i - 1L, path))
    k <- k + 1L; off[k] <- i; typ[k] <- bi[i] + 256L * bi[i + 1L]; len[k] <- l; i <- i + l
  }
  off <- off[seq_len(k)]; typ <- typ[seq_len(k)]; len <- len[seq_len(k)]
  o <- off[typ == 0x37L]
  num_c <- u32(o + 6L); num_r <- u32(o + 10L)
  num_v <- if (length(o)) readBin(b[rep(o + 14L, each = 8L) + 0:7], "double", length(o), 8L, endian = "little") else numeric()
  o <- off[typ == 0x38L]; l8 <- len[typ == 0x38L]
  cc <- u32(o + 6L); rr <- u32(o + 10L)
  ss <- vapply(seq_along(o), function(j) { s <- b[(o[j] + 14L):(o[j] + l8[j] - 1L)]; z <- which(s == as.raw(0))
    if (length(z)) s <- s[seq_len(z[1] - 1L)]; iconv(rawToChar(s), "latin1", "UTF-8") }, "")
  nm <- character(); h <- rr == 0; nm[cc[h]] <- sub("^\\([A-Z]+\\)_", "", ss[h])
  txt_r <- rr[!h]; txt_c <- cc[!h]; txt_v <- ss[!h]
  nc <- max(c(0L, num_c, txt_c, length(nm))); nr <- max(c(0L, num_r, txt_r))
  out <- vector("list", nc)
  for (k in seq_len(nc)) {
    v <- rep(NA_real_, nr); s <- num_c == k; v[num_r[s]] <- num_v[s]
    ts <- txt_c == k
    if (any(ts)) { v <- as.character(v); v[txt_r[ts]] <- txt_v[ts] }
    out[[k]] <- v
  }
  nms <- if (length(nm) < nc) c(nm, rep(NA, nc - length(nm))) else nm
  nms[is.na(nms) | !nzchar(nms)] <- paste0("V", which(is.na(nms) | !nzchar(nms)))
  names(out) <- nms
  as.data.frame(out, check.names = FALSE, stringsAsFactors = FALSE)
}

.col_letters <- function(k) {
  s <- character(length(k))
  for (j in seq_along(k)) { x <- k[j]; r <- ""; while (x > 0) { m <- (x - 1) %% 26; r <- paste0(LETTERS[m + 1], r); x <- (x - 1) %/% 26 }; s[j] <- r }
  s
}

#' Write a data frame as a SuperMix spreadsheet (.ss3) file
#'
#' Writes the cell records SuperMix reads (numbers, text, column names). Display settings are
#' left at SuperMix's defaults.
#' @param data A data frame of numeric (or character) columns.
#' @param path Output path.
#' @export
write_ss3 <- function(data, path) {
  nc <- ncol(data); nr <- nrow(data)
  w16 <- function(x) writeBin(as.integer(x), raw(), size = 2L, endian = "little")
  w32 <- function(x) { x <- as.numeric(x); c(w16(x %% 65536), w16(x %/% 65536)) }
  rec <- function(type, payload) c(w16(type), w16(length(payload) + 4L), payload)
  parts <- list(as.raw(c(0x00, 0x04, 0x00, 0x00)), w16(0), w16(25), w32(14), w32(nc), w32(nr))
  for (k in seq_len(nc)) {
    s <- charToRaw(iconv(paste0("(", .col_letters(k), ")_", names(data)[k]), "UTF-8", "latin1"))
    parts[[length(parts) + 1L]] <- rec(0x38, c(w16(0), w32(k), w32(0), s, as.raw(0)))
  }
  for (r in seq_len(nr)) for (k in seq_len(nc)) {
    v <- data[[k]][r]
    if (is.na(v)) next
    if (is.numeric(v)) parts[[length(parts) + 1L]] <- rec(0x37, c(w16(0), w32(k), w32(r), writeBin(as.double(v), raw(), 8L, endian = "little")))
    else parts[[length(parts) + 1L]] <- rec(0x38, c(w16(0), w32(k), w32(r), charToRaw(iconv(as.character(v), "UTF-8", "latin1")), as.raw(0)))
  }
  writeBin(do.call(c, parts), path)
  invisible(path)
}
