# Writes src/Makevars (src/Makevars.win on Windows).
#
# With a Rust toolchain (cargo and rustc >= the minimum supported version), the
# package is built with its compiled core in Rust; without one, or when the
# environment variable RUSTMIX_NO_RUST is set, it is built without it and every
# computation uses the package's pure-R code, which gives the same results.
# (CRAN policy: the cargo and rustc versions are reported here.)

msrv <- "1.84.0"
is_windows <- .Platform[["OS.type"]] == "windows"
mv_in <- if (is_windows) "src/Makevars.win.in" else "src/Makevars.in"
mv_norust <- if (is_windows) "src/Makevars.win.norust" else "src/Makevars.norust"
mv_out <- if (is_windows) "src/Makevars.win" else "src/Makevars"
if (file.exists(mv_out)) invisible(file.remove(mv_out))

find_tool <- function(tool) {
  p <- Sys.which(tool)
  if (nzchar(p)) return(unname(p))
  home <- Sys.getenv("HOME")
  cand <- file.path(home, ".cargo", "bin", paste0(tool, if (is_windows) ".exe" else ""))
  if (nzchar(home) && file.exists(cand)) cand else ""
}
tool_version <- function(path) {
  v <- tryCatch(system2(path, "--version", stdout = TRUE, stderr = TRUE), error = function(e) character(0))
  if (!length(v)) return(NA_character_)
  m <- regmatches(v[1], regexpr("[0-9]+\\.[0-9]+\\.[0-9]+", v[1]))
  if (length(m)) m else NA_character_
}

why_not <- NULL
if (nzchar(Sys.getenv("RUSTMIX_NO_RUST"))) why_not <- "RUSTMIX_NO_RUST is set"
cargo <- find_tool("cargo"); rustc <- find_tool("rustc")
if (is.null(why_not) && (!nzchar(cargo) || !nzchar(rustc))) why_not <- "cargo/rustc were not found (see https://rustup.rs)"
if (is.null(why_not)) {
  cv <- tool_version(cargo); rv <- tool_version(rustc)
  message("Using cargo ", cv, " and rustc ", rv, ".")
  if (is.na(rv) || utils::compareVersion(rv, msrv) < 0) why_not <- paste0("rustc ", rv, " is older than the minimum, ", msrv)
}

if (!is.null(why_not)) {
  message("rustmix: building without the Rust core (", why_not, "); the pure-R code will be used.")
  file.copy(mv_norust, mv_out, overwrite = TRUE)
  quit(save = "no", status = 0)
}

is_not_cran <- nzchar(Sys.getenv("NOT_CRAN"))
is_debug <- nzchar(Sys.getenv("DEBUG"))
if (is_debug) is_not_cran <- TRUE
vendor_exists <- file.exists("src/rust/vendor.tar.xz")
cran_flags <- if (!is_not_cran && vendor_exists) "-j 2 --offline" else ""
profile <- if (is_debug) "" else "--release"
clean_targets <- if (is_debug) "" else "$(TARGET_DIR)"
is_wasm <- identical(R.version$platform, "wasm32-unknown-emscripten")
libdir <- paste(c(if (is_wasm) "wasm32-unknown-emscripten", if (is_debug) "debug" else "release"), collapse = "/")
target <- if (is_wasm) "--target=wasm32-unknown-emscripten" else ""
panic_exports <- if (is_wasm) "CARGO_PROFILE_DEV_PANIC=\"abort\" CARGO_PROFILE_RELEASE_PANIC=\"abort\" " else ""

txt <- readLines(mv_in)
txt <- gsub("@CRAN_FLAGS@", cran_flags, txt, fixed = TRUE)
txt <- gsub("@PROFILE@", profile, txt, fixed = TRUE)
txt <- gsub("@CLEAN_TARGET@", clean_targets, txt, fixed = TRUE)
txt <- gsub("@LIBDIR@", libdir, txt, fixed = TRUE)
txt <- gsub("@TARGET@", target, txt, fixed = TRUE)
txt <- gsub("@PANIC_EXPORTS@", panic_exports, txt, fixed = TRUE)
con <- file(mv_out, open = "wb"); writeLines(txt, con, sep = "\n"); close(con)
message("rustmix: building with the Rust core.")
