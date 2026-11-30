for (f in list.files("/home/claude/rustmix/rustmix/R", full.names = TRUE)) source(f)
src <- "/home/claude/supermix/src"
inps <- Sys.glob(file.path(src, "*", "*", "*.inp"))
for (inp in inps) {
  mum <- sub("\\.inp$", ".mum", inp); if (!file.exists(mum)) { cat("SKIP", basename(inp), "\n"); next }
  sp <- read_mum(mum)
  a <- write_inp(sp); b <- gsub("\r", "", readLines(inp, warn = FALSE))
  norm <- function(x) { x <- sub("^(DataFile=).*\\\\", "\\1", x); x <- trimws(gsub("[[:space:]]+", " ", x)); x[nzchar(x)] }
  a <- norm(a); b <- norm(b)
  if (identical(a, b)) cat("OK  ", basename(inp), "\n") else { cat("DIFF", basename(inp), "\n"); print(setdiff(a, b)); print(setdiff(b, a)) }
}
