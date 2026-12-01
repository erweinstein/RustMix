# Golden values for rustmix-core's tests, from the installed R package rustmix (read-only: this
# script only loads the package). Run from the repository root:
#   Rscript core/tests/golden/dump_golden.R
library(rustmix)
out <- "core/tests/golden"
dump <- function(key, fit) {
  con <- file(file.path(out, paste0(key, ".txt")), "w")
  writeLines(sprintf("ll %.10f", fit$ll), con)
  writeLines(sprintf("iter %d", fit$iter), con)
  writeLines(sprintf("theta %s", paste(sprintf("%.10g", fit$theta), collapse = " ")), con)
  writeLines(sprintf("se %s", paste(sprintf("%.10g", fit$se), collapse = " ")), con)
  close(con)
  cat(sprintf("%-24s -2lnL %.6f\n", key, -2 * fit$ll))
}
ext <- system.file("extdata", package = "rustmix")
for (nm in c("SCHIZX1", "aspart2", "reisby_ar1", "reisby_ma1", "tvb1")) {
  sp <- read_inp(file.path(ext, paste0(nm, ".inp")))
  dat <- read_dat(sp, file.path(ext, sp$datafile))
  dump(paste0("inp_", nm), smx_fit(sp, dat))
}
mums <- c("examples/manual/Continuous/REISBY1.mum", "examples/manual/Continuous/REISBY2.mum", "examples/manual/Continuous/REISBY4.mum",
          "examples/manual/Continuous/TVSFP2.mum", "examples/manual/Count/nesarc_poi2.mum", "examples/manual/Binary/TVBS.mum",
          "examples/manual/Ordinal/SCHIZX2.mum", "examples/primer/Nominal/sdhouse.mum", "examples/manual/Continuous/cbctot.mum")
for (m in mums) {
  r <- tryCatch({ sp <- read_mum(m); dump(paste0("mum_", sub("\\.mum$", "", basename(m))), smx_fit(sp)) }, error = function(e) cat(m, "ERROR", conditionMessage(e), "\n"))
}
