# Converts every example .mum to .inp + .dat (as SuperMix's setup window would) and runs SuperMix's engine.
for (f in list.files("/home/claude/rustmix/rustmix/R", full.names = TRUE)) source(f)
src <- "/home/claude/supermix/src"; run <- "/home/claude/supermix/run/mum"
mums <- Sys.glob(file.path(src, "*", "*", "*.[mM][uU][mM]"))
for (mum in mums) {
  tag <- if (grepl("cca1a4b3", mum)) "m" else "p"
  nm <- sub("\\.[mM][uU][mM]$", "", basename(mum)); wd <- file.path(run, paste(tag, basename(dirname(mum)), nm, sep = "_"))
  dir.create(wd, recursive = TRUE, showWarnings = FALSE)
  sp <- tryCatch(read_mum(mum), error = function(e) { cat("ERR", mum, conditionMessage(e), "\n"); NULL }); if (is.null(sp)) next
  sp$datafile <- paste0(nm, ".dat")
  write_inp(sp, file.path(wd, paste0(nm, ".inp"))); write_dat(sp, file.path(wd, paste0(nm, ".dat")))
  dat0 <- sub("\\.[mM][uU][mM]$", ".dat", mum)
  same <- if (file.exists(dat0)) identical(readLines(dat0, warn = FALSE), readLines(file.path(wd, paste0(nm, ".dat")), warn = FALSE)) else NA
  eng <- if (sp$model == "continuous") "mixregb" else "mixrega"
  rc <- system2("/home/claude/supermix/sm-batch.sh", c(eng, wd, paste0(nm, ".inp"), paste0(nm, ".out")), stdout = FALSE, stderr = FALSE)
  out <- file.path(wd, paste0(nm, ".out")); txt <- if (file.exists(out)) readLines(out, warn = FALSE) else ""
  dev <- grep("-2lnL|Deviance\\)", txt, value = TRUE); dev <- if (length(dev)) trimws(tail(dev, 1)) else "-"
  cat(sprintf("%-28s %-10s dat=%-5s rc=%d %s\n", basename(wd), sp$model, same, rc, dev))
}
