source("/tmp/dev.R")
dirs <- c(Sys.glob("/home/claude/supermix/run/mum/*"), Sys.glob("/home/claude/supermix/run/examples/m_*"), "/home/claude/supermix/run/b1")
for (wd in dirs) {
  inp <- Sys.glob(file.path(wd, "*.inp"))[1]; sp <- read_inp(inp)
  if (sp$model == "continuous" || length(sp$level3id)) next
  out <- sub("\\.inp$", ".out", inp); txt <- if (file.exists(out)) readLines(out, warn = FALSE) else ""
  dv <- grep("-2lnL", txt, value = TRUE); smx <- if (length(dv)) as.numeric(sub(".*=", "", tail(dv, 1))) else NA
  t0 <- Sys.time()
  fit <- tryCatch(smx_fit(sp, read_dat(sp, file.path(wd, basename(sp$datafile))), threads = 4), error = function(e) conditionMessage(e))
  el <- as.numeric(Sys.time() - t0, units = "secs")
  if (is.character(fit)) cat(sprintf("%-26s %-8s ERROR %s\n", basename(wd), sp$model, fit))
  else cat(sprintf("%-26s %-8s smx %12.5f  ours %12.5f  diff %9.5f  it %d  %.1fs\n", basename(wd), sp$model, smx, -2 * fit$ll, -2 * fit$ll - smx, fit$iter, el))
}
