source("/tmp/dev.R")
dirs <- c(Sys.glob("/home/claude/supermix/run/mum/*"), Sys.glob("/home/claude/supermix/run/examples/p_Continuous*"))
for (wd in dirs) {
  inp <- Sys.glob(file.path(wd, "*.inp"))[1]; sp <- read_inp(inp)
  if (sp$model != "continuous" || !is.null(sp$autocor) && sp$autocor != "none") next
  out <- sub("\\.inp$", ".out", inp); txt <- if (file.exists(out)) readLines(out, warn = FALSE) else ""
  dv <- grep("Deviance\\)", txt, value = TRUE); smx <- if (length(dv)) as.numeric(sub(".*=", "", tail(dv, 1))) else NA
  t0 <- Sys.time()
  fit <- tryCatch(smx_fit(sp, read_dat(sp, file.path(wd, basename(sp$datafile)))), error = function(e) conditionMessage(e))
  el <- as.numeric(Sys.time() - t0, units = "secs")
  if (is.character(fit)) cat(sprintf("%-26s ERROR %s\n", basename(wd), fit))
  else cat(sprintf("%-26s smx %12.4f  ours %12.4f  diff %9.4f  it %d  %.1fs\n", basename(wd), smx, -2 * fit$ll, -2 * fit$ll - smx, fit$iter, el))
}
