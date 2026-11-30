ex <- function(f) system.file("extdata", f, package = "rustmix")
smx_dev <- function(f) { x <- grep("-2lnL", readLines(ex(f)), value = TRUE); as.numeric(sub(".*=", "", tail(x, 1))) }

test_that("ordinal random-intercept model matches SuperMix 2.1 (NIMH schizophrenia data)", {
  sp <- read_inp(ex("SCHIZX1.inp")); fit <- smx_fit(sp, read_dat(sp, ex("SCHIZX1.dat")))
  expect_lt(abs(-2 * fit$ll - smx_dev("SCHIZX1.out")), 1e-5)
  expect_equal(round(fit$theta, 4), c(-5.8592, -2.8264, -0.7085, -0.0585, -0.7658, -1.2061, 3.7737))
  expect_equal(round(fit$se, 4), c(0.3318, 0.2900, 0.2750, 0.3137, 0.1308, 0.1527, 0.4651))
})

test_that("Poisson model with an exposure offset matches SuperMix 2.1 (ASPART data)", {
  sp <- read_inp(ex("aspart2.inp")); fit <- smx_fit(sp, read_dat(sp, ex("aspart2.dat")))
  expect_lt(abs(-2 * fit$ll - smx_dev("aspart2.out")), 1e-4)
})

test_that("nominal model matches SuperMix 2.1 (San Diego housing data)", {
  sp <- read_mum(ex("sdhouse.mum")); fit <- smx_fit(sp)
  expect_lt(abs(-2 * fit$ll - smx_dev("sdhouse.out")), 2e-4)
})

test_that("autocorrelated errors (stationary AR(1) and MA(1)) match SuperMix 2.1 (Reisby data)", {
  smx_out <- function(f) { x <- readLines(ex(f)); as.numeric(sub(".*= *", "", grep("-2 Log Likelihood", x, value = TRUE))) }
  sp <- read_inp(ex("reisby_ar1.inp")); f <- smx_fit(sp, read_dat(sp, ex("reisby_ar.dat")))
  expect_lt(abs(-2 * f$ll - smx_out("reisby_ar1.out")), 1e-3)
  expect_equal(unname(round(f$theta, 3)), round(c(22.46235, -2.32843, 1.87040, -0.01632, 3.90106, 0.33979, 1.27556, 15.48884, 0.37148), 3))
  expect_equal(unname(round(f$se, 3)), round(c(0.78692, 0.30288, 1.06009, 0.40807, 5.30698, 1.26397, 0.57996, 1.92501, 0.12212), 3))
  sp <- read_inp(ex("reisby_ma1.inp")); f <- smx_fit(sp, read_dat(sp, ex("reisby_ar.dat")))
  expect_lt(abs(-2 * f$ll - smx_out("reisby_ma1.out")), 1e-3)
  expect_equal(unname(round(f$theta, 3)), round(c(22.44610, -2.34082, 1.94367, -0.02587, 8.71195, -0.62977, 1.70639, 13.62226, -0.20435), 3))
  expect_equal(unname(round(f$se, 3)), round(c(0.78994, 0.30597, 1.06348, 0.41192, 3.53613, 1.03414, 0.50448, 1.35024, 0.08040), 3))
})

test_that("results files have SuperMix's layout and values (NIMH ordinal model)", {
  sp <- read_inp(ex("SCHIZX1.inp")); fit <- smx_fit(sp, read_dat(sp, ex("SCHIZX1.dat")))
  stem <- file.path(tempdir(), "SCHIZX1"); smx_write_results(fit, stem)
  for (x in c(".est", ".ba2", "_params.acm")) {
    a <- readChar(paste0(stem, x), 1e7, useBytes = TRUE); b <- readChar(ex(paste0("SCHIZX1", x)), 1e7, useBytes = TRUE)
    expect_identical(gsub("[0-9]", "9", a), gsub("[0-9]", "9", b))   # same layout, CR-LF included
    num <- function(s) as.numeric(regmatches(s, gregexpr("-?[0-9]+\\.[0-9]+(E[-+][0-9]+)?", s))[[1]])
    expect_lt(max(abs(num(a) - num(b)) / pmax(abs(num(b)), 1e-3)), 2e-4)   # SuperMix stops a little earlier
  }
})
