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
