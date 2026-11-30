ex <- function(f) system.file("extdata", f, package = "rustmix")

test_that("SuperMix spreadsheets are read and written", {
  d <- read_ss3(ex("SDHOUSE.ss3"))
  expect_equal(dim(d), c(1448L, 12L))
  expect_equal(names(d)[1:3], c("ID", "HOUSING", "SECTION8"))
  f <- tempfile(fileext = ".ss3"); write_ss3(d[1:50, ], f)
  expect_equal(read_ss3(f), d[1:50, ], ignore_attr = TRUE)
})

test_that("a model setup (.mum) gives the syntax SuperMix's setup window writes", {
  sp <- read_mum(ex("sdhouse.mum"))
  a <- write_inp(sp); b <- gsub("\r", "", readLines(ex("sdhouse.inp")))
  norm <- function(x) { x <- sub("^(DataFile=).*\\\\", "\\1", x); x <- trimws(gsub("[[:space:]]+", " ", x)); x[nzchar(x)] }
  expect_identical(norm(a), norm(b))
})

test_that("syntax files round-trip", {
  sp <- read_inp(ex("SCHIZX1.inp"))
  expect_equal(sp$model, "ordinal"); expect_equal(sp$categories, 1:4)
  sp2 <- read_inp(text = write_inp(sp))
  expect_equal(sp2[setdiff(names(sp2), "unknown")], sp[setdiff(names(sp), "unknown")], ignore_attr = TRUE)
})
