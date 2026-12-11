# Characterization baseline for gl.bayescan, captured 2026-12-07 before the
# review (dartr-function-review, Phase A). It records what the function
# returns; it does not assert that the numbers are right. Agreement with an
# independent computation (BayeScan 2.3) is checked in the review report.
# Values re-captured 2026-12-07 after approved change 1 (analytic gradient
# and L-BFGS-B for beta), which moved beta to a lower value of the objective
# (11077.107431 against 11077.107486) and the values below by up to 0.0017.

# loci 1-300 of platypus.gl: 200 polymorphic, 3 populations, about 8 s
bayescan_fixture <- function() platypus.gl[, 1:300]

test_that("gl.bayescan baseline on platypus.gl loci 1-300", {
  skip_on_cran()
  x <- bayescan_fixture()
  res <- gl.bayescan(x, plot.display = FALSE, verbose = 0)

  expect_named(res, c("results", "fst.pop", "design", "plot"))
  expect_s3_class(res$plot, "ggplot")
  r <- res$results
  expect_equal(nrow(r), nLoc(x))
  expect_identical(r$locus, locNames(x))
  expect_named(r, c("locus", "prob", "log10.PO", "q.value", "alpha", "fst",
                    "selection"))
  expect_equal(sum(is.na(r$prob)), 100)
  expect_equal(as.vector(table(r$selection)), c(200, 0, 0))

  expect_equal(res$fst.pop$population,
               c("SEVERN_ABOVE", "SEVERN_BELOW", "TENTERFIELD"))
  expect_equal(res$fst.pop$beta, c(-2.37166, -2.04556, -2.55125),
               tolerance = 1e-4)
  expect_equal(res$fst.pop$fst, c(0.08536, 0.1145, 0.07234),
               tolerance = 1e-4)

  top <- order(-r$prob)[1:3]
  expect_equal(top, c(205, 88, 73))
  expect_equal(r$prob[top], c(0.355303, 0.207549, 0.200005),
               tolerance = 1e-5)
  expect_equal(r$q.value[top], c(0.644697, 0.718574, 0.745714),
               tolerance = 1e-5)
  expect_equal(r$alpha[top], c(0.456647, 0.207794, 0.217239),
               tolerance = 1e-5)
  expect_equal(r$fst[top], c(0.157666, 0.119054, 0.121764),
               tolerance = 1e-5)
  expect_equal(r$log10.PO[top], c(-0.258757, -0.581852, -0.602046),
               tolerance = 1e-5)
  expect_equal(sum(r$prob, na.rm = TRUE), 18.36243, tolerance = 1e-5)
  # design check (F12): 3 populations of 17-41 animals have no floor
  expect_equal(res$design$min.q, 8.53251e-10, tolerance = 1e-3)
})

test_that("gl.bayescan warns when no locus can reach q.threshold (F12)", {
  skip_on_cran()
  x2 <- gl.keep.pop(platypus.gl[, 1:300],
                    pop.list = c("SEVERN_ABOVE", "SEVERN_BELOW"), verbose = 0)
  keep <- c(which(pop(x2) == "SEVERN_ABOVE")[1:4],
            which(pop(x2) == "SEVERN_BELOW")[1:4])
  x4 <- x2[keep, ]
  expect_output(res <- gl.bayescan(x4, plot.display = FALSE, verbose = 1),
                "no locus can reach a q-value of 0.05")
  expect_equal(res$design$min.q, 0.528788, tolerance = 1e-4)
  expect_true(all(res$results$selection == "neutral", na.rm = TRUE))
  # the check is silent when the floor is below the threshold
  expect_no_match(capture.output(gl.bayescan(x4, q.threshold = 0.6,
                                             plot.display = FALSE,
                                             verbose = 1)),
                  "no locus can reach")
})

test_that("gl.bayescan leaves the random number stream untouched", {
  skip_on_cran()
  x <- bayescan_fixture()
  set.seed(42)
  before <- .Random.seed
  res <- gl.bayescan(x, plot.display = FALSE, verbose = 0)
  expect_identical(.Random.seed, before)
})

test_that("gl.bayescan is silent at verbose = 0", {
  skip_on_cran()
  out <- capture.output(res <- gl.bayescan(bayescan_fixture(), verbose = 0))
  expect_length(out, 0)
})

test_that("gl.bayescan gives the same result on a file-backed object", {
  skip_on_cran()
  x <- bayescan_fixture()
  f <- suppressWarnings(gl.gen2fbm(x, verbose = 0))
  a <- gl.bayescan(x, plot.display = FALSE, verbose = 0)
  b <- gl.bayescan(f, plot.display = FALSE, verbose = 0)
  expect_equal(b$results, a$results)
  expect_equal(b$fst.pop, a$fst.pop)
})

test_that("gl.bayescan rejects bad input before doing any work", {
  x <- platypus.gl[, 1:20]
  expect_error(gl.bayescan(testset.gs, verbose = 0))
  expect_error(gl.bayescan(gl.keep.pop(x, pop.list = "TENTERFIELD",
                                       verbose = 0), verbose = 0),
               "at least two")
  expect_error(gl.bayescan(x, prior.odds = 0, verbose = 0), "prior.odds")
  expect_error(gl.bayescan(x, q.threshold = 1, verbose = 0), "q.threshold")
  expect_error(gl.bayescan(x, n.fit = 0.5, verbose = 0), "n.fit")
  expect_error(gl.bayescan(x, plot.colors = "red", verbose = 0),
               "plot.colors")
  # a polyploid object stops with a clear message (F11)
  set.seed(1)
  m4 <- matrix(sample(0:4, 40 * 50, TRUE), 40)
  x4 <- new("genlight", m4, ploidy = 4)
  pop(x4) <- rep(c("A", "B"), each = 20)
  expect_error(suppressWarnings(gl.bayescan(x4, verbose = 0)), "diploid")
})
