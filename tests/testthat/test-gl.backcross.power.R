test_that("gl.backcross.power scores the ancestry index and finds a floor", {
  # two populations fixed for opposite alleles at 60 loci: a perfectly
  # diagnostic panel, so the index is 0 for the recurrent and 1 for the donor
  n <- 40
  L <- 60
  m <- rbind(matrix(2L, n, L),    # donor: alt/alt everywhere
             matrix(0L, n, L))    # recurrent: ref/ref everywhere
  g <- new("genlight", m, ind.names = paste0("i", seq_len(2 * n)),
           pop = rep(c("DON", "REC"), each = n))
  set.seed(1)
  out <- gl.backcross.power(g, parent.pops = c("DON", "REC"), n.sim = 300,
                            generations = 5, diagnostic.threshold = 0.9,
                            sim.missing = FALSE, plot.display = FALSE,
                            verbose = 0)
  expect_equal(out$settings$n.loci, L)
  # pure recurrent individuals all score 0, so the band and threshold are 0
  expect_equal(unname(out$band), c(0, 0))
  expect_equal(out$threshold, 0)
  # F1 is half donor ancestry, each backcross halves it again
  expect_equal(out$power$median[out$power$class == "F1"], 0.5,
               tolerance = 0.05)
  expect_equal(out$power$median[out$power$class == "BC1"], 0.25,
               tolerance = 0.05)
  # the ancestry index decreases monotonically with backcross generation
  expect_true(all(diff(out$power$median) < 0))
  # every class carries some donor ancestry above the (zero) pure band
  expect_true(!is.na(out$floor))
  expect_equal(out$power$p_detect[out$power$class == "F1"], 1)
  expect_s3_class(out$plot, "ggplot")
})

test_that("gl.backcross.power validates its arguments", {
  g <- new("genlight", rbind(matrix(2L, 5, 10), matrix(0L, 5, 10)),
           pop = rep(c("A", "B"), each = 5))
  # a population not in x
  expect_error(gl.backcross.power(g, parent.pops = c("A", "Z"), verbose = 0),
               "not found in x")
  # the two parents must differ
  expect_error(gl.backcross.power(g, parent.pops = c("A", "A"), verbose = 0),
               "two different populations")
  # undifferentiated parents leave no diagnostic loci
  g0 <- new("genlight", matrix(2L, 10, 10),
            pop = rep(c("A", "B"), each = 5))
  expect_error(gl.backcross.power(g0, parent.pops = c("A", "B"), verbose = 0),
               "fewer than two loci")
})
