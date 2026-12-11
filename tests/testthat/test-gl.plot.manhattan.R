# Small genlight with known chromosomes and positions: chromosome labels
# chosen so that text order (1, 10, 2, X1) differs from natural order
# (1, 2, 10, X1)
manhattan_gl <- function() {
  x <- platypus.gl[, 1:8]
  x@other$loc.metrics <- platypus.gl@other$loc.metrics[1:8, ]
  x$chromosome <- factor(c("1", "1", "10", "10", "2", "2", "X1", "X1"))
  x$position <- c(100L, 500L, 50L, 300L, 200L, 400L, 10L, 20L)
  x
}

manhattan_plot <- function(...) {
  gl.plot.manhattan(..., plot.display = FALSE, verbose = 0)
}

test_that("returns a ggplot whose data has -log10 heights and genome positions", {
  x <- manhattan_gl()
  v <- c(0.5, 0.01, 1, 0.2, 0.04, 0.3, 0.9, 0.06)
  p <- manhattan_plot(x, values = v)
  expect_s3_class(p, "ggplot")
  d <- p$data
  expect_equal(nrow(d), 8)
  expect_equal(levels(d$chromosome), c("1", "2", "10", "X1"))
  # chromosome 2 starts at the last position of chromosome 1 (500), 10 at
  # 500 + 400, X1 at 500 + 400 + 300
  ref <- c(`1` = 0, `2` = 500, `10` = 900, X1 = 1200)
  expect_equal(d$genome.position,
               d$position + unname(ref[as.character(d$chromosome)]))
  expect_equal(d$y, -log10(d$value))
  expect_equal(d$value, v[match(d$locus, locNames(x))])
  expect_equal(d$beyond.threshold, d$value <= 0.05)
})

test_that("chr.order sets the order and drops chromosomes not listed", {
  x <- manhattan_gl()
  v <- seq(0.1, 0.8, by = 0.1)
  p <- manhattan_plot(x, values = v, chr.order = c("X1", "1"))
  expect_equal(levels(p$data$chromosome), c("X1", "1"))
  expect_equal(nrow(p$data), 4)
  expect_equal(p$data$genome.position[p$data$chromosome == "1"],
               c(100, 500) + 20)
  expect_error(manhattan_plot(x, values = v, chr.order = c("1", "Y")),
               "chr.order")
})

test_that("zero values are drawn at the smallest non-zero value with a warning", {
  x <- manhattan_gl()
  v <- c(0, 0.01, 1, 0.2, 0.04, 0.3, 0.9, 0.06)
  p <- manhattan_plot(x, values = v)
  expect_equal(p$data$y[p$data$value == 0], -log10(0.01))
  expect_true(all(is.finite(p$data$y)))
  out <- capture.output(
    gl.plot.manhattan(x, values = v, plot.display = FALSE, verbose = 1))
  expect_true(any(grepl("1 loci with a value of 0", out)))
})

test_that("loci without chromosome, position or value are not drawn", {
  x <- manhattan_gl()
  x$position[2] <- 0L
  v <- c(0.5, 0.01, NA, 0.2, 0.04, 0.3, 0.9, 0.06)
  p <- manhattan_plot(x, values = v)
  expect_equal(nrow(p$data), 6)
  expect_false(any(locNames(x)[2:3] %in% p$data$locus))
})

test_that("log.values = FALSE draws values as they are", {
  x <- manhattan_gl()
  v <- c(0.5, 2, 1, 0.2, 3, 0.3, 0.9, 0.06)
  p <- manhattan_plot(x, values = v, log.values = FALSE, threshold = 1)
  expect_equal(p$data$y, p$data$value)
  expect_equal(p$data$beyond.threshold, p$data$value >= 1)
  p <- manhattan_plot(x, values = v, log.values = FALSE, threshold = NULL)
  expect_false(any(p$data$beyond.threshold))
})

test_that("one dashed line per threshold, on the -log10 scale", {
  x <- manhattan_gl()
  v <- seq(0.1, 0.8, by = 0.1)
  p <- manhattan_plot(x, values = v, threshold = c(0.05, 1e-3))
  hl <- Filter(function(l) inherits(l$geom, "GeomHline"), p$layers)
  expect_length(hl, 1)
  expect_equal(sort(hl[[1]]$data$yintercept), -log10(c(0.05, 1e-3)))
  p <- manhattan_plot(x, values = v, threshold = NULL)
  expect_length(Filter(function(l) inherits(l$geom, "GeomHline"),
                       p$layers), 0)
})

test_that("invalid input stops with a message naming the argument", {
  x <- manhattan_gl()
  expect_error(manhattan_plot(x, values = 1:3 / 10), "one value per locus")
  expect_error(manhattan_plot(x, values = rep(2, 8)), "log.values = FALSE")
  expect_error(manhattan_plot(x, values = rep(0.5, 8), threshold = 0),
               "threshold")
  expect_error(manhattan_plot(x, values = rep(0, 8)), "all values are 0")
  y <- platypus.gl[, 1:8]
  expect_error(manhattan_plot(y, values = rep(0.5, 8)),
               "chromosome name and a position")
})

test_that("input is not modified, verbose = 0 prints nothing and no file is written", {
  x <- manhattan_gl()
  x0 <- x
  v <- seq(0.1, 0.8, by = 0.1)
  before <- list.files(tempdir())
  out <- capture.output(
    p <- gl.plot.manhattan(x, values = v, verbose = 0))
  expect_length(out, 0)
  expect_identical(x, x0)
  expect_setequal(list.files(tempdir()), before)
})

test_that("positions within tags (SnpPosition) trigger a warning", {
  x <- manhattan_gl()
  v <- seq(0.1, 0.8, by = 0.1)
  out <- capture.output(
    gl.plot.manhattan(x, values = v, plot.display = FALSE, verbose = 1))
  expect_false(any(grepl("SnpPosition", out)))
  x$position <- as.integer(x$other$loc.metrics$SnpPosition)
  out <- capture.output(
    gl.plot.manhattan(x, values = v, plot.display = FALSE, verbose = 1))
  expect_true(any(grepl("SnpPosition", out)))
})

test_that("characterization on platypus.gl with OutFLANK p-values", {
  x <- gl.keep.pop(platypus.gl, pop.list = c("SEVERN_ABOVE", "SEVERN_BELOW"),
                   verbose = 0)
  x <- gl.filter.callrate(x, threshold = 1, verbose = 0)
  x$chromosome <- x$other$loc.metrics$Chrom_Platypus_Chrom_NCBIv1
  x$position <- x$other$loc.metrics$ChromPos_Platypus_Chrom_NCBIv1
  res <- gl.outflank(x, plot = FALSE, verbose = 0)
  p <- manhattan_plot(x, values = res$outflank$results$pvaluesRightTail)
  d <- p$data
  expect_equal(nLoc(x), 694)
  expect_equal(nrow(d), 286)
  expect_equal(nlevels(d$chromosome), 31)
  expect_equal(levels(d$chromosome)[1], "NC_041728.1_chromosome_1")
  expect_equal(sum(d$beyond.threshold), 16)
})
