#' @name gl.plot.manhattan
#' @title Manhattan plot of a per-locus statistic along the genome
#' @family selection
#'
#' @description
#' Draws a Manhattan plot: one point per locus, placed by chromosome and
#' position along the genome, with height given by a per-locus statistic,
#' by default -log10 of a p-value or q-value from an outlier scan such as
#' \code{\link{gl.outflank}} or \code{\link{gl.run.bayescan}}.
#'
#' @details
#' Chromosome names are taken from \code{x@chromosome} and positions from
#' \code{x@position}. Packaged datasets ship with \code{x@chromosome} empty
#' and with \code{x@position} holding the position of the SNP within its
#' sequence tag, so fill both slots from the locus metrics first (see the
#' examples). A locus with a missing chromosome, a missing or zero position,
#' or a missing value is not drawn.
#'
#' \code{values} holds one number per locus, in the order of the loci in
#' \code{x}. \code{gl.outflank} and \code{gl.run.bayescan} return their
#' per-locus results in that order, so a column of their results can be
#' passed as it is.
#'
#' With \code{log.values = TRUE}, \code{values} must lie between 0 and 1 and
#' are drawn as -log10(value). A value of 0 (BayeScan reports q = 0 when the
#' posterior probability of selection is 1) has no finite -log10; it is
#' drawn at the smallest non-zero value, and the number of such loci is
#' reported. With \code{log.values = FALSE}, \code{values} are drawn as they
#' are, for statistics such as Fst.
#'
#' One dashed line is drawn per \code{threshold}, on the scale of
#' \code{values}. Loci at or beyond the least strict threshold are drawn
#' larger: with \code{log.values = TRUE}, loci with a value at or below the
#' largest threshold; with \code{log.values = FALSE}, loci with a value at
#' or above the smallest threshold. Use the same threshold as the outlier
#' call (for example \code{q.threshold} of \code{gl.run.bayescan}) so that
#' the plot shows the loci that were called.
#'
#' Heights and the threshold line can be compared across chromosomes only
#' when \code{values} come from one analysis of the whole genome. An outlier
#' scan run separately on each chromosome gives each chromosome its own
#' estimates (with BayeScan, its own beta and its own list of q-values), so
#' a peak on one chromosome cannot be compared with a peak on another, and
#' one threshold does not apply to all of them.
#'
#' For BayeScan results, -log10(q-value) is a poor height. The q-value of a
#' locus depends on every other locus in the run, it cannot fall below a
#' floor set by the sample sizes, and it is 0 for every locus with a
#' posterior probability of selection of 1. The evidence for each locus on
#' its own is log10.PO, the log10 of the posterior odds for the model with
#' selection. \code{gl.bayescan} computes it exactly, so it is always
#' finite: plot it with \code{log.values = FALSE}, and set the threshold to
#' the smallest log10.PO among the loci called, so that the loci drawn
#' larger are the loci with a q-value at or below \code{q.threshold}:
#' \preformatted{
#' res <- gl.bayescan(x, q.threshold = 0.05)
#' called <- res$results$q.value <= 0.05
#' gl.plot.manhattan(x, values = res$results$log10.PO, log.values = FALSE,
#'                   threshold = min(res$results$log10.PO[called],
#'                                   na.rm = TRUE))
#' }
#' When no locus is called there is no such value; give a fixed threshold
#' or NULL instead. \code{gl.run.bayescan} reports a log10.PO of 1000 when
#' the posterior probability is 1, which flattens every other locus, so
#' plot its q.value with \code{log.values = TRUE} instead.
#'
#' log10.PO is high for loci under balancing selection (alpha below 0) as
#' well as for loci under diversifying selection (alpha above 0). To draw
#' only the latter, set the others to NA, which is not drawn:
#' \code{values = ifelse(res$results$alpha > 0, res$results$log10.PO, NA)}.
#'
#' Chromosomes are ordered by the text before their first digit, then by
#' that number (1, 2, ..., 10, ..., X1, X2), unless \code{chr.order} gives
#' the order. Each chromosome spans from 0 to the position of its last
#' drawn locus, and the chromosome colours cycle through
#' \code{plot.colors}.
#'
#' @param x Name of the genlight object, with chromosome names in
#'   \code{@chromosome} and positions in \code{@position} [required].
#' @param values Numeric vector with one value per locus of \code{x}, in the
#'   same order, e.g. p-values or q-values [required].
#' @param log.values If TRUE, \code{values} are p-values or q-values and are
#'   drawn as -log10(value); if FALSE, they are drawn as they are
#'   [default TRUE].
#' @param threshold Numeric vector of thresholds on the scale of
#'   \code{values}, one dashed line each; NULL draws no line
#'   [default 0.05].
#' @param chr.order Character vector of chromosome names in the order they
#'   are drawn; loci on chromosomes not listed are not drawn. If NULL, all
#'   chromosomes are drawn in natural order [default NULL].
#' @param plot.title Title of the plot [default NULL].
#' @param plot.theme User specified theme [default theme_dartR()].
#' @param plot.colors Vector of colours, recycled along the chromosomes
#'   [default c("#2C7FB8", "#A6BDDB")].
#' @param plot.display If TRUE, the plot is displayed in the plot window;
#'   set to FALSE when \code{verbose = 0} [default TRUE].
#' @param plot.dir Directory to save the plot RDS file [default as
#'   specified by the global working directory or tempdir()].
#' @param plot.file Filename (minus extension) for the RDS plot file
#'   [Required for plot save].
#' @param verbose Verbosity: 0, silent or fatal errors; 1, begin and end; 2,
#'   brief progress messages; 3, progress and results summary; 5, full
#'   report [default 2, unless specified using gl.set.verbosity].
#'
#' @return The ggplot object, invisibly. Its \code{data} element holds one
#'   row per drawn locus: locus, chromosome, position, value (as given),
#'   genome.position (position along the concatenated chromosomes), y (the
#'   height drawn) and beyond.threshold (TRUE for loci drawn larger).
#'
#' @author Author(s): Luis Mijangos. Custodian: Luis Mijangos -- Post to
#'   \url{https://groups.google.com/d/forum/dartr}
#'
#' @examples
#' # OutFLANK scan between platypus sampled above and below a dam on the
#' # Severn River
#' x <- gl.keep.pop(platypus.gl, pop.list = c("SEVERN_ABOVE",
#'                                            "SEVERN_BELOW"))
#' # gl.outflank needs calls in both populations at every locus
#' x <- gl.filter.callrate(x, threshold = 1)
#' x$chromosome <- x$other$loc.metrics$Chrom_Platypus_Chrom_NCBIv1
#' x$position <- x$other$loc.metrics$ChromPos_Platypus_Chrom_NCBIv1
#' res <- gl.outflank(x, plot = FALSE)
#' gl.plot.manhattan(x, values = res$outflank$results$pvaluesRightTail)
#' # Fst of each locus, drawn as it is
#' gl.plot.manhattan(x, values = res$outflank$results$FST,
#'                   log.values = FALSE, threshold = NULL)
#'
#' @seealso \code{\link{gl.outflank}}, \code{\link{gl.run.bayescan}},
#'   \code{\link[dartR.base]{gl.plot.snp.density}}
#'
#' @export

gl.plot.manhattan <- function(x,
                              values,
                              log.values = TRUE,
                              threshold = 0.05,
                              chr.order = NULL,
                              plot.title = NULL,
                              plot.theme = theme_dartR(),
                              plot.colors = c("#2C7FB8", "#A6BDDB"),
                              plot.display = TRUE,
                              plot.dir = NULL,
                              plot.file = NULL,
                              verbose = NULL) {
  # SET VERBOSITY
  verbose <- gl.check.verbosity(verbose)
  if (verbose == 0) plot.display <- FALSE

  # SET WORKING DIRECTORY
  plot.dir <- gl.check.wd(plot.dir, verbose = 0)

  # FLAG SCRIPT START
  funname <- match.call()[[1]]
  funname <- utils.flag.start(func = funname, verbose = verbose)

  # CHECK DATATYPE
  datatype <- utils.check.datatype(x, verbose = verbose)

  # FUNCTION SPECIFIC ERROR CHECKING
  if (!is.numeric(values) || length(values) != nLoc(x)) {
    stop(error("Fatal Error: values must be a numeric vector with one",
               "value per locus; x has", nLoc(x), "loci and values has",
               length(values), "elements.\n"))
  }
  if (log.values && any(values < 0 | values > 1, na.rm = TRUE)) {
    stop(error("Fatal Error: with log.values = TRUE, values must be",
               "p-values or q-values between 0 and 1; set log.values =",
               "FALSE to plot a statistic such as Fst as it is.\n"))
  }
  if (!is.null(threshold)) {
    if (!is.numeric(threshold) || anyNA(threshold)) {
      stop(error("Fatal Error: threshold must be numeric or NULL.\n"))
    }
    if (log.values && any(threshold <= 0 | threshold > 1)) {
      stop(error("Fatal Error: with log.values = TRUE, threshold must be",
                 "above 0 and at most 1.\n"))
    }
  }
  if (length(plot.colors) < 1) {
    stop(error("Fatal Error: plot.colors needs at least one colour.\n"))
  }
  if (length(x@chromosome) != nLoc(x) || length(x@position) != nLoc(x)) {
    stop(error(
      "Fatal Error: x needs a chromosome name and a position for every",
      "locus; found", length(x@chromosome), "chromosome entries and",
      length(x@position), "position entries for", nLoc(x), "loci. Fill",
      "the slots from the locus metrics first, e.g.",
      "x$chromosome <- x$other$loc.metrics$<chromosome column>;",
      "x$position <- x$other$loc.metrics$<position column>\n"
    ))
  }
  # gl.read.dart fills @position with SnpPosition, the position of the SNP
  # within its sequence tag; drawn as is, each chromosome shrinks to one tag
  snp.pos <- x@other$loc.metrics$SnpPosition
  if (verbose >= 1 && length(snp.pos) == nLoc(x) &&
      isTRUE(all.equal(as.numeric(x@position),
                       suppressWarnings(as.numeric(as.character(snp.pos)))))) {
    cat(warn("  Warning: x@position equals the locus metric SnpPosition,",
             "the position of each SNP within its sequence tag, not along",
             "the chromosome. Fill it from the locus metrics first, e.g.",
             "x$position <- x$other$loc.metrics$<position column>\n"))
  }

  # DO THE JOB
  dat <- data.frame(locus = locNames(x),
                    chromosome = as.character(x@chromosome),
                    position = as.numeric(x@position),
                    value = values,
                    stringsAsFactors = FALSE)
  placed <- !is.na(dat$chromosome) & dat$chromosome != "" &
    !is.na(dat$position) & dat$position > 0
  valued <- is.finite(dat$value)
  dat <- dat[placed & valued, ]
  if (verbose >= 2) {
    cat(report("  Loci not drawn:", sum(!placed),
               "without a chromosome or position and",
               sum(placed & !valued), "without a value\n"))
  }

  if (!is.null(chr.order)) {
    chr.order <- as.character(chr.order)
    absent <- setdiff(chr.order, dat$chromosome)
    if (length(absent) > 0) {
      stop(error("Fatal Error: chromosomes in chr.order without drawn",
                 "loci:", paste(absent, collapse = ", "), "\n"))
    }
    n.other <- sum(!dat$chromosome %in% chr.order)
    if (n.other > 0 && verbose >= 2) {
      cat(report("  Loci on chromosomes not in chr.order, not drawn:",
                 n.other, "\n"))
    }
    dat <- dat[dat$chromosome %in% chr.order, ]
    chr.levels <- chr.order
  } else {
    # Natural order: text before the first digit, then that number, so that
    # chromosome 2 comes before chromosome 10
    chr.levels <- unique(dat$chromosome)
    prefix <- sub("[0-9].*$", "", chr.levels)
    number <- rep(NA_real_, length(chr.levels))
    has.digit <- grepl("[0-9]", chr.levels)
    number[has.digit] <- as.numeric(
      regmatches(chr.levels, regexpr("[0-9]+", chr.levels)))
    chr.levels <- chr.levels[order(prefix, number, chr.levels,
                                   method = "radix")]
  }
  if (nrow(dat) == 0) {
    stop(error("Fatal Error: no locus has a chromosome, a position and a",
               "value.\n"))
  }

  if (log.values) {
    zero <- dat$value == 0
    if (all(zero)) {
      stop(error("Fatal Error: all values are 0, which have no -log10.\n"))
    }
    floor.value <- min(dat$value[!zero])
    if (any(zero) && verbose >= 1) {
      cat(warn("  Warning:", sum(zero), "loci with a value of 0 are drawn",
               "at the smallest non-zero value,", signif(floor.value, 3),
               "\n"))
    }
    dat$y <- -log10(pmax(dat$value, floor.value))
    beyond <- if (is.null(threshold)) FALSE else
      dat$value <= max(threshold)
    y.label <- expression(-log[10](value))
    y.line <- if (is.null(threshold)) NULL else -log10(threshold)
  } else {
    dat$y <- dat$value
    beyond <- if (is.null(threshold)) FALSE else
      dat$value >= min(threshold)
    y.label <- "value"
    y.line <- threshold
  }
  dat$beyond.threshold <- rep(beyond, length.out = nrow(dat))

  # Each chromosome starts where the previous one ends; positions are
  # doubles so that genome-wide sums do not overflow integers
  chr.length <- tapply(dat$position, dat$chromosome, max)[chr.levels]
  chr.start <- c(0, cumsum(as.numeric(chr.length)))[seq_along(chr.levels)]
  names(chr.start) <- chr.levels
  dat$genome.position <- dat$position + chr.start[dat$chromosome]
  dat$chromosome <- factor(dat$chromosome, levels = chr.levels)
  dat <- dat[, c("locus", "chromosome", "position", "value",
                 "genome.position", "y", "beyond.threshold")]
  rownames(dat) <- NULL

  if (verbose >= 3) {
    cat(report("  Loci drawn:", nrow(dat), "on", length(chr.levels),
               "chromosomes\n"))
    if (!is.null(threshold)) {
      for (thr in sort(threshold)) {
        n.beyond <- if (log.values) sum(dat$value <= thr) else
          sum(dat$value >= thr)
        cat(report("  Loci at or beyond threshold", thr, ":", n.beyond,
                   "\n"))
      }
    }
  }

  # PLOT
  genome.position <- y <- chromosome <- beyond.threshold <- NULL
  chr.colors <- rep(plot.colors, length.out = length(chr.levels))
  names(chr.colors) <- chr.levels
  chr.mid <- chr.start + as.numeric(chr.length) / 2

  p <- ggplot(dat, aes(x = genome.position, y = y, colour = chromosome,
                       size = beyond.threshold)) +
    geom_point(shape = 16) +
    scale_colour_manual(values = chr.colors, guide = "none") +
    scale_size_manual(values = c(`FALSE` = 0.6, `TRUE` = 1.6),
                      guide = "none") +
    scale_x_continuous(breaks = chr.mid, labels = chr.levels,
                       expand = c(0.01, 0)) +
    guides(x = guide_axis(check.overlap = TRUE)) +
    labs(x = "Chromosome", y = y.label, title = plot.title) +
    plot.theme +
    # vertical grid lines would fall on the chromosome midpoints
    theme(panel.grid.major.x = element_blank(),
          panel.grid.minor.x = element_blank())
  if (log.values) {
    # -log10 heights start at 0, as in other Manhattan plots
    p <- p + expand_limits(y = 0)
  }
  if (!is.null(y.line)) {
    p <- p + geom_hline(yintercept = y.line, linetype = "dashed",
                        colour = "red")
  }

  # PRINTING OUTPUTS
  if (plot.display) {
    print(p)
  }
  if (!is.null(plot.file)) {
    tmp <- utils.plot.save(p, dir = plot.dir, file = plot.file,
                           verbose = verbose)
  }

  # FLAG SCRIPT END
  if (verbose >= 1) {
    cat(report("Completed:", funname, "\n"))
  }

  return(invisible(p))
}
