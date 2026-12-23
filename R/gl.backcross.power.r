#' @name gl.backcross.power
#' @title Estimate the power of a SNP panel to detect hybrid and backcross
#'   ancestry
#' @family hybridisation
#'
#' @description
#' Quantifies, by simulation, how deep a backcross can be detected between two
#' parental populations with a SNP panel: the detection floor. Hybrid classes
#' (F1, then backcrosses BC1, BC2, ... toward one parent) are simulated by
#' Mendelian transmission from the two parents' allele frequencies, each
#' individual is scored on an ancestry index (0 = pure recurrent parent,
#' 1 = pure donor parent), and a class is called detectable when its ancestry
#' index clears the spread of the pure recurrent parent.
#'
#' @param x Name of the genlight object containing the two parental
#'   populations [required].
#' @param parent.pops The names of the two pure parental populations, as a
#'   character vector of length two. The first is the donor (the ancestry to
#'   be detected), the second is the recurrent parent (backcrossed to). If
#'   NULL and x has exactly two populations, those two are used, in the order
#'   of \code{popNames(x)} [default NULL].
#' @param generations The deepest backcross generation to simulate; BC1 to
#'   BCn toward the recurrent parent, in addition to the F1 [default 6].
#' @param n.sim Number of individuals simulated per class [default 400].
#' @param diagnostic.threshold Only loci whose absolute allele-frequency
#'   difference between the parents exceeds this are used for the ancestry
#'   index; it drops uninformative loci (a difference of 0 cannot be scored).
#'   Raise it toward 1 to use only near-fixed differences [default 0].
#' @param sim.missing If TRUE, each simulated genotype takes the per-locus
#'   missing-data rate of x, so the index faces the panel's real call rate
#'   [default TRUE].
#' @param plot.display If TRUE, the plot is displayed in the plot window
#'   [default TRUE].
#' @param plot.theme Theme for the plot [default theme_dartR()].
#' @param plot.colors List of two color names for the violin fill and the pure
#'   band [default NULL, c("#6BAED6", "grey80")].
#' @param plot.file Name for the RDS binary file to save (base name only)
#'   [default NULL].
#' @param plot.dir Directory to save plot RDS files [default tempdir()].
#' @param verbose Verbosity: 0, silent or fatal errors; 1, begin and end; 2,
#'   progress log; 3, progress and results summary; 5, full report
#'   [default NULL, unless specified using gl.set.verbosity].
#' @param ... Parameters passed to \link[ggplot2]{ggsave}.
#'
#' @details
#' The ancestry index of a genotype vector g (coded 0, 1, 2 as the count of
#' the second allele) is the mean over the diagnostic loci of
#' \code{(g - 2 p_rec) / (2 (p_don - p_rec))}, where p_rec and p_don are the
#' recurrent and donor parents' alternative-allele frequencies. It is 0 for a
#' pure recurrent parent and 1 for a pure donor parent on average.
#'
#' The detection threshold is the 97.5\% quantile of the index of the real
#' recurrent-parent individuals of x, so it is the spread actually observed in
#' the pure parent, genotyping noise and all, rather than an idealised
#' error-free band. A class is called detectable when its 2.5\% quantile
#' clears that threshold; the detection floor is the deepest backcross class
#' that is still detectable. \code{p_detect} is the proportion of simulated
#' individuals of a class whose index exceeds the threshold.
#'
#' Simulation is by Mendelian transmission from the parents' allele
#' frequencies: an F1 takes one allele from each parent at each locus; a BCk
#' takes one allele from a BC(k-1) individual and one from the recurrent
#' parent. Loci are treated as unlinked.
#'
#' @author Custodian: Peter J. Unmack -- Post to
#'   \url{https://groups.google.com/d/forum/dartr}
#'
#' @examples
#' \dontrun{
#' x <- gl.filter.callrate(testset.gl, threshold = 0.9)
#' out <- gl.backcross.power(x, parent.pops = c("EmmacBrisWive", "EmmacCoomED"),
#'                           n.sim = 200)
#' out$floor
#' out$power
#' }
#'
#' @export
#' @return An (invisible) list with \code{$floor} (the deepest detectable
#'   backcross class, or NA when none clears the pure band),
#'   \code{$power} (a data frame with, per class, the median, 2.5\% and 97.5\%
#'   quantiles of the ancestry index, the detection probability p_detect and
#'   the logical detectable), \code{$threshold} (the detection threshold),
#'   \code{$band} (the 2.5\% and 97.5\% quantiles of the pure recurrent
#'   parent), \code{$settings} and \code{$plot}.
gl.backcross.power <- function(x,
                               parent.pops = NULL,
                               generations = 6,
                               n.sim = 400,
                               diagnostic.threshold = 0,
                               sim.missing = TRUE,
                               plot.display = TRUE,
                               plot.theme = theme_dartR(),
                               plot.colors = NULL,
                               plot.file = NULL,
                               plot.dir = NULL,
                               verbose = NULL,
                               ...) {

  # PRELIMINARIES -- checking ----------------
  funname <- match.call()[[1]]
  verbose <- gl.check.verbosity(verbose)
  plot.dir <- gl.check.wd(plot.dir, verbose = 0)
  if (is.null(plot.colors)) {
    plot.colors <- c("#6BAED6", "grey80")
  }
  funname <- utils.flag.start(func = funname, build = "v.2026.1",
                              verbose = verbose)
  datatype <- utils.check.datatype(x, accept = "genlight", verbose = verbose)

  # resolve the two parental populations
  if (is.null(parent.pops)) {
    if (nPop(x) != 2) {
      stop(error(
        "  parent.pops is NULL but x does not have exactly two populations;",
        " name the two parental populations in parent.pops\n"))
    }
    parent.pops <- popNames(x)
  }
  if (!is.character(parent.pops) || length(parent.pops) != 2 ||
      parent.pops[1] == parent.pops[2]) {
    stop(error("  parent.pops must name two different populations of x\n"))
  }
  if (!all(parent.pops %in% popNames(x))) {
    stop(error("  parent.pops not found in x: ",
               paste(setdiff(parent.pops, popNames(x)), collapse = ", "), "\n"))
  }
  if (!is.numeric(generations) || length(generations) != 1 ||
      generations < 1) {
    stop(error("  generations must be a single number of at least 1\n"))
  }
  if (!is.numeric(n.sim) || length(n.sim) != 1 || n.sim < 1) {
    stop(error("  n.sim must be a single positive number\n"))
  }
  if (!is.numeric(diagnostic.threshold) ||
      length(diagnostic.threshold) != 1 ||
      diagnostic.threshold < 0 || diagnostic.threshold >= 1) {
    stop(error(
      "  diagnostic.threshold must be a single number in [0, 1)\n"))
  }

  # DO THE JOB --------------------------------
  donor <- parent.pops[1]
  recurrent <- parent.pops[2]

  alt_freq <- function(g) colMeans(as.matrix(g), na.rm = TRUE) / 2
  p_don <- alt_freq(x[pop(x) == donor, ])
  p_rec <- alt_freq(x[pop(x) == recurrent, ])

  # diagnostic loci: a frequency difference above the threshold (and non-zero,
  # since a zero difference cannot be scored)
  diff <- abs(p_don - p_rec)
  keep <- which(!is.na(diff) & diff > diagnostic.threshold)
  if (length(keep) < 2) {
    stop(error(
      "  fewer than two loci differ between the parents by more than",
      " diagnostic.threshold (", diagnostic.threshold, "); lower it\n"))
  }
  p_don <- p_don[keep]
  p_rec <- p_rec[keep]
  L <- length(keep)
  if (verbose >= 2) {
    cat(report("  Diagnostic panel:", L, "of", nLoc(x),
               "loci (|freq diff| >", diagnostic.threshold, ")\n"))
  }

  # per-locus call rate of the diagnostic loci, to mirror the panel's
  # missingness in the simulated individuals
  cr <- 1 - colMeans(is.na(as.matrix(x)))[keep]

  den <- (p_don - p_rec) * 2
  idx_of <- function(G) {
    rowMeans(sweep(G, 2, p_rec * 2, "-") /
               matrix(den, nrow(G), L, byrow = TRUE), na.rm = TRUE)
  }
  gamete <- function(g) stats::rbinom(L, 1, g / 2)   # one allele from genotype
  gam_sp <- function(f) stats::rbinom(L, 1, f)       # one allele from a parent
  add_miss <- function(g) {
    if (sim.missing) g[stats::runif(L) > cr] <- NA
    g
  }

  sim_class <- function(k) {   # k = backcross generation; 0 = F1
    out <- matrix(NA_real_, n.sim, L)
    for (i in seq_len(n.sim)) {
      g <- gam_sp(p_don) + gam_sp(p_rec)             # F1
      if (k >= 1) {
        for (b in seq_len(k)) g <- gamete(g) + gam_sp(p_rec)
      }
      out[i, ] <- add_miss(g)
    }
    idx_of(out)
  }

  classes <- c("F1", paste0("BC", seq_len(generations)))
  sims <- c(list(sim_class(0)),
            lapply(seq_len(generations), sim_class))
  names(sims) <- classes

  # detection threshold: the 97.5% quantile of the real pure recurrent parent
  obs_rec <- idx_of(as.matrix(x[pop(x) == recurrent, keep]))
  band <- stats::quantile(obs_rec, c(0.025, 0.975), names = FALSE)
  threshold <- band[2]

  power <- data.frame(
    class = classes,
    median = vapply(sims, stats::median, numeric(1)),
    q2.5 = vapply(sims, stats::quantile, numeric(1), probs = 0.025,
                  names = FALSE),
    q97.5 = vapply(sims, stats::quantile, numeric(1), probs = 0.975,
                   names = FALSE),
    p_detect = vapply(sims, function(v) mean(v > threshold), numeric(1)),
    detectable = vapply(sims, function(v)
      stats::quantile(v, 0.025, names = FALSE) > threshold, logical(1)),
    row.names = NULL, stringsAsFactors = FALSE)

  floor.class <- if (any(power$detectable)) {
    tail(power$class[power$detectable], 1)
  } else {
    NA_character_
  }

  if (verbose >= 3) {
    cat(report("  Detection threshold (pure", recurrent, "97.5%) =",
               round(threshold, 4), "\n"))
    cat(report("  Detection floor =",
               ifelse(is.na(floor.class), "none", floor.class), "\n"))
  }

  # PLOT THE RESULTS --------------------------
  long <- do.call(rbind, lapply(classes, function(k)
    data.frame(class = k, index = sims[[k]], stringsAsFactors = FALSE)))
  long$class <- factor(long$class, levels = rev(classes))
  index <- class <- NULL
  p3 <- ggplot2::ggplot(long, ggplot2::aes(x = index, y = class)) +
    ggplot2::annotate("rect", xmin = band[1], xmax = band[2],
                      ymin = -Inf, ymax = Inf, fill = plot.colors[2],
                      alpha = 0.7) +
    ggplot2::annotate("segment", x = threshold, xend = threshold,
                      y = -Inf, yend = Inf, linetype = 2, linewidth = 0.3) +
    ggplot2::geom_violin(fill = plot.colors[1], linewidth = 0.3,
                         scale = "width") +
    ggplot2::stat_summary(fun = stats::median, geom = "point", size = 1.3) +
    ggplot2::labs(
      x = paste0("Simulated ", donor, " ancestry index (0 = pure ",
                 recurrent, ", 1 = pure ", donor, ")"),
      y = NULL,
      subtitle = paste0("Band: observed spread of pure ", recurrent,
                        ". Dashed line: detection threshold.")) +
    plot.theme

  if (plot.display) {
    suppressWarnings(print(p3))
  }

  # SAVE PLOT (OPTIONAL) ----------------------
  if (!is.null(plot.file)) {
    tmp <- utils.plot.save(p3, dir = plot.dir, file = plot.file,
                           verbose = verbose)
  }

  # FLAG SCRIPT END ---------------------------
  if (verbose >= 1) {
    cat(report("Completed:", as.character(funname), "\n"))
  }

  # RETURN
  invisible(list(
    floor = floor.class,
    power = power,
    threshold = threshold,
    band = band,
    settings = list(donor = donor, recurrent = recurrent,
                    generations = generations, n.sim = n.sim,
                    diagnostic.threshold = diagnostic.threshold,
                    n.loci = L, sim.missing = sim.missing),
    plot = p3
  ))
}
