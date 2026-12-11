#' @name gl.bayescan
#'
#' @title Identify Fst outlier loci with the BayeScan model, computed without
#'   MCMC
#'
#' @family selection
#'
#' @description
#' Computes, for each SNP locus, the posterior probability that it is under
#' selection in the model of BayeScan (Foll and Gaggiotti 2008), with the
#' q-value and a classification as neutral, under diversifying selection or
#' under balancing selection. The integrals that BayeScan estimates by
#' reversible-jump MCMC are computed here by numerical integration
#' (quadrature), so the function needs no external program and gives the
#' same result on every run. The results per locus have the columns of
#' \code{\link{gl.run.bayescan}}. Please cite Foll and Gaggiotti (2008) if
#' you use this function.
#'
#' @details
#' BayeScan splits the Fst of each locus in each population into a locus
#' effect (alpha), shared by all populations, and a population effect
#' (beta), shared by all loci. A locus needs a non-zero alpha to explain its
#' allele frequencies when it is under selection: a positive alpha means
#' more differentiation than expected (diversifying selection), a negative
#' alpha less (balancing selection). The posterior probability of selection
#' is the probability that alpha is not zero. Its q-value is the mean of
#' (1 - probability) over the loci with a probability at least as high, i.e.
#' the false discovery rate expected if those loci were called outliers. A
#' locus is classified as under selection when its q-value is at most
#' \code{q.threshold}, and as diversifying or balancing by the sign of alpha.
#'
#' Given beta, each locus has two unknowns, its ancestral allele frequency
#' and alpha, and the posterior probability is a ratio of two integrals over
#' them. They are computed with 32-point Gauss-Hermite quadrature over alpha
#' and 64-point Gauss-Legendre quadrature over the allele frequency; the
#' priors are those coded in BayeScan: a normal prior with mean 0 and
#' standard deviation 1 for alpha when it is included, a uniform prior for
#' the ancestral frequency, and a normal prior with mean -1 and standard
#' deviation 1 for each beta. Beta is estimated once, as
#' the value that maximises the probability of the data with alpha
#' integrated out (its posterior mode), on at most \code{n.fit} loci drawn
#' at random. BayeScan instead averages over the uncertainty in beta, which
#' is small when thousands of loci are analysed; with a few hundred loci the
#' two can differ. The Fst of each population in \code{fst.pop} is
#' therefore a point estimate, without an interval. With two populations,
#' the data determine the total differentiation between them much better
#' than how it splits between the two, so compare the per-population values
#' of a two-population analysis with caution.
#'
#' The probabilities are those that a correct MCMC sampler converges to.
#' BayeScan versions before 2.2 overestimate them (see the BayeScan README at
#' \url{https://github.com/mfoll/BayeScan}), so results of
#' \code{gl.run.bayescan} run with BayeScan 2.1 differ from those of this
#' function at loci with intermediate evidence of selection.
#'
#' Few gene copies limit what any locus can show: the Fst of a biallelic
#' locus is bounded by its allele frequency (Alcala and Rosenberg 2017), and
#' even a locus fixed for different alleles in different populations is weak
#' evidence against drift when each population has a few individuals. The
#' function computes the largest posterior probability of selection that any
#' locus could reach with the largest number of gene copies of each
#' population (over the patterns in which every population is fixed for one
#' allele or the other) and the smallest q-value this allows. When that
#' q-value is above \code{q.threshold}, no locus can be classified as under
#' selection whatever the data, and the function says so: finding no
#' outliers then says nothing about selection. For example, with two
#' populations of 7 and 8 diploids, a population Fst of 0.05 and
#' \code{prior.odds = 100}, no locus can reach a q-value below 0.14; with 20
#' diploids per population the smallest is 0.01.
#'
#' \code{prior.odds} sets how much more likely the neutral model is than the
#' model with selection before the data are seen. The BayeScan default of 10
#' gives many false positives when thousands of loci are tested, or when the
#' populations have a hierarchical structure or a history of range
#' expansion (Lotterhos and Whitlock 2014); larger values, e.g. 100, make
#' the test more conservative.
#'
#' Each population in \code{pop(x)} is a sample in the analysis, so subset
#' \code{x} to the populations to be compared (\code{gl.keep.pop}) before
#' running the function. Loci that are monomorphic in \code{x}, or have no
#' calls, carry no information on differentiation; they are not tested and
#' get NA in the results. A population with no calls at a locus contributes
#' nothing to the result of that locus. The q-values depend on the set of
#' loci tested together.
#'
#' @param x Name of the genlight object containing SNP data, with at least
#'   two populations defined [required].
#' @param prior.odds Prior odds for the neutral model, as option -pr_odds in
#'   BayeScan [default 10].
#' @param q.threshold Largest q-value (false discovery rate) for a locus to
#'   be classified as under selection [default 0.05].
#' @param n.fit Largest number of loci used to estimate beta. When more loci
#'   are tested, beta is estimated on a random sample of \code{n.fit} of them
#'   (the same sample on every run) [default 20000].
#' @param plot.display Specify if the plot of Fst against log10(q-value) is
#'   to be displayed in the graphics window [default TRUE].
#' @param plot.theme User specified theme [default theme_dartR()].
#' @param plot.colors Vector with three colour names for neutral loci,
#'   loci under diversifying selection and loci under balancing selection
#'   [default c("grey60", "deeppink", "dodgerblue")].
#' @param plot.dir Directory to save the plot RDS files [default as
#'   specified by the global working directory or tempdir()].
#' @param plot.file Filename (minus extension) for the RDS plot file
#'   [Required for plot save].
#' @param verbose Verbosity: 0, silent or fatal errors; 1, begin and end; 2,
#'   brief progress messages; 3, progress and results summary; 5, full
#'   report [default 2, unless specified using gl.set.verbosity].
#'
#' @return A list with four elements:
#' \itemize{
#' \item results: a data frame with one row per locus, in the order of
#'   \code{x}: locus (locus name), prob (posterior probability of the model
#'   with selection), log10.PO (log10 of the posterior odds for the model
#'   with selection), q.value, alpha (posterior mean of the locus effect,
#'   counting alpha as 0 when the locus is neutral), fst (posterior mean of
#'   the Fst of the locus averaged over populations) and selection (neutral,
#'   diversifying or balancing). Loci not tested are NA.
#' \item fst.pop: a data frame with the estimate of beta and the
#'   corresponding Fst of each population. These are point estimates; with
#'   two populations their split between the populations is poorly
#'   determined (see Details).
#' \item design: a data frame with the largest posterior probability of
#'   selection that any locus can reach with these sample sizes (max.prob)
#'   and the smallest q-value it allows (min.q); see Details.
#' \item plot: a ggplot of Fst against log10(q-value), with a dashed line at
#'   \code{q.threshold}. q-values below 0.0001 are drawn at 0.0001.
#' }
#'
#' @author Author(s): Luis Mijangos. Custodian: Luis Mijangos -- Post to
#'   \url{https://groups.google.com/d/forum/dartr}
#'
#' @examples
#' # 100 loci keep the example short; analyse all loci in practice
#' res <- gl.bayescan(platypus.gl[, 1:100], prior.odds = 10)
#' # loci under diversifying selection
#' res$results[which(res$results$selection == "diversifying"), ]
#'
#' @references
#' \itemize{
#' \item Foll, M. and Gaggiotti, O. (2008) A genome-scan method to identify
#'   selected loci appropriate for both dominant and codominant markers: a
#'   Bayesian perspective. Genetics 180: 977-993.
#'   \doi{10.1534/genetics.108.092221}
#' \item Alcala, N. and Rosenberg, N.A. (2017) Mathematical constraints on
#'   FST: biallelic markers in arbitrarily many populations. Genetics 206:
#'   1581-1600. \doi{10.1534/genetics.116.199141}
#' \item Beaumont, M.A. and Balding, D.J. (2004) Identifying adaptive genetic
#'   divergence among populations from genome scans. Molecular Ecology 13:
#'   969-980. \doi{10.1111/j.1365-294X.2004.02125.x}
#' \item Lotterhos, K.E. and Whitlock, M.C. (2014) Evaluation of demographic
#'   history and neutral parameterization on the performance of FST outlier
#'   tests. Molecular Ecology 23: 2178-2192. \doi{10.1111/mec.12725}
#' }
#'
#' @seealso \code{\link{gl.run.bayescan}}, \code{\link{gl.outflank}}
#'
#' @importFrom stats optim setNames
#' @export

gl.bayescan <- function(x,
                        prior.odds = 10,
                        q.threshold = 0.05,
                        n.fit = 20000,
                        plot.display = TRUE,
                        plot.theme = theme_dartR(),
                        plot.colors = c("grey60", "deeppink", "dodgerblue"),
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
  utils.flag.start(func = funname, verbose = verbose)

  # CHECK DATATYPE
  datatype <- utils.check.datatype(x, accept = "SNP", verbose = verbose)

  # FUNCTION SPECIFIC ERROR CHECKING
  if (is.null(pop(x)) || any(is.na(pop(x)))) {
    stop(error("Fatal Error: Every individual must be assigned to a",
               "population.\n"))
  }
  # allele counts are 2 x calls, so the genotypes must be diploid (DAT1)
  if (any(ploidy(x) != 2)) {
    stop(error("Fatal Error: gl.bayescan needs diploid SNP data; found",
               "ploidy", paste(sort(unique(ploidy(x))), collapse = ", "),
               "\n"))
  }
  pops <- droplevels(pop(x))
  if (nlevels(pops) < 2) {
    stop(error("Fatal Error: The BayeScan model needs at least two",
               "populations; found", nlevels(pops), "\n"))
  }
  if (!is.numeric(prior.odds) || length(prior.odds) != 1 ||
      !(prior.odds > 0) || !is.finite(prior.odds)) {
    stop(error("Fatal Error: prior.odds must be a number above 0\n"))
  }
  if (!is.numeric(q.threshold) || length(q.threshold) != 1 ||
      !(q.threshold > 0 && q.threshold < 1)) {
    stop(error("Fatal Error: q.threshold must be a number between 0 and 1\n"))
  }
  if (!is.numeric(n.fit) || length(n.fit) != 1 || !is.finite(n.fit) ||
      n.fit < 1 || n.fit != round(n.fit)) {
    stop(error("Fatal Error: n.fit must be a whole number of 1 or more\n"))
  }
  if (length(plot.colors) != 3) {
    stop(error("Fatal Error: plot.colors must have three colours (neutral,",
               "diversifying, balancing)\n"))
  }

  # DO THE JOB
  # Allele counts per population: n, gene copies called (two per diploid
  # individual with a call); a, copies of the alternative allele. Counted in
  # blocks of loci (dartR.base::utils.fbm.colwise), so a file-backed object
  # is not decoded as a whole
  pop.rows <- lapply(levels(pops), function(p) which(pops == p))
  cnt <- dartR.base::utils.fbm.colwise(x, function(m) {
    do.call(rbind, lapply(pop.rows, function(r) {
      m.pop <- m[r, , drop = FALSE]
      rbind(2 * colSums(!is.na(m.pop)), colSums(m.pop, na.rm = TRUE))
    }))
  })
  # loci x (n_1, a_1, ..., n_J, a_J), the layout of the BayeScan helpers
  counts <- t(cnt)
  storage.mode(counts) <- "integer"
  n.all <- rowSums(counts[, c(TRUE, FALSE), drop = FALSE])
  a.all <- rowSums(counts[, c(FALSE, TRUE), drop = FALSE])

  # Monomorphic loci and loci without calls are not tested
  tested <- which(n.all > 0 & a.all > 0 & a.all < n.all)
  if (length(tested) == 0) {
    stop(error("Fatal Error: No polymorphic loci to test\n"))
  }
  if (length(tested) < nLoc(x) && verbose >= 1) {
    cat(warn("  Warning:", nLoc(x) - length(tested), "loci are monomorphic",
             "or have no calls; they are not tested and get NA\n"))
  }
  counts <- counts[tested, , drop = FALSE]

  # utils.bayescan.fit.beta() draws its sample of loci after set.seed();
  # keep the random number stream of the session as it was
  had.seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  if (had.seed) old.seed <- get(".Random.seed", envir = globalenv())
  on.exit({
    if (had.seed) {
      assign(".Random.seed", old.seed, envir = globalenv())
    } else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
      rm(".Random.seed", envir = globalenv())
    }
  }, add = TRUE)

  if (verbose >= 2) {
    cat(report("  Estimating beta on", min(n.fit, length(tested)), "of",
               length(tested), "loci and", nlevels(pops), "populations\n"))
  }
  fit <- utils.bayescan.fit.beta(counts, prior_odds = prior.odds,
                                 n_fit = n.fit)
  if (fit$convergence != 0 && verbose >= 1) {
    cat(warn("  Warning: the estimation of beta did not converge (optim",
             "code", fit$convergence, "); the results may be inaccurate\n"))
  }

  if (verbose >= 2) {
    cat(report("  Computing the posterior probability of selection of",
               length(tested), "loci\n"))
  }
  post <- utils.bayescan.posterior(counts, fit$beta,
                                   prior_odds = prior.odds)

  res <- data.frame(locus = locNames(x), prob = NA_real_,
                    log10.PO = NA_real_, q.value = NA_real_,
                    alpha = NA_real_, fst = NA_real_)
  res$prob[tested] <- post$prob
  # From the Bayes factor rather than from prob, which is 1 in double
  # precision for loci with overwhelming evidence
  res$log10.PO[tested] <- (post$log_bf - log(prior.odds)) / log(10)
  res$q.value[tested] <- post$qval
  res$alpha[tested] <- post$alpha
  res$fst[tested] <- post$fst
  sel <- ifelse(res$q.value <= q.threshold & res$alpha > 0, "diversifying",
                ifelse(res$q.value <= q.threshold & res$alpha < 0,
                       "balancing", "neutral"))
  res$selection <- factor(sel, levels = c("neutral", "diversifying",
                                          "balancing"))

  fst.pop <- data.frame(population = levels(pops), beta = fit$beta,
                        fst = fit$fst_pop, row.names = NULL)

  # Design check: the largest posterior any locus could reach with the
  # largest number of gene copies of each population, and the smallest
  # q-value it allows
  ceil <- utils.bayescan.ceiling(
    apply(counts[, c(TRUE, FALSE), drop = FALSE], 2, max), fit$beta,
    prior_odds = prior.odds)
  design <- data.frame(max.prob = ceil$prob, min.q = ceil$min_q)
  if (ceil$min_q > q.threshold && verbose >= 1) {
    cat(warn("  Warning: with these sample sizes and prior.odds, no locus",
             "can reach a q-value of", q.threshold, "or less",
             paste0("(smallest possible ", signif(ceil$min_q, 2), "),"),
             "so finding no outliers says nothing about selection. More",
             "individuals or more populations are needed to detect it.\n"))
  }

  if (verbose >= 3) {
    n.sel <- table(res$selection)
    cat(report("  Loci tested:", length(tested), "of", nLoc(x), "\n"))
    cat(report("  Loci with q-value <=", q.threshold, ": diversifying",
               n.sel[["diversifying"]], "; balancing",
               n.sel[["balancing"]], "\n"))
    cat(report("  Fst per population (from the estimate of beta):\n"))
    print(fst.pop, row.names = FALSE)
    cat(report("  Largest posterior probability any locus can reach with",
               "these sample sizes:", signif(ceil$prob, 3),
               paste0("(smallest q-value ", signif(ceil$min_q, 3), ")\n")))
  }

  # PLOT
  log10.q <- fst <- selection <- NULL
  pdat <- res[tested, ]
  pdat$log10.q <- log10(pmax(pdat$q.value, 1e-4))
  p1 <- ggplot(pdat, aes(x = log10.q, y = fst, colour = selection)) +
    geom_point(alpha = 0.7) +
    geom_vline(xintercept = log10(q.threshold), linetype = "dashed") +
    scale_x_reverse() +
    scale_colour_manual(values = setNames(plot.colors,
                                          levels(res$selection)),
                        drop = FALSE) +
    labs(x = "log10(q-value)", y = "Fst", colour = "Selection") +
    plot.theme

  # PRINTING OUTPUTS
  if (plot.display) {
    print(p1)
  }
  if (!is.null(plot.file)) {
    tmp <- utils.plot.save(p1, dir = plot.dir, file = plot.file,
                           verbose = verbose)
  }

  # FLAG SCRIPT END
  if (verbose >= 1) {
    cat(report("Completed:", funname, "\n"))
  }

  # RETURN
  return(list(results = res, fst.pop = fst.pop, design = design,
              plot = p1))
}
