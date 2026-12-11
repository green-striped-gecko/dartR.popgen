## utils.bayescan.r -- BayeScan's codominant (SNP) model computed exactly,
## without MCMC. The same file is scripts/bayescan_fns.R in the bayescan_ms
## project and R/utils.bayescan.r in dartR.popgen; keep the two identical.
##
## BayeScan 2.1 (Foll & Gaggiotti 2008; source github.com/mfoll/BayeScan,
## GPLv3) models the allele counts of locus i in population j as
## Dirichlet-multinomial with parameter theta_ij * f_i, where
## f_i = (p_i, 1 - p_i) is the ancestral allele frequency and
## theta_ij = exp(-(alpha_i + beta_j)); F_ST,ij = 1/(1 + theta_ij).
## beta_j is shared by all loci, alpha_i by all populations. Priors, as coded:
##   alpha_i ~ N(0, 1) when included, with prior odds `prior_odds` (10) for
##           the model without alpha (RJupdates.cpp, start.cpp: m1 = m2 = 0,
##           sd = 1);
##   p_i     ~ Dirichlet(1, 1), i.e. uniform (MHupdates.cpp: lambda = 1);
##   beta_j  ~ N(-1, 1) (MHupdates.cpp: mean_prior_beta = -1,
##           sd_prior_beta = 1).
## Population allele frequencies are already integrated out in the
## likelihood (allelecount_loglikelihood, codominant branch), so given beta
## each locus has two unknowns, p_i and alpha_i, and the posterior
## probability that alpha_i is in the model is a ratio of two integrals that
## quadrature computes exactly:
##   BF_i = int int L_i(alpha, p) N(alpha) dp dalpha / int L_i(0, p) dp
##   P(selected | data) = BF_i / (BF_i + prior_odds).
## BayeScan's reversible-jump MCMC estimates the same quantity by sampling;
## its reported `prob` is the fraction of iterations with alpha included,
## `alpha` the iteration mean of alpha (0 when excluded), `fst` the iteration
## mean of mean_j 1/(1 + theta_ij), and `qval` the mean of (1 - prob) over
## loci with prob >= the locus's own (start.cpp). All four are reproduced
## here.
## beta is estimated once from the genome (or a subsample) by maximising the
## marginal likelihood with alpha integrated over its prior and mixed with
## the prior odds, plus the N(-1, 1) prior, by L-BFGS-B with the analytic
## gradient; with 1e5+ loci this point estimate stands in for BayeScan's
## beta posterior, which is sharp.
##
## Counts are an I x 2J matrix: columns n_1, a_1, ..., n_J, a_J (n = gene
## copies called in population j, a = copies of one allele).

## ---- quadrature (Golub-Welsch) ---------------------------------------------
## Probabilists' Gauss-Hermite: nodes x_k, weights w_k with sum w = 1,
## integrating E[g(Z)] for Z ~ N(0, 1).
utils.bayescan.gauss.hermite <- function(n) {
  J <- diag(0, n)
  k <- seq_len(n - 1)
  J[cbind(k, k + 1)] <- J[cbind(k + 1, k)] <- sqrt(k)
  e <- eigen(J, symmetric = TRUE)
  list(x = e$values, w = e$vectors[1, ]^2)
}

## Gauss-Legendre on (0, 1): sum w = 1, integrating int_0^1 g(p) dp. The
## rule is symmetric about 1/2; it is made symmetric to the last bit, so the
## nodes for 1 - p are the nodes for p in reverse order and one table serves
## both alleles (utils.bayescan.tables).
utils.bayescan.gauss.legendre <- function(n) {
  J <- diag(0, n)
  k <- seq_len(n - 1)
  J[cbind(k, k + 1)] <- J[cbind(k + 1, k)] <- k / sqrt(4 * k^2 - 1)
  e <- eigen(J, symmetric = TRUE)
  x <- (e$values + 1) / 2
  w <- e$vectors[1, ]^2
  list(x = (x + 1 - rev(x)) / 2, w = (w + rev(w)) / 2)
}

## ---- the model --------------------------------------------------------------
## Tables of the Dirichlet-multinomial terms that depend on (alpha, p). The
## quadrature nodes are numbered row = a + A (p - 1) (alpha node a of A,
## frequency node p of P). For population j, with counts 0..nmax[j]:
##   L[[j]][row, c + 1] = lgamma(c + theta f) - lgamma(theta f)
##                      = sum over k < c of log(theta f + k), f = x_p
##   H[[j]][a, n + 1]   = lgamma(theta) - lgamma(n + theta)
##                      = -sum over k < n of log(theta + k)
## The sums are exact for any theta, where the lgamma differences lose their
## digits once theta f exceeds about 1e11. The term of the other allele,
## f = 1 - x_p, is L[[j]][perm, ], perm reversing p. Each locus reads one
## column per population, so a chunk of loci is a column subset.
## With deriv = TRUE the tables hold the derivatives in theta:
## f * sum 1/(theta f + k) and -sum 1/(theta + k), which add up to
## d log L_ij / d theta_ij.
## theta: A x J matrix; f: frequency nodes; nmax: largest n per population.
utils.bayescan.tables <- function(theta, f, nmax, deriv = FALSE) {
  A <- nrow(theta)
  J <- ncol(theta)
  P <- length(f)
  arow <- rep(seq_len(A), P)
  prow <- rep(seq_len(P), each = A)
  term <- if (deriv) function(x, k) 1 / (x + k) else function(x, k) log(x + k)
  ## column c + 1 holds the sum of term(x, k) over k = 0..c-1
  cumulate <- function(x, cmax) {
    out <- matrix(0, length(x), cmax + 1)
    for (c in seq_len(cmax)) out[, c + 1] <- out[, c] + term(x, c - 1)
    out
  }
  L <- H <- vector("list", J)
  for (j in seq_len(J)) {
    L[[j]] <- cumulate(theta[arow, j] * f[prow], nmax[j])
    if (deriv) L[[j]] <- L[[j]] * f[prow]
    H[[j]] <- -cumulate(theta[, j], nmax[j])
  }
  list(L = L, H = H, arow = arow, perm = arow + A * (P - prow))
}

## Sum of the table terms of population j for the loci idx: a matrix with
## one row per node and one column per locus.
utils.bayescan.gather <- function(counts, idx, tabs, j) {
  n <- counts[idx, 2 * j - 1]
  a <- counts[idx, 2 * j]
  tabs$H[[j]][tabs$arow, n + 1, drop = FALSE] +
    tabs$L[[j]][, a + 1, drop = FALSE] +
    tabs$L[[j]][tabs$perm, n - a + 1, drop = FALSE]
}

## Log-likelihood of the loci idx at every node, summed over populations:
## nodes x loci.
utils.bayescan.loglik <- function(counts, idx, tabs) {
  ll <- 0
  for (j in seq_along(tabs$L)) {
    ll <- ll + utils.bayescan.gather(counts, idx, tabs, j)
  }
  ll
}

## Largest value of each column of a matrix.
utils.bayescan.colmax <- function(m) {
  m[cbind(max.col(t(m), ties.method = "first"), seq_len(ncol(m)))]
}

## Per locus: log M1 (alpha integrated over N(0, 1)), log M0 (alpha = 0),
## and the posterior means of alpha and F_ST given inclusion.
## counts: I x 2J matrix; beta: length J. Loci are processed `chunk` at a
## time, which bounds the memory of the nodes x loci matrices.
utils.bayescan.marginals <- function(counts, beta, n_alpha = 32L, n_p = 64L,
                                     chunk = 1000L) {
  J <- length(beta)
  stopifnot(ncol(counts) == 2 * J)
  I <- nrow(counts)
  gh <- utils.bayescan.gauss.hermite(n_alpha)
  gl <- utils.bayescan.gauss.legendre(n_p)
  alpha <- c(0, gh$x)    # alpha node 1 is the alpha = 0 (neutral) model
  A <- length(alpha)
  theta <- exp(-outer(alpha, beta, "+"))    # A x J
  nmax <- apply(counts[, seq(1, 2 * J, 2), drop = FALSE], 2, max)
  tabs <- utils.bayescan.tables(theta, gl$x, nmax)
  prow <- rep(seq_len(n_p), each = A)
  sel <- tabs$arow > 1
  ## node log-weights: frequency weight for the neutral nodes, alpha weight
  ## times frequency weight for the others
  lw0 <- log(gl$w)
  lw1 <- log(gh$w)[tabs$arow[sel] - 1] + log(gl$w)[prow[sel]]
  alpha1 <- gh$x[tabs$arow[sel] - 1]
  ## fst per (alpha, population), averaged over populations
  fst_a <- rowMeans(1 / (1 + theta))
  fst1 <- fst_a[tabs$arow[sel]]
  logM1 <- logM0 <- E_alpha <- E_fst <- numeric(I)
  for (s in seq(1, I, by = chunk)) {
    idx <- s:min(I, s + chunk - 1)
    ll <- utils.bayescan.loglik(counts, idx, tabs)
    ## neutral: integrate over p
    l0 <- ll[!sel, , drop = FALSE] + lw0
    mx0 <- utils.bayescan.colmax(l0)
    logM0[idx] <- mx0 + log(colSums(exp(l0 - rep(mx0, each = nrow(l0)))))
    ## selected: integrate over alpha and p
    l1 <- ll[sel, , drop = FALSE] + lw1
    mx1 <- utils.bayescan.colmax(l1)
    w1 <- exp(l1 - rep(mx1, each = nrow(l1)))
    s1 <- colSums(w1)
    logM1[idx] <- mx1 + log(s1)
    ## posterior means given inclusion
    E_alpha[idx] <- as.vector(crossprod(w1, alpha1)) / s1
    E_fst[idx] <- as.vector(crossprod(w1, fst1)) / s1
  }
  list(logM1 = logM1, logM0 = logM0, E_alpha = E_alpha, E_fst_sel = E_fst,
       fst0 = fst_a[1])
}

## BayeScan's q-value: mean of (1 - prob) over loci whose prob >= this
## locus's prob.
utils.bayescan.qvalue <- function(prob) {
  o <- order(prob, decreasing = TRUE)
  p <- prob[o]
  cm <- cumsum(1 - p) / seq_along(p)
  ## ties: every locus with the same prob gets the value at the last tied
  ## position
  r <- rle(p)
  last <- rep(cumsum(r$lengths), r$lengths)
  q <- numeric(length(prob))
  q[o] <- cm[last]
  q
}

## Per-locus posterior quantities, BayeScan's output columns. Loci sharing
## the same count vector share the answer, so only the distinct count
## patterns are computed.
utils.bayescan.posterior <- function(counts, beta, prior_odds = 10, ...) {
  key <- do.call(paste, c(as.data.frame(counts), sep = "_"))
  u <- !duplicated(key)
  m <- utils.bayescan.marginals(counts[u, , drop = FALSE], beta, ...)
  ix <- match(key, key[u])
  m <- list(logM1 = m$logM1[ix], logM0 = m$logM0[ix],
            E_alpha = m$E_alpha[ix], E_fst_sel = m$E_fst_sel[ix],
            fst0 = m$fst0)
  log_bf <- m$logM1 - m$logM0
  prob <- 1 / (1 + prior_odds * exp(-log_bf))
  data.frame(prob = prob, log10_po = log10(prob / (1 - prob)),
             qval = utils.bayescan.qvalue(prob),
             alpha = prob * m$E_alpha,
             fst = (1 - prob) * m$fst0 + prob * m$E_fst_sel,
             log_bf = log_bf)
}

## Largest posterior probability of selection that any locus can reach with
## n[j] gene copies in population j, and the smallest q-value it implies
## (the q-value of the best locus is 1 - its probability). Evidence for
## diversifying selection is largest when every population is fixed for one
## allele or the other; the candidates are all such splits into two groups
## when there are at most `max_exact` populations, otherwise the splits of
## the populations ordered by beta and by n, plus the pattern of every
## population at frequency 1/2 (evidence for balancing selection).
## n: largest number of gene copies per population; beta: length J.
utils.bayescan.ceiling <- function(n, beta, prior_odds = 10,
                                   max_exact = 12L, ...) {
  J <- length(beta)
  stopifnot(length(n) == J, J >= 2)
  if (J <= max_exact) {
    # population J stays on the second side, so each split is listed once
    m <- seq_len(2^(J - 1) - 1)
    side <- outer(m, 2^(seq_len(J) - 1), function(a, b) (a %/% b) %% 2 == 1)
  } else {
    split_at <- function(o) {
      t(vapply(seq_len(J - 1), function(i) seq_len(J) %in% o[seq_len(i)],
               logical(J)))
    }
    side <- rbind(split_at(order(beta)), split_at(order(n)))
  }
  a <- rbind(t(t(side) * n), floor(n / 2))
  counts <- matrix(0L, nrow(a), 2 * J)
  counts[, seq(1, 2 * J, 2)] <- rep(n, each = nrow(a))
  counts[, seq(2, 2 * J, 2)] <- a
  post <- utils.bayescan.posterior(counts, beta, prior_odds = prior_odds, ...)
  best <- which.max(post$prob)
  list(prob = post$prob[best], min_q = 1 - post$prob[best],
       counts = counts[best, ])
}

## Negative log marginal likelihood of beta (alpha mixed over its prior with
## the prior odds) plus the N(-1, 1) prior on each beta, and its gradient.
## `weights` lets the objective run on distinct count patterns with their
## multiplicities. The gradient is the posterior mean, over the model, alpha
## and p, of d log L_ij / d beta_j = -theta_ij d log L_ij / d theta_ij.
utils.bayescan.objective <- function(beta, counts, prior_odds = 10,
                                     weights = NULL, n_alpha = 16L,
                                     n_p = 32L, chunk = 1000L,
                                     gradient = TRUE) {
  J <- length(beta)
  stopifnot(ncol(counts) == 2 * J)
  I <- nrow(counts)
  if (is.null(weights)) weights <- rep(1, I)
  gh <- utils.bayescan.gauss.hermite(n_alpha)
  gl <- utils.bayescan.gauss.legendre(n_p)
  alpha <- c(0, gh$x)    # alpha node 1 is the alpha = 0 (neutral) model
  A <- length(alpha)
  theta <- exp(-outer(alpha, beta, "+"))    # A x J
  nmax <- apply(counts[, seq(1, 2 * J, 2), drop = FALSE], 2, max)
  tabs <- utils.bayescan.tables(theta, gl$x, nmax)
  if (gradient) dtabs <- utils.bayescan.tables(theta, gl$x, nmax, TRUE)
  ## log weight of each node: the neutral nodes carry the prior probability
  ## of the neutral model, the others that of selection times the
  ## Gauss-Hermite weight; all carry the Gauss-Legendre weight
  w0 <- prior_odds / (1 + prior_odds)
  lw <- c(log(w0), log(1 - w0) + log(gh$w))[tabs$arow] +
    log(gl$w)[rep(seq_len(n_p), each = A)]
  value <- 0
  grad <- numeric(J)
  for (s in seq(1, I, by = chunk)) {
    idx <- s:min(I, s + chunk - 1)
    lp <- utils.bayescan.loglik(counts, idx, tabs) + lw
    mx <- utils.bayescan.colmax(lp)
    wt <- exp(lp - rep(mx, each = nrow(lp)))
    sw <- colSums(wt)
    value <- value - sum(weights[idx] * (mx + log(sw)))
    if (gradient) {
      wt <- wt / rep(sw, each = nrow(wt))    # posterior weight of each node
      for (j in seq_len(J)) {
        d <- utils.bayescan.gather(counts, idx, dtabs, j) *
          -theta[tabs$arow, j]
        grad[j] <- grad[j] - sum(weights[idx] * colSums(wt * d))
      }
    }
  }
  list(value = value + sum((beta + 1)^2 / 2),
       gradient = if (gradient) grad + (beta + 1) else NULL)
}

## beta that minimises the objective, on at most n_fit loci drawn at random
## after set.seed(seed). optim asks for the value and the gradient in
## separate calls; both come from one pass over the loci, so the last
## result is kept. beta is kept within [-50, 50] only so that theta stays
## a finite number; the tables are exact over that whole range.
utils.bayescan.fit.beta <- function(counts, prior_odds = 10, n_fit = 20000L,
                                    seed = 1, beta0 = NULL, n_alpha = 16L,
                                    n_p = 32L, ...) {
  J <- ncol(counts) / 2
  if (is.null(beta0)) beta0 <- rep(log(0.05 / 0.95), J)    # F_ST 0.05
  set.seed(seed)
  sub <- if (nrow(counts) > n_fit) {
    counts[sample(nrow(counts), n_fit), , drop = FALSE]
  } else {
    counts
  }
  key <- do.call(paste, c(as.data.frame(sub), sep = "_"))
  tab <- table(key)
  u <- sub[match(names(tab), key), , drop = FALSE]
  last <- NULL
  value_and_gradient <- function(b) {
    if (is.null(last) || !identical(b, last$beta)) {
      last <<- c(list(beta = b),
                 utils.bayescan.objective(b, u, prior_odds = prior_odds,
                                          weights = as.numeric(tab),
                                          n_alpha = n_alpha, n_p = n_p,
                                          ...))
    }
    last
  }
  o <- optim(beta0, function(b) value_and_gradient(b)$value,
             function(b) value_and_gradient(b)$gradient,
             method = "L-BFGS-B", lower = -50, upper = 50,
             control = list(factr = 1e3, maxit = 500))
  list(beta = o$par, fst_pop = 1 / (1 + exp(-o$par)), value = o$value,
       n_fit = nrow(sub), n_patterns = nrow(u),
       convergence = o$convergence)
}
