# Tests of the quadrature helpers behind gl.bayescan (R/utils.bayescan.r),
# ported from the bayescan_ms project (tests/test-bayescan-fns.R), where the
# same helper file is scripts/bayescan_fns.R. The test of BayeScan's text
# input format stays there, as the package does not read or write it.
test_that("quadrature rules integrate what they claim", {
  gh <- utils.bayescan.gauss.hermite(20)
  expect_equal(sum(gh$w), 1)
  expect_equal(sum(gh$w * gh$x), 0, tolerance = 1e-12)
  expect_equal(sum(gh$w * gh$x^2), 1)
  expect_equal(sum(gh$w * gh$x^4), 3)
  gl <- utils.bayescan.gauss.legendre(16)
  expect_equal(sum(gl$w), 1)
  expect_equal(sum(gl$w * gl$x), 1 / 2)
  expect_equal(sum(gl$w * gl$x^3), 1 / 4)
  expect_equal(sum(gl$w * gl$x^2 * (1 - gl$x)^3), beta(3, 4))
  expect_true(all(gl$x > 0 & gl$x < 1))
})

## a brute-force version of the same integral for one locus, on a fine grid
brute <- function(n, a, beta, prior_odds = 10, n_alpha = 32, n_p = 64) {
  gh <- utils.bayescan.gauss.hermite(n_alpha); gl <- utils.bayescan.gauss.legendre(n_p)
  ll <- function(alpha, p) {
    s <- 0
    for (j in seq_along(beta)) {
      th <- exp(-(alpha + beta[j])); f <- c(p, 1 - p); cnt <- c(a[j], n[j] - a[j])
      s <- s + lgamma(th) - lgamma(n[j] + th) + sum(lgamma(cnt + th * f) - lgamma(th * f))
    }
    s
  }
  M0 <- sum(sapply(seq_along(gl$x), function(k) gl$w[k] * exp(ll(0, gl$x[k]))))
  M1 <- sum(sapply(seq_along(gh$x), function(i) gh$w[i] * sum(sapply(seq_along(gl$x), function(k) gl$w[k] * exp(ll(gh$x[i], gl$x[k]))))))
  bf <- M1 / M0
  bf / (bf + prior_odds)
}

test_that("utils.bayescan.posterior matches a brute-force integral and behaves sensibly", {
  beta <- c(-3, -2.5)
  cnt <- rbind(c(14, 7, 16, 8),     # same frequency in both populations
               c(14, 14, 16, 0),    # fixed difference
               c(14, 3, 16, 12),    # moderate difference
               c(0, 0, 0, 0),       # no data
               c(14, 7, 16, 8))     # duplicate of row 1
  post <- utils.bayescan.posterior(cnt, beta)
  for (i in 1:3) expect_equal(post$prob[i], brute(cnt[i, c(1, 3)], cnt[i, c(2, 4)], beta), tolerance = 1e-8)
  expect_equal(post$prob[4], 1 / 11)                    # BF = 1 -> prior probability of selection
  expect_equal(post$prob[5], post$prob[1])
  expect_gt(post$prob[2], 0.9)                          # fixed difference is called
  expect_lt(post$prob[1], post$prob[3]); expect_lt(post$prob[3], post$prob[2])
  expect_gt(post$alpha[2], 0)                           # diversifying: positive alpha
  expect_gt(post$fst[2], post$fst[1])
  expect_equal(post$log10_po, log10(post$prob / (1 - post$prob)))
  ## allele relabelling and population swap (with swapped beta) leave the posterior unchanged
  swapped <- cbind(cnt[, 1], cnt[, 1] - cnt[, 2], cnt[, 3], cnt[, 3] - cnt[, 4])
  expect_equal(utils.bayescan.posterior(swapped, beta)$prob, post$prob, tolerance = 1e-10)
  pops <- cnt[, c(3, 4, 1, 2)]
  expect_equal(utils.bayescan.posterior(pops, rev(beta))$prob, post$prob, tolerance = 1e-10)
  ## more quadrature nodes do not move the answer
  post2 <- utils.bayescan.posterior(cnt, beta, n_alpha = 48, n_p = 96)
  expect_equal(post2$prob, post$prob, tolerance = 1e-6)
})

test_that("utils.bayescan.qvalue reproduces BayeScan's definition including ties", {
  prob <- c(0.9, 0.5, 0.5, 0.1, 0.95)
  q <- utils.bayescan.qvalue(prob)
  ref <- sapply(prob, function(t) mean(1 - prob[prob >= t]))
  expect_equal(q, ref)
  expect_equal(q[2], q[3])
  expect_true(all(diff(q[order(prob, decreasing = TRUE)]) >= 0))
})

test_that("utils.bayescan.fit.beta recovers the population F_ST from simulated counts", {
  skip_on_cran()
  set.seed(3)
  I <- 4000; beta <- c(log(0.08 / 0.92), log(0.03 / 0.97)); theta <- exp(-beta)
  p <- runif(I, 0.05, 0.95)
  cnt <- matrix(NA_integer_, I, 4)
  for (j in 1:2) {
    pj <- rbeta(I, theta[j] * p, theta[j] * (1 - p))
    n <- if (j == 1) 14L else 16L
    cnt[, 2 * j - 1] <- n; cnt[, 2 * j] <- rbinom(I, n, pj)
  }
  fit <- utils.bayescan.fit.beta(cnt, n_fit = I, n_alpha = 16, n_p = 32)
  expect_equal(fit$convergence, 0)
  expect_equal(fit$fst_pop, c(0.08, 0.03), tolerance = 0.25)
})

test_that("utils.bayescan.objective's gradient matches central differences", {
  set.seed(5)
  I <- 300; J <- 3; beta <- c(-3.2, -2.5, -2.9); theta <- exp(-beta)
  p <- runif(I, 0.05, 0.95)
  cnt <- matrix(NA_integer_, I, 2 * J)
  for (j in 1:J) {
    cnt[, 2 * j - 1] <- 20L
    cnt[, 2 * j] <- rbinom(I, 20L, rbeta(I, theta[j] * p, theta[j] * (1 - p)))
  }
  cnt[1:10, 3] <- 0L; cnt[1:10, 4] <- 0L    # a population without calls
  b <- c(-3, -2.7, -2.6)
  obj <- function(b) utils.bayescan.objective(b, cnt, prior_odds = 5, chunk = 64L,
                                              gradient = FALSE)$value
  h <- 1e-5
  num <- vapply(1:J, function(j) {
    e <- replace(numeric(J), j, h)
    (obj(b + e) - obj(b - e)) / (2 * h)
  }, numeric(1))
  ana <- utils.bayescan.objective(b, cnt, prior_odds = 5, chunk = 64L)
  expect_equal(ana$gradient, num, tolerance = 1e-6)
  expect_equal(ana$value, obj(b))
  # chunk size does not change the result
  expect_equal(utils.bayescan.objective(b, cnt, prior_odds = 5, chunk = 1000L)$gradient,
               ana$gradient, tolerance = 1e-12)
})

test_that("utils.bayescan.tables match lgamma differences and stay exact for huge theta", {
  theta <- matrix(c(0.5, 40, 3e12), 3, 1)    # 3 alpha nodes, 1 population
  f <- c(0.2, 0.8)
  tabs <- utils.bayescan.tables(theta, f, nmax = 10)
  row <- function(a, p) a + 3 * (p - 1)
  # moderate theta: the sums equal the lgamma differences
  expect_equal(tabs$L[[1]][row(2, 1), 7], lgamma(6 + 40 * 0.2) - lgamma(40 * 0.2))
  expect_equal(tabs$H[[1]][1, 11], lgamma(0.5) - lgamma(10.5))
  # huge theta: exact sum of logs, where lgamma differences lose digits
  x <- 3e12 * 0.8
  expect_equal(tabs$L[[1]][row(3, 2), 11], sum(log(x + 0:9)), tolerance = 1e-15)
  # the reversed rows give the other allele, f = 1 - p
  expect_equal(tabs$L[[1]][tabs$perm[row(2, 1)], 7],
               lgamma(6 + 40 * 0.8) - lgamma(40 * 0.8))
  # derivative tables: d/dtheta of the same terms
  d <- utils.bayescan.tables(theta, f, nmax = 10, deriv = TRUE)
  h <- 1e-6
  num <- (lgamma(6 + (40 + h) * 0.2) - lgamma((40 + h) * 0.2) -
            lgamma(6 + (40 - h) * 0.2) + lgamma((40 - h) * 0.2)) / (2 * h)
  expect_equal(d$L[[1]][row(2, 1), 7], num, tolerance = 1e-7)
})

test_that("utils.bayescan.fit.beta stays within its bounds and the objective has no rounding minima", {
  skip_on_cran()
  set.seed(7)
  I <- 1500; beta <- c(-3.0, -3.5); theta <- exp(-beta)
  p <- runif(I, 0.05, 0.95)
  cnt <- matrix(NA_integer_, I, 4)
  for (j in 1:2) {
    cnt[, 2 * j - 1] <- 30L
    cnt[, 2 * j] <- rbinom(I, 30L, rbeta(I, theta[j] * p, theta[j] * (1 - p)))
  }
  fit <- utils.bayescan.fit.beta(cnt, n_fit = I)
  expect_equal(fit$convergence, 0)
  expect_true(all(fit$beta > -50 & fit$beta < 50))
  # the tables are exact for very large theta: the objective keeps rising as
  # beta falls far below the optimum (lgamma differences gave -5e5 at -30)
  obj <- function(b) utils.bayescan.objective(b, cnt, gradient = FALSE)$value
  vals <- vapply(c(-10, -20, -30, -45), function(b) obj(c(b, b)), numeric(1))
  expect_true(all(diff(vals) > 0))
  expect_true(vals[1] > obj(fit$beta))
  # the total differentiation is well determined even with two populations
  expect_equal(mean(fit$fst_pop), mean(1 / (1 + theta)), tolerance = 0.2)
})

test_that("utils.bayescan.ceiling finds the largest posterior over all count patterns", {
  all_patterns <- function(n) {
    g <- as.matrix(expand.grid(lapply(n, function(k) 0:k)))
    tot <- rowSums(g)
    g <- g[tot > 0 & tot < sum(n), , drop = FALSE]
    cnt <- matrix(0L, nrow(g), 2 * length(n))
    cnt[, seq(1, 2 * length(n), 2)] <- rep(n, each = nrow(g))
    cnt[, seq(2, 2 * length(n), 2)] <- g
    cnt
  }
  # two populations of 7 and 8 diploids: the fixed difference is the ceiling
  n <- c(14, 16)
  beta <- c(-2.9, -3.3)
  for (po in c(10, 100)) {
    brute <- max(utils.bayescan.posterior(all_patterns(n), beta,
                                          prior_odds = po)$prob)
    ce <- utils.bayescan.ceiling(n, beta, prior_odds = po)
    expect_equal(ce$prob, brute, tolerance = 1e-12)
    expect_equal(ce$min_q, 1 - brute, tolerance = 1e-12)
  }
  # three populations of unequal size and beta
  n <- c(6, 8, 4)
  beta <- c(-2.5, -3, -2)
  brute <- max(utils.bayescan.posterior(all_patterns(n), beta)$prob)
  expect_equal(utils.bayescan.ceiling(n, beta)$prob, brute, tolerance = 1e-12)
  # with equal n and beta the ordered splits reach the exhaustive maximum
  n <- rep(10, 5)
  beta <- rep(-3, 5)
  expect_equal(utils.bayescan.ceiling(n, beta, max_exact = 2)$prob,
               utils.bayescan.ceiling(n, beta)$prob, tolerance = 1e-12)
  # larger prior odds lower the ceiling
  expect_lt(utils.bayescan.ceiling(c(14, 16), c(-3, -3), prior_odds = 100)$prob,
            utils.bayescan.ceiling(c(14, 16), c(-3, -3), prior_odds = 10)$prob)
})
