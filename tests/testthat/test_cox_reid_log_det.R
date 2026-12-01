context("cox_reid_log_det")

test_that("Cox-Reid log_posterior and derivatives match finite differences across overflow and underflow regimes", {
  # Reference Cox-Reid log-posterior using R's log-modulus determinant
  refLogPost <- function(log_alpha, y, mu, x, prior_mean = 0, prior_sigmasq = 1, usePrior = FALSE) {
    alpha <- exp(log_alpha)
    w_diag <- 1 / (1 / mu + alpha)
    b <- crossprod(x, x * w_diag)
    log_det_b <- as.numeric(determinant(b, logarithm = TRUE)$modulus)
    ll <- sum(dnbinom(y, mu = mu, size = 1 / alpha, log = TRUE))
    cr <- -0.5 * log_det_b
    pr <- if (usePrior) -0.5 * (log_alpha - prior_mean)^2 / prior_sigmasq else 0
    ll + cr + pr
  }

  # 1) Small-cohort parity (non-overflowing) against optim() on exact log-posterior
  set.seed(1)
  m_small <- 10L
  x_small <- cbind(1, rep(c(0, 1), each = m_small / 2L))
  mu_small <- rep(50, m_small)
  y_small <- as.numeric(rnbinom(m_small, mu = mu_small, size = 1 / 0.2))
  wts_small <- matrix(1, nrow = 1L, ncol = m_small)
  res_small <- DESeq2:::fitDisp(
    ySEXP = matrix(y_small, nrow = 1L), xSEXP = x_small,
    mu_hatSEXP = matrix(mu_small, nrow = 1L), log_alphaSEXP = log(0.1),
    log_alpha_prior_meanSEXP = 0, log_alpha_prior_sigmasqSEXP = 1,
    min_log_alphaSEXP = log(1e-8), kappa_0SEXP = 1,
    tolSEXP = 1e-16, maxitSEXP = 100L, usePriorSEXP = FALSE,
    weightsSEXP = wts_small, useWeightsSEXP = FALSE,
    weightThresholdSEXP = 1e-2, useCRSEXP = TRUE
  )
  opt_small <- optim(
    log(0.1),
    function(p) -refLogPost(p, y_small, mu_small, x_small),
    method = "Brent", lower = -10, upper = 10, control = list(reltol = 1e-15)
  )$par
  expect_equal(as.numeric(res_small$log_alpha), opt_small, tolerance = 1e-6)

  # 2) Large paired design: D = 150 donors, N = 300 samples, p = 151
  set.seed(42)
  n_d <- 150L
  donor <- factor(rep(seq_len(n_d), each = 2L))
  cond <- factor(rep(c("A", "B"), times = n_d))
  x <- model.matrix(~ donor + cond)
  mu <- rep(10000, 2L * n_d)
  y <- as.numeric(rnbinom(2L * n_d, mu = mu, size = 1 / 0.01))
  wts <- matrix(1, nrow = 1L, ncol = length(y))
  ll_const <- sum(lgamma(y + 1) - y * log(mu))

  # Confirm raw det(b) overflows at alpha = 0.01 and underflows to 0 at alpha = 300
  b_overflow <- crossprod(x, x * (1 / (1 / mu + 0.01)))
  b_underflow <- crossprod(x, x * (1 / (1 / mu + 300)))
  expect_true(is.infinite(det(b_overflow)))
  expect_equal(det(b_underflow), 0)

  call_fitDisp <- function(la) {
    DESeq2:::fitDisp(
      ySEXP = matrix(y, nrow = 1L), xSEXP = x,
      mu_hatSEXP = matrix(mu, nrow = 1L), log_alphaSEXP = la,
      log_alpha_prior_meanSEXP = 0, log_alpha_prior_sigmasqSEXP = 1,
      min_log_alphaSEXP = log(1e-8), kappa_0SEXP = 1,
      tolSEXP = 1e-16, maxitSEXP = 0L, usePriorSEXP = FALSE,
      weightsSEXP = wts, useWeightsSEXP = FALSE,
      weightThresholdSEXP = 1e-2, useCRSEXP = TRUE
    )
  }

  # Check exact log-posterior + 1st & 2nd derivatives in BOTH overflow and underflow regimes
  h1 <- 1e-5
  h2 <- 2e-3
  for (alpha_test in c(0.01, 300)) {
    la <- log(alpha_test)
    r0 <- call_fitDisp(la)
    f0 <- refLogPost(la, y, mu, x)
    fd1 <- (refLogPost(la + h1, y, mu, x) - refLogPost(la - h1, y, mu, x)) / (2 * h1)
    fd2_d1 <- (call_fitDisp(la + h1)$initial_dlp - call_fitDisp(la - h1)$initial_dlp) / (2 * h1)
    fd2_f <- (refLogPost(la + h2, y, mu, x) - 2 * f0 + refLogPost(la - h2, y, mu, x)) / (h2^2)

    expect_true(is.finite(r0$initial_lp))
    expect_true(is.finite(r0$initial_dlp))
    expect_true(is.finite(r0$last_d2lp))
    expect_equal(as.numeric(r0$initial_lp), f0 + ll_const, tolerance = 1e-12)
    expect_equal(as.numeric(r0$initial_dlp), fd1, tolerance = 1e-7)
    expect_equal(as.numeric(r0$last_d2lp), fd2_d1, tolerance = 1e-7)
    expect_equal(as.numeric(r0$last_d2lp), fd2_f, tolerance = 1e-5)
  }

  # 3) Grid search must not be hijacked by det(b) == 0 underflow at high alpha
  disp_grid <- seq(log(1e-8), log(ncol(wts)), length.out = 20L)
  grid_res <- DESeq2:::fitDispGrid(
    ySEXP = matrix(y, nrow = 1L), xSEXP = x,
    mu_hatSEXP = matrix(mu, nrow = 1L), disp_gridSEXP = disp_grid,
    log_alpha_prior_meanSEXP = 0, log_alpha_prior_sigmasqSEXP = 1,
    usePriorSEXP = FALSE, weightsSEXP = wts, useWeightsSEXP = FALSE,
    weightThresholdSEXP = 1e-2, useCRSEXP = TRUE
  )
  alpha_grid <- exp(as.numeric(grid_res$log_alpha))
  expect_true(is.finite(alpha_grid))
  expect_true(alpha_grid > 0.003 && alpha_grid < 0.05)

  # 4) End-to-end estimateDispersionsGeneEst converges accurately (no maxit=100 / maxDisp collapse)
  n_g <- 6L
  ymat <- matrix(rnbinom(n_g * 2L * n_d, mu = 10000, size = 1 / 0.01), nrow = n_g, ncol = 2L * n_d)
  mode(ymat) <- "integer"
  dds <- DESeqDataSetFromMatrix(ymat, DataFrame(donor = donor, cond = cond), ~ donor + cond)
  sizeFactors(dds) <- rep(1, ncol(dds))
  dds <- estimateDispersionsGeneEst(dds, quiet = TRUE)

  expect_true(all(mcols(dds)$dispGeneIter < 100L))
  expect_true(all(mcols(dds)$dispGeneEst > 0.003 & mcols(dds)$dispGeneEst < 0.05))

  # 5) Non-SPD / rank-deficient design matrix hits log_det_sympd() == FALSE -> cr_term = R_NaN cleanly
  x_sing <- cbind(rep(1, m_small), rep(1, m_small))
  grid_small <- seq(log(1e-8), log(10), length.out = 20L)
  grid_sing <- DESeq2:::fitDispGrid(
    ySEXP = matrix(y_small, nrow = 1L), xSEXP = x_sing,
    mu_hatSEXP = matrix(mu_small, nrow = 1L), disp_gridSEXP = grid_small,
    log_alpha_prior_meanSEXP = 0, log_alpha_prior_sigmasqSEXP = 1,
    usePriorSEXP = FALSE, weightsSEXP = wts_small, useWeightsSEXP = FALSE,
    weightThresholdSEXP = 1e-2, useCRSEXP = TRUE
  )
  expect_length(as.numeric(grid_sing$log_alpha), 1L)
  expect_true(is.finite(as.numeric(grid_sing$log_alpha)))
})
