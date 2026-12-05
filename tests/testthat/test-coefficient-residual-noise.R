coefficient_noise_fixture <- function() {
  X <- cbind(c(-1, 0, 1, 2, -2), c(0, 1, -1, 0.5, 2))
  Y <- matrix(c(0.4, -0.2, 0.6, 0.9, -0.7,
                1.1, -0.4, 0.2, -0.3, 0.8,
                -0.1, 0.7, 0.4, -0.5, 0.2), nrow = 5)
  sigma2 <- c(0.2, 1.3, 0.6)
  prior_var <- 0.4
  d <- colSums(X^2)
  shat2 <- outer(1 / d, sigma2)
  bhat <- crossprod(X, Y) / d
  post_var <- 1 / (1 / prior_var + 1 / shat2)
  post_mean <- post_var * bhat / shat2
  lbf <- rowSums(dnorm(bhat, sd = sqrt(prior_var + shat2), log = TRUE) -
                  dnorm(bhat, sd = sqrt(shat2), log = TRUE))
  alpha <- exp(lbf - max(lbf))
  alpha <- alpha / sum(alpha)
  obj <- structure(list(
    L = 1L, G_prior = structure(list(NULL), class = "mixture_normal"),
    alpha = list(alpha), fitted_wc = list(post_mean),
    fitted_wc2 = list(post_var), lBF = list(lbf), sigma2 = sigma2,
    residual_noise = "per_coefficient"
  ), class = "susiF")
  # Directly average conditional residual moments over the possible SNPs.
  rss <- vapply(seq_len(ncol(Y)), function(k) {
    sum(vapply(seq_len(ncol(X)), function(j) {
      alpha[j] * (sum((Y[, k] - X[, j] * post_mean[j, k])^2) +
                    d[j] * post_var[j, k])
    }, 0))
  }, 0)
  kl <- sum(alpha * (log(alpha * ncol(X)) +
                      rowSums(log(prior_var / post_var) - 1 +
                                (post_var + post_mean^2) / prior_var) / 2))
  list(obj = obj, X = X, Y = Y, rss = rss, kl = kl)
}

test_that("vector Gaussian likelihood and KL match an exact normal SER", {
  z <- coefficient_noise_fixture()
  obj <- z$obj
  variance <- obj$sigma2
  expected <- sum(vapply(seq_len(ncol(z$Y)), function(k) {
    -nrow(z$Y) / 2 * log(2 * pi * variance[k]) - z$rss[k] / (2 * variance[k])
  }, 0))
  expect_equal(fsusieR:::.fs_expected_residual_ss(obj, z$Y, z$X), z$rss)
  expect_equal(get_ER2(obj, z$Y, z$X), sum(z$rss))
  expect_equal(Eloglik(obj, z$Y, z$X), expected)
  expect_equal(loglik_SFR_post(obj, 1, z$Y, z$X), expected)
  observed_kl <- cal_KL_l(obj, 1, z$X, z$Y[, 1:2], z$Y[, 3],
                          list(1:2, 3L))
  expect_equal(observed_kl, z$kl, tolerance = 1e-12)
  log_null <- sum(vapply(seq_len(ncol(z$Y)), function(k) {
    sum(dnorm(z$Y[, k], sd = sqrt(variance[k]), log = TRUE))
  }, 0))
  expected_marginal <- log_null + log(mean(exp(obj$lBF[[1]])))
  expect_equal(loglik_SFR(obj, 1, z$Y, z$X, list(1:2, 3L)),
               expected_marginal)
  expect_equal(expected - observed_kl, expected_marginal)
})

test_that("coefficient variance M step includes posterior uncertainty", {
  z <- coefficient_noise_fixture()
  sigma2 <- estimate_residual_variance(z$obj, z$Y, z$X)
  expect_equal(sigma2, z$rss / nrow(z$Y))
  point_rss <- colSums((z$Y - z$X %*% get_post_F(z$obj))^2)
  expect_true(all(sigma2 > point_rss / nrow(z$Y)))
  updated <- update_residual_variance(z$obj, sigma2)
  expect_gte(Eloglik(updated, z$Y, z$X), Eloglik(z$obj, z$Y, z$X))
  z$obj$residual_noise <- "constant"
  expect_equal(estimate_residual_variance(z$obj, z$Y, z$X),
               mean(z$rss) / nrow(z$Y))
  z$obj$residual_noise <- "per_coefficient"
  z$obj$fitted_wc[[1]][] <- 0
  z$obj$fitted_wc2[[1]][] <- 0
  expect_true(all(estimate_residual_variance(z$obj, z$Y * 0, z$X) > 0))
})

test_that("variance vectors are validated rather than recycled across columns", {
  z <- coefficient_noise_fixture()
  for (bad in list(c(1, 2), c(1, NA, 2), c(1, 0, 2), c(1, Inf, 2))) {
    expect_error(cal_Bhat_Shat(z$Y, z$X, sigma2 = bad), "sigma2")
  }
  expect_error(susiF(z$Y, z$X, residual_noise = "per_coefficient",
                     residual_variance = 1), "requires.*constant")
})

test_that("one-effect fits iterate independent noise variances to convergence", {
  set.seed(271)
  n <- 80L
  X <- matrix(rnorm(n * 4), nrow = n)
  wc <- sweep(matrix(rnorm(n * 8), nrow = n), 2,
              sqrt(c(0.03, 0.06, 0.12, 0.3, 0.5, 0.9, 1.4, 2.5)), "*")
  wc <- wc + tcrossprod(X[, 1], c(0.7, 0.4, 0, 0.6, 0, 0, 0.2, 0.8))
  template <- wavethresh::wd(rep(0, 8), filter.number = 10,
                             family = "DaubLeAsymm")
  Y <- t(apply(wc, 1, function(row) {
    template$D <- row[1:7]
    template$C[length(template$C)] <- row[8]
    wavethresh::wr(template)
  }))
  for (prior in c("mixture_normal", "mixture_normal_per_scale")) {
    fit <- suppressWarnings(susiF(Y, X, L = 1, prior = prior,
                                  residual_noise = "per_coefficient",
                                  post_processing = "none", filter_cs = FALSE,
                                  nullweight = 1, e = 0, cal_obj = TRUE,
                                  maxit = 60, tol = 1e-6, verbose = FALSE))
    expect_length(fit$sigma2, 8L)
    expect_true(all(is.finite(fit$sigma2) & fit$sigma2 > 0))
    expect_gt(max(fit$sigma2) / min(fit$sigma2), 10)
    expect_gt(length(fit$ELBO), 1L)
    expect_true(all(is.finite(fit$ELBO)))
    expect_gte(min(diff(fit$ELBO)), -1e-7)
    expect_lt(fit$check, 1e-6)
    transformed <- DWT2(colScale(Y, scale = FALSE))
    transformed <- cbind(transformed$D, transformed$C)
    expected_sigma2 <- fsusieR:::.fs_expected_residual_ss(
      fit, transformed, colScale(X)) / n
    expect_equal(unname(fit$sigma2), unname(expected_sigma2), tolerance = 1e-10)
  }
})

test_that("multiple effects retain valid KLs across noise variance updates", {
  set.seed(814)
  X <- matrix(rnorm(60 * 5), nrow = 60)
  Y <- tcrossprod(X[, 1], c(1, 1, 0, 0, -1, -1, 0, 0)) +
    tcrossprod(X[, 2], rep(0.4, 8)) + matrix(rnorm(60 * 8), 60)
  fit <- suppressWarnings(susiF(
    Y, X, L = 3, L_start = 3, greedy = FALSE, backfit = FALSE,
    residual_noise = "per_coefficient", post_processing = "none",
    filter_cs = FALSE, nullweight = 1, e = 0, cal_obj = TRUE,
    maxit = 30, verbose = FALSE
  ))
  expect_length(fit$sigma2, 8L)
  expect_true(all(is.finite(fit$KL)))
  expect_gte(min(fit$KL), -1e-8)
  expect_gt(length(fit$ELBO), 1L)
  expect_gte(min(diff(fit$ELBO)), -1e-7)
  W <- DWT2(colScale(Y, scale = FALSE))
  expect_equal(tail(fit$ELBO, 1),
               Eloglik(fit, cbind(W$D, W$C), colScale(X)) - sum(fit$KL))
})

test_that("one requested iteration still fits a coefficient-noise posterior", {
  set.seed(94)
  X <- matrix(rnorm(30 * 3), 30)
  Y <- matrix(rnorm(30 * 8), 30)
  fit <- suppressWarnings(susiF(
    Y, X, L = 1, maxit = 1, residual_noise = "per_coefficient",
    post_processing = "none", filter_cs = FALSE, verbose = FALSE
  ))
  expect_true(all(is.finite(unlist(fit$alpha))))
  expect_true(all(is.finite(unlist(fit$lBF))))
  expect_length(fit$sigma2, 8L)
})

test_that("default noise is per coefficient and fixed scalar calls remain valid", {
  set.seed(95)
  X <- matrix(rnorm(30 * 3), 30)
  Y <- matrix(rnorm(30 * 8), 30)
  fit_args <- list(Y = Y, X = X, L = 1, maxit = 2,
                   post_processing = "none", filter_cs = FALSE, verbose = FALSE)
  fit_default <- suppressWarnings(do.call(susiF, fit_args))
  fit_explicit <- suppressWarnings(do.call(susiF, c(
    fit_args, list(residual_noise = "per_coefficient"))))
  expect_identical(fit_default$residual_noise, "per_coefficient")
  expect_length(fit_default$sigma2, ncol(Y))
  expect_equal(fit_default$sigma2, fit_explicit$sigma2)
  expect_equal(fit_default$alpha, fit_explicit$alpha)

  fit_fixed <- suppressWarnings(do.call(susiF, c(
    fit_args, list(residual_variance = 0.37))))
  expect_identical(fit_fixed$residual_noise, "constant")
  expect_equal(fit_fixed$sigma2, 0.37, tolerance = 0)
  expect_true(fit_fixed$residual_variance_fixed)

  fit_constant <- suppressWarnings(do.call(susiF, c(
    fit_args, list(residual_noise = "constant"))))
  expect_identical(fit_constant$residual_noise, "constant")
  expect_length(fit_constant$sigma2, 1L)
})
