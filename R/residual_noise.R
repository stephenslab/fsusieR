# Expand a scalar variance without silently recycling a missized vector.
.fs_residual_variances <- function(sigma2, n_coefficient) {
  if (!is.numeric(sigma2) ||
      !(length(sigma2) %in% c(1L, n_coefficient)) ||
      any(!is.finite(sigma2)) || any(sigma2 <= 0)) {
    stop("`sigma2` must be finite and positive, with length 1 or ncol(Y)")
  }
  rep_len(as.numeric(sigma2), n_coefficient)
}

# E_q[sum_i (Y_ik - (XB)_ik)^2], retaining the coefficient dimension.
# Includes uncertainty in both SNP assignment and conditional effect sizes.
.fs_expected_residual_ss <- function(obj, Y, X) {
  d <- colSums(X^2)
  rss <- colSums((Y - X %*% get_post_F(obj))^2)
  for (l in seq_len(obj$L)) {
    effect_mean <- get_post_F(obj, l)
    effect_second <- get_post_F2(obj, l)
    rss <- rss - colSums((X %*% effect_mean)^2) +
      colSums(d * effect_second)
  }
  rss
}

.fs_gaussian_expected_loglik <- function(residual_ss, n, sigma2) {
  variance <- .fs_residual_variances(sigma2, length(residual_ss))
  -0.5 * sum(n * log(2 * pi * variance) + residual_ss / variance)
}
