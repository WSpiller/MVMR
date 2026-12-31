library(MVMR)

# snpcov_mvmr() should agree with the covariance matrix of the slopes from
# regressing the exposures jointly on each variant (with an intercept)
set.seed(12345)
n <- 1000
G <- sapply(c(0.1, 0.3, 0.5), function(p) rbinom(n, 2, p))
U <- rnorm(n)
X <- cbind(
  X1 = drop(G %*% c(0.2, 0.1, 0)) + U + rnorm(n),
  X2 = drop(G %*% c(0, 0.1, 0.2)) + U + rnorm(n)
)

expected <- lapply(seq_len(ncol(G)), function(i) {
  slopes <- c(2, 4)
  # vcov() divides the residual cross-products by n - 2, snpcov_mvmr() by n
  unname(vcov(lm(X ~ G[, i]))[slopes, slopes]) * (n - 2) / n
})

stopifnot(all.equal(snpcov_mvmr(G, X), expected))
stopifnot(all.equal(snpcov_mvmr(as.data.frame(G), as.data.frame(X)), expected))

# The result should not depend on which allele is counted
stopifnot(all.equal(snpcov_mvmr(2 - G, X), expected))
