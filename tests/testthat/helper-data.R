# Test data built in base R, so that the tests do not need simstandard.
# The model (the same one the tests have always used):
#   X =~ 0.7 * X_1 + 0.5 * X_2 + 0.8 * X_3
#   Y =~ 0.7 * Y_1 + 0.5 * Y_2 + 0.8 * Y_3
#   Y ~ 0.6 * X
# with standardized composites X_Composite and Y_Composite (unit-weighted
# sums of each latent variable's indicators). test-main.R checks the
# matrix against simstandard::sim_standardized_matrices() when simstandard
# is installed.

model <- "
X =~ 0.7 * X_1 + 0.5 * X_2 + 0.8 * X_3
Y =~ 0.7 * Y_1 + 0.5 * Y_2 + 0.8 * Y_3
Y ~ 0.6 * X
"

model_correlations <- function() {
  loadings <- c(0.7, 0.5, 0.8)
  v_obs <- c("X_1", "X_2", "X_3", "Y_1", "Y_2", "Y_3")
  v_lat <- c("X", "Y")
  v_comp <- c("X_Composite", "Y_Composite")

  # Latent correlations
  Phi <- matrix(c(1, 0.6, 0.6, 1), 2, dimnames = list(v_lat, v_lat))

  # Indicators and latent variables expressed in terms of the latent variables
  Lambda <- rbind(
    cbind(c(loadings, 0, 0, 0), c(0, 0, 0, loadings)),
    diag(2)
  )
  dimnames(Lambda) <- list(c(v_obs, v_lat), v_lat)
  Sigma <- Lambda %*% Phi %*% t(Lambda)
  diag(Sigma) <- 1

  # Composites are sums of their indicators
  W <- rbind(
    diag(8),
    c(1, 1, 1, 0, 0, 0, 0, 0),
    c(0, 0, 0, 1, 1, 1, 0, 0)
  )
  dimnames(W) <- list(c(v_obs, v_lat, v_comp), c(v_obs, v_lat))
  stats::cov2cor(W %*% Sigma %*% t(W))
}

R_all <- model_correlations()

# Random standardized cases with correlations R_all (R_all is singular
# because composites are sums of indicators, so eigen() instead of chol()).
sim_cases <- function(n) {
  e <- eigen(R_all, symmetric = TRUE)
  L <- e$vectors %*% diag(sqrt(pmax(e$values, 0)))
  z <- matrix(stats::rnorm(n * ncol(R_all)), n) %*% t(L)
  colnames(z) <- colnames(R_all)
  as.data.frame(z)
}

# Randomly generated case
d <- sim_cases(1)

v_dep <- c("X_1", "X_2", "X_3",
           "Y_1", "Y_2", "Y_3")
v_ind_composites <- c("X_Composite", "Y_Composite")
v_ind <- NULL
v_all <- c(v_ind, v_ind_composites, v_dep)
R <- R_all[v_all, v_all, drop = FALSE]
