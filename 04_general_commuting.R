# Figures 7 and 8. Continual ridge with general commuting covariance matrices.
# Run with Source in RStudio or with Rscript. PDFs go into fig_revision/ beside this script.
files <- unlist(lapply(sys.frames(), function(frame) frame$ofile), use.names = FALSE)
if (!length(files)) {
  files <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
  files <- gsub("~+~", " ", files, fixed = TRUE)
}
here <- getwd()
if (length(files) && file.exists(tail(files, 1L))) here <- dirname(normalizePath(tail(files, 1L)))
source(file.path(here, "R", "plots.R"), local = TRUE)
folder <- file.path(here, "fig_revision")
dir.create(folder, showWarnings = FALSE)

general_step <- function(d, gamma, lambda, bias, variance) {
  # Companion transform and diagonal resolvent terms in Theorem 2.
  equation <- function(m) lambda * m + gamma * mean(m * d / (1 + m * d)) - 1
  m <- uniroot(equation, c(0, 1 / lambda), tol = 1e-12)$root
  q <- 1 / (lambda * (1 + m * d))
  direction <- d * q^2
  mu <- 1 / ((1 + gamma * mean(d * q))^2 - gamma * mean((d * q)^2))
  sandwich <- function(profile) {
    q^2 * profile + gamma * mu * direction * mean(direction * profile)
  }
  # Evaluate the diagonal profiles of the squared bias and variance.
  # The innovation term is for noise of variance 1.
  noise <- gamma * (q - lambda * sandwich(1))
  list(bias = lambda^2 * sandwich(bias),
       variance = lambda^2 * sandwich(variance) + noise,
       single = lambda^2 * sandwich(1) + noise)
}

general_metrics <- function(loss, single, bias, variance) {
  tasks <- nrow(loss)
  current <- diag(loss)
  backward <- forward <- numeric(tasks)
  for (t in seq_len(tasks)[-1]) {
    old <- seq_len(t - 1L)
    backward[t] <- mean(loss[t, old] - current[old])
    forward[t] <- mean(current[2:t] - single[2:t])
  }
  cbind(Risk = rowMeans(loss, na.rm = TRUE), BWT = backward, FWT = forward,
        "Squared bias" = bias, Variance = variance)
}

general_theory <- function(covariance, n, grid = 1.05^(-50:50)) {
  p <- nrow(covariance)
  tasks <- ncol(covariance)
  loss <- matrix(NA_real_, tasks, tasks)
  lambda <- lambda_single <- single <- bias_risk <- variance_risk <- numeric(tasks)
  bias <- rep(1, p) # p * beta_j^2 = 1
  variance <- numeric(p)
  for (t in seq_len(tasks)) {
    seen <- covariance[, seq_len(t), drop = FALSE]
    target <- rowMeans(seen)
    d <- covariance[, t]
    fits <- lapply(grid, function(x) general_step(d, p / n, x, bias, variance))
    risk <- vapply(fits, function(x) mean(target * (x$bias + x$variance)), numeric(1))
    best <- which.min(risk)
    lambda[t] <- grid[best]
    bias <- fits[[best]]$bias
    variance <- fits[[best]]$variance
    loss[t, seq_len(t)] <- drop(crossprod(seen, bias + variance)) / p
    bias_risk[t] <- mean(target * bias)
    variance_risk[t] <- mean(target * variance)

    risk_single <- vapply(fits, function(x) mean(d * x$single), numeric(1))
    best_single <- which.min(risk_single)
    lambda_single[t] <- grid[best_single]
    single[t] <- risk_single[best_single]
  }
  list(lambda = lambda, lambda_single = lambda_single,
       metrics = general_metrics(loss, single, bias_risk, variance_risk))
}

general_draw <- function(covariance, beta, n, lambda, lambda_single, B = 200L) {
  tasks <- ncol(covariance)
  p <- length(beta)
  identity <- diag(p)
  loss <- matrix(NA_real_, tasks, tasks)
  single <- bias_risk <- variance_risk <- numeric(tasks)
  test <- vector("list", tasks)
  estimate <- estimate_mean <- numeric(p)
  for (t in seq_len(tasks)) {
    scale <- sqrt(covariance[, t])
    X <- sweep(matrix(rnorm(n * p), nrow = n), 2L, scale, "*")
    y <- drop(X %*% beta) + rnorm(n)
    gram <- crossprod(X) / n
    xy <- crossprod(X, y) / n
    factor <- chol(gram + lambda[t] * identity)
    rhs <- cbind(xy + lambda[t] * estimate, lambda[t] * (estimate_mean - beta))
    fit <- backsolve(factor, forwardsolve(t(factor), rhs))
    estimate <- fit[, 1L]
    estimate_mean <- beta + fit[, 2L]
    if (lambda_single[t] != lambda[t]) factor <- chol(gram + lambda_single[t] * identity)
    ridge <- backsolve(factor, forwardsolve(t(factor), xy))

    test[[t]] <- sweep(matrix(rnorm(B * p), nrow = B), 2L, scale, "*")
    errors <- cbind(estimate - beta, estimate_mean - beta, estimate - estimate_mean)
    per_task <- vapply(test[seq_len(t)], function(Z) colMeans((Z %*% errors)^2), numeric(3))
    loss[t, seq_len(t)] <- per_task[1L, ]
    bias_risk[t] <- mean(per_task[2L, ])
    variance_risk[t] <- mean(per_task[3L, ])
    single[t] <- mean((test[[t]] %*% (ridge - beta))^2)
  }
  general_metrics(loss, single, bias_risk, variance_risk)
}

# Draw the eigenvalues and regression coefficient in the common eigenbasis.
n <- 100L
tasks <- 20L
gamma_seq <- c(0.6, 1.2, 2.4)
p_max <- round(n * max(gamma_seq))
set.seed(20261127L)
spectrum <- matrix(runif(p_max * tasks, min = 1, max = 5), nrow = p_max)
signs <- sample(c(-1, 1), p_max, replace = TRUE)

results <- vector("list", length(gamma_seq))
for (i in seq_along(gamma_seq)) {
  gamma <- gamma_seq[i]
  p <- round(n * gamma)
  covariance <- spectrum[seq_len(p), , drop = FALSE]
  beta <- signs[seq_len(p)] / sqrt(p)
  theory <- general_theory(covariance, n)

  set.seed(20261128L + p)
  draws <- replicate(100L, general_draw(covariance, beta, n, theory$lambda, theory$lambda_single))
  results[[i]] <- data.frame(
    gamma = gamma, task = rep(seq_len(tasks), ncol(theory$metrics)),
    metric = rep(colnames(theory$metrics), each = tasks), theory = as.vector(theory$metrics),
    mean = as.vector(apply(draws, c(1, 2), mean)),
    mc_se = as.vector(apply(draws, c(1, 2), sd)) / sqrt(dim(draws)[3L]))
}

plot_case_panels(4L, do.call(rbind, results), folder)
