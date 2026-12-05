# loss[[t]][s] is the risk on task s after training on task t.
transfer_metrics <- function(loss, single) {
  tasks <- seq_along(loss)
  current <- vapply(tasks, function(t) loss[[t]][t], numeric(1))
  bwt <- numeric(length(tasks))
  for (t in tasks[-1]) {
    previous <- seq_len(t - 1L)
    bwt[t] <- mean(loss[[t]][previous] - current[previous])
  }
  fwt <- c(0, cumsum((current - single)[-1]) / seq_along(tasks[-1]))
  cbind(Risk = vapply(loss, mean, numeric(1)), BWT = bwt, `FWT (independent ridge)` = fwt)
}

# Summarize the same simulation runs for each displayed curve.
curve_summary <- function(theory, draws) {
  data.frame(task = seq_len(nrow(theory)), metric = rep(colnames(theory), each = nrow(theory)),
             theory = as.vector(theory), mean = as.vector(apply(draws, 2:3, mean)),
             mc_se = as.vector(apply(draws, 2:3, sd)) / sqrt(dim(draws)[1]))
}

# Fit one sequence of tasks and evaluate the fitted coefficients on their test samples.
simulate_sequence <- function(n, B, sd_x, beta, lambda, single, decompose) {
  tasks <- seq_along(lambda)
  p <- length(beta)
  estimate <- mean_fit <- numeric(p)
  test <- loss <- vector("list", length(tasks))
  single_loss <- numeric(length(tasks))
  if (decompose) squared_bias <- variance <- numeric(length(tasks))
  for (t in tasks) {
    X <- sweep(matrix(rnorm(n * p), n), 2, sd_x[, t], "*")
    y <- drop(X %*% beta) + rnorm(n)
    gram <- crossprod(X) / n
    response <- crossprod(X, y) / n
    system <- gram
    diag(system) <- diag(gram) + lambda[t]
    rhs <- response + lambda[t] * estimate
    if (decompose) {
      # Propagate a second fit on the same design with noiseless responses.
      rhs <- cbind(rhs, gram %*% beta + lambda[t] * mean_fit)
    }
    coef <- solve(system, rhs)
    estimate <- coef[, 1]
    diag(system) <- diag(gram) + single[t]
    ridge <- solve(system, response)

    test[[t]] <- sweep(matrix(rnorm(B * p), B), 2, sd_x[, t], "*")
    loss[[t]] <- vapply(test[seq_len(t)], function(z) mean((z %*% (estimate - beta))^2),
                        numeric(1))
    single_loss[t] <- mean((test[[t]] %*% (ridge - beta))^2)
    if (decompose) {
      mean_fit <- coef[, 2]
      errors <- cbind(mean_fit - beta, estimate - mean_fit)
      losses <- vapply(test[seq_len(t)], function(z) colMeans((z %*% errors)^2), numeric(2))
      averages <- rowMeans(losses)
      squared_bias[t] <- averages[1]
      variance[t] <- averages[2]
    }
  }
  metrics <- transfer_metrics(loss, single_loss)
  if (decompose) metrics <- cbind(metrics, `Squared bias` = squared_bias, Variance = variance)
  metrics
}
