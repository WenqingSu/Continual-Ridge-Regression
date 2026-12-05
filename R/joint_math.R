# Select the pooled penalty on independent calibration designs. Average the exact
# quadratic risk over noise and over the original isotropic signal distribution.
calibrate_joint <- function(d, r2, grid, n, repetitions = 50L) {
  p <- nrow(d)
  tasks <- ncol(d)
  loss <- matrix(0, tasks, length(grid))
  for (j in seq_len(repetitions)) {
    gram <- matrix(0, p, p)
    for (t in 1:tasks) {
      x <- sweep(matrix(rnorm(n * p), n), 2, sqrt(d[, t]), "*")
      gram <- gram + crossprod(x)
      total <- n * t
      eig <- eigen(gram / total, symmetric = TRUE)
      spec <- pmax(eig$values, 0)
      test_weight <- drop(crossprod(eig$vectors^2, rowMeans(d[, 1:t, drop = FALSE])))
      denom <- outer(spec, grid, "+")^2
      terms <- outer(spec / total, (r2 / p) * grid^2, "+") / denom
      loss[t, ] <- loss[t, ] + drop(crossprod(test_weight, terms))
    }
  }
  grid[apply(loss, 1, which.min)]
}

# Evaluate both estimators on the same sequence of training and test samples.
joint_draw <- function(d, r2, n, B, continual, joint) {
  p <- nrow(d)
  tasks <- ncol(d)
  beta <- runif(p, -1, 1)
  beta <- beta * sqrt(r2 / sum(beta^2))
  previous <- numeric(p)
  total_gram <- matrix(0, p, p)
  total_xy <- numeric(p)
  test <- vector("list", tasks)
  risk <- matrix(0, tasks, 2)
  for (t in seq_len(tasks)) {
    x <- sweep(matrix(rnorm(n * p), n), 2, sqrt(d[, t]), "*")
    y <- drop(x %*% beta) + rnorm(n)
    test[[t]] <- sweep(matrix(rnorm(B * p), B), 2, sqrt(d[, t]), "*")
    gram <- crossprod(x)
    xy <- drop(crossprod(x, y))
    previous <- drop(solve(gram + diag(n * continual[t], p), xy + n * continual[t] * previous))
    total_gram <- total_gram + gram
    total_xy <- total_xy + xy
    fit_joint <- solve(total_gram + diag(n * t * joint[t], p), total_xy)
    error <- cbind(previous - beta, fit_joint - beta)
    losses <- vapply(test[seq_len(t)], function(z) colMeans((z %*% error)^2), numeric(2))
    risk[t, ] <- c(mean(losses[1, ]), mean(losses[2, ]))
  }
  risk
}
