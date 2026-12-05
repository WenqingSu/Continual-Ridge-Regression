# Sample validation folds independently of the training and test data.
validation_folds <- function(n, seed, k = min(10L, n), splits = 3L) {
  data_seed <- .Random.seed
  on.exit(assign(".Random.seed", data_seed, envir = .GlobalEnv))
  set.seed(seed)
  fold_ids <- sort(rep_len(seq_len(k), n))
  replicate(splits, sample(fold_ids))
}

validation_penalty <- function(X, residual, gram, folds, grid) {
  loss <- numeric(length(grid))
  for (r in seq_len(ncol(folds))) {
    for (k in seq_len(max(folds[, r]))) {
      test <- which(folds[, r] == k)
      train <- which(folds[, r] != k)
      n_train <- length(train)
      # One eigendecomposition gives the validation predictions over the grid.
      if (ncol(X) < n_train) {
        X_train <- X[train, , drop = FALSE]
        e <- eigen(crossprod(X_train), symmetric = TRUE)
        test_basis <- X[test, , drop = FALSE] %*% e$vectors
        response <- crossprod(e$vectors, crossprod(X_train, residual[train]))
      } else {
        e <- eigen(gram[train, train, drop = FALSE], symmetric = TRUE)
        test_basis <- gram[test, train, drop = FALSE] %*% e$vectors
        response <- crossprod(e$vectors, residual[train])
      }
      coefficients <- drop(response) / outer(e$values, n_train * grid, "+")
      errors <- residual[test] - test_basis %*% coefficients
      loss <- loss + colSums(errors^2)
    }
  }
  grid[which.min(loss)]
}

validation_update <- function(X, gram, residual, center, penalty) {
  diag(gram) <- diag(gram) + nrow(X) * penalty
  factor <- chol(gram)
  weight <- backsolve(factor, forwardsolve(t(factor), residual))
  drop(center + crossprod(X, weight))
}

# Fit both penalty choices on the same sequence of training samples and test inputs.
cv_sequence <- function(sd_x, beta, n, B, oracle_lambda, grid, fold_seed) {
  tasks <- seq_along(oracle_lambda)
  p <- length(beta)
  beta_oracle <- beta_cv <- numeric(p)
  risk <- matrix(0, length(tasks), 2)
  X_test <- matrix(0, length(tasks) * B, p)
  for (t in tasks) {
    X <- sweep(matrix(rnorm(n * p), n), 2L, sd_x[, t], "*")
    y <- drop(X %*% beta) + rnorm(n)
    gram <- tcrossprod(X)
    residual <- drop(y - X %*% beta_cv)
    folds <- validation_folds(n, fold_seed + t)
    lambda_cv <- validation_penalty(X, residual, gram, folds, grid)
    beta_cv <- validation_update(X, gram, residual, beta_cv, lambda_cv)
    beta_oracle <- validation_update(X, gram, y - X %*% beta_oracle, beta_oracle, oracle_lambda[t])

    new_rows <- (t - 1L) * B + seq_len(B)
    X_test[new_rows, ] <- sweep(matrix(rnorm(B * p), B), 2L, sd_x[, t], "*")
    differences <- cbind(beta_oracle - beta, beta_cv - beta)
    predictions <- X_test[seq_len(t * B), , drop = FALSE] %*% differences
    risk[t, 1] <- mean(predictions[, 1L]^2)
    risk[t, 2] <- mean(predictions[, 2L]^2)
  }
  risk
}
