# Figure 14. Compare aligned and independently rotated block covariances.
# Run with Source in RStudio or with Rscript. PDFs are written to fig_revision/ in the code folder.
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

# Normalize the signs so that the R factor has positive diagonal entries.
random_basis <- function(p) {
  decomp <- qr(matrix(rnorm(p * p), p, p), tol = 0)
  q <- qr.Q(decomp)
  sweep(q, 2L, sign(diag(qr.R(decomp))), "*")
}

# At each task, choose the penalty minimizing the mean risk over tasks seen so far.
# Draws used for calibration are independent of the final simulation.
select_rotation_lambda <- function(spectra, bases, repetitions, n, r2, grid) {
  p <- nrow(spectra)
  tasks <- ncol(spectra)
  beta <- matrix(runif(p * repetitions, -1, 1), p, repetitions)
  beta <- sweep(beta, 2L, sqrt(r2 / colSums(beta^2)), "*")
  previous <- -beta  # Columns contain coefficient errors for individual calibration draws.
  covariance_sum <- matrix(0, p, p)
  penalties <- numeric(tasks)
  for (t in seq_len(tasks)) {
    u <- bases[[t]]
    s <- sqrt(spectra[, t])
    factor <- sweep(u, 2L, s, "*")
    covariance_sum <- covariance_sum + tcrossprod(factor)
    # Express the equally weighted prefix covariance in the current task basis.
    prefix <- crossprod(u, (covariance_sum / t) %*% u)
    diagonal <- diag(prefix)
    is_diagonal <- all(prefix[row(prefix) != col(prefix)] == 0)
    prior <- crossprod(u, previous)
    scores <- numeric(length(grid))
    trials <- vector("list", repetitions)

    for (b in seq_len(repetitions)) {
      x <- sweep(matrix(rnorm(n * p), n, p), 2L, s, "*")
      residual <- rnorm(n) - drop(x %*% prior[, b])
      # Diagonalize the smaller Gram matrix once for the entire penalty grid.
      if (p <= n) {
        eig <- eigen(crossprod(x), symmetric = TRUE)
        directions <- eig$vectors
        response <- crossprod(directions, crossprod(x, residual))
      } else {
        eig <- eigen(tcrossprod(x), symmetric = TRUE)
        directions <- crossprod(x, eig$vectors)
        response <- crossprod(eig$vectors, residual)
      }
      denominators <- outer(eig$values, n * grid, "+")
      errors <- prior[, b] + directions %*% (as.vector(response) / denominators)
      trials[[b]] <- errors
      # For each candidate, integrate (x_test' error)^2 over all seen tasks.
      if (is_diagonal) {
        scores <- scores + drop(crossprod(diagonal, errors^2))
      } else {
        scores <- scores + colSums(errors * (prefix %*% errors))
      }
    }

    best <- which.min(scores)
    penalties[t] <- grid[best]
    for (b in seq_len(repetitions)) previous[, b] <- trials[[b]][, best]
    previous <- u %*% previous  # Return the selected errors to original coordinates.
  }
  penalties
}

mc_se <- function(draws) apply(draws, 2, sd) / sqrt(nrow(draws))

n <- 100L
tasks <- 20L
gamma_seq <- c(0.6, 1.2, 2.4)
proportions <- seq_len(tasks) / tasks
delta <- 5
r2 <- 5
grid <- 1.05^(-50:50)
results <- vector("list", length(gamma_seq))
for (g in seq_along(gamma_seq)) {
  gamma <- gamma_seq[g]
  p <- round(n * gamma)
  d <- 1 + (delta - 1) * outer(seq_len(p), round(p * proportions), "<=")
  repetitions <- 100L
  B <- 200L

  # Fix one rotation sequence per dimension, with the first task aligned.
  aligned <- rep(list(diag(p)), tasks)
  set.seed(90700 + p)
  rotated <- aligned
  for (t in 2:tasks) rotated[[t]] <- random_basis(p)

  # Match the calibration draws but let each sequence select its own penalties.
  set.seed(25001 + p)
  lambda <- select_rotation_lambda(d, aligned, repetitions, n, r2, grid)
  set.seed(25001 + p)
  lambda_rot <- select_rotation_lambda(d, rotated, repetitions, n, r2, grid)

  set.seed(45000 + p)
  ave <- ave_rot <- bwt <- bwt_rot <- matrix(0, repetitions, tasks)
  for (j in seq_len(repetitions)) {
    beta <- runif(p, -1, 1)
    beta <- beta * sqrt(r2 / sum(beta^2))
    fit <- fit_rot <- numeric(p)
    test <- test_rot <- vector("list", tasks)
    current <- current_rot <- numeric(tasks)
    for (t in seq_len(tasks)) {
      x <- sweep(matrix(rnorm(n * p), n), 2, sqrt(d[, t]), "*")
      eps <- rnorm(n)
      y <- drop(x %*% beta) + eps
      test[[t]] <- sweep(matrix(rnorm(B * p), B), 2, sqrt(d[, t]), "*")
      fit <- drop(solve(crossprod(x) + diag(n * lambda[t], p),
                        crossprod(x, y) + n * lambda[t] * fit))

      x_rot <- tcrossprod(x, rotated[[t]])
      test_rot[[t]] <- tcrossprod(test[[t]], rotated[[t]])
      y_rot <- drop(x_rot %*% beta) + eps
      fit_rot <- drop(solve(crossprod(x_rot) + diag(n * lambda_rot[t], p),
                            crossprod(x_rot, y_rot) + n * lambda_rot[t] * fit_rot))

      risk <- vapply(test[seq_len(t)], function(z) mean((z %*% (fit - beta))^2), numeric(1))
      risk_rot <- vapply(test_rot[seq_len(t)], function(z) mean((z %*% (fit_rot - beta))^2), numeric(1))
      ave[j, t] <- mean(risk)
      ave_rot[j, t] <- mean(risk_rot)
      current[t] <- risk[t]
      current_rot[t] <- risk_rot[t]
      if (t > 1) {
        earlier <- seq_len(t - 1L)
        bwt[j, t] <- mean(risk[earlier] - current[earlier])
        bwt_rot[j, t] <- mean(risk_rot[earlier] - current_rot[earlier])
      }
    }
  }
  results[[g]] <- data.frame(gamma, task = seq_len(tasks),
      aligned = colMeans(ave), rotated = colMeans(ave_rot),
      aligned_se = mc_se(ave), rotated_se = mc_se(ave_rot),
      bwt = colMeans(bwt), bwt_rot = colMeans(bwt_rot),
      bwt_se = mc_se(bwt), bwt_rot_se = mc_se(bwt_rot))
  message("Rotation, gamma ", gamma)
}

rotation <- do.call(rbind, results)
plot_comparison(rotation, file.path(folder, "rotate_risk.pdf"), "Average risk",
                c("aligned", "rotated"), c("Aligned", "Rotated"), c("aligned_se", "rotated_se"))
plot_comparison(rotation, file.path(folder, "rotate_bwt.pdf"), "Backward transfer",
                c("bwt", "bwt_rot"), c("Aligned", "Rotated"), c("bwt_se", "bwt_rot_se"),
                position = "right")
