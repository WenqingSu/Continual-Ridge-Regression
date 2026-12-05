# Figure 13(c). Current-task cross-validation with increasing block sizes.
# Run with Source in RStudio or with Rscript. PDFs are written to fig_revision/ in the code folder.
files <- unlist(lapply(sys.frames(), function(frame) frame$ofile), use.names = FALSE)
if (!length(files)) {
  files <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
  files <- gsub("~+~", " ", files, fixed = TRUE)
}
here <- getwd()
if (length(files) && file.exists(tail(files, 1L))) here <- dirname(normalizePath(tail(files, 1L)))
if (!file.exists(file.path(here, "R", "plots.R"))) here <- dirname(here)
source(file.path(here, "R", "theory_block.R"), local = TRUE)
source(file.path(here, "R", "cross_validation.R"), local = TRUE)
source(file.path(here, "R", "plots.R"), local = TRUE)
folder <- file.path(here, "fig_revision")
dir.create(folder, showWarnings = FALSE)

n <- 100L
tasks <- seq_len(20L)
proportions <- tasks / length(tasks)
block_eigenvalue <- 5
signal <- 5
grid <- 1.05^(-50:50)
gamma_seq <- c(0.6, 1.2, 2.4)
set.seed(2711L)
results <- vector("list", length(gamma_seq))
for (g in seq_along(gamma_seq)) {
  gamma <- gamma_seq[g]
  p <- round(n * gamma)
  gammas <- rep(gamma, length(tasks))
  sd_x <- sqrt(1 + (block_eigenvalue - 1) * outer(seq_len(p), round(proportions * p), "<="))
  oracle_lambda <- lambda_ave_risk_mb(gammas, block_eigenvalue, proportions, signal, grid)

  repetitions <- 100L
  B <- 200L
  risk_oracle <- risk_cv <- matrix(0, repetitions, length(tasks))
  for (b in seq_len(repetitions)) {
    beta <- runif(p, -1, 1)
    beta <- beta / sqrt(sum(beta^2)) * sqrt(signal)
    risk <- cv_sequence(sd_x, beta, n, B, oracle_lambda, grid,
                        30000000L + 1000000L * g + 100L * b)
    risk_oracle[b, ] <- risk[, 1L]
    risk_cv[b, ] <- risk[, 2L]
    if (b %% 20 == 0) message("Cross-validation, gamma ", gamma, ", repetition ", b)
  }
  results[[g]] <- data.frame(gamma, task = tasks,
      oracle = colMeans(risk_oracle), validation = colMeans(risk_cv),
      oracle_se = apply(risk_oracle, 2, sd) / sqrt(repetitions),
      validation_se = apply(risk_cv, 2, sd) / sqrt(repetitions))
}

plot_comparison(do.call(rbind, results), file.path(folder, "case3_cv.pdf"),
                "Average risk", c("oracle", "validation"), c("Stepwise", "CV"),
                c("oracle_se", "validation_se"), line_style = "o",
                colors = rep(c("#397BA6", "#448C00", "#A26450"), 2))
