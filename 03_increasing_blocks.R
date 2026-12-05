# Increasing block sizes: Figures 5, 6 and 11.
# Run with Source in RStudio or with Rscript. PDFs are written to fig_revision/ in the code folder.
files <- unlist(lapply(sys.frames(), function(frame) frame$ofile), use.names = FALSE)
if (!length(files)) {
  files <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
  files <- gsub("~+~", " ", files, fixed = TRUE)
}
here <- getwd()
if (length(files) && file.exists(tail(files, 1L))) here <- dirname(normalizePath(tail(files, 1L)))
source(file.path(here, "R", "theory_block.R"), local = TRUE)
source(file.path(here, "R", "case_math.R"), local = TRUE)
source(file.path(here, "R", "plots.R"), local = TRUE)
folder <- file.path(here, "fig_revision")
dir.create(folder, showWarnings = FALSE)

tasks <- seq_len(20L)
n <- 100L
gamma_seq <- c(0.6, 1.2, 2.4)
fraction <- tasks / length(tasks)
block_eigenvalue <- 5
signal <- 5

set.seed(2)
continual <- single <- matrix(NA_real_, length(tasks), length(gamma_seq))
rows <- list()
for (setting in c("Main", "Small penalty")) {
  for (g in seq_along(gamma_seq)) {
    gamma <- gamma_seq[g]
    gammas <- rep(gamma, length(tasks))
    p <- as.integer(n * gamma)
    sd_x <- sqrt(1 + (block_eigenvalue - 1) *
                   outer(seq_len(p), round(fraction * p), "<="))
    components <- function(s, lam) {
      multiple_block_components_v(gammas[s], lam, block_eigenvalue, fraction[s], signal)
    }

    # Select continual and single-task penalties on the same grid.
    if (setting == "Main") {
      grid <- 1.05^(-50:50)
      continual[, g] <- lambda_ave_risk_mb(gammas, block_eigenvalue, fraction, signal, grid)
      single[, g] <- vapply(tasks, function(t) {
        current <- vapply(grid, function(lam) components(t, lam)$risk, numeric(1))
        grid[which.min(current)]
      }, numeric(1))
    }
    lambda <- if (setting == "Main") continual[, g] else continual[, g] / 20

    successive <- lapply(tasks, function(t) components(seq_len(t), lambda[seq_len(t)]))
    standalone <- vapply(tasks, function(t) components(t, single[t, g])$risk, numeric(1))
    theory <- transfer_metrics(lapply(successive, "[[", "risk"), standalone)
    if (setting == "Main") {
      theory <- cbind(theory,
                      `Squared bias` = vapply(successive, function(x) mean(x$bias), numeric(1)),
                      Variance = vapply(successive, function(x) mean(x$variance), numeric(1)))
    }

    repetitions <- 100L
    B <- 200L   # independent test inputs per task
    draws <- array(0, c(repetitions, length(tasks), ncol(theory)),
                   dimnames = list(NULL, NULL, colnames(theory)))
    for (b in seq_len(repetitions)) {
      beta <- runif(p, -1, 1)
      beta <- beta / sqrt(sum(beta^2)) * sqrt(signal)
      draws[b, , ] <- simulate_sequence(n, B, sd_x, beta, lambda, single[, g], setting == "Main")
    }
    rows[[length(rows) + 1L]] <- data.frame(case = 3L, gamma, setting, curve_summary(theory, draws))
    message(setting, ", gamma = ", gamma, " complete")
  }
}

results <- do.call(rbind, rows)
plot_case_panels(3L, results[results$setting == "Main", ], folder)
plot_small_penalty_panels(results, 3L, folder)
fwt <- results[results$setting == "Small penalty" & results$metric == "FWT (independent ridge)", ]
plot_comparison(fwt, file.path(folder, "case3_for_incpai_smalllam.pdf"), "Forward transfer",
                se = c(NA, NA), position = "bottomleft")
