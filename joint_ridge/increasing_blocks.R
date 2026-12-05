# Figure 15(c). Continual and joint ridge with increasing block sizes.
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
source(file.path(here, "R", "joint_math.R"), local = TRUE)
source(file.path(here, "R", "plots.R"), local = TRUE)
folder <- file.path(here, "fig_revision")
dir.create(folder, showWarnings = FALSE)

n <- 100L
tasks <- 20L
r2 <- 5
delta <- 5
proportions <- seq_len(tasks) / tasks
gamma_seq <- c(0.6, 1.2, 2.4)
results <- vector("list", length(gamma_seq))
for (i in seq_along(gamma_seq)) {
  gamma <- gamma_seq[i]
  p <- round(n * gamma)
  gammas <- rep(gamma, tasks)
  d <- 1 + (delta - 1) * outer(seq_len(p), round(p * proportions), "<=")

  grid <- 1.05^(-50:50)
  continual <- lambda_ave_risk_mb(gammas, delta, proportions, r2, grid)
  set.seed(38000L + p)
  joint <- calibrate_joint(d, r2, grid, n)

  set.seed(45000L + p)
  ave <- pooled <- matrix(0, nrow = 100L, ncol = tasks)
  for (j in seq_len(nrow(ave))) {
    risk <- joint_draw(d, r2, n, B = 200L, continual = continual, joint = joint)
    ave[j, ] <- risk[, 1]
    pooled[j, ] <- risk[, 2]
  }
  results[[i]] <- data.frame(gamma, task = seq_len(tasks),
      continual = colMeans(ave), joint = colMeans(pooled),
      continual_se = apply(ave, 2, sd) / sqrt(nrow(ave)),
      joint_se = apply(pooled, 2, sd) / sqrt(nrow(pooled)))
}

plot_comparison(do.call(rbind, results), file.path(folder, "pooled3.pdf"), "Average risk",
                c("continual", "joint"), c("Continual", "Joint"), c("continual_se", "joint_se"))
