# Draw the simulated and theoretical curves with the plotting conventions of the paper.
curve_colors <- function(colors, ng) {
  if (ng <= 3L) return(colors[c(seq_len(ng), 3L + seq_len(ng))])
  c(colorRampPalette(colors[1:3])(ng), colorRampPalette(colors[4:6])(ng))
}

plot_comparison <- function(data, file, ylab, columns = c("theory", "mean"),
                            labels = c("Theor.", "Est."), se = c(NA, "mc_se"),
                            position = "topright", ticks = NULL, limits = NULL, line_style = "b",
                            colors = c("#8EC0ED", "#448C00", "#DB9781",
                                       "#25877E", "#ABCD59", "#A26450")) {
  gammas <- sort(unique(data$gamma))
  ng <- length(gammas)
  data <- data[order(data$task, data$gamma), ]
  tasks <- sort(unique(data$task))
  stopifnot(ng > 0L, identical(data$gamma, rep(gammas, length(tasks))))
  curves <- errors <- matrix(0, nrow = length(tasks), ncol = 2L * ng)
  for (i in 1:2) {
    idx <- (i - 1L) * ng + seq_len(ng)
    curves[, idx] <- matrix(data[[columns[i]]], ncol = ng, byrow = TRUE)
    if (!is.na(se[i])) errors[, idx] <- matrix(data[[se[i]]], ncol = ng, byrow = TRUE)
  }
  errors[is.na(errors)] <- 0  # A single replicate has no estimated standard error.
  stopifnot(all(is.finite(curves)), all(is.finite(errors)), all(errors >= 0))
  lower <- curves - 3 * errors
  upper <- curves + 3 * errors
  if (is.null(limits)) limits <- range(lower, upper, ticks)
  stopifnot(min(lower) >= limits[1], max(upper) <= limits[2])

  pdf(file, width = 8, height = 6.5)
  on.exit(dev.off())
  par(lwd = 4.5, cex.lab = 2.2, mar = c(4, 4.7, 0.3, 0.3))
  symbols <- rep(rep_len(c(2, 21, 4), ng), 2)
  types <- rep(1:2, each = ng)
  colors <- curve_colors(colors, ng)
  matplot(tasks, curves, type = "n", ylim = limits, xlab = "Task number",
          ylab = ylab, xaxt = "n", yaxt = "n", frame.plot = TRUE)
  for (j in seq_len(2L * ng)) {
    show <- errors[, j] > 0
    x <- tasks[show]
    lo <- lower[show, j]
    hi <- upper[show, j]
    segments(x, lo, x, hi, col = colors[j], lwd = 1.5)
    segments(x - 0.105, lo, x + 0.105, lo, col = colors[j], lwd = 1.5)
    segments(x - 0.105, hi, x + 0.105, hi, col = colors[j], lwd = 1.5)
  }
  matlines(tasks, curves, type = line_style, lty = types, pch = symbols,
           lwd = 4.5, col = colors, cex = 0.8)
  axis(1, cex.axis = 1.7, lwd = 4.5)
  if (is.null(ticks)) axis(2, cex.axis = 1.7, lwd = 4.5) else
    axis(2, at = ticks, labels = ticks, cex.axis = 1.7, lwd = 4.5)
  order_key <- as.vector(rbind(seq_len(ng), ng + seq_len(ng)))
  key <- paste0("gamma == ", rep(gammas, 2), "*' ", rep(labels, each = ng), "'")
  legend(position, legend = parse(text = key[order_key]), col = colors[order_key],
         lty = types[order_key], pch = symbols[order_key], lwd = 4.5,
         pt.cex = 0.8, cex = 1.3, bty = "o")
}

plot_case_panels <- function(case, data, folder) {
  if (case <= 3) {
    suffix <- c("_lam", "_incdelta_lam", "_incpai_lam")[case]
    names <- paste0("case", case, c(paste0(c("_ave", "_back", "_for"), suffix),
                                     "_squared_bias", "_variance"))
    if (case == 3) names[3] <- "case3_fwt"
    fwt <- "FWT (independent ridge)"
  } else {
    names <- paste0("general_", c("risk", "bwt", "fwt", "bias", "var"))
    fwt <- "FWT"
  }
  # Use the same limits and ticks for the two panels of each decomposition.
  components <- data[data$metric %in% c("Squared bias", "Variance"), ]
  ticks <- pretty(range(components$theory, components$mean, components$mean - 3 * components$mc_se,
                        components$mean + 3 * components$mc_se, na.rm = TRUE))
  limits <- range(ticks)
  # Space above the upper tick keeps its vertical label on the page.
  if (case <= 3) limits[2] <- limits[2] + 0.02 * diff(limits)
  metrics <- c("Risk", "BWT", fwt, "Squared bias", "Variance")
  titles <- c("Average risk", "Backward transfer", "Forward transfer", "Average bias", "Average variance")
  for (i in seq_along(names)) {
    position <- "topright"
    if (i == 2 && case == 3) position <- "right"
    if (i == 3 && case == 3) position <- "bottomleft"
    if (i == 2 && case == 4) position <- "bottomright"
    plot_comparison(data[data$metric == metrics[i], ], file.path(folder, paste0(names[i], ".pdf")),
                    titles[i], position = position, ticks = if (i >= 4) ticks,
                    limits = if (i >= 4) limits)
  }
}

# Average risk and backward transfer in Figures 9--11.
plot_small_penalty_panels <- function(original, k, folder) {
  suffix <- c("", "_incdelta", "_incpai")[k]
  gammas <- sort(unique(original$gamma[original$case == k]))
  ng <- length(gammas)
  colors <- c("#8EC0ED", "#448C00", "#DB9781", "#25877E", "#ABCD59", "#A26450")
  symbols <- rep(rep_len(c(2, 21, 4), ng), 2)
  types <- rep(1:2, each = ng)
  colors <- curve_colors(colors, ng)
  labels <- c(paste0("gamma == ", gammas, "*' Theor.'"),
              paste0("gamma == ", gammas, "*' Est.'"))

  for (i in 1:2) {
    metric <- c("Risk", "BWT")[i]
    data <- original[original$case == k & original$setting == "Small penalty" &
                       original$metric == metric, ]
    data <- data[order(data$gamma, data$task), ]
    curves <- cbind(matrix(data$theory, ncol = ng), matrix(data$mean, ncol = ng))
    file <- paste0("case", k, c("_ave", "_back")[i], suffix, "_smalllam.pdf")
    pdf(file.path(folder, file), width = 8, height = 6.5)
    par(lwd = 4.5, cex.lab = 2.2, mar = c(4, 4.7, 0.3, 0.3))
    matplot(seq_len(nrow(curves)), curves, type = "b", pch = symbols, lty = types,
            lwd = 4.5, col = colors, cex = 0.8, xlab = "Task number",
            ylab = c("Average risk", "Backward transfer")[i],
            xaxt = "n", yaxt = "n", frame.plot = TRUE)
    axis(1, cex.axis = 1.7, lwd = 4.5)
    axis(2, cex.axis = 1.7, lwd = 4.5)
    two_columns <- k == 3 && i == 2
    key <- if (two_columns) seq_len(2L * ng) else as.vector(rbind(seq_len(ng), ng + seq_len(ng)))
    legend(if (two_columns) "top" else "topright", legend = parse(text = labels[key]),
           col = colors[key], lty = types[key], pch = symbols[key], lwd = 4.5,
           pt.cex = 0.8, cex = 1.3, bty = "o", ncol = if (two_columns) 2 else 1)
    dev.off()
  }
}
