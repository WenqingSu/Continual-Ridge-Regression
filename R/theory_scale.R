# Theoretical risk under isotropic covariances with task-dependent scales.

scale_tm <- function(gammas, deltas, z){
  m <- ((deltas*(1-gammas)-z)-sqrt((deltas*(1-gammas)-z)^2-4*deltas*gammas*z))/(2*gammas*deltas*z)
  return(gammas*m-(1-gammas)/z)
}

# scale_mu_v[t] = mu(t, ...)
scale_mu_v <- function(gammas, deltas, lambdas){
  return(1/((1+gammas*deltas/(lambdas*(1+scale_tm(gammas, deltas, -lambdas)*deltas)))^2-
              gammas*deltas^2/(lambdas^2*(1+scale_tm(gammas, deltas, -lambdas)*deltas)^2)))
}

# scale_a_t_v[t, s] =  a_t(t, ..., deltas[s])
scale_a_t_v <- function(gammas, deltas, lambdas){
  res <- outer(deltas, deltas)
  weighted <- cumprod(rev(lambdas^2 * (1 + scale_tm(gammas, deltas, -lambdas) * deltas)^2))
  return(res/rev(weighted))
}

# scale_a_tl_v[t, l] = a_tl(t, l, ...)   t < l
scale_a_tl_v <- function(gammas, deltas, lambdas){
  tt <- length(gammas)
  res <- outer(deltas, deltas)
  tmp <- lambdas^2 * (1 + scale_tm(gammas, deltas, -lambdas) * deltas)^2
  weighted <- cumprod(tmp)
  weighted_m <- matrix(rep(weighted, tt), nrow = tt, byrow = TRUE) / cumprod(c(1, tmp[-tt]))
  return(res/weighted_m)
}

# scale_b_t_v[t, s] =  b_t(t, ..., deltas[s])
scale_b_t_v <- function(gammas, deltas, lambdas){
  tmp <- lambdas * (1 + scale_tm(gammas, deltas, -lambdas) * deltas)
  res <- outer(tmp, deltas)
  weighted <- cumprod(rev(lambdas^2 * (1 + scale_tm(gammas, deltas, -lambdas) * deltas)^2))
  return(res/rev(weighted))
}

# scale_b_tl_v[t, l] = b_tl(t, l, ...)   t < l
scale_b_tl_v <- function(gammas, deltas, lambdas){
  tt <- length(gammas)
  tmp1 <- (1 + scale_tm(gammas, deltas, -lambdas) * deltas)
  res <- outer(lambdas * tmp1, deltas)
  tmp <- lambdas^2 *tmp1^2
  weighted <- cumprod(tmp)
  weighted_m <- matrix(rep(weighted, tt), nrow = tt, byrow = TRUE) / cumprod(c(1, tmp[-tt]))
  return(res/weighted_m)
}

# scale_c_t_v[t, s] = c_t(t, ..., deltas[s])
scale_c_t_v <- function(gammas, deltas, lambdas){
  tt <- length(gammas)
  res <- matrix(rep(deltas, tt), nrow = tt, byrow = TRUE)
  weighted <- cumprod(rev(lambdas^2 * (1 + scale_tm(gammas, deltas, -lambdas) * deltas)^2))
  return(res/rev(weighted))
}

# scale_c_tl_v[t, l] = c_tl(t, l, ...) t < l
scale_c_tl_v <- function(gammas, deltas, lambdas){
  tt <- length(gammas)
  res <- matrix(rep(deltas, tt), nrow = tt, byrow = TRUE)
  tmp <- lambdas^2 * (1 + scale_tm(gammas, deltas, -lambdas) * deltas)^2
  weighted <- cumprod(tmp)
  weighted_m <- matrix(rep(weighted, tt), nrow = tt, byrow = TRUE) / cumprod(c(1, tmp[-tt]))
  return(res/weighted_m)
}

# Theoretical bias-variance decomposition for the isotropic multiple-scale case.
#
# The simulations use unit noise variance, so SNR equals the squared signal norm.
multiple_scale_components_v <- function(gammas, lambdas, deltas, SNR, noise_var = 1){
  tt <- length(gammas)
  stopifnot(length(lambdas) == tt, length(deltas) == tt)

  mu_value <- scale_mu_v(gammas, deltas, lambdas)
  tmp <- gammas * mu_value
  a_t_value <- scale_a_t_v(gammas, deltas, lambdas)
  a_tl_value <- scale_a_tl_v(gammas, deltas, lambdas)
  b_t_value <- scale_b_t_v(gammas, deltas, lambdas)
  b_tl_value <- scale_b_tl_v(gammas, deltas, lambdas)
  c_t_value <- scale_c_t_v(gammas, deltas, lambdas)
  c_tl_value <- scale_c_tl_v(gammas, deltas, lambdas)

  rho <- matrix(0, tt, tt)
  for (t in tt:1){
    rho[t, ] <- a_t_value[t, ]
    if (t < tt){
      rho[t, ] <- rho[t, ] +
        colSums(
          tmp[(t + 1):tt] *
            a_tl_value[t, (t + 1):tt] *
            rho[(t + 1):tt, , drop = FALSE]
        )
    }
  }

  # Btt[s] is the factor multiplying r^2 * prod(lambda)^2
  # when the estimator after task tt is evaluated on task s.
  Btt <- c_t_value[1, ] +
    colSums(tmp * rho * c_tl_value[1, ])

  rho1 <- matrix(0, tt, tt)
  if (tt == 1){
    rho2 <- matrix(0, tt, tt)
    rho2[1, 1] <- c_tl_value[1, 1]
  }

  if (tt > 1) {
    rho2 <- diag(diag(c_tl_value))
    for (s in 1:(tt - 1)) {
      for (t in (s + 1):tt) {
        rho1[s, t] <- b_tl_value[s, t] +
          sum(
            tmp[s:(t - 1)] *
              a_tl_value[s:(t - 1), t] *
              rho1[s, s:(t - 1)]
          )
        rho2[s, t] <- c_tl_value[s, t] +
          sum(
            tmp[s:(t - 1)] *
              a_tl_value[s:(t - 1), t] *
              rho2[s, s:(t - 1)]
          )
      }
    }
  }

  L1 <- matrix(0, tt, tt)
  L2 <- matrix(0, tt, tt)
  for (t in 1:tt){
    L1[t, ] <- b_t_value[t, ] +
      colSums(
        tmp[t:tt] *
          a_t_value[t:tt, , drop = FALSE] *
          rho1[t, t:tt]
      )
    L2[t, ] <- c_t_value[t, ] +
      colSums(
        tmp[t:tt] *
          a_t_value[t:tt, , drop = FALSE] *
          rho2[t, t:tt]
      )
  }

  weighted <- cumprod(rev(c(lambdas[-1], 1))^2)
  Vtt <- gammas * (L1 - lambdas * L2)
  Vtt <- Vtt * rev(weighted)

  bias <- SNR * Btt * (prod(lambdas))^2
  variance <- noise_var * colSums(Vtt)
  risk <- bias + variance

  return(list(
    bias = as.numeric(bias),
    variance = as.numeric(variance),
    risk = as.numeric(risk)
  ))
}

multiple_scale_v <- function(gammas, lambdas, deltas, SNR, noise_var = 1){
  multiple_scale_components_v(
    gammas = gammas,
    lambdas = lambdas,
    deltas = deltas,
    SNR = SNR,
    noise_var = noise_var
  )$risk
}

# Stepwise oracle penalty.
lambda_ave_risk_ms <- function(gammas, deltas, SNR, grid = 1.05^(-50:50)){
  tt <- length(gammas)
  lambda_vec <- rep(0, tt)
  for(t in 1: tt){
    averisk_seq <- rep(0, length(grid))
    for(i in 1: length(grid)){
      if(t == 1){
        lam <- grid[i]
      }else{
        lam <- c(lambda_vec[1: (t-1)], grid[i])
      }
      risk <- multiple_scale_v(gammas[1: t], lam, deltas[1: t], SNR)
      averisk_seq[i] <- sum(gammas[1: t] * risk) / sum(gammas[1: t]) # weighted
    }
    lambda_vec[t] <- grid[which.min(averisk_seq)]
  }
  return(lambda_vec)
}
