# Theoretical risk under task covariances with increasing block sizes.

block_tm <- function(gammas, delta, pais, z){
  res <- (-1/z)
  for(i in 1: 20){
    res <- 1/(-z+gammas*(pais*delta/(1+res*delta))+gammas*(1-pais)/(1+res))
  }
  return(res)
}

block_mu_v <- function(gammas, delta, lambdas, pais){
  tmp <- block_tm(gammas, delta, pais, -lambdas)
  res <- (1 + pais*gammas*delta / (lambdas * (1 + delta*tmp)) + (1-pais) * gammas / (lambdas * (1+tmp)))^2 -
    (pais*gammas*delta^2 / (lambdas^2 * (1 + delta*tmp)^2) + (1-pais) * gammas / (lambdas^2 * (1+tmp)^2))
  return(1/res)
}

# block_a_tl_v[t, l] = a_tl(t, l, ...)
block_a_tl_v <- function(gammas, delta, lambdas, pais){
  tt <- length(gammas)
  u <- lambdas^2 * (1 + block_tm(gammas, delta, pais, -lambdas))^2
  v <- lambdas^2 * (1 + delta*block_tm(gammas, delta, pais, -lambdas))^2

  pais_sort <- sort(pais)
  pais_od <- order(pais)
  ss <- matrix(0, nrow = tt, ncol = tt)
  for (k in 1:tt) {
    ss[, k] <- 1 * (1:tt %in% pais_od[1:k])
  }
  ss[ss!=1] <- delta

  # prod_u[t,l] = prod(u[t:l])
  cum_u <- cumprod(c(1, u))
  cum_v <- cumprod(c(1, v))
  prod_u <- matrix(0, nrow = tt, ncol = tt)
  prod_v <- matrix(0, nrow = tt, ncol = tt)
  for (s in 1:tt) {
    prod_u[s, s:tt] <- cum_u[(s+1):(tt + 1)] / cum_u[s]
    prod_v[s, s:tt] <- cum_v[(s+1):(tt + 1)] / cum_v[s]
  }
  res <- pais_sort[1]*delta^2 / prod_v + (1 - pais_sort[tt]) / prod_u

  if (tt > 1){
    weighted <- (ss == 1) * u + (ss != 1) * v
    weighted_matrix <- cbind(matrix(1, nrow = tt - 1, ncol = 1), t(weighted[,-tt]))
    cum_w <- t(apply(weighted_matrix, 1, cumprod))
    # adt_array[k-1,,] k \in {2, ..., tt}; adt_array[k-1, t, l] = prod(ss[t:l, k-1]*u[t:l] + (1-ss[t:l, k-1])*v[t:l])
    adt_array <- array(0, dim = c(tt-1, tt, tt))
    for (s in 1:tt) {
      adt_array[, s, s:tt] <- cum_w[, (s+1):(tt + 1)] / cum_w[, s]
    }

    for (k in 2:tt) {
      res <- res + (pais_sort[k] - pais_sort[k-1]) * outer(ss[, k-1], ss[, k-1]) / adt_array[k-1,,]
    }
  }
  return(res)
}

# block_a_t_v[t, t0] = a_t(t, ..., t0)
block_a_t_v <- function(gammas, delta, lambdas, pais){
  tt <- length(gammas)
  u <- lambdas^2 * (1 + block_tm(gammas, delta, pais, -lambdas))^2
  v <- lambdas^2 * (1 + delta*block_tm(gammas, delta, pais, -lambdas))^2

  pais_sort <- sort(pais)
  pais_od <- order(pais)
  ss <- matrix(0, nrow = tt, ncol = tt)
  for (k in 1:tt) {
    ss[, k] <- 1 * (1:tt %in% pais_od[1:k])
  }
  ss[ss!=1] <- delta

  # prod_u[t,l] = prod(u[t:tt])
  prod_u <- matrix(rep(rev(cumprod(rev(u))), tt), nrow = tt, ncol = tt)
  prod_v <- matrix(rep(rev(cumprod(rev(v))), tt), nrow = tt, ncol = tt)

  res <- pais_sort[1]*delta^2 / prod_v + (1 - pais_sort[tt]) / prod_u
  if (tt > 1){
    weighted <- (ss == 1) * u + (ss != 1) * v
    weighted_matrix <- t(weighted[,-tt])
    cum_w <- t(apply(weighted_matrix, 1, function(x) rev(cumprod(rev(x)))))
    # adt_array[k-1,,] k \in {2, ..., tt}; adt_array[k-1, t, tt] = prod(ss[t:tt, k-1]*u[t:tt] + (1-ss[t:tt, k-1])*v[t:tt])
    adt_array <- array(0, dim = c(tt-1, tt, tt))
    for (s in 1:tt) {
      adt_array[, , s] <- cum_w[, ]
    }

    for (k in 2:tt) {
      res <- res + (pais_sort[k] - pais_sort[k-1]) * outer(ss[, k-1], ss[, k-1]) / adt_array[k-1,,]
    }
  }
  return(res)
}

# block_b_tl_v[t, l] <- b_tl(t, l, ...)
block_b_tl_v <- function(gammas, delta, lambdas, pais){
  tt <- length(gammas)
  u <- lambdas^2 * (1 + block_tm(gammas, delta, pais, -lambdas))^2
  v <- lambdas^2 * (1 + delta*block_tm(gammas, delta, pais, -lambdas))^2

  pais_sort <- sort(pais)
  pais_od <- order(pais)
  ss <- matrix(0, nrow = tt, ncol = tt)
  for (k in 1:tt) {
    ss[, k] <- 1 * (1:tt %in% pais_od[1:k])
  }
  ss[ss!=1] <- delta

  # prod_u[t,l] = prod(u[t:l])
  cum_u <- cumprod(c(1, u))
  cum_v <- cumprod(c(1, v))
  prod_u <- matrix(0, nrow = tt, ncol = tt)
  prod_v <- matrix(0, nrow = tt, ncol = tt)
  for (s in 1:tt) {
    prod_u[s, s:tt] <- cum_u[(s+1):(tt + 1)] / cum_u[s]
    prod_v[s, s:tt] <- cum_v[(s+1):(tt + 1)] / cum_v[s]
  }

  res <- pais_sort[1] * delta * sqrt(v) / prod_v + (1 - pais_sort[tt]) * sqrt(u) / prod_u
  if (tt > 1){
    weighted <- (ss == 1) * u + (ss != 1) * v
    weighted_matrix <- cbind(matrix(1, nrow = tt - 1, ncol = 1), t(weighted[,-tt]))
    cum_w <- t(apply(weighted_matrix, 1, cumprod))
    # adt_array[k-1,,] k \in {2, ..., tt}; adt_array[k-1, t, l] = prod(ss[t:l, k-1]*u[t:l] + (1-ss[t:l, k-1])*v[t:l])
    adt_array <- array(0, dim = c(tt-1, tt, tt))
    for (s in 1:tt) {
      adt_array[, s, s:tt] <- cum_w[, (s+1):(tt + 1)] / cum_w[, s]
    }

    for (k in 2:tt) {
      tmp1 <-  (pais_sort[k] - pais_sort[k-1]) * outer(sqrt(u), ss[, k-1]) / adt_array[k-1,,]
      tmp2 <-  (pais_sort[k] - pais_sort[k-1]) * outer(sqrt(v), ss[, k-1]) / adt_array[k-1,,]
      ss_k1 <- ss[, k-1]
      ss_k1[ss_k1 != 1] <- 0
      res <- res + tmp1*ss_k1 + tmp2*(1-ss_k1)
    }
  }
  return(res)
}

# block_b_t_v[t, t0] = b_t(t, ..., t0)
block_b_t_v <- function(gammas, delta, lambdas, pais){
  tt <- length(gammas)
  u <- lambdas^2 * (1 + block_tm(gammas, delta, pais, -lambdas))^2
  v <- lambdas^2 * (1 + delta*block_tm(gammas, delta, pais, -lambdas))^2

  pais_sort <- sort(pais)
  pais_od <- order(pais)
  ss <- matrix(0, nrow = tt, ncol = tt)
  for (k in 1:tt) {
    ss[, k] <- 1 * (1:tt %in% pais_od[1:k])
  }
  ss[ss!=1] <- delta

  # prod_u[t,l] = prod(u[t:tt])
  prod_u <- matrix(rep(rev(cumprod(rev(u))), tt), nrow = tt, ncol = tt)
  prod_v <- matrix(rep(rev(cumprod(rev(v))), tt), nrow = tt, ncol = tt)
  res <- pais_sort[1] * delta * sqrt(v) / prod_v + (1 - pais_sort[tt]) * sqrt(u) / prod_u

  if (tt > 1){
    weighted <- (ss == 1) * u + (ss != 1) * v
    weighted_matrix <- t(weighted[,-tt])
    cum_w <- t(apply(weighted_matrix, 1, function(x) rev(cumprod(rev(x)))))
    # adt_array[k-1,,] k \in {2, ..., tt}; adt_array[k-1, t, tt] = prod(ss[t:tt, k-1]*u[t:tt] + (1-ss[t:tt, k-1])*v[t:tt])
    adt_array <- array(0, dim = c(tt-1, tt, tt))
    for (s in 1:tt) {
      adt_array[, , s] <- cum_w[, ]
    }

    for (k in 2:tt) {
      tmp1 <-  (pais_sort[k] - pais_sort[k-1]) * outer(sqrt(u), ss[, k-1]) / adt_array[k-1,,]
      tmp2 <-  (pais_sort[k] - pais_sort[k-1]) * outer(sqrt(v), ss[, k-1]) / adt_array[k-1,,]
      ss_k1 <- ss[, k-1]
      ss_k1[ss_k1 != 1] <- 0
      res <- res + tmp1*ss_k1 + tmp2*(1-ss_k1)
    }
  }
  return(res)
}

# block_c_tl_v[t, l] <- c_tl(t, l, ...)
block_c_tl_v <- function(gammas, delta, lambdas, pais){
  tt <- length(gammas)
  u <- lambdas^2 * (1 + block_tm(gammas, delta, pais, -lambdas))^2
  v <- lambdas^2 * (1 + delta*block_tm(gammas, delta, pais, -lambdas))^2

  pais_sort <- sort(pais)
  pais_od <- order(pais)
  ss <- matrix(0, nrow = tt, ncol = tt)
  for (k in 1:tt) {
    ss[, k] <- 1 * (1:tt %in% pais_od[1:k])
  }
  ss[ss!=1] <- delta

  # prod_u[t,l] = prod(u[t:l])
  cum_u <- cumprod(c(1, u))
  cum_v <- cumprod(c(1, v))
  prod_u <- matrix(0, nrow = tt, ncol = tt)
  prod_v <- matrix(0, nrow = tt, ncol = tt)
  for (s in 1:tt) {
    prod_u[s, s:tt] <- cum_u[(s+1):(tt + 1)] / cum_u[s]
    prod_v[s, s:tt] <- cum_v[(s+1):(tt + 1)] / cum_v[s]
  }

  res <- pais_sort[1] * delta / prod_v + (1-pais_sort[tt]) / prod_u
  if (tt > 1){
    weighted <- (ss == 1) * u + (ss != 1) * v
    weighted_matrix <- cbind(matrix(1, nrow = tt - 1, ncol = 1), t(weighted[,-tt]))
    cum_w <- t(apply(weighted_matrix, 1, cumprod))
    # adt_array[k-1,,] k \in {2, ..., tt}; adt_array[k-1, t, l] = prod(ss[t:l, k-1]*u[t:l] + (1-ss[t:l, k-1])*v[t:l])
    adt_array <- array(0, dim = c(tt-1, tt, tt))
    for (s in 1:tt) {
      adt_array[, s, s:tt] <- cum_w[, (s+1):(tt + 1)] / cum_w[, s]
    }
    for (k in 2:tt) {
      res <- res + (pais_sort[k] - pais_sort[k-1]) * outer(rep(1, tt), ss[, k-1]) / adt_array[k-1,,]
    }
  }
  return(res)
}

# block_c_t_v[t, t0] = c_t(t, ..., t0)
block_c_t_v <- function(gammas, delta, lambdas, pais){
  tt <- length(gammas)
  u <- lambdas^2 * (1 + block_tm(gammas, delta, pais, -lambdas))^2
  v <- lambdas^2 * (1 + delta*block_tm(gammas, delta, pais, -lambdas))^2

  pais_sort <- sort(pais)
  pais_od <- order(pais)
  ss <- matrix(0, nrow = tt, ncol = tt)
  for (k in 1:tt) {
    ss[, k] <- 1 * (1:tt %in% pais_od[1:k])
  }
  ss[ss!=1] <- delta

  # prod_u[t,l] = prod(u[t:tt])
  prod_u <- matrix(rep(rev(cumprod(rev(u))), tt), nrow = tt, ncol = tt)
  prod_v <- matrix(rep(rev(cumprod(rev(v))), tt), nrow = tt, ncol = tt)
  res <- pais_sort[1] * delta / prod_v + (1 - pais_sort[tt]) / prod_u

  if (tt > 1){
    weighted <- (ss == 1) * u + (ss != 1) * v
    weighted_matrix <- t(weighted[,-tt])
    cum_w <- t(apply(weighted_matrix, 1, function(x) rev(cumprod(rev(x)))))
    # adt_array[k-1,,] k \in {2, ..., tt}; adt_array[k-1, t, tt] = prod(ss[t:tt, k-1]*u[t:tt] + (1-ss[t:tt, k-1])*v[t:tt])
    adt_array <- array(0, dim = c(tt-1, tt, tt))
    for (s in 1:tt) {
      adt_array[, , s] <- cum_w[, ]
    }
    for (k in 2:tt) {
      res <- res + (pais_sort[k] - pais_sort[k-1]) * outer(rep(1, tt), ss[, k-1]) / adt_array[k-1,,]
    }
  }
  return(res)
}

# Theoretical bias-variance decomposition for the multiple-block case.
#
# The simulations use unit noise variance, so SNR equals the squared signal norm.
multiple_block_components_v <- function(gammas, lambdas, delta, pais, SNR,
                                        noise_var = 1){
  tt <- length(gammas)
  stopifnot(
    length(lambdas) == tt,
    length(pais) == tt,
    noise_var >= 0
  )

  mu_value <- block_mu_v(gammas, delta, lambdas, pais)
  tmp <- gammas * mu_value
  a_t_value <- block_a_t_v(gammas, delta, lambdas, pais)
  a_tl_value <- block_a_tl_v(gammas, delta, lambdas, pais)
  b_t_value <- block_b_t_v(gammas, delta, lambdas, pais)
  b_tl_value <- block_b_tl_v(gammas, delta, lambdas, pais)
  c_t_value <- block_c_t_v(gammas, delta, lambdas, pais)
  c_tl_value <- block_c_tl_v(gammas, delta, lambdas, pais)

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

  # Btt[s] is the factor multiplying r^2 * prod(lambda)^2 when the
  # estimator after task tt is evaluated on task s.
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

multiple_block_v <- function(gammas, lambdas, delta, pais, SNR,
                             noise_var = 1){
  multiple_block_components_v(
    gammas = gammas,
    lambdas = lambdas,
    delta = delta,
    pais = pais,
    SNR = SNR,
    noise_var = noise_var
  )$risk
}

# Stepwise oracle penalty.
lambda_ave_risk_mb <- function(gammas, delta, pais, SNR, grid = 1.05^(-50:50)){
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
      risk <- multiple_block_v(gammas[1: t], lam, delta, pais[1: t], SNR)
      averisk_seq[i] <- sum(gammas[1: t] * risk) / sum(gammas[1: t]) # weighted
    }
    lambda_vec[t] <- grid[which.min(averisk_seq)]
  }
  return(lambda_vec)
}
