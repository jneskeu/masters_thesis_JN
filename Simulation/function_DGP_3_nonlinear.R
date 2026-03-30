generate_data_nonlin <- function(n_obs = 100,
                                  n_X_c = 4,
                                  n_X_0 = 0,
                                  R2_y = 0.5,
                                  R2_d = 0.5,
                                  rho = 0.5,
                                  a = 1,
                                  alpha = 1,
                                  calibrate_R2 = TRUE,
                                  c_d = NULL,
                                  c_y = NULL,
                                  epsilon_m = 0,
                                  epsilon_y = 0,
                                  ...) {

  p <- n_X_c + n_X_0
  Sigma <- rho ^ abs(outer(1:p, 1:p, "-"))
  X <- mvrnorm(n = n_obs, mu = rep(0, p), Sigma = Sigma)

  # transformation X*
  distort <- function(M, eps) {
    if (eps == 0 || n_X_c < 3) return(M)
    M_out <- M
    x3 <- M[, 3]
    #M_out[, 3] <- x3 + eps * (x3^3 - mean(x3^2))
    M_out[, 3] <- x3 + eps * (x3^2 - mean(x3^2))
    if (n_X_c >= 2) {
      x2 <- M[, 2]
      M_out[, 2] <- x2 + eps * (x2 * x3 - mean(x2 * x3))
    }
    M_out
  }

  X_m <- distort(X, epsilon_m)
  X_g <- distort(X, epsilon_y)

  coefs <- rep(0, p)
  if (n_X_c > 0) coefs[1:n_X_c] <- (1 / seq_len(n_X_c))^a

  # R2 calibration (see appendix)
  if (calibrate_R2) {
    S <- as.numeric(t(coefs) %*% Sigma %*% coefs)
    c_d <- if (R2_d > 0) sqrt(R2_d / ((1 - R2_d) * S)) else 0
    target <- R2_y * (alpha^2 + 1) / (1 - R2_y)
    c_y <- sqrt(target / S) - alpha * c_d
  }

  theta_g <- c_y * coefs
  theta_m <- c_d * coefs

  zeta <- rnorm(n_obs)
  v <- rnorm(n_obs)

  # same as in heteroskedastic DGP
  g_X <- as.vector(X %*% coefs)
  raw_d <- (1 + g_X)^2
  sigma_d_i <- sqrt(raw_d / mean(raw_d))

  d <- as.vector(X_m %*% theta_m) + sigma_d_i * v

  raw_y <- (1 + alpha * d + g_X)^2
  sigma_y_i <- sqrt(raw_y / mean(raw_y))

  y <- d * alpha + as.vector(X_g %*% theta_g) + sigma_y_i * zeta

  make_names <- function(prefix, k) if (k > 0) paste0(prefix, seq_len(k)) else character(0)
  colnames(X) <- c(make_names("X_c", n_X_c), make_names("X_0", n_X_0))

  sim_data <- cbind(y = y, d = d, X) %>% as_tibble()

  list(data = sim_data, beta = theta_g, eta = theta_m,
       alpha = alpha, c_d = c_d, c_y = c_y)
}
