generate_data_het <- function(n_obs = 100,
                               n_X_c = 5,
                               n_X_0 = 0,
                               n_X_u = 0,
                               u_scale = 1,
                               R2_y = 0.5,
                               R2_d = 0.5,
                               rho = 0.5,
                               a = 1,
                               alpha = 1,
                               calibrate_R2 = TRUE,
                               c_d = NULL,
                               c_y = NULL,
                               ...) {

  p <- n_X_c + n_X_0
  Sigma <- rho ^ abs(outer(1:p, 1:p, "-"))
  X <- mvrnorm(n = n_obs, mu = rep(0, p), Sigma = Sigma)

  # coefficients: only the first n_X_c columns are active
  coefs <- rep(0, p)
  if (n_X_c > 0) coefs[1:n_X_c] <- (1 / seq_len(n_X_c))^a

  # R2 calibration
  if (calibrate_R2) {
    S <- as.numeric(t(coefs) %*% Sigma %*% coefs)
    c_d <- if (R2_d > 0) sqrt(R2_d / ((1 - R2_d) * S)) else 0
    target <- R2_y * (alpha^2 + 1) / (1 - R2_y)
    c_y <- sqrt(target / S) - alpha * c_d
  } else {
    if (is.null(c_d) || is.null(c_y))
      stop("calibrate_R2 = FALSE requires explicit c_d and c_y.")
  }

  theta_g <- c_y * coefs
  theta_m <- c_d * coefs

  u_signal_d <- 0
  u_signal_y <- 0
  if (n_X_u > 0) {
    X_u <- matrix(rnorm(n_obs * n_X_u), nrow = n_obs, ncol = n_X_u)
    gamma_u <- u_scale * c_d * (1 / seq_len(n_X_u))^a
    delta_u <- u_scale * c_y * (1 / seq_len(n_X_u))^a
    u_signal_d <- as.vector(X_u %*% gamma_u)
    u_signal_y <- as.vector(X_u %*% delta_u)
  }

  # errors
  zeta <- rnorm(n_obs)
  v <- rnorm(n_obs)

  # variance scaling as in Ahrens
  g_X <- as.vector(X %*% coefs)
  raw_d <- (1 + g_X)^2
  sigma_d_i <- sqrt(raw_d / mean(raw_d))

  d <- as.vector(X %*% theta_m) + u_signal_d + sigma_d_i * v

  raw_y <- (1 + alpha * d + g_X)^2
  sigma_y_i <- sqrt(raw_y / mean(raw_y))

  y <- d * alpha + as.vector(X %*% theta_g) + u_signal_y + sigma_y_i * zeta

  make_names <- function(prefix, k) if (k > 0) paste0(prefix, seq_len(k)) else character(0)
  colnames(X) <- c(make_names("X_c", n_X_c), make_names("X_0", n_X_0))

  sim_data <- cbind(y = y, d = d, X) %>% as_tibble()

  list(data = sim_data, beta = theta_g, eta = theta_m,
       alpha = alpha, c_d = c_d, c_y = c_y)
}
