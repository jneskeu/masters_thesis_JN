generate_data_hom <- function(n_obs = 100,
                               n_X_c = 4,
                               n_X_d = 0,
                               n_X_y = 0,
                               n_X_0 = 0,
                               n_X_u = 0,
                               u_scale = 1,
                               R2_y = 0.5,
                               R2_d = 0.5,
                               rho = 0.2,
                               a = 1,
                               alpha = 1,
                               calibrate_R2 = TRUE,
                               c_d = NULL,
                               c_y = NULL,
                               ...) {

  p <- n_X_c + n_X_d + n_X_y + n_X_0

  # index blocks (leads to decay structure as in Belloni)
  make_idx <- function(start, len) {
    if (len > 0) seq.int(start, length.out = len) else integer(0)
  }
  idx_c <- make_idx(1, n_X_c)
  idx_d <- make_idx(n_X_c + 1, n_X_d)
  idx_y <- make_idx(n_X_c + n_X_d + 1, n_X_y)
  idx_0 <- make_idx(n_X_c + n_X_d + n_X_y + 1, n_X_0)

  Sigma <- rho ^ abs(outer(1:p, 1:p, "-"))
  X <- mvrnorm(n = n_obs, mu = rep(0, p), Sigma = Sigma)

  # initialize coefficient vectors
  beta <- rep(0, p)
  eta <- rep(0, p)

  if (n_X_c > 0) {
    coefs_c <- (1 / seq_len(n_X_c))^a
    eta[idx_c] <- coefs_c
    beta[idx_c] <- coefs_c
  }
  if (n_X_d > 0) eta[idx_d] <- (1 / seq_len(n_X_d))^a
  if (n_X_y > 0) beta[idx_y] <- (1 / seq_len(n_X_y))^a

  # R2 calibration
  # the only scenario that uses p_y and p_d has fixed calibration constants, simplifying this
  if (calibrate_R2) {
    S <- as.numeric(t(eta) %*% Sigma %*% eta)
    c_d <- if (R2_d > 0) sqrt(R2_d / ((1 - R2_d) * S)) else 0
    target <- R2_y * (alpha^2 + 1) / (1 - R2_y)
    c_y <- sqrt(target / S) - alpha * c_d
  }

  theta_g <- c_y * beta
  theta_m <- c_d * eta

  # unobserved confounders
  u_signal_d <- 0
  u_signal_y <- 0
  if (n_X_u > 0) {
    X_u <- matrix(rnorm(n_obs * n_X_u), nrow = n_obs, ncol = n_X_u)
    gamma_u <- u_scale * c_d * (1 / seq_len(n_X_u))^a
    delta_u <- u_scale * c_y * (1 / seq_len(n_X_u))^a
    u_signal_d <- as.vector(X_u %*% gamma_u)
    u_signal_y <- as.vector(X_u %*% delta_u)
  }

  # errors (HOMOSKEDASTIC)
  zeta <- rnorm(n_obs)
  v <- rnorm(n_obs)

  # treatment/outcome equation
  d <- as.vector(X %*% theta_m) + u_signal_d + v
  y <- d * alpha + as.vector(X %*% theta_g) + u_signal_y + zeta

  make_names <- function(prefix, k) if (k > 0) paste0(prefix, seq_len(k)) else character(0)
  colnames(X) <- c(make_names("X_c", n_X_c), make_names("X_d", n_X_d),
                    make_names("X_y", n_X_y), make_names("X_0", n_X_0))

  sim_data <- cbind(y = y, d = d, X) %>% as_tibble()

  list(data = sim_data, beta = theta_g, eta = theta_m,
       alpha = alpha, c_d = c_d, c_y = c_y)
}
