# two-function-split goes back to Fuhr et al (2024)
chernozhukov_rf <- function(cov_matrix, dataset, idx1, idx2,
                            outcome = "y", treatment = "d",
                            ntree = 200, mtry = NULL, nodesize = 5) {

  d_vec <- dataset[[treatment]]
  y_vec <- dataset[[outcome]]

  X_train <- cov_matrix[idx1, , drop = FALSE]
  X_test  <- cov_matrix[idx2, , drop = FALSE]

  if (is.null(mtry)) mtry <- max(1, floor(ncol(cov_matrix) / 3))

  # fit treatment model
  rf_d <- randomForest::randomForest(
    x = X_train, y = d_vec[idx1],
    ntree = ntree, mtry = mtry, nodesize = nodesize
  )

  # fit outcome model
  rf_y <- randomForest::randomForest(
    x = X_train, y = y_vec[idx1],
    ntree = ntree, mtry = mtry, nodesize = nodesize
  )

  # predict on other split
  EDhat <- as.numeric(predict(rf_d, newdata = X_test))
  EYhat <- as.numeric(predict(rf_y, newdata = X_test))

  D_resid <- d_vec[idx2] - EDhat
  Y_resid <- y_vec[idx2] - EYhat

  list(
    idx2    = idx2,
    D_resid = D_resid,
    Y_resid = Y_resid
  )
}


double_ml_rf <- function(dataset, formula, K = 5,
                         outcome = "y", treatment = "d",
                         ntree = 200, mtry = NULL, nodesize = 5,
                         seed = NULL, fold_id = NULL) {

  if (!is.null(seed)) set.seed(seed)

  # design matrix from formula
  cov_matrix <- model.matrix(formula, dataset)
  cov_matrix <- cov_matrix[, !(colnames(cov_matrix) %in% c("(Intercept)", treatment)), drop = FALSE]

  n <- nrow(dataset)

  # if not assigned centrally in the driver loop, create fold ids 
  if (is.null(fold_id)) {
    fold_id <- sample(rep(1:K, length.out = n))
  }
  idx_k <- split(seq_len(n), fold_id)
  K <- length(idx_k)

  # collect cross-fitted residuals for each observation
  Dtilde <- rep(NA_real_, n)
  Ytilde <- rep(NA_real_, n)

  for (k in 1:K) {
    idx2 <- idx_k[[k]]
    idx1 <- setdiff(seq_len(n), idx2)

    out <- chernozhukov_rf(
      cov_matrix = cov_matrix,
      dataset    = dataset,
      idx1       = idx1,
      idx2       = idx2,
      outcome    = outcome,
      treatment  = treatment,
      ntree      = ntree,
      mtry       = mtry,
      nodesize   = nodesize
    )

    Dtilde[out$idx2] <- out$D_resid
    Ytilde[out$idx2] <- out$Y_resid
  }

  # pooled DML2 estimator (beta here is alpha in thesis)
  beta_hat <- sum(Dtilde * Ytilde) / sum(Dtilde^2)
  
  # see DML section in thesis
  psi <- (Ytilde - beta_hat * Dtilde) * Dtilde
  J   <- -mean(Dtilde^2)
  se_hat <- sqrt(mean(psi^2) / (J^2)) / sqrt(n) # analog zu Fuhr et al
  
  # diagnostics
  mse_d <- mean(Dtilde^2)
  mse_y <- mean(Ytilde^2)
  r2_m <- 1 - mse_d / var(dataset[[treatment]])
  r2_g <- 1 - mse_y / var(dataset[[outcome]])
  
  c(beta = beta_hat, se = se_hat, mse_w = mse_d, mse_y = mse_y,
    r2_m = r2_m, r2_g = r2_g)
}