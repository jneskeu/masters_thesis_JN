# two-function-split goes back to Fuhr et al (2024)
chernozhukov_ridge <- function(cov_matrix, dataset, idx1, idx2,
                               outcome = "y", treatment = "w",
                               s = "lambda.min") {
  
  w_vec <- dataset[[treatment]]
  y_vec <- dataset[[outcome]]

  # fit on training fols (idx1)
  cv_w <- cv.glmnet(x = cov_matrix[idx1, , drop = FALSE], y = w_vec[idx1], alpha = 0)
  cv_y <- cv.glmnet(x = cov_matrix[idx1, , drop = FALSE], y = y_vec[idx1], alpha = 0)
  
  # predict on test indices (idx2)
  EWhat <- as.numeric(predict(cv_w, newx = cov_matrix[idx2, , drop = FALSE], s = s))
  EYhat <- as.numeric(predict(cv_y, newx = cov_matrix[idx2, , drop = FALSE], s = s))
  
  # compute residuals
  W_resid <- w_vec[idx2] - EWhat
  Y_resid <- y_vec[idx2] - EYhat
  
  list(
    idx2 = idx2,
    W_resid = W_resid,
    Y_resid = Y_resid
  )
}

double_ml_ridge <- function(dataset, formula, K = 5,
                            outcome = "y", treatment = "w",
                            s = "lambda.min", seed = NULL,
                            fold_id = NULL) {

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
  Wtilde <- rep(NA_real_, n)
  Ytilde <- rep(NA_real_, n)

  for (k in 1:K) {
    idx2 <- idx_k[[k]]
    idx1 <- setdiff(seq_len(n), idx2)
    
    out <- chernozhukov_ridge(
      cov_matrix = cov_matrix,
      dataset = dataset,
      idx1 = idx1,
      idx2 = idx2,
      outcome = outcome,
      treatment = treatment,
      s = s
    )
    
    Wtilde[out$idx2] <- out$W_resid
    Ytilde[out$idx2] <- out$Y_resid
  }
  
  Dtilde <- Wtilde
  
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