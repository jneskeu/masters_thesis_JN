post_double_selection <- function(data,
                                      outcome   = "y",
                                      treatment = "d",
                                      # parameters from Belloni et al
                                      gamma = 0.05,
                                      c_pen = 1.1,
                                      vcov_type = "HC3") {
  

  # build matrices
  y <- data[[outcome]]
  d <- data[[treatment]]
  controls <- grep("^X_", names(data), value = TRUE)
  W <- as.matrix(data[, controls, drop = FALSE])
  
  penalty <- list(
    homoscedastic = FALSE,
    c = c_pen, 
    gamma = gamma
    )
    
  # step (i): select relevant predictors for D
  fit_d <- hdm::rlasso(x = W, y = d,
                       post = FALSE,
                       intercept = TRUE,
                       penalty = penalty
                       )

  coef_d <- coef(fit_d)
  # drop intercept; keep names for selected
  sel_d_names <- names(coef_d)[names(coef_d) != "(Intercept)" & as.numeric(coef_d) != 0]
  
  # step (ii): select relevant predictors for Y
  fit_y <- hdm::rlasso(x = W, y = y,
                       post = FALSE,
                       intercept = TRUE,
                       penalty = penalty)
  
  coef_y <- coef(fit_y) 
  sel_y_names <- names(coef_y)[names(coef_y) != "(Intercept)" & as.numeric(coef_y) != 0]
  
  # build union of both steps
  sel_union <- sort(unique(c(sel_d_names, sel_y_names)))
  
  # step (iii) - OLS with HC3 on union plus D
  if (length(sel_union) > 0) {
    df_ols <- data.frame(y = y, d = d, data[, sel_union, drop = FALSE])
    fml <- stats::as.formula(paste0("y ~ d + ", paste(sel_union, collapse = " + ")))
  } else {
    # in case of no selected controls: just y ~ d
    df_ols <- data.frame(y = y, d = d)
    fml <- y ~ d
  }
  
  ols_fit <- stats::lm(fml, data = df_ols)
  
  V <- sandwich::vcovHC(ols_fit, type = vcov_type)
  beta_hat <- unname(stats::coef(ols_fit)["d"])
  se_hat   <- sqrt(unname(diag(V)["d"]))
  
  list(
    beta = as.numeric(beta_hat),
    se   = as.numeric(se_hat),
    df_residual = ols_fit$df.residual,
    sel_d = sel_d_names,
    sel_y = sel_y_names,
    sel_union = sel_union,
    gamma = gamma,
    c_pen = c_pen,
    vcov_type = vcov_type
  )
}