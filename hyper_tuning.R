# Hyperparameter Tuning Function for Causal Inference Disparity Decomposition
# This function pre-tunes hyperparameters on original data, then you can pass them
# to the main calculation functions

library(xgboost)
library(caret)
library(dplyr)
library(rlang)
library(purrr)

tune_hyperparameters <- function(med_covariates = NULL, base_covariates, group, confounders1, confounders2, mediator1, mediator2, outcome, 
                                 data, comparison, reference, n_folds = 5, 
                                 verbose = TRUE) {
  
  # Handle empty med_covariates
  med_covariates <- if (is.null(med_covariates) || length(med_covariates) == 0) "1" else paste(med_covariates, collapse = " + ")
  
  # Create formulas matching casestudy_source.r structure
  # A ~ X + C
  a_rhs <- c(base_covariates, confounders1) %>%
    map(~ sym(.x)) %>%
    reduce(~ expr(!!.x + !!.y))
  a_form <- as.formula(expr(!!sym(mediator1) ~ !!a_rhs))
  
  # M ~ X + A + Z + C
  m_rhs <- c(base_covariates, confounders1, mediator1, confounders2) %>%
    map(~ sym(.x)) %>%
    reduce(~ expr(!!.x + !!.y))
  m_form <- as.formula(expr(!!sym(mediator2) ~ !!m_rhs))
  
  # Y ~ R + X + A + Z + M + C
  y_rhs <- c(base_covariates, group, confounders1, mediator1, confounders2, mediator2) %>%
    map(~ sym(.x)) %>%
    reduce(~ expr(!!.x + !!.y))
  y_form <- as.formula(expr(!!sym(outcome) ~ !!y_rhs))
  
  # Y ~ X + A + C (for nu prediction)
  y_rhs2 <- c(base_covariates, confounders1, mediator1) %>%
    map(~ sym(.x)) %>%
    reduce(~ expr(!!.x + !!.y))
  y_form2 <- as.formula(expr(!!sym(outcome) ~ !!y_rhs2))
  
  # Subset data for reference and comparison groups
  data_r0 <- data %>% filter(!!sym(group) == reference)
  data_r1 <- data %>% filter(!!sym(group) == comparison)
  
  # Define parameter grids (smaller grid for faster tuning)
  params_grid_outcome <- expand.grid(
    max_depth = c(4, 5, 6),
    eta = c(0.05, 0.1),
    lambda = c(0.1, 1),
    alpha = c(0, 0.1)
  )
  
  params_grid_propensity <- expand.grid(
    max_depth = c(3, 4, 5),
    eta = c(0.05, 0.1),
    lambda = c(0.1, 1),
    alpha = c(0, 0.1)
  )
  
  best_params <- list()
  
  # 1. Tune outcome model (Y ~ R, X, A, Z, M)
  if (verbose) cat("Tuning outcome model (Y ~ R, X, A, Z, M)...\n")
  X_y <- model.matrix(y_form, data = data)[,-1]
  Y_y <- data[[outcome]]
  
  # Remove any rows with missing values
  complete_cases <- complete.cases(X_y, Y_y)
  X_y <- X_y[complete_cases, , drop = FALSE]
  Y_y <- Y_y[complete_cases]
  
  best_mse_outcome <- Inf
  best_params_y <- NULL
  
  for (i in 1:nrow(params_grid_outcome)) {
    params <- params_grid_outcome[i, ]
    
    tryCatch({
      # Use cross-validation to find optimal nrounds
      dtrain_y <- xgb.DMatrix(data = X_y, label = Y_y)
      cv_result <- xgb.cv(
        params = list(
          max_depth = params$max_depth,
          eta = params$eta,
          lambda = params$lambda,
          alpha = params$alpha,
          objective = "reg:squarederror"
        ),
        data = dtrain_y,
        nfold = n_folds,
        nrounds = 200,
        early_stopping_rounds = 10,
        verbose = 0
      )
      
      min_mse <- min(cv_result$evaluation_log$test_rmse_mean^2)
      if (min_mse < best_mse_outcome) {
        best_mse_outcome <- min_mse
        best_params_y <- list(
          max_depth = params$max_depth,
          eta = params$eta,
          lambda = params$lambda,
          alpha = params$alpha,
          nrounds = cv_result$best_iteration
        )
      }
    }, error = function(e) {
      if (verbose) cat(sprintf("  Warning: Failed for params max_depth=%d, eta=%.2f\n", params$max_depth, params$eta))
    })
  }
  
  best_params$outcome_model <- best_params_y
  if (verbose && !is.null(best_params_y)) {
    cat(sprintf("  Best params: max_depth=%d, eta=%.2f, lambda=%.1f, alpha=%.1f, nrounds=%d\n",
                best_params_y$max_depth, best_params_y$eta, 
                best_params_y$lambda, best_params_y$alpha, best_params_y$nrounds))
  }
  
  # 2. Tune final outcome model (Y ~ X, A) - for nu prediction
  if (verbose) cat("Tuning final outcome model (Y ~ X, A)...\n")
  # This is trained on R==comparison group with predicted muldm as outcome
  # For tuning, we'll use actual Y values from comparison group
  X_y2 <- model.matrix(y_form2, data = data_r1)[,-1]
  Y_y2 <- data_r1[[outcome]]
  
  complete_cases2 <- complete.cases(X_y2, Y_y2)
  X_y2 <- X_y2[complete_cases2, , drop = FALSE]
  Y_y2 <- Y_y2[complete_cases2]
  
  best_mse_final <- Inf
  best_params_y2 <- NULL
  
  for (i in 1:nrow(params_grid_outcome)) {
    params <- params_grid_outcome[i, ]
    
    tryCatch({
      dtrain_y2 <- xgb.DMatrix(data = X_y2, label = Y_y2)
      cv_result <- xgb.cv(
        params = list(
          max_depth = params$max_depth,
          eta = params$eta,
          lambda = params$lambda,
          alpha = params$alpha,
          objective = "reg:squarederror"
        ),
        data = dtrain_y2,
        nfold = n_folds,
        nrounds = 200,
        early_stopping_rounds = 10,
        verbose = 0
      )
      
      min_mse <- min(cv_result$evaluation_log$test_rmse_mean^2)
      if (min_mse < best_mse_final) {
        best_mse_final <- min_mse
        best_params_y2 <- list(
          max_depth = params$max_depth,
          eta = params$eta,
          lambda = params$lambda,
          alpha = params$alpha,
          nrounds = cv_result$best_iteration
        )
      }
    }, error = function(e) {
      if (verbose) cat(sprintf("  Warning: Failed for params max_depth=%d, eta=%.2f\n", params$max_depth, params$eta))
    })
  }
  
  best_params$final_outcome_model <- best_params_y2
  if (verbose && !is.null(best_params_y2)) {
    cat(sprintf("  Best params: max_depth=%d, eta=%.2f, lambda=%.1f, alpha=%.1f, nrounds=%d\n",
                best_params_y2$max_depth, best_params_y2$eta, 
                best_params_y2$lambda, best_params_y2$alpha, best_params_y2$nrounds))
  }
  
  # 3. Tune mediator model (M ~ X, A, Z)
  if (verbose) cat("Tuning mediator model (M ~ X, A, Z)...\n")
  X_m <- model.matrix(m_form, data = data_r1)[,-1]
  M_m <- as.numeric(as.character(data_r1[[mediator2]]))
  
  complete_cases_m <- complete.cases(X_m, M_m)
  X_m <- X_m[complete_cases_m, , drop = FALSE]
  M_m <- M_m[complete_cases_m]
  
  best_logloss_mediator <- Inf
  best_params_m <- NULL
  pos_weight_m <- sum(M_m == 0) / sum(M_m == 1)
  
  for (i in 1:nrow(params_grid_propensity)) {
    params <- params_grid_propensity[i, ]
    
    tryCatch({
      dtrain_m <- xgb.DMatrix(data = X_m, label = M_m)
      cv_result <- xgb.cv(
        params = list(
          max_depth = params$max_depth,
          eta = params$eta,
          lambda = params$lambda,
          alpha = params$alpha,
          objective = "binary:logistic",
          scale_pos_weight = pos_weight_m
        ),
        data = dtrain_m,
        nfold = n_folds,
        nrounds = 200,
        early_stopping_rounds = 10,
        verbose = 0,
        metrics = "logloss"
      )
      
      min_logloss <- min(cv_result$evaluation_log$test_logloss_mean)
      if (min_logloss < best_logloss_mediator) {
        best_logloss_mediator <- min_logloss
        best_params_m <- list(
          max_depth = params$max_depth,
          eta = params$eta,
          lambda = params$lambda,
          alpha = params$alpha,
          nrounds = cv_result$best_iteration
        )
      }
    }, error = function(e) {
      if (verbose) cat(sprintf("  Warning: Failed for params max_depth=%d, eta=%.2f\n", params$max_depth, params$eta))
    })
  }
  
  best_params$mediator_model <- best_params_m
  if (verbose && !is.null(best_params_m)) {
    cat(sprintf("  Best params: max_depth=%d, eta=%.2f, lambda=%.1f, alpha=%.1f, nrounds=%d\n",
                best_params_m$max_depth, best_params_m$eta, 
                best_params_m$lambda, best_params_m$alpha, best_params_m$nrounds))
  }
  
  # 4. Tune treatment model (A ~ X)
  if (verbose) cat("Tuning treatment model (A ~ X)...\n")
  X_a <- model.matrix(a_form, data = data_r1)[,-1]
  A_a <- as.numeric(as.character(data_r1[[mediator1]]))
  
  complete_cases_a <- complete.cases(X_a, A_a)
  X_a <- X_a[complete_cases_a, , drop = FALSE]
  A_a <- A_a[complete_cases_a]
  
  best_logloss_treatment <- Inf
  best_params_a <- NULL
  pos_weight_a <- sum(A_a == 0) / sum(A_a == 1)
  
  for (i in 1:nrow(params_grid_propensity)) {
    params <- params_grid_propensity[i, ]
    
    tryCatch({
      dtrain_a <- xgb.DMatrix(data = X_a, label = A_a)
      cv_result <- xgb.cv(
        params = list(
          max_depth = params$max_depth,
          eta = params$eta,
          lambda = params$lambda,
          alpha = params$alpha,
          objective = "binary:logistic",
          scale_pos_weight = pos_weight_a
        ),
        data = dtrain_a,
        nfold = n_folds,
        nrounds = 200,
        early_stopping_rounds = 10,
        verbose = 0,
        metrics = "logloss"
      )
      
      min_logloss <- min(cv_result$evaluation_log$test_logloss_mean)
      if (min_logloss < best_logloss_treatment) {
        best_logloss_treatment <- min_logloss
        best_params_a <- list(
          max_depth = params$max_depth,
          eta = params$eta,
          lambda = params$lambda,
          alpha = params$alpha,
          nrounds = cv_result$best_iteration
        )
      }
    }, error = function(e) {
      if (verbose) cat(sprintf("  Warning: Failed for params max_depth=%d, eta=%.2f\n", params$max_depth, params$eta))
    })
  }
  
  best_params$treatment_model <- best_params_a
  if (verbose && !is.null(best_params_a)) {
    cat(sprintf("  Best params: max_depth=%d, eta=%.2f, lambda=%.1f, alpha=%.1f, nrounds=%d\n",
                best_params_a$max_depth, best_params_a$eta, 
                best_params_a$lambda, best_params_a$alpha, best_params_a$nrounds))
  }
  
  # Set defaults if tuning failed for any model
  defaults <- list(max_depth = 6, eta = 0.1, lambda = 1, alpha = 0.1, nrounds = 100)
  
  if (is.null(best_params$outcome_model)) {
    if (verbose) cat("  Using defaults for outcome_model\n")
    best_params$outcome_model <- defaults
  }
  if (is.null(best_params$final_outcome_model)) {
    if (verbose) cat("  Using defaults for final_outcome_model\n")
    best_params$final_outcome_model <- defaults
  }
  if (is.null(best_params$mediator_model)) {
    if (verbose) cat("  Using defaults for mediator_model\n")
    best_params$mediator_model <- defaults
  }
  if (is.null(best_params$treatment_model)) {
    if (verbose) cat("  Using defaults for treatment_model\n")
    best_params$treatment_model <- defaults
  }
  
  if (verbose) cat("\nHyperparameter tuning complete!\n")
  
  return(best_params)
}

# Example usage:
# tuned_params <- tune_hyperparameters(
#   med_covariates = NULL,
#   base_covariates = base_covariates,
#   group = "races",
#   confounders1 = confounders1,
#   confounders2 = confounders2,
#   mediator1 = "Atest_H40",
#   mediator2 = "SEC_H40",
#   outcome = "test_12",
#   data = data2,
#   comparison = "Hispanic",
#   reference = "White",
#   n_folds = 5
# )
# 
# saveRDS(tuned_params, "tuned_hyperparams.rds")
# 
# Then pass to main function:
# result <- cda_dml_eqeq(
#   ...,
#   hyperparams = tuned_params
# )