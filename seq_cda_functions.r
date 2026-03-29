
# Call in packages
    library(dplyr)
    library(parallel)
    library(rlang)
    library(xgboost)
    library(purrr)
    library(caret)
    

#::::::::::::::::::::::::::
# Helper function: Get hyperparameters with defaults 
#::::::::::::::::::::::::::
# When hyperparams = NULL (default), returns default XGBoost settings
# When hyperparams is provided, returns the specified hyperparameters
    get_hyperparams <- function(hyperparams, model_name, defaults = list(max_depth = 6, eta = 0.1, lambda = 1, alpha = 0.1, nrounds = 100)) {
      if (is.null(hyperparams) || is.null(hyperparams[[model_name]])) {
        return(defaults)
      } else {
        return(hyperparams[[model_name]])
      }
    }

#::::::::::::::::::::::::::
# Function 1: GLM analysis
#::::::::::::::::::::::::::    

    cda_glm_fxfx <- function(base_covariates, group, confounders1, confounders2, 
    mediator1, mediator2, outcome, data, comparison, reference, mediator1_fixed, mediator2_fixed,
    cluster_id = NULL, n_bootstrap = 1000, seed = 123) {
      set.seed(seed)
      disparity_calculation_glm <- function(data_boot) {
        # Center base covariates to their sample mean so that the group coefficient
        # corresponds to marginalizing over C (using centered covariates).
        center_rows <- data_boot %>% dplyr::filter(!!sym(group) %in% c(comparison, reference))
        for (cov in base_covariates) {
          x <- center_rows[[cov]]
          if (is.factor(x)) x <- as.numeric(as.character(x))
          x_mean <- mean(x, na.rm = TRUE)
          # If the original column is a factor (e.g., 0/1 stored as factor), coerce to numeric
          # so the centered values work correctly in the regression formulas.
          if (is.factor(data_boot[[cov]])) {
            data_boot[[cov]] <- as.numeric(as.character(data_boot[[cov]]))
          }
          data_boot[[cov]] <- data_boot[[cov]] - x_mean
        }

        data_r1 <- data_boot %>% filter(!!sym(group) == comparison)
        data_r0 <- data_boot %>% filter(!!sym(group) == reference)
        
        # Fit model for Y
        fit.y <- lm(y_form, data = data_boot)
        
        # Predict outcome after incorporating predicted values of M and A (mu)
        dat_1 <- data_boot
        dat_1[[mediator1]] <- factor(mediator1_fixed, levels = levels(data_boot[[mediator1]]))
        dat_1[[mediator2]] <- factor(mediator2_fixed, levels = levels(data_boot[[mediator2]]))
        data_boot$muldm <- predict(fit.y, newdata = dat_1)
        # Reference anchor (wy0_policy) will be set after the nested-imputation step below.
        
        # Nested imputation:
        #   - inner conditional: E[Y | R, X1, M1=1, X2, M2=1, C] via data_boot$muldm
        #   - outer conditional: E[ inner | R, X1, M1, C ] via regression of muldm on (M1, confounders1, base_covariates)
        #   - marginal over base_covariates: via intercept in lm(nu ~ base_covariates) after centering
        #
        # Comparison arm (R = comparison)
        # Outer regression (comparison arm): do NOT condition on confounders2 here
        fit_final <- lm(
          as.formula(paste0(
            "muldm ~ ",
            paste(c(mediator1, base_covariates, confounders1), collapse = " + ")
          )),
          data = data_boot %>% filter(!!sym(group) == comparison)
        )
        data_boot$nu <- predict(fit_final, newdata = dat_1)
        b <- lm(
          as.formula(paste0("nu ~ ", paste(base_covariates, collapse = " + "))),
          data = data_boot %>% filter(!!sym(group) == comparison)
        )

        # Reference arm (R = reference) for the same nested imputation anchor
        fit_final_ref <- lm(
          as.formula(paste0(
            "muldm ~ ",
            paste(c(mediator1, base_covariates, confounders1), collapse = " + ")
          )),
          data = data_boot %>% filter(!!sym(group) == reference)
        )
        data_boot$nu_ref <- predict(fit_final_ref, newdata = dat_1)
        b_ref <- lm(
          as.formula(paste0("nu_ref ~ ", paste(base_covariates, collapse = " + "))),
          data = data_boot %>% filter(!!sym(group) == reference)
        )
        
        # Pure Weighting
        fit.m1 <- glm(m_form, data = data_r1, family = binomial(link = "logit"))
        fit.a1 <- glm(a_form, data = data_r1, family = binomial(link = "logit"))
        fit.m0_wgt <- glm(m_form, data = data_r0, family = binomial(link = "logit"))
        fit.a0_wgt <- glm(a_form, data = data_r0, family = binomial(link = "logit"))
        
        pm1 <- predict(fit.m1, data_boot, type = "response")
        pa1 <- predict(fit.a1, data_boot, type = "response")
        pm0 <- predict(fit.m0_wgt, data_boot, type = "response")
        pa0 <- predict(fit.a0_wgt, data_boot, type = "response")
        
        # Calculate weights       
        A_obs <- as.integer(as.character(data_boot[[mediator1]]))
        M_obs <- as.integer(as.character(data_boot[[mediator2]]))
        
        pA_fixed <- if (mediator1_fixed == 1) pa1 else (1 - pa1)
        pM_fixed <- if (mediator2_fixed == 1) pm1 else (1 - pm1)
        
        WM <- ifelse(
          data_boot[[group]] == comparison & A_obs == mediator1_fixed & M_obs == mediator2_fixed,
          1 / pM_fixed,
          0
        )
        
        # Trim weights
        WA <- ifelse(
          data_boot[[group]] == comparison & A_obs == mediator1_fixed,
          1 / pA_fixed,
          0
        )
        
        # combined weight for fixed-both
        WAM <- WA * WM
        
        # Trim weight
        lower <- quantile(WAM[WAM > 0], 0.01, na.rm = TRUE)
        upper <- quantile(WAM[WAM > 0], 0.99, na.rm = TRUE)
        WAM[WAM > upper] <- upper
        WAM[WAM < lower & WAM >0] <- lower
        data_boot$WAM <- WAM
        
        # Compute the reference anchor with the same weighting estimator style
        # as zeta_wgt: wy0_wgt is the weighted intercept from
        # lm(Y ~ base_covariates) using reference-group weights for M1=mediator1_fixed and M2=mediator2_fixed.
        pA_fixed_ref <- if (mediator1_fixed == 1) pa0 else (1 - pa0)
        pM_fixed_ref <- if (mediator2_fixed == 1) pm0 else (1 - pm0)
        WA_ref <- ifelse(
          data_boot[[group]] == reference & A_obs == mediator1_fixed,
          1 / pA_fixed_ref,
          0
        )
        WM_ref <- ifelse(
          data_boot[[group]] == reference & A_obs == mediator1_fixed & M_obs == mediator2_fixed,
          1 / pM_fixed_ref,
          0
        )
        WAM_ref <- WA_ref * WM_ref
        wpos_ref <- WAM_ref[WAM_ref > 0]
        if (length(wpos_ref) > 0) {
          lower_ref <- quantile(wpos_ref, 0.01, na.rm = TRUE)
          upper_ref <- quantile(wpos_ref, 0.99, na.rm = TRUE)
          WAM_ref[WAM_ref > upper_ref] <- upper_ref
          WAM_ref[WAM_ref < lower_ref & WAM_ref > 0] <- lower_ref
        }
        
        
        # Weighted Y Calculation
        wmu1xdm <- lm(as.formula(paste0(outcome, " ~ ", paste(base_covariates, collapse = " + "))), weights = WAM, # WA * WM 
                      data = data_boot %>% filter(!!sym(group) == comparison))
        
        # Imputation and Weighting
        wx_mu <- lm(as.formula(paste0("muldm", " ~ ", paste(base_covariates, collapse = " + "))), weights = WAM, # WA
                    data = data_boot %>% filter(!!sym(group) == comparison))
        
        # Triply Robust Estimation
        wx_nu <- lm(as.formula(paste0("nu", " ~ ", paste(base_covariates, collapse = " + "))), weights = WAM, # WA
                    data = data_boot %>% filter(!!sym(group) == comparison))
        data_boot$mu <- predict(fit.y, newdata = data_boot, type = "response")
        wxwm_mu <- lm(as.formula(paste0("mu", " ~ ", paste(base_covariates, collapse = " + "))), weights = WAM, # WA * WM
                      data = data_boot %>% filter(!!sym(group) == comparison))
        
        # Reference-group comparable quantity for the triply robust term
        # term = b(intercept) + (wx_mu - wx_nu) + (wmu1xdm - wxwm_mu)
        data_ref_tr <- data_boot %>% filter(!!sym(group) == reference)
        WAM_ref_tr <- WAM_ref[data_boot[[group]] == reference]

        wx_mu_ref_tr <- lm(
          as.formula(paste0("muldm", " ~ ", paste(base_covariates, collapse = " + "))),
          weights = WAM_ref_tr,
          data = data_ref_tr
        )
        wx_nu_ref_tr <- lm(
          as.formula(paste0("nu_ref", " ~ ", paste(base_covariates, collapse = " + "))),
          weights = WAM_ref_tr,
          data = data_ref_tr
        )
        wmu1xdm_ref_tr <- lm(
          as.formula(paste0(outcome, " ~ ", paste(base_covariates, collapse = " + "))),
          weights = WAM_ref_tr,
          data = data_ref_tr
        )
        wxwm_mu_ref_tr <- lm(
          as.formula(paste0("mu", " ~ ", paste(base_covariates, collapse = " + "))),
          weights = WAM_ref_tr,
          data = data_ref_tr
        )
        term_comp <- b$coef[1] + (coef(wx_mu)[1] - coef(wx_nu)[1]) + (wmu1xdm$coef[1] - coef(wxwm_mu)[1])
        term_ref  <- b_ref$coef[1] + (coef(wx_mu_ref_tr)[1] - coef(wx_nu_ref_tr)[1]) +
          (wmu1xdm_ref_tr$coef[1] - coef(wxwm_mu_ref_tr)[1])
        zeta_tr <- term_comp - term_ref
        
        # Total disparity tau via centered-covariate regression:
        # tau = sum_C {E[Y|R=comparison,C] - E[Y|R=reference,C]} P(C).
        # With centered base_covariates, this equals the coefficient on the binary group indicator
        # in Y ~ R_ind_tau + base_covariates.
        tau_data <- data_boot %>% filter(!!sym(group) %in% c(comparison, reference))
        tau_data$R_ind_tau <- ifelse(tau_data[[group]] == comparison, 1, 0)
        tau_fit <- lm(
          as.formula(paste0(outcome, " ~ R_ind_tau + ", paste(base_covariates, collapse = " + "))),
          data = tau_data
        )
        tau_glm <- coef(tau_fit)[["R_ind_tau"]]
        
        delta_tr <- tau_glm - zeta_tr
        
        # Return tau, delta, and zeta
        return(c(tau_glm, delta_tr, zeta_tr))
      }

      # Formulas for the models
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
          interaction_terms <- exprs(!!sym(group) * !!sym(mediator2), !!sym(group) * !!sym(mediator1))
          y_rhs <- c(base_covariates, group, confounders1, mediator1, confounders2, mediator2) %>%
            map(~ sym(.x)) %>%
            reduce(~ expr(!!.x + !!.y))
          y_rhs <- expr(!!y_rhs + !!(interaction_terms[[1]]) + !!(interaction_terms[[2]]))
          y_form <- as.formula(expr(!!sym(outcome) ~ !!y_rhs))
      
      # Bootstrap: clustered (cluster_id) or row resampling (NULL)
      if (is.null(cluster_id)) {
        glm_results <- replicate(n_bootstrap, {
          idx <- sample.int(nrow(data), nrow(data), replace = TRUE)
          boot_data <- data[idx, , drop = FALSE]
          disparity_calculation_glm(boot_data)
        }, simplify = TRUE)
      } else {
        clusters <- unique(data[[cluster_id]])
        glm_results <- replicate(n_bootstrap, {
          sampled_clusters <- sample(clusters, length(clusters), replace = TRUE)
          boot_data <- data %>% filter(!!sym(cluster_id) %in% sampled_clusters)
          disparity_calculation_glm(boot_data)
        }, simplify = TRUE)
      }
    
      # Calculate means of all tau, delta, and zeta estimates
      tau_glm <- mean(glm_results[1, ])
      delta_glm <- mean(glm_results[2, ])
      zeta_glm <- mean(glm_results[3, ])

      # Calculate standard errors from the bootstrap results
      tau_glm_se <- sd(glm_results[1, ])
      delta_glm_se <- sd(glm_results[2, ])
      zeta_glm_se <- sd(glm_results[3, ])

      # Return the results with standard errors for tau, delta, and zeta
      return(list(
        tau_glm = tau_glm, delta_glm = delta_glm, zeta_glm = zeta_glm,
        tau_glm_se = tau_glm_se, delta_glm_se = delta_glm_se, zeta_glm_se = zeta_glm_se
      ))
    }

cda_glm_fxeq <- function(med_covariates = NULL, base_covariates, group, confounders1, confounders2,
  mediator1, mediator2, outcome, data, comparison, reference, mediator1_fixed, 
  cluster_id = NULL, n_bootstrap = 1000, seed = 123) {
  set.seed(seed)

      disparity_calculation_glm <- function(data_boot) {
    
        # Subset data for the reference and comparison groups
        data_r0 <- data_boot %>% dplyr::filter(!!rlang::sym(group) == reference)
        data_r1 <- data_boot %>% dplyr::filter(!!rlang::sym(group) == comparison)

        # Center base covariates for marginal effects (comparison + reference)
        center_rows <- data_boot %>% dplyr::filter(!!rlang::sym(group) %in% c(comparison, reference))
        coerce_numeric <- function(v) {
          if (is.factor(v)) v <- as.character(v)
          if (is.character(v)) v <- suppressWarnings(as.numeric(v))
          if (is.logical(v)) v <- as.numeric(v)
          v
        }
        for (cov in base_covariates) {
          center_v <- coerce_numeric(center_rows[[cov]])
          x_mean <- mean(center_v, na.rm = TRUE)
          if (is.nan(x_mean) || is.na(x_mean)) {
            stop(paste0("base_covariate '", cov, "' cannot be centered (non-numeric / all-NA after coercion)."))
          }
          data_boot[[cov]] <- coerce_numeric(data_boot[[cov]]) - x_mean
        }
        # Recreate subsets with centered covariates
        data_r0 <- data_boot %>% dplyr::filter(!!rlang::sym(group) == reference)
        data_r1 <- data_boot %>% dplyr::filter(!!rlang::sym(group) == comparison)

        # Handle empty med_covariates
        med_covariates_str <- if (is.null(med_covariates) || length(med_covariates) == 0) {
          "1"
        } else {
          paste(med_covariates, collapse = " + ")
        }
    
        # Fit model for mediator2 in reference group
        fit.m0 <- glm(
          as.formula(paste0(mediator2, " ~ ", med_covariates_str)),
          data = data_r0, family = binomial(link = "logit")
        )
        pm0 <- predict(fit.m0, data_boot, type = "response")
    
        # Fit model for Y
        fit.y <- lm(y_form, data = data_boot)
    
        # Imputation (fixed A; M drawn from reference-group model)
        dat_1 <- data_boot
        dat_1[[mediator1]] <- factor(mediator1_fixed, levels = levels(data_boot[[mediator1]]))
        dat_1[[mediator2]] <- as.factor(rbinom(length(pm0), size = 1, prob = pm0))
        data_boot$muldm <- predict(fit.y, newdata = dat_1)
    
        # Fit final model
        fit_final <- lm(
          as.formula(paste0("muldm", " ~ ", paste(c(mediator1, base_covariates, confounders1), collapse = " + "))),
          data = data_boot %>% dplyr::filter(!!rlang::sym(group) == comparison)
        )
        data_boot$nu <- predict(fit_final, newdata = dat_1)
    
        b <- lm(
          as.formula(paste0("nu", " ~ ", paste(base_covariates, collapse = " + "))),
          data = data_boot %>% dplyr::filter(!!rlang::sym(group) == comparison)
        )

        # Comparable intercept for the reference group (same policy-imputed `nu`)
        b_ref <- lm(
          as.formula(paste0("nu", " ~ ", paste(base_covariates, collapse = " + "))),
          data = data_boot %>% dplyr::filter(!!rlang::sym(group) == reference)
        )
    
        # Fit models for weighting
        fit.m1 <- glm(m_form, data = data_r1, family = binomial(link = "logit"))
        fit.a1 <- glm(a_form, data = data_r1, family = binomial(link = "logit"))
        pm1 <- predict(fit.m1, data_boot, type = "response")
        pa1 <- predict(fit.a1, data_boot, type = "response")
        
        # Reference-side mediator1 model (needed for comparable reference weighting anchor)
        fit.a0 <- glm(a_form, data = data_r0, family = binomial(link = "logit"))
        pa0 <- predict(fit.a0, data_boot, type = "response")
    
        # Get observed mediator values
        A_obs <- as.integer(as.character(data_boot[[mediator1]]))
        M_obs <- as.integer(as.character(data_boot[[mediator2]]))
    
        # Calculate weights
        pA_fixed <- if (mediator1_fixed == 1) pa1 else (1 - pa1)
    
        WA <- ifelse(
          data_boot[[group]] == comparison & A_obs == mediator1_fixed,
          1 / pA_fixed,
          0
        )
    
        WM <- ifelse(
          data_boot[[group]] == comparison & A_obs == mediator1_fixed & M_obs == 1,
          pm0 / pm1,
          ifelse(
            data_boot[[group]] == comparison & A_obs == mediator1_fixed & M_obs == 0,
            (1 - pm0) / (1 - pm1),
            0
          )
        )
    
        WAM <- WA * WM
    
        # Trim weights
        lower <- quantile(WAM[WAM > 0], 0.01, na.rm = TRUE)
        upper <- quantile(WAM[WAM > 0], 0.99, na.rm = TRUE)
        WAM[WAM > upper] <- upper
        WAM[WAM < lower & WAM > 0] <- lower
        data_boot$WAM <- WAM

        # Comparable reference-group weights (policy-aligned; same fixed interventions)
        pA_fixed_ref <- ifelse(mediator1_fixed == 1, pa0, (1 - pa0))
        WA_ref <- ifelse(
          data_boot[[group]] == reference & A_obs == mediator1_fixed,
          1 / pA_fixed_ref,
          0
        )
        
        # In reference group, mediator2 transport under the policy is already pm0 -> pm0,
        # so WM_ref = 1 when A is fixed; keep explicit form for clarity.
        # However, avoid the (pm0 / pm0) denominator (which depends on a different mediator2 model),
        # and instead compute pm_ref from the same m_form on the reference arm.
        fit.m_ref <- glm(m_form, data = data_r0, family = binomial(link = "logit"))
        pm_ref <- predict(fit.m_ref, data_boot, type = "response")
        WM_ref <- ifelse(
          data_boot[[group]] == reference & A_obs == mediator1_fixed & M_obs == 1,
          ifelse(pm_ref == 0 | pm_ref == 1, 1, pm0 / pm_ref),
          ifelse(
            data_boot[[group]] == reference & A_obs == mediator1_fixed & M_obs == 0,
            ifelse(pm_ref == 0 | pm_ref == 1, 1, (1 - pm0) / (1 - pm_ref)),
            0
          )
        )
        WAM_ref <- WA_ref * WM_ref
        
        # Trim reference weights
        wpos_ref <- WAM_ref[WAM_ref > 0]
        if (length(wpos_ref) > 0) {
          lower_ref <- quantile(wpos_ref, 0.01, na.rm = TRUE)
          upper_ref <- quantile(wpos_ref, 0.99, na.rm = TRUE)
          WAM_ref[WAM_ref > upper_ref] <- upper_ref
          WAM_ref[WAM_ref < lower_ref & WAM_ref > 0] <- lower_ref
        }
        WAM_ref_sub <- WAM_ref[data_boot[[group]] == reference]
        data_ref_sub <- data_boot %>% dplyr::filter(!!rlang::sym(group) == reference)
    
        # Weighted Y Calculation
        wmu1xdm <- lm(
          as.formula(paste0(outcome, " ~ ", paste(base_covariates, collapse = " + "))),
          weights = WAM,
          data = data_boot %>% dplyr::filter(!!rlang::sym(group) == comparison)
        )

        # Comparable reference wmu1xdm anchor
        wmu1xdm_ref <- lm(
          as.formula(paste0(outcome, " ~ ", paste(base_covariates, collapse = " + "))),
          weights = WAM_ref_sub,
          data = data_ref_sub
        )
    
        # Imputation and Weighting
        wx_mu <- lm(
          as.formula(paste0("muldm", " ~ ", paste(base_covariates, collapse = " + "))),
          weights = WAM,
          data = data_boot %>% dplyr::filter(!!rlang::sym(group) == comparison)
        )

        wx_mu_ref <- lm(
          as.formula(paste0("muldm", " ~ ", paste(base_covariates, collapse = " + "))),
          weights = WAM_ref_sub,
          data = data_ref_sub
        )
    
        # Triply Robust Estimation
        wx_nu <- lm(
          as.formula(paste0("nu", " ~ ", paste(base_covariates, collapse = " + "))),
          weights = WAM,
          data = data_boot %>% dplyr::filter(!!rlang::sym(group) == comparison)
        )

        wx_nu_ref <- lm(
          as.formula(paste0("nu", " ~ ", paste(base_covariates, collapse = " + "))),
          weights = WAM_ref_sub,
          data = data_ref_sub
        )
    
        data_boot$mu <- predict(fit.y, newdata = data_boot, type = "response")
        # Ensure reference subset carries `mu` after it is created
        data_ref_sub$mu <- data_boot$mu[data_boot[[group]] == reference]
        wxwm_mu <- lm(
          as.formula(paste0("mu", " ~ ", paste(base_covariates, collapse = " + "))),
          weights = WAM,
          data = data_boot %>% dplyr::filter(!!rlang::sym(group) == comparison)
        )
        wxwm_mu_ref <- lm(
          as.formula(paste0("mu", " ~ ", paste(base_covariates, collapse = " + "))),
          weights = WAM_ref_sub,
          data = data_boot %>% dplyr::filter(!!rlang::sym(group) == reference)
        )
    
        # Triply robust "policy term" (same interventions applied to both groups via `dat_1`)
        term_comp <- b$coef[1] +
          (coef(wx_mu)[1] - coef(wx_nu)[1]) +
          (wmu1xdm$coef[1] - coef(wxwm_mu)[1])
        
        # Disparity reduction (delta) and remaining disparity (zeta)
        # Reference anchor `wy0_policy` is computed from `data_boot$muldm` under the same M1/M2 interventions.
        
        
        term_ref <- b_ref$coef[1] +
          (coef(wx_mu_ref)[1] - coef(wx_nu_ref)[1]) +
          (wmu1xdm_ref$coef[1] - coef(wxwm_mu_ref)[1])
        
        zeta_tr <- term_comp - term_ref

        # Total disparity tau via centered-covariate regression (same as cda_glm_fxfx)
        tau_data <- data_boot %>% dplyr::filter(!!rlang::sym(group) %in% c(comparison, reference))
        tau_data$R_ind_tau <- ifelse(tau_data[[group]] == comparison, 1, 0)
        tau_fit <- lm(
          as.formula(paste0(outcome, " ~ R_ind_tau + ", paste(base_covariates, collapse = " + "))),
          data = tau_data
        )
        tau_glm <- coef(tau_fit)[["R_ind_tau"]]
        delta_tr <- tau_glm - zeta_tr
    
        return(c(tau_glm, delta_tr, zeta_tr))
      }
    
      # Formulas for the models
      a_rhs <- c(base_covariates, confounders1) %>%
        purrr::map(~ rlang::sym(.x)) %>%
        purrr::reduce(~ rlang::expr(!!.x + !!.y))
      a_form <- as.formula(rlang::expr(!!rlang::sym(mediator1) ~ !!a_rhs))
    
      m_rhs <- c(base_covariates, confounders1, mediator1, confounders2) %>%
        purrr::map(~ rlang::sym(.x)) %>%
        purrr::reduce(~ rlang::expr(!!.x + !!.y))
      m_form <- as.formula(rlang::expr(!!rlang::sym(mediator2) ~ !!m_rhs))
    
      interaction_terms <- rlang::exprs(!!rlang::sym(group) * !!rlang::sym(mediator2),
                                       !!rlang::sym(group) * !!rlang::sym(mediator1))
      y_rhs <- c(base_covariates, group, confounders1, mediator1, confounders2, mediator2) %>%
        purrr::map(~ rlang::sym(.x)) %>%
        purrr::reduce(~ rlang::expr(!!.x + !!.y))
      y_rhs <- rlang::expr(!!y_rhs + !!(interaction_terms[[1]]) + !!(interaction_terms[[2]]))
      y_form <- as.formula(rlang::expr(!!rlang::sym(outcome) ~ !!y_rhs))
    
      # Bootstrap: clustered (cluster_id) or row resampling (NULL)
      if (is.null(cluster_id)) {
        glm_results <- replicate(n_bootstrap, {
          idx <- sample.int(nrow(data), nrow(data), replace = TRUE)
          boot_data <- data[idx, , drop = FALSE]
          disparity_calculation_glm(boot_data)
        }, simplify = TRUE)
      } else {
        clusters <- unique(data[[cluster_id]])
        glm_results <- replicate(n_bootstrap, {
          sampled_clusters <- sample(clusters, length(clusters), replace = TRUE)
          boot_data <- data %>% dplyr::filter(!!rlang::sym(cluster_id) %in% sampled_clusters)
          disparity_calculation_glm(boot_data)
        }, simplify = TRUE)
      }
    
      list(
        tau_glm     = mean(glm_results[1, ]),
        delta_glm   = mean(glm_results[2, ]),
        zeta_glm    = mean(glm_results[3, ]),
        tau_glm_se  = sd(glm_results[1, ]),
        delta_glm_se = sd(glm_results[2, ]),
        zeta_glm_se = sd(glm_results[3, ])
      )
    }

cda_glm_eqfx <- function(med_covariates = NULL, base_covariates, group, confounders1, confounders2,
  mediator1, mediator2, outcome, data, comparison, reference, mediator2_fixed,                    
  cluster_id = NULL, n_bootstrap = 1000, seed = 123) {
      set.seed(seed)
    
      disparity_calculation_glm <- function(data_boot) {
    
        # Center base covariates over (comparison, reference) for marginal effects
        center_rows <- data_boot %>% dplyr::filter(!!rlang::sym(group) %in% c(comparison, reference))
        coerce_numeric <- function(v) {
          if (is.factor(v)) v <- as.character(v)
          if (is.character(v)) v <- suppressWarnings(as.numeric(v))
          if (is.logical(v)) v <- as.numeric(v)
          v
        }
        for (cov in base_covariates) {
          center_v <- coerce_numeric(center_rows[[cov]])
          x_mean <- mean(center_v, na.rm = TRUE)
          if (is.nan(x_mean) || is.na(x_mean)) {
            stop(paste0("base_covariate '", cov, "' cannot be centered (non-numeric / all-NA after coercion)."))
          }
          data_boot[[cov]] <- coerce_numeric(data_boot[[cov]]) - x_mean
        }
        # Recreate subsets so they use the centered covariates
        data_r0 <- data_boot %>% dplyr::filter(!!rlang::sym(group) == reference)
        data_r1 <- data_boot %>% dplyr::filter(!!rlang::sym(group) == comparison)
    
        # Handle empty med_covariates
        med_covariates_str <- if (is.null(med_covariates) || length(med_covariates) == 0) {
          "1"
        } else {
          paste(med_covariates, collapse = " + ")
        }
    
        # Fit model for mediator1 in reference group
        fit.a0 <- glm(
          as.formula(paste0(mediator1, " ~ ", med_covariates_str)),
          data = data_r0, family = binomial(link = "logit")
        )
        pa0 <- predict(fit.a0, data_boot, type = "response")
    
        # Fit model for Y
        fit.y <- lm(y_form, data = data_boot)
    
        # Imputation (A drawn from reference-group model; fixed M)
        dat_1 <- data_boot
        dat_1[[mediator1]] <- as.factor(rbinom(length(pa0), size = 1, prob = pa0))
        dat_1[[mediator2]] <- factor(mediator2_fixed, levels = levels(data_boot[[mediator2]]))
        data_boot$muldm <- predict(fit.y, newdata = dat_1)
    
        # Fit final model
        fit_final <- lm(
          as.formula(paste0("muldm", " ~ ", paste(c(mediator1, base_covariates, confounders1), collapse = " + "))),
          data = data_boot %>% dplyr::filter(!!rlang::sym(group) == comparison)
        )
        data_boot$nu <- predict(fit_final, newdata = dat_1)
    
        b <- lm(
          as.formula(paste0("nu", " ~ ", paste(base_covariates, collapse = " + "))),
          data = data_boot %>% dplyr::filter(!!rlang::sym(group) == comparison)
        )
        
        # Comparable intercept for the reference group (same policy-imputed `nu`)
        b_ref <- lm(
          as.formula(paste0("nu", " ~ ", paste(base_covariates, collapse = " + "))),
          data = data_boot %>% dplyr::filter(!!rlang::sym(group) == reference)
        )
    
        # Fit models for weighting
        fit.m1 <- glm(m_form, data = data_r1, family = binomial(link = "logit"))
        fit.a1 <- glm(a_form, data = data_r1, family = binomial(link = "logit"))
        pm1 <- predict(fit.m1, data_boot, type = "response")
        pa1 <- predict(fit.a1, data_boot, type = "response")

        # Reference denominators for comparable transport weights
        fit.m_ref <- glm(m_form, data = data_r0, family = binomial(link = "logit"))
        pm_ref <- predict(fit.m_ref, data_boot, type = "response")
        fit.a_ref <- glm(a_form, data = data_r0, family = binomial(link = "logit"))
        pa_ref <- predict(fit.a_ref, data_boot, type = "response")
    
        # Get observed mediator values
        A_obs <- as.integer(as.character(data_boot[[mediator1]]))
        M_obs <- as.integer(as.character(data_boot[[mediator2]]))
    
        # Calculate weights
        WA <- ifelse(
          data_boot[[group]] == comparison & A_obs == 1,
          pa0 / pa1,
          ifelse(
            data_boot[[group]] == comparison & A_obs == 0,
            (1 - pa0) / (1 - pa1),
            0
          )
        )
    
        pM_fixed <- if (mediator2_fixed == 1) pm1 else (1 - pm1)
    
        WM <- ifelse(
          data_boot[[group]] == comparison & M_obs == mediator2_fixed,
          1 / pM_fixed,
          0
        )
    
        WAM <- WA * WM
    
        # Trim weights
        lower <- quantile(WAM[WAM > 0], 0.01, na.rm = TRUE)
        upper <- quantile(WAM[WAM > 0], 0.99, na.rm = TRUE)
        WAM[WAM > upper] <- upper
        WAM[WAM < lower & WAM > 0] <- lower
        data_boot$WAM <- WAM

        # Comparable reference-group weights (reference receives the same fixed intervention)
        WA_ref <- ifelse(
          data_boot[[group]] == reference & A_obs == 1,
          ifelse(pa_ref == 0 | pa_ref == 1, 1, pa0 / pa_ref),
          ifelse(
            data_boot[[group]] == reference & A_obs == 0,
            ifelse(pa_ref == 0 | pa_ref == 1, 1, (1 - pa0) / (1 - pa_ref)),
            0
          )
        )
        pM_fixed_ref <- if (mediator2_fixed == 1) pm_ref else (1 - pm_ref)
        WM_ref <- ifelse(
          data_boot[[group]] == reference & M_obs == mediator2_fixed,
          ifelse(pM_fixed_ref == 0 | pM_fixed_ref == 1, 1, 1 / pM_fixed_ref),
          0
        )
        WAM_ref <- WA_ref * WM_ref
        
        # Trim reference weights
        wpos_ref <- WAM_ref[WAM_ref > 0]
        if (length(wpos_ref) > 0) {
          lower_ref <- quantile(wpos_ref, 0.01, na.rm = TRUE)
          upper_ref <- quantile(wpos_ref, 0.99, na.rm = TRUE)
          WAM_ref[WAM_ref > upper_ref] <- upper_ref
          WAM_ref[WAM_ref < lower_ref & WAM_ref > 0] <- lower_ref
        }
        
        WAM_ref_sub <- WAM_ref[data_boot[[group]] == reference]
        data_ref_sub <- data_boot %>% dplyr::filter(!!rlang::sym(group) == reference)
    
        # Weighted Y Calculation
        wmu1xdm <- lm(
          as.formula(paste0(outcome, " ~ ", paste(base_covariates, collapse = " + "))),
          weights = WAM,
          data = data_boot %>% dplyr::filter(!!rlang::sym(group) == comparison)
        )

        wmu1xdm_ref <- lm(
          as.formula(paste0(outcome, " ~ ", paste(base_covariates, collapse = " + "))),
          weights = WAM_ref_sub,
          data = data_ref_sub
        )
    
        # Imputation and Weighting
        wx_mu <- lm(
          as.formula(paste0("muldm", " ~ ", paste(base_covariates, collapse = " + "))),
          weights = WAM,
          data = data_boot %>% dplyr::filter(!!rlang::sym(group) == comparison)
        )

        wx_mu_ref <- lm(
          as.formula(paste0("muldm", " ~ ", paste(base_covariates, collapse = " + "))),
          weights = WAM_ref_sub,
          data = data_ref_sub
        )
    
        # Triply Robust Estimation
        wx_nu <- lm(
          as.formula(paste0("nu", " ~ ", paste(base_covariates, collapse = " + "))),
          weights = WAM,
          data = data_boot %>% dplyr::filter(!!rlang::sym(group) == comparison)
        )

        wx_nu_ref <- lm(
          as.formula(paste0("nu", " ~ ", paste(base_covariates, collapse = " + "))),
          weights = WAM_ref_sub,
          data = data_ref_sub
        )
    
        data_boot$mu <- predict(fit.y, newdata = data_boot, type = "response")
        # Ensure reference subset carries `mu` after it is created
        data_ref_sub$mu <- data_boot$mu[data_boot[[group]] == reference]
        wxwm_mu <- lm(
          as.formula(paste0("mu", " ~ ", paste(base_covariates, collapse = " + "))),
          weights = WAM,
          data = data_boot %>% dplyr::filter(!!rlang::sym(group) == comparison)
        )
        wxwm_mu_ref <- lm(
          as.formula(paste0("mu", " ~ ", paste(base_covariates, collapse = " + "))),
          weights = WAM_ref_sub,
          data = data_ref_sub
        )
    
        term_comp <- b$coef[1] + (coef(wx_mu)[1] - coef(wx_nu)[1]) + (wmu1xdm$coef[1] - coef(wxwm_mu)[1])
        term_ref  <- b_ref$coef[1] + (coef(wx_mu_ref)[1] - coef(wx_nu_ref)[1]) + (wmu1xdm_ref$coef[1] - coef(wxwm_mu_ref)[1])
        
        zeta_tr  <- term_comp - term_ref

        # Total disparity tau via centered-covariate regression (same as cda_glm_fxfx)
        tau_data <- data_boot %>% dplyr::filter(!!rlang::sym(group) %in% c(comparison, reference))
        tau_data$R_ind_tau <- ifelse(tau_data[[group]] == comparison, 1, 0)
        tau_fit <- lm(
          as.formula(paste0(outcome, " ~ R_ind_tau + ", paste(base_covariates, collapse = " + "))),
          data = tau_data
        )
        tau_glm <- coef(tau_fit)[["R_ind_tau"]]
        delta_tr <- tau_glm - zeta_tr
    
        return(c(tau_glm, delta_tr, zeta_tr))
      }
    
      # Formulas for the models
      a_rhs <- c(base_covariates, confounders1) %>%
        purrr::map(~ rlang::sym(.x)) %>%
        purrr::reduce(~ rlang::expr(!!.x + !!.y))
      a_form <- as.formula(rlang::expr(!!rlang::sym(mediator1) ~ !!a_rhs))
    
      m_rhs <- c(base_covariates, confounders1, mediator1, confounders2) %>%
        purrr::map(~ rlang::sym(.x)) %>%
        purrr::reduce(~ rlang::expr(!!.x + !!.y))
      m_form <- as.formula(rlang::expr(!!rlang::sym(mediator2) ~ !!m_rhs))
    
      interaction_terms <- rlang::exprs(!!rlang::sym(group) * !!rlang::sym(mediator2),
                                       !!rlang::sym(group) * !!rlang::sym(mediator1))
      y_rhs <- c(base_covariates, group, confounders1, mediator1, confounders2, mediator2) %>%
        purrr::map(~ rlang::sym(.x)) %>%
        purrr::reduce(~ rlang::expr(!!.x + !!.y))
      y_rhs <- rlang::expr(!!y_rhs + !!(interaction_terms[[1]]) + !!(interaction_terms[[2]]))
      y_form <- as.formula(rlang::expr(!!rlang::sym(outcome) ~ !!y_rhs))
    
      # Bootstrap: clustered (cluster_id) or row resampling (NULL)
      if (is.null(cluster_id)) {
        glm_results <- replicate(n_bootstrap, {
          idx <- sample.int(nrow(data), nrow(data), replace = TRUE)
          boot_data <- data[idx, , drop = FALSE]
          disparity_calculation_glm(boot_data)
        }, simplify = TRUE)
      } else {
        clusters <- unique(data[[cluster_id]])
        glm_results <- replicate(n_bootstrap, {
          sampled_clusters <- sample(clusters, length(clusters), replace = TRUE)
          boot_data <- data %>% dplyr::filter(!!rlang::sym(cluster_id) %in% sampled_clusters)
          disparity_calculation_glm(boot_data)
        }, simplify = TRUE)
      }
    
      list(
        tau_glm      = mean(glm_results[1, ]),
        delta_glm    = mean(glm_results[2, ]),
        zeta_glm     = mean(glm_results[3, ]),
        tau_glm_se   = sd(glm_results[1, ]),
        delta_glm_se = sd(glm_results[2, ]),
        zeta_glm_se  = sd(glm_results[3, ])
      )
    }
    
    cda_glm_eqeq <- function(med_covariates = NULL, base_covariates, group, confounders1, confounders2, mediator1, mediator2, outcome, data, comparison, reference, cluster_id = NULL, n_bootstrap = 1000, seed = 123) {
      set.seed(seed)
      disparity_calculation_glm <- function(data_boot) {

        # Center base covariates over (comparison, reference) for marginal effects
        center_rows <- data_boot %>% dplyr::filter(!!sym(group) %in% c(comparison, reference))
        coerce_numeric <- function(v) {
          if (is.factor(v)) v <- as.character(v)
          if (is.character(v)) v <- suppressWarnings(as.numeric(v))
          if (is.logical(v)) v <- as.numeric(v)
          v
        }
        for (cov in base_covariates) {
          center_v <- coerce_numeric(center_rows[[cov]])
          x_mean <- mean(center_v, na.rm = TRUE)
          if (is.nan(x_mean) || is.na(x_mean)) {
            stop(paste0("base_covariate '", cov, "' cannot be centered (non-numeric / all-NA after coercion)."))
          }
          data_boot[[cov]] <- coerce_numeric(data_boot[[cov]]) - x_mean
        }

        # Recreate subsets so they share the centered numeric base_covariates
        data_r0 <- data_boot %>% filter(!!sym(group) == reference)
        data_r1 <- data_boot %>% filter(!!sym(group) == comparison)
        
        # Handle empty med_covariates
        med_covariates <- if (is.null(med_covariates) || length(med_covariates) == 0) "1" else paste(med_covariates, collapse = " + ")
        
        # Fit models for M and A
        fit.m0 <- glm(as.formula(paste0(mediator2, " ~ ", paste(med_covariates, collapse = " + "))), data = data_r0, family = binomial(link = "logit"))
        fit.a0 <- glm(as.formula(paste0(mediator1, " ~ ", paste(med_covariates, collapse = " + "))), data = data_r0, family = binomial(link = "logit"))
        
        pm0 <- predict(fit.m0, data_boot, type = "response")
        pa0 <- predict(fit.a0, data_boot, type = "response")
        
        # Fit model for Y
        fit.y <- lm(y_form, data = data_boot)
        
        # Predict outcome after incorporating predicted values of M and A (mu)
        dat_1 <- data_boot
        dat_1[[mediator2]] <- as.factor(rbinom(length(pm0), size = 1, prob = pm0)) 
        dat_1[[mediator1]] <- as.factor(rbinom(length(pa0), size = 1, prob = pa0)) 
        data_boot$muldm <- predict(fit.y, newdata = dat_1)
        
        # Fit final model
        fit_final <- lm(as.formula(paste0("muldm", " ~ ", paste(c(mediator1,base_covariates,confounders1), collapse = " + "))), data = data_boot %>% filter(!!sym(group) == comparison))
        data_boot$nu <- predict(fit_final, newdata =dat_1)
        b <- lm(as.formula(paste0("nu", " ~ ", paste(base_covariates, collapse = " + "))), data=data_boot%>% filter(!!sym(group) == comparison))

        # Reference arm nested-imputation anchor for zeta(G_{M1|R=0}, G_{M2|R=0})
        fit_final_ref <- lm(
          as.formula(paste0("muldm", " ~ ", paste(c(mediator1, base_covariates, confounders1), collapse = " + "))),
          data = data_boot %>% filter(!!sym(group) == reference)
        )
        data_boot$nu_ref <- predict(fit_final_ref, newdata = dat_1)
        b_ref <- lm(
          as.formula(paste0("nu_ref", " ~ ", paste(base_covariates, collapse = " + "))),
          data = data_boot %>% filter(!!sym(group) == reference)
        )
        
        # Pure Weighting
        fit.m1 <- glm(m_form, data = data_r1, family = binomial(link = "logit"))
        fit.a1 <- glm(a_form, data = data_r1, family = binomial(link = "logit"))
        
        pm1 <- predict(fit.m1, data_boot, type = "response")
        pa1 <- predict(fit.a1, data_boot, type = "response")
        
        # Calculate weights
        WM <- ifelse(data_boot[[group]] == comparison & data_boot[[mediator2]] == 1, pm0 / pm1,
                     ifelse(data_boot[[group]] == comparison & data_boot[[mediator2]] == 0, (1 - pm0) / (1 - pm1), 0))
        # Trim weights
        lower_bound <- quantile(WM[WM > 0], 0.01, na.rm = TRUE)
        upper_bound <- quantile(WM[WM > 0], 0.99, na.rm = TRUE)
        WM[WM > upper_bound] <- upper_bound
        WM[WM < lower_bound & WM > 0] <- lower_bound
        data_boot$WM <- WM
 
        WA <- ifelse(data_boot[[group]] == comparison & data_boot[[mediator1]] == 1, pa0 / pa1,
                     ifelse(data_boot[[group]] == comparison & data_boot[[mediator1]] == 0, (1-pa0) / (1 - pa1), 0))
        # Trim weights
        lower_bounda <- quantile(WA[WA > 0], 0.01, na.rm = TRUE)
        upper_bounda <- quantile(WA[WA > 0], 0.99, na.rm = TRUE)
        WA[WA > upper_bounda] <- upper_bounda
        WA[WA < lower_bounda & WA > 0] <- lower_bounda
        data_boot$WA <- WA
        
        # Weighted Y Calculation
        wmu1xdm <- lm(as.formula(paste0(outcome, " ~ ", paste(base_covariates, collapse = " + "))), weights = WA * WM, 
                      data = data_boot %>% filter(!!sym(group) == comparison))
        # Imputation and Weighting
        wx_mu <- lm(as.formula(paste0("muldm", " ~ ", paste(base_covariates, collapse = " + "))), weights = WA, data = data_boot %>% filter(!!sym(group) == comparison))
        wx_mu_ref <- lm(as.formula(paste0("muldm", " ~ ", paste(base_covariates, collapse = " + "))), data = data_boot %>% filter(!!sym(group) == reference))
        
        # Triply Robust Estimation
        wx_nu <- lm(as.formula(paste0("nu", " ~ ", paste(base_covariates, collapse = " + "))), weights = WA, data = data_boot %>% filter(!!sym(group) == comparison))
        data_boot$mu <- predict(fit.y, newdata = data_boot, type = "response")
        wxwm_mu <- lm(as.formula(paste0("mu", " ~ ", paste(base_covariates, collapse = " + "))), weights = WM* WA, data = data_boot %>% filter(!!sym(group) == comparison))
        
        # Triply robust reference-consistent zeta_tr (matches cda_glm_fxfx style term_comp - term_ref)
        term_comp <- b$coef[1] +
          (coef(wx_mu)[1] - coef(wx_nu)[1]) +
          (wmu1xdm$coef[1] - coef(wxwm_mu)[1])

        wx_nu_ref <- lm(
          as.formula(paste0("nu_ref", " ~ ", paste(base_covariates, collapse = " + "))),
          data = data_boot %>% filter(!!sym(group) == reference)
        )
        
        # Reference-group mediator fits for transport weights (pm_ref, pa_ref)
        fit.m_ref <- glm(m_form, data = data_r0, family = binomial(link = "logit"))
        pm_ref <- predict(fit.m_ref, data_boot, type = "response")
        fit.a_ref <- glm(a_form, data = data_r0, family = binomial(link = "logit"))
        pa_ref <- predict(fit.a_ref, data_boot, type = "response")

        # Transport weights for reference term (W_ref = WA_ref * WM_ref; eqeq fixed levels implicitly 1)
        WA_ref_tr <- ifelse(
          data_boot[[group]] == reference & data_boot[[mediator1]] == 1,
          ifelse(pa_ref == 0 | pa_ref == 1, 1, pa0 / pa_ref),
          ifelse(
            data_boot[[group]] == reference & data_boot[[mediator1]] != 1,
            ifelse(pa_ref == 0 | pa_ref == 1, 1, (1 - pa0) / (1 - pa_ref)),
            0
          )
        )
        WM_ref_tr <- ifelse(
          data_boot[[group]] == reference & data_boot[[mediator2]] == 1,
          ifelse(pm_ref == 0 | pm_ref == 1, 1, pm0 / pm_ref),
          ifelse(
            data_boot[[group]] == reference & data_boot[[mediator2]] != 1,
            ifelse(pm_ref == 0 | pm_ref == 1, 1, (1 - pm0) / (1 - pm_ref)),
            0
          )
        )
        W_ref_tr <- WA_ref_tr * WM_ref_tr
        wpos_ref_tr <- W_ref_tr[W_ref_tr > 0]
        if (length(wpos_ref_tr) > 0) {
          lower_ref_tr <- quantile(wpos_ref_tr, 0.01, na.rm = TRUE)
          upper_ref_tr <- quantile(wpos_ref_tr, 0.99, na.rm = TRUE)
          W_ref_tr[W_ref_tr > upper_ref_tr] <- upper_ref_tr
          W_ref_tr[W_ref_tr < lower_ref_tr & W_ref_tr > 0] <- lower_ref_tr
        }

        data_ref_tr <- data_boot %>% filter(!!sym(group) == reference)
        W_ref_tr_sub <- W_ref_tr[data_boot[[group]] == reference]
        
        wmu1xdm_ref_tr <- lm(
          as.formula(paste0(outcome, " ~ ", paste(base_covariates, collapse = " + "))),
          weights = W_ref_tr_sub,
          data = data_ref_tr
        )
        wxwm_mu_ref_tr <- lm(
          as.formula(paste0("mu", " ~ ", paste(base_covariates, collapse = " + "))),
          weights = W_ref_tr_sub,
          data = data_ref_tr
        )

        term_ref <- b_ref$coef[1] +
          (coef(wx_mu_ref)[1] - coef(wx_nu_ref)[1]) +
          (wmu1xdm_ref_tr$coef[1] - coef(wxwm_mu_ref_tr)[1])

        zeta_tr <- term_comp - term_ref
        
        # tau via centered-covariate regression (total disparity)
        tau_data <- data_boot %>% filter(!!sym(group) %in% c(comparison, reference))
        tau_data$R_ind_tau <- ifelse(tau_data[[group]] == comparison, 1, 0)
        tau_fit <- lm(
          as.formula(paste0(outcome, " ~ R_ind_tau + ", paste(base_covariates, collapse = " + "))),
          data = tau_data
        )
        tau_glm <- coef(tau_fit)[["R_ind_tau"]]
        
        # delta = tau - zeta
        delta_tr <- tau_glm - zeta_tr
        
        # Return tau, delta, and zeta
        return(c(tau_glm, delta_tr, zeta_tr))
      }

      # Formulas for the models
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
          interaction_terms <- exprs(!!sym(group) * !!sym(mediator2), !!sym(group) * !!sym(mediator1))
          y_rhs <- c(base_covariates, group, confounders1, mediator1, confounders2, mediator2) %>%
            map(~ sym(.x)) %>%
            reduce(~ expr(!!.x + !!.y))
          y_rhs <- expr(!!y_rhs + !!(interaction_terms[[1]]) + !!(interaction_terms[[2]]))
          y_form <- as.formula(expr(!!sym(outcome) ~ !!y_rhs))
      
      # Bootstrap: clustered (cluster_id) or row resampling (NULL)
      if (is.null(cluster_id)) {
        glm_results <- replicate(n_bootstrap, {
          idx <- sample.int(nrow(data), nrow(data), replace = TRUE)
          boot_data <- data[idx, , drop = FALSE]
          disparity_calculation_glm(boot_data)
        }, simplify = TRUE)
      } else {
        clusters <- unique(data[[cluster_id]])
        glm_results <- replicate(n_bootstrap, {
          sampled_clusters <- sample(clusters, length(clusters), replace = TRUE)
          boot_data <- data %>% filter(!!sym(cluster_id) %in% sampled_clusters)
          disparity_calculation_glm(boot_data)
        }, simplify = TRUE)
      }
    
      # Calculate means of all tau, delta, and zeta estimates
      tau_glm <- mean(glm_results[1, ])
      delta_glm <- mean(glm_results[2, ])
      zeta_glm <- mean(glm_results[3, ])
      
      # Calculate standard errors from the bootstrap results
      tau_glm_se <- sd(glm_results[1, ])
      delta_glm_se <- sd(glm_results[2, ])
      zeta_glm_se <- sd(glm_results[3, ])
      
      # Return the results with standard errors for tau, delta, and zeta
      return(list(
        tau_glm = tau_glm, delta_glm = delta_glm, zeta_glm = zeta_glm,
        tau_glm_se = tau_glm_se, delta_glm_se = delta_glm_se, zeta_glm_se = zeta_glm_se
      ))
    }
        

#:::::::::::::::::::::::::::::::::::::::
# Function 3: DML (XGBoost + cross-fitting)
#:::::::::::::::::::::::::::::::::::::::   
 
    cda_dml_fxfx <- function(base_covariates, group, confounders1, confounders2, 
                                           mediator1, mediator2, outcome, data, comparison, reference, mediator1_fixed, mediator2_fixed,
                                           cluster_id = NULL, n_bootstrap = 1000, K = 5, seed = 123, hyperparams = NULL, n_cores = NULL) {
      set.seed(seed)
      disparity_calculation_dml <- function(boot_data, K = 5) {
        
        # Center base covariates for marginalization over C (consistent with cda_glm_fxfx)
        center_rows <- boot_data %>% dplyr::filter(!!sym(group) %in% c(comparison, reference))
        as_double_matrix <- function(m) {
          m <- as.matrix(m)
          storage.mode(m) <- "double"
          m
        }
        coerce_numeric <- function(v) {
          if (is.factor(v)) v <- as.character(v)
          if (is.logical(v)) v <- as.numeric(v)
          if (is.character(v)) v <- suppressWarnings(as.numeric(v))
          v
        }
        for (cov in base_covariates) {
          x_num <- coerce_numeric(center_rows[[cov]])
          x_mean <- mean(x_num, na.rm = TRUE)
          if (is.na(x_mean)) {
            stop(paste0("base_covariate '", cov, "' cannot be centered (non-numeric / all-NA after coercion)."))
          }
          boot_data[[cov]] <- coerce_numeric(boot_data[[cov]]) - x_mean
        }
        
        # Handle K=1 (no cross-fitting)
        if (K == 1) {
          # No splitting - use full data for both training and validation
          folds <- list(1:nrow(boot_data))  # Single "fold" containing all rows
        } else {
          # Create cross-fitting folds
          folds <- createFolds(boot_data[[outcome]], K)
        }
        main_list <- vector(mode = "list", K)
        
        for (k in 1:K) {
          
          # Split data
          if (K == 1) {
            # K=1: use full data for both training and validation
            train_data <- boot_data
            train_r0 <- boot_data %>% filter(!!sym(group) == reference)
            train_r1 <- boot_data %>% filter(!!sym(group) == comparison)
          } else {
            # K>1: split into training and validation
            train_data <- boot_data[-folds[[k]], ]
            train_r0 <- train_data %>% filter(!!sym(group) == reference)
            train_r1 <- train_data %>% filter(!!sym(group) == comparison)
          }
          
          # Check if train_r0 has enough observations
          if (nrow(train_r0) == 0) {
            stop(paste("No observations in reference group (", reference, ") in training fold", k))
          }
          
          
          # Set up training data for Y
          X <- as_double_matrix(model.matrix(y_form, data = train_data)[, -1])
          X_train <- X  # Save for column alignment later
          Y <- as.numeric(train_data[[outcome]])
          # Train XGBoost model for outcome prediction
          hp_y <- get_hyperparams(hyperparams, "outcome_model")
          fit.y <- xgboost(x = X, y = Y,
                           max_depth = hp_y$max_depth, 
                           nrounds = hp_y$nrounds,
                           learning_rate = hp_y$eta,
                           reg_lambda = hp_y$lambda,
                           reg_alpha = hp_y$alpha,
                           objective = "reg:squarederror", 
                           nthreads = 1,
                           early_stopping_rounds = 10, 
                           verbosity = 0)
          
          
          # Compute muldm under fixed (A, M)
          dat_1 <- train_data
          dat_1[[mediator1]] <- factor(mediator1_fixed, levels = levels(train_data[[mediator1]]))
          dat_1[[mediator2]] <- factor(mediator2_fixed, levels = levels(train_data[[mediator2]]))
          
          X_new <- as_double_matrix(model.matrix(y_form, data = dat_1)[, -1])
          
          # align columns to X_train (add missing columns as 0, order the same)
          missing <- setdiff(colnames(X_train), colnames(X_new))
          if (length(missing) > 0) X_new <- cbind(X_new, matrix(0, nrow(X_new), length(missing), dimnames=list(NULL, missing)))
          X_new <- X_new[, colnames(X_train), drop = FALSE]
          
          train_data$muldm <- predict(fit.y, newdata = X_new)
          
          # muldm and mu on boot_data under fixed (A, M)
          dat_1d <- boot_data
          dat_1d[[mediator1]] <- factor(mediator1_fixed, levels = levels(boot_data[[mediator1]]))
          dat_1d[[mediator2]] <- factor(mediator2_fixed, levels = levels(boot_data[[mediator2]]))
          
          X_boot <- as_double_matrix(model.matrix(y_form, data = boot_data)[, -1])
          X_new_d <- as_double_matrix(model.matrix(y_form, data = dat_1d)[, -1])
          
            # align columns to X_boot
            missing <- setdiff(colnames(X_boot), colnames(X_new_d))
            if (length(missing) > 0) X_new_d <- cbind(X_new_d, matrix(0, nrow(X_new_d), length(missing), dimnames=list(NULL, missing)))
            X_new_d <- X_new_d[, colnames(X_boot), drop = FALSE]
          
          boot_data$muldm <- predict(fit.y, newdata = as_double_matrix(X_new_d))
          boot_data$mu    <- predict(fit.y, newdata = X_boot)
          
          
          # Fit model for nu 
          X_final <- as_double_matrix(model.matrix(y_form2, data = train_r1)[, -1])
          Y_final <- train_data %>% filter(!!sym(group) == comparison) %>% pull(muldm)
          hp_final <- get_hyperparams(hyperparams, "final_outcome_model")
          fit_final <- xgboost(x = X_final, y = Y_final,
                               max_depth = hp_final$max_depth, 
                               nrounds = hp_final$nrounds,
                               learning_rate = hp_final$eta,
                               reg_lambda = hp_final$lambda,
                               reg_alpha = hp_final$alpha,
                               objective = "reg:squarederror", 
                               nthreads = 1,
                               early_stopping_rounds = 10, 
                               verbosity = 0)
          
          X_X1C0 <- as_double_matrix(model.matrix(y_form2, data = dat_1d)[, -1])
          colnames(X_X1C0)[colnames(X_X1C0) == mediator1] <- paste0(mediator1, "1")
          boot_data$nu <- predict(fit_final, newdata = X_X1C0)
          
          # Fit models for M and A to compute Weights
          M_med_covariates <- as_double_matrix(model.matrix(m_form, data = train_r1)[, -1])
          M_target <- as.numeric(as.character(train_r1[[mediator2]]))
          pos_weight1 <- sum(train_r1[[mediator2]] == 0) / sum(train_r1[[mediator2]] == 1)
          hp_m <- get_hyperparams(hyperparams, "mediator_model")
          fit.m1 <- xgboost(x = M_med_covariates, y = factor(M_target),
                            max_depth = hp_m$max_depth, 
                            nrounds = hp_m$nrounds,
                            learning_rate = hp_m$eta,
                            reg_lambda = hp_m$lambda,
                            reg_alpha = hp_m$alpha,
                            objective = "binary:logistic", 
                            nthreads = 1,
                            early_stopping_rounds = 10, 
                            verbosity = 0,
                            scale_pos_weight = pos_weight1)
          
          A_med_covariates <- as_double_matrix(model.matrix(a_form, data = train_r1)[, -1])
          A_target <- as.numeric(as.character(train_r1[[mediator1]]))
          pos_weight <- sum(train_r1[[mediator1]] == 0) / sum(train_r1[[mediator1]] == 1)
          hp_a <- get_hyperparams(hyperparams, "treatment_model")
          fit.a1 <- xgboost(x = A_med_covariates, y = factor(A_target),
                            max_depth = hp_a$max_depth, 
                            nrounds = hp_a$nrounds,
                            learning_rate = hp_a$eta,
                            reg_lambda = hp_a$lambda,
                            reg_alpha = hp_a$alpha,
                            objective = "binary:logistic", 
                            nthreads = 1,
                            early_stopping_rounds = 10, 
                            verbosity = 0,
                            scale_pos_weight = pos_weight)

          # Predict M and A for the full dataset (comparison-arm mediator models)
          pm1 <- predict(fit.m1, newdata = as_double_matrix(model.matrix(m_form, data = boot_data)[, -1]))
          pa1 <- predict(fit.a1, newdata = as_double_matrix(model.matrix(a_form, data = boot_data)[, -1]))

          # Fit mediator models in the reference arm (needed for comparable anchoring)
          train_r0 <- train_data %>% dplyr::filter(!!sym(group) == reference)
          M_med_covariates0 <- as_double_matrix(model.matrix(m_form, data = train_r0)[, -1])
          M_target0 <- as.numeric(as.character(train_r0[[mediator2]]))
          pos_weight1_ref <- sum(train_r0[[mediator2]] == 0) / max(1, sum(train_r0[[mediator2]] == 1))
          hp_m <- get_hyperparams(hyperparams, "mediator_model")
          fit.m0 <- xgboost(x = M_med_covariates0, y = factor(M_target0),
                             max_depth = hp_m$max_depth, 
                             nrounds = hp_m$nrounds,
                             learning_rate = hp_m$eta,
                             reg_lambda = hp_m$lambda,
                             reg_alpha = hp_m$alpha,
                             objective = "binary:logistic", 
                             nthreads = 1,
                             early_stopping_rounds = 10, 
                             verbosity = 0,
                             scale_pos_weight = pos_weight1_ref)

          A_med_covariates0 <- as_double_matrix(model.matrix(a_form, data = train_r0)[, -1])
          A_target0 <- as.numeric(as.character(train_r0[[mediator1]]))
          pos_weight_ref <- sum(train_r0[[mediator1]] == 0) / max(1, sum(train_r0[[mediator1]] == 1))
          hp_a <- get_hyperparams(hyperparams, "treatment_model")
          fit.a0 <- xgboost(x = A_med_covariates0, y = factor(A_target0),
                             max_depth = hp_a$max_depth, 
                             nrounds = hp_a$nrounds,
                             learning_rate = hp_a$eta,
                             reg_lambda = hp_a$lambda,
                             reg_alpha = hp_a$alpha,
                             objective = "binary:logistic", 
                              nthreads = 1,
                             early_stopping_rounds = 10, 
                             verbosity = 0,
                             scale_pos_weight = pos_weight_ref)

          pm0 <- predict(fit.m0, newdata = model.matrix(m_form, data = boot_data)[,-1])
          pa0 <- predict(fit.a0, newdata = model.matrix(a_form, data = boot_data)[,-1])
          
          A_obs <- as.numeric(as.character(boot_data[[mediator1]]))
          M_obs <- as.numeric(as.character(boot_data[[mediator2]]))
          
          pA_fixed <- if (mediator1_fixed == 1) pa1 else (1 - pa1)
          pM_fixed <- if (mediator2_fixed == 1) pm1 else (1 - pm1)
          pA_fixed_ref <- if (mediator1_fixed == 1) pa0 else (1 - pa0)
          pM_fixed_ref <- if (mediator2_fixed == 1) pm0 else (1 - pm0)
          
          WAM <- ifelse(
            boot_data[[group]] == comparison & A_obs == mediator1_fixed & M_obs == mediator2_fixed,
            1 / (pA_fixed * pM_fixed),
            0
          )

          WAM_ref <- ifelse(
            boot_data[[group]] == reference & A_obs == mediator1_fixed & M_obs == mediator2_fixed,
            1 / (pA_fixed_ref * pM_fixed_ref),
            0
          )
          
          # Trim WAM once (recommended)
          wpos <- WAM[WAM > 0]
          if (length(wpos) > 0) {
            lower <- quantile(wpos, 0.01, na.rm = TRUE)
            upper <- quantile(wpos, 0.99, na.rm = TRUE)
            WAM[WAM > upper] <- upper
            WAM[WAM < lower & WAM > 0] <- lower
          }

          wpos_ref <- WAM_ref[WAM_ref > 0]
          if (length(wpos_ref) > 0) {
            lower_ref <- quantile(wpos_ref, 0.01, na.rm = TRUE)
            upper_ref <- quantile(wpos_ref, 0.99, na.rm = TRUE)
            WAM_ref[WAM_ref > upper_ref] <- upper_ref
            WAM_ref[WAM_ref < lower_ref & WAM_ref > 0] <- lower_ref
          }
          
          boot_data$WAM <- WAM
          boot_data$WAM_ref <- WAM_ref
        
          
          main_list[[k]] <- boot_data[folds[[k]],]
        }
        
        main <- reduce(main_list, bind_rows) 
        
        # Disparity estimates consistent with cda_glm_fxfx (uses term_comp - term_ref)
        main_r1 <- main %>% dplyr::filter(!!sym(group) == comparison)
        main_r0 <- main %>% dplyr::filter(!!sym(group) == reference)
        w_comp <- main_r1$WAM
        w_ref  <- main_r0$WAM_ref
        
        weighted_intercept <- function(y, data_sub, w_sub = NULL) {
          form <- as.formula(paste0(y, " ~ ", paste(base_covariates, collapse = " + ")))
          if (!is.null(w_sub) && sum(w_sub > 0, na.rm = TRUE) > 0) {
            fit <- lm(form, data = data_sub, weights = w_sub)
          } else {
            fit <- lm(form, data = data_sub)
          }
          coef(fit)[1]
        }
        
        tau_data <- main %>% dplyr::filter(!!sym(group) %in% c(comparison, reference))
        tau_data$R_ind_tau <- ifelse(tau_data[[group]] == comparison, 1, 0)
        tau_fit <- lm(
          as.formula(paste0(outcome, " ~ R_ind_tau + ", paste(base_covariates, collapse = " + "))),
          data = tau_data
        )
        tau_glm <- coef(tau_fit)[["R_ind_tau"]]
        
        b_comp <- lm(as.formula(paste0("nu", " ~ ", paste(base_covariates, collapse = " + "))), data = main_r1)
        term_comp <-
          b_comp$coef[1] +
          (weighted_intercept(outcome, main_r1, w_comp) - weighted_intercept("nu", main_r1, w_comp)) +
          (weighted_intercept("muldm", main_r1, w_comp) - weighted_intercept("mu", main_r1, w_comp))
        
        b_ref <- lm(as.formula(paste0("nu", " ~ ", paste(base_covariates, collapse = " + "))), data = main_r0)
        term_ref <-
          b_ref$coef[1] +
          (weighted_intercept(outcome, main_r0, w_ref) - weighted_intercept("nu", main_r0, w_ref)) +
          (weighted_intercept("muldm", main_r0, w_ref) - weighted_intercept("mu", main_r0, w_ref))
        
        zeta_tr <- term_comp - term_ref
        delta_tr <- tau_glm - zeta_tr
        
        return(c(tau_glm, delta_tr, zeta_tr))
        
      } 
      # Formulas for the models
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
      
      # Y ~ (R) + X + A + C
      y_rhs2 <- c(base_covariates, confounders1, mediator1) %>%
        map(~ sym(.x)) %>%
        reduce(~ expr(!!.x + !!.y))
      y_form2 <- as.formula(expr(!!sym(outcome) ~ !!y_rhs2))
      
      
      # Bootstrap with parallel processing (clustered if cluster_id set, else row resampling)
      if (is.null(n_cores)) {
        n_cores <- detectCores()
      }
      cat(sprintf("Using %d cores for parallel bootstrap...\n", n_cores))
      
      clusters_vec <- if (!is.null(cluster_id)) unique(data[[cluster_id]]) else NULL
      
      # Create bootstrap function for parallel processing
      bootstrap_iteration <- function(i) {
        set.seed(seed + i)  # Ensure reproducibility with different seed per iteration
        if (is.null(cluster_id)) {
          idx <- sample.int(nrow(data), nrow(data), replace = TRUE)
          boot_data1 <- data[idx, , drop = FALSE]
        } else {
          sampled_clusters <- sample(clusters_vec, length(clusters_vec), replace = TRUE)
          boot_data1 <- data %>% filter(!!sym(cluster_id) %in% sampled_clusters)
        }
        return(disparity_calculation_dml(boot_data1, K = K))
      }
      
      # Run parallel bootstrap
      dml_results <- mclapply(1:n_bootstrap, bootstrap_iteration, mc.cores = n_cores)
      dml_results <- do.call(cbind, dml_results)  # Convert list to matrix
      
      
      # Calculate means of all tau, delta, and zeta estimates
      tau_dml <- mean(dml_results[1, ])
      delta_dml <- mean(dml_results[2, ])
      zeta_dml <- mean(dml_results[3, ])
      
      # Calculate standard errors from the bootstrap results
      tau_dml_se <- sd(dml_results[1, ])
      delta_dml_se <- sd(dml_results[2, ])
      zeta_dml_se <- sd(dml_results[3, ])
      
      # Return the results with standard errors for tau, delta, and zeta
      return(list(
        tau_dml = tau_dml, delta_dml = delta_dml, zeta_dml = zeta_dml,
        tau_dml_se = tau_dml_se, delta_dml_se = delta_dml_se, zeta_dml_se = zeta_dml_se
      ))
    }
    
    cda_dml_fxeq <- function(med_covariates = NULL, base_covariates, group, confounders1, confounders2, 
                                           mediator1, mediator2, outcome, data, comparison, reference, mediator1_fixed,
                                           cluster_id = NULL, n_bootstrap = 1000, K = 5, seed = 123, hyperparams = NULL, n_cores = NULL) {
      set.seed(seed)
      disparity_calculation_dml <- function(boot_data, K = 5) {
        as_double_matrix <- function(m) {
          m <- as.matrix(m)
          storage.mode(m) <- "double"
          m
        }
        # Center base covariates over (comparison, reference) for marginal effects
        center_rows <- boot_data %>% dplyr::filter(!!sym(group) %in% c(comparison, reference))
        coerce_numeric <- function(v) {
          if (is.factor(v)) v <- as.character(v)
          if (is.character(v)) v <- suppressWarnings(as.numeric(v))
          if (is.logical(v)) v <- as.numeric(v)
          v
        }
        for (cov in base_covariates) {
          center_v <- coerce_numeric(center_rows[[cov]])
          x_mean <- mean(center_v, na.rm = TRUE)
          if (is.nan(x_mean) || is.na(x_mean)) {
            stop(paste0("base_covariate '", cov, "' cannot be centered (non-numeric / all-NA after coercion)."))
          }
          boot_data[[cov]] <- coerce_numeric(boot_data[[cov]]) - x_mean
        }

        # Subset data for the reference and comparison groups
        data_r0 <- boot_data %>% filter(!!sym(group) == reference)
        data_r1 <- boot_data %>% filter(!!sym(group) == comparison)
        
        # Handle empty med_covariates
        med_covariates_str <- if (is.null(med_covariates) || length(med_covariates) == 0) {
          "1"
        } else {
          paste(med_covariates, collapse = " + ")
        }
        
        # Handle K=1 (no cross-fitting)
        if (K == 1) {
          # No splitting - use full data for both training and validation
          folds <- list(1:nrow(boot_data))  # Single "fold" containing all rows
        } else {
          # Create cross-fitting folds
          folds <- createFolds(boot_data[[outcome]], K)
        }
        main_list <- vector(mode = "list", K)
        
        for (k in 1:K) {
          
          # Split data
          if (K == 1) {
            # K=1: use full data for both training and validation
            train_data <- boot_data
            train_r0 <- boot_data %>% filter(!!sym(group) == reference)
            train_r1 <- boot_data %>% filter(!!sym(group) == comparison)
          } else {
            # K>1: split into training and validation
            train_data <- boot_data[-folds[[k]], ]
            train_r0 <- train_data %>% filter(!!sym(group) == reference)
            train_r1 <- train_data %>% filter(!!sym(group) == comparison)
          }
          
          # Check if train_r0 has enough observations
          if (nrow(train_r0) == 0) {
            stop(paste("No observations in reference group (", reference, ") in training fold", k))
          }
          
          # Fit model for mediator2 in reference group (for equalization)
          fit.m0 <- glm(
            as.formula(paste0(mediator2, " ~ ", med_covariates_str)),
            data = train_r0, family = binomial(link = "logit")
          )
          pm0 <- predict(fit.m0, train_data, type = "response")
          
          # Set up training data for Y
          X <- model.matrix(y_form, data = train_data)[,-1] 
          X_train <- X  # Save for column alignment later
          Y <- train_data[[outcome]]
          # Train XGBoost model for outcome prediction
          hp_y <- get_hyperparams(hyperparams, "outcome_model")
          fit.y <- xgboost(
            x = as_double_matrix(X),
            y = as.numeric(Y),
            max_depth = hp_y$max_depth,
            nrounds = hp_y$nrounds,
            learning_rate = hp_y$eta,
            reg_lambda = hp_y$lambda,
            reg_alpha = hp_y$alpha,
            objective = "reg:squarederror",
            early_stopping_rounds = 10,
            nthreads = 1,
            verbosity = 0
          )
          
          # Compute muldm under fixed A and equalized M
          dat_1 <- train_data
          dat_1[[mediator1]] <- factor(mediator1_fixed, levels = levels(train_data[[mediator1]]))
          dat_1[[mediator2]] <- as.factor(rbinom(length(pm0), size = 1, prob = pm0))
          
          X_new <- model.matrix(y_form, data = dat_1)[,-1]
          
          # align columns to X_train (add missing columns as 0, order the same)
          missing <- setdiff(colnames(X_train), colnames(X_new))
          if (length(missing) > 0) X_new <- cbind(X_new, matrix(0, nrow(X_new), length(missing), dimnames=list(NULL, missing)))
          X_new <- X_new[, colnames(X_train), drop = FALSE]
          
          train_data$muldm <- predict(fit.y, newdata = as_double_matrix(X_new))
          
          # Fit separate models on full data for imputation-then-weighting estimator
          data_r0_full <- boot_data %>% filter(!!sym(group) == reference)
          fit.m0_d <- glm(
            as.formula(paste0(mediator2, " ~ ", med_covariates_str)),
            data = data_r0_full, family = binomial(link = "logit")
          )
          pm0_d <- predict(fit.m0_d, boot_data, type = "response")
          
          # muldm and mu on boot_data under fixed A and equalized M
          dat_1d <- boot_data
          dat_1d[[mediator1]] <- factor(mediator1_fixed, levels = levels(boot_data[[mediator1]]))
          dat_1d[[mediator2]] <- as.factor(rbinom(length(pm0_d), size = 1, prob = pm0_d))
          
          X_boot <- as_double_matrix(model.matrix(y_form, data = boot_data)[, -1])
          X_new_d <- model.matrix(y_form, data = dat_1d)[,-1]
          
          # align columns to X_boot
          missing <- setdiff(colnames(X_boot), colnames(X_new_d))
          if (length(missing) > 0) X_new_d <- cbind(X_new_d, matrix(0, nrow(X_new_d), length(missing), dimnames=list(NULL, missing)))
          X_new_d <- X_new_d[, colnames(X_boot), drop = FALSE]
          
          boot_data$muldm <- predict(fit.y, newdata = X_new_d)
          boot_data$mu    <- predict(fit.y, newdata = X_boot)
          
          # Fit model for nu 
          X_final <- model.matrix(y_form2, data = train_r1)[,-1] 
          Y_final <- train_data %>% filter(!!sym(group) == comparison) %>% pull(muldm)
          hp_final <- get_hyperparams(hyperparams, "final_outcome_model")
          fit_final <- xgboost(
            x = as_double_matrix(X_final),
            y = as.numeric(Y_final),
            max_depth = hp_final$max_depth,
            nrounds = hp_final$nrounds,
            learning_rate = hp_final$eta,
            reg_lambda = hp_final$lambda,
            reg_alpha = hp_final$alpha,
            objective = "reg:squarederror",
            early_stopping_rounds = 10,
            nthreads = 1,
            verbosity = 0
          )
          
          X_X1C0 <- model.matrix(y_form2, data = dat_1d)[,-1] 
          colnames(X_X1C0)[colnames(X_X1C0) == mediator1] <- paste0(mediator1, "1")
          boot_data$nu <- predict(fit_final, newdata = X_X1C0)

          # nu_ref anchor: fit the same final model on the reference arm
          X_final_ref <- model.matrix(y_form2, data = train_r0)[,-1]
          Y_final_ref <- train_data %>% filter(!!sym(group) == reference) %>% pull(muldm)
          hp_final_ref <- get_hyperparams(hyperparams, "final_outcome_model")
          fit_final_ref <- xgboost(
            x = as_double_matrix(X_final_ref),
            y = as.numeric(Y_final_ref),
            max_depth = hp_final_ref$max_depth,
            nrounds = hp_final_ref$nrounds,
            learning_rate = hp_final_ref$eta,
            reg_lambda = hp_final_ref$lambda,
            reg_alpha = hp_final_ref$alpha,
            objective = "reg:squarederror",
            early_stopping_rounds = 10,
            nthreads = 1,
            verbosity = 0
          )
          boot_data$nu_ref <- predict(fit_final_ref, newdata = X_X1C0)
          
          # Fit models for M and A to compute Weights
          M_med_covariates <- model.matrix(m_form, data = train_r1)[,-1] 
          M_target <- as.numeric(as.character(train_r1[[mediator2]]))
          pos_weight1 <- sum(train_r1[[mediator2]] == 0) / sum(train_r1[[mediator2]] == 1)
          hp_m <- get_hyperparams(hyperparams, "mediator_model")
          fit.m1 <- xgboost(
            x = as_double_matrix(M_med_covariates),
            y = factor(M_target),
            max_depth = hp_m$max_depth,
            nrounds = hp_m$nrounds,
            learning_rate = hp_m$eta,
            reg_lambda = hp_m$lambda,
            reg_alpha = hp_m$alpha,
            objective = "binary:logistic",
            early_stopping_rounds = 10,
            nthreads = 1,
            verbosity = 0,
            scale_pos_weight = pos_weight1
          )
          
          A_med_covariates <- model.matrix(a_form, data = train_r1)[,-1]
          A_target <- as.numeric(as.character(train_r1[[mediator1]]))
          pos_weight <- sum(train_r1[[mediator1]] == 0) / sum(train_r1[[mediator1]] == 1)
          hp_a <- get_hyperparams(hyperparams, "treatment_model")
          fit.a1 <- xgboost(
            x = as_double_matrix(A_med_covariates),
            y = factor(A_target),
            max_depth = hp_a$max_depth,
            nrounds = hp_a$nrounds,
            learning_rate = hp_a$eta,
            reg_lambda = hp_a$lambda,
            reg_alpha = hp_a$alpha,
            objective = "binary:logistic",
            early_stopping_rounds = 10,
            nthreads = 1,
            verbosity = 0,
            scale_pos_weight = pos_weight
          )
          
          # Predict M and A for the full dataset
          pm1 <- predict(fit.m1, newdata = as_double_matrix(model.matrix(m_form, data = boot_data)[,-1]))
          pa1 <- predict(fit.a1, newdata = as_double_matrix(model.matrix(a_form, data = boot_data)[,-1]))
          
          A_obs <- as.numeric(as.character(boot_data[[mediator1]]))
          M_obs <- as.numeric(as.character(boot_data[[mediator2]]))
          
          # Calculate weights
          pA_fixed <- if (mediator1_fixed == 1) pa1 else (1 - pa1)
          
          WA <- ifelse(
            boot_data[[group]] == comparison & A_obs == mediator1_fixed,
            1 / pA_fixed,
            0
          )
          
          # Create pm0_full: use pm0 for training rows, pm0_d for validation rows
          train_indices <- if (K == 1) { 1:nrow(boot_data) } else { which(!(1:nrow(boot_data) %in% folds[[k]])) }
          pm0_full <- pm0_d  # Initialize with pm0_d (from full data model)
          pm0_full[train_indices] <- pm0  # Overwrite training rows with pm0 (from training data)
          
          WM <- rep(NA, nrow(boot_data))
          ind11 <- boot_data[[group]] == comparison & A_obs == mediator1_fixed & M_obs == 1
          ind10 <- boot_data[[group]] == comparison & A_obs == mediator1_fixed & M_obs == 0
          WM[ind11] <- pm0_full[ind11] / pm1[ind11]
          WM[ind10] <- (1 - pm0_full[ind10]) / (1 - pm1[ind10])
          WM[boot_data[[group]] != comparison] <- 0
          WM[is.na(WM)] <- 0
          
          WAM <- WA * WM
          
          # Trim weights
          lower <- quantile(WAM[WAM > 0], 0.01, na.rm = TRUE)
          upper <- quantile(WAM[WAM > 0], 0.99, na.rm = TRUE)
          WAM[WAM > upper] <- upper
          WAM[WAM < lower & WAM > 0] <- lower
          
          boot_data$WAM <- WAM
          
          main_list[[k]] <- boot_data[folds[[k]],]
        }
        
        main <- reduce(main_list, bind_rows) 
        
        # Triply robust contrast (consistent with cda_glm_fxeq)
        main_r1 <- main %>% filter(!!sym(group) == comparison)
        main_r0 <- main %>% filter(!!sym(group) == reference)

        b <- lm(as.formula(paste0("nu", " ~ ", paste(base_covariates, collapse = " + "))), data = main_r1)
        b_ref <- lm(as.formula(paste0("nu_ref", " ~ ", paste(base_covariates, collapse = " + "))), data = main_r0)

        w_comp <- main_r1$WAM
        wmu1xdm <- lm(as.formula(paste0(outcome, " ~ ", paste(base_covariates, collapse = " + "))), weights = w_comp, data = main_r1)
        wx_mu <- lm(as.formula(paste0("muldm", " ~ ", paste(base_covariates, collapse = " + "))), weights = w_comp, data = main_r1)
        wx_nu <- lm(as.formula(paste0("nu", " ~ ", paste(base_covariates, collapse = " + "))), weights = w_comp, data = main_r1)
        wxwm_mu <- lm(as.formula(paste0("mu", " ~ ", paste(base_covariates, collapse = " + "))), weights = w_comp, data = main_r1)

        fit.a0_ref <- glm(a_form, data = main_r0, family = binomial(link = "logit"))
        pa0_ref <- predict(fit.a0_ref, main, type = "response")
        fit.m0_ref <- glm(as.formula(paste0(mediator2, " ~ ", med_covariates_str)), data = main_r0, family = binomial(link = "logit"))
        pm0_ref <- predict(fit.m0_ref, main, type = "response")
        fit.m_ref <- glm(m_form, data = main_r0, family = binomial(link = "logit"))
        pm_ref <- predict(fit.m_ref, main, type = "response")

        A_obs_main <- as.numeric(as.character(main[[mediator1]]))
        M_obs_main <- as.numeric(as.character(main[[mediator2]]))
        pA_fixed_ref <- ifelse(mediator1_fixed == 1, pa0_ref, (1 - pa0_ref))
        WA_ref <- ifelse(main[[group]] == reference & A_obs_main == mediator1_fixed, 1 / pA_fixed_ref, 0)
        WM_ref <- ifelse(
          main[[group]] == reference & A_obs_main == mediator1_fixed & M_obs_main == 1,
          ifelse(pm_ref == 0 | pm_ref == 1, 1, pm0_ref / pm_ref),
          ifelse(
            main[[group]] == reference & A_obs_main == mediator1_fixed & M_obs_main == 0,
            ifelse(pm_ref == 0 | pm_ref == 1, 1, (1 - pm0_ref) / (1 - pm_ref)),
            0
          )
        )
        WAM_ref <- WA_ref * WM_ref
        wpos_ref <- WAM_ref[WAM_ref > 0]
        if (length(wpos_ref) > 0) {
          lower_ref <- quantile(wpos_ref, 0.01, na.rm = TRUE)
          upper_ref <- quantile(wpos_ref, 0.99, na.rm = TRUE)
          WAM_ref[WAM_ref > upper_ref] <- upper_ref
          WAM_ref[WAM_ref < lower_ref & WAM_ref > 0] <- lower_ref
        }

        w_ref <- WAM_ref[main[[group]] == reference]
        wmu1xdm_ref <- lm(as.formula(paste0(outcome, " ~ ", paste(base_covariates, collapse = " + "))), weights = w_ref, data = main_r0)
        wx_mu_ref <- lm(as.formula(paste0("muldm", " ~ ", paste(base_covariates, collapse = " + "))), weights = w_ref, data = main_r0)
        wx_nu_ref <- lm(as.formula(paste0("nu_ref", " ~ ", paste(base_covariates, collapse = " + "))), weights = w_ref, data = main_r0)
        wxwm_mu_ref <- lm(as.formula(paste0("mu", " ~ ", paste(base_covariates, collapse = " + "))), weights = w_ref, data = main_r0)

        term_comp <- b$coef[1] + (coef(wx_mu)[1] - coef(wx_nu)[1]) + (wmu1xdm$coef[1] - coef(wxwm_mu)[1])
        term_ref <- b_ref$coef[1] + (coef(wx_mu_ref)[1] - coef(wx_nu_ref)[1]) + (wmu1xdm_ref$coef[1] - coef(wxwm_mu_ref)[1])
        zeta_tr <- term_comp - term_ref

        tau_data <- main %>% filter(!!sym(group) %in% c(comparison, reference))
        tau_data$R_ind_tau <- ifelse(tau_data[[group]] == comparison, 1, 0)
        tau_fit <- lm(as.formula(paste0(outcome, " ~ R_ind_tau + ", paste(base_covariates, collapse = " + "))), data = tau_data)
        tau_glm <- coef(tau_fit)[["R_ind_tau"]]
        delta_tr <- tau_glm - zeta_tr

        return(c(tau_glm, delta_tr, zeta_tr))
        
      } 
      # Formulas for the models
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
      
      # Y ~ (R) + X + A + C
      y_rhs2 <- c(base_covariates, confounders1, mediator1) %>%
        map(~ sym(.x)) %>%
        reduce(~ expr(!!.x + !!.y))
      y_form2 <- as.formula(expr(!!sym(outcome) ~ !!y_rhs2))
      
      
      # Bootstrap with parallel processing (clustered if cluster_id set, else row resampling)
      if (is.null(n_cores)) {
        n_cores <- detectCores()
      }
      cat(sprintf("Using %d cores for parallel bootstrap...\n", n_cores))
      
      clusters_vec <- if (!is.null(cluster_id)) unique(data[[cluster_id]]) else NULL
      
      # Create bootstrap function for parallel processing
      bootstrap_iteration <- function(i) {
        set.seed(seed + i)  # Ensure reproducibility with different seed per iteration
        if (is.null(cluster_id)) {
          idx <- sample.int(nrow(data), nrow(data), replace = TRUE)
          boot_data1 <- data[idx, , drop = FALSE]
        } else {
          sampled_clusters <- sample(clusters_vec, length(clusters_vec), replace = TRUE)
          boot_data1 <- data %>% filter(!!sym(cluster_id) %in% sampled_clusters)
        }
        return(disparity_calculation_dml(boot_data1, K = K))
      }
      
      # Run parallel bootstrap
      dml_results <- mclapply(1:n_bootstrap, bootstrap_iteration, mc.cores = n_cores)
      dml_results <- do.call(cbind, dml_results)  # Convert list to matrix
      
      
      # Calculate means of all tau, delta, and zeta estimates
      tau_dml <- mean(dml_results[1, ])
      delta_dml <- mean(dml_results[2, ])
      zeta_dml <- mean(dml_results[3, ])
      
      # Calculate standard errors from the bootstrap results
      tau_dml_se <- sd(dml_results[1, ])
      delta_dml_se <- sd(dml_results[2, ])
      zeta_dml_se <- sd(dml_results[3, ])
      
      
      # Return the results with standard errors for tau/delta/zeta
      return(list(
        tau_dml = tau_dml,
        delta_dml = delta_dml, 
        zeta_dml = zeta_dml,
        tau_dml_se = tau_dml_se,
        delta_dml_se = delta_dml_se, 
        zeta_dml_se = zeta_dml_se
      ))
    }
    
    cda_dml_eqfx <- function(med_covariates = NULL, base_covariates, group, confounders1, confounders2, 
                                           mediator1, mediator2, outcome, data, comparison, reference, mediator2_fixed,
                                           cluster_id = NULL, n_bootstrap = 1000, K = 5, seed = 123, hyperparams = NULL, n_cores = NULL) {
      set.seed(seed)
      disparity_calculation_dml <- function(boot_data, K = 5) {
        as_double_matrix <- function(m) {
          m <- as.matrix(m)
          storage.mode(m) <- "double"
          m
        }
        # Center base covariates over (comparison, reference) for marginal effects
        center_rows <- boot_data %>% dplyr::filter(!!sym(group) %in% c(comparison, reference))
        coerce_numeric <- function(v) {
          if (is.factor(v)) v <- as.character(v)
          if (is.character(v)) v <- suppressWarnings(as.numeric(v))
          if (is.logical(v)) v <- as.numeric(v)
          v
        }
        for (cov in base_covariates) {
          center_v <- coerce_numeric(center_rows[[cov]])
          x_mean <- mean(center_v, na.rm = TRUE)
          if (is.nan(x_mean) || is.na(x_mean)) {
            stop(paste0("base_covariate '", cov, "' cannot be centered (non-numeric / all-NA after coercion)."))
          }
          boot_data[[cov]] <- coerce_numeric(boot_data[[cov]]) - x_mean
        }

        # Subset data for the reference and comparison groups
        data_r0 <- boot_data %>% filter(!!sym(group) == reference)
        data_r1 <- boot_data %>% filter(!!sym(group) == comparison)
        
        # Handle empty med_covariates
        med_covariates_str <- if (is.null(med_covariates) || length(med_covariates) == 0) {
          "1"
        } else {
          paste(med_covariates, collapse = " + ")
        }
        
        # Handle K=1 (no cross-fitting)
        if (K == 1) {
          # No splitting - use full data for both training and validation
          folds <- list(1:nrow(boot_data))  # Single "fold" containing all rows
        } else {
          # Create cross-fitting folds
          folds <- createFolds(boot_data[[outcome]], K)
        }
        main_list <- vector(mode = "list", K)
        
        for (k in 1:K) {
          
          # Split data
          if (K == 1) {
            # K=1: use full data for both training and validation
            train_data <- boot_data
            train_r0 <- boot_data %>% filter(!!sym(group) == reference)
            train_r1 <- boot_data %>% filter(!!sym(group) == comparison)
          } else {
            # K>1: split into training and validation
            train_data <- boot_data[-folds[[k]], ]
            train_r0 <- train_data %>% filter(!!sym(group) == reference)
            train_r1 <- train_data %>% filter(!!sym(group) == comparison)
          }
          
          # Check if train_r0 has enough observations
          if (nrow(train_r0) == 0) {
            stop(paste("No observations in reference group (", reference, ") in training fold", k))
          }
          
          # Fit model for mediator1 in reference group (for equalization)
          fit.a0 <- glm(
            as.formula(paste0(mediator1, " ~ ", med_covariates_str)),
            data = train_r0, family = binomial(link = "logit")
          )
          pa0 <- predict(fit.a0, train_data, type = "response")
          
          # Set up training data for Y
          X <- model.matrix(y_form, data = train_data)[,-1] 
          X_train <- X  # Save for column alignment later
          Y <- train_data[[outcome]]
          # Train XGBoost model for outcome prediction
          hp_y <- get_hyperparams(hyperparams, "outcome_model")
          fit.y <- xgboost(
            x = as_double_matrix(X),
            y = as.numeric(Y),
            max_depth = hp_y$max_depth,
            nrounds = hp_y$nrounds,
            learning_rate = hp_y$eta,
            reg_lambda = hp_y$lambda,
            reg_alpha = hp_y$alpha,
            objective = "reg:squarederror",
            early_stopping_rounds = 10,
            nthreads = 1,
            verbosity = 0
          )
          
          # Compute muldm under equalized A and fixed M
          dat_1 <- train_data
          dat_1[[mediator1]] <- as.factor(rbinom(length(pa0), size = 1, prob = pa0))
          dat_1[[mediator2]] <- factor(mediator2_fixed, levels = levels(train_data[[mediator2]]))
          
          X_new <- model.matrix(y_form, data = dat_1)[,-1]
          
          # align columns to X_train (add missing columns as 0, order the same)
          missing <- setdiff(colnames(X_train), colnames(X_new))
          if (length(missing) > 0) X_new <- cbind(X_new, matrix(0, nrow(X_new), length(missing), dimnames=list(NULL, missing)))
          X_new <- X_new[, colnames(X_train), drop = FALSE]
          
          train_data$muldm <- predict(fit.y, newdata = as_double_matrix(X_new))
          
          # Fit separate models on full data for imputation-then-weighting estimator
          data_r0_full <- boot_data %>% filter(!!sym(group) == reference)
          fit.a0_d <- glm(
            as.formula(paste0(mediator1, " ~ ", med_covariates_str)),
            data = data_r0_full, family = binomial(link = "logit")
          )
          pa0_d <- predict(fit.a0_d, boot_data, type = "response")
          
          # muldm and mu on boot_data under equalized A and fixed M
          dat_1d <- boot_data
          dat_1d[[mediator1]] <- as.factor(rbinom(length(pa0_d), size = 1, prob = pa0_d))
          dat_1d[[mediator2]] <- factor(mediator2_fixed, levels = levels(boot_data[[mediator2]]))
          
          X_boot <- model.matrix(y_form, data = boot_data)[,-1]
          X_new_d <- model.matrix(y_form, data = dat_1d)[,-1]
          
          # align columns to X_boot
          missing <- setdiff(colnames(X_boot), colnames(X_new_d))
          if (length(missing) > 0) X_new_d <- cbind(X_new_d, matrix(0, nrow(X_new_d), length(missing), dimnames=list(NULL, missing)))
          X_new_d <- X_new_d[, colnames(X_boot), drop = FALSE]
          
          boot_data$muldm <- predict(fit.y, newdata = X_new_d)
          boot_data$mu    <- predict(fit.y, newdata = X_boot)
          
          # Fit model for nu 
          X_final <- model.matrix(y_form2, data = train_r1)[,-1] 
          Y_final <- train_data %>% filter(!!sym(group) == comparison) %>% pull(muldm)
          hp_final <- get_hyperparams(hyperparams, "final_outcome_model")
          fit_final <- xgboost(
            x = as_double_matrix(X_final),
            y = as.numeric(Y_final),
            max_depth = hp_final$max_depth,
            nrounds = hp_final$nrounds,
            learning_rate = hp_final$eta,
            reg_lambda = hp_final$lambda,
            reg_alpha = hp_final$alpha,
            objective = "reg:squarederror",
            early_stopping_rounds = 10,
            nthreads = 1,
            verbosity = 0
          )
          
          X_X1C0 <- model.matrix(y_form2, data = dat_1d)[,-1] 
          colnames(X_X1C0)[colnames(X_X1C0) == mediator1] <- paste0(mediator1, "1")
          boot_data$nu <- predict(fit_final, newdata = as_double_matrix(X_X1C0))

          # nu_ref anchor: fit the same final model on the reference arm
          X_final_ref <- model.matrix(y_form2, data = train_r0)[,-1]
          Y_final_ref <- train_data %>% filter(!!sym(group) == reference) %>% pull(muldm)
          fit_final_ref <- xgboost(
            x = as_double_matrix(X_final_ref),
            y = as.numeric(Y_final_ref),
            max_depth = hp_final$max_depth,
            nrounds = hp_final$nrounds,
            learning_rate = hp_final$eta,
            reg_lambda = hp_final$lambda,
            reg_alpha = hp_final$alpha,
            objective = "reg:squarederror",
            early_stopping_rounds = 10,
            nthreads = 1,
            verbosity = 0
          )
          boot_data$nu_ref <- predict(fit_final_ref, newdata = as_double_matrix(X_X1C0))
          
          # Fit models for M and A to compute Weights
          M_med_covariates <- model.matrix(m_form, data = train_r1)[,-1] 
          M_target <- as.numeric(as.character(train_r1[[mediator2]]))
          pos_weight1 <- sum(train_r1[[mediator2]] == 0) / sum(train_r1[[mediator2]] == 1)
          hp_m <- get_hyperparams(hyperparams, "mediator_model")
          fit.m1 <- xgboost(
            x = as_double_matrix(M_med_covariates),
            y = factor(M_target),
            max_depth = hp_m$max_depth,
            nrounds = hp_m$nrounds,
            learning_rate = hp_m$eta,
            reg_lambda = hp_m$lambda,
            reg_alpha = hp_m$alpha,
            objective = "binary:logistic",
            early_stopping_rounds = 10,
            nthreads = 1,
            verbosity = 0,
            scale_pos_weight = pos_weight1
          )
          
          A_med_covariates <- model.matrix(a_form, data = train_r1)[,-1]
          A_target <- as.numeric(as.character(train_r1[[mediator1]]))
          pos_weight <- sum(train_r1[[mediator1]] == 0) / sum(train_r1[[mediator1]] == 1)
          hp_a <- get_hyperparams(hyperparams, "treatment_model")
          fit.a1 <- xgboost(
            x = as_double_matrix(A_med_covariates),
            y = factor(A_target),
            max_depth = hp_a$max_depth,
            nrounds = hp_a$nrounds,
            learning_rate = hp_a$eta,
            reg_lambda = hp_a$lambda,
            reg_alpha = hp_a$alpha,
            objective = "binary:logistic",
            early_stopping_rounds = 10,
            nthreads = 1,
            verbosity = 0,
            scale_pos_weight = pos_weight
          )
          
          # Predict M and A for the full dataset
          pm1 <- predict(fit.m1, newdata = as_double_matrix(model.matrix(m_form, data = boot_data)[,-1]))
          pa1 <- predict(fit.a1, newdata = as_double_matrix(model.matrix(a_form, data = boot_data)[,-1]))
          
          A_obs <- as.numeric(as.character(boot_data[[mediator1]]))
          M_obs <- as.numeric(as.character(boot_data[[mediator2]]))
          
          # Calculate weights
          # Create pa0_full: use pa0 for training rows, pa0_d for validation rows
          train_indices <- if (K == 1) { 1:nrow(boot_data) } else { which(!(1:nrow(boot_data) %in% folds[[k]])) }
          pa0_full <- pa0_d  # Initialize with pa0_d (from full data model)
          pa0_full[train_indices] <- pa0  # Overwrite training rows with pa0 (from training data)
          
          WA <- rep(NA, nrow(boot_data))
          ind11a <- boot_data[[group]] == comparison & boot_data[[mediator1]] == 1
          ind10a <- boot_data[[group]] == comparison & boot_data[[mediator1]] == 0
          WA[ind11a] <- pa0_full[ind11a] / pa1[ind11a]
          WA[ind10a] <- (1 - pa0_full[ind10a]) / (1 - pa1[ind10a])
          WA[boot_data[[group]] != comparison] <- 0
          WA[is.na(WA)] <- 0
          
          pM_fixed <- if (mediator2_fixed == 1) pm1 else (1 - pm1)
          
          WM <- ifelse(
            boot_data[[group]] == comparison & M_obs == mediator2_fixed,
            1 / pM_fixed,
            0
          )
          
          WAM <- WA * WM
          
          # Trim weights
          lower <- quantile(WAM[WAM > 0], 0.01, na.rm = TRUE)
          upper <- quantile(WAM[WAM > 0], 0.99, na.rm = TRUE)
          WAM[WAM > upper] <- upper
          WAM[WAM < lower & WAM > 0] <- lower
          
          boot_data$WAM <- WAM
          
          main_list[[k]] <- boot_data[folds[[k]],]
        }
        
        main <- reduce(main_list, bind_rows) 
        
        # Triply robust contrast (consistent with cda_glm_eqfx)
        main_r1 <- main %>% filter(!!sym(group) == comparison)
        main_r0 <- main %>% filter(!!sym(group) == reference)

        b <- lm(as.formula(paste0("nu", " ~ ", paste(base_covariates, collapse = " + "))), data = main_r1)
        b_ref <- lm(as.formula(paste0("nu_ref", " ~ ", paste(base_covariates, collapse = " + "))), data = main_r0)

        w_comp <- main_r1$WAM
        wmu1xdm <- lm(as.formula(paste0(outcome, " ~ ", paste(base_covariates, collapse = " + "))), weights = w_comp, data = main_r1)
        wx_mu <- lm(as.formula(paste0("muldm", " ~ ", paste(base_covariates, collapse = " + "))), weights = w_comp, data = main_r1)
        wx_nu <- lm(as.formula(paste0("nu", " ~ ", paste(base_covariates, collapse = " + "))), weights = w_comp, data = main_r1)
        wxwm_mu <- lm(as.formula(paste0("mu", " ~ ", paste(base_covariates, collapse = " + "))), weights = w_comp, data = main_r1)

        fit.m_ref <- glm(m_form, data = main_r0, family = binomial(link = "logit"))
        pm_ref <- predict(fit.m_ref, main, type = "response")
        fit.a_ref <- glm(a_form, data = main_r0, family = binomial(link = "logit"))
        pa_ref <- predict(fit.a_ref, main, type = "response")
        fit.a0_ref <- glm(as.formula(paste0(mediator1, " ~ ", med_covariates_str)), data = main_r0, family = binomial(link = "logit"))
        pa0_ref <- predict(fit.a0_ref, main, type = "response")

        pm0_ref <- if (mediator2_fixed == 1) pm_ref else (1 - pm_ref)
        A_obs_main <- as.numeric(as.character(main[[mediator1]]))
        M_obs_main <- as.numeric(as.character(main[[mediator2]]))
        WA_ref <- ifelse(
          main[[group]] == reference & A_obs_main == 1,
          ifelse(pa_ref == 0 | pa_ref == 1, 1, pa0_ref / pa_ref),
          ifelse(
            main[[group]] == reference & A_obs_main == 0,
            ifelse(pa_ref == 0 | pa_ref == 1, 1, (1 - pa0_ref) / (1 - pa_ref)),
            0
          )
        )
        WM_ref <- ifelse(
          main[[group]] == reference & M_obs_main == mediator2_fixed,
          ifelse(pm0_ref == 0 | pm0_ref == 1, 1, 1 / pm0_ref),
          0
        )
        WAM_ref <- WA_ref * WM_ref
        wpos_ref <- WAM_ref[WAM_ref > 0]
        if (length(wpos_ref) > 0) {
          lower_ref <- quantile(wpos_ref, 0.01, na.rm = TRUE)
          upper_ref <- quantile(wpos_ref, 0.99, na.rm = TRUE)
          WAM_ref[WAM_ref > upper_ref] <- upper_ref
          WAM_ref[WAM_ref < lower_ref & WAM_ref > 0] <- lower_ref
        }

        w_ref <- WAM_ref[main[[group]] == reference]
        wmu1xdm_ref <- lm(as.formula(paste0(outcome, " ~ ", paste(base_covariates, collapse = " + "))), weights = w_ref, data = main_r0)
        wx_mu_ref <- lm(as.formula(paste0("muldm", " ~ ", paste(base_covariates, collapse = " + "))), weights = w_ref, data = main_r0)
        wx_nu_ref <- lm(as.formula(paste0("nu_ref", " ~ ", paste(base_covariates, collapse = " + "))), weights = w_ref, data = main_r0)
        wxwm_mu_ref <- lm(as.formula(paste0("mu", " ~ ", paste(base_covariates, collapse = " + "))), weights = w_ref, data = main_r0)

        term_comp <- b$coef[1] + (coef(wx_mu)[1] - coef(wx_nu)[1]) + (wmu1xdm$coef[1] - coef(wxwm_mu)[1])
        term_ref <- b_ref$coef[1] + (coef(wx_mu_ref)[1] - coef(wx_nu_ref)[1]) + (wmu1xdm_ref$coef[1] - coef(wxwm_mu_ref)[1])
        zeta_tr <- term_comp - term_ref

        tau_data <- main %>% filter(!!sym(group) %in% c(comparison, reference))
        tau_data$R_ind_tau <- ifelse(tau_data[[group]] == comparison, 1, 0)
        tau_fit <- lm(as.formula(paste0(outcome, " ~ R_ind_tau + ", paste(base_covariates, collapse = " + "))), data = tau_data)
        tau_glm <- coef(tau_fit)[["R_ind_tau"]]
        delta_tr <- tau_glm - zeta_tr

        return(c(tau_glm, delta_tr, zeta_tr))
        
      } 
      # Formulas for the models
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
      
      # Y ~ (R) + X + A + C
      y_rhs2 <- c(base_covariates, confounders1, mediator1) %>%
        map(~ sym(.x)) %>%
        reduce(~ expr(!!.x + !!.y))
      y_form2 <- as.formula(expr(!!sym(outcome) ~ !!y_rhs2))
      
      
      # Bootstrap with parallel processing (clustered if cluster_id set, else row resampling)
      if (is.null(n_cores)) {
        n_cores <- detectCores()
      }
      cat(sprintf("Using %d cores for parallel bootstrap...\n", n_cores))
      
      clusters_vec <- if (!is.null(cluster_id)) unique(data[[cluster_id]]) else NULL
      
      # Create bootstrap function for parallel processing
      bootstrap_iteration <- function(i) {
        set.seed(seed + i)  # Ensure reproducibility with different seed per iteration
        if (is.null(cluster_id)) {
          idx <- sample.int(nrow(data), nrow(data), replace = TRUE)
          boot_data1 <- data[idx, , drop = FALSE]
        } else {
          sampled_clusters <- sample(clusters_vec, length(clusters_vec), replace = TRUE)
          boot_data1 <- data %>% filter(!!sym(cluster_id) %in% sampled_clusters)
        }
        return(disparity_calculation_dml(boot_data1, K = K))
      }
      
      # Run parallel bootstrap
      dml_results <- mclapply(1:n_bootstrap, bootstrap_iteration, mc.cores = n_cores)
      dml_results <- do.call(cbind, dml_results)  # Convert list to matrix
      
      
      # Calculate means of all tau, delta, and zeta estimates
      tau_dml <- mean(dml_results[1, ])
      delta_dml <- mean(dml_results[2, ])
      zeta_dml <- mean(dml_results[3, ])
      
      # Calculate standard errors from the bootstrap results
      tau_dml_se <- sd(dml_results[1, ])
      delta_dml_se <- sd(dml_results[2, ])
      zeta_dml_se <- sd(dml_results[3, ])
      
      # Return the results with standard errors
      return(list(
        tau_dml = tau_dml,
        delta_dml = delta_dml,
        zeta_dml = zeta_dml,
        tau_dml_se = tau_dml_se,
        delta_dml_se = delta_dml_se,
        zeta_dml_se = zeta_dml_se
      ))
    }
    
   cda_dml_eqeq <- function(med_covariates = NULL, base_covariates, group, confounders1, confounders2, mediator1, mediator2, outcome, data, comparison, reference, cluster_id = NULL, n_bootstrap = 1000, K = 5, seed = 123, hyperparams = NULL, n_cores = NULL) {
      set.seed(seed)
      disparity_calculation_dml <- function(boot_data, K = 5) {
        
        # # Subset data for the reference and comparison groups
        data_r0 <- boot_data %>% filter(!!sym(group) == reference)
        data_r1 <- boot_data %>% filter(!!sym(group) == comparison)
        
        # Handle empty med_covariates
        med_covariates <- if (is.null(med_covariates) || length(med_covariates) == 0) "1" else paste(med_covariates, collapse = " + ")

        # Center base covariates over (reference, comparison) for marginal effects
        center_rows <- boot_data %>% dplyr::filter(!!sym(group) %in% c(reference, comparison))
        coerce_numeric <- function(v) {
          if (is.factor(v)) v <- as.character(v)
          if (is.character(v)) v <- suppressWarnings(as.numeric(v))
          if (is.logical(v)) v <- as.numeric(v)
          v
        }
        
        # Ensure xgboost input design matrices are numeric double
        as_double_matrix <- function(mat) {
          mat <- as.matrix(mat)
          storage.mode(mat) <- "double"
          mat
        }
        for (cov in base_covariates) {
          center_v <- coerce_numeric(center_rows[[cov]])
          x_mean <- mean(center_v, na.rm = TRUE)
          if (is.nan(x_mean) || is.na(x_mean)) {
            stop(paste0("base_covariate '", cov, "' cannot be centered (non-numeric / all-NA after coercion)."))
          }
          boot_data[[cov]] <- coerce_numeric(boot_data[[cov]]) - x_mean
        }

        # Recreate subsets so they share the centered numeric base_covariates
        data_r0 <- boot_data %>% filter(!!sym(group) == reference)
        data_r1 <- boot_data %>% filter(!!sym(group) == comparison)
        
        # Handle K=1 (no cross-fitting)
        if (K == 1) {
          # No splitting - use full data for both training and validation
          folds <- list(1:nrow(boot_data))  # Single "fold" containing all rows
        } else {
          # Create cross-fitting folds
          folds <- createFolds(boot_data[[outcome]], K)
        }
        main_list <- vector(mode = "list", K)
        
        for (k in 1:K) {
          
          # Split data
          if (K == 1) {
            # K=1: use full data for both training and validation
            train_data <- boot_data
            train_r0 <- boot_data %>% filter(!!sym(group) == reference)
            train_r1 <- boot_data %>% filter(!!sym(group) == comparison)
          } else {
            # K>1: split into training and validation
            train_data <- boot_data[-folds[[k]], ]
            train_r0 <- train_data %>% filter(!!sym(group) == reference)
            train_r1 <- train_data %>% filter(!!sym(group) == comparison)
          }
          
          # Check if train_r0 has enough observations
          if (nrow(train_r0) == 0) {
            stop(paste("No observations in reference group (", reference, ") in training fold", k))
          }
          
          # Fit models for M and A
          fit.m0 <- glm(as.formula(paste0(mediator2, " ~ ", paste(med_covariates, collapse = " + "))), data = train_r0, family = binomial(link = "logit"))
          fit.a0 <- glm(as.formula(paste0(mediator1, " ~ ", paste(med_covariates, collapse = " + "))), data = train_r0, family = binomial(link = "logit"))
          pm0 <- predict(fit.m0, train_data, type = "response")
          pa0 <- predict(fit.a0, train_data, type = "response")
          
          # Set up training data for Y
          X <- model.matrix(y_form, data = train_data)[,-1] 
          Y <- train_data[[outcome]]
          # Train XGBoost model for outcome prediction
          hp_y <- get_hyperparams(hyperparams, "outcome_model")
          fit.y <- xgboost(
            x = as_double_matrix(X),
            y = as.numeric(Y),
            max_depth = hp_y$max_depth,
            nrounds = hp_y$nrounds,
            learning_rate = hp_y$eta,
            reg_lambda = hp_y$lambda,
            reg_alpha = hp_y$alpha,
            objective = "reg:squarederror",
            early_stopping_rounds = 10,
            nthreads = 1,
            verbosity = 0
          )
          
          # Compute mu after incorporating predicted values of M & A using training data
          dat_1 <- train_data
          dat_1[[mediator2]] <- rbinom(length(pm0), size = 1, prob = pm0)
          dat_1[[mediator1]] <- rbinom(length(pa0), size = 1, prob = pa0)
          X_new <- model.matrix(y_form, data = dat_1)[,-1] 
          colnames(X_new)[colnames(X_new) == mediator2] <- paste0(mediator2, "1")  
          colnames(X_new)[colnames(X_new) == mediator1] <- paste0(mediator1, "1")  
          train_data$muldm <- predict(fit.y, newdata = as_double_matrix(X_new))
          
          # Fit separate models on full data for imputation-then-weighting estimator (like simulation code)
          data_r0_full <- boot_data %>% filter(!!sym(group) == reference)
          fit.m0_d <- glm(as.formula(paste0(mediator2, " ~ ", paste(med_covariates, collapse = " + "))), data = data_r0_full, family = binomial(link = "logit"))
          fit.a0_d <- glm(as.formula(paste0(mediator1, " ~ ", paste(med_covariates, collapse = " + "))), data = data_r0_full, family = binomial(link = "logit"))
          pm0_d <- predict(fit.m0_d, boot_data, type = "response")
          pa0_d <- predict(fit.a0_d, boot_data, type = "response")
          
          # Compute mu after incorporating predicted values of M & A using validation data
          dat_1d <- boot_data
          dat_1d[[mediator2]] <- rbinom(length(pm0_d), size = 1, prob = pm0_d)
          dat_1d[[mediator1]] <- rbinom(length(pa0_d), size = 1, prob = pa0_d)
          X_new_d <- model.matrix(y_form, data = dat_1d)[,-1] 
          colnames(X_new_d)[colnames(X_new_d) == mediator2] <- paste0(mediator2, "1")  
          colnames(X_new_d)[colnames(X_new_d) == mediator1] <- paste0(mediator1, "1")  
          boot_data$muldm <- predict(fit.y, newdata = X_new_d)
          boot_data$mu <- predict(fit.y, newdata = as_double_matrix(model.matrix(y_form, data = boot_data)[,-1]))
          
          # Fit model for nu 
          X_final <- model.matrix(y_form2, data = train_r1)[,-1] 
          Y_final <- train_data %>% filter(!!sym(group) == comparison) %>% pull(muldm)
          hp_final <- get_hyperparams(hyperparams, "final_outcome_model")
          fit_final <- xgboost(
            x = as_double_matrix(X_final),
            y = as.numeric(Y_final),
            max_depth = hp_final$max_depth,
            nrounds = hp_final$nrounds,
            learning_rate = hp_final$eta,
            reg_lambda = hp_final$lambda,
            reg_alpha = hp_final$alpha,
            objective = "reg:squarederror",
            early_stopping_rounds = 10,
            nthreads = 1,
            verbosity = 0
          )
          
          X_X1C0 <- model.matrix(y_form2, data = dat_1d)[,-1] 
          colnames(X_X1C0)[colnames(X_X1C0) == mediator1] <- paste0(mediator1, "1")
          boot_data$nu <- predict(fit_final, newdata = as_double_matrix(X_X1C0))
          
          # nu_ref anchor: fit the same final model on the reference arm
          X_final_ref <- model.matrix(y_form2, data = train_r0)[,-1]
          Y_final_ref <- train_data %>% filter(!!sym(group) == reference) %>% pull(muldm)
          fit_final_ref <- xgboost(
            x = as_double_matrix(X_final_ref),
            y = as.numeric(Y_final_ref),
            max_depth = hp_final$max_depth,
            nrounds = hp_final$nrounds,
            learning_rate = hp_final$eta,
            reg_lambda = hp_final$lambda,
            reg_alpha = hp_final$alpha,
            objective = "reg:squarederror",
            early_stopping_rounds = 10,
            nthreads = 1,
            verbosity = 0
          )
          boot_data$nu_ref <- predict(fit_final_ref, newdata = as_double_matrix(X_X1C0))
          
          # Fit models for M and A to compute Weights
          M_med_covariates <- model.matrix(m_form, data = train_r1)[,-1] 
          M_target <- as.numeric(as.character(train_r1[[mediator2]]))
          pos_weight1 <- sum(train_r1[[mediator2]] == 0) / sum(train_r1[[mediator2]] == 1)
          hp_m <- get_hyperparams(hyperparams, "mediator_model")
          fit.m1 <- xgboost(
            x = as_double_matrix(M_med_covariates),
            y = factor(M_target),
            max_depth = hp_m$max_depth,
            nrounds = hp_m$nrounds,
            learning_rate = hp_m$eta,
            reg_lambda = hp_m$lambda,
            reg_alpha = hp_m$alpha,
            objective = "binary:logistic",
            early_stopping_rounds = 10,
            nthreads = 1,
            verbosity = 0,
            scale_pos_weight = pos_weight1
          )
          
          A_med_covariates <- model.matrix(a_form, data = train_r1)[,-1]
          A_target <- as.numeric(as.character(train_r1[[mediator1]]))
          pos_weight <- sum(train_r1[[mediator1]] == 0) / sum(train_r1[[mediator1]] == 1)
          hp_a <- get_hyperparams(hyperparams, "treatment_model")
          fit.a1 <- xgboost(
            x = as_double_matrix(A_med_covariates),
            y = factor(A_target),
            max_depth = hp_a$max_depth,
            nrounds = hp_a$nrounds,
            learning_rate = hp_a$eta,
            reg_lambda = hp_a$lambda,
            reg_alpha = hp_a$alpha,
            objective = "binary:logistic",
            early_stopping_rounds = 10,
            nthreads = 1,
            verbosity = 0,
            scale_pos_weight = pos_weight
          )
          
          # Predict M and A for the full dataset
          pm1 <- predict(fit.m1, newdata = as_double_matrix(model.matrix(m_form, data = boot_data)[,-1]))
          pa1 <- predict(fit.a1, newdata = as_double_matrix(model.matrix(a_form, data = boot_data)[,-1]))
          
          # Calculate Weights (WM and WA)
          # Match simulation code: use pm0 for training rows, but need full-length vector
          # For validation fold, we don't have pm0, so use pm0_d (from full data model)
          train_indices <- if (K == 1) { 1:nrow(boot_data) } else { which(!(1:nrow(boot_data) %in% folds[[k]])) }
          valid_indices <- if (K == 1) { integer(0) } else { folds[[k]] }
          
          # Create pm0_full: use pm0 for training rows, pm0_d for validation rows
          pm0_full <- pm0_d  # Initialize with pm0_d (from full data model)
          pm0_full[train_indices] <- pm0  # Overwrite training rows with pm0 (from training data)
          
          WM <- rep(NA, nrow(boot_data))
          ind11 <- boot_data[[group]] == comparison & boot_data[[mediator2]] == 1
          ind10 <- boot_data[[group]] == comparison & boot_data[[mediator2]] == 0
          WM[ind11] <- pm0_full[ind11] / pm1[ind11]
          WM[ind10] <- (1 - pm0_full[ind10]) / (1 - pm1[ind10])
          WM[boot_data[[group]] != comparison] <- 0
          # Trim weights
          lower_bound <- quantile(WM[WM > 0], 0.01, na.rm = TRUE)
          upper_bound <- quantile(WM[WM > 0], 0.99, na.rm = TRUE)
          WM[WM > upper_bound] <- upper_bound
          WM[WM < lower_bound & WM > 0] <- lower_bound
          boot_data$WM <- WM
          
          # Create pa0_full: use pa0 for training rows, pa0_d for validation rows
          pa0_full <- pa0_d  # Initialize with pa0_d (from full data model)
          pa0_full[train_indices] <- pa0  # Overwrite training rows with pa0 (from training data)
          
          WA <- rep(NA, nrow(boot_data))
          ind11a <- boot_data[[group]] == comparison & boot_data[[mediator1]] == 1
          ind10a <- boot_data[[group]] == comparison & boot_data[[mediator1]] == 0
          WA[ind11a] <- pa0_full[ind11a] / pa1[ind11a]
          WA[ind10a] <- (1 - pa0_full[ind10a]) / (1 - pa1[ind10a])
          WA[boot_data[[group]] != comparison] <- 0
          # Trim weights
          lower_bounda <- quantile(WA[WA > 0], 0.01, na.rm = TRUE)
          upper_bounda <- quantile(WA[WA > 0], 0.99, na.rm = TRUE)
          WA[WA > upper_bounda] <- upper_bounda
          WA[WA < lower_bounda & WA > 0] <- lower_bounda
          boot_data$WA <- WA

          # Reference-consistent transport weights for the reference anchor (for term_ref)
          WA_ref_tr <- rep(0, nrow(boot_data))
          ind_ref11a <- boot_data[[group]] == reference & boot_data[[mediator1]] == 1
          ind_ref10a <- boot_data[[group]] == reference & boot_data[[mediator1]] != 1
          WA_ref_tr[ind_ref11a] <- pa1[ind_ref11a] / pa0_full[ind_ref11a]
          WA_ref_tr[ind_ref10a] <- (1 - pa1[ind_ref10a]) / (1 - pa0_full[ind_ref10a])
          
          wpos_ref_a <- WA_ref_tr[WA_ref_tr > 0]
          if (length(wpos_ref_a) > 0) {
            lower_bounda_ref <- quantile(wpos_ref_a, 0.01, na.rm = TRUE)
            upper_bounda_ref <- quantile(wpos_ref_a, 0.99, na.rm = TRUE)
            WA_ref_tr[WA_ref_tr > upper_bounda_ref] <- upper_bounda_ref
            WA_ref_tr[WA_ref_tr < lower_bounda_ref & WA_ref_tr > 0] <- lower_bounda_ref
          }
          
          WM_ref_tr <- rep(0, nrow(boot_data))
          ind_ref11 <- boot_data[[group]] == reference & boot_data[[mediator2]] == 1
          ind_ref10 <- boot_data[[group]] == reference & boot_data[[mediator2]] != 1
          WM_ref_tr[ind_ref11] <- pm1[ind_ref11] / pm0_full[ind_ref11]
          WM_ref_tr[ind_ref10] <- (1 - pm1[ind_ref10]) / (1 - pm0_full[ind_ref10])
          
          wpos_ref_m <- WM_ref_tr[WM_ref_tr > 0]
          if (length(wpos_ref_m) > 0) {
            lower_boundm_ref <- quantile(wpos_ref_m, 0.01, na.rm = TRUE)
            upper_boundm_ref <- quantile(wpos_ref_m, 0.99, na.rm = TRUE)
            WM_ref_tr[WM_ref_tr > upper_boundm_ref] <- upper_boundm_ref
            WM_ref_tr[WM_ref_tr < lower_boundm_ref & WM_ref_tr > 0] <- lower_boundm_ref
          }
          
          W_ref_tr <- WA_ref_tr * WM_ref_tr
          wpos_ref <- W_ref_tr[W_ref_tr > 0]
          if (length(wpos_ref) > 0) {
            lower_ref_tr <- quantile(wpos_ref, 0.01, na.rm = TRUE)
            upper_ref_tr <- quantile(wpos_ref, 0.99, na.rm = TRUE)
            W_ref_tr[W_ref_tr > upper_ref_tr] <- upper_ref_tr
            W_ref_tr[W_ref_tr < lower_ref_tr & W_ref_tr > 0] <- lower_ref_tr
          }
          
          boot_data$W_ref_tr <- W_ref_tr
          
          main_list[[k]] <- boot_data[folds[[k]],]
        }
        
        main <- reduce(main_list, bind_rows) 
        
        # Calculate disparity estimates 
        wy0_form <- as.formula(paste0(outcome, " ~ ", paste(base_covariates, collapse = " + ")))
        main_r0 <- main %>% filter(!!sym(group) == reference)
        main_r1 <- main %>% filter(!!sym(group) == comparison)
        wy0 <- lm(wy0_form, data = main_r0)
        wy1 <- lm(wy0_form, data = main_r1)
        
        #:::::::::: Imputation 
        b <- lm(as.formula(paste0("nu", " ~ ", paste(base_covariates, collapse = " + "))), main_r1)
        delta_imp <- wy1$coef[1] - b$coef[1]
        zeta_imp <- b$coef[1] - wy0$coef[1] 
        
        #:::::::::: Weighting 
        wmu1xdm <- lm(as.formula(paste0(outcome, " ~ ", paste(base_covariates, collapse = " + "))), weights = WA * WM, 
                      data = main%>% filter(!!sym(group) == comparison))
        delta_wgt <- wy1$coef[1] - wmu1xdm$coef[1]
        zeta_wgt <- wmu1xdm$coef[1] - wy0$coef[1]
        
        # Imputation and Weighting
        wx_mu <- lm(as.formula(paste0("muldm", " ~ ", paste(base_covariates, collapse = " + "))), weight = WA, 
                    data = main%>% filter(!!sym(group) == comparison))
        delta_iw <- wy1$coef[1] - coef(wx_mu)[1]
        zeta_iw <- coef(wx_mu)[1] - wy0$coef[1]
        
        # Triply Robust Estimation
        wx_nu <- lm(paste0("nu", " ~ ", paste(base_covariates, collapse = " + ")), weights = WA, data = main%>% filter(!!sym(group) == comparison))
        wxwm_mu <- lm(paste0("mu", " ~ ", paste(base_covariates, collapse = " + ")), weight = WA * WM, data = main%>% filter(!!sym(group) == comparison))
        
        # tau_glm + triply robust term_comp/term_ref (consistent with cda_glm_eqeq)
        tau_data <- main %>% filter(!!sym(group) %in% c(comparison, reference))
        tau_data$R_ind_tau <- ifelse(tau_data[[group]] == comparison, 1, 0)
        tau_fit <- lm(
          as.formula(paste0(outcome, " ~ R_ind_tau + ", paste(base_covariates, collapse = " + "))),
          data = tau_data
        )
        tau_glm <- coef(tau_fit)[["R_ind_tau"]]
        
        term_comp <- b$coef[1] +
          (coef(wx_mu)[1] - coef(wx_nu)[1]) +
          (wmu1xdm$coef[1] - coef(wxwm_mu)[1])
        
        b_ref <- lm(
          as.formula(paste0("nu_ref", " ~ ", paste(base_covariates, collapse = " + "))),
          data = main_r0
        )
        wx_mu_ref <- lm(
          as.formula(paste0("muldm", " ~ ", paste(base_covariates, collapse = " + "))),
          data = main_r0
        )
        wx_nu_ref <- lm(
          as.formula(paste0("nu_ref", " ~ ", paste(base_covariates, collapse = " + "))),
          data = main_r0
        )
        
        data_ref_tr <- main_r0
        W_ref_tr_sub <- data_ref_tr$W_ref_tr
        
        wmu1xdm_ref_tr <- lm(
          as.formula(paste0(outcome, " ~ ", paste(base_covariates, collapse = " + "))),
          weights = W_ref_tr_sub,
          data = data_ref_tr
        )
        wxwm_mu_ref_tr <- lm(
          as.formula(paste0("mu", " ~ ", paste(base_covariates, collapse = " + "))),
          weights = W_ref_tr_sub,
          data = data_ref_tr
        )
        
        term_ref <- b_ref$coef[1] +
          (coef(wx_mu_ref)[1] - coef(wx_nu_ref)[1]) +
          (coef(wmu1xdm_ref_tr)[1] - coef(wxwm_mu_ref_tr)[1])
        
        zeta_tr <- term_comp - term_ref
        delta_tr <- tau_glm - zeta_tr
        return(c(tau_glm, delta_tr, zeta_tr))
        
      } 
      # Formulas for the models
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
      
      # Y ~ (R) + X + A + C
      y_rhs2 <- c(base_covariates, confounders1, mediator1) %>%
        map(~ sym(.x)) %>%
        reduce(~ expr(!!.x + !!.y))
      y_form2 <- as.formula(expr(!!sym(outcome) ~ !!y_rhs2))
      
      
      # Bootstrap with parallel processing (clustered if cluster_id set, else row resampling)
      if (is.null(n_cores)) {
        n_cores <- detectCores()
      }
      cat(sprintf("Using %d cores for parallel bootstrap...\n", n_cores))
      
      clusters_vec <- if (!is.null(cluster_id)) unique(data[[cluster_id]]) else NULL
      
      # Create bootstrap function for parallel processing
      bootstrap_iteration <- function(i) {
        set.seed(seed + i)  # Ensure reproducibility with different seed per iteration
        if (is.null(cluster_id)) {
          idx <- sample.int(nrow(data), nrow(data), replace = TRUE)
          boot_data1 <- data[idx, , drop = FALSE]
        } else {
          sampled_clusters <- sample(clusters_vec, length(clusters_vec), replace = TRUE)
          boot_data1 <- data %>% filter(!!sym(cluster_id) %in% sampled_clusters)
        }
        return(disparity_calculation_dml(boot_data1, K = K))
      }
      
      # Run parallel bootstrap
      dml_results <- mclapply(1:n_bootstrap, bootstrap_iteration, mc.cores = n_cores)
      dml_results <- do.call(cbind, dml_results)  # Convert list to matrix
      
      
      # Calculate means of all tau, delta, and zeta estimates
      tau_dml <- mean(dml_results[1, ])
      delta_dml <- mean(dml_results[2, ])
      zeta_dml <- mean(dml_results[3, ])
      
      # Calculate standard errors from the bootstrap results
      tau_dml_se <- sd(dml_results[1, ])
      delta_dml_se <- sd(dml_results[2, ])
      zeta_dml_se <- sd(dml_results[3, ])
      
      # Return the results with standard errors
      return(list(
        tau_dml = tau_dml,
        delta_dml = delta_dml,
        zeta_dml = zeta_dml,
        tau_dml_se = tau_dml_se,
        delta_dml_se = delta_dml_se,
        zeta_dml_se = zeta_dml_se
      ))
    }