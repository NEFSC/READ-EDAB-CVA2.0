#' @title Build Component or Ensemble Species Distribution Models
#' @description Build one of the five component models or the final ensemble model
#'
#' @param se data frame containing species presence/absence data and desired environmental covariate data.
#' @param pa_col column name for presence/absence column
#' @param xy_col a vector with a length of 2 indicating the longitude and latitude column names
#' @param month_col,year_col column names for month and year columns respectively. Defaults to 'month' and 'year' respectively.
#' @param var_names a vector of covariate names to use in the desired model. Should match some or all of the column names in \code{se}.
#' @param model one of the following indicating the desired model to build: gam, maxent, brt, sdmtmb, or ens
#' @param year_range vector with length of two including the maximum and minimum years to include in the model. Only used if \code{model = 'sdmtmb'}. Should include maximum desired year if predicting as well; i.e. if training data range from 1993-2019, but you want to forecast out to 2035, the \code{year_range} should be c(1993,2035). Defaults to the range of the \code{year_col} in \code{se}
#' @param ensemble_weights vector of model weights used to build ensemble model. The vector must have the same length and be in the same order as the corresponding predictions list.
#' @param ensemble_preds a list of prediction values from component models used to build ensemble model. The list of predictions must have the same length and be in the same order as the corresponding weight vector.
#'
#' @return the model object from the desired model. Model objects will differ depending on the model type.
#'
#'@export

build_sdm <- function(
  se,
  pa_col,
  xy_col,
  month_col = 'month',
  year_col = 'year',
  var_names,
  model,
  year_range = range(se[, year_col], na.rm = T),
  ensemble_weights = NULL,
  ensemble_preds = NULL
) {
  # Fail fast check
  valid_models <- c("gam", "maxent", "brt", "sdmtmb", "ensemble")
  if (!model %in% valid_models) {
    stop("Model must be one of: ", paste(valid_models, collapse = ", "))
  }

  #now build model of choice
  if (model == "gam") {
    #build gam model
    print('Building GAM...')
    #build formula
    form <- paste0(pa_col, " ~ ")
    if (!is.null(xy_col)) {
      form <- paste0(
        form,
        's(',
        xy_col[1],
        ',',
        xy_col[2],
        ", bs = 'ts', k = 10)"
      )
    }
    if (!is.null(month_col)) {
      form <- paste0(form, "+ s(", month_col, ", bs = 'cc', k = 6)")
    }
    if (!is.null(year_col)) {
      form <- paste0(form, "+ s(", year_col, ", bs = 'ts', k = 6)")
    }
    #loop through covariates since they will all have the same smoother
    for (x in var_names) {
      form <- paste0(form, ' + s(', x, ", bs = 'ts', k = 6)")
    } #end for x

    #run model
    mod <- EFHSDM::FitGAM(
      gam.formula = stats::formula(form),
      data = se,
      family.gam = "binomial",
      select = T,
      reduce = T
    )
  } #end if gam

  if (model == "maxent") {
    print('Building MAXENT...')
    #run model - no formula needed
    #need to remove extraneous variables
    seSub <- se[,
      names(se) %in% c(pa_col, xy_col, month_col, year_col, var_names)
    ]
    mod <- EFHSDM::FitMaxnet(
      data = seSub,
      species = pa_col,
      vars = names(seSub)[-which(names(seSub) == pa_col)],
      reduce = T
    ) #fit maxent with all covariates in dataframe since we've already subset the dataframe to be only relevant covariates
  } #end if maxent

  if (model == "brt") {
    print('Building Boosted Regression Trees...')

    #need to remove extraneous variables
    seSub <- se[,
      names(se) %in% c(pa_col, xy_col, month_col, year_col, var_names)
    ]

    modAll <- dismo::gbm.step(
      data = seSub,
      gbm.x = names(seSub)[-which(names(seSub) == pa_col)],
      gbm.y = pa_col,
      family = 'bernoulli',
      tree.complexity = 5,
      learning.rate = 0.005,
      bag.fraction = 0.75,
      max.trees = 2000,
      n.folds = 10
    ) #using the same parameters as Braun et al 2023

    ###simplify model before k-fold validations
    simpBRT <- dismo::gbm.simplify(modAll)

    #re-run model with best parameters
    mod <- dismo::gbm.step(
      data = seSub,
      gbm.x = simpBRT$pred.list[[length(simpBRT$pred.list)]],
      gbm.y = pa_col,
      family = 'bernoulli',
      tree.complexity = 5,
      learning.rate = 0.005,
      bag.fraction = 0.75,
      max.trees = 2000,
      n.folds = 10
    )
  } #end if BRT

  if (model == "sdmtmb") {
    print('Building sdmTMB...')

    se <- se[stats::complete.cases(se), ]

    #build formula
    form <- paste0(pa_col, " ~ ")
    # Keep seasonal anchors as smoothers if desired (common practice)
    if (!is.null(month_col)) {
      form <- paste0(form, " s(", month_col, ", k = 4)") # Lowered k slightly for stability
    }
    if (!is.null(year_col)) {
      form <- paste0(form, " + s(", year_col, ", k = 4)")
    }

    # LOOP UPDATE: Add environmental covariates as strictly LINEAR effects
    for (x in var_names) {
      form <- paste0(form, " + ", x) # <-- No more s() or k = 6!
    }

    #make mesh
    mesh <- sdmTMB::make_mesh(se, xy_cols = xy_col, cutoff = 1) #using lon/lat since this is on the reprojected regular lat/lon grid, and the domain crosses multiple UTM zones
    #MOM6 resolution is 1/12 = ~8 km

    # --- NEW: Initialize tracking flag ---
    current_anisotropy <- TRUE

    # --- SECTION 1: Try Initial Global Model ---
    mod <- tryCatch(
      expr = {
        # 1. Fit initial model with Anisotropy = TRUE
        m <- sdmTMB::sdmTMB(
          formula = stats::formula(form),
          data = se,
          mesh = mesh,
          family = stats::binomial(link = 'logit'),
          spatiotemporal = 'iid',
          time = year_col,
          reml = FALSE,
          anisotropy = TRUE,
          share_range = TRUE,
          do_fit = TRUE,
          extra_time = year_range[1]:year_range[2]
        )

        # 2. Check gradient and presence of NA standard errors
        max_grad <- max(abs(m$gradients), na.rm = TRUE)
        fe_tidy <- tryCatch(
          broom::tidy(m, effects = "fixed"),
          error = function(e) NULL
        )
        has_na_se <- if (!is.null(fe_tidy)) {
          any(is.na(fe_tidy$std.error))
        } else {
          TRUE
        }

        # 3. Run extra optimization if needed
        if (max_grad > 0.001 || has_na_se) {
          m <- sdmTMB::run_extra_optimization(
            m,
            nlminb_loops = 1,
            newton_steps = 1
          )

          # Re-check after optimization
          max_grad <- max(abs(m$gradients), na.rm = TRUE)
          fe_tidy <- tryCatch(
            broom::tidy(m, effects = "fixed"),
            error = function(e) NULL
          )
          has_na_se <- if (!is.null(fe_tidy)) {
            any(is.na(fe_tidy$std.error))
          } else {
            TRUE
          }

          # If STILL bad, intentionally throw an error to trigger the fallback
          if (max_grad > 0.001 || has_na_se) {
            message("Gradients/SEs still bad after extra optimization.")
            return(NA)
          }
        }

        m # Return the successful model
      },
      error = function(e) {
        message(
          'Initial model (anisotropy = TRUE) failed. Trying with anisotropy = FALSE...'
        )

        # --- NEW: Flip the flag for downstream sections ---
        current_anisotropy <<- FALSE

        # --- FALLBACK: Try again with anisotropy = FALSE ---
        tryCatch(
          expr = {
            m_fallback <- sdmTMB::sdmTMB(
              formula = stats::formula(form),
              data = se,
              mesh = mesh,
              family = stats::binomial(link = 'logit'),
              spatiotemporal = 'iid',
              time = year_col,
              reml = FALSE,
              anisotropy = FALSE, # CHANGED TO FALSE
              share_range = TRUE,
              do_fit = TRUE,
              extra_time = year_range[1]:year_range[2]
            )

            # Check gradients for the fallback
            max_grad <- max(abs(m_fallback$gradients), na.rm = TRUE)
            fe_tidy <- tryCatch(
              broom::tidy(m_fallback, effects = "fixed"),
              error = function(e) NULL
            )
            has_na_se <- if (!is.null(fe_tidy)) {
              any(is.na(fe_tidy$std.error))
            } else {
              TRUE
            }

            if (max_grad > 0.001 || has_na_se) {
              m_fallback <- sdmTMB::run_extra_optimization(
                m_fallback,
                nlminb_loops = 1,
                newton_steps = 1
              )
            }

            m_fallback # Return fallback model
          },
          error = function(e2) {
            message('Fallback model also failed to converge.')
            return(NA)
          }
        )
      }
    )

    # --- SECTION 2: Automated Fast AIC Reduction ---
    if (exists('mod') && inherits(mod, 'sdmTMB')) {
      try2simp <- tryCatch(
        expr = {
          print('Simplifying model using fast AIC evaluations...')

          # Step 2a: Get baseline AIC from the initial global model
          # Using stats::AIC() is standard and instantaneous
          best_aic <- stats::AIC(mod)

          simplifying <- TRUE

          while (simplifying && length(var_names) > 1) {
            # Step 2b: Identify the weakest fixed-effect or smooth term link
            fe_summary <- broom::tidy(mod, effects = "fixed")
            env_summary <- fe_summary[fe_summary$term %in% var_names, ]

            # Standard Z-score selection for valid/mixed SEs
            env_summary$z_stat <- abs(
              env_summary$estimate / env_summary$std.error
            )

            weakest_var <- env_summary$term[which.min(env_summary$z_stat)]

            test_vars <- setdiff(var_names, weakest_var)

            # Step 2c: Build the candidate test formula string with linear effects
            test_form_str <- paste0(pa_col, " ~ ")
            if (!is.null(month_col)) {
              test_form_str <- paste0(
                test_form_str,
                " + s(",
                month_col,
                ", k = 4)"
              )
            }
            if (!is.null(year_col)) {
              test_form_str <- paste0(
                test_form_str,
                " + s(",
                year_col,
                ", k = 4)"
              )
            }

            # Append the remaining test covariates linearly
            for (x in test_vars) {
              test_form_str <- paste0(test_form_str, " + ", x) # <-- Strict linear integration
            }
            test_formula <- stats::formula(test_form_str)

            print(paste('Testing removal of:', weakest_var))

            # Step 2d: Run the candidate model ONCE (no cross-validation loops!)
            test_fit <- sdmTMB::sdmTMB(
              formula = test_formula,
              data = se,
              mesh = mesh, # Keep original high-resolution mesh since speed is no longer an issue
              family = stats::binomial(link = 'logit'),
              spatiotemporal = 'iid',
              time = year_col,
              reml = FALSE,
              anisotropy = current_anisotropy,
              share_range = TRUE,
              do_fit = TRUE,
              extra_time = year_range[1]:year_range[2]
            )

            # Calculate the candidate model's AIC
            test_aic <- stats::AIC(test_fit)

            # Information Theory Rule: Accept the drop if the AIC stays lower,
            # flat, or increases by less than 2 points (AIC tolerance rule-of-thumb).
            if (test_aic <= (best_aic + 2)) {
              print(paste(
                'Successfully removed:',
                weakest_var,
                "| New AIC:",
                round(test_aic, 2)
              ))

              # Update tracking metrics and permanent variables
              best_aic <- test_aic
              var_names <- test_vars
              form <- test_form_str

              # Save this candidate as our current champion
              mod <- test_fit
            } else {
              print(paste(
                'Drop rejected. AIC spiked too high for:',
                weakest_var
              ))
              simplifying <- FALSE # Stop reducing if dropping this variable hurts the model
            }
          }
        },
        error = function(e) {
          message(
            'Model could not be simplified further due to an internal optimization error.'
          )
          return(NA)
        }
      )
    } else {
      mod <- NA
    }

    # --- SECTION 3: Final Champion Re-Fit (REML = TRUE) ---
    if (!is.null(mod) && inherits(mod, "sdmTMB")) {
      print(
        'Re-fitting final champion model with REML = TRUE for optimal spatial variance estimation...'
      )

      # Option A: Using stats::update (Fastest & standard in R)
      final_mod <- tryCatch(
        expr = {
          mod <- stats::update(mod, reml = TRUE)
          # Check gradient and presence of NA standard errors
          max_grad <- max(abs(mod$gradients), na.rm = TRUE)
          fe_tidy <- tryCatch(
            broom::tidy(mod, effects = "fixed"),
            error = function(e) NULL
          )
          has_na_se <- if (!is.null(fe_tidy)) {
            any(is.na(fe_tidy$std.error))
          } else {
            TRUE
          }

          if (max_grad > 0.001 || has_na_se) {
            mod <- sdmTMB::run_extra_optimization(
              mod,
              nlminb_loops = 1,
              newton_steps = 1
            )
          }

          mod
        },
        error = function(e) {
          message('REML update failed. Falling back to explicit sdmTMB fit...')
          NULL
        }
      )

      # Option B: Fallback explicit call if update() fails
      if (is.null(final_mod)) {
        final_mod <- tryCatch(
          expr = {
            #build formula
            form <- paste0(pa_col, " ~ ")
            # Keep seasonal anchors as smoothers if desired (common practice)
            if (!is.null(month_col)) {
              form <- paste0(form, " s(", month_col, ", k = 4)") # Lowered k slightly for stability
            }
            if (!is.null(year_col)) {
              form <- paste0(form, " + s(", year_col, ", k = 4)")
            }

            # LOOP UPDATE: Add environmental covariates as strictly LINEAR effects
            for (x in var_names) {
              form <- paste0(form, " + ", x) # <-- No more s() or k = 6!
            }

            mod <- sdmTMB::sdmTMB(
              formula = stats::formula(form),
              data = se,
              mesh = mesh,
              family = stats::binomial(link = 'logit'),
              spatiotemporal = 'iid',
              time = year_col,
              reml = TRUE, # Final model fitted with REML
              anisotropy = current_anisotropy,
              share_range = TRUE,
              do_fit = TRUE,
              extra_time = year_range[1]:year_range[2]
            )
            # Check gradient and presence of NA standard errors
            max_grad <- max(abs(mod$gradients), na.rm = TRUE)
            fe_tidy <- tryCatch(
              broom::tidy(mod, effects = "fixed"),
              error = function(e) NULL
            )
            has_na_se <- if (!is.null(fe_tidy)) {
              any(is.na(fe_tidy$std.error))
            } else {
              TRUE
            }

            if (max_grad > 0.001 || has_na_se) {
              mod <- sdmTMB::run_extra_optimization(
                mod,
                nlminb_loops = 1,
                newton_steps = 1
              )
            }

            mod
          },
          error = function(e) {
            message(
              'Final REML fit failed completely. Returning ML champion model instead.'
            )
            return(mod)
          }
        )
      }

      # Assign final model object
      mod <- final_mod
      print('Final model fit complete.')
    } else {
      message('No valid model was produced.')
      mod <- NA
    }
  } #end if sdmtmb

  if (model == "ensemble") {
    # weights <- MakeEnsemble(rmse = mets) #make weights
    mod <- EFHSDM::ValidateEnsemble(
      pred.list = ensemble_preds,
      model.weights = ensemble_weights,
      make.plots = F,
      latlon = T
    ) #validate to get preds/obs to metrics
  } #end if ensemble

  return(mod)
}
