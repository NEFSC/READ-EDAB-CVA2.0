#' @title Calculate Variable Importance
#' @description Calculate variable importance for one of the component models
#'
#' @param mod the output from \code{make_sdm} - only used for ensemble
#' @param se data frame containing species presence/absence data and desired environmental covariate data.
#' @param pa_col column name for presence/absence column
#' @param xy_col a vector with a length of 2 indicating the longitude and latitude column names
#' @param month_col,year_col column names for month and year columns respectively. Defaults to 'month' and 'year' respectively.
#' @param var_names a vector of covariate names to use in the desired model. Should match some or all of the column names in \code{se}.
#' @param model one of the following indicating the desired model to calculate variable importance for: gam, maxent, brt, or sdmtmb
#'
#' @return a vector of the variable importance for the given model. Each model calculates these differently, so the values should be normalized in order to compare across models.

calculate_sdm_variable_importance <- function(
  mod,
  se,
  pa_col,
  xy_col,
  month_col = 'month',
  year_col = 'year',
  var_names,
  model
) {
  if (model == 'gam') {
    #build gam model
    #extract relative deviance explained
    RDE <- EFHSDM::GAMStats(model = mod, data = se)
  } #end if gam

  if (model == 'maxent') {
    ##get relative deviance explained
    RDE <- EFHSDM::MaxnetStats(model = mod, data = se, species = pa_col)
  } #end if maxent

  if (model == 'brt') {
    #get relative importance
    RDE <- mod$contributions
  } #end if BRT

  if (model == 'sdmtmb') {
    requireNamespace("sdmTMB", quietly = TRUE)

    # 1. Calculate a baseline performance metric (e.g., Pseudo R-squared of the fixed effects)
    pred_baseline <- stats::predict(mod, re_form = NA)$est

    # Replace 'response_var' with the actual name of your dependent variable
    base_r2 <- stats::cor(
      pred_baseline,
      mod$data[, pa_col],
      use = "complete.obs"
    )^2

    dyn_names <- c(var_names, month_col, year_col)

    importance_df <- data.frame(Variable = dyn_names, Importance = NA)

    # 2. Shuffle each variable to see how much performance drops
    for (i in seq_along(dyn_names)) {
      v <- dyn_names[i]

      # Create a copy of the data and randomly shuffle the target variable
      perm_data <- mod$data
      perm_data[[v]] <- sample(perm_data[[v]])

      # Predict using the shuffled data
      pred_perm <- stats::predict(mod, newdata = perm_data, re_form = NA)$est

      # Calculate performance with the shuffled variable
      perm_r2 <- stats::cor(
        pred_perm,
        mod$data[, pa_col],
        use = "complete.obs"
      )^2

      # Importance is the drop in R-squared (larger drop = more important)
      importance_df$Importance[i] <- max(0, base_r2 - perm_r2)
    }

    # Normalize to percentages
    importance_df$Pct_Importance <- (importance_df$Importance /
      sum(importance_df$Importance)) *
      100
    RDE <- importance_df
  } #end if sdmtmb

  return(RDE)
}
