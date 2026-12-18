#' @title Calculate Model AUC
#' @description Calculate Area Under the ROC Curve (AUC) for one of the component models or the final ensemble from either cross-validation data or on an external dataset
#'
#' @param model one of the following indicating the desired model to calculate the metric for from: gam, maxent, brt, rf, sdmtmb, or ens
#' @param data a data.frame of observations not used to train the data
#' @param prediction_rasters spatRaster of predicted model values on desired timeseries. Values will be matched to observations in \code{data}.
#'
#' @return a value representing the AUC for the given model
#'
#'@export

calculate_sdm_auc <- function(model, data, prediction_rasters) {
  data <- data[stats::complete.cases(data), ]

    #follow same framework as match_fisheries_environment_data
    #the same methods regardless of model type

    ###building data.frame moved to helper function since this is repeated a bit
    preds <- build_preds_df(
      observations = data,
      xy_col = c("grid.lon", "grid.lat"),
      prediction_rasters = prediction_rasters
    )

    #get AUC
    Pred <- ROCR::prediction(preds$predicted, preds$pa)
    Perf <- ROCR::performance(Pred, 'auc')
    met <- Perf@y.values[[1]]


  return(met)
}
