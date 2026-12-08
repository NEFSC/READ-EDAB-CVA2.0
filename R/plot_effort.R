#' @title Make Sampling Effort Plots
#' @description
#' Produces plots illustrating the number of observations for a species throughout the timeseries
#'
#' @param data a data.frame containing thge \code{month, year, & pa} columns
#' @param year_col,month_col,pa_col names of columns in \code{data} indicating year, month, and presence/absence of a species
#' @param years,months vectors of the desired years and months to include in the plot
#' @param fig_name name to save figure as without extension.

#' @return PDFs and PNGs of figure is saved to path outlined in fig_name. If no path is provided, figures will save in working directory.
#'
#'@export
#'

plot_effort <- function(
  data,
  year_col,
  month_col,
  pa_col,
  years,
  months,
  fig_name
) {
  mat <- matrix(NA, nrow = length(years), ncol = length(months))
  rownames(mat) <- years
  colnames(mat) <- months

  for (y in 1:length(years)) {
    for (m in months) {
      i <- which(data[, month_col] == m & data[, year_col] == years[y])
      if (length(i) != 0) {
        mat[y, m] <- sum(data[i, pa_col], na.rm = T)
      }
    }
  }

  # Save Maps as PDF
  grDevices::pdf(paste0(fig_name, ".pdf"), width = 8, height = 5)
  fields::image.plot(
    mat,
    axes = F,
    col = cmocean::cmocean('algae')(64),
    legend.lab = 'Number of Observations',
    legend.line = 3,
    xlab = 'Year',
    ylab = "Month"
  )
  graphics::axis(
    1,
    at = seq(0, 1, by = 0.2),
    labels = seq(1993, 2023, length.out = 6)
  )
  graphics::axis(
    2,
    at = seq(0, 1, by = 0.2),
    labels = month.abb[seq(1, 12, length.out = 6)]
  )
  graphics::box()
  grDevices::dev.off()

  # Save Maps as PNG
  grDevices::png(
    paste0(fig_name, ".png"),
    width = 8,
    height = 5,
    units = "in",
    res = 300
  )
  fields::image.plot(
    mat,
    axes = F,
    col = cmocean::cmocean('algae')(64),
    legend.lab = 'Number of Observations',
    legend.line = 3,
    xlab = 'Year',
    ylab = "Month"
  )
  graphics::axis(
    1,
    at = seq(0, 1, by = 0.2),
    labels = seq(1993, 2023, length.out = 6)
  )
  graphics::axis(
    2,
    at = seq(0, 1, by = 0.2),
    labels = month.abb[seq(1, 12, length.out = 6)]
  )
  graphics::box()
  grDevices::dev.off()
}
