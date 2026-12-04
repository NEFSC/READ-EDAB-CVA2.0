#' @title Make SDm Plots
#' @description
#' Produces SDM result and residual plots
#'
#' @param sdm spatRaster of model results to plot
#' @param obs a spatRaster or data.frame of observed data. Used to calculate residuals. If a data.frame, it will be converted to a spatRaster.
#' @param xy_col,time_col names of x/y and time columns in \code{obs} if obs is a data.frame. Timestep of figures is set by \code{time_col}. For example, if \code{time_col} corresponds to a month, then monthly figures are produced.
#' @param panel_names names to use for plot panels. Defaults to \code{month.abb}
#' @param stocks spatVector of stock polygons to add to plot. Defaults to NULL meaning no stocks are available.
#' @param fig_name,hist_name name(s) to save maps and histograms (if plotting) as without extension.
#' @param type character string describing what to plot. Options are 'model' or 'residuals'; if \code{type = 'residuals'}, \code{obs} is necessary
#' @param coastline shapefile used to plot land in model prediction plots
#' @param bathymetry spatRaster file of bathymetry data to add to plots

#' @return Function does not return anything. PDFs and PNGs of figures are saved to path outlined in fig_name/hist_name. If no path is provided, figures will save in working directory.
#'
#'@export
#'
plot_sdms <- function(
  sdm,
  obs = NULL,
  xy_col = NULL,
  time_col = NULL,
  panel_names = month.abb,
  stocks = NULL,
  fig_name,
  hist_name = NULL,
  type,
  coastline,
  bathymetry
) {
  # Failsafe: If the function crashes, forcefully close any open PDFs
  on.exit(
    while (grDevices::dev.cur() > 1) {
      grDevices::dev.off()
    },
    add = TRUE
  )

  if (type == 'model') {
    rast <- sdm
    pal <- 'rain'
    rng <- c(0, 1)
    tks <- c(0, 0.25, 0.5, 0.75, 1)
  } else {
    #if type == 'residuals'
    if (inherits(obs, 'SpatRaster')) {
      #if obs is already a spatraster, just substract
      rast <- obs - sdm
    } else {
      #if obs is a data.frame, convert to spatraster using sdm as template
      #append sdm results to data frame
      preds <- build_preds_df(obs, xy_col = xy_col, sdm)
      #calculate residuals
      preds$residuals <- preds$pa - preds$predicted

      #convert to spatRaster and average
      template_r <- sdm[[1]]
      #avg residuals
      avgR <- vector(mode = 'list', length = length(unique(preds[, time_col]))) #going by the number of unique values in the desired time_col
      for (y in 1:length(avgR)) {
        sub <- preds[preds[, time_col] == y, ]
        pts <- terra::vect(
          sub,
          geom = xy_col,
          crs = 'EPSG:4326' #assumption here
        )
        avgR[[y]] <- terra::rasterize(
          pts,
          template_r,
          field = 'residuals',
          fun = mean
        )
      } #end for
      avgR <- terra::rast(avgR)
      names(avgR) <- panel_names

      rast <- avgR

      #set color pallete & range
      pal <- 'balance'
      rng <- c(-1, 1)
      tks <- c(-1, -0.5, 0, 0.5, 1)

      ## 1. Bonus residual histogram inner plotting function
      draw_hist <- function() {
        graphics::hist(
          preds$residuals,
          main = '',
          xlab = 'Residuals',
          xlim = c(-1, 1)
        )
        graphics::abline(
          v = mean(preds$residuals, na.rm = T),
          lty = 2,
          col = 'red4'
        )
        graphics::legend(
          'topleft',
          legend = paste0(
            'Mean (+/- SD) =\n',
            round(mean(preds$residuals, na.rm = T), 2),
            ' +/- ',
            round(stats::sd(preds$residuals, na.rm = T), 2)
          ),
          bty = 'n'
        )
      }

      # Save Histogram as PDF
      grDevices::pdf(paste0(hist_name, ".pdf"), width = 6, height = 6)
      draw_hist()
      grDevices::dev.off()

      # Save Histogram as PNG
      grDevices::png(
        paste0(hist_name, ".png"),
        width = 6,
        height = 6,
        units = "in",
        res = 300
      )
      draw_hist()
      grDevices::dev.off()
    }
  }

  ## 2. Main maps inner plotting function
  draw_maps <- function() {
    
    if(terra::nlyr(rast) == 12){
      graphics::par(
        mfrow = c(4, 3),
        mar = c(2.2, 2.2, 1, 0.5),
        oma = c(0, 0, 0, 0)
      )
    } else {
      graphics::par(
        mfrow = c(2,ceiling(terra::nlyr(rast)/2)),
        mar = c(2.2, 2.2, 1, 0.5),
        oma = c(0, 0, 0, 0)
      )
    }
    
    n_per_page <- terra::nlyr(rast)
    
    for (y in 1:terra::nlyr(rast)) {

      terra::plot(
        rast[[y]],
        type = 'continuous',
        range = rng,
        col = cmocean::cmocean(pal)(64),
        mar = c(2.5, 2.5, 1.5, 0.5), # Explicitly set margins inside terra::plot
        legend = FALSE,
        xlab = expression('Longitude (' * degree * ')'),
        ylab = expression('Latitude (' * degree * ')'),
        main = panel_names[y],
        pax = list(cex.axis = 1.5, xat = seq(-80, -60, by = 2)),
        cex.lab = 1.25
      )

      #add bathy contours, coastline, and stocks if necessary
      terra::contour(
        bathymetry,
        filled = F,
        levels = c(-1000, -100, -50),
        add = T
      )
      terra::plot(coastline['id'], col = 'grey', add = T)
      if (!is.null(stocks)) {
        terra::plot(stocks, add = T, lwd = 2)
      }
      
      # Draw legend at the end of each page AND on the very last layer
      is_page_end <- (y %% n_per_page == 0) || (y == terra::nlyr(rast))
      if (is_page_end) {
        # Define exact color bar box in lon/lat coordinates
        x0 <- -72.5; x1 <- -66.0
        y0 <- 36;  y1 <- 36.8
        
        # 1. Color gradient bar + border
        cols <- cmocean::cmocean(pal)(64)
        graphics::rasterImage(
          grDevices::as.raster(matrix(cols, nrow = 1)),
          xleft = x0, ybottom = y0, xright = x1, ytop = y1
        )
        graphics::rect(x0, y0, x1, y1, border = "black", lwd = 0.8)
        
        # 2. Ticks + labels (adjust label_gap to move numbers closer/farther)
        tk_x <- seq(x0, x1, length.out = length(tks))
        graphics::segments(tk_x, y0, tk_x, y0 + 0.15, lwd = 0.8) # inward ticks
        
        label_gap <- 0.25 # <-- shrink or grow this to tune distance
        graphics::text(
          x = tk_x,
          y = y0 - label_gap,
          labels = sprintf("%.1f", tks),
          cex = 0.85,
          adj = c(0.5, 1)
        )
        
        # 3. Title
        graphics::text(
          x = mean(c(x0, x1)),
          y = y1 + 0.25,
          labels = ifelse(
            type == 'model',
            'Mean Probability\nof Occurrence',
            'Mean Residuals'
          ),
          cex = 0.9,
          adj = c(0.5, 0)
        )
      }
    } #end y
  }

  # Set dimensions dynamically before opening the PDF/PNG devices
  if (terra::nlyr(rast) == 12) {
    fig_w <- 8
    fig_h <- 11
  } else {
    fig_h <- 5
    fig_w <- 11
  }
  
  # Save Maps as PDF
  grDevices::pdf(paste0(fig_name, ".pdf"), width = fig_w, height = fig_h)
  draw_maps()
  grDevices::dev.off()
  
  # Save Maps as PNG
  grDevices::png(
    paste0(fig_name, ".png"),
    width = fig_w,
    height = fig_h,
    units = "in",
    res = 300
  )
  draw_maps()
  grDevices::dev.off()
}
