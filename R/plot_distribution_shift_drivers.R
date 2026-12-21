#' @title Plot drivers of distribution shifts
#' @description
#' make gif of maps of species distribution and timeseries of range edges
#'
#' @param plot_name full file path to save gif to
#' @param sdm spatRaster of species distribution model results to plot across time. Should have teh samme timestamp as \code{metrics}
#' @param core_polys,range_polys polygons representing the core and range distributions to map; output from \code{calculate_distribution_shift}.
#' @param metrics data.frame output from \code{calculate_distribution_shift} containing x/y coordinates of the weighted centroids to add to the plot. should contain columns \code{centroid_x/y} and \code{timestamp}, which should match the desired legend names
#' @param bathymetry,coastline spatRaster objects to add to maps
#'
#' @return a gif is saved at file path provided in \code{plot_name}. If no path is provided, it is saved in the working directory
#'
#'@export
#'
#'
plot_distribution_shift_drivers <- function(
  plot_name,
  sdm,
  core_polys,
  range_polys,
  metrics,
  bathymetry,
  coastline
) {
  gifski::save_gif(
    expr = for (i in 1:nrow(metrics)) {
      graphics::par(mar = c(5, 5, 3, 2), oma = c(0, 0, 0, 0))
      #map of habitat shifts
      terra::plot(
        sdm[[i]],
        range = c(0, 1),
        pax = list(
          cex.axis = 2,
          cex.lab = 1.5,
          yat = seq(35, 45, by = 1),
          retro = T
        ),
        mar = c(4, 5.5, 2.1, 2.1), # Remove outer right margin space
        xlab = expression('Longitude (' * degree * ')'),
        ylab = '',
        col = cmocean::cmocean('rain')(30),
        plg = list(
          x = c(-73, -65.5, 35.25, 36),
          horiz = TRUE,

          # Tick formatting - none added below because terra is difficult
          tick = 'none',
          labels = '',
          box.col = "black"
        )
      )
      #add ticks/legend manually because terra is difficult
      tick_x <- seq(-73, -65.5, length.out = 5)
      graphics::segments(
        x0 = tick_x,
        y0 = 36,
        x1 = tick_x,
        y1 = 36 + 0.1,
        col = "black"
      )
      # Add the y-axis label manually on line 3.5
      graphics::title(
        ylab = expression('Latitude (' * degree * ')'),
        line = 2.5,
        cex.lab = 1.5
      )

      #Add tick text on top of bar
      tick_vals <- seq(0, 1, length.out = 5)
      graphics::text(x = tick_x, y = 36 + 0.25, labels = tick_vals, cex = 1.25)

      #Add title above tick text
      graphics::text(
        x = mean(c(-73, -65.5)),
        y = 36 + 0.5,
        labels = "Probability of Occurrence",
        cex = 1.5,
        font = 1
      )

      #abline(v = seq(-76,66,by=2), h = seq(36,44,by = 2), lwd = 0.5, lty = 3, col = 'grey')

      #add core and total area polygons + centroid
      terra::polys(core_polys[i], border = 'black', lwd = 3)
      terra::polys(range_polys[i], border = 'black', lwd = 3, lty = 3)

      graphics::points(
        centroid_y ~ centroid_x,
        data = metrics[i, ],
        pch = 23,
        col = 'black',
        bg = 'red',
        cex = 5
      )

      terra::polys(coastline, col = 'grey25')

      graphics::text(
        -75.5,
        44,
        paste(
          month.abb[lubridate::month(metrics$timestamp[i])],
          lubridate::year(metrics$timestamp[i]),
          sep = ' '
        ),
        cex = 3, 
        col = 'white', 
        font = 2
      )

      terra::add_legend(
        x = -71,
        y = 39,
        pch = c(NA, NA, 18),
        lty = c(1, 3, NA),
        col = c('black', 'black', 'red'),
        legend = c("Core Habitat", 'Range', "Weighted Centroid"),
        bty = 'n',
        cex = 1.5,
        lwd = 3
      )
    },
    width = 720,
    height = 720,
    delay = 0.25,
    loop = T,
    progress = T,
    gif_file = plot_name
  )
}
