#' @title Calculate leading and trailing edges of species distributions
#' @description
#' calculate trailing and leading edges of species distributions using cumulative density function
#'
#' @param coords a vector of x or y coordinates
#' @param weights a vector of sdm values predicted at x/y coordinates.
#' @param probs the desired probabilities to calculate as leading and trailing edges. defaults to 5 and 95%.
#'
#' @return a vector with length equal to the number of probabilities supplied with the x or y values corresponding to the provided probabilities
#'
#'@export

get_edges <- function(coord, w, probs = c(0.05, 0.95)) {
  # Sum weights across each unique raster row (y) or column (x)
  w_by_coord <- tapply(w, coord, sum)
  u_coord    <- as.numeric(names(w_by_coord))
  ord        <- order(u_coord)
  u_coord    <- u_coord[ord]
  u_w        <- as.numeric(w_by_coord[ord])
  
  if (length(u_coord) == 1L) return(rep(u_coord, length(probs)))
  
  # Estimate cell width and interpolate cumulative weight across cell edges
  d      <- stats::median(diff(u_coord))
  breaks <- c(u_coord[1] - d / 2, u_coord + d / 2)
  cum_p  <- c(0, cumsum(u_w) / sum(u_w))
  
  stats::approx(x = cum_p, y = breaks, xout = probs, ties = "ordered")$y
}
