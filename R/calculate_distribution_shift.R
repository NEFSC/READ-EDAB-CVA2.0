#' @title Calculate distribution shift metrics
#' @description
#' Calculate trailing and leading edges of species distributions (and their shifts in km),
#' desired KDEs, KDE areas (and raw/percent changes), and weighted centroids.
#'
#' @param r_stack A SpatRaster of SDM results ordered by timestep.
#' @param trailing_p,leading_p Probabilities for trailing and leading edges; defaults to 0.05 and 0.95.
#' @param core_p,range_p Probabilities associated with desired core and range probability contours; defaults to 0.5 and 0.95 respectively.
#' @param poly_dir Optional directory path to save KDE polygons as GeoPackages (.gpkg).
#'
#' @return If `poly_dir` is NULL, a data.frame of metrics where the number of rows equals the
#'   number of valid timesteps. If `poly_dir` is provided, a list containing `metrics`,
#'   `core_polygons`, and `all_polygons`.
#'
#' @export
calculate_distribution_shift <- function(
  r_stack,
  trailing_p = 0.05,
  leading_p = 0.95,
  core_p = 0.5,
  range_p = 0.95,
  poly_dir = NULL
) {
  # 1. Extract coordinates and cell density values
  xy <- terra::xyFromCell(r_stack, 1:terra::ncell(r_stack))
  vals_mat <- terra::values(r_stack)
  vals_mat[is.na(vals_mat)] <- 0

  n_layers <- terra::nlyr(r_stack)
  layer_names <- names(r_stack)
  if (is.null(layer_names)) {
    layer_names <- paste0("Time_", 1:n_layers)
  }

  results_list <- core_poly_list <- all_poly_list <- vector("list", n_layers)

  # 2. Iterate through each timestep layer
  for (i in 1:n_layers) {
    r_single <- r_stack[[i]]
    w <- vals_mat[, i]
    valid <- w > 0

    if (!any(valid)) {
      next
    }

    x_val <- xy[valid, 1]
    y_val <- xy[valid, 2]
    w_val <- w[valid]

    # Weighted Centroid (Center of Gravity)
    tot_w <- sum(w_val)
    cx <- sum(x_val * w_val) / tot_w
    cy <- sum(y_val * w_val) / tot_w

    # Weighted Quantiles (Trailing and Leading Edges)
    y_quantiles <- get_edges(y_val, w_val, probs = c(trailing_p, leading_p))
    x_quantiles <- get_edges(x_val, w_val, probs = c(trailing_p, leading_p))

    # Calculate exact KDEs
    kde_core <- get_contour(r_single, level = core_p)
    kde_all <- get_contour(r_single, level = range_p)

    # Calculate KDE areas (km^2)
    kde_core_area <- sum(terra::expanse(kde_core, unit = "km"))
    kde_all_area <- sum(terra::expanse(kde_all, unit = "km"))

    results_list[[i]] <- data.frame(
      layer = layer_names[i],
      timestep = i,
      centroid_x = cx,
      centroid_y = cy,
      trailing_edge_y = y_quantiles[1],
      leading_edge_y = y_quantiles[2],
      trailing_edge_x = x_quantiles[1],
      leading_edge_x = x_quantiles[2],
      kde_core_area = kde_core_area,
      kde_all_area = kde_all_area
    )

    core_poly_list[[i]] <- kde_core
    all_poly_list[[i]] <- kde_all
  }

  df <- do.call(rbind, results_list)
  if (is.null(df) || nrow(df) == 0) {
    stop("No layers in `r_stack` contained positive values.")
  }

  r_crs <- terra::crs(r_stack)
  n_rows <- nrow(df)

  # Helper: signed 1D geodesic shift (km) holding the orthogonal coordinate fixed
  calc_1d_shift_km <- function(
    from_coord,
    to_coord,
    ortho_ref,
    axis = c("y", "x")
  ) {
    axis <- match.arg(axis)
    if (axis == "y") {
      pts_from <- terra::vect(
        cbind(ortho_ref, from_coord),
        type = "points",
        crs = r_crs
      )
      pts_to <- terra::vect(
        cbind(ortho_ref, to_coord),
        type = "points",
        crs = r_crs
      )
    } else {
      pts_from <- terra::vect(
        cbind(from_coord, ortho_ref),
        type = "points",
        crs = r_crs
      )
      pts_to <- terra::vect(
        cbind(to_coord, ortho_ref),
        type = "points",
        crs = r_crs
      )
    }
    dists_m <- as.numeric(terra::distance(pts_from, pts_to, pairwise = TRUE))
    (dists_m / 1000) * sign(to_coord - from_coord)
  }

  # Helper: percent change with zero-area protection
  calc_pct_change <- function(curr, prev) {
    ifelse(prev > 0, ((curr - prev) / prev) * 100, 0)
  }

  # Range span at each timestep (coordinate units and km)
  df$range_y_deg <- df$leading_edge_y - df$trailing_edge_y
  df$range_x_deg <- df$leading_edge_x - df$trailing_edge_x
  df$range_y_km <- calc_1d_shift_km(
    df$trailing_edge_y,
    df$leading_edge_y,
    df$centroid_x,
    "y"
  )
  df$range_x_km <- calc_1d_shift_km(
    df$trailing_edge_x,
    df$leading_edge_x,
    df$centroid_y,
    "x"
  )

  if (n_rows > 1) {
    idx_prev <- 1:(n_rows - 1)
    idx_curr <- 2:n_rows
    idx_base <- rep(1L, n_rows - 1)

    # 3. Centroid step distances and compass bearings
    centroid_pts <- terra::vect(
      as.matrix(df[, c("centroid_x", "centroid_y")]),
      type = "points",
      crs = r_crs
    )

    step_dists_m <- as.numeric(
      terra::distance(
        centroid_pts[idx_prev],
        centroid_pts[idx_curr],
        pairwise = TRUE
      )
    )
    df$centroid_step_dist_km <- c(0, step_dists_m / 1000)

    # Compass bearing (0° N, 90° E, 180° S, 270° W)
    bearing_rad <- c(0, atan2(diff(df$centroid_x), diff(df$centroid_y)))
    df$centroid_bearing_deg <- (bearing_rad * 180 / pi) %% 360

    # 4. Cumulative & Net Displacement relative to baseline (first valid timestep)
    total_dists_m <- as.numeric(
      terra::distance(
        centroid_pts[idx_base],
        centroid_pts[idx_curr],
        pairwise = TRUE
      )
    )
    df$total_displacement_km <- c(0, total_dists_m / 1000)
    df$cum_distance_traveled <- c(0, cumsum(step_dists_m / 1000))

    # 5. Trailing & Leading Edge Shifts (km)
    # Use midpoint centroid coordinates so X-shifts reflect km at the distribution's latitude
    mid_x_step <- (df$centroid_x[idx_prev] + df$centroid_x[idx_curr]) / 2
    mid_y_step <- (df$centroid_y[idx_prev] + df$centroid_y[idx_curr]) / 2
    mid_x_base <- (df$centroid_x[idx_base] + df$centroid_x[idx_curr]) / 2
    mid_y_base <- (df$centroid_y[idx_base] + df$centroid_y[idx_curr]) / 2

    # Step-to-step shifts (t - 1 to t; + = North/East, - = South/West)
    df$trailing_edge_y_step_km <- c(
      0,
      calc_1d_shift_km(
        df$trailing_edge_y[idx_prev],
        df$trailing_edge_y[idx_curr],
        mid_x_step,
        "y"
      )
    )
    df$leading_edge_y_step_km <- c(
      0,
      calc_1d_shift_km(
        df$leading_edge_y[idx_prev],
        df$leading_edge_y[idx_curr],
        mid_x_step,
        "y"
      )
    )
    df$trailing_edge_x_step_km <- c(
      0,
      calc_1d_shift_km(
        df$trailing_edge_x[idx_prev],
        df$trailing_edge_x[idx_curr],
        mid_y_step,
        "x"
      )
    )
    df$leading_edge_x_step_km <- c(
      0,
      calc_1d_shift_km(
        df$leading_edge_x[idx_prev],
        df$leading_edge_x[idx_curr],
        mid_y_step,
        "x"
      )
    )

    # Net edge shifts relative to baseline (row 1 to row t)
    df$trailing_edge_y_net_km <- c(
      0,
      calc_1d_shift_km(
        df$trailing_edge_y[idx_base],
        df$trailing_edge_y[idx_curr],
        mid_x_base,
        "y"
      )
    )
    df$leading_edge_y_net_km <- c(
      0,
      calc_1d_shift_km(
        df$leading_edge_y[idx_base],
        df$leading_edge_y[idx_curr],
        mid_x_base,
        "y"
      )
    )
    df$trailing_edge_x_net_km <- c(
      0,
      calc_1d_shift_km(
        df$trailing_edge_x[idx_base],
        df$trailing_edge_x[idx_curr],
        mid_y_base,
        "x"
      )
    )
    df$leading_edge_x_net_km <- c(
      0,
      calc_1d_shift_km(
        df$leading_edge_x[idx_base],
        df$leading_edge_x[idx_curr],
        mid_y_base,
        "x"
      )
    )

    # 6. Area Shifts (km^2 and %) - Step-to-step and Net relative to baseline
    df$area_core_change <- c(0, diff(df$kde_core_area))
    df$area_all_change <- c(0, diff(df$kde_all_area))

    df$area_core_pct_change <- c(
      0,
      calc_pct_change(df$kde_core_area[idx_curr], df$kde_core_area[idx_prev])
    )
    df$area_all_pct_change <- c(
      0,
      calc_pct_change(df$kde_all_area[idx_curr], df$kde_all_area[idx_prev])
    )

    df$area_core_net_change <- c(
      0,
      df$kde_core_area[idx_curr] - df$kde_core_area[idx_base]
    )
    df$area_all_net_change <- c(
      0,
      df$kde_all_area[idx_curr] - df$kde_all_area[idx_base]
    )

    df$area_core_net_pct_change <- c(
      0,
      calc_pct_change(df$kde_core_area[idx_curr], df$kde_core_area[idx_base])
    )
    df$area_all_net_pct_change <- c(
      0,
      calc_pct_change(df$kde_all_area[idx_curr], df$kde_all_area[idx_base])
    )
  } else {
    na_cols <- c(
      "centroid_step_dist_km",
      "centroid_bearing_deg",
      "total_displacement_km",
      "cum_distance_traveled",
      "trailing_edge_y_step_km",
      "leading_edge_y_step_km",
      "trailing_edge_x_step_km",
      "leading_edge_x_step_km",
      "trailing_edge_y_net_km",
      "leading_edge_y_net_km",
      "trailing_edge_x_net_km",
      "leading_edge_x_net_km",
      "area_core_change",
      "area_all_change",
      "area_core_pct_change",
      "area_all_pct_change",
      "area_core_net_change",
      "area_all_net_change",
      "area_core_net_pct_change",
      "area_all_net_pct_change"
    )
    df[na_cols] <- 0
  }

  # Combine non-null polygons into a single SpatVector
  core_polygons <- do.call(rbind, Filter(Negate(is.null), core_poly_list))
  all_polygons <- do.call(rbind, Filter(Negate(is.null), all_poly_list))

  # Save polygons to disk if path is provided
  if (!is.null(poly_dir) && !is.null(all_polygons)) {
    if (!dir.exists(poly_dir)) {
      dir.create(poly_dir, recursive = TRUE)
    }

    # 1. Define final target network file paths
    net_all_path <- file.path(
      poly_dir,
      paste0("kde_all_", range_p * 100, ".gpkg")
    )
    net_core_path <- file.path(
      poly_dir,
      paste0("kde_core_", core_p * 100, ".gpkg")
    )

    # 2. Define temporary file paths localized INSIDE the RStudio container
    temp_all_path <- tempfile(pattern = "all_poly_", fileext = ".gpkg")
    temp_core_path <- tempfile(pattern = "core_poly_", fileext = ".gpkg")

    # 3. Write locally to the container's fast disk to bypass network file locking
    terra::writeVector(all_polygons, filename = temp_all_path, overwrite = TRUE)
    terra::writeVector(
      core_polygons,
      filename = temp_core_path,
      overwrite = TRUE
    )

    # 4. Stream the finished, locked-in files over the network mount
    file.copy(from = temp_all_path, to = net_all_path, overwrite = TRUE)
    file.copy(from = temp_core_path, to = net_core_path, overwrite = TRUE)

    # 5. Clean up the container's temporary space
    file.remove(temp_all_path)
    file.remove(temp_core_path)

    cat(sprintf(
      "Successfully saved %.0f%% and %.0f%% KDE polygons to: %s\n",
      core_p * 100,
      range_p * 100,
      poly_dir
    ))
  }

  # Return BOTH the summary dataframe and the SpatVector polygon objects if poly_dir is set
  return(
    if (!is.null(poly_dir)) {
      list(
        metrics = df,
        core_polygons = core_polygons,
        all_polygons = all_polygons
      )
    } else {
      df
    }
  )
}
