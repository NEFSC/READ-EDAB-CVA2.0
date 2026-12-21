#' @title Plot distribution shift
#' @description
#' Plot maps of core and range distribution shifts with inset timeseries of
#' leading/trailing edge shifts (with expansion/contraction shading) and
#' probability contour area changes.
#'
#' @param plot_name Full file path (without extension) to save PDF and PNG outputs.
#' @param avg_core_polys,avg_range_polys SpatVector polygons representing core and range distributions.
#' @param poly_pals A two-column data.frame (`core`, `range`) of colors for each time period.
#' @param avg_metrics Data.frame with `centroid_x`, `centroid_y`, and `timestep` labels for the map legend.
#' @param timeseries Data.frame output from `calculate_distribution_shift()` across annual `timestamp`s.
#' @param timeperiods Two-column matrix of start and end years for highlighted periods.
#' @param bathymetry,coastline SpatRaster / SpatVector base layers for bathymetry contours and land.
#'
#' @export
plot_distribution_shifts <- function(
    plot_name,
    avg_core_polys,
    avg_range_polys,
    poly_pals,
    avg_metrics,
    timeseries,
    timeperiods,
    bathymetry,
    coastline
) {
  dev_w <- 10.0
  dev_h <- 4.8
  
  # Ensure chronological ordering for line and polygon drawing
  timeseries <- timeseries[order(timeseries$timestamp), ]
  
  # Convert start/end years to full-year bounds matching timestamp's class
  to_x_bound <- function(yr, is_start = TRUE) {
    if (inherits(timeseries$timestamp, "Date")) {
      as.Date(paste0(yr, if (is_start) "-01-01" else "-12-31"))
    } else if (inherits(timeseries$timestamp, "POSIXt")) {
      as.POSIXct(paste0(yr, if (is_start) "-01-01" else "-12-31"))
    } else {
      yr + if (is_start) -0.5 else 0.5
    }
  }
  
  period_xleft  <- to_x_bound(timeperiods[, 1], is_start = TRUE)
  period_xright <- to_x_bound(timeperiods[, 2], is_start = FALSE)
  tm_range <- range(timeseries$timestamp, period_xleft, period_xright, na.rm = TRUE)
  
  # Helper: opaque white canvas + subtle period bands + zero baseline
  draw_inset_backdrop <- function() {
    usr <- graphics::par("usr")
    graphics::rect(usr[1], usr[3], usr[2], usr[4], col = "white", border = NA)
    graphics::rect(
      xleft   = period_xleft,
      ybottom = usr[3]-5,
      xright  = period_xright,
      ytop    = usr[4]+5,
      col     = grDevices::adjustcolor(poly_pals$core[seq_along(period_xleft)], alpha.f = 0.15),
      border  = NA
    )
    graphics::abline(h = 0, lty = 3, col = "grey40", lwd = 1.0)
  }
  
  # Helper: two-color ribbon shading expansion (lead > trail) vs contraction (lead < trail)
  draw_edge_ribbon <- function(
    x,
    lead,
    trail,
    expand_col   = grDevices::adjustcolor("#2166ac", alpha.f = 0.36),
    contract_col = grDevices::adjustcolor("#d6604d", alpha.f = 0.38)
  ) {
    x_num <- as.numeric(x)
    ok    <- stats::complete.cases(x_num, lead, trail)
    if (sum(ok) < 2) return(invisible(NULL))
    
    runs   <- rle(ok)
    ends   <- cumsum(runs$lengths)
    starts <- ends - runs$lengths + 1
    
    for (k in which(runs$values)) {
      idx <- starts[k]:ends[k]
      if (length(idx) < 2) next
      
      xk <- x_num[idx]
      lk <- lead[idx]
      tk <- trail[idx]
      dk <- lk - tk
      nk <- length(xk)
      
      # Insert exact linear intersection vertices wherever (lead - trail) flips sign
      xa <- numeric(0)
      la <- numeric(0)
      ta <- numeric(0)
      
      for (i in seq_len(nk - 1)) {
        xa <- c(xa, xk[i])
        la <- c(la, lk[i])
        ta <- c(ta, tk[i])
        
        if ((dk[i] > 0 && dk[i + 1] < 0) || (dk[i] < 0 && dk[i + 1] > 0)) {
          f       <- dk[i] / (dk[i] - dk[i + 1])
          x_cross <- xk[i] + f * (xk[i + 1] - xk[i])
          y_cross <- lk[i] + f * (lk[i + 1] - lk[i])
          xa <- c(xa, x_cross)
          la <- c(la, y_cross)
          ta <- c(ta, y_cross)
        }
      }
      xa <- c(xa, xk[nk])
      la <- c(la, lk[nk])
      ta <- c(ta, tk[nk])
      
      # Classify each segment: +1 = expansion (lead > trail), -1 = contraction (lead < trail)
      da    <- la - ta
      mid_d <- 0.5 * (da[-length(da)] + da[-1])
      tol   <- 1e-12
      state <- ifelse(mid_d > tol, 1L, ifelse(mid_d < -tol, -1L, 0L))
      
      # Merge contiguous same-sign segments so translucent fills have no vertical seams
      s_runs   <- rle(state)
      s_ends   <- cumsum(s_runs$lengths)
      s_starts <- s_ends - s_runs$lengths + 1
      
      for (m in seq_along(s_runs$values)) {
        st <- s_runs$values[m]
        if (st == 0L) next
        v_idx <- s_starts[m]:(s_ends[m] + 1L)
        graphics::polygon(
          x      = c(xa[v_idx], rev(xa[v_idx])),
          y      = c(la[v_idx], rev(ta[v_idx])),
          col    = if (st == 1L) expand_col else contract_col,
          border = NA
        )
      }
    }
  }
  
  # Exact inset geometry in inches (Map 1 box right = 4.80 in; Map 2 box right = 9.80 in; bottom = 0.70 in)
  box_w_in     <- 1.84  # plot-box width (in) for both insets
  strip_h_in   <- 0.45  # identical plot-box height (in) for Lat and Lon strips
  strip_gap_in <- 0.13  # vertical gap (in) between Lat and Lon plot boxes
  area_h_in    <- 0.68  # plot-box height (in) for Area Change inset
  
  mai_left  <- 0.40
  mai_right <- 0.03
  mai_bot   <- 0.18
  leg1_top  <- 0.27     # space above Lat strip for 2-row legend
  leg2_top  <- 0.18     # space above Area inset for 1-row legend
  
  # Position plot boxes 0.06 in inside right border and x-tick labels ~0.06 in above bottom border
  box_y1  <- 0.94
  box1_x2 <- 4.80 - 0.06
  box1_x1 <- box1_x2 - box_w_in
  fig1_x  <- c(box1_x1 - mai_left, box1_x2 + mai_right) / dev_w
  
  box2_x2 <- 9.80 - 0.06
  box2_x1 <- box2_x2 - box_w_in
  fig2_x  <- c(box2_x1 - mai_left, box2_x2 + mai_right) / dev_w
  
  mai_1b <- c(mai_bot, mai_left, strip_gap_in / 2, mai_right)
  fig_1b <- c(
    fig1_x[1], fig1_x[2],
    (box_y1 - mai_1b[1]) / dev_h,
    (box_y1 + strip_h_in + mai_1b[3]) / dev_h
  )
  
  box_1a_y1 <- box_y1 + strip_h_in + strip_gap_in
  mai_1a <- c(strip_gap_in / 2, mai_left, leg1_top, mai_right)
  fig_1a <- c(
    fig1_x[1], fig1_x[2],
    (box_1a_y1 - mai_1a[1]) / dev_h,
    (box_1a_y1 + strip_h_in + mai_1a[3]) / dev_h
  )
  
  mai_2 <- c(mai_bot, mai_left, leg2_top, mai_right)
  fig_2 <- c(
    fig2_x[1], fig2_x[2],
    (box_y1 - mai_2[1]) / dev_h,
    (box_y1 + area_h_in + mai_2[3]) / dev_h
  )
  
  # Failsafe: close any open graphics devices on exit
  on.exit(
    while (grDevices::dev.cur() > 1) {
      grDevices::dev.off()
    },
    add = TRUE
  )
  
  plot_shift <- function() {
    # Keep cex = 1 and mex = 1 invariant across all panels so outer map margins never shift
    graphics::par(oma = c(0, 0, 0, 0), cex = 1, mex = 1)
    
    # ==========================================
    # MAP 1 (Left Half: Core KDE + Edge Shift Inset)
    # ==========================================
    graphics::par(
      fig = c(0, 0.5, 0, 1),
      mar = c(3.5, 4.5, 1.5, 1),
      mgp = c(2.5, 0.75, 0)
    )
    
    terra::contour(
      bathymetry,
      filled   = FALSE,
      levels   = c(-1000, -100, -50),
      cex.axis = 1.2,
      cex.lab  = 1.25,
      xlab     = expression("Longitude (" * degree * ")"),
      ylab     = expression("Latitude (" * degree * ")"),
      xaxs     = "i",
      yaxs     = "i",
      asp      = NA
    )
    terra::polys(coastline, col = "grey25")
    
    for (x in seq_along(avg_core_polys)) {
      terra::polys(
        avg_core_polys[x],
        border = scales::alpha(poly_pals$core[x], 0.5),
        lwd    = 3,
        col    = scales::alpha(poly_pals$core[x], 0.1)
      )
    }
    
    graphics::points(
      centroid_y ~ centroid_x,
      data = avg_metrics,
      pch  = 21,
      bg   = scales::alpha(poly_pals$core, 0.75),
      col  = "black",
      cex  = 2
    )
    
    terra::add_legend(
      x       = -77.5,
      y       = 44.5,
      fill    = poly_pals$core,
      legend  = avg_metrics$timestep,
      cex     = 1,
      bty     = "o",
      bg      = "white",
      box.col = "black"
    )
    
    # --- INSET 1: Equal-Sized Stacked Lat (N-S) & Lon (E-W) Edge Shifts ---
    edge_vals <- c(
      timeseries$leading_edge_y_net_km,
      timeseries$trailing_edge_y_net_km,
      timeseries$leading_edge_x_net_km,
      timeseries$trailing_edge_x_net_km
    )
    edge_range <- range(edge_vals, na.rm = TRUE)
    edge_pad   <- diff(edge_range) * 0.10
    if (edge_pad == 0) edge_pad <- 1
    edge_ylim  <- c(edge_range[1] - edge_pad, edge_range[2] + edge_pad)
    edge_ticks <- pretty(edge_range, n = 3)
    
    lead_col        <- "#111111"
    trail_col       <- "#333333"
    expand_fill     <- grDevices::adjustcolor("#2166ac", alpha.f = 0.36)
    contract_fill   <- grDevices::adjustcolor("#d6604d", alpha.f = 0.38)
    expand_border   <- "#2166ac"
    contract_border <- "#b2182b"
    
    # Inset 1A (Top Strip): Latitudinal (N-S) shifts
    graphics::par(
      fig = fig_1a,
      mai = mai_1a,
      mgp = c(1.3, 0.22, 0),
      tcl = -0.18,
      new = TRUE
    )
    plot(
      leading_edge_y_net_km ~ timestamp,
      data = timeseries,
      type = "n",
      xlim = tm_range,
      ylim = edge_ylim,
      xaxt = "n",
      yaxt = "n",
      xlab = "",
      ylab = ""
    )
    draw_inset_backdrop()
    draw_edge_ribbon(
      timeseries$timestamp,
      timeseries$leading_edge_y_net_km,
      timeseries$trailing_edge_y_net_km,
      expand_col   = expand_fill,
      contract_col = contract_fill
    )
    graphics::lines(
      leading_edge_y_net_km ~ timestamp,
      data = timeseries,
      col  = lead_col,
      lty  = 1,
      lwd  = 1.6
    )
    graphics::lines(
      trailing_edge_y_net_km ~ timestamp,
      data = timeseries,
      col  = trail_col,
      lty  = 2,
      lwd  = 1.4
    )
    graphics::axis(
      2,
      at       = edge_ticks,
      las      = 1,
      cex.axis = 0.64,
      mgp      = c(1.3, 0.25, 0),
      gap.axis = 0.15
    )
    graphics::mtext("Latitude\nShift (km)", side = 2, line = 1.28, cex = 0.65, xpd = NA)
    graphics::box()
    
    usr     <- graphics::par("usr")
    leg_y1a <- usr[4] + 0.135 * diff(usr[3:4]) / graphics::par("pin")[2]
    graphics::legend(
      x         = mean(usr[1:2]),
      y         = leg_y1a,
      xjust     = 0.5,
      yjust     = 0.5,
      legend    = c("Leading", "Trailing", "Expansion", "Contraction"),
      ncol      = 2,
      col       = c(lead_col, trail_col, expand_border, contract_border),
      lty       = c(1, 2, NA, NA),
      lwd       = c(1.6, 1.4, 0.8, 0.8),
      pch       = c(NA, NA, 22, 22),
      pt.bg     = c(NA, NA, expand_fill, contract_fill),
      pt.cex    = c(NA, NA, 0.95, 0.95),
      pt.lwd    = 0.8,
      seg.len   = 1.4,
      x.intersp = 0.45,
      y.intersp = 0.88,
      bty       = "o",
      bg        = grDevices::adjustcolor("white", alpha.f = 0.90),
      box.col   = NA,
      cex       = 0.62,
      xpd       = NA
    )
    
    # Inset 1B (Bottom Strip): Longitudinal (E-W) shifts
    graphics::par(
      fig = fig_1b,
      mai = mai_1b,
      mgp = c(1.3, 0.20, 0),
      tcl = -0.18,
      new = TRUE
    )
    plot(
      leading_edge_x_net_km ~ timestamp,
      data     = timeseries,
      type     = "n",
      xlim     = tm_range,
      ylim     = edge_ylim,
      yaxt     = "n",
      cex.axis = 0.64,
      xlab     = "",
      ylab     = ""
    )
    draw_inset_backdrop()
    draw_edge_ribbon(
      timeseries$timestamp,
      timeseries$leading_edge_x_net_km,
      timeseries$trailing_edge_x_net_km,
      expand_col   = expand_fill,
      contract_col = contract_fill
    )
    graphics::lines(
      leading_edge_x_net_km ~ timestamp,
      data = timeseries,
      col  = lead_col,
      lty  = 1,
      lwd  = 1.6
    )
    graphics::lines(
      trailing_edge_x_net_km ~ timestamp,
      data = timeseries,
      col  = trail_col,
      lty  = 2,
      lwd  = 1.4
    )
    graphics::axis(
      2,
      at       = edge_ticks,
      las      = 1,
      cex.axis = 0.64,
      mgp      = c(1.3, 0.25, 0),
      gap.axis = 0.15
    )
    graphics::mtext("Longitude\nShift (km)", side = 2, line = 1.28, cex = 0.65, xpd = NA)
    graphics::box()
    
    # ==========================================
    # MAP 2 (Right Half: Range KDE + Area % Change Inset)
    # ==========================================
    graphics::par(
      fig = c(0.5, 1, 0, 1),
      mar = c(3.5, 4.5, 1.5, 1),
      mgp = c(2.5, 0.75, 0),
      new = TRUE
    )
    
    terra::contour(
      bathymetry,
      filled   = FALSE,
      levels   = c(-1000, -100, -50),
      cex.axis = 1.2,
      cex.lab  = 1.25,
      xlab     = expression("Longitude (" * degree * ")"),
      ylab     = expression("Latitude (" * degree * ")"),
      xaxs     = "i",
      yaxs     = "i",
      asp      = NA
    )
    terra::polys(coastline, col = "grey25")
    
    for (x in seq_along(avg_range_polys)) {
      terra::polys(
        avg_range_polys[x],
        border = scales::alpha(poly_pals$range[x], 0.5),
        lwd    = 3,
        col    = scales::alpha(poly_pals$core[x], 0.1)
      )
    }
    
    graphics::points(
      centroid_y ~ centroid_x,
      data = avg_metrics,
      pch  = 21,
      bg   = scales::alpha(poly_pals$core, 0.75),
      col  = "black",
      cex  = 2
    )
    
    terra::add_legend(
      x       = -77.5,
      y       = 44.5,
      fill    = poly_pals$core,
      legend  = avg_metrics$timestep,
      cex     = 1,
      bty     = "o",
      bg      = "white",
      box.col = "black"
    )
    
    # --- INSET 2: Core & Range Percent Area Change (bottom-right corner) ---
    area_vals  <- c(timeseries$area_core_net_pct_change, timeseries$area_all_net_pct_change)
    area_range <- range(area_vals, na.rm = TRUE)
    area_pad   <- diff(area_range) * 0.10
    if (area_pad == 0) area_pad <- 1
    area_ylim  <- c(area_range[1] - area_pad, area_range[2] + area_pad)
    area_ticks <- pretty(area_range, n = 4)
    
    core_col  <- "#111111"
    range_col <- "#1f5a8a"
    
    graphics::par(
      fig = fig_2,
      mai = mai_2,
      mgp = c(1.3, 0.20, 0),
      tcl = -0.18,
      new = TRUE
    )
    plot(
      area_core_net_pct_change ~ timestamp,
      data     = timeseries,
      type     = "n",
      xlim     = tm_range,
      ylim     = area_ylim,
      yaxt     = "n",
      cex.axis = 0.64,
      xlab     = "",
      ylab     = ""
    )
    draw_inset_backdrop()
    graphics::lines(
      area_core_net_pct_change ~ timestamp,
      data = timeseries,
      col  = core_col,
      lty  = 1,
      lwd  = 1.6
    )
    graphics::lines(
      area_all_net_pct_change ~ timestamp,
      data = timeseries,
      col  = range_col,
      lty  = 2,
      lwd  = 1.4
    )
    graphics::axis(
      2,
      at       = area_ticks,
      las      = 1,
      cex.axis = 0.64,
      mgp      = c(1.3, 0.25, 0),
      gap.axis = 0.15
    )
    graphics::mtext("Area Change (%)", side = 2, line = 1.32, cex = 0.65, xpd = NA)
    graphics::box()
    
    usr    <- graphics::par("usr")
    leg_y2 <- usr[4] + 0.095 * diff(usr[3:4]) / graphics::par("pin")[2]
    graphics::legend(
      x         = mean(usr[1:2]),
      y         = leg_y2,
      xjust     = 0.5,
      yjust     = 0.5,
      legend    = c("Core", "Range"),
      col       = c(core_col, range_col),
      lty       = c(1, 2),
      lwd       = c(1.6, 1.4),
      seg.len   = 1.5,
      x.intersp = 0.45,
      horiz     = TRUE,
      bty       = "o",
      bg        = grDevices::adjustcolor("white", alpha.f = 0.90),
      box.col   = NA,
      cex       = 0.65,
      xpd       = NA
    )
  }
  
  grDevices::pdf(paste0(plot_name, ".pdf"), width = dev_w, height = dev_h)
  plot_shift()
  grDevices::dev.off()
  
  grDevices::png(
    paste0(plot_name, ".png"),
    width  = dev_w,
    height = dev_h,
    units  = "in",
    res    = 300
  )
  plot_shift()
  grDevices::dev.off()
}