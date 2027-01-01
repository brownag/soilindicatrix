# Shared error for flux arrows requested on a field without stored flux
stop_no_lateral_flux <- function() {
  stop(
    paste(
      "The field has no lateral flux.",
      "Use `si_lateral()` with `si_evolve()` to store it."
    ),
    call. = FALSE
  )
}

# Shared field-wide flux scale for overlay and chronosequence panels
field_flux_max <- function(field, show_flux) {
  if (!isTRUE(show_flux)) return(NULL)
  if (is.null(field$lateral_flux)) stop_no_lateral_flux()
  si_flux_scale_max(field$lateral_flux)
}

# Compact horizontal diverging colorbar grob
si_colorbar_grob <- function(
  lim,
  palette = si_diverging_palette(),
  alpha = 0.85,
  title = NULL,
  col = "#1A1A1A",
  cex = 0.68,
  width = grid::unit(0.45, "npc"),
  name = "colorbar",
  col_fn = NULL
) {
  if (!is.finite(lim) || lim < 1e-12) lim <- 1
  brks <- si_delta_breaks(lim, n = 5L)
  labs <- vapply(brks, function(v) {
    if (abs(v) < 1e-12) {
      "0"
    } else {
      s <- format(signif(v, 3), trim = TRUE)
      if (v > 0 && !startsWith(s, "+")) paste0("+", s) else s
    }
  }, character(1))

  n_cols  <- 128L
  u       <- seq(0, 1, length.out = n_cols)
  cols    <- if (!is.null(col_fn)) {
    col_fn(seq(-lim, lim, length.out = n_cols))
  } else {
    rgb_mat <- grDevices::colorRamp(palette)(u)
    grDevices::rgb(
      rgb_mat[, 1], rgb_mat[, 2], rgb_mat[, 3],
      alpha = alpha * 255, maxColorValue = 255
    )
  }
  mat <- matrix(cols, nrow = 1L, ncol = n_cols)

  has_title <- !is.null(title) && nzchar(title)
  bar_y <- if (has_title) grid::unit(7.0, "mm") else grid::unit(8.5, "mm")
  bar_h <- if (has_title) grid::unit(3.6, "mm") else grid::unit(4.0, "mm")
  tick_y0 <- bar_y - 0.5 * bar_h
  tick_y1 <- tick_y0 - grid::unit(1.1, "mm")
  lab_y   <- tick_y1 - grid::unit(0.7, "mm")
  xs      <- grid::unit(seq(0, 1, length.out = length(brks)), "npc")

  kids <- grid::gList()
  if (has_title) {
    kids$title <- grid::textGrob(
      label = title,
      x = grid::unit(0.5, "npc"),
      y = grid::unit(1, "npc") - grid::unit(1.2, "mm"),
      just = "top",
      gp = grid::gpar(cex = cex, fontface = "bold", col = col)
    )
  }
  kids$gradient <- grid::rasterGrob(
    image = mat,
    x = grid::unit(0.5, "npc"),
    y = bar_y,
    width = grid::unit(1, "npc"),
    height = bar_h,
    interpolate = TRUE
  )
  kids$border <- grid::rectGrob(
    x = grid::unit(0.5, "npc"),
    y = bar_y,
    width = grid::unit(1, "npc"),
    height = bar_h,
    gp = grid::gpar(fill = NA, col = col, lwd = 0.7)
  )
  kids$ticks <- grid::segmentsGrob(
    x0 = xs, x1 = xs, y0 = tick_y0, y1 = tick_y1,
    gp = grid::gpar(col = col, lwd = 0.7)
  )
  kids$labels <- grid::textGrob(
    label = labs,
    x = xs,
    y = lab_y,
    just = "top",
    gp = grid::gpar(cex = cex * 0.9, col = col)
  )

  vp_bar <- grid::viewport(
    x = 0.5, y = 0.5,
    width = width, height = grid::unit(1, "npc")
  )
  grid::gTree(children = kids, vp = vp_bar, name = name, cl = "indicatrix_colorbar")
}

#' Create a grid grob for a 3D soil indicatrix
#'
#' @param mesh An `"indicatrix_mesh"` produced by [si_mesh()].
#' @param fill_mode One of `"flat"` (translucent silhouette fill), `"delta"`
#'   (diverging 3D quad mesh mapped to `mesh$quads$val`), or `"none"`.
#' @param flat_fill Fill color used when `fill_mode == "flat"`.
#' @param delta_lim Optional symmetric scalar limit for diverging delta shading.
#' @param delta_alpha Opacity for delta-flux surface quads.
#' @param delta_col_fn Optional color-mapping function taking `mesh$quads$val`
#'   and returning a vector of hex colors (used e.g. by `ggplot2` scale
#'   overrides). If `NULL`, uses the built-in diverging palette.
#' @param show_legend Logical; draw a compact horizontal delta-flux colorbar
#'   below the plot when `wrap_vp = TRUE` and `fill_mode == "delta"`?
#' @param legend_title Optional title for the delta-flux colorbar. Defaults to
#'   `paste0("\u0394 ", mesh$var)` when `mesh$var` is available.
#' @param col Line and label color.
#' @param lwd Base line width.
#' @param lty_sil Silhouette wall line type.
#' @param hz_col Color for empirical horizon boundary collars (`mesh$hz_rings`).
#' @param show_rings Logical; draw depth cross-section rings?
#' @param show_spokes Logical; draw dashed radial spokes on the top surface cap?
#' @param show_axes Logical; draw vertical Z-axis, depth labels, and tilted scale
#'   bar?
#' @param show_slope Logical; draw the slope-angle construction (dashed
#'   horizontal and angle arc, Jenny 1941, Fig. 7)? Defaults to `show_axes`.
#' @param show_flux Logical; draw surface lateral flux arrows? Arrow length is
#'   relative to `flux_max`; rates below 15% of `flux_max` get no arrow. The
#'   flux is diagnostic. Requires a field evolved with [si_lateral()] and
#'   [si_evolve()].
#' @param flux_col Color for surface lateral flux arrows.
#' @param bounds Optional precomputed bounds from [si_bounds()].
#' @param wrap_vp Logical; wrap children in an aspect-preserving viewport? Set
#'   `FALSE` when stacking multiple layers inside a shared parent viewport.
#' @param name Optional grob name.
#' @return A `grid::gTree` of class `"indicatrix"` (or `"indicatrix_layer"` when
#'   `wrap_vp = FALSE`).
#' @export
indicatrixGrob <- function(
  mesh,
  fill_mode = c("flat", "delta", "none"),
  flat_fill = grDevices::adjustcolor("#4E79A7", alpha.f = 0.18),
  delta_lim = NULL,
  delta_alpha = 0.85,
  delta_col_fn = NULL,
  show_legend = TRUE,
  legend_title = NULL,
  col = "#1A1A1A",
  lwd = 1.1,
  lty_sil = "solid",
  hz_col = "#D95F02",
  show_rings = TRUE,
  show_spokes = TRUE,
  show_axes = TRUE,
  show_slope = show_axes,
  show_flux = FALSE,
  flux_col = "#7A1F5C",
  bounds = NULL,
  wrap_vp = TRUE,
  name = NULL
) {
  fill_mode <- match.arg(fill_mode)
  if (isTRUE(show_flux) && is.null(mesh$flux_arrows)) {
    stop_no_lateral_flux()
  }
  kids <- grid::gList()

  if (fill_mode == "delta" && length(mesh$quads$val) > 0L) {
    q_cols <- if (!is.null(delta_col_fn)) {
      delta_col_fn(mesh$quads$val)
    } else {
      map_diverging_col(mesh$quads$val, lim = delta_lim, alpha = delta_alpha)
    }
    kids$surface_quads <- grid::polygonGrob(
      x = mesh$quads$x, y = mesh$quads$y, id = mesh$quads$id,
      default.units = "native",
      gp = grid::gpar(fill = q_cols, col = q_cols, lwd = 0.25)
    )
  } else if (fill_mode == "flat" && !is.na(flat_fill)) {
    top <- mesh$top_ring
    kids$body_fill <- grid::polygonGrob(
      x = c(mesh$sil_left[, 1], rev(mesh$sil_right[, 1]), top$u[rev(top$back_idx)]),
      y = c(mesh$sil_left[, 2], rev(mesh$sil_right[, 2]), top$v[rev(top$back_idx)]),
      default.units = "native",
      gp = grid::gpar(fill = flat_fill, col = NA)
    )
  }

  if (show_rings) {
    for (i in seq_along(mesh$rings)) {
      rg     <- mesh$rings[[i]]
      is_top <- abs(rg$z - mesh$z_range[1]) < 1e-6
      kids[[paste0("ring_back_", i)]] <- grid::linesGrob(
        rg$u[rg$back_idx], rg$v[rg$back_idx],
        default.units = "native",
        gp = grid::gpar(col = col, lwd = lwd * 0.75,
                        lty = if (is_top) "solid" else "dashed")
      )
    }
  }

  if (show_spokes && !is.null(mesh$top_ring)) {
    top     <- mesh$top_ring
    n_p     <- length(top$u)
    sp_idx  <- round(seq(1, n_p, length.out = 9L))[1:4]
    opp_idx <- ((sp_idx - 1L + floor(n_p / 2)) %% n_p) + 1L
    kids$top_spokes <- grid::segmentsGrob(
      top$u[sp_idx], top$v[sp_idx], top$u[opp_idx], top$v[opp_idx],
      default.units = "native",
      gp = grid::gpar(col = col, lwd = lwd * 0.65, lty = "dashed")
    )
  }

  if (show_axes) {
    kids$z_axis <- grid::linesGrob(
      mesh$z_axis$u, mesh$z_axis$v,
      default.units = "native",
      gp = grid::gpar(col = col, lwd = lwd * 0.8, lty = "longdash")
    )
    z_vals <- vapply(mesh$rings, `[[`, numeric(1), "z")
    z_pts  <- mesh$project_pts(rep(0, length(z_vals)), rep(0, length(z_vals)), -z_vals)
    kids$z_labels <- grid::textGrob(
      label = format(z_vals, trim = TRUE),
      x = grid::unit(z_pts$u, "native") + grid::unit(2.5, "mm"),
      y = grid::unit(z_pts$v, "native"),
      just = "left",
      gp = grid::gpar(cex = 0.72, col = col)
    )

    sb <- mesh$scale_bar
    kids$scale_line <- grid::linesGrob(
      sb$u, sb$v,
      default.units = "native",
      gp = grid::gpar(col = col, lwd = lwd * 0.9)
    )
    kids$scale_ticks <- grid::textGrob(
      label = sprintf("%.2f", abs(mesh$scale_vals)),
      x = grid::unit(sb$u, "native"),
      y = grid::unit(sb$v, "native") - grid::unit(3.2, "mm"),
      rot = mesh$beta * 180 / pi,
      gp = grid::gpar(cex = 0.65, col = col)
    )
  }

  if (isTRUE(show_slope) && abs(mesh$beta) > 1e-6) {
    i0 <- which(mesh$scale_vals == 0)[1L]
    v_u <- mesh$scale_bar$u[i0]
    v_v <- mesh$scale_bar$v[i0]

    L     <- max(mesh$scale_vals) * mesh$r_scale * cos(mesh$beta)
    h_off <- mesh$project_pts(c(0, -L), c(0, 0), c(0, 0))
    h_u   <- v_u + h_off$u
    h_v   <- v_v + h_off$v
    kids$slope_horizontal <- grid::linesGrob(
      h_u, h_v,
      default.units = "native",
      name = "slope_horizontal",
      gp = grid::gpar(col = col, lwd = lwd * 0.8, lty = "dashed")
    )

    r_arc <- 0.55 * L
    th    <- seq(0, mesh$beta, length.out = 24L)
    a_off <- mesh$project_pts(
      -r_arc * cos(th), rep(0, length(th)), -r_arc * sin(th)
    )
    a_u <- v_u + a_off$u
    a_v <- v_v + a_off$v
    kids$slope_arc <- grid::linesGrob(
      a_u, a_v,
      default.units = "native",
      name = "slope_arc",
      arrow = grid::arrow(
        type = "closed", length = grid::unit(1.6, "mm"), ends = "last"
      ),
      gp = grid::gpar(col = col, lwd = lwd * 0.8)
    )

    beta_deg <- round(mesh$beta * 180 / pi, 1)
    end_left <- h_u[2L] < v_u
    kids$slope_label <- grid::textGrob(
      label = sprintf("%g\u00b0", beta_deg),
      x = grid::unit(h_u[2L], "native") +
        grid::unit(if (end_left) -1.2 else 1.2, "mm"),
      y = grid::unit(h_v[2L], "native"),
      just = if (end_left) "right" else "left",
      name = "slope_label",
      gp = grid::gpar(cex = 0.72, col = col)
    )
  }

  kids$sil_left <- grid::linesGrob(
    mesh$sil_left[, 1], mesh$sil_left[, 2],
    default.units = "native",
    gp = grid::gpar(col = col, lwd = lwd, lty = lty_sil)
  )
  kids$sil_right <- grid::linesGrob(
    mesh$sil_right[, 1], mesh$sil_right[, 2],
    default.units = "native",
    gp = grid::gpar(col = col, lwd = lwd, lty = lty_sil)
  )

  if (show_rings) {
    for (i in seq_along(mesh$rings)) {
      rg <- mesh$rings[[i]]
      kids[[paste0("ring_front_", i)]] <- grid::linesGrob(
        rg$u[rg$front_idx], rg$v[rg$front_idx],
        default.units = "native",
        gp = grid::gpar(col = col, lwd = lwd)
      )
    }
  }

  for (i in seq_along(mesh$hz_rings)) {
    rg <- mesh$hz_rings[[i]]
    kids[[paste0("hz_front_", i)]] <- grid::linesGrob(
      rg$u[rg$front_idx], rg$v[rg$front_idx],
      default.units = "native",
      gp = grid::gpar(col = hz_col, lwd = lwd * 1.4)
    )
  }

  if (isTRUE(show_flux) && length(mesh$flux_arrows$u0) > 0L) {
    fa <- mesh$flux_arrows
    kids$flux_arrows <- grid::segmentsGrob(
      x0 = fa$u0, y0 = fa$v0, x1 = fa$u1, y1 = fa$v1,
      default.units = "native",
      name = "flux_arrows",
      arrow = grid::arrow(
        type = "closed", length = grid::unit(1.5, "mm"), ends = "last"
      ),
      gp = grid::gpar(col = flux_col, lwd = lwd * 1.2)
    )
  }

  if (!wrap_vp) {
    return(grid::gTree(children = kids, name = name, cl = "indicatrix_layer"))
  }

  b <- if (is.null(bounds)) si_bounds(mesh) else bounds
  vp_aspect <- grid::viewport(layout = grid::grid.layout(
    1, 1, widths = diff(b$xlim), heights = diff(b$ylim), respect = TRUE
  ))
  vp_data <- grid::viewport(
    layout.pos.row = 1, layout.pos.col = 1,
    xscale = b$xlim, yscale = b$ylim
  )

  has_cbar <- fill_mode == "delta" && isTRUE(show_legend) && length(mesh$quads$val) > 0L
  if (!has_cbar) {
    return(grid::gTree(
      children = kids,
      vp = grid::vpStack(vp_aspect, vp_data),
      name = name,
      cl = "indicatrix"
    ))
  }

  eff_lim <- if (is.null(delta_lim)) max(abs(mesh$quads$val), na.rm = TRUE) else delta_lim
  ttl <- if (!is.null(legend_title)) {
    legend_title
  } else if (!is.null(mesh$var)) {
    paste0("\u0394 ", mesh$var)
  } else {
    "\u0394"
  }

  plot_grob <- grid::gTree(
    children = kids,
    vp = grid::vpStack(
      grid::viewport(layout.pos.row = 1, layout.pos.col = 1),
      vp_aspect,
      vp_data
    ),
    cl = "indicatrix_plot"
  )
  cbar_grob <- si_colorbar_grob(
    lim = eff_lim, alpha = delta_alpha, title = ttl, col = col,
    col_fn = delta_col_fn
  )
  cbar_grob$vp <- grid::vpStack(
    grid::viewport(layout.pos.row = 2, layout.pos.col = 1),
    cbar_grob$vp
  )

  vp_page <- grid::viewport(layout = grid::grid.layout(
    2L, 1L,
    heights = grid::unit.c(grid::unit(1, "null"), grid::unit(14, "mm"))
  ))
  grid::gTree(
    children = grid::gList(plot = plot_grob, colorbar = cbar_grob),
    vp = vp_page,
    name = name,
    cl = "indicatrix"
  )
}

#' Draw a single 3D soil indicatrix
#'
#' @inheritParams indicatrixGrob
#' @param ... Additional arguments passed to [indicatrixGrob()].
#' @param newpage Logical; start a new graphics page?
#' @export
si_plot <- function(mesh, ..., newpage = TRUE) {
  g <- indicatrixGrob(mesh, ...)
  if (newpage) grid::grid.newpage()
  grid::grid.draw(g)
  invisible(g)
}

#' Create a nested ghosted-shell temporal overlay grob
#'
#' Renders earlier time slices as translucent dashed wireframes beneath an
#' active final shell (optionally shaded by 3D delta-flux relative to
#' `delta_from`).
#'
#' @param field An `"indicatrix_field"` object.
#' @param times Numeric vector of ordered time slices to overlay.
#' @param delta_from Optional reference time for diverging delta-flux shading.
#' @param z_range Depth range `c(z_min, z_max)`.
#' @param ring_depths Depths of cross-section rings.
#' @param r_scale Optional visual radius scaling factor (auto-locked across
#'   `times` if `NULL`).
#' @param yaw_deg Camera yaw in degrees.
#' @param pitch_deg Camera pitch in degrees.
#' @param projection `"oblique"` or `"orthographic"`.
#' @param show_slope Logical; draw the slope-angle construction on the active
#'   shell?
#' @param show_flux Logical; draw surface lateral flux arrows on the active
#'   shell? Arrow length is relative to the field's maximum absolute flux;
#'   rates below 15% of that maximum get no arrow. The flux is diagnostic.
#'   Requires a field evolved with [si_lateral()] and [si_evolve()].
#' @param show_legend Logical; draw a compact horizontal delta-flux colorbar
#'   below the plot when `delta_from` is non-`NULL`?
#' @param legend_title Optional title for the delta-flux colorbar.
#' @param name Optional grob name.
#' @return A `grid::gTree` of class `"indicatrix_overlay"`.
#' @export
si_overlay_grob <- function(
  field,
  times = field$times,
  delta_from = times[1],
  z_range = range(field$z),
  ring_depths = pretty(z_range, n = 5),
  r_scale = NULL,
  yaw_deg = 0,
  pitch_deg = 18,
  projection = c("oblique", "orthographic"),
  show_legend = TRUE,
  legend_title = NULL,
  name = NULL,
  show_slope = TRUE,
  show_flux = FALSE
) {
  projection <- match.arg(projection)
  flux_max <- field_flux_max(field, show_flux)
  if (is.null(r_scale)) {
    max_c   <- max(field$C, na.rm = TRUE) * (1 + max(abs(field$asym), na.rm = TRUE))
    r_scale <- (0.35 * max(diff(z_range), 1)) / max(max_c, 1e-6)
  }

  ref_sl <- if (!is.null(delta_from)) si_slice(field, delta_from) else NULL
  n_t    <- length(times)

  meshes <- lapply(seq_len(n_t), function(k) {
    sl <- si_slice(field, times[k])
    si_mesh(
      slice       = sl,
      ref_slice   = if (k == n_t) ref_sl else NULL,
      z_range     = z_range,
      ring_depths = ring_depths,
      hz_depths   = field$hz_bounds,
      r_scale     = r_scale,
      yaw_deg     = yaw_deg,
      pitch_deg   = pitch_deg,
      projection  = projection,
      flux_max    = flux_max
    )
  })

  b <- si_bounds(meshes)
  vp_outer <- grid::viewport(layout = grid::grid.layout(
    1, 1, widths = diff(b$xlim), heights = diff(b$ylim), respect = TRUE
  ))
  vp_data <- grid::viewport(
    layout.pos.row = 1, layout.pos.col = 1,
    xscale = b$xlim, yscale = b$ylim
  )

  layers <- grid::gList()
  if (n_t > 1L) {
    alphas <- seq(0.28, 0.55, length.out = n_t - 1L)
    for (k in seq_len(n_t - 1L)) {
      layers[[paste0("ghost_", k)]] <- indicatrixGrob(
        meshes[[k]],
        fill_mode   = "none",
        col         = grDevices::adjustcolor("#444444", alpha.f = alphas[k]),
        lwd         = 0.85,
        lty_sil     = "dashed",
        show_rings  = FALSE,
        show_spokes = FALSE,
        show_axes   = FALSE,
        wrap_vp     = FALSE
      )
    }
  }

  dlim <- if (!is.null(ref_sl) && length(meshes[[n_t]]$quads$val) > 0L) {
    max(abs(meshes[[n_t]]$quads$val), na.rm = TRUE)
  } else NULL

  layers$active <- indicatrixGrob(
    meshes[[n_t]],
    fill_mode   = if (!is.null(ref_sl)) "delta" else "flat",
    delta_lim   = dlim,
    col         = "#1A1A1A",
    lwd         = 1.25,
    show_rings  = TRUE,
    show_spokes = TRUE,
    show_axes   = TRUE,
    show_slope  = show_slope,
    show_flux   = show_flux,
    wrap_vp     = FALSE
  )

  has_cbar <- !is.null(dlim) && isTRUE(show_legend)
  if (!has_cbar) {
    return(grid::gTree(
      children = layers,
      vp = grid::vpStack(vp_outer, vp_data),
      name = name,
      cl = "indicatrix_overlay"
    ))
  }

  ttl <- if (!is.null(legend_title)) {
    legend_title
  } else if (!is.null(field$var)) {
    paste0("\u0394 ", field$var)
  } else {
    "\u0394"
  }

  plot_grob <- grid::gTree(
    children = layers,
    vp = grid::vpStack(
      grid::viewport(layout.pos.row = 1, layout.pos.col = 1),
      vp_outer,
      vp_data
    ),
    cl = "indicatrix_overlay_plot"
  )
  cbar_grob <- si_colorbar_grob(lim = dlim, title = ttl)
  cbar_grob$vp <- grid::vpStack(
    grid::viewport(layout.pos.row = 2, layout.pos.col = 1),
    cbar_grob$vp
  )

  vp_page <- grid::viewport(layout = grid::grid.layout(
    2L, 1L,
    heights = grid::unit.c(grid::unit(1, "null"), grid::unit(14, "mm"))
  ))
  grid::gTree(
    children = grid::gList(plot = plot_grob, colorbar = cbar_grob),
    vp = vp_page,
    name = name,
    cl = "indicatrix_overlay"
  )
}

#' Draw a nested temporal overlay of soil indicatrices
#'
#' @inheritParams si_overlay_grob
#' @param ... Additional arguments passed to [si_overlay_grob()].
#' @param newpage Logical; start a new graphics page?
#' @export
si_overlay <- function(field, ..., newpage = TRUE) {
  g <- si_overlay_grob(field, ...)
  if (newpage) grid::grid.newpage()
  grid::grid.draw(g)
  invisible(g)
}

#' Draw a multi-pane chronosequence with locked global scales in pure grid
#'
#' @param field An `"indicatrix_field"` object.
#' @param times Numeric vector of time slices to plot side-by-side.
#' @param delta_from Optional reference time for diverging delta-flux shading.
#' @param ncol Number of columns in the panel grid.
#' @param r_scale Optional fixed visual radius scaling factor.
#' @param yaw_deg Camera yaw in degrees.
#' @param pitch_deg Camera pitch in degrees.
#' @param projection `"oblique"` or `"orthographic"`.
#' @param show_slope Logical; draw the slope-angle construction on each panel?
#' @param show_flux Logical; draw surface lateral flux arrows on each panel?
#'   Arrow length is relative to one shared `flux_max` for the field; rates
#'   below 15% of that maximum get no arrow. The flux is diagnostic. Requires
#'   a field evolved with [si_lateral()] and [si_evolve()].
#' @param show_legend Logical; draw a shared horizontal delta-flux colorbar
#'   below the panels when `delta_from` is non-`NULL`?
#' @param legend_title Optional title for the delta-flux colorbar.
#' @param newpage Logical; start a new graphics page?
#' @return Invisibly returns the list of rendered panel grobs.
#' @export
si_chronosequence <- function(
  field,
  times = field$times,
  delta_from = NULL,
  ncol = min(length(times), 4L),
  r_scale = NULL,
  yaw_deg = 0,
  pitch_deg = 18,
  projection = c("oblique", "orthographic"),
  show_legend = TRUE,
  legend_title = NULL,
  newpage = TRUE,
  show_slope = TRUE,
  show_flux = FALSE
) {
  projection <- match.arg(projection)
  flux_max <- field_flux_max(field, show_flux)
  z_range    <- range(field$z)
  r_depths   <- pretty(z_range, n = 5)
  max_c      <- max(field$C, na.rm = TRUE) * (1 + max(abs(field$asym), na.rm = TRUE))
  if (is.null(r_scale)) {
    r_scale <- (0.35 * max(diff(z_range), 1)) / max(max_c, 1e-6)
  }
  scale_max <- max(max_c, 1e-3) * 1.05
  n_ticks   <- if (length(times) > 1L) 2L else 3L

  ref_sl <- if (!is.null(delta_from)) si_slice(field, delta_from) else NULL
  meshes <- lapply(times, function(tk) {
    si_mesh(
      slice       = si_slice(field, tk),
      ref_slice   = ref_sl,
      z_range     = z_range,
      ring_depths = r_depths,
      hz_depths   = field$hz_bounds,
      r_scale     = r_scale,
      yaw_deg     = yaw_deg,
      pitch_deg   = pitch_deg,
      projection  = projection,
      scale_max   = scale_max,
      n_ticks     = n_ticks,
      flux_max    = flux_max
    )
  })

  bounds <- si_bounds(meshes)
  dlim   <- if (!is.null(ref_sl)) {
    max(vapply(meshes, function(m) max(abs(m$quads$val), 0), numeric(1)))
  } else NULL

  n_t      <- length(times)
  nrow     <- ceiling(n_t / ncol)
  has_cbar <- !is.null(ref_sl) && isTRUE(show_legend)

  if (newpage) grid::grid.newpage()
  if (has_cbar) {
    lay <- grid::grid.layout(
      nrow + 1L, ncol,
      heights = grid::unit.c(
        rep(grid::unit(1, "null"), nrow),
        grid::unit(14, "mm")
      )
    )
  } else {
    lay <- grid::grid.layout(nrow, ncol)
  }
  grid::pushViewport(grid::viewport(layout = lay))

  grobs <- vector("list", n_t)
  for (i in seq_len(n_t)) {
    r <- ((i - 1L) %/% ncol) + 1L
    c <- ((i - 1L) %% ncol) + 1L
    grid::pushViewport(grid::viewport(layout.pos.row = r, layout.pos.col = c))
    grobs[[i]] <- indicatrixGrob(
      meshes[[i]],
      fill_mode   = if (!is.null(ref_sl)) "delta" else "flat",
      delta_lim   = dlim,
      show_legend = FALSE,
      show_slope  = show_slope,
      show_flux   = show_flux,
      bounds      = bounds
    )
    grid::grid.draw(grobs[[i]])
    grid::grid.text(
      sprintf("t = %g", times[i]),
      y = grid::unit(0.95, "npc"),
      gp = grid::gpar(fontface = "bold", cex = 0.95)
    )
    grid::popViewport()
  }

  if (has_cbar) {
    ttl <- if (!is.null(legend_title)) {
      legend_title
    } else if (!is.null(field$var)) {
      paste0("\u0394 ", field$var)
    } else {
      "\u0394"
    }
    grid::pushViewport(grid::viewport(
      layout.pos.row = nrow + 1L,
      layout.pos.col = seq_len(ncol)
    ))
    grid::grid.draw(si_colorbar_grob(lim = dlim, title = ttl))
    grid::popViewport()
  }

  grid::popViewport()
  invisible(grobs)
}
