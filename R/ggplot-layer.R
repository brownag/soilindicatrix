#' Tidy an indicatrix_field for ggplot2::geom_indicatrix()
#'
#' @param field An `"indicatrix_field"` object.
#' @param times Numeric vector of time slices to extract.
#' @param delta_from Optional reference time for computing `delta`.
#' @return A `data.frame` with columns `z`, `value`, `asym`, `shift`, `delta`,
#'   `slope`, `time`, and `var`.
#' @export
si_tidy <- function(field, times = field$times, delta_from = NULL) {
  if (!inherits(field, "indicatrix_field")) {
    stop("`field` must be an 'indicatrix_field' object.", call. = FALSE)
  }
  ref_col <- if (!is.null(delta_from)) {
    si_slice(field, delta_from)$depth_fn(field$z)
  } else NULL

  do.call(rbind, lapply(times, function(tk) {
    sl  <- si_slice(field, tk)
    val <- sl$depth_fn(field$z)
    data.frame(
      z     = field$z,
      value = val,
      asym  = sl$lateral_asym(field$z),
      shift = sl$lateral_shift(field$z),
      delta = if (!is.null(ref_col)) val - ref_col else NA_real_,
      slope = field$slope_deg,
      time  = tk,
      var   = field$var,
      stringsAsFactors = FALSE
    )
  }))
}

# Build a lightweight slice object from a single ggplot2 group data.frame
df_to_slice <- function(df) {
  ord <- order(df$y)
  z   <- df$y[ord]
  val <- df$x[ord]
  asy <- if ("asym"  %in% names(df)) df$asym[ord]  else rep(0, nrow(df))
  shf <- if ("shift" %in% names(df)) df$shift[ord] else rep(0, nrow(df))
  slp <- if ("slope" %in% names(df)) df$slope[1]   else 0
  list(
    depth_fn      = function(zq) stats::approx(z, val, xout = zq, rule = 2)$y,
    lateral_asym  = function(zq) stats::approx(z, asy, xout = zq, rule = 2)$y,
    lateral_shift = function(zq) stats::approx(z, shf, xout = zq, rule = 2)$y,
    slope_deg     = slp
  )
}

df_to_ref_slice <- function(df) {
  if (!("delta" %in% names(df)) || all(is.na(df$delta))) return(NULL)
  ord <- order(df$y)
  z   <- df$y[ord]
  ref <- pmax(0, df$x[ord] - df$delta[ord])
  asy <- if ("asym"  %in% names(df)) df$asym[ord] else rep(0, nrow(df))
  slp <- if ("slope" %in% names(df)) df$slope[1]  else 0
  list(
    depth_fn      = function(zq) stats::approx(z, ref, xout = zq, rule = 2)$y,
    lateral_asym  = function(zq) stats::approx(z, asy, xout = zq, rule = 2)$y,
    lateral_shift = function(zq) rep(0, length(zq)),
    slope_deg     = slp
  )
}

.geom_env <- new.env(parent = emptyenv())

get_geom_indicatrix <- function() {
  if (!is.null(.geom_env$GeomIndicatrix)) return(.geom_env$GeomIndicatrix)

  .geom_env$GeomIndicatrix <- ggplot2::ggproto(
    "GeomIndicatrix",
    ggplot2::Geom,
    required_aes = c("x", "y"),
    default_aes = ggplot2::aes(
      asym = 0, shift = 0, slope = 0, delta = NA_real_,
      colour = "#1A1A1A", fill = "#4E79A7",
      linewidth = 0.55, linetype = 1, alpha = 0.22
    ),
    extra_params = c(
      "na.rm", "fill_mode", "r_scale", "ring_depths",
      "yaw_deg", "pitch_deg", "projection", "show_axes",
      "show_slope", "show_spokes", "ghost_earlier"
    ),
    draw_key = ggplot2::draw_key_polygon,

    setup_params = function(data, params) {
      z_range <- range(data$y, na.rm = TRUE)
      asym_v  <- if ("asym" %in% names(data)) abs(data$asym) else 0
      max_x   <- max(data$x * (1 + asym_v), na.rm = TRUE)
      z_span  <- max(diff(z_range), 1)

      if (is.null(params$r_scale)) {
        params$r_scale <- (0.35 * z_span) / max(max_x, 1e-6)
      }
      if (is.null(params$ring_depths)) {
        params$ring_depths <- pretty(z_range, n = 5)
      }
      params$z_range          <- z_range
      params$global_scale_max <- max(max_x, 1e-3) * 1.05
      params$n_ticks          <- if (length(unique(data$PANEL)) > 1L) 2L else 3L

      split_key <- interaction(data$PANEL, data$group, drop = TRUE)
      all_meshes <- lapply(split(data, split_key), function(df) {
        si_mesh(
          slice       = df_to_slice(df),
          z_range     = params$z_range,
          ring_depths = params$ring_depths,
          r_scale     = params$r_scale,
          yaw_deg     = params$yaw_deg,
          pitch_deg   = params$pitch_deg,
          projection  = params$projection,
          n_z         = 32,
          n_phi       = 36,
          scale_max   = params$global_scale_max,
          n_ticks     = params$n_ticks
        )
      })
      params$global_bounds <- si_bounds(all_meshes)

      if ("delta" %in% names(data) && any(is.finite(data$delta))) {
        params$global_delta_lim <- max(abs(data$delta), na.rm = TRUE)
      } else {
        params$global_delta_lim <- NULL
      }
      params
    },

    draw_panel = function(
      data, panel_params, coord,
      fill_mode = "auto", r_scale = 100, ring_depths = NULL,
      z_range = c(0, 100), global_bounds = NULL, global_delta_lim = NULL,
      global_scale_max = NULL, n_ticks = 3L,
      yaw_deg = 0, pitch_deg = 18, projection = "oblique",
      show_axes = TRUE, show_slope = TRUE, show_spokes = TRUE,
      ghost_earlier = TRUE
    ) {
      groups <- split(data, data$group)
      n_g    <- length(groups)
      layers <- grid::gList()

      for (k in seq_len(n_g)) {
        df      <- groups[[k]]
        is_last <- (k == n_g)
        sl      <- df_to_slice(df)
        ref_sl  <- if (is_last) df_to_ref_slice(df) else NULL

        mode_k <- if (!is_last && ghost_earlier) {
          "none"
        } else if (fill_mode == "auto") {
          if (!is.null(ref_sl)) "delta" else "flat"
        } else {
          fill_mode
        }

        mesh <- si_mesh(
          slice       = sl,
          ref_slice   = ref_sl,
          z_range     = z_range,
          ring_depths = ring_depths,
          r_scale     = r_scale,
          yaw_deg     = yaw_deg,
          pitch_deg   = pitch_deg,
          projection  = projection,
          scale_max   = global_scale_max,
          n_ticks     = n_ticks
        )

        col_k <- if (!is_last && ghost_earlier) {
          grDevices::adjustcolor(df$colour[1], alpha.f = 0.35)
        } else {
          df$colour[1]
        }

        col_fn_k <- NULL
        if (mode_k == "delta") {
          ok <- is.finite(df$delta) & !is.na(df$fill)
          if (any(ok)) {
            d_vals <- df$delta[ok]
            f_cols <- df$fill[ok]
            ord    <- order(d_vals)
            d_ord  <- d_vals[ord]
            f_ord  <- f_cols[ord]
            keep   <- !duplicated(d_ord)
            u_d    <- d_ord[keep]
            u_f    <- f_ord[keep]
            if (length(u_d) >= 2L && length(unique(u_f)) > 1L) {
              ramp  <- grDevices::colorRamp(u_f)
              u_pos <- seq(0, 1, length.out = length(u_d))
              col_fn_k <- function(x) {
                u   <- stats::approx(u_d, u_pos, xout = x, rule = 2)$y
                u   <- pmin(1, pmax(0, u))
                out <- rep("transparent", length(x))
                fin <- is.finite(u)
                if (any(fin)) {
                  rgb_mat <- ramp(u[fin])
                  cols <- grDevices::rgb(
                    rgb_mat[, 1], rgb_mat[, 2], rgb_mat[, 3],
                    maxColorValue = 255
                  )
                  out[fin] <- grDevices::adjustcolor(cols, alpha.f = 0.85)
                }
                out
              }
            } else if (!identical(u_f[1], "#4E79A7")) {
              const_col <- grDevices::adjustcolor(u_f[1], alpha.f = 0.85)
              col_fn_k <- function(x) rep(const_col, length(x))
            }
          }
        }

        layers[[paste0("grp_", k)]] <- indicatrixGrob(
          mesh         = mesh,
          fill_mode    = mode_k,
          flat_fill    = grDevices::adjustcolor(df$fill[1], alpha.f = df$alpha[1]),
          delta_lim    = global_delta_lim,
          delta_col_fn = col_fn_k,
          col          = col_k,
          lwd          = df$linewidth[1] * 2,
          lty_sil      = if (!is_last && ghost_earlier) "dashed" else df$linetype[1],
          show_rings   = is_last || !ghost_earlier,
          show_spokes  = show_spokes && is_last,
          show_axes    = show_axes && is_last,
          show_slope   = show_slope && show_axes && is_last,
          wrap_vp      = FALSE
        )
      }

      vp_outer <- grid::viewport(layout = grid::grid.layout(
        1, 1,
        widths  = diff(global_bounds$xlim),
        heights = diff(global_bounds$ylim),
        respect = TRUE
      ))
      vp_data <- grid::viewport(
        layout.pos.row = 1, layout.pos.col = 1,
        xscale = global_bounds$xlim, yscale = global_bounds$ylim
      )
      grid::gTree(children = layers, vp = grid::vpStack(vp_outer, vp_data))
    }
  )
  .geom_env$GeomIndicatrix
}

#' ggplot2 geometry for 3D soil indicatrix diagrams
#'
#' Maps soil property magnitude to `x` and soil depth to `y`, with optional
#' aesthetics `asym`, `shift`, `slope`, and `delta`. Automatically locks global
#' radius scale, coordinate bounds, and diverging delta limits across all facets.
#'
#' @param mapping Set of aesthetic mappings created by `ggplot2::aes()`.
#' @param data The data to be displayed in this layer.
#' @param fill_mode One of `"auto"`, `"flat"`, `"delta"`, or `"none"`.
#' @param r_scale Optional fixed visual radius scaling factor.
#' @param ring_depths Optional numeric vector of cross-section ring depths.
#' @param yaw_deg Camera yaw in degrees.
#' @param pitch_deg Camera pitch in degrees.
#' @param projection `"oblique"` or `"orthographic"`.
#' @param show_axes Logical; draw Z-axis and sloped scale bar?
#' @param show_slope Logical; draw the slope-angle construction?
#' @param show_spokes Logical; draw radial spokes on top surface cap?
#' @param ghost_earlier Logical; when multiple groups share a panel, draw earlier
#'   groups as ghosted dashed wireframes beneath the final group?
#' @param show.legend Logical; include this layer in legends? Defaults to `NA`
#'   (automatic legend when `fill` is mapped).
#' @param inherit.aes Logical; inherit default aesthetics from `ggplot()`?
#' @param ... Additional parameters passed to `ggplot2::layer()`.
#' @export
geom_indicatrix <- function(
  mapping = NULL,
  data = NULL,
  fill_mode = c("auto", "flat", "delta", "none"),
  r_scale = NULL,
  ring_depths = NULL,
  yaw_deg = 0,
  pitch_deg = 18,
  projection = c("oblique", "orthographic"),
  show_axes = TRUE,
  show_spokes = TRUE,
  ghost_earlier = TRUE,
  show.legend = NA,
  inherit.aes = TRUE,
  ...,
  show_slope = TRUE
) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is required for `geom_indicatrix()`.", call. = FALSE)
  }
  fill_mode  <- match.arg(fill_mode)
  projection <- match.arg(projection)

  ggplot2::layer(
    geom        = get_geom_indicatrix(),
    mapping     = mapping,
    data        = data,
    stat        = "identity",
    position    = "identity",
    show.legend = show.legend,
    inherit.aes = inherit.aes,
    params      = list(
      fill_mode     = fill_mode,
      r_scale       = r_scale,
      ring_depths   = ring_depths,
      yaw_deg       = yaw_deg,
      pitch_deg     = pitch_deg,
      projection    = projection,
      show_axes     = show_axes,
      show_slope    = show_slope,
      show_spokes   = show_spokes,
      ghost_earlier = ghost_earlier,
      ...
    )
  )
}

#' Diverging continuous fill scale for soil indicatrix delta-flux maps
#'
#' Maps negative, zero, and positive property changes (`delta`) to a symmetric
#' diverging palette centered at `0`.
#'
#' @param name Legend title. Defaults to `"\u0394"`.
#' @param palette Character vector of three colors `(low, mid, high)`. Defaults
#'   to `si_diverging_palette()`.
#' @param limits Optional length-2 numeric vector of scale limits, or a
#'   function. When `NULL` (default), limits are made symmetric around `0`.
#' @param ... Additional arguments passed to [ggplot2::scale_fill_gradient2()].
#' @return A `ggplot2` continuous fill scale (`ScaleContinuous`).
#' @export
scale_fill_indicatrix <- function(
  name = "\u0394",
  palette = si_diverging_palette(),
  limits = NULL,
  ...
) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is required for `scale_fill_indicatrix()`.", call. = FALSE)
  }
  if (is.null(limits)) {
    limits <- function(x) {
      m <- max(abs(x), na.rm = TRUE)
      if (!is.finite(m) || m < 1e-12) m <- 1
      c(-m, m)
    }
  }
  ggplot2::scale_fill_gradient2(
    low      = palette[1],
    mid      = palette[2],
    high     = palette[3],
    midpoint = 0,
    name     = name,
    limits   = limits,
    ...
  )
}

#' Clean ggplot2 theme for 3D soil indicatrix panels
#'
#' @param base_size Base font size in points.
#' @return A `ggplot2` theme object.
#' @export
theme_indicatrix <- function(base_size = 11) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is required for `theme_indicatrix()`.", call. = FALSE)
  }
  ggplot2::theme_void(base_size = base_size) +
    ggplot2::theme(
      strip.text        = ggplot2::element_text(face = "bold", margin = ggplot2::margin(b = 6)),
      plot.title        = ggplot2::element_text(face = "bold", hjust = 0.5),
      panel.spacing     = grid::unit(0.8, "lines"),
      plot.margin       = ggplot2::margin(8, 8, 8, 8),
      legend.position   = "bottom",
      legend.key.height = grid::unit(0.45, "cm"),
      legend.key.width  = grid::unit(1.4, "cm"),
      legend.title      = ggplot2::element_text(size = ggplot2::rel(0.85), vjust = 0.8),
      legend.text       = ggplot2::element_text(size = ggplot2::rel(0.75))
    )
}

# Registered dynamically in .onLoad() when ggplot2 is loaded
autoplot.indicatrix_field <- function(
  object,
  times = object$times,
  mode = c("facet", "overlay"),
  delta_from = NULL,
  ...
) {
  mode <- match.arg(mode)
  df <- si_tidy(object, times = times, delta_from = delta_from)
  df$time_label <- factor(
    paste0("t = ", df$time),
    levels = paste0("t = ", unique(df$time))
  )

  mapping <- if (!is.null(delta_from)) {
    ggplot2::aes(
      x = value, y = z, asym = asym, shift = shift,
      slope = slope, delta = delta, fill = delta, group = time
    )
  } else {
    ggplot2::aes(
      x = value, y = z, asym = asym, shift = shift,
      slope = slope, delta = delta, group = time
    )
  }

  p <- ggplot2::ggplot(df, mapping) +
    geom_indicatrix(...) +
    theme_indicatrix() +
    ggplot2::labs(title = object$var)

  if (!is.null(delta_from)) {
    p <- p + scale_fill_indicatrix(name = paste0("\u0394 ", object$var))
  }

  if (mode == "facet" && length(unique(df$time)) > 1L) {
    p <- p + ggplot2::facet_wrap(~ time_label)
  }
  p
}
