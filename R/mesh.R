# Maximum finite absolute lateral flux, or 0 when none are finite
si_flux_scale_max <- function(flux) {
  vals <- abs(flux)
  vals <- vals[is.finite(vals)]
  if (length(vals)) max(vals) else 0
}

# Helper: contiguous index path around a closed azimuthal ring
ring_arc <- function(n, start, end) {
  if (start <= end) start:end else c(start:n, 1:end)
}

# Diverging palette for delta-flux: terracotta (depletion) -> cream -> teal (gain)
si_diverging_palette <- function() {
  c("#B85D3B", "#F5F2EB", "#2A7B88")
}

# Symmetric numeric breaks in [-lim, lim] always including -lim, 0, and lim
si_delta_breaks <- function(lim, n = 5L) {
  if (!is.finite(lim) || lim < 1e-12) lim <- 1
  n <- max(3L, as.integer(n))
  if (n %% 2L == 0L) n <- n + 1L
  seq(-lim, lim, length.out = n)
}

map_diverging_col <- function(x, lim = NULL, alpha = 0.88,
                              palette = si_diverging_palette()) {
  if (is.null(lim)) lim <- max(abs(x), na.rm = TRUE)
  if (!is.finite(lim) || lim < 1e-12) lim <- 1
  u <- pmin(1, pmax(0, 0.5 + 0.5 * (x / lim)))
  rgb_mat <- grDevices::colorRamp(palette)(u)
  grDevices::rgb(
    rgb_mat[, 1], rgb_mat[, 2], rgb_mat[, 3],
    alpha = alpha * 255, maxColorValue = 255
  )
}

#' Build a 3D projected indicatrix mesh
#'
#' Evaluates azimuthal cross-sections along depth, applies land-surface slope
#' tilt and directional lateral accumulation, projects to 2D via oblique or
#' orthographic projection, extracts screen-space silhouette walls, and builds a
#' back-face-culled, depth-sorted front quad mesh.
#'
#' @param slice A slice list returned by [si_slice()].
#' @param ref_slice Optional reference slice (e.g. \eqn{t_0}) used to compute 3D
#'   local change \eqn{\Delta r(z, \phi) = r(z, \phi) - r_{\mathrm{ref}}(z, \phi)}
#'   for delta-flux shading.
#' @param z_range Length-2 numeric vector `c(z_min, z_max)`.
#' @param ring_depths Numeric vector of depths at which cross-section rings are
#'   drawn.
#' @param hz_depths Optional numeric vector of empirical genetic horizon
#'   boundary depths highlighted as collar rings.
#' @param r_scale Visual scaling factor converting property units to depth units.
#'   If `NULL`, auto-scales so max radius is ~35% of total depth span.
#' @param yaw_deg Camera rotation around vertical Z-axis in degrees.
#' @param pitch_deg Camera elevation tilt in degrees.
#' @param projection Either `"oblique"` (preserves true vertical depth ticks and
#'   exact on-page slope angles) or `"orthographic"` (rigid 3D rotation without
#'   shear, ideal for orbiting animations).
#' @param n_z Number of vertical slices in the surface mesh.
#' @param n_phi Number of azimuthal vertices per ring.
#' @param scale_max Optional upper limit for the radial scale bar (in property
#'   units). If `NULL`, auto-scales from the slice's maximum radius. Set to a
#'   shared value across panels in multi-pane plots for consistent scale bars.
#' @param n_ticks Target number of positive tick intervals on each side of zero
#'   along the radial scale bar.
#' @param flux_max Optional upper limit for absolute lateral flux used to scale
#'   surface arrow lengths. Arrow length is relative to `flux_max`; depths with
#'   absolute flux below 15% of `flux_max` get no arrow. If `NULL`, the maximum
#'   absolute flux over the mesh depths is used. A `flux_max` of zero gives no
#'   arrows. The flux is diagnostic.
#' @return A list of class `"indicatrix_mesh"`. When the slice carries a
#'   `lateral_flux` closure, `flux_arrows` holds projected arrow start and end
#'   coordinates (`u0`, `v0`, `u1`, `v1`) ordered by decreasing camera depth;
#'   otherwise it is `NULL`.
#' @export
si_mesh <- function(
  slice,
  ref_slice = NULL,
  z_range = c(0, 100),
  ring_depths = pretty(z_range, n = 5),
  hz_depths = NULL,
  r_scale = NULL,
  yaw_deg = 0,
  pitch_deg = 18,
  projection = c("oblique", "orthographic"),
  n_z = 64,
  n_phi = 72,
  scale_max = NULL,
  n_ticks = 3,
  flux_max = NULL
) {
  projection <- match.arg(projection)
  beta  <- slice$slope_deg * pi / 180
  yaw   <- yaw_deg * pi / 180
  pitch <- pitch_deg * pi / 180
  phi   <- seq(0, 2 * pi, length.out = n_phi + 1L)[-(n_phi + 1L)]

  z_grid <- seq(z_range[1], z_range[2], length.out = n_z)
  eval_r <- function(sl, z) {
    r0 <- pmax(0, sl$depth_fn(z))
    a1 <- sl$lateral_asym(z)
    pmax(0, r0 * (1 + a1 * cos(phi)))
  }

  max_r <- max(vapply(z_grid, function(z) max(eval_r(slice, z)), numeric(1)), na.rm = TRUE)
  if (is.null(r_scale)) {
    z_span  <- max(diff(z_range), 1)
    r_scale <- (0.35 * z_span) / max(max_r, 1e-6)
  }

  project_pts <- function(x, y, z_up) {
    x1 <- x * cos(yaw) - y * sin(yaw)
    y1 <- x * sin(yaw) + y * cos(yaw)
    v  <- if (projection == "oblique") {
      z_up + y1 * sin(pitch)
    } else {
      z_up * cos(pitch) + y1 * sin(pitch)
    }
    list(u = x1, v = v, depth_cam = y1)
  }

  eval_ring <- function(z) {
    r  <- eval_r(slice, z)
    cx <- slice$lateral_shift(z)
    dx <- (cx + r * cos(phi)) * r_scale
    dy <- (r * sin(phi)) * r_scale
    p  <- project_pts(dx * cos(beta), dy, -z + dx * sin(beta))

    i_min <- which.min(p$u)
    i_max <- which.max(p$u)
    arc1  <- ring_arc(n_phi, i_min, i_max)
    arc2  <- ring_arc(n_phi, i_max, i_min)

    if (mean(p$depth_cam[arc1]) <= mean(p$depth_cam[arc2])) {
      front_idx <- arc1
      back_idx  <- arc2
    } else {
      front_idx <- arc2
      back_idx  <- arc1
    }

    delta_r <- if (!is.null(ref_slice)) r - eval_r(ref_slice, z) else r
    list(
      z = z, u = p$u, v = p$v, depth_cam = p$depth_cam, val = delta_r,
      front_idx = front_idx, back_idx = back_idx,
      left = c(p$u[i_min], p$v[i_min]),
      right = c(p$u[i_max], p$v[i_max])
    )
  }

  dense <- lapply(z_grid, eval_ring)

  U   <- do.call(rbind, lapply(dense, `[[`, "u"))
  V   <- do.call(rbind, lapply(dense, `[[`, "v"))
  DC  <- do.call(rbind, lapply(dense, `[[`, "depth_cam"))
  VAL <- do.call(rbind, lapply(dense, `[[`, "val"))

  i1 <- rep(seq_len(n_z - 1L), each = n_phi)
  i2 <- i1 + 1L
  j1 <- rep(seq_len(n_phi), times = n_z - 1L)
  j2 <- ifelse(j1 == n_phi, 1L, j1 + 1L)

  idx11 <- i1 + (j1 - 1L) * n_z
  idx12 <- i1 + (j2 - 1L) * n_z
  idx22 <- i2 + (j2 - 1L) * n_z
  idx21 <- i2 + (j1 - 1L) * n_z

  u1 <- U[idx11]; u2 <- U[idx12]; u3 <- U[idx22]; u4 <- U[idx21]
  v1 <- V[idx11]; v2 <- V[idx12]; v3 <- V[idx22]; v4 <- V[idx21]

  area2 <- (u2 - u1) * (v3 - v1) - (v2 - v1) * (u3 - u1) +
           (u3 - u1) * (v4 - v1) - (v3 - v1) * (u4 - u1)
  keep <- which(area2 < -1e-7)

  q_depth <- (DC[idx11[keep]] + DC[idx12[keep]] + DC[idx22[keep]] + DC[idx21[keep]]) / 4
  q_val   <- (VAL[idx11[keep]] + VAL[idx12[keep]] + VAL[idx22[keep]] + VAL[idx21[keep]]) / 4
  ord     <- order(q_depth, decreasing = TRUE)
  keep    <- keep[ord]

  quads <- list(
    x        = as.vector(rbind(u1[keep], u2[keep], u3[keep], u4[keep])),
    y        = as.vector(rbind(v1[keep], v2[keep], v3[keep], v4[keep])),
    id       = rep(seq_along(keep), each = 4L),
    val      = q_val[ord],
    is_delta = !is.null(ref_slice)
  )

  ring_depths <- ring_depths[ring_depths >= z_range[1] & ring_depths <= z_range[2]]
  if (!length(ring_depths)) ring_depths <- z_range

  hz_rings <- list()
  if (!is.null(hz_depths)) {
    hz_keep <- hz_depths[hz_depths > z_range[1] & hz_depths < z_range[2]]
    if (length(hz_keep)) hz_rings <- lapply(hz_keep, eval_ring)
  }

  z_span    <- max(diff(z_range), 1)
  flux_span <- diff(z_range)
  if (!is.finite(flux_span) || flux_span <= 0) flux_span <- 1

  flux_arrows <- NULL
  if (is.function(slice$lateral_flux)) {
    flux_fn <- slice$lateral_flux
    fmax <- if (is.null(flux_max)) {
      si_flux_scale_max(flux_fn(z_grid))
    } else {
      flux_max
    }
    empty_arrows <- list(
      u0 = numeric(0), v0 = numeric(0), u1 = numeric(0), v1 = numeric(0)
    )
    if (!is.finite(fmax) || fmax <= 0) {
      flux_arrows <- empty_arrows
    } else {
      z_flux <- z_range[1] + (seq_len(10L) - 0.5) / 10 * flux_span
      q      <- flux_fn(z_flux)
      keep   <- is.finite(q) & abs(q) >= 0.15 * fmax
      u0 <- numeric(0); v0 <- numeric(0)
      u1 <- numeric(0); v1 <- numeric(0)
      dc <- numeric(0)
      for (k in which(keep)) {
        ring <- eval_ring(z_flux[k])
        fi   <- ring$front_idx
        pos  <- unique(round(seq(1, length(fi),
                                length.out = min(5L, length(fi)))))
        idx  <- fi[pos]
        d    <- 0.12 * flux_span * q[k] / fmax
        off  <- project_pts(d * cos(beta), 0, d * sin(beta))
        u0 <- c(u0, ring$u[idx])
        v0 <- c(v0, ring$v[idx])
        u1 <- c(u1, ring$u[idx] + off$u)
        v1 <- c(v1, ring$v[idx] + off$v)
        dc <- c(dc, ring$depth_cam[idx])
      }
      if (length(dc)) {
        ord <- order(dc, decreasing = TRUE)
        flux_arrows <- list(
          u0 = u0[ord], v0 = v0[ord], u1 = u1[ord], v1 = v1[ord]
        )
      } else {
        flux_arrows <- empty_arrows
      }
    }
  }

  z_pad  <- z_span * 0.08
  z_axis <- project_pts(c(0, 0), c(0, 0), c(-z_range[1] + z_pad * 0.7, -z_range[2] - z_pad))

  s_max  <- if (is.null(scale_max)) max(max_r, 1e-3) * 1.15 else max(scale_max, 1e-3)
  ticks  <- pretty(c(0, s_max), n = n_ticks)
  ticks  <- ticks[ticks > 0]
  if (!length(ticks)) ticks <- 1
  s_vals <- c(-rev(ticks), 0, ticks)
  z_bar  <- z_range[2] + z_pad
  scale_bar <- project_pts(
    x    = s_vals * r_scale * cos(beta),
    y    = rep(0, length(s_vals)),
    z_up = -z_bar + s_vals * r_scale * sin(beta)
  )

  structure(
    list(
      quads       = quads,
      top_ring    = dense[[1L]],
      rings       = lapply(ring_depths, eval_ring),
      hz_rings    = hz_rings,
      flux_arrows = flux_arrows,
      sil_left    = do.call(rbind, lapply(dense, `[[`, "left")),
      sil_right   = do.call(rbind, lapply(dense, `[[`, "right")),
      z_axis      = z_axis,
      scale_bar   = scale_bar,
      scale_vals  = s_vals,
      z_range     = z_range,
      r_scale     = r_scale,
      beta        = beta,
      var         = slice$var,
      project_pts = project_pts
    ),
    class = "indicatrix_mesh"
  )
}

#' Compute shared 2D coordinate bounds across one or more indicatrix meshes
#'
#' @param meshes An `"indicatrix_mesh"` or a list of `"indicatrix_mesh"` objects.
#' @param pad_x Fractional horizontal padding.
#' @param pad_y Fractional vertical padding.
#' @return A list with `xlim` and `ylim`.
#' @export
si_bounds <- function(meshes, pad_x = 0.16, pad_y = 0.10) {
  if (inherits(meshes, "indicatrix_mesh")) meshes <- list(meshes)
  meshes <- Filter(Negate(is.null), meshes)
  all_u <- unlist(lapply(meshes, function(m) {
    c(
      m$sil_left[, 1], m$sil_right[, 1], m$scale_bar$u,
      m$flux_arrows$u0, m$flux_arrows$u1
    )
  }))
  all_v <- unlist(lapply(meshes, function(m) {
    c(
      m$sil_left[, 2], m$sil_right[, 2], m$scale_bar$v, m$z_axis$v,
      m$flux_arrows$v0, m$flux_arrows$v1
    )
  }))
  rx <- range(all_u, na.rm = TRUE)
  ry <- range(all_v, na.rm = TRUE)
  dx <- max(diff(rx), 1e-6)
  dy <- max(diff(ry), 1e-6)
  list(
    xlim = rx + c(-1, 1) * dx * pad_x,
    ylim = ry + c(-1, 1) * dy * pad_y
  )
}
