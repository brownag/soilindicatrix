#' Animate a 3D soil indicatrix field over time
#'
#' Renders frame-by-frame PNGs with locked world bounds and diverging delta-flux
#' limits, then encodes a GIF (via `gifski`) or MP4 (via `av`).
#'
#' @param field An `"indicatrix_field"` object.
#' @param file Output path (`.gif` or `.mp4`).
#' @param n_frames Number of interpolated frames.
#' @param fps Frames per second.
#' @param yaw_range Length-2 numeric vector specifying camera yaw sweep in
#'   degrees (use `c(0, 0)` for a static camera).
#' @param pitch_deg Camera elevation tilt in degrees.
#' @param projection Defaults to `"orthographic"` to avoid shear during camera
#'   rotation.
#' @param show_slope Logical; draw the slope-angle construction on the active
#'   frame?
#' @param show_delta Logical; shade surface quads by change relative to
#'   `field$times[1]`?
#' @param ghost_initial Logical; draw the initial-state wireframe behind each
#'   frame?
#' @param r_scale Optional fixed visual radius scaling factor.
#' @param width,height Output pixel dimensions.
#' @param res Resolution in DPI.
#' @return Invisibly returns `file` (or the vector of PNG paths if neither
#'   `gifski` nor `av` is installed).
#' @export
si_animate <- function(
  field,
  file = "indicatrix.gif",
  n_frames = 40,
  fps = 12,
  yaw_range = c(-25, 25),
  pitch_deg = 18,
  projection = c("orthographic", "oblique"),
  show_slope = TRUE,
  show_delta = TRUE,
  ghost_initial = TRUE,
  r_scale = NULL,
  width = 800,
  height = 900,
  res = 144
) {
  if (!inherits(field, "indicatrix_field")) {
    stop("`field` must be an 'indicatrix_field' object.", call. = FALSE)
  }
  projection <- match.arg(projection)

  t_seq   <- seq(min(field$times), max(field$times), length.out = n_frames)
  yaw_seq <- seq(yaw_range[1], yaw_range[2], length.out = n_frames)
  ref_sl  <- si_slice(field, field$times[1])
  z_range <- range(field$z)
  r_depth <- pretty(z_range, n = 5)

  if (is.null(r_scale)) {
    max_c   <- max(field$C, na.rm = TRUE) * (1 + max(abs(field$asym), na.rm = TRUE))
    r_scale <- (0.35 * max(diff(z_range), 1)) / max(max_c, 1e-6)
  }

  meshes <- Map(function(tk, yw) {
    si_mesh(
      slice       = si_slice(field, tk),
      ref_slice   = if (show_delta) ref_sl else NULL,
      z_range     = z_range,
      ring_depths = r_depth,
      hz_depths   = field$hz_bounds,
      r_scale     = r_scale,
      yaw_deg     = yw,
      pitch_deg   = pitch_deg,
      projection  = projection
    )
  }, t_seq, yaw_seq)

  ghost_meshes <- if (ghost_initial) {
    lapply(yaw_seq, function(yw) {
      si_mesh(
        slice       = ref_sl,
        z_range     = z_range,
        ring_depths = r_depth,
        r_scale     = r_scale,
        yaw_deg     = yw,
        pitch_deg   = pitch_deg,
        projection  = projection
      )
    })
  } else NULL

  global_bounds <- si_bounds(c(meshes, ghost_meshes))
  global_dlim   <- if (show_delta) {
    max(vapply(meshes, function(m) max(abs(m$quads$val), 0), numeric(1)))
  } else NULL

  tmp_dir   <- tempfile("ind_frames_")
  dir.create(tmp_dir, recursive = TRUE)
  png_files <- file.path(tmp_dir, sprintf("frame_%04d.png", seq_len(n_frames)))
  open_png  <- if (requireNamespace("ragg", quietly = TRUE)) ragg::agg_png else grDevices::png

  for (i in seq_len(n_frames)) {
    open_png(png_files[i], width = width, height = height, res = res, background = "white")
    grid::grid.newpage()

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
    grid::pushViewport(grid::vpStack(vp_outer, vp_data))

    if (ghost_initial) {
      grid::grid.draw(indicatrixGrob(
        ghost_meshes[[i]],
        fill_mode   = "none",
        col         = grDevices::adjustcolor("grey40", alpha.f = 0.4),
        lwd         = 0.85,
        lty_sil     = "dashed",
        show_rings  = FALSE,
        show_spokes = FALSE,
        show_axes   = FALSE,
        wrap_vp     = FALSE
      ))
    }

    grid::grid.draw(indicatrixGrob(
      meshes[[i]],
      fill_mode  = if (show_delta) "delta" else "flat",
      delta_lim  = global_dlim,
      col        = "#1A1A1A",
      lwd        = 1.2,
      show_slope = show_slope,
      wrap_vp    = FALSE
    ))
    grid::popViewport(2)

    grid::grid.text(
      sprintf("t = %.1f | %s", t_seq[i], field$var),
      x = grid::unit(0.5, "npc"),
      y = grid::unit(0.96, "npc"),
      gp = grid::gpar(fontface = "bold", cex = 1.05)
    )
    grDevices::dev.off()
  }

  if (grepl("\\.mp4$", file, ignore.case = TRUE) && requireNamespace("av", quietly = TRUE)) {
    av::av_encode_video(png_files, output = file, framerate = fps)
  } else if (requireNamespace("gifski", quietly = TRUE)) {
    gifski::gifski(png_files, gif_file = file, width = width, height = height, delay = 1 / fps)
  } else {
    warning("Install 'gifski' (GIF) or 'av' (MP4) to encode frames; PNGs saved in: ",
            tmp_dir, call. = FALSE)
    return(invisible(png_files))
  }
  invisible(file)
}
