#' Internal constructor for indicatrix_field objects
#'
#' @keywords internal
new_indicatrix_field <- function(z, times, C, asym, shift,
                                 slope_deg = 0, hz_bounds = NULL,
                                 var = "value", source = "simulated",
                                 lateral_flux = NULL) {
  C     <- as.matrix(C)
  asym  <- as.matrix(asym)
  shift <- as.matrix(shift)
  if (!is.null(lateral_flux)) {
    lateral_flux <- as.matrix(lateral_flux)
  }
  stopifnot(
    length(z) == nrow(C),
    length(times) == ncol(C),
    identical(dim(C), dim(asym)),
    identical(dim(C), dim(shift)),
    is.null(lateral_flux) || identical(dim(C), dim(lateral_flux))
  )
  structure(
    list(
      z            = as.numeric(z),
      times        = as.numeric(times),
      C            = C,
      asym         = asym,
      shift        = shift,
      lateral_flux = lateral_flux,
      slope_deg    = as.numeric(slope_deg)[1],
      hz_bounds    = hz_bounds,
      var          = as.character(var)[1],
      source       = as.character(source)[1]
    ),
    class = "indicatrix_field"
  )
}

#' @export
print.indicatrix_field <- function(x, ...) {
  cat(sprintf("<indicatrix_field> variable: %s | source: %s\n", x$var, x$source))
  cat(sprintf("  Depth range : %.1f to %.1f (%d cells)\n",
              min(x$z), max(x$z), length(x$z)))
  cat(sprintf("  Time steps  : %d (%.2f to %.2f)\n",
              length(x$times), min(x$times), max(x$times)))
  cat(sprintf("  Land slope  : %.2f deg (%.1f%%)\n",
              x$slope_deg, tan(x$slope_deg * pi / 180) * 100))
  invisible(x)
}

#' Extract continuous depth functions at a specific time slice
#'
#' Linearly interpolates between stored time columns in an `"indicatrix_field"`
#' and returns closures (`depth_fn`, `lateral_asym`, `lateral_shift`,
#' `lateral_flux`) ready for [si_mesh()].
#'
#' @param field An `"indicatrix_field"` object.
#' @param t Numeric scalar specifying the target time.
#' @return A list with `depth_fn`, `lateral_asym`, `lateral_shift`,
#'   `lateral_flux` (a closure, or `NULL` when the field has no stored flux),
#'   `slope_deg`, `time`, and `var`.
#' @export
si_slice <- function(field, t = field$times[1]) {
  if (!inherits(field, "indicatrix_field")) {
    stop("`field` must be an 'indicatrix_field' object.", call. = FALSE)
  }

  if (length(field$times) == 1L) {
    C_t    <- field$C[, 1]
    asym_t <- field$asym[, 1]
    shft_t <- field$shift[, 1]
    lat_t  <- if (!is.null(field$lateral_flux)) field$lateral_flux[, 1] else NULL
  } else {
    idx <- findInterval(t, field$times, all.inside = TRUE)
    t0  <- field$times[idx]
    t1  <- field$times[idx + 1L]
    w   <- if (t1 == t0) 0 else min(1, max(0, (t - t0) / (t1 - t0)))

    if (w == 0) {
      C_t    <- field$C[, idx]
      asym_t <- field$asym[, idx]
      shft_t <- field$shift[, idx]
      lat_t  <- if (!is.null(field$lateral_flux)) field$lateral_flux[, idx] else NULL
    } else if (w == 1) {
      C_t    <- field$C[, idx + 1L]
      asym_t <- field$asym[, idx + 1L]
      shft_t <- field$shift[, idx + 1L]
      lat_t  <- if (!is.null(field$lateral_flux)) {
        field$lateral_flux[, idx + 1L]
      } else {
        NULL
      }
    } else {
      C_t    <- (1 - w) * field$C[, idx] + w * field$C[, idx + 1L]
      asym_t <- (1 - w) * field$asym[, idx] + w * field$asym[, idx + 1L]
      shft_t <- (1 - w) * field$shift[, idx] + w * field$shift[, idx + 1L]
      lat_t  <- if (!is.null(field$lateral_flux)) {
        (1 - w) * field$lateral_flux[, idx] + w * field$lateral_flux[, idx + 1L]
      } else {
        NULL
      }
    }
  }

  z_vec <- field$z
  list(
    depth_fn      = function(zq) stats::approx(z_vec, C_t, xout = zq, rule = 2)$y,
    lateral_asym  = function(zq) stats::approx(z_vec, asym_t, xout = zq, rule = 2)$y,
    lateral_shift = function(zq) stats::approx(z_vec, shft_t, xout = zq, rule = 2)$y,
    lateral_flux  = if (!is.null(lat_t)) {
      function(zq) {
        ok <- is.finite(lat_t)
        if (sum(ok) < 2L) return(rep(NA_real_, length(zq)))
        stats::approx(z_vec[ok], lat_t[ok], xout = zq, rule = 2)$y
      }
    } else {
      NULL
    },
    slope_deg     = field$slope_deg,
    time          = t,
    var           = field$var
  )
}

#' Convert an indicatrix_field into a horizon-level data frame
#'
#' @param field An `"indicatrix_field"` object.
#' @param id_prefix Character prefix for profile IDs (one profile per time step).
#' @return A `data.frame` with columns `id`, `time`, `top`, `bottom`,
#'   `<field$var>`, `asym`, and `shift`, plus `lateral_flux` when the field has
#'   stored lateral flux.
#' @export
si_as_spc_df <- function(field, id_prefix = "sim") {
  if (!inherits(field, "indicatrix_field")) {
    stop("`field` must be an 'indicatrix_field' object.", call. = FALSE)
  }
  if (!is.null(field$lateral_flux) && identical(field$var, "lateral_flux")) {
    stop(
      "`field$var` cannot be 'lateral_flux' when the field has stored lateral flux.",
      call. = FALSE
    )
  }
  dz <- if (length(field$z) > 1L) diff(field$z[1:2]) else 1
  do.call(rbind, lapply(seq_along(field$times), function(k) {
    df <- data.frame(
      id     = sprintf("%s_t%g", id_prefix, field$times[k]),
      time   = field$times[k],
      top    = field$z - dz / 2,
      bottom = field$z + dz / 2,
      asym   = field$asym[, k],
      shift  = field$shift[, k],
      stringsAsFactors = FALSE
    )
    df[[field$var]] <- field$C[, k]
    if (!is.null(field$lateral_flux)) {
      df$lateral_flux <- field$lateral_flux[, k]
    }
    df
  }))
}

#' Convert an indicatrix_field into an aqp::SoilProfileCollection
#'
#' Exports each time slice of an `"indicatrix_field"` as a profile inside an
#' `aqp::SoilProfileCollection` with site-level `time` and percent `slope`.
#'
#' @param field An `"indicatrix_field"` object.
#' @param id_prefix Character prefix for profile IDs.
#' @return An `aqp::SoilProfileCollection`.
#' @export
si_as_spc <- function(field, id_prefix = "sim") {
  if (!inherits(field, "indicatrix_field")) {
    stop("`field` must be an 'indicatrix_field' object.", call. = FALSE)
  }
  if (!requireNamespace("aqp", quietly = TRUE)) {
    stop("Package 'aqp' is required for `si_as_spc()`.", call. = FALSE)
  }

  hz_df <- si_as_spc_df(field, id_prefix = id_prefix)
  hz_df$time <- NULL

  site_df <- data.frame(
    id    = sprintf("%s_t%g", id_prefix, field$times),
    time  = field$times,
    slope = tan(field$slope_deg * pi / 180) * 100,
    stringsAsFactors = FALSE
  )

  aqp::depths(hz_df) <- id ~ top + bottom
  aqp::site(hz_df) <- site_df
  hz_df
}
