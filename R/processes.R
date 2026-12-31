#' Construct an atomic pedogenic transport process
#'
#' Internal helper used by `si_advection()`, `si_diffusion()`,
#' `si_source_sink()`, and `si_lateral()`.
#'
#' @param type Character scalar naming the process type.
#' @param ... Named parameters stored in the process object.
#' @return An object of class `"pedogenic_process"`.
#' @keywords internal
pedogenic_process <- function(type, ...) {
  structure(
    list(type = type, params = list(...)),
    class = c("pedogenic_process", "pedogenic_term")
  )
}

#' Vertical advection (translocation) process
#'
#' Defines a vertical translocation velocity profile \eqn{v_z(z)} in depth units
#' per unit time (positive downward).
#'
#' @param v_fn A function of depth vector `z` returning a numeric velocity vector
#'   of the same length.
#' @return A `"pedogenic_process"` object.
#' @export
si_advection <- function(v_fn) {
  if (!is.function(v_fn)) stop("`v_fn` must be a function of depth `z`.", call. = FALSE)
  pedogenic_process("advection", v_fn = v_fn)
}

#' Vertical diffusion (bioturbation / mixing) process
#'
#' Defines a depth-dependent diffusivity profile \eqn{D_z(z)} in
#' \eqn{\mathrm{depth}^2 / \mathrm{time}}.
#'
#' @param D_fn A function of depth vector `z` returning non-negative diffusivities.
#' @return A `"pedogenic_process"` object.
#' @export
si_diffusion <- function(D_fn) {
  if (!is.function(D_fn)) stop("`D_fn` must be a function of depth `z`.", call. = FALSE)
  pedogenic_process("diffusion", D_fn = D_fn)
}

#' Surface flux and internal source/sink reaction process
#'
#' @param surface_flux A function of scalar time `t` returning the downward flux
#'   at the soil surface (\eqn{z = 0}).
#' @param reaction A function of `(z, C, t)` returning volumetric production
#'   (positive) or decay/uptake (negative) rates.
#' @return A `"pedogenic_process"` object.
#' @export
si_source_sink <- function(surface_flux = function(t) 0,
                             reaction = function(z, C, t) rep(0, length(z))) {
  if (!is.function(surface_flux)) {
    stop("`surface_flux` must be a function of `t`.", call. = FALSE)
  }
  if (!is.function(reaction)) {
    stop("`reaction` must be a function of `(z, C, t)`.", call. = FALSE)
  }
  pedogenic_process("source_sink", surface_flux = surface_flux, reaction = reaction)
}

#' Slope-coupled lateral interflow and accumulation process
#'
#' Links vertical percolation deceleration (\eqn{\partial v_z / \partial z < 0})
#' on sloping ground to downslope azimuthal bulging (\eqn{a_1}) and lateral
#' centroid drift (\eqn{c_x}) in the 3D indicatrix.
#'
#' @param asym_gain Non-negative scaling gain controlling harmonic asymmetry
#'   saturation.
#' @param drift_gain Non-negative scaling gain controlling lateral plume drift.
#' @param azimuth_offset_deg Direction of enrichment in degrees relative to the
#'   upslope axis (`+X`). Default `180` places accumulation downslope (`-X`).
#' @return A `"pedogenic_process"` object.
#' @export
si_lateral <- function(asym_gain = 0.6,
                                   drift_gain = 0.15,
                                   azimuth_offset_deg = 180) {
  pedogenic_process(
    "lateral",
    asym_gain = asym_gain,
    drift_gain = drift_gain,
    azimuth_offset_deg = azimuth_offset_deg
  )
}

#' Compose pedogenic processes into a transport model
#'
#' @param e1 A `"pedogenic_process"` or `"transport_model"`.
#' @param e2 A `"pedogenic_process"` or `"transport_model"`.
#' @return An object of class `"transport_model"`.
#' @name transport_model_ops
#' @export
`+.pedogenic_term` <- function(e1, e2) {
  as_procs <- function(x) {
    if (inherits(x, "pedogenic_process")) {
      list(x)
    } else if (inherits(x, "transport_model")) {
      x$processes
    } else {
      stop("Can only add a 'pedogenic_process' or 'transport_model'.", call. = FALSE)
    }
  }
  structure(
    list(processes = c(as_procs(e1), as_procs(e2))),
    class = c("transport_model", "pedogenic_term")
  )
}

#' @export
print.pedogenic_process <- function(x, ...) {
  cat(sprintf("<pedogenic_process: %s>\n", x$type))
  invisible(x)
}

#' @export
print.transport_model <- function(x, ...) {
  types <- vapply(x$processes, `[[`, character(1), "type")
  cat(sprintf("<transport_model> (%d processes: %s)\n",
              length(types), paste(types, collapse = " + ")))
  invisible(x)
}
