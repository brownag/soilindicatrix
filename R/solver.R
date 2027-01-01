#' Evolve a 1D soil profile into a 3D+time indicatrix_field
#'
#' Integrates a composable `transport_model` (or single `pedogenic_process`)
#' forward in time using a CFL-guarded upwind finite-volume scheme for vertical
#' advection-diffusion-reaction coupled to slope-driven lateral accumulation.
#'
#' @param init Either a list returned by [si_init()] or an existing
#'   `"indicatrix_field"` (whose first time column serves as initial condition).
#' @param model A `"transport_model"` or single `"pedogenic_process"`.
#' @param times Strictly non-decreasing numeric vector of output times.
#' @param bottom_bc Lower boundary condition: `"free"` (free drainage outflow)
#'   or `"impermeable"` (zero-flux bedrock/claypan base).
#' @return An `"indicatrix_field"` object. When the model has a lateral
#'   process, `lateral_flux` is an `N x length(times)` matrix holding the
#'   diagnostic lateral flux rate
#'   `dir_sign * pmax(0, -dv_dz) * sin(beta) * C` at each output time, in
#'   property units per time. Its sign follows the azimuthal direction:
#'   negative (downslope) by default and positive for
#'   `azimuth_offset_deg = 0`. It is diagnostic only and does not change `C`.
#' @export
si_evolve <- function(init, model, times,
                      bottom_bc = c("free", "impermeable")) {
  bottom_bc <- match.arg(bottom_bc)

  if (inherits(init, "indicatrix_field")) {
    dz <- if (length(init$z) > 1L) diff(init$z[1:2]) else 1
    init <- list(
      z         = init$z,
      dz        = dz,
      C0        = init$C[, 1],
      slope_deg = init$slope_deg,
      hz_bounds = init$hz_bounds,
      var       = init$var
    )
  }

  if (inherits(model, "pedogenic_process")) {
    model <- structure(list(processes = list(model)), class = "transport_model")
  }
  if (!inherits(model, "transport_model")) {
    stop("`model` must be a 'transport_model' or 'pedogenic_process'.", call. = FALSE)
  }
  if (!is.numeric(times) || length(times) < 1L || any(diff(times) < 0)) {
    stop("`times` must be a non-decreasing numeric vector.", call. = FALSE)
  }

  z_c <- init$z
  dz  <- init$dz
  N   <- length(z_c)
  z_f <- seq(0, N) * dz

  procs_of <- function(type) Filter(function(p) identical(p$type, type), model$processes)
  adv_list <- procs_of("advection")
  dif_list <- procs_of("diffusion")
  src_list <- procs_of("source_sink")
  lat_list <- procs_of("lateral")

  v_f <- rep(0, N + 1L)
  for (p in adv_list) v_f <- v_f + p$params$v_fn(z_f)

  D_f <- rep(0, N + 1L)
  for (p in dif_list) D_f <- D_f + pmax(0, p$params$D_fn(z_f))

  dv_dz <- diff(v_f) / dz

  v_max  <- max(abs(v_f))
  D_max  <- max(D_f)
  dt_adv <- if (v_max > 1e-12) 0.4 * dz / v_max else Inf
  dt_dif <- if (D_max > 1e-12) 0.4 * (dz^2) / (2 * D_max) else Inf
  dt_max <- min(dt_adv, dt_dif)

  beta <- init$slope_deg * pi / 180
  n_t  <- length(times)
  C_mat    <- matrix(0, nrow = N, ncol = n_t)
  asym_mat <- matrix(0, nrow = N, ncol = n_t)
  shft_mat <- matrix(0, nrow = N, ncol = n_t)

  C        <- pmax(0, init$C0)
  asym_acc <- rep(0, N)
  t_curr   <- times[1]
  C_mat[, 1] <- C

  p_lat <- if (length(lat_list)) lat_list[[length(lat_list)]]$params else NULL
  dir_sign <- if (!is.null(p_lat)) cos(p_lat$azimuth_offset_deg * pi / 180) else NULL

  flux_mat <- if (!is.null(p_lat)) {
    mat <- matrix(0, nrow = N, ncol = n_t)
    mat[, 1] <- dir_sign * pmax(0, -dv_dz) * sin(beta) * C
    mat
  } else {
    NULL
  }

  if (n_t > 1L) {
    for (k in 2:n_t) {
      t_target <- times[k]
      span     <- t_target - t_curr
      n_sub    <- if (span <= 0) 0L else if (is.finite(dt_max)) max(1L, ceiling(span / dt_max)) else 1L
      dt       <- if (n_sub > 0L) span / n_sub else 0

      for (s in seq_len(n_sub)) {
        F_f <- numeric(N + 1L)

        if (length(src_list)) {
          f_top <- 0
          for (p in src_list) f_top <- f_top + p$params$surface_flux(t_curr)
          F_f[1] <- f_top
        }

        if (N > 1L) {
          j      <- 2:N
          F_adv  <- ifelse(v_f[j] >= 0, v_f[j] * C[j - 1L], v_f[j] * C[j])
          F_dif  <- -D_f[j] * (C[j] - C[j - 1L]) / dz
          F_f[j] <- F_adv + F_dif
        }

        F_f[N + 1L] <- if (bottom_bc == "free") max(0, v_f[N + 1L]) * C[N] else 0

        react <- rep(0, N)
        if (length(src_list)) {
          for (p in src_list) react <- react + p$params$reaction(z_c, C, t_curr)
        }

        C <- pmax(0, C + dt * (-(F_f[-1L] - F_f[-(N + 1L)]) / dz + react))

        if (!is.null(p_lat) && abs(sin(beta)) > 1e-6) {
          stall    <- pmax(0, -dv_dz)
          asym_acc <- asym_acc + dt * stall * sin(beta) * C
        }
        t_curr <- t_curr + dt
      }

      C_mat[, k] <- C
      if (!is.null(p_lat)) {
        flux_mat[, k] <- dir_sign * pmax(0, -dv_dz) * sin(beta) * C
        norm_lat <- asym_acc / (max(C) + 1e-6)
        asym_mat[, k] <- dir_sign * 0.85 * tanh(p_lat$asym_gain * norm_lat)
        shft_mat[, k] <- dir_sign * p_lat$drift_gain * norm_lat * max(C)
      }
    }
  }

  new_indicatrix_field(
    z         = z_c,
    times     = times,
    C         = C_mat,
    asym      = asym_mat,
    shift     = shft_mat,
    slope_deg = init$slope_deg,
    hz_bounds = init$hz_bounds,
    var       = init$var,
    source    = "simulated",
    lateral_flux = flux_mat
  )
}
