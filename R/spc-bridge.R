# Discretize a single pedon's horizons onto a regular depth grid z_c
discretize_profile <- function(top, bottom, val, z_c,
                               method = c("monotone", "step", "mpspline")) {
  method <- match.arg(method)
  ok <- is.finite(top) & is.finite(bottom) & is.finite(val) & (bottom > top)
  top <- top[ok]
  bottom <- bottom[ok]
  val <- val[ok]
  if (!length(val)) return(rep(NA_real_, length(z_c)))

  ord <- order(top)
  top <- top[ord]
  bottom <- bottom[ord]
  val <- val[ord]

  if (method == "mpspline") {
    if (!requireNamespace("mpspline2", quietly = TRUE)) {
      warning("Package 'mpspline2' not installed; falling back to 'monotone'.",
              call. = FALSE)
      method <- "monotone"
    } else {
      df <- data.frame(id = "p1", top = top, bottom = bottom, v = val)
      sp <- mpspline2::mpspline_one(df, var_name = "v", vlow = 0)
      z_1cm <- seq_along(sp$est_1cm) - 0.5
      return(pmax(0, stats::approx(z_1cm, sp$est_1cm, xout = z_c, rule = 2)$y))
    }
  }

  if (method == "step" || length(val) < 2L) {
    idx <- vapply(z_c, function(z) {
      hit <- which(z >= top & z < bottom)
      if (length(hit)) hit[1] else if (z < top[1]) 1L else length(val)
    }, integer(1))
    return(pmax(0, val[idx]))
  }

  mid <- (top + bottom) / 2
  pmax(0, stats::splinefun(mid, val, method = "monoH.FC")(z_c))
}

# Estimate focal profile C(z), downslope asymmetry a1(z), and shift cx(z)
estimate_catena_slice <- function(C_profiles, pos, focal_pos = stats::median(pos, na.rm = TRUE),
                                  bandwidth = NULL, asym_gain = 1.0,
                                  drift_gain = 0.25) {
  n_z <- nrow(C_profiles)
  if (length(unique(pos[is.finite(pos)])) < 2L) {
    return(list(
      C     = apply(C_profiles, 1, mean, na.rm = TRUE),
      asym  = rep(0, n_z),
      shift = rep(0, n_z)
    ))
  }

  L <- diff(range(pos, na.rm = TRUE))
  h <- if (is.null(bandwidth)) max(L * 0.45, 1e-6) else bandwidth
  ds <- pos - focal_pos
  w_base <- exp(-0.5 * (ds / h)^2)

  C_foc <- numeric(n_z)
  grad  <- numeric(n_z)

  for (i in seq_len(n_z)) {
    y  <- C_profiles[i, ]
    ok <- is.finite(y) & is.finite(ds)
    if (sum(ok) < 2L) {
      C_foc[i] <- if (any(ok)) mean(y[ok]) else 0
      grad[i]  <- 0
      next
    }
    w   <- w_base[ok]
    x   <- ds[ok]
    yk  <- y[ok]
    sw  <- sum(w)
    mx  <- sum(w * x) / sw
    my  <- sum(w * yk) / sw
    vxx <- sum(w * (x - mx)^2)
    b1  <- if (vxx > 1e-12) sum(w * (x - mx) * (yk - my)) / vxx else 0
    b0  <- my - b1 * mx
    C_foc[i] <- max(0, b0)
    grad[i]  <- b1
  }

  C_ref  <- max(C_foc, na.rm = TRUE) + 1e-9
  norm_g <- (grad * L) / C_ref
  list(
    C     = C_foc,
    asym  = -0.85 * tanh(asym_gain * norm_g),
    shift = -drift_gain * norm_g * C_foc
  )
}

#' Initialize a 1D depth state from a horizon table or SoilProfileCollection
#'
#' Discretizes a single pedon onto a regular 1D finite-volume depth grid for
#' input to [si_evolve()].
#'
#' @param x A single-pedon `aqp::SoilProfileCollection` or a horizon `data.frame`
#'   containing `top`, `bottom`, and `var`.
#' @param var Character name of the soil property column.
#' @param z_max Maximum simulation depth.
#' @param dz Depth cell thickness.
#' @param slope_deg Optional land-surface slope in degrees. If `NULL` and `x` is
#'   an SPC with a `"slope"` site column (percent), it is converted automatically.
#' @param method Depth discretization method: `"step"`, `"monotone"`, or
#'   `"mpspline"`.
#' @return A list containing `z`, `dz`, `C0`, `slope_deg`, `hz_bounds`, and `var`.
#' @export
si_init <- function(x, var, z_max = 100, dz = 1,
                    slope_deg = NULL,
                    method = c("step", "monotone", "mpspline")) {
  method <- match.arg(method)

  if (inherits(x, "SoilProfileCollection")) {
    if (!requireNamespace("aqp", quietly = TRUE)) {
      stop("Package 'aqp' is required for SoilProfileCollection inputs.", call. = FALSE)
    }
    if (length(x) > 1L) {
      stop("Pass a single profile to `si_init()` (e.g. `spc[1, ]`).", call. = FALSE)
    }
    hz   <- aqp::horizons(x)
    st   <- aqp::site(x)
    dcol <- aqp::horizonDepths(x)
    top  <- hz[[dcol[1]]]
    bot  <- hz[[dcol[2]]]
    val  <- hz[[var]]
    if (is.null(slope_deg) && "slope" %in% names(st)) {
      slope_deg <- atan(st$slope[1] / 100) * 180 / pi
    }
  } else if (is.data.frame(x)) {
    if (!all(c("top", "bottom", var) %in% names(x))) {
      stop("Data frame must contain `top`, `bottom`, and `", var, "`.", call. = FALSE)
    }
    top <- x$top
    bot <- x$bottom
    val <- x[[var]]
  } else {
    stop("`x` must be a data.frame or aqp::SoilProfileCollection.", call. = FALSE)
  }

  z_c <- (seq_len(ceiling(z_max / dz)) - 0.5) * dz
  C0  <- discretize_profile(top, bot, val, z_c, method = method)

  list(
    z         = z_c,
    dz        = dz,
    C0        = pmax(0, C0),
    slope_deg = if (is.null(slope_deg)) 0 else as.numeric(slope_deg)[1],
    hz_bounds = sort(unique(c(top, bot))),
    var       = var
  )
}

#' Coerce soil profile data into an indicatrix_field
#'
#' Converts a single pedon, chronosequence, hillslope catena, or spatio-temporal
#' catena into a canonical `"indicatrix_field"` object.
#'
#' @param x An `aqp::SoilProfileCollection` or horizon `data.frame`.
#' @param var Character name of the target soil property column.
#' @param ... Additional method-specific arguments.
#' @return An object of class `"indicatrix_field"`.
#' @export
as_indicatrix_field <- function(x, var, ...) {
  UseMethod("as_indicatrix_field")
}

#' @rdname as_indicatrix_field
#' @param z_max Maximum depth to discretize.
#' @param dz Depth resolution.
#' @param time_col Optional column name giving profile age/time.
#' @param pos_col Optional column name giving downslope catena position.
#' @param focal_pos Focal hillslope position for catena gradient estimation
#'   (defaults to median of `pos_col`).
#' @param slope_col Optional column name giving land-surface slope.
#' @param slope_units `"percent"` (default) or `"degrees"`.
#' @param method Depth discretization method: `"monotone"`, `"step"`, or
#'   `"mpspline"`.
#' @param asym_gain Gain mapping downslope catena gradient to azimuthal asymmetry.
#' @param drift_gain Gain mapping downslope catena gradient to lateral drift.
#' @export
as_indicatrix_field.SoilProfileCollection <- function(
  x,
  var,
  z_max = 100,
  dz = 1,
  time_col = NULL,
  pos_col = NULL,
  focal_pos = NULL,
  slope_col = "slope",
  slope_units = c("percent", "degrees"),
  method = c("monotone", "step", "mpspline"),
  asym_gain = 1.0,
  drift_gain = 0.25,
  ...
) {
  if (!requireNamespace("aqp", quietly = TRUE)) {
    stop("Package 'aqp' is required for SoilProfileCollection inputs.", call. = FALSE)
  }
  slope_units <- match.arg(slope_units)
  method      <- match.arg(method)

  hz   <- aqp::horizons(x)
  st   <- aqp::site(x)
  id_c <- aqp::idname(x)
  d_c  <- aqp::horizonDepths(x)
  pids <- aqp::profile_id(x)

  z_c <- (seq_len(ceiling(z_max / dz)) - 0.5) * dz

  C_all <- vapply(pids, function(pid) {
    sub <- hz[hz[[id_c]] == pid, , drop = FALSE]
    discretize_profile(sub[[d_c[1]]], sub[[d_c[2]]], sub[[var]], z_c, method)
  }, numeric(length(z_c)))
  colnames(C_all) <- pids

  st <- st[match(pids, st[[id_c]]), , drop = FALSE]

  slope_deg <- 0
  if (!is.null(slope_col) && slope_col %in% names(st)) {
    raw_s <- stats::median(st[[slope_col]], na.rm = TRUE)
    if (is.finite(raw_s)) {
      slope_deg <- if (slope_units == "percent") atan(raw_s / 100) * 180 / pi else raw_s
    }
  }

  t_vec   <- if (!is.null(time_col)) st[[time_col]] else rep(0, nrow(st))
  times   <- sort(unique(t_vec))
  pos_vec <- if (!is.null(pos_col)) st[[pos_col]] else rep(0, nrow(st))
  f_pos   <- if (is.null(focal_pos)) stats::median(pos_vec, na.rm = TRUE) else focal_pos

  n_z <- length(z_c)
  n_t <- length(times)
  C_mat <- asym_mat <- shft_mat <- matrix(0, nrow = n_z, ncol = n_t)

  for (k in seq_len(n_t)) {
    idx <- which(t_vec == times[k])
    res <- estimate_catena_slice(
      C_all[, idx, drop = FALSE],
      pos        = pos_vec[idx],
      focal_pos  = f_pos,
      asym_gain  = asym_gain,
      drift_gain = drift_gain
    )
    C_mat[, k]    <- res$C
    asym_mat[, k] <- res$asym
    shft_mat[, k] <- res$shift
  }

  hz_bounds <- if (length(pids) == 1L) sort(unique(c(hz[[d_c[1]]], hz[[d_c[2]]]))) else NULL

  new_indicatrix_field(
    z         = z_c,
    times     = times,
    C         = C_mat,
    asym      = asym_mat,
    shift     = shft_mat,
    slope_deg = slope_deg,
    hz_bounds = hz_bounds,
    var       = var,
    source    = if (!is.null(pos_col)) "catena_spc" else "spc"
  )
}

#' @rdname as_indicatrix_field
#' @param id_col Optional profile ID column in `data.frame` (if `NULL`, treated
#'   as a single profile).
#' @param top_col Name of horizon top-depth column (default `"top"`).
#' @param bottom_col Name of horizon bottom-depth column (default `"bottom"`).
#' @export
as_indicatrix_field.data.frame <- function(
  x,
  var,
  z_max = 100,
  dz = 1,
  id_col = NULL,
  top_col = "top",
  bottom_col = "bottom",
  time_col = NULL,
  pos_col = NULL,
  focal_pos = NULL,
  slope_col = NULL,
  slope_units = c("percent", "degrees"),
  method = c("monotone", "step", "mpspline"),
  asym_gain = 1.0,
  drift_gain = 0.25,
  ...
) {
  slope_units <- match.arg(slope_units)
  method      <- match.arg(method)

  if (!all(c(top_col, bottom_col, var) %in% names(x))) {
    stop("Data frame must contain `top_col`, `bottom_col`, and `var`.", call. = FALSE)
  }

  ids  <- if (!is.null(id_col)) as.character(x[[id_col]]) else rep("p1", nrow(x))
  pids <- unique(ids)
  z_c  <- (seq_len(ceiling(z_max / dz)) - 0.5) * dz

  C_all <- vapply(pids, function(pid) {
    sub <- x[ids == pid, , drop = FALSE]
    discretize_profile(sub[[top_col]], sub[[bottom_col]], sub[[var]], z_c, method)
  }, numeric(length(z_c)))
  colnames(C_all) <- pids

  first_row <- match(pids, ids)
  slope_deg <- 0
  if (!is.null(slope_col) && slope_col %in% names(x)) {
    raw_s <- stats::median(x[[slope_col]][first_row], na.rm = TRUE)
    if (is.finite(raw_s)) {
      slope_deg <- if (slope_units == "percent") atan(raw_s / 100) * 180 / pi else raw_s
    }
  }

  t_vec   <- if (!is.null(time_col)) x[[time_col]][first_row] else rep(0, length(pids))
  times   <- sort(unique(t_vec))
  pos_vec <- if (!is.null(pos_col)) x[[pos_col]][first_row] else rep(0, length(pids))
  f_pos   <- if (is.null(focal_pos)) stats::median(pos_vec, na.rm = TRUE) else focal_pos

  n_z <- length(z_c)
  n_t <- length(times)
  C_mat <- asym_mat <- shft_mat <- matrix(0, nrow = n_z, ncol = n_t)

  for (k in seq_len(n_t)) {
    idx <- which(t_vec == times[k])
    res <- estimate_catena_slice(
      C_all[, idx, drop = FALSE],
      pos        = pos_vec[idx],
      focal_pos  = f_pos,
      asym_gain  = asym_gain,
      drift_gain = drift_gain
    )
    C_mat[, k]    <- res$C
    asym_mat[, k] <- res$asym
    shft_mat[, k] <- res$shift
  }

  hz_bounds <- if (length(pids) == 1L) sort(unique(c(x[[top_col]], x[[bottom_col]]))) else NULL

  new_indicatrix_field(
    z         = z_c,
    times     = times,
    C         = C_mat,
    asym      = asym_mat,
    shift     = shft_mat,
    slope_deg = slope_deg,
    hz_bounds = hz_bounds,
    var       = var,
    source    = if (!is.null(pos_col)) "catena_df" else "data_frame"
  )
}
