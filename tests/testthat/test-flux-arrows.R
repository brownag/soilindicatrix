flux_field <- function(slope_deg = 25, azimuth_offset_deg = 180,
                       lateral = TRUE, times = c(0, 10, 20)) {
  pm <- data.frame(top = 0, bottom = 100, clay = 0.20)
  v_fn <- function(z) 0.4 * (1 - plogis((z - 40) / 5))
  model <- si_advection(v_fn = v_fn)
  if (lateral) {
    model <- model + si_lateral(
      asym_gain = 1.0, drift_gain = 0.2,
      azimuth_offset_deg = azimuth_offset_deg
    )
  }
  init <- si_init(pm, "clay", z_max = 100, dz = 1, slope_deg = slope_deg)
  si_evolve(init, model, times = times)
}

flux_mesh <- function(fld = flux_field(), t = 20, yaw_deg = 0,
                      projection = "oblique", flux_max = NULL,
                      z_range = c(0, 100), r_scale = NULL) {
  si_mesh(
    si_slice(fld, t),
    z_range = z_range,
    r_scale = r_scale,
    yaw_deg = yaw_deg,
    projection = projection,
    flux_max = flux_max
  )
}

arrow_lengths <- function(mesh) {
  fa <- mesh$flux_arrows
  sqrt((fa$u1 - fa$u0)^2 + (fa$v1 - fa$v0)^2)
}

test_that("yaw 0 oblique arrows point left at the slope angle", {
  mesh <- flux_mesh()
  fa <- mesh$flux_arrows
  expect_gt(length(fa$u0), 0L)
  du <- fa$u1 - fa$u0
  dv <- fa$v1 - fa$v0
  expect_true(all(du < 0))
  expect_equal(atan2(abs(dv), abs(du)), rep(mesh$beta, length(du)),
               tolerance = 1e-8)
  expect_lte(max(arrow_lengths(mesh)), 0.12 * 100 + 1e-8)
})

test_that("doubling flux_max never lengthens arrows and halves shared depths", {
  sl <- si_slice(flux_field(), 20)
  z_grid <- seq(0, 100, length.out = 64)
  fmax <- max(abs(sl$lateral_flux(z_grid)))
  m1 <- flux_mesh(flux_max = fmax)
  m2 <- flux_mesh(flux_max = 2 * fmax)
  len1 <- arrow_lengths(m1)
  len2 <- arrow_lengths(m2)
  expect_gt(length(len2), 0L)
  expect_true(all(len2 <= max(len1) + 1e-8))
  key1 <- paste(round(m1$flux_arrows$u0, 8), round(m1$flux_arrows$v0, 8))
  key2 <- paste(round(m2$flux_arrows$u0, 8), round(m2$flux_arrows$v0, 8))
  idx <- match(key2, key1)
  expect_false(anyNA(idx))
  expect_equal(len2, len1[idx] / 2, tolerance = 1e-8)
})

test_that("azimuth_offset_deg = 0 reverses arrow direction", {
  mesh <- flux_mesh(fld = flux_field(azimuth_offset_deg = 0))
  fa <- mesh$flux_arrows
  expect_gt(length(fa$u0), 0L)
  expect_true(all(fa$u1 - fa$u0 > 0))
})

test_that("there are at most 5 arrows per depth", {
  sl <- si_slice(flux_field(), 20)
  mesh <- flux_mesh()
  z_grid <- seq(0, 100, length.out = 64)
  z_flux <- (seq_len(10L) - 0.5) / 10 * 100
  fmax <- max(abs(sl$lateral_flux(z_grid)))
  kept <- abs(sl$lateral_flux(z_flux)) >= 0.15 * fmax
  expect_equal(length(mesh$flux_arrows$u0), 5L * sum(kept))
})

test_that("arrow ends stay inside si_bounds for yaws and projections", {
  for (projection in c("oblique", "orthographic")) {
    for (yaw_deg in c(0, 25)) {
      mesh <- flux_mesh(yaw_deg = yaw_deg, projection = projection)
      fa <- mesh$flux_arrows
      b <- si_bounds(mesh)
      expect_true(all(fa$u0 >= b$xlim[1L] & fa$u0 <= b$xlim[2L]))
      expect_true(all(fa$u1 >= b$xlim[1L] & fa$u1 <= b$xlim[2L]))
      expect_true(all(fa$v0 >= b$ylim[1L] & fa$v0 <= b$ylim[2L]))
      expect_true(all(fa$v1 >= b$ylim[1L] & fa$v1 <= b$ylim[2L]))
    }
  }
})

test_that("shallow depth ranges keep arrow length and endpoints in bounds", {
  mesh <- flux_mesh(z_range = c(0, 0.5))
  fa <- mesh$flux_arrows
  expect_gt(length(fa$u0), 0L)
  expect_lte(max(arrow_lengths(mesh)), 0.12 * 0.5 + 1e-8)
  b <- si_bounds(mesh)
  expect_true(all(fa$u0 >= b$xlim[1L] & fa$u0 <= b$xlim[2L]))
  expect_true(all(fa$u1 >= b$xlim[1L] & fa$u1 <= b$xlim[2L]))
  expect_true(all(fa$v0 >= b$ylim[1L] & fa$v0 <= b$ylim[2L]))
  expect_true(all(fa$v1 >= b$ylim[1L] & fa$v1 <= b$ylim[2L]))
})

test_that("si_bounds contains arrow endpoints for small r_scale", {
  mesh <- flux_mesh(r_scale = 0.05)
  fa <- mesh$flux_arrows
  expect_gt(length(fa$u0), 0L)
  b <- si_bounds(mesh)
  expect_true(all(fa$u0 >= b$xlim[1L] & fa$u0 <= b$xlim[2L]))
  expect_true(all(fa$u1 >= b$xlim[1L] & fa$u1 <= b$xlim[2L]))
  expect_true(all(fa$v0 >= b$ylim[1L] & fa$v0 <= b$ylim[2L]))
  expect_true(all(fa$v1 >= b$ylim[1L] & fa$v1 <= b$ylim[2L]))
})

test_that("non-finite flux in one time column does not hide finite arrows", {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)

  fld0 <- flux_field()
  for (bad in c(NA_real_, Inf, -Inf)) {
    fld <- fld0
    fld$lateral_flux[1L, 2L] <- bad
    ov <- si_overlay_grob(fld, times = c(0, 10), delta_from = NULL,
                          show_flux = TRUE)
    expect_false(is.null(find_named_grob(ov$children[[2L]], "flux_arrows")))

    panels <- si_chronosequence(
      fld, times = c(0, 10), show_flux = TRUE, delta_from = NULL,
      newpage = FALSE
    )
    expect_false(is.null(find_named_grob(panels[[1L]], "flux_arrows")))
  }
})

test_that("zero slope stores zero arrows and draws nothing without error", {
  fld <- flux_field(slope_deg = 0)
  mesh <- flux_mesh(fld = fld)
  expect_false(is.null(mesh$flux_arrows))
  expect_equal(mesh$flux_arrows, list(
    u0 = numeric(0), v0 = numeric(0), u1 = numeric(0), v1 = numeric(0)
  ))
  g <- indicatrixGrob(mesh, show_flux = TRUE)
  expect_null(find_named_grob(g, "flux_arrows"))

  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_no_error(si_plot(mesh, show_flux = TRUE))
})

test_that("a field without flux errors from plotting functions", {
  fld <- flux_field(lateral = FALSE)
  sl <- si_slice(fld, 20)
  mesh <- si_mesh(sl, z_range = c(0, 100))
  expect_null(mesh$flux_arrows)
  err_pat <- "no lateral flux"
  expect_error(indicatrixGrob(mesh, show_flux = TRUE), err_pat)
  expect_error(si_plot(mesh, show_flux = TRUE), err_pat)
  expect_error(si_overlay(fld, show_flux = TRUE), err_pat)
  expect_error(si_chronosequence(fld, show_flux = TRUE), err_pat)
  msg <- tryCatch(
    si_plot(mesh, show_flux = TRUE),
    error = function(e) conditionMessage(e)
  )
  expect_match(msg, "si_lateral\\(\\)")
  expect_match(msg, "si_evolve\\(\\)")
})

test_that("default grob has no flux_arrows child; show_flux draws one", {
  mesh <- flux_mesh()
  g_default <- indicatrixGrob(mesh)
  expect_null(find_named_grob(g_default, "flux_arrows"))

  g_flux <- indicatrixGrob(mesh, show_flux = TRUE)
  fa <- find_named_grob(g_flux, "flux_arrows")
  expect_false(is.null(fa))
  expect_s3_class(fa, "segments")
  expect_equal(length(fa$x0), length(mesh$flux_arrows$u0))
  expect_equal(fa$gp$col, "#7A1F5C")
})

test_that("overlay ghosts have no flux arrows while the active shell does", {
  fld <- flux_field()
  ov <- si_overlay_grob(fld, times = c(0, 10, 20), delta_from = NULL,
                        show_flux = TRUE)
  expect_length(ov$children, 3L)
  ghosts <- ov$children[1:2]
  for (gh in ghosts) {
    expect_null(find_named_grob(gh, "flux_arrows"))
  }
  expect_false(is.null(find_named_grob(ov$children[[3L]], "flux_arrows")))

  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_no_error(si_chronosequence(
    fld, times = c(0, 10, 20), show_flux = TRUE, delta_from = NULL
  ))
})
