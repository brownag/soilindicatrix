flux_setup <- function(slope_deg = 25, azimuth_offset_deg = 180,
                       times = c(0, 10, 20)) {
  pm <- data.frame(top = 0, bottom = 100, clay = 0.20)
  v_fn <- function(z) 0.4 * (1 - plogis((z - 40) / 5))
  model <- si_advection(v_fn = v_fn) +
    si_lateral(asym_gain = 1.0, drift_gain = 0.2,
               azimuth_offset_deg = azimuth_offset_deg)
  init <- si_init(pm, "clay", z_max = 100, dz = 1, slope_deg = slope_deg)
  fld <- si_evolve(init, model, times = times)
  list(fld = fld, v_fn = v_fn, pm = pm)
}

test_that("new_indicatrix_field validates lateral_flux dimensions", {
  z <- 1:2
  times <- 1:2
  m <- matrix(0, nrow = 2, ncol = 2)
  fld <- new_indicatrix_field(
    z = z, times = times, C = m, asym = m, shift = m,
    lateral_flux = m
  )
  expect_equal(fld$lateral_flux, m)
  expect_error(new_indicatrix_field(
    z = z, times = times, C = m, asym = m, shift = m,
    lateral_flux = matrix(0, nrow = 3, ncol = 2)
  ))
})

test_that("stored lateral flux matches the independent formula at each time", {
  s <- flux_setup()
  fld <- s$fld
  N <- length(fld$z)
  dz <- diff(fld$z[1:2])
  v_f <- s$v_fn(seq(0, N) * dz)
  dv_dz <- diff(v_f) / dz
  beta <- 25 * pi / 180
  dir_sign <- cos(180 * pi / 180)

  for (k in c(1L, 3L)) {
    expected <- dir_sign * pmax(0, -dv_dz) * sin(beta) * fld$C[, k]
    expect_equal(fld$lateral_flux[, k], expected)
  }
  expect_equal(dim(fld$lateral_flux), dim(fld$C))
})

test_that("lateral flux sign is negative by default and positive at offset 0", {
  fld_def <- flux_setup()$fld
  expect_lt(min(fld_def$lateral_flux), 0)
  expect_true(all(fld_def$lateral_flux <= 0))

  fld_pos <- flux_setup(azimuth_offset_deg = 0)$fld
  expect_gt(max(fld_pos$lateral_flux), 0)
  expect_true(all(fld_pos$lateral_flux >= 0))
})

test_that("lateral flux is all zero on level land", {
  fld <- flux_setup(slope_deg = 0)$fld
  expect_false(is.null(fld$lateral_flux))
  expect_true(all(fld$lateral_flux == 0))
})

test_that("lateral flux is NULL without a lateral process or for data-frame fields", {
  s <- flux_setup()
  fld <- si_evolve(
    si_init(s$pm, "clay", z_max = 100, dz = 1, slope_deg = 25),
    si_advection(v_fn = s$v_fn),
    times = c(0, 10)
  )
  expect_null(fld$lateral_flux)

  fld_df <- as_indicatrix_field(
    s$pm, var = "clay", z_max = 100, dz = 2, method = "step"
  )
  expect_null(fld_df$lateral_flux)
})

test_that("si_as_spc_df rejects a lateral_flux property collision", {
  m <- matrix(0.2, 2L, 2L)
  fld <- new_indicatrix_field(
    z = 1:2, times = 1:2, C = m, asym = m, shift = m,
    lateral_flux = matrix(-1, 2L, 2L), var = "lateral_flux"
  )
  expect_error(si_as_spc_df(fld), "lateral_flux")
})

test_that("si_slice preserves stored flux at exact times", {
  fld <- new_indicatrix_field(
    z = 1:3, times = c(0, 1),
    C = matrix(1, 3L, 2L), asym = matrix(0, 3L, 2L),
    shift = matrix(0, 3L, 2L),
    lateral_flux = cbind(c(-1, -9, -1), c(0, NA, 0))
  )
  sl <- si_slice(fld, t = 0)
  expect_equal(sl$lateral_flux(1:3), c(-1, -9, -1))
})

test_that("sparse lateral flux slopes return NA and draw no arrows", {
  fld <- new_indicatrix_field(
    z = 1:3, times = c(0, 1),
    C = matrix(1, 3L, 2L), asym = matrix(0, 3L, 2L),
    shift = matrix(0, 3L, 2L),
    lateral_flux = cbind(c(1, NA, NA), c(NA, NA, NA)),
    slope_deg = 25
  )
  sl <- si_slice(fld, t = 0)
  expect_true(all(is.na(sl$lateral_flux(1:3))))
  mesh <- si_mesh(sl, z_range = c(0, 3))
  expect_equal(mesh$flux_arrows, list(
    u0 = numeric(0), v0 = numeric(0), u1 = numeric(0), v1 = numeric(0)
  ))
})

test_that("si_slice interpolates lateral flux linearly", {
  fld <- flux_setup()$fld
  sl <- si_slice(fld, t = 5)
  expected <- 0.5 * fld$lateral_flux[, 1] + 0.5 * fld$lateral_flux[, 2]
  expect_equal(sl$lateral_flux(fld$z), expected)

  fld_none <- si_evolve(
    si_init(data.frame(top = 0, bottom = 100, clay = 0.20), "clay",
            z_max = 100, dz = 1, slope_deg = 25),
    si_advection(v_fn = function(z) rep(0.1, length(z))),
    times = c(0, 10)
  )
  expect_null(si_slice(fld_none, t = 5)$lateral_flux)
})

test_that("si_as_spc_df includes lateral_flux only when stored", {
  fld <- flux_setup()$fld
  df <- si_as_spc_df(fld)
  expect_true("lateral_flux" %in% names(df))
  first_block <- df[df$time == fld$times[1], ]
  expect_equal(first_block$lateral_flux, fld$lateral_flux[, 1])

  fld_none <- si_evolve(
    si_init(data.frame(top = 0, bottom = 100, clay = 0.20), "clay",
            z_max = 100, dz = 1, slope_deg = 25),
    si_advection(v_fn = function(z) rep(0.1, length(z))),
    times = c(0, 10)
  )
  df_none <- si_as_spc_df(fld_none)
  expect_false("lateral_flux" %in% names(df_none))
})
