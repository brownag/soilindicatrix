test_that("data.frame catena produces downslope subsoil asymmetry", {
  df <- data.frame(
    id     = rep(c("summit", "backslope", "footslope"), each = 2),
    top    = rep(c(0, 30), times = 3),
    bottom = rep(c(30, 60), times = 3),
    clay   = c(0.15, 0.20, 0.15, 0.30, 0.15, 0.42),
    dist_m = rep(c(0, 50, 100), each = 2),
    slope  = rep(20, 6)
  )

  fld <- as_indicatrix_field(
    df, var = "clay", z_max = 60, dz = 2,
    id_col = "id", pos_col = "dist_m", focal_pos = 50,
    slope_col = "slope", method = "step"
  )

  expect_s3_class(fld, "indicatrix_field")
  expect_lt(abs(mean(fld$asym[fld$z < 25, 1])), 1e-6)
  expect_lt(mean(fld$asym[fld$z > 35, 1]), -0.1)
})

test_that("indicatrix_field round-trips cleanly through aqp::SoilProfileCollection", {
  skip_if_not_installed("aqp")

  pm    <- data.frame(top = c(0, 30), bottom = c(30, 80), clay = c(0.18, 0.28))
  init  <- si_init(pm, "clay", z_max = 80, dz = 2, slope_deg = 15)
  model <- si_diffusion(function(z) rep(0.2, length(z))) +
           si_advection(function(z) rep(0.1, length(z)))
  fld1  <- si_evolve(init, model, times = c(0, 10, 20))

  spc <- si_as_spc(fld1, id_prefix = "rt")
  expect_s4_class(spc, "SoilProfileCollection")
  expect_equal(length(spc), 3L)

  fld2 <- as_indicatrix_field(
    spc, var = "clay", z_max = 80, dz = 2,
    time_col = "time", slope_col = "slope",
    slope_units = "percent", method = "step"
  )

  expect_equal(fld2$times, fld1$times)
  expect_equal(fld2$slope_deg, fld1$slope_deg, tolerance = 1e-6)
  expect_equal(fld2$C, fld1$C, tolerance = 1e-6)
})

test_that("catena SPC with downslope enrichment yields negative asymmetry at depth", {
  skip_if_not_installed("aqp")

  hz <- data.frame(
    id     = rep(c("summit", "backslope", "footslope"), each = 2),
    top    = rep(c(0, 30), times = 3),
    bottom = rep(c(30, 60), times = 3),
    clay   = c(0.15, 0.20, 0.15, 0.30, 0.15, 0.42)
  )
  st <- data.frame(
    id     = c("summit", "backslope", "footslope"),
    dist_m = c(0, 50, 100),
    slope  = c(20, 20, 20)
  )
  aqp::depths(hz) <- id ~ top + bottom
  aqp::site(hz)   <- st

  fld <- as_indicatrix_field(
    hz, var = "clay", z_max = 60, dz = 2,
    pos_col = "dist_m", focal_pos = 50,
    slope_col = "slope", method = "step"
  )

  expect_lt(abs(mean(fld$asym[fld$z < 25, 1])), 1e-6)
  expect_lt(mean(fld$asym[fld$z > 35, 1]), -0.1)
})
