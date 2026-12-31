test_that("closed-boundary advection + diffusion conserves total soil mass", {
  pm   <- data.frame(top = c(0, 40), bottom = c(40, 100), clay = c(0.25, 0.10))
  init <- si_init(pm, var = "clay", z_max = 100, dz = 1, slope_deg = 0)

  model <-
    si_advection(v_fn = function(z) 0.3 * (1 - plogis((z - 50) / 8))) +
    si_diffusion(D_fn = function(z) rep(0.25, length(z)))

  fld  <- si_evolve(init, model, times = c(0, 20, 50), bottom_bc = "impermeable")
  dz   <- diff(fld$z[1:2])
  mass <- colSums(fld$C) * dz

  expect_equal(mass[2], mass[1], tolerance = 1e-9)
  expect_equal(mass[3], mass[1], tolerance = 1e-9)
})

test_that("constant surface flux increases total mass by F0 * t", {
  pm   <- data.frame(top = 0, bottom = 100, soc = 0.05)
  init <- si_init(pm, var = "soc", z_max = 100, dz = 1, slope_deg = 0)
  F0   <- 0.02

  model <-
    si_diffusion(D_fn = function(z) rep(0.3, length(z))) +
    si_source_sink(surface_flux = function(t) F0)

  fld  <- si_evolve(init, model, times = c(0, 10, 25), bottom_bc = "impermeable")
  dz   <- diff(fld$z[1:2])
  mass <- colSums(fld$C) * dz

  expect_equal(mass - mass[1], F0 * fld$times, tolerance = 1e-9)
})

test_that("lateral interflow yields zero asymmetry on level land and downslope bulge on slopes", {
  pm <- data.frame(top = 0, bottom = 100, clay = 0.20)
  model <-
    si_advection(v_fn = function(z) 0.4 * (1 - plogis((z - 40) / 5))) +
    si_lateral(asym_gain = 1.0, drift_gain = 0.2)

  fld_flat  <- si_evolve(si_init(pm, "clay", slope_deg = 0), model, c(0, 20))
  fld_slope <- si_evolve(si_init(pm, "clay", slope_deg = 25), model, c(0, 20))

  expect_true(all(fld_flat$asym == 0))
  expect_lt(min(fld_slope$asym[, 2]), -0.05)

  peak_z <- fld_slope$z[which.min(fld_slope$asym[, 2])]
  expect_gt(peak_z, 30)
  expect_lt(peak_z, 55)
})

test_that("si_evolve accepts a single process, 3+ chained processes, or an existing indicatrix_field", {
  pm   <- data.frame(top = c(0, 50), bottom = c(50, 100), clay = c(0.20, 0.10))
  fld0 <- as_indicatrix_field(pm, var = "clay", z_max = 100, dz = 2, method = "step")
  fld1 <- si_evolve(fld0, si_diffusion(function(z) rep(0.2, length(z))), times = c(0, 10))

  expect_s3_class(fld1, "indicatrix_field")
  expect_equal(ncol(fld1$C), 2L)

  model3 <-
    si_advection(function(z) rep(0.1, length(z))) +
    si_diffusion(function(z) rep(0.2, length(z))) +
    si_source_sink(surface_flux = function(t) 0.001) +
    si_lateral(asym_gain = 0.5)
  expect_s3_class(model3, "transport_model")
  expect_equal(length(model3$processes), 4L)
})
