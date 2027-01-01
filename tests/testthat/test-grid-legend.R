test_that("diverging palette, breaks, and mesh var metadata work", {
  pal <- si_diverging_palette()
  expect_length(pal, 3L)

  brks <- si_delta_breaks(0.4, n = 5L)
  expect_equal(brks, c(-0.4, -0.2, 0, 0.2, 0.4))
  expect_equal(si_delta_breaks(0, n = 3L), c(-1, 0, 1))

  pm   <- data.frame(top = c(0, 50), bottom = c(50, 100), clay = c(0.20, 0.12))
  init <- si_init(pm, var = "clay", z_max = 100, dz = 2, slope_deg = 20)
  fld  <- si_evolve(init, si_advection(function(z) 0), times = 0)
  sl   <- si_slice(fld, 0)
  mesh <- si_mesh(sl, z_range = c(0, 100))
  expect_equal(mesh$var, "clay")
})

test_that("indicatrixGrob includes colorbar only when wrap_vp = TRUE, delta, show_legend = TRUE", {
  pm    <- data.frame(top = c(0, 50), bottom = c(50, 100), clay = c(0.20, 0.12))
  init  <- si_init(pm, var = "clay", z_max = 100, dz = 2, slope_deg = 20)
  model <- si_advection(function(z) 0.3 * (1 - plogis((z - 40) / 6))) +
           si_lateral(asym_gain = 1.0)
  fld   <- si_evolve(init, model, times = c(0, 25, 50))
  mesh  <- si_mesh(si_slice(fld, 50), ref_slice = si_slice(fld, 0), z_range = c(0, 100))

  g_on <- indicatrixGrob(mesh, fill_mode = "delta", show_legend = TRUE)
  expect_s3_class(g_on, "indicatrix")
  expect_true("colorbar" %in% names(g_on$children))
  expect_s3_class(g_on$children$colorbar, "indicatrix_colorbar")

  g_off <- indicatrixGrob(mesh, fill_mode = "delta", show_legend = FALSE)
  expect_false("colorbar" %in% names(g_off$children))

  g_flat <- indicatrixGrob(mesh, fill_mode = "flat", show_legend = TRUE)
  expect_false("colorbar" %in% names(g_flat$children))

  g_nowrap <- indicatrixGrob(mesh, fill_mode = "delta", show_legend = TRUE, wrap_vp = FALSE)
  expect_s3_class(g_nowrap, "indicatrix_layer")
  expect_false("colorbar" %in% names(g_nowrap$children))

  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_no_error(grid::grid.draw(g_on))
  expect_no_error(grid::grid.draw(g_off))
})

test_that("delta_col_fn overrides quad colors in indicatrixGrob", {
  pm    <- data.frame(top = c(0, 50), bottom = c(50, 100), clay = c(0.20, 0.12))
  init  <- si_init(pm, var = "clay", z_max = 100, dz = 2, slope_deg = 20)
  model <- si_advection(function(z) 0.3 * (1 - plogis((z - 40) / 6)))
  fld   <- si_evolve(init, model, times = c(0, 50))
  mesh  <- si_mesh(si_slice(fld, 50), ref_slice = si_slice(fld, 0), z_range = c(0, 100))

  custom_fn <- function(v) rep("#123456", length(v))
  g_custom  <- indicatrixGrob(mesh, fill_mode = "delta", delta_col_fn = custom_fn, wrap_vp = FALSE)
  expect_true(all(g_custom$children$surface_quads$gp$fill == "#123456"))
})

test_that("si_overlay_grob and si_chronosequence handle show_legend TRUE and FALSE", {
  pm    <- data.frame(top = c(0, 50), bottom = c(50, 100), clay = c(0.20, 0.12))
  init  <- si_init(pm, var = "clay", z_max = 100, dz = 2, slope_deg = 20)
  model <- si_advection(function(z) 0.3 * (1 - plogis((z - 40) / 6))) +
           si_lateral(asym_gain = 1.0)
  fld   <- si_evolve(init, model, times = c(0, 25, 50))

  ov_on  <- si_overlay_grob(fld, times = c(0, 25, 50), delta_from = 0, show_legend = TRUE)
  ov_off <- si_overlay_grob(fld, times = c(0, 25, 50), delta_from = 0, show_legend = FALSE)
  expect_s3_class(ov_on$children$colorbar, "indicatrix_colorbar")
  expect_false("colorbar" %in% names(ov_off$children))

  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_no_error(grid::grid.draw(ov_on))
  expect_no_error(grid::grid.draw(ov_off))
  expect_no_error(si_chronosequence(fld, times = c(0, 25, 50), delta_from = 0, show_legend = TRUE))
  expect_no_error(si_chronosequence(fld, times = c(0, 25, 50), delta_from = 0, show_legend = FALSE))
})
