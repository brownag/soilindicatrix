test_that("grid grobs and multi-pane chronosequence render cleanly", {
  pm   <- data.frame(top = c(0, 50), bottom = c(50, 100), clay = c(0.20, 0.12))
  init <- si_init(pm, var = "clay", z_max = 100, dz = 2, slope_deg = 20)
  model <- si_advection(function(z) 0.3 * (1 - plogis((z - 40) / 6))) +
           si_lateral(asym_gain = 1.0)
  fld <- si_evolve(init, model, times = c(0, 25, 50))

  sl   <- si_slice(fld, 50)
  mesh <- si_mesh(sl, ref_slice = si_slice(fld, 0), z_range = c(0, 100))
  expect_s3_class(mesh, "indicatrix_mesh")

  g_single <- indicatrixGrob(mesh, fill_mode = "delta")
  expect_s3_class(g_single, "indicatrix")
  expect_true(grid::is.grob(g_single))

  g_ov <- si_overlay_grob(fld, times = c(0, 25, 50), delta_from = 0)
  expect_s3_class(g_ov, "indicatrix_overlay")
  expect_true(grid::is.grob(g_ov))

  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_no_error(grid::grid.draw(g_ov))
  expect_no_error(si_chronosequence(fld, times = c(0, 25, 50), delta_from = 0))
})

test_that("ggplot2::geom_indicatrix and autoplot build without error", {
  skip_if_not_installed("ggplot2")

  pm   <- data.frame(top = c(0, 50), bottom = c(50, 100), clay = c(0.20, 0.12))
  init <- si_init(pm, var = "clay", z_max = 100, dz = 2, slope_deg = 20)
  model <- si_advection(function(z) 0.3 * (1 - plogis((z - 40) / 6))) +
           si_lateral(asym_gain = 1.0)
  fld <- si_evolve(init, model, times = c(0, 25, 50))

  p_facet <- ggplot2::autoplot(fld, times = c(0, 25, 50), mode = "facet", delta_from = 0)
  expect_s3_class(p_facet, "ggplot")

  p_overlay <- ggplot2::autoplot(fld, times = c(0, 50), mode = "overlay", delta_from = 0)
  expect_s3_class(p_overlay, "ggplot")

  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_s3_class(ggplot2::ggplotGrob(p_facet), "gtable")
  expect_s3_class(ggplot2::ggplotGrob(p_overlay), "gtable")
})
