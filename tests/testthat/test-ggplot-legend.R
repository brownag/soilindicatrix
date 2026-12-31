test_that("scale_fill_indicatrix returns a continuous ScaleContinuous", {
  skip_if_not_installed("ggplot2")

  sc <- scale_fill_indicatrix()
  expect_s3_class(sc, "ScaleContinuous")
  expect_s3_class(sc, "Scale")
  expect_equal(sc$aesthetics, "fill")
  expect_equal(sc$limits(c(-0.05, 0.12)), c(-0.12, 0.12))
  expect_equal(sc$limits(c(0, 0)), c(-1, 1))
})

test_that("autoplot includes guide-box when delta_from is set and omits it when NULL", {
  skip_if_not_installed("ggplot2")

  pm    <- data.frame(top = c(0, 50), bottom = c(50, 100), clay = c(0.20, 0.12))
  init  <- si_init(pm, var = "clay", z_max = 100, dz = 2, slope_deg = 20)
  model <- si_advection(function(z) 0.3 * (1 - plogis((z - 40) / 6))) +
           si_lateral(asym_gain = 1.0)
  fld   <- si_evolve(init, model, times = c(0, 25, 50))

  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)

  p_delta <- ggplot2::autoplot(fld, times = c(0, 25, 50), mode = "facet", delta_from = 0)
  gt_delta <- ggplot2::ggplotGrob(p_delta)
  expect_s3_class(gt_delta, "gtable")
  idx_delta <- grep("^guide-box", gt_delta$layout$name)
  expect_true(any(!vapply(gt_delta$grobs[idx_delta], inherits, logical(1), "zeroGrob")))

  p_plain <- ggplot2::autoplot(fld, times = c(0, 25, 50), mode = "facet", delta_from = NULL)
  gt_plain <- ggplot2::ggplotGrob(p_plain)
  expect_s3_class(gt_plain, "gtable")
  idx_plain <- grep("^guide-box", gt_plain$layout$name)
  expect_false(any(!vapply(gt_plain$grobs[idx_plain], inherits, logical(1), "zeroGrob")))
})

test_that("scale_fill_viridis_c and theme legend.position overrides build cleanly", {
  skip_if_not_installed("ggplot2")

  pm    <- data.frame(top = c(0, 50), bottom = c(50, 100), clay = c(0.20, 0.12))
  init  <- si_init(pm, var = "clay", z_max = 100, dz = 2, slope_deg = 20)
  model <- si_advection(function(z) 0.3 * (1 - plogis((z - 40) / 6))) +
           si_lateral(asym_gain = 1.0)
  fld   <- si_evolve(init, model, times = c(0, 25, 50))

  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)

  expect_no_warning({
    p_ovr <- ggplot2::autoplot(fld, times = c(0, 25, 50), mode = "facet", delta_from = 0) +
      ggplot2::scale_fill_viridis_c() +
      ggplot2::theme(legend.position = "right")
    gt_ovr <- ggplot2::ggplotGrob(p_ovr)
  })
  expect_s3_class(gt_ovr, "gtable")
  idx_right <- which(gt_ovr$layout$name == "guide-box-right")
  expect_length(idx_right, 1L)
  expect_false(inherits(gt_ovr$grobs[[idx_right]], "zeroGrob"))
})
