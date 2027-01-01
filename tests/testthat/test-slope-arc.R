make_slope_field <- function(
  slope_deg = 20,
  pm = data.frame(
    top = c(0, 50), bottom = c(50, 100), clay = c(0.20, 0.12)
  )
) {
  init <- si_init(pm, var = "clay", z_max = 100, dz = 2, slope_deg = slope_deg)
  si_evolve(init, si_advection(function(z) 0), times = c(0, 20))
}

make_slope_mesh <- function(
  slope_deg = 20, yaw_deg = 0, projection = "oblique",
  pm = data.frame(
    top = c(0, 50), bottom = c(50, 100), clay = c(0.20, 0.12)
  )
) {
  fld <- make_slope_field(slope_deg = slope_deg, pm = pm)
  si_mesh(
    si_slice(fld, 20),
    z_range = c(0, 100),
    yaw_deg = yaw_deg,
    projection = projection
  )
}

grob_children <- function(g) {
  out <- list()
  if (!is.null(g$children)) out <- c(out, g$children)
  if (!is.null(g$grobs)) out <- c(out, g$grobs)
  Filter(Negate(is.null), out)
}

find_named_grob <- function(g, name) {
  if (is.null(g)) return(NULL)
  if (identical(g$name, name)) return(g)
  for (ch in grob_children(g)) {
    found <- find_named_grob(ch, name)
    if (!is.null(found)) return(found)
  }
  NULL
}

has_named_grob <- function(g, name) !is.null(find_named_grob(g, name))

grob_xy <- function(g) {
  list(x = as.numeric(g$x), y = as.numeric(g$y))
}

test_that("slope-angle children appear at a non-zero slope", {
  mesh <- make_slope_mesh(20)
  g <- indicatrixGrob(mesh)
  expect_true(all(
    c("slope_horizontal", "slope_arc", "slope_label") %in% names(g$children)
  ))
  expect_equal(g$children$slope_label$label, "20\u00b0")
})

test_that("slope-angle children are absent at zero slope or when hidden", {
  g_zero <- indicatrixGrob(make_slope_mesh(0))
  expect_false(has_named_grob(g_zero, "slope_arc"))

  g_slope_off <- indicatrixGrob(make_slope_mesh(20), show_slope = FALSE)
  expect_false(has_named_grob(g_slope_off, "slope_arc"))

  g_axes_off <- indicatrixGrob(make_slope_mesh(20), show_axes = FALSE)
  expect_false(has_named_grob(g_axes_off, "slope_arc"))
})

test_that("slope arc ends on the scale-bar line for yaw and projection", {
  for (projection in c("oblique", "orthographic")) {
    for (yaw_deg in c(0, 25)) {
      mesh <- make_slope_mesh(20, yaw_deg = yaw_deg, projection = projection)
      g <- indicatrixGrob(mesh)
      arc <- grob_xy(g$children$slope_arc)
      end <- c(arc$x[length(arc$x)], arc$y[length(arc$y)])

      sb <- mesh$scale_bar
      p1 <- c(sb$u[1L], sb$v[1L])
      p2 <- c(sb$u[length(sb$u)], sb$v[length(sb$v)])
      dist <- abs(
        (p2[1L] - p1[1L]) * (end[2L] - p1[2L]) -
          (p2[2L] - p1[2L]) * (end[1L] - p1[1L])
      ) / sqrt(sum((p2 - p1)^2))
      expect_lt(dist, 1e-8)
    }
  }
})

test_that("slope line and arc stay inside tightened mesh bounds", {
  for (projection in c("oblique", "orthographic")) {
    for (yaw_deg in c(0, 25)) {
      mesh <- make_slope_mesh(20, yaw_deg = yaw_deg, projection = projection)
      g <- indicatrixGrob(mesh)
      b <- si_bounds(mesh, 0, 0)
      for (nm in c("slope_horizontal", "slope_arc")) {
        xy <- grob_xy(g$children[[nm]])
        expect_true(all(xy$x >= b$xlim[1L] - 1e-8))
        expect_true(all(xy$x <= b$xlim[2L] + 1e-8))
        expect_true(all(xy$y >= b$ylim[1L] - 1e-8))
        expect_true(all(xy$y <= b$ylim[2L] + 1e-8))
      }
    }
  }
})

test_that("a zero surface radius still produces a non-zero slope arc", {
  pm_zero <- data.frame(
    top = c(0, 50), bottom = c(50, 100), clay = c(0, 0.12)
  )
  mesh <- make_slope_mesh(20, pm = pm_zero)
  expect_equal(max(abs(mesh$top_ring$u)), 0, tolerance = 1e-8)

  g <- indicatrixGrob(mesh)
  expect_true(has_named_grob(g, "slope_arc"))
  arc <- grob_xy(g$children$slope_arc)
  expect_gt(diff(range(arc$x)), 0)
  expect_gt(diff(range(arc$y)), 0)
})

test_that("overlay ghosts have no slope arc while the active shell does", {
  fld <- make_slope_field(20)
  ov <- si_overlay_grob(fld, times = c(0, 20), delta_from = NULL)
  expect_length(ov$children, 2L)
  has_arc <- vapply(ov$children, has_named_grob, logical(1), "slope_arc")
  expect_equal(sum(has_arc), 1L)
})

test_that("geom_indicatrix exposes show_slope and omits the arc when false", {
  skip_if_not_installed("ggplot2")

  fld <- make_slope_field(20)
  df <- si_tidy(fld, times = 20)
  p_default <- ggplot2::ggplot(
    df, ggplot2::aes(x = value, y = z, slope = slope)
  ) + geom_indicatrix()
  p_off <- ggplot2::ggplot(
    df, ggplot2::aes(x = value, y = z, slope = slope)
  ) + geom_indicatrix(show_slope = FALSE)

  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)

  expect_no_warning(gt_off <- ggplot2::ggplotGrob(p_off))
  expect_false(has_named_grob(gt_off, "slope_arc"))

  gt_default <- ggplot2::ggplotGrob(p_default)
  expect_true(has_named_grob(gt_default, "slope_arc"))
})
