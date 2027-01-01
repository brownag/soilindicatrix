
<!-- README.md is generated from README.Rmd. Please edit that file -->

# soilindicatrix

`soilindicatrix` constructs 3D soil indicatrix diagrams in R using
`grid` graphics. Inspired by Hans Jenny’s (1941) soil indicatrix
concept, it generalizes radially symmetric figures of revolution to
sloping topography, directional lateral accumulation, empirical
`aqp::SoilProfileCollection` profiles and catenas, and mechanistic 1D +
lateral pedogenic transport simulations.

## Features

- **Pure `grid` 3D graphics**: Aspect-preserving viewports
  (`respect = TRUE`), oblique (cavalier) and orthographic projections,
  automatic front/back hidden-line splitting, surface quad meshes with
  Painter’s depth sorting, delta-flux diverging shading, and tilted
  scale bars.
- **Slope and lateral-flux annotations**: Draw the slope-angle arc in
  the true slope plane with its true angle label, and optional surface
  arrows that show the direction and relative rate of stored lateral
  flux at each depth.
- **Composable pedogenic transport grammar**: Combine `si_advection()`,
  `si_diffusion()`, `si_source_sink()`, and slope-coupled `si_lateral()`
  with `+` and integrate forward via a mass-conserving finite-volume
  solver (`si_evolve()`).
- **Bidirectional `aqp` integration**: Convert single pedons,
  chronosequences, or hillslope catenas from
  `aqp::SoilProfileCollection` (or plain horizon data frames) via
  `as_indicatrix_field()`, and export simulated trajectories back to
  `SoilProfileCollection` with `si_as_spc()`.
- **Temporal symbology & `ggplot2` layer**: Render multi-pane
  chronosequences (`si_chronosequence()` or
  `ggplot2::autoplot(..., mode = "facet")`), nested ghosted shells
  (`si_overlay()`), custom `geom_indicatrix()` plots, and GIF/MP4
  animations (`si_animate()`).

## Installation

``` r
# Install the development version from local source or GitHub
# pak::pak("your-org/soilindicatrix")
```

## Example 1: Argillic Horizon Development on a Sloping Backslope

Here we simulate clay translocation (lessivage) in a weakly stratified
loamy parent material (15% clay in the upper 60 cm, 12% below) on an 18°
hillslope. Four pedogenic processes are composed with `+`:

- **Advection (`si_advection`)**: downward clay translocation that
  decelerates around 42 cm depth, building an illuvial Bt bulge.
- **Diffusion (`si_diffusion`)**: bioturbation and mixing near the soil
  surface, decaying exponentially with depth.
- **Surface addition (`si_source_sink`)**: slow atmospheric dust /
  weathering input at the surface.
- **Lateral interflow (`si_lateral`)**: slope-coupled downslope
  redistribution that introduces directional asymmetry in the subsoil.

``` r
library(soilindicatrix)

# 1. Parent material (clay fraction, kg/kg) on an 18-degree backslope
pm <- data.frame(
  top    = c(0, 60),
  bottom = c(60, 100),
  clay   = c(0.15, 0.12)
)

init <- si_init(
  pm, var = "clay", z_max = 100, dz = 1, slope_deg = 18
)

# 2. Compose pedogenic transport model
model <-
  si_advection(v_fn = function(z) 0.18 * (1 - plogis((z - 45) / 8))) +
  si_diffusion(D_fn = function(z) 0.35 * exp(-z / 30)) +
  si_source_sink(surface_flux = function(t) 0.002) +
  si_lateral(asym_gain = 0.9, drift_gain = 0.15)

model
#> <transport_model> (4 processes: advection + diffusion + source_sink + lateral)

# 3. Evolve 3D indicatrix field from t = 0 to t = 100
field <- si_evolve(init, model, times = seq(0, 100, by = 10))
field
#> <indicatrix_field> variable: clay | source: simulated
#>   Depth range : 0.5 to 99.5 (100 cells)
#>   Time steps  : 11 (0.00 to 100.00)
#>   Land slope  : 18.00 deg (32.5%)
```

### Nested Ghosted Temporal Shells

`si_overlay()` draws earlier time slices as translucent dashed
wireframes inside the final shell, shaded by 3D delta-flux relative to
`t = 0` (warm brown for eluvial depletion, cool teal for illuvial
accumulation). With `show_flux = TRUE`, arrows on the surface show the
direction and relative rate of stored lateral flux at each depth:

``` r
si_overlay(
  field,
  times = c(0, 40, 100),
  delta_from = 0,
  yaw_deg = 10,
  pitch_deg = 18,
  show_flux = TRUE
)
```

<img src="man/figures/README-sim-overlay-1.png" alt="Nested ghosted 3D soil indicatrix shells showing clay depletion in the upper profile and illuvial Bt accumulation with downslope asymmetry, and surface arrows showing downslope lateral flux." width="100%" />

### Multi-Pane Chronosequence

`si_chronosequence()` lays out snapshots side-by-side with locked global
bounds, radial scale, and diverging color limits:

``` r
si_chronosequence(
  field,
  times = c(0, 30, 60, 100),
  delta_from = 0,
  ncol = 4,
  yaw_deg = 10,
  pitch_deg = 18
)
```

<img src="man/figures/README-sim-chrono-1.png" alt="Four-panel 3D soil indicatrix chronosequence at t = 0, 30, 60, and 100 showing progressive Bt horizon formation." width="100%" />

## Example 2: Empirical Profiles and Catenas with `aqp`

### Single Pedon with Horizon Boundary Collars

`as_indicatrix_field()` accepts `aqp::SoilProfileCollection` objects
directly and supports mass-preserving equal-area splines
(`method = "mpspline"`, via `mpspline2`). Below we render the **Musick**
pedon (a deep Ultic Haploxeralf with a prominent clay-rich argillic
horizon) from `aqp::sierraTransect`, with orange collars marking
empirical horizon boundaries:

``` r
library(aqp)
#> This is aqp 2.3.2

data(sierraTransect, package = "aqp")
musick <- subset(sierraTransect, id == "Musick")

fld_musick <- as_indicatrix_field(
  musick,
  var = "clay",
  z_max = 120,
  dz = 2,
  slope_deg = 12,
  method = "mpspline"
)

mesh_musick <- si_mesh(
  si_slice(fld_musick, 0),
  z_range = c(0, 120),
  ring_depths = seq(0, 120, by = 20),
  hz_depths = fld_musick$hz_bounds,
  yaw_deg = 12,
  pitch_deg = 18
)

si_plot(
  mesh_musick,
  fill_mode = "flat",
  flat_fill = grDevices::adjustcolor("#B07AA1", alpha.f = 0.25),
  hz_col = "#D95F02"
)
```

<img src="man/figures/README-aqp-musick-1.png" alt="3D soil indicatrix of the Musick pedon from aqp::sierraTransect showing a strong Bt clay bulge and horizon boundary collars." width="100%" />

### Empirical Hillslope Catena

When given multiple pedons along a hillslope transect (`pos_col` and
`slope_col`), `as_indicatrix_field()` estimates directional lateral
asymmetry and downslope centroid shift at each depth via kernel-weighted
local regression:

``` r
hz <- data.frame(
  id     = rep(c("summit", "backslope", "footslope"), each = 4),
  top    = rep(c(0, 15, 35, 65), times = 3),
  bottom = rep(c(15, 35, 65, 100), times = 3),
  clay   = c(
    # summit: modest argillic development
    14, 18, 24, 19,
    # backslope: stronger Bt bulge
    13, 19, 32, 24,
    # footslope: cumulative downslope clay enrichment
    15, 24, 44, 34
  )
)

st <- data.frame(
  id     = c("summit", "backslope", "footslope"),
  dist_m = c(0, 60, 120),
  slope  = c(8, 22, 10)
)

depths(hz) <- id ~ top + bottom
site(hz)   <- st

fld_catena <- as_indicatrix_field(
  hz,
  var = "clay",
  z_max = 100,
  dz = 2,
  pos_col = "dist_m",
  focal_pos = 60,
  slope_col = "slope",
  slope_units = "percent",
  method = "monotone"
)

mesh_catena <- si_mesh(
  si_slice(fld_catena, 0),
  z_range = c(0, 100),
  ring_depths = seq(0, 100, by = 20),
  yaw_deg = 12,
  pitch_deg = 18
)

si_plot(
  mesh_catena,
  fill_mode = "flat",
  flat_fill = grDevices::adjustcolor("#4E79A7", alpha.f = 0.25)
)
```

<img src="man/figures/README-aqp-catena-1.png" alt="3D soil indicatrix estimated from a three-pedon summit-backslope-footslope catena showing downslope subsoil clay enrichment." width="100%" />

## Example 3: `ggplot2` Integration

`autoplot()` and `geom_indicatrix()` wrap the 3D mesh renderer inside a
standard `ggplot2` layer so you can combine indicatrices with `ggplot2`
titles, themes, and faceting:

``` r
library(ggplot2)

autoplot(
  field,
  times = c(0, 30, 60, 100),
  mode = "facet",
  delta_from = 0,
  yaw_deg = 10,
  pitch_deg = 18
) +
  labs(
    title = "Simulated Clay Illuviation Chronosequence",
    subtitle = "18\u00b0 backslope with surface bioturbation, lessivage, and lateral interflow"
  )
```

<img src="man/figures/README-ggplot-facet-1.png" alt="Faceted ggplot2 plot of the simulated clay indicatrix chronosequence across t = 0, 30, 60, and 100." width="100%" />

## Exporting Back to `aqp` and Animating

Simulated trajectories can be converted back into an
`aqp::SoilProfileCollection` for downstream pedometric analysis, or
rendered as rotating 3D GIF/MP4 animations (when `gifski` or `av` is
installed):

``` r
spc_sim <- si_as_spc(field, id_prefix = "clay_sim")
spc_sim
#> SoilProfileCollection with 11 profiles and 1100 horizons
#> profile ID: id  |  horizon ID: hzID 
#> Depth range: 100 - 100 cm
#> 
#> ----- Horizons (6 / 1100 rows  |  8 / 8 columns) -----
#>           id hzID top bottom asym shift clay  lateral_flux
#>  clay_sim_t0    1   0      1    0     0 0.15 -3.975951e-06
#>  clay_sim_t0    2   1      2    0     0 0.15 -4.500749e-06
#>  clay_sim_t0    3   2      3    0     0 0.15 -5.094128e-06
#>  clay_sim_t0    4   3      4    0     0 0.15 -5.764856e-06
#>  clay_sim_t0    5   4      5    0     0 0.15 -6.522767e-06
#>  clay_sim_t0    6   5      6    0     0 0.15 -7.378874e-06
#> [... more horizons ...]
#> 
#> ----- Sites (6 / 11 rows  |  3 / 3 columns) -----
#>             id time    slope
#>    clay_sim_t0    0 32.49197
#>   clay_sim_t10   10 32.49197
#>  clay_sim_t100  100 32.49197
#>   clay_sim_t20   20 32.49197
#>   clay_sim_t30   30 32.49197
#>   clay_sim_t40   40 32.49197
#> [... more sites ...]
#> 
#> Spatial Data:
#> [EMPTY]
```

``` r
# Rotating 3D animation (requires 'gifski' for GIF or 'av' for MP4)
si_animate(
  field,
  file = "clay_illuviation.gif",
  show_delta = TRUE,
  yaw_range = c(-25, 25)
)
```

## References

Jenny, H. (1941). *Factors of Soil Formation: A System of Quantitative
Pedology*. McGraw-Hill, New York (reprinted 1994, Dover Publications,
ISBN 978-0-486-68128-3).
