```@meta
CurrentModule = VlasovMethods
```

# Plotting

The plotting functions are declared in `src/plotting.jl` and have their methods in the package
extension `VlasovMethodsMakieExt`, which loading `CairoMakie` activates:

```julia
using VlasovMethods, CairoMakie
```

Each function returns a `Figure` and writes no file, except
[`animate_velocity_projections`](@ref), [`animate_collision_evolution`](@ref), and
[`animate_collision_comparison`](@ref), which write an animation into a file and return the file's
path. A driver in `scripts/` calls these functions
and saves each `Figure` under a name of its own. The figures of the papers are drawn by them, and
the examples of this manual use them too.

## Distributions and series

| function | draws |
|:--|:--|
| [`plot_distribution`](@ref) | a grid distribution heatmap, 1D1V particle histogram, 1D/2D `SplineDistribution`, initial/final 1D collision distribution with equilibrium overlay, or 2D particle/spline initial and final distributions with spline and reference contours |
| [`plot_particles`](@ref) | the particles of a distribution or of a saved state of [`Snapshots`](@ref) as a scatter |
| [`plot_series`](@ref) | several series against time on one axis |
| [`plot_groups`](@ref) | groups of series, one colour per group |
| [`plot_damping`](@ref) | the peaks of ``\log \lvert E_1 \rvert`` of damping runs with their fitted rates |
| [`plot_phase_space`](@ref) | the particles of a trajectory at several time slices, one panel each |
| [`plot_velocity_projections`](@ref) | one column per time slice with the particle/spline velocity distribution on top and its right-hand side directly below (independent vertical limits per column) |
| [`animate_velocity_projections`](@ref) | the particle/spline velocity distribution on the left and its right-hand side on the right across frames of a 1D collision run, as an animation |

## The collision figures

All 1D and 2D collision plotting functions dispatch across both particle runs and pure B-spline
runs (and across single-run and multi-run `NamedTuple` records):

| function | draws |
|:--|:--|
| [`plot_distribution`](@ref) | initial and final 1D or 2D particle/spline distributions, with equilibrium or analytical reference overlays and dashed magenta ``f_s = 0`` undershoot markers |
| [`plot_conservation`](@ref) | relative drift of mass, momentum (1D scalar or 2D norm), and energy on a logarithmic axis, for generic `(t, quantities)` tuples or one or more collision run records |
| [`plot_entropy`](@ref) | discrete collision entropy ``S_h`` against time, single-step increments ``\Delta S_h``, multi-run differences on the overlapping time grid, and optional relative entropy ``H(f_s \mid \mathcal{M})`` |
| [`plot_moments`](@ref) | 1D cumulants (``\kappa_3``, ``\kappa_4``) or temperature against analytical exponential decay, and 2D temperature components (``T_{11}``, ``T_{22}``, optional ``T_{12}``) or fourth moment ``M_4`` against closed-form references |
| [`animate_collision_evolution`](@ref) | four-panel 1D or 2D animation (velocity distribution, conservation drifts, entropy, and moments/cumulants) for a particle or pure B-spline run |
| [`animate_collision_comparison`](@ref) | six-panel 1D or 2D comparison animation of two collision runs and their spline difference ``f_{s,1} - f_{s,2}`` |
| [`plot_error`](@ref) | the error of a run against a closed form, and the closed form |
| [`plot_convergence`](@ref) | an error against the cell width, with the fitted power law |
| [`plot_cost`](@ref) | the error of each run against its wall-clock cost |

## Conventions of the logarithmic axes

A quantity that is conserved exactly has a relative drift of zero, which a logarithmic axis cannot
show. [`plot_conservation`](@ref), [`plot_error`](@ref) and [`plot_cost`](@ref) draw such a line one
decade below the smallest positive value on the axis, and drop the points where a time or a value
is not finite. An axis on which every value is the same spans a decade on each side of it. Each
function throws an `ArgumentError` where nothing finite is left to draw.
