# The diagnostics of a run of a velocity-only collision operator, which `lenard_bernstein.jl` and
# `lenard_bernstein_metriplectic.jl` share so that the two drivers write the same figures and
# print the same lines, and the conserved quantities and the entropy of `diagnostics`, which the
# drivers of `pd_lb_common.jl` take too. A driver includes `options.jl` first, for `results_path`.

using Printf

using CairoMakie
using VlasovMethods

"""
    diagnostics(z, dist, sdist) -> NamedTuple

The mass `Σ w`, the momentum `Σ w v`, the energy `Σ w v² / 2` and the entropy
`S_h = ∫ f_s log|f_s| dv` of the projection onto `sdist`, at each column of `z`. `dist` gives the
weights, which no step changes; the projection overwrites the coefficients of `sdist`.
"""
function diagnostics(z, dist, sdist)
    w = dist.particles.w[1, :]
    entropy = CollisionEntropy(sdist)
    S = map(eachcol(z)) do v
        projection(collect(v), dist, sdist)
        entropy()
    end
    return (mass = fill(sum(w), size(z, 2)), momentum = vec(sum(w .* z; dims = 1)),
        energy = vec(sum(w .* z .^ 2; dims = 1)) ./ 2, entropy = S)
end

"""
    frame_slices(n, nframes) -> Vector{Int}

`min(n, nframes)` of the time slices `1:n`, evenly spaced, the first and the last included where
`nframes ≥ 2`, and the first alone where `nframes = 1`. A spacing of at least one slice keeps the
rounded slices distinct. An `ArgumentError` where `nframes < 1`.
"""
function frame_slices(n, nframes)
    nframes ≥ 1 ||
        throw(ArgumentError("an animation needs at least one frame, and `nframes` is $(nframes)"))
    nframes == 1 && return [1]
    return round.(Int, range(1, n; length = min(n, nframes)))
end

"""
    save_collision_diagnostics(stem, extension, run; rhs!, xdomain, vdomain, nframes)

The figures and the animation of the collision run `run`, written into `--results-dir` with the
file stem `stem`, the figures in the format `extension` (`"png"` or `"pdf"`):

- `<stem>_initial_final_distribution`, the initial and the final particles in phase space on
  `xdomain` and `vdomain` (`plot_collision_distribution`);
- `<stem>_projections_initial_final`, the right-hand side at the first time and the projections at
  the first and the last time, and `<stem>_projections_initial` and `<stem>_projections_final`,
  the right-hand side and the projection at each of the two (`plot_velocity_projections`);
- `<stem>_projections.gif`, the right-hand side and the projection at the times of
  `frame_slices(length(t), nframes)`, ten frames a second (`animate_velocity_projections`);
- `<stem>_conservation`, the relative drift of the mass, the momentum and the energy
  (`plot_drift`);
- `<stem>_entropy`, the entropy `S_h` (`plot_entropy`), and `<stem>_entropy_log`, its relative
  change `|S_h(t) − S_h(0)| / |S_h(0)|` on a logarithmic axis (`plot_drift`).

It also prints the largest relative drift of the momentum and of the energy and the entropy at
both ends of the run. `run` holds the times `t`, the velocities `z`, one column per time, the
initial and the final particles `initial` and `final`, the spline distribution `sdist` of the
projection, and the `diagnostics` of `z`. `rhs!(v̇, t, v)` writes the right-hand side of the
operator at the velocities `v` and the time `t` into `v̇`.
"""
function save_collision_diagnostics(stem, extension, run; rhs!, xdomain, vdomain, nframes)
    (; t, z, initial, final, sdist, diagnostics) = run
    function save_result(name, write)
        path = results_path(stem * name)
        write(path)
        @printf("  wrote %s\n", path)
        return path
    end
    save_figure(name, fig) = save_result("_$(name).$(extension)", path -> save(path, fig))
    slices = frame_slices(length(t), nframes)

    save_figure("initial_final_distribution",
        plot_collision_distribution(initial, final; xdomain, vdomain))

    # `projection` writes into `sdist` and returns its spline, so each frame keeps a copy
    function frame_at(slice)
        v = z[:, slice]
        v̇ = zero(v)
        rhs!(v̇, t[slice], v)
        f = deepcopy(projection(v, final, sdist))
        title = @sprintf("t = %.2f", t[slice])
        return (v = v, v̇ = v̇, f = f, df = derivative(f), title = title)
    end
    frames = map(frame_at, slices)
    # the figures of the first and the last time do not depend on the frames of the animation
    first_frame, last_frame = frame_at(1), frame_at(length(t))
    save_figure("projections_initial_final",
        plot_velocity_projections(first_frame.v, first_frame.v̇, [first_frame, last_frame];
            vdomain, rhs_title = "right-hand side at " * first_frame.title))
    for (name, frame) in (("projections_initial", first_frame), (
        "projections_final", last_frame))
        save_figure(name,
            plot_velocity_projections(frame.v, frame.v̇, [frame];
                vdomain, rhs_title = "right-hand side at " * frame.title))
    end
    save_result("_projections.gif", path -> animate_velocity_projections(path, frames; vdomain))

    d = diagnostics
    relative_drift(Q) = maximum(q -> abs(q - first(Q)), Q) / abs(first(Q))
    @printf("  largest relative drift: momentum %.3e, energy %.3e\n",
        relative_drift(d.momentum), relative_drift(d.energy))
    @printf("  entropy S_h: %.6e at t = %g, %.6e at t = %g\n",
        first(d.entropy), first(t), last(d.entropy), last(t))
    save_figure("conservation", plot_drift(t, (d.mass, d.momentum, d.energy)))
    save_figure("entropy", plot_entropy(t, d.entropy))
    save_figure("entropy_log", plot_drift(t, (d.entropy,); labels = ("entropy",)))
    return nothing
end
