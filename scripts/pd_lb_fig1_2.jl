# Figures 1 and 2 of the Lenard–Bernstein manuscript (PD-LB): the convergence of the
# semi-discrete conservative operator, under projection and under particle sampling
# (`fig:spline-convergence`, `fig:particle-convergence`).
#
#   julia --project=scripts scripts/pd_lb_fig1_2.jl [--quick] [--npart 100000] \
#       [--nbasis 24,25,…,78] [--sweep-nbasis 41] [--sweep-npart 100,178,…,100000] [--seed 1] \
#       [--knots uniform] [--runs-dir dir] [--results-dir dir]
#
# `--knots` sets the knots of every basis (`DRIVER_KNOTS` of `pd_lb_common.jl`). The default of
# this driver, `uniform`, is the manuscript's setup, and differs from the default `tails8` of the
# other Lenard–Bernstein drivers: figure 1 is a convergence study in `M`, and the 8 tail cells of
# `tails8`, a fixed count at every `M`, widen as `M` grows, so that figure 1 does not converge on
# them (K184). `--knots tails8` takes the knots of each basis from its own sample, equal cells on
# the core between the 0.5 % and 99.5 % quantiles and 8 geometrically growing cells on each side
# out to ±10, and needs `M ≥ 20`; a smaller `M` stops the driver with an `ArgumentError`.
#
# Figure 1: `npart` velocities drawn from the standard normal distribution after seeding the random
# number generator with `--seed`, which are never projected. For each number of cubic basis
# functions `M` of `--nbasis` on [−10, 10], on the knots `--knots`, built from these velocities
# where they depend on the sample, the exact Maxwellian is projected onto the basis
# (`eq:numerical-example-1-coefficients`), and the right-hand side `eq:velocity_maxwellian_ode` is
# evaluated at the particles, with `A₁` and `A₂` of `eq:discrete_A_solution`. The figure is its
# Euclidean norm `‖v̇‖₂` against the mean cell width `20 / (M − 3)`, the cell width of the uniform
# knots, with the fitted exponent; the manuscript's reference curve is `M⁻⁴`.
#
# Figure 2: for each `N` of `--sweep-npart`, `N` normal velocities, drawn after seeding the random
# number generator with `--seed` again, so that each `N` has its own sample, are projected onto
# `--sweep-nbasis` basis functions (`eq:projection_f`) on the knots `--knots`, built from that
# sample where they depend on the sample, and `eq:velocity_ode` is evaluated at them. The
# figure is the sample variance `Σ v̇² / N` against `1 / N`, with the fitted exponent; the
# manuscript's reference curve is `1 / N`.
#
# Each figure is one sweep. A point where the projection is not positive at a particle, the
# `DomainError` of `compute_coefficients`, is a point where the operator stops: the sweep prints
# it, leaves it out and goes on, the HDF5 file of the figure records the first such `M` or `N` as
# the attribute `stopped_at` beside the points it computed, and the figure draws those points. The
# script then exits 0. Any other error stops the script, which exits non-zero, and so does the
# `ArgumentError` of `plot_convergence` for a sweep that computes fewer than two points.
#
# Which points stop depends on the sample, so on `--seed`, and the numbers of a run move within
# bounds as the package develops; `scripts/gate.jl` checks the bounds. One run with the defaults,
# with Julia 1.13.4 on 2026-11-20, stops figure 1 at `M = 25` and figure 2 at `N = 3162` and
# `N = 17783`, and fits the exponents `3.36` and `0.76`. One run with `--knots tails8`, with
# Julia 1.13.4 on 2026-12-02, stops figure 1 at `M = 24` and figure 2 at `N = 316` and
# `N = 56234`, and fits the exponents `0.071` and `1.11`: above `M = 33` the norm of figure 1
# stays between `1.1` and `2.3`, because the 8 tail cells of each side widen as the core cells
# narrow (K184).
#
# `--quick` takes 2000 particles, `M ∈ {24, 41, 78}` and the first six `N` of the sweep, 100 to
# 1778. One quick run, with the same Julia on 2026-11-20, stops neither sweep and fits `3.35` and
# `0.38`; one with `--knots tails8` on 2026-12-02 stops figure 2 at `N = 316` and fits `3.58` and
# `1.02`. Six `N` up to 1778 are too few for the exponent of figure 2 to mean anything.

include(joinpath(@__DIR__, "pd_lb_common.jl"))

using LinearAlgebra: norm

const QUICK, OPT = pd_lb_options(ARGS;
    paper = (npart = 100_000, nbasis = collect(24:78), sweep_nbasis = 41,
        sweep_npart = round.(Int, 10 .^ (2:0.25:5)), seed = 1, knots = "uniform"),
    quick = (npart = 2000, nbasis = [24, 41, 78],
        sweep_npart = round.(Int, 10 .^ (2:0.25:3.25))))

# The right-hand side of `eq:velocity_ode` at the velocities `v` of `dist`, for the spline of
# `sdist` as it stands, with `ν = 1`.
function velocity_field(sdist, dist, v)
    A₁, A₂ = VlasovMethods.compute_coefficients(sdist, dist, v)
    fs = sdist.spline
    dfs = derivative(fs)
    return -(dfs.(v) ./ fs.(v) .+ A₁ .+ A₂ .* v)
end

# mean cell width of a cubic basis of `M` functions on the velocity domain, the cell width of the
# uniform knots
cell_width(M) = (last(VELOCITY_DOMAIN) - first(VELOCITY_DOMAIN)) / (M - ORDER + 1)

# The values of `f` at each of `points`: the points reached and their values. A point where `f`
# throws a `DomainError`, the model's own error, is skipped and its error printed; any other error
# passes through. The record `name` holds the points reached and their values as the datasets that
# `labels` names, and the first point that threw, where one did, as the attribute `stopped_at`.
function sweep(f, name, points, labels)
    reached = eltype(points)[]
    values = Float64[]
    stopped = (;)
    for p in points
        value = try
            f(p)
        catch e
            e isa DomainError || rethrow()
            @printf("  %s = %6d: the operator stops: %s\n", first(labels), p, e.msg)
            isempty(stopped) && (stopped = (; stopped_at = p))
            continue
        end
        push!(reached, p)
        push!(values, value)
        @printf("  %s = %6d: %s = %.4e\n", first(labels), p, last(labels), value)
    end
    write_record(name, merge(OPT, stopped); (Symbol.(labels) .=> (reached, values))...)
    return reached, values
end

@printf("pd_lb_fig1_2: %s run, %d particles, M = %s, seed %d, %s knots\n",
    QUICK ? "quick" : "paper", OPT.npart, OPT.nbasis, OPT.seed, OPT.knots)

dist = initial_distribution(NormalDistribution(), OPT.npart; seed = OPT.seed)
v = dist.particles.v[1, :]
M, norms = sweep("pd_lb_fig1.hdf5", OPT.nbasis, ("nbasis", "norm")) do M
    sdist = velocity_distribution(OPT.knots, v, M)
    project_Maxwellian(sdist)
    return norm(velocity_field(sdist, dist, v))
end
save_figure("pd_lb_fig1.pdf", plot_convergence(cell_width.(M), norms))

N, variances = sweep("pd_lb_fig2.hdf5", OPT.sweep_npart, ("npart", "variance")) do N
    sample = initial_distribution(NormalDistribution(), N; seed = OPT.seed)
    u = sample.particles.v[1, :]
    sdist = velocity_distribution(OPT.knots, u, OPT.sweep_nbasis)
    projection(u, sample, sdist)
    return sum(abs2, velocity_field(sdist, sample, u)) / N
end
save_figure("pd_lb_fig2.pdf", plot_convergence(1 ./ N, variances))

report_time()
