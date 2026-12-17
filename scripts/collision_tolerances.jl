# The error estimates behind the tolerances of the Mehler check of `lenard_bernstein.jl` and of
# the rate check of `landau.jl`, and the controls that the derived bounds must reject.
#
#   julia --startup-file=no --project=scripts scripts/collision_tolerances.jl [part ...]
#
# Each argument selects one part: `mehler-dougherty-0.4`, `mehler-jeyakumar-0.4`,
# `mehler-dougherty-0.2`, `mehler-jeyakumar-0.2` (bracket and final time) or `landau`; with no
# argument the script runs every part. The parts are independent, so they can run in processes
# of their own.
#
# Mehler check (`lenard_bernstein.jl --discretisation spline --case skewed-bimodal`, at the
# transient horizon `0.4` and at the `0.2` of `--quick`): for each bracket, the run at the
# defaults (39 cubic basis functions on (-5.5, 6.5), `h = 2e-2`), the run at `h / 2`, the run on
# the mesh of half the cell width (75 basis functions), and the run on the wider domain
# (-7.5, 8.5) at the same cell width (51 basis functions). The midpoint and AVF steps are of
# second order in time and the cubic splines of fourth order in the cell width, so the Richardson
# estimates of these two error parts are `e_t = (4/3)·|q(h) − q(h/2)|` and
# `e_x = (16/15)·|q(M) − q(M')|`. The truncation of the velocity domain decays faster than any
# power of its width, so its estimate is `e_L = |q(L) − q(L')|`. `q` is the final density in the
# `L²` norm for the `L²` error, and the `κ₃` and `κ₄` rates as differences relative to their closed
# forms. The derived bound is `2·(e_t + e_x + e_L)`, the factor 2 for the asymptotic estimates.
#
# Rate check (`landau.jl --gamma 0 --rate-check`): for each method, the three rates at the
# resolution of the check (aligned: 60 × 60 lattice, 16 cells per axis; rotated: 40 × 40, 12
# cells), on `3/4` of the cells per axis (12 and 9), and, for the particle methods, on twice the
# lattice points per axis, all on the same domains. Finer cells are no option: the stacked `K` of
# `particle-spline` falls below the rank `M − 1` at 24 cells (K176). The quadratic splines give
# the entropy gradient to second order in the cell width `h`, so the cell part of the error of a
# rate is `|λ(h) − λ(ρh)| / (ρ² − 1)` with `ρ = 4/3`; the lattice quadrature of the Gaussian
# weights converges faster than any power, so its part is `|λ(n) − λ(2n)|`. The estimate is their
# sum relative to `8`, and the derived bound twice the largest estimate.
#
# Each control must lie outside the bound it is checked against: the Mehler density of the other
# bracket's `ν_eff` for the `L²` error, the closed forms `2ν_eff` and `5ν_eff` for the cumulant
# rates, and the control `4` for the Landau rates.

module MPLB
include(joinpath(@__DIR__, "lenard_bernstein.jl"))
end

module LandauDriver
include(joinpath(@__DIR__, "landau.jl"))
end

using Printf
using VlasovMethods

const BRACKETS = Dict("dougherty" => DoughertyBracket(), "jeyakumar" => JeyakumarBracket())
const WIDE_DOMAIN = (-7.5, 8.5)

function mehler_run(bracket, nbasis, tstep, final_time; vdomain = (-5.5, 6.5))
    case = merge(MPLB.CASES["skewed-bimodal"], (; spline_vdomain = vdomain))
    options = (; nbasis, tstep, final_time, nu = 1.0, maxiters = 200)
    return MPLB.march_spline(case, bracket, options; record = "unused.hdf5")
end

function mehler_quantities(run, method_name, nu_method)
    d = run.diagnostics
    example = MPLB.CASES["skewed-bimodal"].example
    ν = MPLB.effective_nu(nu_method, 1.0, first(d.mass), first(d.temperature))
    err = density_errors(run.sdist, v -> mehler_density(example, v, last(run.t); ν))
    ν_eff = MPLB.effective_nu(method_name, 1.0, first(d.mass), first(d.temperature))
    return (;
        L2 = err.L2, r3 = decay_rate(run.t, d.kappa3), r4 = decay_rate(run.t, d.kappa4),
        ν_eff)
end

l2_between(a, b) = density_errors(a.sdist, v -> evaluate(b.sdist, 0.0, v)).L2

function mehler_part(name, final_time)
    bracket = BRACKETS[name]
    base = mehler_run(bracket, 39, 2e-2, final_time)
    half_step = mehler_run(bracket, 39, 1e-2, final_time)
    fine_mesh = mehler_run(bracket, 75, 2e-2, final_time)
    wide = mehler_run(bracket, 51, 2e-2, final_time; vdomain = WIDE_DOMAIN)
    q, qt, qx, qL = (mehler_quantities(r, name, name) for r in (base, half_step, fine_mesh, wide))
    other = name == "dougherty" ? "jeyakumar" : "dougherty"
    control_l2 = mehler_quantities(base, name, other).L2

    e_t = 4 / 3 * l2_between(base, half_step)
    e_x = 16 / 15 * l2_between(base, fine_mesh)
    e_L = l2_between(base, wide)
    l2_bound = 2 * (e_t + e_x + e_L)
    rate_bound = maximum((
        (q.r3, qt.r3, qx.r3, qL.r3, 3), (q.r4, qt.r4, qx.r4, qL.r4, 4))) do x
        r, rt, rx, rL, m = x
        2 * (4 / 3 * abs(r - rt) + 16 / 15 * abs(r - rx) + abs(r - rL)) / (m * q.ν_eff)
    end
    d3 = abs(q.r3 - 3q.ν_eff) / (3q.ν_eff)
    d4 = abs(q.r4 - 4q.ν_eff) / (4q.ν_eff)
    c3 = abs(q.r3 - 2q.ν_eff) / (2q.ν_eff)
    c4 = abs(q.r4 - 5q.ν_eff) / (5q.ν_eff)
    @printf("%s, t = %g: L2 error %.3e; e_t %.3e, e_x %.3e, e_L %.3e; derived L2 bound %.3e; control L2 %.3e\n",
        name, final_time, q.L2, e_t, e_x, e_L, l2_bound, control_l2)
    @printf("%s, t = %g: rate differences κ₃ %.3e, κ₄ %.3e; derived rate bound %.3e; controls %.3e, %.3e\n",
        name, final_time, d3, d4, rate_bound, c3, c4)
    return nothing
end

function landau_rates(method, lattice, ncell, extent, domain, example)
    L = LandauDriver
    if method == "spline"
        sd = L.landau_spline(ncell, domain)
        initialize!(sd, example)
        model = Landau(sd, CollisionEntropy(sd); γ = 0, ν = 1.0, formulation = :sparsified)
        return L.spline_moment_rates(model, sd)
    end
    dist = L.weighted_lattice(example, lattice, extent)
    ent = CollisionEntropy(L.landau_spline(ncell, domain))
    model = method == "pairwise" ? PairwiseLandau(dist, ent; γ = 0, ν = 1.0) :
            Landau(dist, ent; γ = 0, ν = 1.0)
    return L.particle_moment_rates(model, dist)
end

function landau_part()
    L = LandauDriver
    aligned = AnisotropicBiMaxwellian(0.5, 0.3)
    rotated = AnisotropicBiMaxwellian(0.5, 0.3; mean = (0.15, -0.1), angle = π / 6)
    ρ = 4 / 3
    bounds = Float64[]
    for method in L.METHOD_NAMES
        # The base, the coarser cells and, for the particle methods, the denser lattice.
        sets = ((L.RATE_LATTICE, L.RATE_NCELL, L.RATE_EXTENT, L.RATE_DOMAIN, aligned),
            (L.ROTATED_LATTICE, L.ROTATED_NCELL,
                L.ROTATED_EXTENT, L.ROTATED_DOMAIN, rotated))
        λ = map(sets) do (n, m, extent, domain, example)
            base = landau_rates(method, n, m, extent, domain, example)
            coarse = landau_rates(method, n, round(Int, m / ρ), extent, domain, example)
            dense = method == "spline" ? base :
                    landau_rates(method, 2n, m, extent, domain, example)
            (base, coarse, dense)
        end
        (a, ac, ad), (r, rc, rd) = λ
        rows = (("aligned", -a.rate_diag, -ac.rate_diag, -ad.rate_diag),
            ("rotated", -r.rate_diag, -rc.rate_diag, -rd.rate_diag),
            ("shear", -r.rate_shear, -rc.rate_shear, -rd.rate_shear))
        estimates = [(abs(x - xc) / (ρ^2 - 1) + abs(x - xd)) / 8 for (_, x, xc, xd) in rows]
        differences = [abs(x - 8) / 8 for (_, x, _, _) in rows]
        bound = 2 * maximum(estimates)
        control = minimum(abs(x - 4) / 4 for (_, x, _, _) in rows)
        for ((label, x, xc, xd), e, dif) in zip(rows, estimates, differences)
            @printf("%s %s: λ %.6f, coarser cells %.6f, denser lattice %.6f, estimate %.3e, difference to 8 %.3e\n",
                method, label, x, xc, xd, e, dif)
        end
        @printf("%s: derived bound %.3e, largest difference %.3e, smallest control difference %.3e\n",
            method, bound, maximum(differences), control)
        push!(bounds, bound)
    end
    @printf("Landau rates: derived bound %.3e\n", maximum(bounds))
    return nothing
end

const PARTS = ["mehler-dougherty-0.4", "mehler-jeyakumar-0.4", "mehler-dougherty-0.2",
    "mehler-jeyakumar-0.2", "landau"]

for part in (isempty(ARGS) ? PARTS : ARGS)
    part in PARTS || throw(ArgumentError("unknown part `$(part)`; the parts are " *
                        join(PARTS, ", ")))
    if part == "landau"
        landau_part()
    else
        _, name, final_time = split(part, "-")
        mehler_part(String(name), parse(Float64, final_time))
    end
end
