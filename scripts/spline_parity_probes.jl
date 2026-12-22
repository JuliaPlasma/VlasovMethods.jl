# Structural probes for the 1D1V spline parity formulation: (1) constant Galilean shift
# `u0 = P / M` on a drifted symmetric two-stream distribution and an asymmetric bump-on-tail
# distribution, measuring initial odd-part fraction and singular-value decay / rank growth in
# laboratory vs centre-of-momentum (`w = v - u0`) frames; and (2) 1D de Rham momentum self-force
# comparison between the `C²` cubic spline Poisson solver and the compatible triple
# `(φ_h ∈ V_x^3, E_h ∈ V_x^2, ρ_h - ρ̄ ∈ V_x^1)` on a warped nonuniform periodic x-mesh. Run from
# the repository root:
#
#   julia --project=scripts scripts/spline_parity_probes.jl [--results-dir dir] [--runs-dir dir]
#
# Each frame of probe (1) steps in the shifted gauge and holds the largest change over the steps,
# relative to the absolute initial value, of three quantities: `energy_drift` of the physical energy
# `H`, `evolved_energy_drift` of the evolved energy `H̃ = H - (V²/2) M` and `mass_drift` of the mass
# `M`. The record, with machine and package metadata, goes to `--results-dir` as
# `spline_parity_probes.toml`.

include(joinpath(@__DIR__, "options.jl"))

using LinearAlgebra
using PoissonSolvers: PoissonSolverSpline, Potential, solve
using SimpleSplines: BSplineBasis, Free, GeneralMesh, PeriodicBSplineBasis,
                     SplineQuadrature, UniformMesh, (..), basis_index, basis_integrals,
                     basis_values, evaluate_all!, local_width, nbasis, quadrature_nodes,
                     quadrature_weights
using TOML
using VlasovMethods
using VlasovMethods: _spline_parity_step

"The options of the driver from the command line `args`: the two output directories alone."
driver_options(args) = parse_arguments(args)

"The file name of the record in `--results-dir`."
const RECORD = "spline_parity_probes.toml"

# The packages whose code the probes run, by the names the record gives their versions under.
const PACKAGES = ["VlasovMethods", "SimpleSplines", "PoissonSolvers", "GeometricSolvers"]

# Evaluate all basis functions of `b` (derivative order `deriv`) at `nodes` as an `nbasis × nq` matrix.
function evaluate_all_mat(b, nodes, deriv)
    nb = nbasis(b)
    nq = length(nodes)
    M = zeros(eltype(b), nb, nq)
    w = zeros(eltype(b), local_width(b))
    for (k, x) in enumerate(nodes)
        j0 = evaluate_all!(w, b, x, deriv)
        for (t, val) in pairs(w)
            M[basis_index(b, j0 + t - 1), k] += val
        end
    end
    return M
end

# Mean velocity `u0 = P / M` from spline moments of the coefficient matrix `A`.
function moment_velocity(space, A)
    ix = basis_integrals(space.xquadrature)
    qv = space.vquadrature
    iv = basis_integrals(qv)
    pv = basis_values(qv, 0) * (quadrature_weights(qv) .* quadrature_nodes(qv))
    return dot(ix, A * pv) / dot(ix, A * iv)
end

# Relative L² norm of the velocity-odd part `(A - R_v A) / 2` in the mass matrices of `space`.
function odd_fraction(space, A)
    A_odd = (A .- A[:, end:-1:1]) ./ 2
    return norm(space.Ux * A_odd * space.Uv') / norm(space.Ux * A * space.Uv')
end

# The larger, for the mass and the two energies, of `drifts` and of the change of the invariants
# `now` from `start`, relative to `|start|`.
function largest_drifts(drifts, start, now)
    names = keys(drifts)
    return map((d, q0, q) -> max(d, abs(q - q0) / abs(q0)), drifts, start[names], now[names])
end

# Evolve `f_fn` for `steps` steps of size `τ` using full-order shifted spline `ParitySplitting`,
# recording odd fraction, singular values, numerical rank (`σ > 1e-4 σ_1`), the drifts of the
# physical energy, the evolved energy and the mass, and the state change.
function evolve_frame(xb, vb, space, f_fn, steps, τ)
    dist = TensorSplineDistribution(xb, vb, f_fn)
    A0 = copy(dist.coefficients)
    model = VlasovPoisson(dist, Potential(xb); energy_gauge = ShiftedKineticEnergy())
    ps = ParitySplitting(model, (0.0, steps * τ), τ)
    F0 = repeat(permutedims(ps.background), size(A0, 1), 1)
    fp, fm = parity_split(A0, ps.background)

    start = invariants(model, A0)
    drifts = (mass = 0.0, energy = 0.0, evolved_energy = 0.0)
    for _ in 1:steps
        fp, fm = _spline_parity_step(ps, F0, fp, fm, τ)
        A_cur = parity_merge(ps.background, fp, fm)
        drifts = largest_drifts(drifts, start, invariants(model, A_cur))
    end
    A1 = parity_merge(ps.background, fp, fm)

    Ux = Matrix(space.Ux)
    Uv = Matrix(space.Uv)
    σ0 = svdvals(Ux * A0 * Uv')
    σ1 = svdvals(Ux * A1 * Uv')
    rank_tol = 1e-4
    r0 = count(s -> s > rank_tol * first(σ0), σ0)
    r1 = count(s -> s > rank_tol * first(σ1), σ1)
    state_change = norm(Ux * (A1 .- A0) * Uv') / norm(Ux * A0 * Uv')

    return Dict{String, Any}(
        "odd_frac_initial" => odd_fraction(space, A0),
        "odd_frac_final" => odd_fraction(space, A1),
        "rank_initial" => r0,
        "rank_final" => r1,
        "singular_values_initial" => collect(σ0),
        "singular_values_final" => collect(σ1),
        "energy_drift" => drifts.energy,
        "evolved_energy_drift" => drifts.evolved_energy,
        "mass_drift" => drifts.mass,
        "state_change" => state_change)
end

"""
    drifting_beam_probe(; nx = 32, ncv = 125, V = 10.0, steps = 20, τ = 0.025) -> Dict

Compute the constant Galilean shift `u0 = P / M` from spline moments on a drifted symmetric
two-stream (`v_d = 1.5`) and an asymmetric bump-on-tail (`0.9 M(v) + 0.1 M_{0.5}(v - 4.5)`), and
compare odd-part fraction and singular-value / rank evolution in laboratory vs centre-of-momentum
(`w = v - u0`) frames. The centre-of-momentum distribution samples the laboratory one on
`[-V + u0, V + u0]`, so the frames compare only where both distributions are negligible at `±V`,
as at the default `V = 10.0`.
"""
function drifting_beam_probe(; nx = 32, ncv = 125, V = 10.0, steps = 20, τ = 0.025)
    nx ≥ 4 || throw(ArgumentError("drifting_beam_probe needs nx ≥ 4; got $nx"))
    ncv ≥ 1 || throw(ArgumentError("drifting_beam_probe needs ncv ≥ 1; got $ncv"))
    V > 0 || throw(ArgumentError("drifting_beam_probe needs V > 0; got $V"))
    steps ≥ 1 || throw(ArgumentError("drifting_beam_probe needs steps ≥ 1; got $steps"))
    τ > 0 || throw(ArgumentError("drifting_beam_probe needs τ > 0; got $τ"))

    L = 2π / 0.3
    Vf = Float64(V)
    τf = Float64(τ)
    xb = PeriodicBSplineBasis(UniformMesh(nx, 0.0 .. L), 3)
    vb = BSplineBasis(UniformMesh(ncv, -Vf .. Vf), 3, Free())
    space = SplineFactorSpace(xb, vb)

    ts_lab(x, v) = (1 + 0.01 * cos(0.3 * x)) *
                   (exp(-(v - 1.5 - 2.0)^2 / 2) + exp(-(v - 1.5 + 2.0)^2 / 2)) /
                   (2 * sqrt(2π))
    u_ts = moment_velocity(space, TensorSplineDistribution(xb, vb, ts_lab).coefficients)
    ts_com(x, w) = ts_lab(x, w + u_ts)
    u_ts_com = moment_velocity(space, TensorSplineDistribution(xb, vb, ts_com).coefficients)
    ts_lab_res = evolve_frame(xb, vb, space, ts_lab, steps, τf)
    ts_com_res = evolve_frame(xb, vb, space, ts_com, steps, τf)

    bot_lab(x, v) = (1 + 0.04 * cos(0.3 * x)) *
                    (0.9 * exp(-v^2 / 2) / sqrt(2π) +
                     0.1 * exp(-(v - 4.5)^2 / (2 * 0.5^2)) / (0.5 * sqrt(2π)))
    u_bot = moment_velocity(space, TensorSplineDistribution(xb, vb, bot_lab).coefficients)
    bot_com(x, w) = bot_lab(x, w + u_bot)
    u_bot_com = moment_velocity(space, TensorSplineDistribution(xb, vb, bot_com).coefficients)
    bot_lab_res = evolve_frame(xb, vb, space, bot_lab, steps, τf)
    bot_com_res = evolve_frame(xb, vb, space, bot_com, steps, τf)

    return Dict{String, Any}(
        "nx" => Int(nx),
        "ncv" => Int(ncv),
        "V" => Vf,
        "steps" => Int(steps),
        "tstep" => τf,
        "drifted_two_stream" => Dict{String, Any}(
            "u0" => u_ts,
            "u_com" => u_ts_com,
            "odd_frac_lab" => ts_lab_res["odd_frac_initial"],
            "odd_frac_com" => ts_com_res["odd_frac_initial"],
            "lab" => ts_lab_res,
            "com" => ts_com_res),
        "bump_on_tail" => Dict{String, Any}(
            "u0" => u_bot,
            "u_com" => u_bot_com,
            "odd_frac_lab" => bot_lab_res["odd_frac_initial"],
            "odd_frac_com" => bot_com_res["odd_frac_initial"],
            "lab" => bot_lab_res,
            "com" => bot_com_res))
end

"""
    nonuniform_derham_probe(; nx = 16, warp = 0.25) -> Dict

Compare the discrete momentum self-force `∫ ρ_h φ_h' dx` of the `C²` cubic spline Poisson solver
on a warped periodic x-mesh (`warp * (L / nx) * sin(2π k / nx)`) against the 1D de Rham compatible
triple `(φ_h ∈ V_x^3, E_h = -φ_h' ∈ V_x^2, ρ_h - ρ̄ ∈ V_x^1)` solving `-φ_h'' = ρ_h - ρ̄` strongly.
"""
function nonuniform_derham_probe(; nx = 16, warp = 0.25)
    nx ≥ 4 || throw(ArgumentError("nonuniform_derham_probe needs nx ≥ 4; got $nx"))
    0 ≤ warp < 0.5 ||
        throw(ArgumentError("nonuniform_derham_probe needs 0 ≤ warp < 0.5; got $warp"))

    L = 4π
    warp_f = Float64(warp)
    bp = collect(range(0.0, L; length = nx + 1))
    bp[2:nx] .+= (L / nx) * warp_f .* sin.(2π .* (1:(nx - 1)) ./ nx)

    xb3 = PeriodicBSplineBasis(GeneralMesh(bp), 3)
    xb1 = PeriodicBSplineBasis(GeneralMesh(bp), 1)
    q3 = SplineQuadrature(xb3)
    xn = quadrature_nodes(q3)
    wn = quadrature_weights(q3)
    X0_3, X1_3 = basis_values(q3, 0), basis_values(q3, 1)
    M3 = X0_3 * (wn .* X0_3')
    ι3 = basis_integrals(q3)
    ρfun(x) = 1.0 + 0.3 * cos(x / 2) + 0.15 * sin(x) + 0.08 * cos(1.5 * x - 0.4)

    b3 = X0_3 * (wn .* ρfun.(xn))
    c_ρ3 = M3 \ b3
    b3 .-= (sum(b3) / L) .* ι3
    c_φ3 = solve(PoissonSolverSpline(xb3), b3)
    force_C2 = sum(wn .* (X0_3' * c_ρ3) .* (X1_3' * c_φ3))

    B3_2 = basis_values(q3, 2)
    B1_0 = evaluate_all_mat(xb1, xn, 0)
    M1 = B1_0 * (wn .* B1_0')
    ρvals = ρfun.(xn)
    ρbar = sum(wn .* ρvals) / L
    c_ρ1 = M1 \ (B1_0 * (wn .* (ρvals .- ρbar)))
    A_dr = -(B1_0 * (wn .* B3_2'))
    rhs_dr = M1 * c_ρ1
    A_aug = copy(A_dr)
    A_aug[end, :] .= ι3
    rhs_aug = copy(rhs_dr)
    rhs_aug[end] = 0.0
    c_φ_dr = A_aug \ rhs_aug
    ρ1_nodes = (B1_0' * c_ρ1) .+ ρbar
    strong_res = norm((B3_2' * c_φ_dr) .+ (ρ1_nodes .- ρbar)) / norm(ρ1_nodes .- ρbar)
    force_deRham = sum(wn .* ρ1_nodes .* (X1_3' * c_φ_dr))

    return Dict{String, Any}(
        "nx" => Int(nx),
        "warp" => warp_f,
        "force_C2" => force_C2,
        "strong_res" => strong_res,
        "force_deRham" => force_deRham)
end

# The version of each package of `PACKAGES`, read from the loaded modules.
function package_versions()
    modules = Dict(id.name => m for (id, m) in Base.loaded_modules)
    return Dict{String, Any}(name => string(pkgversion(modules[name])) for name in PACKAGES)
end

"""
    probes_record(; nx = 32, ncv = 125, V = 10.0, steps = 20, τ = 0.025,
                  derham_nx = 16, warp = 0.25) -> Dict

Run both structural probes and return a TOML-serialisable dictionary with machine and package
metadata.
"""
function probes_record(; nx = 32, ncv = 125, V = 10.0, steps = 20, τ = 0.025,
        derham_nx = 16, warp = 0.25)
    return Dict{String, Any}(
        "julia_version" => string(VERSION),
        "threads" => Threads.nthreads(),
        "blas_threads" => LinearAlgebra.BLAS.get_num_threads(),
        "load_average" => collect(Sys.loadavg()),
        "packages" => package_versions(),
        "drifting_beam" => drifting_beam_probe(; nx, ncv, V, steps, τ),
        "nonuniform_derham" => nonuniform_derham_probe(; nx = derham_nx, warp))
end

"""
    write_record(dir, record) -> String

Write the dictionary `record` as TOML to `joinpath(dir, RECORD)`, replacing any existing file,
and return the path.
"""
function write_record(dir, record)
    path = joinpath(dir, RECORD)
    open(path, "w") do io
        TOML.print(io, record)
    end
    return path
end

function main(options)
    record = probes_record()
    path = write_record(options.results_dir, record)
    db = record["drifting_beam"]
    ts = db["drifted_two_stream"]
    bot = db["bump_on_tail"]
    dr = record["nonuniform_derham"]
    println("drifted_two_stream: u0=", ts["u0"],
        ", odd_frac_lab=", ts["odd_frac_lab"], ", odd_frac_com=", ts["odd_frac_com"])
    println("bump_on_tail: u0=", bot["u0"],
        ", odd_frac_lab=", bot["odd_frac_lab"], ", odd_frac_com=", bot["odd_frac_com"])
    println("nonuniform_derham: force_C2=", dr["force_C2"],
        ", strong_res=", dr["strong_res"], ", force_deRham=", dr["force_deRham"])
    println("  wrote ", path)
    return nothing
end

# The test of this script includes it, so `main` runs only when the file is the program.
if abspath(PROGRAM_FILE) == @__FILE__
    main(driver_options(ARGS))
end
