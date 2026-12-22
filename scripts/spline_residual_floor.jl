# Probe: the least residual that the midpoint solves of the spline `GalerkinMidpoint` and
# `ParityMidpoint` reach against the noise N that sets their round-off floor 4 N.
#
# For each case, `least` is the least ‖F‖₂ of 14 Newton iterations with no stop, `noise` is the
# round-off N that the step measures at its start, both in units of eps(T) ‖A‖₂, and `ratio` is
# `least / noise`. A target 4 N is reachable where the ratio is below 4. A solve whose least
# residual is above √eps(T) ‖A‖₂, the upper bound of the floor, has not converged; its row is
# marked and does not count. The script throws after the table where a converged row has a ratio
# of 4 or more.
# The state is (1 + 0.5 cos(x/2)) e^{-v²/2}/√(2π) on nx × nv cubic splines of [0, 4π) × [-6, 6].
# The steps are 0.05 and 0.5, and only 0.05 on 64 × 128 splines. `ParityMidpoint` steps the
# `CyclicBracket` only.
# Run, from the repository root:
#   julia --startup-file=no --project=scripts scripts/spline_residual_floor.jl
using LinearAlgebra, Printf
using PoissonSolvers: Potential
using SimpleSplines: BSplineBasis, Free, PeriodicBSplineBasis, UniformMesh, (..)
using VlasovMethods
using VlasovMethods: GeometricSolvers, parity_split, _galerkin_midpoint_workspace,
                     _hamiltonian_shift, _hamiltonian_values, _midpoint_cache,
                     _midpoint_jvp!,
                     _midpoint_noise!, _midpoint_residual!, _pack_even_mat,
                     _spline_parity_field,
                     _spline_parity_midpoint_noise, _spline_potential, _unpack_even_mat

BLAS.set_num_threads(1)

function spline_model(T, nx, nv, energy_gauge, bracket)
    xb = PeriodicBSplineBasis(UniformMesh(nx, zero(T) .. T(4π)), 3)
    vb = BSplineBasis(UniformMesh(nv - 3, -T(6) .. T(6)), 3, Free())
    f0(x, v) = (1 + T(0.5) * cos(x / 2)) * exp(-v^2 / 2) / sqrt(T(2π))
    dist = TensorSplineDistribution(xb, vb, f0)
    return VlasovPoisson(dist, Potential(xb); energy_gauge, bracket)
end

# the least ‖F‖₂ of 14 Newton–GMRES iterations from x with no stop
function least_residual(F!, jvp!, x)
    T = eltype(x)
    norms = T[]
    residual!(r, y, p) = (F!(r, y); push!(norms, norm(r)); r)
    newton = GeometricSolvers.Newton(;
        linsolve = GeometricSolvers.GMRES(;
            maxiter = 100, forcing = GeometricSolvers.FixedForcing(T(1e-3))),
        jacobian = GeometricSolvers.JVPFunction(jvp!))
    options = GeometricSolvers.Options(T; f_abstol = 0, f_reltol = 0, x_reltol = 0,
        rate_test = false, max_iterations = 14)
    GeometricSolvers.solve(GeometricSolvers.NonlinearProblem(residual!), x, newton; options)
    return minimum(norms)
end

function galerkin_floor(model, τ)
    A = model.distribution.coefficients
    ws, cache = _galerkin_midpoint_workspace(model), _midpoint_cache(A)
    copyto!(ws.A, A)
    copyto!(ws.y_guess, A)
    noise = _midpoint_noise!(ws, model, τ)
    F!(r, y) = _midpoint_residual!(r, model, A, τ, y, cache, ws)
    jvp!(Jv, y, w, p) = _midpoint_jvp!(Jv, model, A, τ, y, w, cache, ws)
    return least_residual(F!, jvp!, copy(vec(A))), noise
end

# The residual of the even midpoint coefficients that `ParityMidpoint` solves. It is a cubic
# polynomial, so the five-point difference of step 1 is its derivative up to round-off.
function parity_floor(model, τ)
    dist = model.distribution
    A = dist.coefficients
    nx, nv = size(A)
    nh = cld(nv, 2)
    F0 = zero(A)
    fp, fm = parity_split(A, F0)
    function F!(r, x)
        y = _unpack_even_mat(reshape(x, nx, nh), nv)
        g = F0 .+ y
        hg = _hamiltonian_values(dist, _spline_potential(model, g), true, _hamiltonian_shift(model))
        f̄m = fm .+ (τ / 2) .* _spline_parity_field(model, hg, g)
        R = 2 .* (y .- fp) .- τ .* _spline_parity_field(model, hg, f̄m)
        return copyto!(r, view(R, :, 1:nh))
    end
    F(x) = F!(similar(x), x)
    function jvp!(Jv, x, w, p)
        Jv .= (8 .* (F(x .+ w) .- F(x .- w)) .- (F(x .+ 2 .* w) .- F(x .- 2 .* w))) ./ 12
        return Jv
    end
    least = least_residual(F!, jvp!, vec(_pack_even_mat(fp)))
    return least, _spline_parity_midpoint_noise(model, F0, fp, fm, τ)
end

function main()
    @printf("%-16s %-8s %-9s %-9s %-14s %5s  %9s %9s %6s\n", "method", "T", "mesh",
        "gauge", "bracket", "τ", "least", "noise", "ratio")
    galerkin = (
        "GalerkinMidpoint", galerkin_floor, (CyclicBracket(), WallProjectedBracket()))
    parity = ("ParityMidpoint", parity_floor, (CyclicBracket(),))
    worst = 0.0
    for (method, floor_of, brackets) in (galerkin, parity),
        T in (Float64, Float32), (nx, nv) in ((16, 32), (32, 64), (64, 128)),
        (gauge, energy_gauge) in (("shifted", ShiftedKineticEnergy()),
            ("unshifted", UnshiftedKineticEnergy())),
        bracket in brackets, τ in (nx == 64 ? (0.05,) : (0.05, 0.5))
        model = spline_model(T, nx, nv, energy_gauge, bracket)
        unit = eps(T) * norm(model.distribution.coefficients)
        least, noise = floor_of(model, T(τ))
        converged = least ≤ unit / sqrt(eps(T))
        ratio = least / noise
        mark = converged ? "" : "  not converged"
        form = bracket isa CyclicBracket ? "cyclic" : "wall-projected"
        @printf("%-16s %-8s %-9s %-9s %-14s %5.2f  %9.3g %9.3g %6.2f%s\n", method, T,
            "$nx×$nv", gauge, form, τ, least / unit, noise / unit, ratio, mark)
        flush(stdout)
        converged && (worst = max(worst, ratio))
    end
    @printf("largest ratio of a converged row: %.2f\n", worst)
    worst < 4 || error("a converged row has a least residual above the floor 4 N")
    return nothing
end

main()
