# The wall-projected cyclic bracket T′(f, g, h) = T̄(P f, P g, P h) of the spline Galerkin model,
# against the test's own forms and tables (`test/helpers/spline_galerkin.jl`) and against the
# rates of an independent implementation. The control of each conservation check is the
# `CyclicBracket` in the shifted gauge, which keeps the L² norm but neither the mass nor H.
using Test
using LinearAlgebra: dot, norm
using Random: Xoshiro
using SimpleSplines: GeneralMesh, MSplineBasis, nbasis
using PoissonSolvers: FFTWBasis
using VlasovMethods
using VlasovMethods: _spline_1d1v_rhs!, _spline_energy, _spline_mass

include(joinpath(@__DIR__, "..", "helpers", "spline_galerkin.jl"))

const WALL = (; bracket = WallProjectedBracket())
const SHIFTED = (; energy_gauge = ShiftedKineticEnergy())

field(model, A) = _spline_1d1v_rhs!(similar(A), model, A)
function wall_model(xb, vb, f; kwargs...)
    VlasovPoisson(
        TensorSplineDistribution(xb, vb, f), Potential(xb); kwargs...)
end

# the least `@allocated` of `n` warm calls of `f(args...; kw...)`
function min_allocated(n::Int, f::F, args::Vararg{Any, N}; kw...) where {F, N}
    f(args...; kw...)
    return minimum(_ -> (@allocated f(args...; kw...)), 1:n)
end
function min_allocated(f::F, args::Vararg{Any, N}; kw...) where {F, N}
    min_allocated(5, f, args...; kw...)
end

# 12 cells of [0, 4π) of unequal widths, and nv clamped cubic v-splines of [a, b]
function nonuniform_bases(T, a, b; nx = 12, nv = 20)
    L = T(4π)
    bp = collect(range(zero(T), L; length = nx + 1))
    bp[2:nx] .+= (L / nx) .* sin.(T(2π) .* (1:(nx - 1)) ./ nx)
    return PeriodicBSplineBasis(GeneralMesh(bp), 3),
    BSplineBasis(UniformMesh(nv - 3, T(a) .. T(b)), 3, Free())
end

# the test's own P: the x-mean of the two wall traces by the x-quadrature, off every coefficient
function project_walls(t, A)
    traces = t.X0' * (A[:, 1] .+ A[:, end])
    return A .- dot(t.wx, traces) / (2 * sum(t.wx))
end

# the test's own T̄
function cyclic_form(t, a, b, c)
    return (plain_form(t, a, b, c) + plain_form(t, b, c, a) + plain_form(t, c, a, b)) / 3
end

# the coefficients of h = φ + v²/2, with ∫φ dx = 0 on a nonuniform mesh
function hamiltonian(t, A)
    b = t.Mx * (A * t.iv)
    φ̂ = solve(t.solver, b .- (sum(b) / sum(t.ix)) .* t.ix)
    φ̂ = φ̂ .- dot(t.ix, φ̂) / sum(t.ix)
    return φ̂ * (t.Cv \ t.iv)' .+ (t.Cx \ t.ix) * (t.Cv \ t.kv)'
end

@testset "construction ($T)" for T in (Float64, Float32)
    xb, vb = spline_bases(T; nv = 20, V = 6)
    dist = TensorSplineDistribution(xb, vb, landau_state(T))
    @test VlasovPoisson(dist, Potential(xb)).bracket === CyclicBracket()
    for energy_gauge in (UnshiftedKineticEnergy(), ShiftedKineticEnergy())
        model = VlasovPoisson(dist, Potential(xb); energy_gauge, WALL...)
        @test model.bracket === WallProjectedBracket()
        @test model.energy_gauge === energy_gauge
    end
    @test_throws r"^TypeError: in keyword argument bracket" VlasovPoisson(
        dist, Potential(xb); bracket = :wall)

    # non-BSplineBasis velocity bases work with CyclicBracket and are refused by WallProjectedBracket
    for bad_vb in (
        MSplineBasis(UniformMesh(10, -T(4.5) .. T(4.5)), 3),
        RecombinedBSplineBasis(vb, Free(), Free()))
        bad_dist = TensorSplineDistribution(xb, bad_vb, landau_state(T))
        @test VlasovPoisson(bad_dist, Potential(xb)).bracket === CyclicBracket()
        @test_throws r"^ArgumentError: WallProjectedBracket requires the clamped Free\(\) velocity basis, a BSplineBasis; got a " VlasovPoisson(
            bad_dist, Potential(xb); WALL...)
    end

    # a grid model has no choice of the bracket
    grid = GridDistribution(zeros(T, 16, 16), (zero(T), T(4π)), (-T(6), T(6)))
    potential = Potential(FFTWBasis((zero(T), T(4π)), 16))
    @test VlasovPoisson(grid, potential).bracket === CyclicBracket()
    # ast-grep-ignore: test-throws-bare-type
    @test_throws MethodError VlasovPoisson(grid, potential; WALL...)

    # the parity methods step the cyclic bracket only
    model = VlasovPoisson(dist, Potential(xb); WALL...)
    for Method in (ParitySplitting, ParityMidpoint)
        @test_throws r"^ArgumentError: spline Parity\w+ steps the CyclicBracket; got a model with the WallProjectedBracket" Method(
            model, (0.0, 1.0), 0.1)
    end
end

@testset "field on [$a, $b] ($T)" for T in (Float64, Float32),
    (a, b) in ((-6, 6), (-5, 6))

    xb, vb = nonuniform_bases(T, a, b)
    t = spline_tables(xb, vb)
    A = T.(randn(Xoshiro(1), nbasis(xb), nbasis(vb)))
    model = wall_model(xb, vb, A; WALL...)
    Ȧ = field(model, A)
    @test eltype(Ȧ) === T
    load = t.Mx * Ȧ * t.Mv
    ĥ = hamiltonian(t, A)
    PA, Ph = project_walls(t, A), project_walls(t, ĥ)

    # the field is the averaged form of the three projected arguments
    for s in 1:5
        Ψ = T.(randn(Xoshiro(10 + s), size(A)...))
        PΨ = project_walls(t, Ψ)
        sc = abs(plain_form(t, PΨ, Ph, PA)) + abs(plain_form(t, Ph, PA, PΨ)) +
             abs(plain_form(t, PA, PΨ, Ph))
        @test abs(dot(Ψ, load) - cyclic_form(t, PΨ, Ph, PA)) ≤ 256eps(T) * sc
    end

    # the rates of the mass, of H and of ½ ∫∫ f² vanish for wall values of the size of f
    relative_rate(g, r) = abs(dot(g, r)) / (norm(g) * norm(r))
    unit = ones(T, size(A))
    for g in (unit, ĥ, A)
        @test relative_rate(g, load) ≤ 64eps(T)
    end
    cyclic = t.Mx * field(wall_model(xb, vb, A), A) * t.Mv
    @test relative_rate(unit, cyclic) ≥ 1e-3
    if a == -b
        shifted = t.Mx * field(wall_model(xb, vb, A; SHIFTED...), A) * t.Mv
        @test relative_rate(unit, shifted) ≥ 1e-3
        @test relative_rate(ĥ, shifted) ≥ 1e-3

        # the field does not depend on the gauge
        @test Ȧ == field(wall_model(xb, vb, A; SHIFTED..., WALL...), A)

        # where f vanishes on both walls, the field is that of the cyclic bracket in the shifted
        # gauge; it is not where f does not vanish there
        @test norm(load .- shifted) ≥ 0.01 * norm(shifted)
        C = copy(A)
        C[:, [1, end]] .= 0
        r = field(wall_model(xb, vb, C; SHIFTED...), C)
        @test norm(field(wall_model(xb, vb, C; WALL...), C) .- r) ≤ 1024eps(T) * norm(r)
    end
end

@testset "rate of an independent implementation" begin
    # Ȧ on 5 × 6 cubic splines of [0, 4π) × [-4.5, 4.5], from a code that shares nothing with the
    # package: its own B-splines, Gauß rule, dense potential solve and matrix of T̄. Computed in
    # Float64 with Julia 1.13.5 and `--check-bounds=auto`. The state has wall values of order one.
    A = [sin(3.0i + 2.0j) + 0.1i * j for i in 1:5, j in 1:6]
    reference = [15.80724393999911 -19.94624782117156 8.881752659145757 -0.022709653953638092 -11.992204970235978 18.920633212339176
                 2.2675110880159393 2.648943116492729 0.8993786990602064 -2.386912517845921 3.9065056368948468 -6.5853309782775735
                 -11.33607049932344 9.276734356632335 -2.1605125111364765 0.05515289188032564 6.920302791708687 -9.163522291843801
                 7.326948836635505 2.559067166978984 0.3004159616317045 0.18580503026546172 0.6229244963557758 4.254468145271933
                 1.4239085650373902 -14.010039620416057 1.9757559102142483 5.912072245461111 -17.310251478030242 10.812146487558417]
    xb, vb = spline_bases(Float64; nx = 5, nv = 6, V = 4.5)
    @test norm(field(wall_model(xb, vb, A; WALL...), A) .- reference) ≤
          1e-12 * norm(reference)
    @test norm(field(wall_model(xb, vb, A; SHIFTED...), A) .- reference) ≥
          0.1 * norm(reference)
end

@testset "residual and its derivative ($T)" for T in (Float64, Float32)
    xb, vb = nonuniform_bases(T, -6, 6)
    rng = Xoshiro(2)
    A, Y, W = (T.(randn(rng, nbasis(xb), nbasis(vb))) for _ in 1:3)
    model = wall_model(xb, vb, A; WALL...)
    τ, y, w = T(0.05), vec(Y), vec(W)
    F(z) = VlasovMethods._midpoint_residual!(similar(z), model, A, τ, z)

    # the workspace path has the field of `_spline_1d1v_rhs!`
    ref = y .- vec(A) .- τ .* vec(field(model, (A .+ Y) ./ 2))
    @test eltype(F(y)) === T
    @test norm(F(y) .- ref) ≤ 64eps(T) * norm(ref)

    # F is quadratic in y, so its central difference is its derivative up to round-off
    Jw = VlasovMethods._midpoint_jvp!(similar(w), model, A, τ, y, w)
    @test eltype(Jw) === T
    difference = (F(y .+ w) .- F(y .- w)) ./ 2
    @test norm(Jw .- difference) ≤ 64eps(T) * (norm(F(y .+ w)) + norm(F(y .- w)))
    cyclic = wall_model(xb, vb, A; SHIFTED...)
    @test norm(Jw .- VlasovMethods._midpoint_jvp!(similar(w), cyclic, A, τ, y, w)) ≥
          1e-3 * norm(Jw)

    # the derivative at the stored iterate is the plain one, and the projection allocates nothing
    ws = VlasovMethods._galerkin_midpoint_workspace(model)
    cache = VlasovMethods._midpoint_cache(A)
    r, Jv = similar(y), similar(w)
    VlasovMethods._midpoint_residual!(r, model, A, τ, y, cache, ws)
    @test VlasovMethods._midpoint_jvp!(Jv, model, A, τ, y, w, cache, ws) == Jw
    # skipped under coverage instrumentation or where a run forces `--check-bounds=yes`
    if Base.JLOptions().code_coverage == 0 && Base.JLOptions().check_bounds != 1
        @test min_allocated(
            VlasovMethods._midpoint_residual!, r, model, A, τ, y, cache, ws) == 0
        @test min_allocated(
            VlasovMethods._midpoint_jvp!, Jv, model, A, τ, y, w, cache, ws) == 0
        @test min_allocated(
            VlasovMethods._midpoint_jvp!, Jv, model, A, τ, y, w, nothing, ws) == 0
        # the control: the field that allocates its arrays
        @test min_allocated(field, model, A) ≥ sizeof(A)
    end
end

# Nonlinear Landau damping on [-4.5, 4.5], where f(±V) is 2.4e-5 at the start: the largest
# relative changes of the mass, of H and of ∫∫ f² over 150 steps of 0.1 with default arguments
@testset "implicit midpoint on a narrow velocity domain ($T)" for T in (Float64, Float32)
    xb, vb = spline_bases(T; nx = 16, nv = 32, V = 4.5)
    t = spline_tables(xb, vb)
    function drifts(; kwargs...)
        model = wall_model(xb, vb, landau_state(T, 0.5); kwargs...)
        A = model.distribution.coefficients
        @test minimum(abs, t.X0' * A[:, [1, end]]) ≥ 1e-6
        z, _ = galerkin_states(model, 150, T(0.1))
        @test size(z, 2) == 151
        states = [reshape(c, size(A)) for c in eachcol(z)]
        return map((
            S -> spline_M(t, S), S -> spline_H(t, S), S -> dot(S, t.Mx * S * t.Mv))) do g
            g₀ = g(states[1])
            maximum(abs(g(S) - g₀) for S in states) / abs(g₀)
        end
    end
    dM, dH, dC = drifts(; WALL...)
    @test dM ≤ 64eps(T)
    @test dH ≤ 256eps(T)
    @test dC ≤ 256eps(T)

    # the control: the cyclic bracket in the shifted gauge keeps the L² norm only
    dM, dH, dC = drifts(; SHIFTED...)
    @test dM ≥ 1e-5
    @test dH ≥ 1e-4
    @test dC ≤ 256eps(T)
end

@testset "reported energy" begin
    # both energies of the model are kept, because the mass is
    xb, vb = spline_bases(Float64; nx = 16, nv = 32, V = 4.5)
    for energy_gauge in (UnshiftedKineticEnergy(), ShiftedKineticEnergy())
        model = wall_model(xb, vb, landau_state(Float64, 0.5); energy_gauge, WALL...)
        A = copy(model.distribution.coefficients)
        E, M = _spline_energy(model, A), _spline_mass(model, A)
        run!(GalerkinMidpoint(model, (0, 2), 0.1; tol = 64eps()), tempname(;
            suffix = ".hdf5"))
        B = model.distribution.coefficients
        @test B != A
        @test abs(_spline_energy(model, B) - E) ≤ 256eps() * abs(E)
        @test abs(_spline_mass(model, B) - M) ≤ 64eps() * abs(M)
    end
end
