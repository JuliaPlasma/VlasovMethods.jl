using LinearAlgebra: I, norm, tr
using PoissonSolvers: FFTWBasis, Potential
using Random: Xoshiro, randn
using SimpleSplines: BSplineBasis, PeriodicBSplineBasis, UniformMesh, Free, (..),
                     quadrature_nodes, quadrature_weights
using Test
using VlasovMethods
using VlasovMethods: LowRankFields1D1V, SplineLowRankFields1D1V, orthonormalize_x,
                     orthonormalize_v

const VM = VlasovMethods

# Projector splitting with implicit-midpoint substeps on a state of a spline factor space. Its
# oracles are the dense averaged bracket of the spline Galerkin model for the factored fields,
# the K-field of the spline workspace at the gradient of the Hamiltonian, the central difference
# for the products, the energy of the spline model and the L² norm in the mass matrices, the
# plain-gradient control that does not keep the energy, the orders and the symmetry of Strang by
# successive steps, and the refusals of the step.
#
# The fields are compared on the cubic space of 16 × 97 cells of [0, 4π) × [−25, 25] at
# standard-normal factors, whose f is of order one at v = ±25: an identity of the form at one
# state takes no step and no boundary value. The steps run on the cubic space of 8 × 29 cells of
# [0, 4π) × [−10, 10], where the projected state has |f(±10)| of about 2e-7 of its peak; the
# energy argument needs no boundary value, because the averaged form is totally antisymmetric on
# the clamped basis. The drift of the energy grows with the largest kinetic gradient v²/2, so the
# steps do not run on [−25, 25].

const PRECISIONS = (Float64, Float32)

rel(a, b) = norm(a .- b) / norm(b)
draw(rng, T, dims...) = T.(randn(rng, dims...))
dense(Y) = Y.X * Y.S * Y.V'
factors(Y) = (copy(Y.X), copy(Y.S), copy(Y.V))
unchanged(Y, F) = Y.X == F[1] && Y.S == F[2] && Y.V == F[3]
eltypes_are(Y, T) = eltype(Y.X) === eltype(Y.S) === eltype(Y.V) === T

# the cubic space of nxc periodic x cells of [0, 4π) and nvc clamped v cells of [−vmax, vmax]
function spline_problem(T, nxc, nvc, vmax)
    xb = PeriodicBSplineBasis(UniformMesh(nxc, zero(T) .. T(4π)), 3)
    vb = BSplineBasis(UniformMesh(nvc, T(-vmax) .. T(vmax)), 3, Free())
    space = SplineFactorSpace(xb, vb)
    return (xb = xb, vb = vb, space = space, w = SplineLowRankFields1D1V(space))
end
const PROBLEMS = Dict{Any, Any}()
function cached_problem(T, nxc = 8, nvc = 29, vmax = 10)
    get!(() -> spline_problem(T, nxc, nvc, vmax), PROBLEMS, (T, nxc, nvc, vmax))
end
field_problem(T) = cached_problem(T, 16, 97, 25)

# the norm ‖A‖_M = tr(Aᵀ Mx A Mv)^(1/2) of a coefficient matrix
mnorm(space, A) = sqrt(abs(tr(A' * space.Mx * A * space.Mv)))

# the L² projection Mx⁻¹ (∫ φᵢ a) of a function a at the x nodes, and its twin in v
function project_x(P, a)
    Matrix(P.space.Mx) \ (P.w.Φ0' * (P.w.wx .* a))
end
function project_v(P, b)
    Matrix(P.space.Mv) \ (P.w.Ψ0' * (P.w.wv .* b))
end

# f = M(v) [1 + 0.3 cos kx + 0.2 v sin kx + 0.1 (v² − 1) cos 2kx + 0.05 (v³ − 3v) sin 2kx],
# k = 1/2, by its L² projection F onto the space, and its factorisation at the rank r
function initial_state(P, r)
    T = eltype(P.w.wx)
    x = Vector{T}(quadrature_nodes(P.space.xquadrature))
    v = Vector{T}(quadrature_nodes(P.space.vquadrature))
    M = exp.(-v .^ 2 ./ 2) ./ sqrt(T(2π))
    k = T(1 / 2)
    xs = (one.(x), T(0.3) .* cos.(k .* x), T(0.2) .* sin.(k .* x), T(0.1) .* cos.(2k .* x),
        T(0.05) .* sin.(2k .* x))
    vs = (M, M, v .* M, (v .^ 2 .- 1) .* M, (v .^ 3 .- 3v) .* M)
    F = sum(project_x(P, a) * project_v(P, b)' for (a, b) in zip(xs, vs))
    return F, LowRankDistribution(P.space, F, r)
end

# the solve tolerance of the tests: 1e-14 in Float64, the default 32 eps(Float32) in Float32
testtol(::Type{Float64}) = 1e-14
testtol(::Type{Float32}) = nothing
solvetol(::Type{Float64}) = 1e-14
solvetol(::Type{Float32}) = 32 * eps(Float32)

function midpoint(T, c; kwargs...)
    ProjectorSplitting(c; substeps = ImplicitMidpointSubsteps(; tol = testtol(T), kwargs...))
end

# the drift bound of a run, 8 · (substeps per step) · (steps) · tol_T: the solve error of each
# substep enters H weighted by the gradient, so the bound follows from the solve tolerance and
# not from eps(T)
substeps(c) = c === :lie ? 3 : 5
bound(T, c, n) = 8 * substeps(c) * n * solvetol(T)

# the largest relative change of the energy of the spline model and of the L² norm ‖f‖_M² over n
# steps of τ
function drifts(P, F, Y, method, n, τ)
    model = VlasovPoisson(TensorSplineDistribution(P.xb, P.vb, copy(F)), Potential(P.xb))
    H(Y) = VM._spline_energy(model, dense(Y))
    L2(Y) = mnorm(P.space, dense(Y))^2
    H₀, L₀ = H(Y), L2(Y)
    dH = dL = zero(H₀)
    for s in 1:n
        lowrank_step!(Y, method, P.w, (s - 1) * τ, τ)
        dH = max(dH, abs(H(Y) - H₀) / abs(H₀))
        dL = max(dL, abs(L2(Y) - L₀) / L₀)
    end
    return dH, dL
end

# the field Mx⁻¹ B̄_h(F) Mv⁻¹ of the dense averaged bracket of the spline Galerkin model at the
# gradient of coefficients G
function dense_field(P, G, F)
    dist = TensorSplineDistribution(P.xb, P.vb, copy(F))
    W = quadrature_weights(dist.xquadrature) * quadrature_weights(dist.vquadrature)'
    B = VM._averaged_bracket(dist, W, VM._tensor_values(dist, G), F)
    return VM._tensor_mass_solve(dist.xquadrature, dist.vquadrature, B)
end

@testset "the factored spline field of a separable gradient" begin
    for T in PRECISIONS
        P = field_problem(T)
        space, w = P.space, P.w
        nx, nv = size(space)
        Mx, Mv = Matrix(space.Mx), Matrix(space.Mv)
        # the coefficients of v²/2, its L² projection
        ck = project_v(P, w.k0)
        for seed in 1:5
            rng = Xoshiro(seed)
            r = 4
            X, _ = orthonormalize_x(space, draw(rng, T, nx, r))
            V, _ = orthonormalize_v(space, draw(rng, T, nv, r))
            S, K, L = draw(rng, T, r, r), draw(rng, T, nx, r), draw(rng, T, nv, r)
            a₁, b₁, a₂, b₂ = draw(rng, T, nx), draw(rng, T, nv), draw(rng, T, nx),
            draw(rng, T, nv)
            G = a₁ * b₁' + a₂ * b₂'

            k = VM._separable_kfield!(similar(K), K, V, w, a₁, b₁, a₂, b₂)
            s = VM._separable_sfield!(similar(S), X, S, V, w, a₁, b₁, a₂, b₂)
            l = VM._separable_lfield!(similar(L), X, L, w, a₁, b₁, a₂, b₂)
            @test rel(k, dense_field(P, G, K * V') * Mv * V) ≤ 4096 * eps(T)
            @test rel(s, -(X' * Mx * dense_field(P, G, X * S * V') * Mv * V)) ≤
                  4096 * eps(T)
            @test rel(l, dense_field(P, G, X * L')' * Mx * X) ≤ 4096 * eps(T)
            @test eltype(k) === eltype(s) === eltype(l) === T

            # at the gradient h = ϕ ⊗ 1 + 1 ⊗ c_k of the Hamiltonian, the K-field `_kfield!` of
            # the workspace
            ϕ = VM._potential!(Vector{T}(undef, nx), K, V, w)
            kh = VM._separable_kfield!(similar(K), K, V, w, ϕ, ones(T, nv), ones(T, nx), ck)
            @test rel(kh, VM._kfield!(similar(K), K, V, w, ϕ)) ≤ 256 * eps(T)
        end
    end
end

# The substep fields against the dense bracket at the dense gradient Ĥ = ϕ 1ᵀ + 1 c_kᵀ of the
# state of the substep, in coefficients, with the projections P_V G = G Mv V Vᵀ and
# P_X G = X Xᵀ Mx G of its v and x parts
@testset "the spline substep fields equal their dense form" begin
    for T in PRECISIONS, projected in (true, false)

        P = field_problem(T)
        space, w = P.space, P.w
        nx, nv = size(space)
        Mx, Mv = Matrix(space.Mx), Matrix(space.Mv)
        ck = project_v(P, w.k0)
        gradient(F) = VM._potential!(Vector{T}(undef, nx), F, Matrix{T}(I, nv, nv), w) *
                      ones(T, nv)' + ones(T, nx) * ck'
        rng = Xoshiro(10)
        r = 4
        X, _ = orthonormalize_x(space, draw(rng, T, nx, r))
        V, _ = orthonormalize_v(space, draw(rng, T, nv, r))
        K, S, L = draw(rng, T, nx, r), draw(rng, T, r, r), draw(rng, T, nv, r)
        PV(G) = projected ? G * Mv * V * V' : G
        PX(G) = projected ? X * X' * Mx * G : G

        fK = K * V'
        K̇ = VM._midpoint_kfield!(similar(K), K, V, w, projected)
        @test eltype(K̇) === T
        @test rel(K̇, dense_field(P, PV(gradient(fK)), fK) * Mv * V) ≤ 4096 * eps(T)

        fS = X * S * V'
        Ṡ = VM._midpoint_sfield!(similar(S), X, S, V, w, projected)
        @test eltype(Ṡ) === T
        @test rel(Ṡ, -(X' * Mx * dense_field(P, PX(PV(gradient(fS))), fS) * Mv * V)) ≤
              4096 * eps(T)

        fL = X * L'
        L̇ = VM._midpoint_lfield!(similar(L), X, L, w, projected)
        @test eltype(L̇) === T
        @test rel(L̇, dense_field(P, PX(gradient(fL)), fL)' * Mx * X) ≤ 4096 * eps(T)
    end
end

@testset "the spline products equal the central difference" begin
    for T in PRECISIONS, projected in (true, false)

        P = field_problem(T)
        space, w = P.space, P.w
        nx, nv = size(space)
        rng = Xoshiro(7)
        r = 4
        X, _ = orthonormalize_x(space, draw(rng, T, nx, r))
        V, _ = orthonormalize_v(space, draw(rng, T, nv, r))
        K, Kw = draw(rng, T, nx, r), draw(rng, T, nx, r)
        S, Sw = draw(rng, T, r, r), draw(rng, T, r, r)
        L, Lw = draw(rng, T, nv, r), draw(rng, T, nv, r)
        Fk(y) = VM._midpoint_kfield!(similar(y), y, V, w, projected)
        Fs(y) = VM._midpoint_sfield!(similar(y), X, y, V, w, projected)
        Fl(y) = VM._midpoint_lfield!(similar(y), X, y, w, projected)
        # F is quadratic, so the central difference with the step 1 is exact
        k = VM._midpoint_kproduct!(similar(K), K, Kw, V, w, projected)
        s = VM._midpoint_sproduct!(similar(S), X, S, Sw, V, w, projected)
        l = VM._midpoint_lproduct!(similar(L), X, L, Lw, w, projected)
        @test rel(k, (Fk(K + Kw) - Fk(K - Kw)) / 2) ≤ 128 * eps(T)
        @test rel(s, (Fs(S + Sw) - Fs(S - Sw)) / 2) ≤ 128 * eps(T)
        @test rel(l, (Fl(L + Lw) - Fl(L - Lw)) / 2) ≤ 128 * eps(T)
        @test eltype(k) === eltype(s) === eltype(l) === T
    end
end

const DRIFTS = Dict{Any, Any}()

@testset "energy and L² of a spline state over 200 steps" begin
    for T in PRECISIONS, c in (:lie, :strang)

        P = cached_problem(T)
        F, Y = initial_state(P, 4)
        dH, dL = drifts(P, F, Y, midpoint(T, c), 200, 0.05)
        DRIFTS[(T, c)] = dH
        @test dH ≤ bound(T, c, 200)
        @test dL ≤ bound(T, c, 200)
        @test eltypes_are(Y, T)
    end
end

@testset "a rank-one spline state does not move" begin
    for T in PRECISIONS
        P = cached_problem(T)
        _, Y = initial_state(P, 1)
        f₀ = dense(Y)
        for s in 1:100
            lowrank_step!(Y, midpoint(T, :lie), P.w, (s - 1) * 0.05, 0.05)
        end
        @test mnorm(P.space, dense(Y) - f₀) / mnorm(P.space, f₀) ≤ 1024 * eps(T)
        @test eltypes_are(Y, T)
    end
end

@testset "the plain-gradient control drifts on a spline state" begin
    for T in PRECISIONS
        P = cached_problem(T)
        F, Y = initial_state(P, 4)
        dH, _ = drifts(P, F, Y, midpoint(T, :lie; projected = false), 200, 0.05)
        projected = get!(DRIFTS, (T, :lie)) do
            F₀, Y₀ = initial_state(P, 4)
            first(drifts(P, F₀, Y₀, midpoint(T, :lie), 200, 0.05))
        end
        @test dH ≥ 1e-3
        # the Float32 energy bound 8·3·200·32 eps(Float32) = 1.83e-2 lies above the control's
        # drift, so the projected drift is compared in Float64 only
        T === Float64 && @test dH ≥ 100 * projected
        @test eltypes_are(Y, T)
    end
end

# the states at t = 0.5 of the steps τ and τ/2, τ ∈ {0.1, 0.05, 0.025, 0.0125}
const ORDER_STEPS = (0.1, 0.05, 0.025, 0.0125)

function order_slope(P, T, c)
    fs = map((ORDER_STEPS..., last(ORDER_STEPS) / 2)) do τ
        _, Y = initial_state(P, 4)
        for n in 1:round(Int, 0.5 / τ)
            lowrank_step!(Y, midpoint(T, c), P.w, (n - 1) * τ, τ)
        end
        dense(Y)
    end
    e = [mnorm(P.space, fs[i] - fs[i + 1]) for i in 1:length(ORDER_STEPS)]
    lτ, le = log.(collect(ORDER_STEPS)), log.(e)
    return sum((lτ .- sum(lτ) / 4) .* (le .- sum(le) / 4)) / sum((lτ .- sum(lτ) / 4) .^ 2)
end

@testset "the orders and the symmetry on a spline state" begin
    for T in PRECISIONS
        P = cached_problem(T)
        @test 0.8 ≤ order_slope(P, T, :lie) ≤ 1.2
        # the Float32 differences reach the solve tolerance at τ = 0.0125, so the Strang slope
        # is asserted in Float64 only
        T === Float64 && @test 1.8 ≤ order_slope(P, T, :strang) ≤ 2.2

        back = T === Float64 ? 1e-12 : 1e-4
        returned = map((:strang, :lie)) do c
            _, Y = initial_state(P, 4)
            f₀ = dense(Y)
            lowrank_step!(Y, midpoint(T, c), P.w, 0.0, 0.1)
            lowrank_step!(Y, midpoint(T, c), P.w, 0.1, -0.1)
            @test eltypes_are(Y, T)
            mnorm(P.space, dense(Y) - f₀) / mnorm(P.space, f₀)
        end
        @test returned[1] ≤ back
        @test returned[2] > 10 * back
    end
end

# the exception of a call, or nothing
caught(f) =
    try
        f()
        nothing
    catch e
        e
    end

# the message of an exception, and "" for no exception, so that a missing throw fails a test
message(e) = e isa Exception && hasfield(typeof(e), :msg) ? e.msg : ""
shown(e) = e isa Exception ? sprint(showerror, e) : ""

# the message of a step refused at its first substep, the K-substep, with any code but SUCCESS
const K_REFUSED = r"^the K-substep solve of ImplicitMidpointSubsteps returned (?!SUCCESS)[A-Z_]+, with ‖R‖₂/‖y₀‖₂ = "

@testset "a spline solve that does not converge, and a large spline state" begin
    for T in PRECISIONS
        P = cached_problem(T)
        for c in (:lie, :strang)
            _, Y = initial_state(P, 4)
            F = factors(Y)
            e = caught(() -> lowrank_step!(
                Y, midpoint(T, c; max_iterations = 1), P.w, 0.0, 0.05))
            @test e isa ErrorException
            @test startswith(message(e), "the K-substep solve")
            @test occursin("MAXITERS", message(e))
            @test unchanged(Y, F)
        end
        # the first solve, the K-substep, cannot reach tol ‖y₀‖₂ and throws, with a code that
        # differs between the precisions
        _, Y = initial_state(P, 4)
        Y.S = Y.S .* T(3e8)
        F = factors(Y)
        e = caught(() -> lowrank_step!(Y, midpoint(T, :lie), P.w, 0.0, 0.05))
        @test e isa ErrorException
        @test occursin(K_REFUSED, message(e))
        @test unchanged(Y, F)
    end
end

@testset "a spline state scaled by 1e8" begin
    # the solve stops only at ‖R‖₂ ≤ tol ‖y₀‖₂: a state scaled by 1e8 puts the K-substep out of
    # its reach, and a Lie step in each precision and a Strang step throw at their first K-substep
    # and keep Y; both compositions call the one solve, so one Strang case suffices
    for (T, c) in ((Float64, :lie), (Float32, :lie), (Float64, :strang))
        P = cached_problem(T)
        _, Y = initial_state(P, 4)
        Y.S = Y.S .* T(1e8)
        F = factors(Y)
        e = caught(() -> lowrank_step!(Y, midpoint(T, c), P.w, 0.0, 0.05))
        @test e isa ErrorException
        @test occursin(K_REFUSED, message(e))
        @test unchanged(Y, F)
    end
end

@testset "the smallest tolerance on a spline state" begin
    # tol = eps(T), the smallest tol the step takes, solves 5 Lie steps of the unscaled state
    for T in PRECISIONS
        P = cached_problem(T)
        _, Y = initial_state(P, 4)
        m = ProjectorSplitting(:lie; substeps = ImplicitMidpointSubsteps(; tol = eps(T)))
        @test caught(() -> for s in 1:5
            lowrank_step!(Y, m, P.w, (s - 1) * 0.05, 0.05)
        end) === nothing
        @test eltypes_are(Y, T)
    end
end

@testset "the zero spline state, the smallest spline space and a small spline state" begin
    for T in PRECISIONS
        P = cached_problem(T)
        for c in (:lie, :strang)
            _, Y = initial_state(P, 4)
            Y.S = zero(Y.S)
            lowrank_step!(Y, midpoint(T, c), P.w, 0.0, 0.05)
            @test iszero(Y.S)
            @test maximum(abs, Y.X' * P.space.Mx * Y.X - I) ≤ 64 * eps(T)
            @test maximum(abs, Y.V' * P.space.Mv * Y.V - I) ≤ 64 * eps(T)
            @test eltypes_are(Y, T)
        end

        # 4 x cells and 1 v cell, nx = nv = 4; one v cell leaves |f(±10)| at about 0.25 of its
        # peak, which the energy argument does not need
        Q = cached_problem(T, 4, 1, 10)
        F, Y = initial_state(Q, 2)
        @test size(Q.space) == (4, 4)
        dH, dL = drifts(Q, F, Y, midpoint(T, :lie), 20, 0.05)
        @test all(isfinite, Y.X) && all(isfinite, Y.S) && all(isfinite, Y.V)
        @test dH ≤ bound(T, :lie, 20)
        @test dL ≤ bound(T, :lie, 20)
        @test eltypes_are(Y, T)

        F, Y = initial_state(P, 4)
        Y.S = Y.S .* T(3e-8)
        dH, dL = drifts(P, F, Y, midpoint(T, :lie), 100, 0.05)
        @test dH ≤ bound(T, :lie, 100)
        @test dL ≤ bound(T, :lie, 100)
        @test eltypes_are(Y, T)
    end
end

# a field of another kind, which holds the spline field
struct WrappedField{W}
    w::W
end

const KIND = "ArgumentError: ImplicitMidpointSubsteps takes a field of type LowRankFields1D1V " *
             "or SplineLowRankFields1D1V; got a field of type "
const PAIRING = "ArgumentError: ImplicitMidpointSubsteps takes a field of the state's factor " *
                "space; got "

# the grid workspace of nx × nv nodes of [0, 4π) × vd in the element type T
function grid_workspace(T, nx, nv, vd)
    xd = (zero(T), T(4π))
    dist = GridDistribution(zeros(T, nx, nv), xd, vd)
    model = VlasovPoisson(dist, Potential(FFTWBasis(xd, nx)))
    return LowRankFields1D1V(GridFactorSpace(dist), model.work)
end

@testset "inputs refused before a spline solve" begin
    for T in PRECISIONS, c in (:lie, :strang)

        P = cached_problem(T)
        _, Y = initial_state(P, 4)
        F = factors(Y)
        method = midpoint(T, c)
        for τ in (NaN, Inf, -Inf)
            e = caught(() -> lowrank_step!(Y, method, P.w, 0.0, τ))
            @test e isa ArgumentError
            @test startswith(message(e), "the step τ is not finite in the element type $T")
            @test unchanged(Y, F)
        end
        # 1e-50 is zero in Float32 and not in Float64
        for τ in (T === Float32 ? (0.0, 1e-50) : (0.0,))
            e = caught(() -> lowrank_step!(Y, method, P.w, 0.0, τ))
            @test e isa ArgumentError
            @test message(e) ==
                  "ImplicitMidpointSubsteps takes a step τ that is nonzero in the element type " *
                  "$T of the state; got τ = $τ"
            @test unchanged(Y, F)
        end
        for name in (:X, :S, :V)
            _, Z = initial_state(P, 4)
            A = copy(getfield(Z, name))
            A[2, 1] = T(NaN)
            setfield!(Z, name, A)
            G = factors(Z)
            e = caught(() -> lowrank_step!(Z, method, P.w, 0.0, 0.05))
            @test e isa ArgumentError
            @test startswith(message(e),
                "ImplicitMidpointSubsteps takes a state with finite entries; the factor $name")
            @test isequal(Z.X, G[1]) && isequal(Z.S, G[2]) && isequal(Z.V, G[3])
        end

        # a field of another type, the grid workspace of the step space's size on the spline
        # state, and the spline workspace on a grid state of its size
        e = caught(() -> lowrank_step!(Y, method, WrappedField(P.w), 0.0, 0.05))
        @test startswith(shown(e), KIND * "$(WrappedField{typeof(P.w)})")
        @test unchanged(Y, F)
        wg = grid_workspace(T, 8, 32, (T(-10), T(10)))
        e = caught(() -> lowrank_step!(Y, method, wg, 0.0, 0.05))
        @test startswith(shown(e), PAIRING)
        @test unchanged(Y, F)

        # the 8 × 16 grid of [0, 4π) × [−6, 6] and the spline space of its size, 8 × 13 cells
        dist = GridDistribution(draw(Xoshiro(3), T, 8, 16), (zero(T), T(4π)), (T(-6), T(6)))
        Z = LowRankDistribution(dist, 4)
        G = factors(Z)
        ws = cached_problem(T, 8, 13, 6).w
        @test size(ws.space) == size(Z.space)
        e = caught(() -> lowrank_step!(Z, method, ws, 0.0, 0.05))
        @test startswith(shown(e), PAIRING)
        @test unchanged(Z, G)

        # tol = 1e-14 on a Float32 state, below eps(Float32)
        if T === Float32
            m = ProjectorSplitting(c; substeps = ImplicitMidpointSubsteps(; tol = 1e-14))
            e = caught(() -> lowrank_step!(Y, m, P.w, 0.0, 0.05))
            @test e isa ArgumentError
            @test startswith(message(e),
                "ImplicitMidpointSubsteps takes a tol in [eps(Float32), 1)")
            @test unchanged(Y, F)
        end
    end
end

# the least of three readings of one call, after one warm-up call, through a function barrier
function allocations(f::F, args::A) where {F, A}
    f(args...)
    return minimum(@allocated(f(args...)) for _ in 1:3)
end

# the control: one nx × nv array, (K Vᵀ) V
control(K, V) = (K * V') * V

@testset "no f in the spline substep fields, $T" for T in PRECISIONS
    # `--check-bounds=yes` changes the compiled code that the bound measures, so the measurement
    # is skipped where a run forces `--check-bounds=yes`, and under coverage instrumentation, as
    # the allocation tests of the other test files are
    if Base.JLOptions().check_bounds != 1 && Base.JLOptions().code_coverage == 0
        P = spline_problem(T, 512, 4093, 25)
        w = P.w
        nx, nv = size(P.space)
        r = 2
        rng = Xoshiro(1)
        K, V, X, L, S = draw(rng, T, nx, r), draw(rng, T, nv, r), draw(rng, T, nx, r),
        draw(rng, T, nv, r), draw(rng, T, r, r)
        a₁, b₁, a₂, b₂ = draw(rng, T, nx), draw(rng, T, nv), draw(rng, T, nx),
        draw(rng, T, nv)
        bound = 160 * (nx + nv) * r * sizeof(T) + 65536

        @test allocations(VM._separable_kfield!, (similar(K), K, V, w, a₁, b₁, a₂, b₂)) ≤
              bound
        @test allocations(VM._separable_sfield!, (similar(S), X, S, V, w, a₁, b₁, a₂, b₂)) ≤
              bound
        @test allocations(VM._separable_lfield!, (similar(L), X, L, w, a₁, b₁, a₂, b₂)) ≤
              bound
        @test allocations(control, (K, V)) > bound
    end
end
