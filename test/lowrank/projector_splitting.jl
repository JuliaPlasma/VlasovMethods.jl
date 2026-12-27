using GeometricBrackets: poisson_apply
using GeometricIntegrators: GeometricIntegrators
using LinearAlgebra: I, mul!, norm, qr
using PoissonSolvers: FFTWBasis, Potential
using Test
using VlasovMethods
using VlasovMethods: LowRankFields1D1V

const VM = VlasovMethods

include("../helpers/reference_lowrank_path.jl")

# The oracles of the step: the full-order RK4 step of `_grid_1d1v_rhs!` (Lie at full rank), the
# full-order step of the frozen-field composition of Einkemmer–Lubich's Algorithm 1 (Strang at full
# rank), the exactness theorem of Lubich–Oseledets on an analytic path of rank r (Lie), and the
# orders of the two compositions by successive differences.

rel(a, b) = norm(a .- b) / norm(b)

# the unit Maxwellian, in the precision of `v`
maxwellian(v) = exp(-v^2 / 2) / sqrt(oftype(v, 2π))

# columns orthonormal in the weighted product h Σ aᵢ bᵢ
orth(A, h) = Matrix(qr(sqrt(h) .* A).Q)[:, 1:size(A, 2)] ./ sqrt(h)

# the grid model on [0, 4π) × [−10, 10], the parameters of its integrator and the fields
function problem(T, nx, nv)
    xd = (zero(T), T(4π))
    vd = (T(-10), T(10))
    dist = GridDistribution(zeros(T, nx, nv), xd, vd)
    model = VlasovPoisson(dist, Potential(FFTWBasis(xd, nx)))
    int = GeometricIntegrator(model, (zero(T), one(T)), T(1) / 10, GeometricIntegrators.RK4())
    space = GridFactorSpace(dist)
    w = LowRankFields1D1V(space, model.work)
    return (dist = dist, space = space, p = int.equation.parameters, w = w,
        x = collect(dist.x), v = collect(dist.v), hx = step(dist.x), hv = step(dist.v))
end

const PROBLEMS = Dict{Any, Any}()
cached_problem(T, nx, nv) = get!(() -> problem(T, nx, nv), PROBLEMS, (T, nx, nv))

# The fixture factors: the weighted-orthonormalised 1, cos(x/2), sin(x/2), cos(x), … of x and
# vʲ M(v), j = 0, …, r − 1, of v, with S the weighted projection hx hv Xᵀ f₀ V of f₀.
function fourier(x, r)
    T = eltype(x)
    cols = [ones(T, length(x))]
    m = 1
    while length(cols) < r
        push!(cols, cos.(m .* x ./ 2))
        length(cols) < r && push!(cols, sin.(m .* x ./ 2))
        m += 1
    end
    return reduce(hcat, cols)
end
hermite(v, r) = reduce(hcat, [v .^ j .* maxwellian.(v) for j in 0:(r - 1)])

function state(P, f0, r; nfixed = 0)
    X = orth(fourier(P.x, r), P.hx)
    V = orth(hermite(P.v, r), P.hv)
    S = (P.hx * P.hv) .* (X' * f0 * V)
    return LowRankDistribution(P.space, X, S, V; nfixed)
end

landau_f0(P, α) = (1 .+ eltype(P.x)(α) .* cos.(P.x ./ 2)) .* maxwellian.(P.v)'

dense(Y) = Y.X * Y.S * Y.V'

# F(f) of the model's `_grid_1d1v_rhs!`
function rhs(f, p)
    ḟ = similar(vec(f))
    VM._grid_1d1v_rhs!(ḟ, zero(eltype(f)), copy(vec(f)), p)
    return reshape(ḟ, size(f))
end

# F_ϕ(f) = [ϕ ⊗ 1 + 1 ⊗ v²/2, f] / (hx hv) at a given ϕ, by the bracket call of the base's test
function rhs_at(f, ϕ, p)
    a = p.arakawa
    h = vec(ϕ .+ p.v' .^ 2 ./ 2)
    return reshape(poisson_apply(a, vec(f), h) ./ (a.hx * a.hv), size(f))
end

potential(f, p) = p.G * (p.arakawa.hv .* vec(sum(f; dims = 2)))

function rk4(F, y, τ)
    k1 = F(y)
    k2 = F(y .+ (τ / 2) .* k1)
    k3 = F(y .+ (τ / 2) .* k2)
    k4 = F(y .+ τ .* k3)
    return y .+ (τ / 6) .* (k1 .+ 2 .* k2 .+ 2 .* k3 .+ k4)
end

# the full-order step of the Strang composition: an RK4 half step at the frozen start potential
# predicts the midpoint potential, and an RK4 full step runs at it
function strang_full(f, τ, p)
    ϕ0 = potential(f, p)
    ϕh = potential(rk4(g -> rhs_at(g, ϕ0, p), f, τ / 2), p)
    return rk4(g -> rhs_at(g, ϕh, p), f, τ)
end

fullorder(::Val{:lie}, f, τ, p) = rk4(g -> rhs(g, p), f, τ)
fullorder(::Val{:strang}, f, τ, p) = strang_full(f, τ, p)

fullrank_bound(::Type{Float64}) = 1e-10
fullrank_bound(::Type{Float32}) = 1e-5

function orthonormality(Y, P)
    max(maximum(abs, P.hx .* (Y.X' * Y.X) - I), maximum(abs, P.hv .* (Y.V' * Y.V) - I))
end

function check_factors(Y, P, r)
    T = eltype(P.x)
    nx, nv = size(P.space)
    @test orthonormality(Y, P) ≤ 8 * r * eps(T)
    @test size(Y.X) == (nx, r)
    @test size(Y.S) == (r, r)
    @test size(Y.V) == (nv, r)
    @test eltype(Y.X) === eltype(Y.S) === eltype(Y.V) === T
    @test Y.nfixed == 0
end

# The stepped state Y of rank r against another run of the same steps: the factors by
# `check_factors`, the ranks exactly, and the state X S Vᵀ to 32 eps(T) in norm. A relative
# perturbation of size eps(T) of every entry of X and S of the start moves the state by at most
# 5.2 eps(T) in the cases below, in Float64 and Float32, and the factors by 30 eps(T) and more
# (`scripts/lowrank_reference_roundoff.jl`). The bound is the smallest power of two that is at
# least four times the change of the state.
function check_state(Y, Y_ref, P, r)
    check_factors(Y, P, r)
    @test size(Y.S) == size(Y_ref.S)
    @test agree(dense(Y), dense(Y_ref); bound = 32)
end

const COMPOSITIONS = (:lie, :strang)

# the exception that `f()` throws, or `nothing`
thrown(f) =
    try
        f()
        nothing
    catch err
        err
    end

@testset "The method object" begin
    lie, strang = ProjectorSplitting(:lie), ProjectorSplitting(:strang)
    @test typeof(lie) != typeof(strang)
    for bad in (:midpoint, "lie")
        err = thrown(() -> ProjectorSplitting(bad))
        @test err isa ArgumentError
        @test err.msg ==
              "the composition of a projector splitting is :lie or :strang; got " *
              repr(bad)
    end
end

@testset "Full rank reproduces the full-order model ($T, τ = $τ)" for T in (Float64, Float32),
    τ in (0.01, -0.01)

    nx, nv = 16, 32
    P = cached_problem(T, nx, nv)
    f0 = landau_f0(P, 0.5)
    for c in COMPOSITIONS
        Y = state(P, f0, nx)
        method = ProjectorSplitting(c)
        f = copy(f0)
        e = zero(T)
        t = zero(T)
        for _ in 1:20
            @test lowrank_step!(Y, method, P.w, t, T(τ)) === Y
            f = fullorder(Val(c), f, T(τ), P.p)
            e = max(e, rel(dense(Y), f))
            t += T(τ)
        end
        @test e ≤ fullrank_bound(T)
        @test eltype(Y.X) === eltype(Y.S) === eltype(Y.V) === T
    end
end

# An analytic field F(Y, t) = Ȧ(t) of the path A(t) = (X₀ + t X₁) S₀ (V₀ + t V₁)ᵀ, on a factor
# space of nx × nv nodes with the weights hx and hv and no grid.
struct WeightedSpace{T} <: VM.AbstractFactorSpace{T}
    nx::Int
    nv::Int
    hx::T
    hv::T
end

Base.size(s::WeightedSpace) = (s.nx, s.nv)
function weighted_qr(A, h)
    Q = orth(A, h)
    return Q, h .* (Q' * A)
end
VM.orthonormalize_x(s::WeightedSpace, A::AbstractMatrix) = weighted_qr(A, s.hx)
VM.orthonormalize_v(s::WeightedSpace, A::AbstractMatrix) = weighted_qr(A, s.hv)

struct PathField{T}
    X0::Matrix{T}
    X1::Matrix{T}
    S0::Matrix{T}
    V0::Matrix{T}
    V1::Matrix{T}
    hx::T
    hv::T
end

path(F::PathField, t) = (F.X0 .+ t .* F.X1) * F.S0 * (F.V0 .+ t .* F.V1)'
function rate(F::PathField, t)
    F.X1 * F.S0 * (F.V0 .+ t .* F.V1)' .+ (F.X0 .+ t .* F.X1) * F.S0 * F.V1'
end

function VM._lowrank_kfield!(K̇, K, V, F::PathField, t)
    K̇ .= F.hv .* (rate(F, t) * V)
end
function VM._lowrank_sfield!(Ṡ, X, S, V, F::PathField, t)
    Ṡ .= (F.hx * F.hv) .* (X' * rate(F, t) * V)
end
function VM._lowrank_lfield!(L̇, X, L, F::PathField, t)
    L̇ .= F.hx .* (rate(F, t)' * X)
end

# The field depends on no potential, so the Strang composition reads none.
VM._lowrank_potential(X, S, V, F::PathField, t) = nothing
VM._lowrank_potential(X, L, F::PathField, t) = nothing
VM._lowrank_lfield!(L̇, X, L, F::PathField, t, ϕ) = VM._lowrank_lfield!(L̇, X, L, F, t)

function path_problem(T, r)
    nx, nv = 20, 30
    hx, hv = T(0.3), T(0.2)
    X0, X1 = T.(cos.((1:nx) .* (1:r)' ./ 7)), T.(sin.((1:nx) .* (1:r)' ./ 5) ./ 3)
    V0, V1 = T.(cos.((1:nv) .* (1:r)' ./ 9)), T.(sin.((1:nv) .* (1:r)' ./ 4) ./ 3)
    S0 = T[2 0.3 0; 0.1 1 0.2; 0 0.4 0.5][1:r, 1:r]
    F = PathField(X0, X1, S0, V0, V1, hx, hv)
    space = WeightedSpace(nx, nv, hx, hv)
    X, Ŝ = weighted_qr(X0, hx)
    V, R = weighted_qr(V0, hv)
    Y = LowRankDistribution(space, X, Ŝ * S0 * R', V)
    return Y, F
end

# A field that logs the kind, time and factor element types of each call, and forwards it to the
# wrapped field. Recording `eltype` of the matrices received by the substeps sees a precision
# promotion inside `lowrank_step!` that assigning back into a typed `LowRankDistribution` would
# otherwise convert away.
struct TimeLog{F}
    field::F
    calls::Vector{Tuple{Symbol, Any}}
    eltypes::Vector{DataType}
end
TimeLog(field) = TimeLog(field, Tuple{Symbol, Any}[], DataType[])

function VM._lowrank_kfield!(K̇, K, V, F::TimeLog, t)
    push!(F.calls, (:K, t))
    push!(F.eltypes, eltype(K̇), eltype(K), eltype(V))
    VM._lowrank_kfield!(K̇, K, V, F.field, t)
end
function VM._lowrank_sfield!(Ṡ, X, S, V, F::TimeLog, t)
    push!(F.calls, (:S, t))
    push!(F.eltypes, eltype(Ṡ), eltype(X), eltype(S), eltype(V))
    VM._lowrank_sfield!(Ṡ, X, S, V, F.field, t)
end
function VM._lowrank_lfield!(L̇, X, L, F::TimeLog, t)
    push!(F.calls, (:L, t))
    push!(F.eltypes, eltype(L̇), eltype(X), eltype(L))
    VM._lowrank_lfield!(L̇, X, L, F.field, t)
end
function VM._lowrank_lfield!(L̇, X, L, F::TimeLog, t, ϕ)
    push!(F.calls, (:Lϕ, t))
    push!(F.eltypes, eltype(L̇), eltype(X), eltype(L))
    ϕ === nothing || push!(F.eltypes, eltype(ϕ))
    VM._lowrank_lfield!(L̇, X, L, F.field, t, ϕ)
end
function VM._lowrank_potential(X, S, V, F::TimeLog, t)
    push!(F.calls, (:ϕ, t))
    push!(F.eltypes, eltype(X), eltype(S), eltype(V))
    VM._lowrank_potential(X, S, V, F.field, t)
end
function VM._lowrank_potential(X, L, F::TimeLog, t)
    push!(F.calls, (:ϕ, t))
    push!(F.eltypes, eltype(X), eltype(L))
    VM._lowrank_potential(X, L, F.field, t)
end

@testset "Exactness of Lie on a rank-$r path ($T)" for T in (Float64, Float32), r in (3, 1)

    Y, F = path_problem(T, r)
    logged = TimeLog(F)
    @test rel(dense(Y), path(F, zero(T))) ≤ 100 * eps(T)
    method = ProjectorSplitting(:lie)
    t = zero(T)
    for _ in 1:5
        lowrank_step!(Y, method, logged, t, T(0.1))
        t += T(0.1)
        @test rel(dense(Y), path(F, t)) ≤ 100 * eps(T)
    end
    @test !isempty(logged.eltypes)
    @test all(t -> t === T, logged.eltypes)
end

# The time intervals of the Strang substeps. With the potential ignored, the Strang step is the
# K–S half step over [t, t + τ/2], the L step over [t, t + τ] with X fixed, which equals two L half
# steps because the field does not depend on L, and the S–K half step over [t + τ/2, t + τ]: the
# Lie step over [t, t + τ/2] and its adjoint over [t + τ/2, t + τ]. Each is exact on the path, as
# the Lie step is (Lubich–Oseledets, Theorem 4.1, with RK4 exact for the affine Ȧ), the adjoint by
# the same theorem for Aᵀ, so a substep on another interval moves the state off A(t).
@testset "The time intervals of the Strang substeps ($T, r = $r)" for T in (Float64, Float32),
    r in (3, 1)

    Y, F = path_problem(T, r)
    logged = TimeLog(F)
    method = ProjectorSplitting(:strang)
    t = zero(T)
    for _ in 1:5
        lowrank_step!(Y, method, logged, t, T(0.1))
        t += T(0.1)
        @test rel(dense(Y), path(F, t)) ≤ 100 * eps(T)
    end
    @test !isempty(logged.eltypes)
    @test all(t -> t === T, logged.eltypes)
end

# the times of the four stages of one RK4 step over [t, t + h]
stages(kind, t, h) = [(kind, t), (kind, t + h / 2), (kind, t + h / 2), (kind, t + h)]

# The step reads the field at the times of the substeps' intervals, in the state's element type,
# for a `t` given in another float type.
@testset "The times at which the step reads the field ($T)" for T in (Float64, Float32)
    t, τ = T(0.3), T(0.1)
    for (c, expected) in (
        (:lie, [stages(:K, t, τ); stages(:S, t, τ); stages(:L, t, τ)]),
        (:strang,
        [stages(:K, t, τ / 2); stages(:S, t, τ / 2); (:ϕ, t); stages(:Lϕ, t, τ / 2);
         (:ϕ, t + τ / 2); stages(:Lϕ, t, τ); stages(:S, t + τ / 2, τ / 2);
         stages(:K, t + τ / 2, τ / 2)]))
        Y, F = path_problem(T, 3)
        logged = TimeLog(F)
        lowrank_step!(Y, ProjectorSplitting(c), logged, 0.3, 0.1)
        @test logged.calls == expected
        @test all(call -> call[2] isa T, logged.calls)
        @test !isempty(logged.eltypes)
        @test all(t -> t === T, logged.eltypes)
    end
end

# the rank-4 state of the order runs on 16 × 64 nodes of [0, 4π) × [−10, 10]
function order_f0(P, α)
    T = eltype(P.x)
    x, v = P.x, P.v
    M = maxwellian.(v)
    a = T(α)
    return ones(T, length(x)) .* (M .+ (a / 8) .* v .^ 3 .* M)' .+
           a .* cos.(x ./ 2) .* M' .+ (a / 2) .* sin.(x ./ 2) .* (v .* M)' .+
           (a / 4) .* cos.(x) .* (v .^ 2 .* M)'
end

function slope(lτ, le)
    mτ, me = sum(lτ) / length(lτ), sum(le) / length(le)
    return sum((lτ .- mτ) .* (le .- me)) / sum(abs2, lτ .- mτ)
end

@testset "The orders ($T)" for T in (Float64, Float32)
    P = cached_problem(T, 16, 64)
    f0 = order_f0(P, 0.3)
    τs = (0.1, 0.05, 0.025)
    for (c, p) in ((:lie, 1), (:strang, 2))
        method = ProjectorSplitting(c)
        Ys = map(τs) do τ
            Y = state(P, f0, 4)
            t = zero(T)
            for _ in 1:round(Int, 0.5 / τ)
                lowrank_step!(Y, method, P.w, t, T(τ))
                t += T(τ)
            end
            if τ == first(τs)
                check_factors(Y, P, 4)
            end
            dense(Y)
        end
        e = [norm(Ys[i] - Ys[i + 1]) for i in 1:(length(Ys) - 1)]
        s = slope(log.(collect(τs[1:(end - 1)])), log.(Float64.(e)))
        @test abs(s - p) ≤ 0.2
    end
end

@testset "The factors after a step ($T)" for T in (Float64, Float32)
    nx, nv = 16, 32
    P = cached_problem(T, nx, nv)
    f0 = landau_f0(P, 0.5)
    for c in COMPOSITIONS
        Y = state(P, f0, nx; nfixed = 1)
        @test Y.nfixed == 1
        method = ProjectorSplitting(c)
        t = zero(T)
        for _ in 1:20
            lowrank_step!(Y, method, P.w, t, T(0.01))
            t += T(0.01)
        end
        check_factors(Y, P, nx)
    end
end

@testset "Two states, one method and one field ($T)" for T in (Float64, Float32)
    nx, nv = 16, 32
    P = cached_problem(T, nx, nv)
    for c in COMPOSITIONS
        method = ProjectorSplitting(c)
        Y1 = state(P, landau_f0(P, 0.5), nx)
        Y2 = state(P, landau_f0(P, 0.2), nx)
        lowrank_step!(Y1, method, P.w, zero(T), T(0.01))
        X, S, V = copy(Y1.X), copy(Y1.S), copy(Y1.V)
        lowrank_step!(Y2, method, P.w, zero(T), T(0.01))
        @test Y1.X == X
        @test Y1.S == S
        @test Y1.V == V
    end
end

@testset "Held factors, a field of another kind and kept stages ($T)" for T in (Float64, Float32)
    # A field of another kind takes a new RK4 workspace per step: the grid field behind `TimeLog`
    # gives the step of the grid field, whose RK4 stages are kept in its store.
    for (nx, nv, r) in ((16, 32, 16), (16, 32, 4))
        P = cached_problem(T, nx, nv)
        Y₀ = state(P, landau_f0(P, 0.5), r)
        for c in COMPOSITIONS
            method = ProjectorSplitting(c)
            copy_Y() = LowRankDistribution(P.space, copy(Y₀.X), copy(Y₀.S), copy(Y₀.V))
            Y = copy_Y()
            lowrank_step!(Y, method, P.w, zero(T), T(0.01))
            held = (Y.X, Y.S, Y.V)
            before = map(copy, held)
            lowrank_step!(Y, method, P.w, T(0.01), T(0.01))
            @test held == before
            @test !isequal((Y.X, Y.S, Y.V), before)

            logged = TimeLog(P.w)
            Z = copy_Y()
            lowrank_step!(Z, method, logged, zero(T), T(0.01))
            lowrank_step!(Z, method, logged, T(0.01), T(0.01))
            @test !isempty(logged.calls)
            @test !isempty(logged.eltypes)
            @test all(t -> t === T, logged.eltypes)
            check_state(Z, Y, P, r)
        end
    end

    # Each substep on the grid field writes the stages that the field's store held before the
    # step: at nx = 48, nv = 64, r = 16 the K-, S- and L-substeps have the shapes 48 × 16,
    # 16 × 16 and 64 × 16. The stages are set to NaN after one step, and the next step
    # overwrites every entry of each set.
    P = cached_problem(T, 48, 64)
    Y₀ = state(P, landau_f0(P, 0.5), 16)
    for c in COMPOSITIONS
        method = ProjectorSplitting(c)
        Y = LowRankDistribution(P.space, copy(Y₀.X), copy(Y₀.S), copy(Y₀.V))
        lowrank_step!(Y, method, P.w, zero(T), T(0.01))
        held = map(s -> map(A -> fill!(A, T(NaN)), VM._rk4_stages!(P.w, zeros(T, s...))),
            ((48, 16), (16, 16), (64, 16)))
        lowrank_step!(Y, method, P.w, T(0.01), T(0.01))
        for stages in held
            @test all(A -> eltype(A) === T && all(isfinite, A), stages)
        end
        @test eltype(Y.S) === eltype(Y.X) === eltype(Y.V) === T
    end
end

@testset "Three steps on the RK4 workspaces against the reference" begin
    # The reference takes the RK4 substeps with a new array for each stage, each stage input and
    # the result (`test/helpers/reference_lowrank_path.jl`). At nx = r the S-substep has the
    # shape of the K-substep, and Strang's two L-substeps start from one L₀. A Lie step takes
    # three RK4 substeps, K, S and L; a Strang step takes six, K, S, two L, S and K.
    cases = []
    for T in (Float64, Float32)
        for (nx, nv, r) in ((16, 32, 16), (16, 32, 4))
            P = cached_problem(T, nx, nv)
            Y₀ = state(P, landau_f0(P, 0.5), r)
            for c in COMPOSITIONS
                method = ProjectorSplitting(c)
                function three_steps()
                    local Y = LowRankDistribution(
                        P.space, copy(Y₀.X), copy(Y₀.S), copy(Y₀.V))
                    for s in 1:3
                        lowrank_step!(Y, method, P.w, (s - 1) * T(0.01), T(0.01))
                    end
                    return Y
                end
                push!(cases, (; T, P, r, c, Y₀, Y = three_steps(), run = three_steps))
            end
        end
    end
    refs = with_reference_path() do
        map(cases) do cs
            calls = REFERENCE_CALLS[:rk4]
            fields = REFERENCE_CALLS[:fields]
            steps = REFERENCE_CALLS[:steps]
            Y_ref = cs.run()
            return (Y_ref, REFERENCE_CALLS[:rk4] - calls,
                REFERENCE_CALLS[:fields] - fields, REFERENCE_CALLS[:steps] - steps)
        end
    end
    for (cs, (Y_ref, rk4_calls, field_calls, step_calls)) in zip(cases, refs)
        @test rk4_calls == 3 * (cs.c === :strang ? 6 : 3)
        @test field_calls > 0
        @test step_calls == 3
        @test cs.Y !== Y_ref
        @test eltype(cs.Y.S) == eltype(cs.Y.X) == eltype(cs.Y.V) == cs.T
        @test !isequal((cs.Y.X, cs.Y.S, cs.Y.V), (cs.Y₀.X, cs.Y₀.S, cs.Y₀.V))
        check_state(cs.Y, Y_ref, cs.P, cs.r)
    end
end

@testset "The decided edges of the step ($T)" for T in (Float64, Float32)
    nx, nv = 16, 32
    P = cached_problem(T, nx, nv)
    f0 = landau_f0(P, 0.5)
    pattern = r"^the step τ is not finite in the element type (Float64|Float32) of the state; got τ = (NaN|Inf|-Inf)(32)?$"
    for c in COMPOSITIONS
        method = ProjectorSplitting(c)

        # a non-finite step
        for τ in (T(NaN), T(Inf), T(-Inf), NaN, Inf, -Inf)
            Y = state(P, f0, nx)
            X, S, V = copy(Y.X), copy(Y.S), copy(Y.V)
            err = thrown(() -> lowrank_step!(Y, method, P.w, zero(T), τ))
            @test err isa ArgumentError && occursin(pattern, err.msg)
            @test Y.X == X && Y.S == S && Y.V == V
        end

        # a finite Float64 step that overflows in Float32 is refused, and the message names the
        # step as it was given
        if T == Float32
            for (τ, given) in ((1e300, "1.0e300"), (1.0e39, "1.0e39"))
                Y = state(P, f0, nx)
                X, S, V = copy(Y.X), copy(Y.S), copy(Y.V)
                err = thrown(() -> lowrank_step!(Y, method, P.w, zero(T), τ))
                @test err isa ArgumentError
                @test err.msg ==
                      "the step τ is not finite in the element type Float32 of " *
                      "the state; got τ = $given"
                @test Y.X == X && Y.S == S && Y.V == V
            end
        end

        # a zero step
        Y = state(P, f0, nx)
        Y0 = dense(Y)
        lowrank_step!(Y, method, P.w, zero(T), zero(T))
        @test rel(dense(Y), Y0) ≤ 8 * eps(T)

        # a step of another float type
        if T == Float32
            Ya, Yb = state(P, f0, nx), state(P, f0, nx)
            lowrank_step!(Ya, method, P.w, 0, 0.05)
            lowrank_step!(Yb, method, P.w, 0, 0.05f0)
            @test Ya.X == Yb.X && Ya.S == Yb.S && Ya.V == Yb.V
            @test eltype(Ya.X) === eltype(Ya.S) === eltype(Ya.V) === Float32
        end

        # the zero state
        Y = state(P, f0, nx)
        Y.S = zero(Y.S)
        lowrank_step!(Y, method, P.w, zero(T), T(0.05))
        @test iszero(Y.S)
        @test orthonormality(Y, P) ≤ 8 * nx * eps(T)

        # a non-finite state
        Y = state(P, f0, nx)
        Y.S[1, 1] = T(NaN)
        lowrank_step!(Y, method, P.w, zero(T), T(0.01))
        @test !all(isfinite, Y.S)
    end
end
