using LinearAlgebra
using PoissonSolvers: FFTWBasis, Potential
using Random
using SimpleSplines: BSplineBasis, Free, PeriodicBSplineBasis, UniformMesh, basis_values,
                     quadrature_nodes, quadrature_weights, (..)
using SparseArrays
using Test
using VlasovMethods
using VlasovMethods: AbstractFactorSpace, DistributionFunction, LowRankFields1D1V,
                     SplineLowRankFields1D1V, inner_v, inner_x, orthonormalize_v,
                     orthonormalize_x

include("../helpers/allocations.jl")

# Every expected value comes from somewhere other than the code under test: `svdvals` of the
# weighted grid function (Eckart–Young), `velocity_moments` and `evaluate` of the
# `GridDistribution`, the identities of an orthonormal basis, or a literal. Each tolerance is a
# multiple of `eps(T)`.

maxwellian(v) = exp(-v^2 / 2) / sqrt(2π)

# a smooth grid function of numerical rank above 6 on the fixture grids: the shifted Maxwellian
# of the first term is not separable
function fA(x, v)
    k = 0.5
    maxwellian(v - 0.5sin(k * x)) * (1 + 0.3cos(k * x)) +
    0.2exp(-(v - 2)^2) * (1 + 0.4sin(2k * x)) +
    0.1v * exp(-v^2 / 2) * cos(3k * x + 0.7) + 0.05v^2 * exp(-v^2 / 2) * sin(k * x) +
    0.02exp(-(v + 1.5)^2) * cos(5k * x)
end

# a grid function of rank 2: the x factors 1 + 0.3 cos(x/2) and sin(x/2) are independent, and so
# are the v factors M(v) and v M(v)
fB(x, v) = maxwellian(v) * (1 + 0.3cos(0.5x)) + 0.1v * maxwellian(v) * sin(0.5x)

# f(x, ±vmax) is round-off, at most `eps(Float64)` of the largest value, for both fixtures
const XD = (0.0, 4π)
const VD = (-10.0, 10.0)

# a factor space that is not a grid: only its sizes, for the methods of the abstract type
struct ProbeSpace{DT} <: AbstractFactorSpace{DT}
    n::NTuple{2, Int}
end
Base.size(s::ProbeSpace) = s.n

function grid(T, f, nx, nv)
    d0 = GridDistribution(zeros(T, nx, nv), T.(XD), T.(VD))
    return GridDistribution(T[f(x, v) for x in d0.x, v in d0.v], T.(XD), T.(VD))
end

# the modes 1, v and v² on the velocity grid of `dist`, in the element type `S`
modes(dist, S = eltype(dist)) = (v = S.(collect(dist.v)); hcat(one.(v), v, v .^ 2))

# the largest entry of h QᵀQ - I, in units of eps(T)
orthogonality(Q, h) = maximum(abs, h * Q' * Q - I; init = zero(eltype(Q))) / eps(eltype(Q))

wnorm(A, dist) = norm(sqrt(step(dist.x) * step(dist.v)) .* A)

# the exception that `f()` throws, or `nothing`
caught(f) =
    try
        f()
        nothing
    catch err
        err
    end

@testset "the fixtures are round-off at the velocity boundary" begin
    for f in (fA, fB)
        d = grid(Float64, f, 24, 40)
        @test maximum(abs, d.values[:, [1, end]]) ≤ eps() * maximum(abs, d.values)
    end
end

@testset "documented names" begin
    @test :LowRankDistribution in names(VlasovMethods)
    @test :GridFactorSpace in names(VlasovMethods)
    @test isdisjoint(
        (:AbstractFactorSpace, :inner_x, :inner_v, :orthonormalize_x,
            :orthonormalize_v),
        names(VlasovMethods))
    for name in (:LowRankDistribution, :GridFactorSpace, :AbstractFactorSpace, :inner_x,
        :inner_v, :orthonormalize_x, :orthonormalize_v)
        @test Base.Docs.hasdoc(VlasovMethods, name)
    end
end

@testset "LowRankDistribution, $T" for T in (Float64, Float32)
    e = eps(T)
    dist = grid(T, fA, 24, 40)
    hx, hv = step(dist.x), step(dist.v)
    @test hx isa T && hv isa T && !(hx ≈ hv)
    space = GridFactorSpace(dist)
    @test space.x == dist.x && space.v == dist.v
    Φ = modes(dist)

    @testset "the abstract factor space" begin
        @test space isa AbstractFactorSpace{T}
        @test size(space) == (24, 40) && eltype(space) === T
        d = LowRankDistribution(dist, 4)
        @test fieldtype(typeof(d), :space) === typeof(space)
        @test all(k -> isconcretetype(fieldtype(typeof(d), k)), fieldnames(typeof(d)))
        # the factor constructor reads the sizes through `size(space)`, on any space
        ps = ProbeSpace{T}((5, 7))
        dp = LowRankDistribution(ps, zeros(T, 5, 2), zeros(T, 2, 2), zeros(T, 7, 2))
        @test dp.space === ps && size(dp) == (5, 7) && eltype(dp) === T
        @test LowRankDistribution(ps, zeros(T, 5, 5), zeros(T, 5, 5), zeros(T, 7, 5)) isa
              LowRankDistribution{T}
        @test_throws r"^DimensionMismatch: factors of sizes" LowRankDistribution(ps,
            zeros(T, 7, 2), zeros(T, 2, 2), zeros(T, 5, 2))
        @test_throws r"^ArgumentError: the rank 6 is not in 1:5" LowRankDistribution(ps,
            zeros(T, 5, 6), zeros(T, 6, 6), zeros(T, 7, 6))
        # the grid functions have no method for a space that is not a grid
        nomethod(f) = Regex("^MethodError: no method matching (VlasovMethods\\.)?$f\\(")
        @test_throws nomethod("GridDistribution") GridDistribution(dp)
        @test_throws nomethod("velocity_moments") velocity_moments(dp)
        @test_throws nomethod("evaluate") evaluate(dp, T[0], T[0])
        @test_throws nomethod("inner_x") inner_x(ps, zeros(T, 5), zeros(T, 5))
        @test_throws nomethod("orthonormalize_v") orthonormalize_v(ps, zeros(T, 7, 2))
    end

    @testset "inner products" begin
        a, b = randn(Xoshiro(1), T, 24), randn(Xoshiro(2), T, 24)
        @test inner_x(space, a, b) ≈ hx * dot(a, b) rtol = 8e
        @test inner_x(space, a, b) isa T
        A, B = randn(Xoshiro(3), T, 40, 3), randn(Xoshiro(4), T, 40, 2)
        @test inner_v(space, A, B) ≈ hv * (A' * B) rtol = 8e
        @test eltype(inner_v(space, A, B)) === T
        C, D = randn(Xoshiro(15), T, 24, 3), randn(Xoshiro(16), T, 24, 2)
        @test inner_x(space, C, D) ≈ hx * (C' * D) rtol = 8e
        @test inner_v(space, A[:, 1], B[:, 1]) ≈ hv * dot(A[:, 1], B[:, 1]) rtol = 8e
        rows(n, axis, m) = Regex("^DimensionMismatch: a factor of $n rows on the $axis " *
                                 "grid of $m nodes")
        @test_throws rows(40, "x", 24) inner_x(space, zeros(T, 40), zeros(T, 40))
        @test_throws rows(40, "x", 24) inner_x(space, a, zeros(T, 40))
        @test_throws rows(40, "x", 24) inner_x(space, zeros(T, 40), a)
        @test_throws rows(24, "v", 40) inner_v(space, zeros(T, 24, 2), zeros(T, 24, 2))
        @test_throws rows(24, "v", 40) inner_v(space, A, zeros(T, 24, 2))
        @test_throws rows(24, "v", 40) inner_v(space, zeros(T, 24, 2), A)
        @test_throws rows(40, "x", 24) orthonormalize_x(space, zeros(T, 40, 2))
        @test_throws rows(24, "v", 40) orthonormalize_v(space, zeros(T, 24, 2))
    end

    @testset "orthonormalisation" begin
        for (orth, n, h) in ((orthonormalize_x, 24, hx), (orthonormalize_v, 40, hv))
            A = randn(Xoshiro(5), T, n, 5)
            Q, R = orth(space, A)
            @test size(Q) == (n, 5) && size(R) == (5, 5)
            @test eltype(Q) === T && eltype(R) === T
            @test orthogonality(Q, h) ≤ 50
            @test maximum(abs, Q * R - A) ≤ 50e * maximum(abs, A)
            Qz, Rz = orth(space, zeros(T, n, 3))
            @test size(Qz) == (n, 3) && size(Rz) == (3, 3)
            @test orthogonality(Qz, h) ≤ 50 && iszero(Rz)
            An = copy(A)
            An[2, 3] = T(NaN)
            _, Rn = orth(space, An)
            @test any(isnan, Rn)
            @test_throws r"^ArgumentError: cannot orthonormalise \d+ columns" orth(space,
                zeros(T, n, n + 1))
            Qs, Rs = orth(space, randn(Xoshiro(17), T, n, n))
            @test size(Qs) == (n, n) && size(Rs) == (n, n) && orthogonality(Qs, h) ≤ 50
            # a sparse factor whose sparse QR permutes rows and columns
            Ad = zeros(T, n, 3)
            Ad[n, 1], Ad[2, 1], Ad[1, 2], Ad[n - 1, 2] = 3, 1, 2, -1
            Ad[3, 3], Ad[n ÷ 2, 3], Ad[n, 3] = 5, 1, 2
            Qp, Rp = orth(space, sparse(Ad))
            @test size(Qp) == (n, 3) && size(Rp) == (3, 3)
            @test eltype(Qp) === T && eltype(Rp) === T
            @test orthogonality(Qp, h) ≤ 50
            @test maximum(abs, Qp * Rp - Ad) ≤ 50e * maximum(abs, Ad)
        end
    end

    @testset "Eckart–Young without fixed modes" begin
        σ = svdvals(sqrt(hx * hv) .* dist.values)
        @test σ[7] > 1e-6 * σ[1]  # rank 6 truncates fA
        for r in (3, 4, 6)
            d = LowRankDistribution(dist, r)
            @test d isa DistributionFunction{T, 1, 1}
            @test eltype(d) === T && size(d) == (24, 40) && d.nfixed == 0
            @test size(d.X) == (24, r) && size(d.S) == (r, r) && size(d.V) == (40, r)
            @test eltype(d.X) === eltype(d.S) === eltype(d.V) === T
            @test orthogonality(d.X, hx) ≤ 50 && orthogonality(d.V, hv) ≤ 50
            G = GridDistribution(d)
            @test G.x == dist.x && G.v == dist.v && eltype(G.values) === T
            tail = sqrt(sum(abs2, σ[(r + 1):end]))
            @test abs(wnorm(dist.values - G.values, dist) - tail) ≤
                  50e * wnorm(dist.values, dist)
        end
    end

    @testset "fixed modes" begin
        # Float64 modes on a Float32 grid are converted
        for r in (3, 4, 6), fixed in (Φ, modes(dist, Float64))

            d = LowRankDistribution(dist, r; fixed)
            @test d.nfixed == 3
            @test eltype(d.X) === eltype(d.S) === eltype(d.V) === T
            @test orthogonality(d.X, hx) ≤ 50 && orthogonality(d.V, hv) ≤ 50
            for k in 1:3
                Vk, Φk = d.V[:, 1:k], Φ[:, 1:k]
                @test norm(Φk - Vk * (hv * Vk' * Φk)) ≤ 50e * norm(Φk)
            end
            # Eckart–Young for the part of f outside the fixed modes
            P = Matrix(qr(sqrt(hv) .* Φ).Q) ./ sqrt(hv)
            g = dist.values - dist.values * (hv * P * P')
            tail = sqrt(sum(abs2, svdvals(sqrt(hx * hv) .* g)[(r - 2):end]))
            F = GridDistribution(d).values
            @test abs(wnorm(dist.values - F, dist) - tail) ≤ 50e * wnorm(dist.values, dist)
        end
        # as many fixed modes as the rank
        d = LowRankDistribution(dist, 3; fixed = Φ)
        @test norm(Φ - d.V * (hv * d.V' * Φ)) ≤ 50e * norm(Φ)
    end

    @testset "the fixed modes keep the moments" begin
        m0 = velocity_moments(dist)
        for r in (3, 4, 6)
            m1 = velocity_moments(LowRankDistribution(dist, r; fixed = Φ))
            for s in 1:3
                @test eltype(m1[s]) === T && length(m1[s]) == 24
                @test maximum(abs, m1[s] - m0[s]) ≤ 1600e * maximum(abs, m0[s])
            end
        end
        # control: without the fixed modes, rank 3 changes the density far beyond the bound
        m3 = velocity_moments(LowRankDistribution(dist, 3))
        @test maximum(abs, m3.density - m0.density) > 16000e * maximum(abs, m0.density)
    end

    @testset "deterministic completion" begin
        distB = grid(T, fB, 24, 40)
        σB = svdvals(sqrt(hx * hv) .* distB.values)
        @test σB[2] > 1e-3 * σB[1] && σB[3] ≤ 100e * σB[1]
        for fixed in (zeros(T, 40, 0), modes(distB))
            Random.seed!(1)
            d1 = LowRankDistribution(distB, 6; fixed)
            after = rand()
            Random.seed!(2)
            d2 = LowRankDistribution(distB, 6; fixed)
            Random.seed!(1)
            @test rand() == after
            @test d1.X == d2.X && d1.S == d2.S && d1.V == d2.V
            @test orthogonality(d1.X, hx) ≤ 50 && orthogonality(d1.V, hv) ≤ 50
            @test maximum(abs, GridDistribution(d1).values - distB.values) ≤
                  100e * maximum(abs, distB.values)
        end
        # The completion comes from the Householder QR of the two leading columns: each column of
        # its orthogonal factor lies in the span of those columns and of the first r unit vectors,
        # where singular vectors of the round-off of fB would not.
        d = LowRankDistribution(distB, 6)
        E = hcat(d.V[:, 1:2], Matrix{T}(I, 40, 6))
        @test norm(d.V - E * (E \ d.V)) ≤ 50e * norm(d.V)
    end

    @testset "a mutable state" begin
        d = LowRankDistribution(dist, 4)
        @test ismutabletype(typeof(d))
        d6 = LowRankDistribution(dist, 6; fixed = Φ)
        d.X, d.S, d.V, d.nfixed = d6.X, d6.S, d6.V, d6.nfixed
        @test size(d.X) == (24, 6) && size(d.S) == (6, 6) && size(d.V) == (40, 6)
        @test d.nfixed == 3
        @test GridDistribution(d).values == GridDistribution(d6).values
        @test velocity_moments(d) == velocity_moments(d6)
        # an assigned Diagonal and an assigned view are stored as equal Matrix{T} values
        Sd = Diagonal(randn(Xoshiro(18), T, 6))
        Vp = randn(Xoshiro(19), T, 43, 6)
        d.S = Sd
        d.V = view(Vp, 2:41, :)
        @test d.S isa Matrix{T} && d.S == Sd
        @test d.V isa Matrix{T} && d.V == Vp[2:41, :]
    end

    @testset "rank min(nx, nv)" begin
        for (nx, nv) in ((24, 40), (40, 24))
            dd = grid(T, fA, nx, nv)
            d = LowRankDistribution(dd, min(nx, nv))
            @test maximum(abs, GridDistribution(d).values - dd.values) ≤
                  100e * maximum(abs, dd.values)
        end
        dd = grid(T, fA, 40, 24)
        d = LowRankDistribution(dd, 24; fixed = modes(dd))
        @test maximum(abs, GridDistribution(d).values - dd.values) ≤
              100e * maximum(abs, dd.values)
    end

    @testset "the zero matrix" begin
        dz = GridDistribution(zeros(T, 24, 40), T.(XD), T.(VD))
        for fixed in (zeros(T, 40, 0), Φ)
            d = LowRankDistribution(dz, 4; fixed)
            @test iszero(d.S) && iszero(GridDistribution(d).values)
            @test orthogonality(d.X, hx) ≤ 50 && orthogonality(d.V, hv) ≤ 50
            @test all(iszero, velocity_moments(d))
            @test d.nfixed == size(fixed, 2)
        end
        d = LowRankDistribution(dz, 4; fixed = Φ)
        @test norm(Φ - d.V * (hv * d.V' * Φ)) ≤ 50e * norm(Φ)
    end

    @testset "refused inputs" begin
        for r in (0, -1, 25)
            @test_throws Regex("^ArgumentError: the rank $r is not in 1:24") LowRankDistribution(
                dist, r)
        end
        @test LowRankDistribution(dist, 24) isa LowRankDistribution{T}
        @test_throws r"^ArgumentError: 3 fixed modes exceed the rank 2" LowRankDistribution(
            dist, 2; fixed = Φ)
        v = collect(dist.v)
        dependent = r"^ArgumentError: the fixed modes are linearly dependent"
        @test_throws dependent LowRankDistribution(dist, 4; fixed = hcat(one.(v), v, 2 .*
                                                                                     v))
        @test_throws dependent LowRankDistribution(dist, 4; fixed = hcat(one.(v), zero.(v)))
        # one fixed mode: a zero mode is refused, the constant is the first column of V
        @test_throws dependent LowRankDistribution(dist, 4; fixed = zeros(T, 40, 1))
        # two modes whose weighted singular values are 1 and c nv eps(T) by construction, on
        # both sides of the threshold nv eps(T) σ_max
        U = Matrix(qr(hcat(one.(v), v)).Q)
        θ = T(0.3)
        W = [cos(θ) -sin(θ); sin(θ) cos(θ)]
        Φc(c) = U * Diagonal(T[1, T(c) * 40 * e]) * W' ./ sqrt(hv)
        @test_throws dependent LowRankDistribution(dist, 4; fixed = Φc(0.8))
        dc = LowRankDistribution(dist, 4; fixed = Φc(1.25))
        @test dc.nfixed == 2 && eltype(dc) === T && eltype(dc.V) === T
        d1 = LowRankDistribution(dist, 4; fixed = ones(T, 40, 1))
        @test d1.nfixed == 1
        @test norm(d1.V[:, 1] * (hv * sum(d1.V[:, 1])) - ones(T, 40)) ≤ 50e * sqrt(T(40))
        @test_throws r"^DimensionMismatch: fixed modes of 39 rows" LowRankDistribution(
            dist, 4;
            fixed = Φ[1:39, :])
        for bad in (T(NaN), T(Inf))
            f = copy(dist.values)
            f[3, 4] = bad
            for fixed in (zeros(T, 40, 0), Φ)
                err = caught(() -> LowRankDistribution(
                    GridDistribution(dist.x, dist.v, f), 4;
                    fixed))
                @test err isa ArgumentError && occursin("non-finite", err.msg)
            end
            Φn = copy(Φ)
            Φn[5, 2] = bad
            err = caught(() -> LowRankDistribution(dist, 4; fixed = Φn))
            @test err isa ArgumentError && occursin("non-finite", err.msg)
        end
    end

    @testset "the factor constructor and the space refuse wrong sizes" begin
        @test_throws r"^ArgumentError: a periodic x grid needs at least one node" GridFactorSpace(
            range(zero(T), one(T); length = 0), dist.v)
        @test_throws r"^ArgumentError: a bounded velocity grid needs at least two nodes, got 1" GridFactorSpace(
            dist.x, dist.v[1:1])
        @test GridFactorSpace(dist.x[1:1], dist.v[1:2]) isa GridFactorSpace{T}
        X, S, V = zeros(T, 24, 2), zeros(T, 2, 2), zeros(T, 40, 2)
        @test LowRankDistribution(space, X, S, V).nfixed == 0
        @test LowRankDistribution(space, X, S, V; nfixed = 2).nfixed == 2
        for nfixed in (3, -1)
            @test_throws Regex("^ArgumentError: the number of fixed modes $nfixed is not in 0:2") LowRankDistribution(
                space, X, S, V; nfixed)
        end
        sizes = r"^DimensionMismatch: factors of sizes"
        @test_throws sizes LowRankDistribution(space, zeros(T, 23, 2), S, V)
        @test_throws sizes LowRankDistribution(space, X, zeros(T, 2, 3), V)
        @test_throws sizes LowRankDistribution(space, X, zeros(T, 3, 2), V)
        @test_throws sizes LowRankDistribution(space, X, S, zeros(T, 40, 3))
        @test_throws sizes LowRankDistribution(space, X, S, zeros(T, 39, 2))
        @test_throws r"^ArgumentError: the rank 0 is not in 1:24" LowRankDistribution(
            space,
            zeros(T, 24, 0), zeros(T, 0, 0), zeros(T, 40, 0))
        @test LowRankDistribution(space, zeros(T, 24, 24), zeros(T, 24, 24),
            zeros(T, 40, 24)) isa LowRankDistribution{T}
        @test_throws r"^ArgumentError: the rank 25 is not in 1:24" LowRankDistribution(
            space,
            zeros(T, 24, 25), zeros(T, 25, 25), zeros(T, 40, 25))
        # the same guards on wrapped factors
        Xp = zeros(T, 30, 3)
        Xw, Sw, Vw = view(Xp, 3:26, :), Diagonal(ones(T, 3)), transpose(zeros(T, 3, 40))
        @test LowRankDistribution(space, Xw, Sw, Vw).nfixed == 0
        @test_throws sizes LowRankDistribution(space, view(Xp, 1:23, :), Sw, Vw)
        @test_throws sizes LowRankDistribution(space, Xw, Sw, transpose(zeros(T, 3, 39)))
        @test_throws r"^ArgumentError: the rank 0 is not in 1:24" LowRankDistribution(
            space, view(Xp, 1:24, 1:0), Diagonal(T[]), view(zeros(T, 40, 1), :, 1:0))
        @test_throws r"^ArgumentError: the number of fixed modes 4 is not in 0:3" LowRankDistribution(
            space, Xw, Sw, Vw; nfixed = 4)
    end

    @testset "the factor types" begin
        rng = Xoshiro(20)
        X, S, V = randn(rng, T, 24, 3), randn(rng, T, 3, 3), randn(rng, T, 40, 3)
        # two type parameters and concrete Matrix fields
        d = LowRankDistribution(space, X, S, V; nfixed = 1)
        @test typeof(d) === LowRankDistribution{T, typeof(space)}
        for k in (:X, :S, :V)
            @test fieldtype(typeof(d), k) === Matrix{T}
        end
        @test all(k -> isconcretetype(fieldtype(typeof(d), k)), fieldnames(typeof(d)))
        # a Matrix{T} factor is stored without a copy
        @test d.X === X && d.S === S && d.V === V
        X[1, 1] += one(T)
        @test d.X[1, 1] == X[1, 1]
        # a view, a Diagonal, a transpose and an adjoint are stored as equal new Matrix{T} values
        Xp = randn(rng, T, 30, 3)
        Xw = view(Xp, 3:26, :)
        Sw = Diagonal(randn(rng, T, 3))
        Vw = transpose(randn(rng, T, 3, 40))
        X0, S0, V0 = Matrix(Xw), Matrix(Sw), Matrix(Vw)
        dw = LowRankDistribution(space, Xw, Sw, Vw)
        @test dw.X isa Matrix{T} && dw.S isa Matrix{T} && dw.V isa Matrix{T}
        @test dw.X == X0 && dw.S == S0 && dw.V == V0
        @test typeof(dw) === typeof(d)
        Xp[3, 1] += one(T)
        @test dw.X == X0
        Va = randn(rng, T, 3, 40)'
        da = LowRankDistribution(space, X, S, Va)
        @test da.V isa Matrix{T} && da.V == Matrix(Va)
        F0 = X0 * S0 * V0'
        @test maximum(abs, GridDistribution(dw).values - F0) ≤ 8eps(T) * maximum(abs, F0)
        # a factor of the other element type is refused
        O = T === Float64 ? Float32 : Float64
        nomethod = r"^MethodError: no method matching (VlasovMethods\.)?LowRankDistribution\("
        @test_throws nomethod LowRankDistribution(space, O.(X), S, V)
        @test_throws nomethod LowRankDistribution(space, X, O.(S), V)
        @test_throws nomethod LowRankDistribution(space, X, S, O.(V))
    end

    @testset "the reconstruction and the factored moments" begin
        X, _ = orthonormalize_x(space, randn(Xoshiro(6), T, 24, 4))
        V, _ = orthonormalize_v(space, randn(Xoshiro(7), T, 40, 4))
        S = randn(Xoshiro(8), T, 4, 4)
        d = LowRankDistribution(space, X, S, V)
        G = GridDistribution(d)
        @test G.x == space.x && G.v == space.v
        @test maximum(abs, G.values - X * S * V') ≤ 8e * maximum(abs, G.values)
        mg, mf = velocity_moments(G), velocity_moments(d)
        for s in 1:3
            @test eltype(mf[s]) === T
            @test maximum(abs, mf[s] - mg[s]) ≤ 50e * maximum(abs, mg[s])
        end
    end

    @testset "the moments do not form f" begin
        # a 512 × 512 grid holds 2 MiB of Float64 values, 1 MiB of Float32 values
        big = GridDistribution(zeros(T, 512, 512), T.(XD), T.(VD))
        bs = GridFactorSpace(big)
        Xb, _ = orthonormalize_x(bs, randn(Xoshiro(9), T, 512, 8))
        Vb, _ = orthonormalize_v(bs, randn(Xoshiro(10), T, 512, 8))
        db = LowRankDistribution(bs, Xb, randn(Xoshiro(11), T, 8, 8), Vb)
        full = 512 * 512 * sizeof(T)
        @test min_allocated(velocity_moments, db) < full ÷ 8
        @test min_allocated(d -> velocity_moments(GridDistribution(d)), db) > full
    end

    @testset "point evaluation" begin
        d = LowRankDistribution(dist, 6; fixed = Φ)
        G = GridDistribution(d)
        L = T(4π)
        xs = T[0, 0.3, last(dist.x), last(dist.x) + 0.2, L - eps(L), 3L + 0.1, -2L + 1.3]
        vs = T[-10, 10, 0.1, -9.99, 2.5, first(dist.v) + 5step(dist.v)]
        # the given factors are not zero at the end nodes, so the last-cell rule at v = v_b
        # changes the value there; the factorisation of fA is round-off there
        Xg, _ = orthonormalize_x(space, randn(Xoshiro(12), T, 24, 4))
        Vg, _ = orthonormalize_v(space, randn(Xoshiro(13), T, 40, 4))
        dg = LowRankDistribution(space, Xg, randn(Xoshiro(14), T, 4, 4), Vg)
        @test minimum(abs, GridDistribution(dg).values[:, [1, end]]) > 0
        for dd in (d, dg)
            Gd = GridDistribution(dd)
            bound = 50e * maximum(abs, Gd.values)
            for x in xs, v in vs

                value = evaluate(dd, [x], [v])
                @test value isa T
                @test abs(value - evaluate(Gd, [x], [v])) ≤ bound
                @test dd(x, v) == value
                @test dd([x], [v]) == value
            end
        end
        for x in xs, v in T[-10.01, 10.01, -100, 100, NaN]

            @test evaluate(d, [x], [v]) === zero(T)
        end
        for x in T[NaN, Inf]
            # `Int` of the non-finite cell index, as in the evaluation of the grid distribution
            inexact = Regex("^InexactError: $(Int)\\($(repr(x))\\)")
            @test_throws inexact evaluate(G, [x], [T(0.1)])
            @test_throws inexact evaluate(d, [x], [T(0.1)])
        end
    end
end

# The expected values of `invariants(field, Y)` are sums over the dense nx × nv values, with the
# potential of the full-order model.

# a state with a momentum of 6.28 that is not symmetric under (x, v) → (-x, -v)
function asymmetric(T)
    (x, v) -> (1 + T(0.3) * cos(x / 2) + T(0.1) * sin(x)) *
              (exp(-(v - T(0.5))^2 / 2) + T(0.2) * v^2 * exp(-v^2 / 2) * sin(x / 2)) /
              sqrt(T(2π))
end

function grid_case(T, f = asymmetric(T); nx = 16, nv = 32, V = 8,
        closure = PeriodicVelocityClosure())
    basis = FFTWBasis((zero(T), T(4π)), nx)
    dist = GridDistribution(
        [f(x, v) for x in basis.xgrid[1:nx], v in range(-T(V), T(V); length = nv)],
        (zero(T), T(4π)), (-T(V), T(V)))
    G = VlasovPoisson(dist, Potential(basis)).work
    return (; dist, G, field = LowRankFields1D1V(GridFactorSpace(dist), G; closure))
end

# the shift V² of the shifted gauge is 36
function spline_case(T, f = asymmetric(T); nx = 12, nv = 24, gauge = ShiftedKineticEnergy())
    xb = PeriodicBSplineBasis(UniformMesh(nx, zero(T) .. T(4π)), 3)
    vb = BSplineBasis(UniformMesh(nv - 3, -T(6) .. T(6)), 3, Free())
    dist = TensorSplineDistribution(xb, vb, f)
    model = VlasovPoisson(dist, Potential(xb); energy_gauge = gauge)
    shift = gauge isa ShiftedKineticEnergy ? T(36) : zero(T)
    field = SplineLowRankFields1D1V(SplineFactorSpace(dist); energy_gauge = gauge)
    return (; dist, model, shift, field)
end

dense(Y::LowRankDistribution) = Y.X * Y.S * Y.V'
dense(Y::LowRankParityDistribution) = Y.f0' .+ dense(Y.plus) .+ dense(Y.minus)

function grid_energy(dist, G, F)
    hx, hv = step(dist.x), step(dist.v)
    ρ = hv .* vec(sum(F; dims = 2))
    return hx * hv * sum(F .* collect(dist.v)' .^ 2) / 2 + hx * dot(ρ, G * ρ) / 2
end

function dense_invariants(P::NamedTuple{(:dist, :G, :field)}, F)
    v = collect(P.dist.v)'
    h = step(P.dist.x) * step(P.dist.v)
    energy = grid_energy(P.dist, P.G, F)
    return (; mass = h * sum(F), momentum = h * sum(F .* v), energy,
        evolved_energy = energy, l2 = sqrt(h * sum(abs2, F)), minimum = minimum(F))
end

function dense_invariants(P::NamedTuple{(:dist, :model, :shift, :field)}, A)
    qx, qv = P.dist.xquadrature, P.dist.vquadrature
    W, v = quadrature_weights(qx) * quadrature_weights(qv)', quadrature_nodes(qv)'
    f = basis_values(qx, 0)' * A * basis_values(qv, 0)
    load = VlasovMethods._spline_load(P.model, A)
    field_energy = dot(VlasovMethods._load_potential(P.model, load), load) / 2
    return (; mass = sum(W .* f), momentum = sum(W .* f .* v),
        energy = sum(W .* f .* v .^ 2) / 2 + field_energy,
        evolved_energy = sum(W .* f .* (v .^ 2 .- P.shift)) / 2 + field_energy,
        l2 = sqrt(sum(W .* f .^ 2)), minimum = minimum(f))
end

# copies of every array of a state, and of every array of a workspace that is not scratch
arrays(Y::LowRankDistribution) = deepcopy((Y.X, Y.S, Y.V, Y.nfixed, Y.discarded))
arrays(Y::LowRankParityDistribution) = (copy(Y.f0), arrays(Y.plus), arrays(Y.minus))
function arrays(w::Union{LowRankFields1D1V, SplineLowRankFields1D1V})
    names = filter(n -> getfield(w, n) isa AbstractArray, fieldnames(typeof(w)))
    return map(n -> copy(getfield(w, n)), names)
end

const INVARIANTS = (
    :mass, :momentum, :energy, :evolved_energy, :l2, :minimum, :discarded)

@testset "invariants, $T" for T in (Float64, Float32)
    rtol = T === Float64 ? 1e-12 : 2e-4

    @testset "against dense sums" begin
        for P in (grid_case(T), spline_case(T), spline_case(T; gauge = UnshiftedKineticEnergy())),
            Y in (LowRankDistribution(P.dist, 6), LowRankParityDistribution(P.dist, (4, 4)))

            before = (arrays(Y), arrays(P.field))
            inv = invariants(P.field, Y)
            @test (arrays(Y), arrays(P.field)) == before
            expected = dense_invariants(P, dense(Y))
            @test keys(inv) == INVARIANTS
            @test inv isa NamedTuple{INVARIANTS, NTuple{7, T}}
            @test expected.momentum > 6
            for k in keys(expected)
                @test abs(inv[k] - expected[k]) ≤ rtol * max(abs(expected[k]), one(T))
            end
            @test iszero(inv.discarded)
            @test (@inferred invariants(P.field, Y)) == inv
        end
        # the two energies differ by the shift of the gauge, (V²/2) M
        P = spline_case(T)
        inv = invariants(P.field, LowRankDistribution(P.dist, 6))
        @test inv.energy - inv.evolved_energy ≈ 18 * inv.mass rtol = 64 * rtol
        # `discarded` of a state, and of the two parts of a parity state
        P = grid_case(T)
        Y, Z = LowRankDistribution(P.dist, 6), LowRankParityDistribution(P.dist, (4, 4))
        Y.discarded, Z.plus.discarded, Z.minus.discarded = T(2), T(3), T(4)
        @test invariants(P.field, Y).discarded === T(2)
        @test invariants(P.field, Z).discarded === T(5)
    end

    @testset "a call between two steps does not change the second" begin
        for P in (grid_case(T), spline_case(T))
            run = map((false, true)) do called
                Y = LowRankDistribution(P.dist, 4)
                for _ in 1:2
                    lowrank_step!(Y, ProjectorSplitting(:strang), P.field, 0, T(0.01))
                    called && invariants(P.field, Y)
                end
                dense(Y)
            end
            @test run[1] == run[2]
        end
    end

    @testset "the bounded closure" begin
        wide(x, v) = asymmetric(T)(x, v) + T(0.01)
        P = grid_case(T, wide; V = 6, closure = BoundedVelocityClosure())
        close(a, b) = isapprox(a, b; rtol = T === Float64 ? 1e-12 : 1e-5)
        for Y in (LowRankDistribution(P.dist, 6), LowRankParityDistribution(P.dist, (4, 4)))
            inv = invariants(P.field, Y)
            F = dense(Y)
            E = grid_energy(P.dist, P.G, F)
            F[:, [1, end]] .= 0
            Ẽ = grid_energy(P.dist, P.G, F)
            @test E - Ẽ > 1e-3 * E
            @test close(inv.energy, E)
            @test close(inv.evolved_energy, Ẽ)
        end
    end

    @testset "zero, scaled and non-finite states" begin
        for P in (grid_case(T), spline_case(T))
            Y = LowRankDistribution(P.dist, 6)
            inv = invariants(P.field, Y)
            scaled(c) = LowRankDistribution(Y.space, Y.X, T(c) .* Y.S, Y.V)
            zero_state = LowRankParityDistribution(P.dist, (4, 4))
            zero_state.f0 .= 0
            zero_state.plus.S .= 0
            zero_state.minus.S .= 0
            @test all(iszero, invariants(P.field, scaled(0)))
            @test all(iszero, invariants(P.field, zero_state))
            for c in (1e8, 1e-8, 1e-30), k in (:mass, :momentum, :l2)

                @test invariants(P.field, scaled(c))[k] ≈ T(c) * inv[k] rtol = 512 * eps(T)
            end
            Z = LowRankParityDistribution(P.dist, (4, 4))
            for bad in (T(NaN), T(Inf)),
                (state, core) in ((Y, Y.S), (Z, Z.plus.S), (Z, Z.minus.S))

                kept, core[1, 1] = core[1, 1], bad
                b = invariants(P.field, state)
                @test !any(isfinite, (b.mass, b.energy, b.evolved_energy, b.l2))
                @test isnan(bad) ? isnan(b.minimum) : !isfinite(b.minimum)
                core[1, 1] = kept
            end
        end
    end

    @testset "a workspace of another space" begin
        P, Q = grid_case(T), spline_case(T)
        S = T === Float64 ? Float32 : Float64
        for f in (d -> LowRankDistribution(d, 6), d -> LowRankParityDistribution(d, (4, 4)))
            Y, Z = f(P.dist), f(Q.dist)
            @test_throws r"^ArgumentError: .*of grid size \(16, 32\); got \(16, 30\)" invariants(
                grid_case(T; nv = 30).field, Y)
            @test_throws r"^ArgumentError: .*takes a field of the state's factor space" invariants(
                Q.field, Y)
            @test_throws r"^ArgumentError: .*takes a field of the state's factor space" invariants(
                P.field, Z)
            @test_throws r"^ArgumentError: .*takes a field of the element type" invariants(
                grid_case(S).field, Y)
            @test_throws r"^ArgumentError: .*the field's v basis does not match" invariants(
                spline_case(T; nv = 26).field, Z)
        end
    end

    @testset "no nx × nv array" begin
        n = 512
        space = GridFactorSpace(GridDistribution(zeros(T, n, n), T.(XD), T.(VD)))
        G = Matrix{T}(I, n, n)
        field = LowRankFields1D1V(space, G)
        X, _ = orthonormalize_x(space, randn(Xoshiro(1), n, 4) .|> T)
        V, _ = orthonormalize_v(space, randn(Xoshiro(2), n, 4) .|> T)
        Y = LowRankDistribution(space, X, Matrix{T}(I, 4, 4), V)
        full = n * n * sizeof(T)
        @test min_allocated(invariants, field, Y) < full ÷ 8
        @test min_allocated((w, Y) -> sum(dense(Y)), field, Y) ≥ full
    end
end
