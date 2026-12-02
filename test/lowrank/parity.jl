using HDF5: h5read
using LinearAlgebra: I, dot, istriu, norm, svd, svdvals
using PoissonSolvers: FFTWBasis, Potential
using Random: Xoshiro, rand, randn
using Test
using VlasovMethods
using VlasovMethods: LowRankFields1D1V, orthonormalize_v, orthonormalize_x

include("../helpers/dense_parity.jl")

# Every fixture lies on x ∈ [0, 4π), v ∈ [-7.5, 7.5], with `G` the Green's matrix of the model's
# FFT backend. The expected values come from the dense transcription of the algorithm in
# `test/helpers/dense_parity.jl`, from `ParitySplitting`, the full-rank parity splitting, or
# from the conservation laws of the formulation.

maxwellian(v) = exp(-v^2 / 2) / sqrt(2 * oftype(v, π))

# (1 + α cos(x/2)) M(v) (1 + β v) on nx × nv nodes, its model, its factorisation at `rank` and the
# workspace of the fields
function fixture(
        T; nx = 16, nv = 32, α = 0.2, β = 0.3, rank = (6, 6), background = nothing,
        f₀ = (x, v) -> (1 + T(α) * cos(x / 2)) * maxwellian(v) * (1 + T(β) * v))
    xd = (zero(T), T(4π))
    dist = GridDistribution(zeros(T, nx, nv), xd, (T(-7.5), T(7.5)))
    dist.values .= [f₀(x, v) for x in dist.x, v in dist.v]
    model = VlasovPoisson(dist, Potential(FFTWBasis(xd, nx)))
    Y = LowRankParityDistribution(dist, rank; background)
    field = LowRankFields1D1V(Y.plus.space, model.work)
    return (; dist, model, Y, field, G = model.work)
end

rel(a, b) = norm(a .- b) / norm(b)
values_of(Y) = GridDistribution(Y).values
ranks(Y) = (size(Y.plus.S, 1), size(Y.minus.S, 1))
function factors(Y)
    (copy(Y.f0), copy(Y.plus.X), copy(Y.plus.S), copy(Y.plus.V), copy(Y.minus.X),
        copy(Y.minus.S), copy(Y.minus.V))
end
status(Y) = all(isfinite, Y.plus.S) && all(isfinite, Y.minus.S)

function orthonormality(o)
    max(norm(step(o.space.x) .* (o.X' * o.X) - I), norm(step(o.space.v) .* (o.V' * o.V) -
                                                        I))
end

even_bits(V) = V == V[end:-1:1, :]
odd_bits(V) = V == -V[end:-1:1, :]

# H = hx hv Σ f v²/2 + (hx/2) ρᵀ G ρ, and the mass hx hv Σ f
function energy(dist, G, f)
    hx, hv = step(dist.x), step(dist.v)
    ρ = hv .* vec(sum(f; dims = 2))
    return hx * hv * sum(f .* (collect(dist.v)' .^ 2 ./ 2)) + (hx / 2) * dot(ρ, G * ρ)
end

# the fixed modes span {1, v²} (f⁺) and v (f⁻)
function fixed_mode_error(Y)
    v = collect(Y.plus.space.v)
    hv = step(Y.plus.space.v)
    proj(Vf, Φ) = norm(Φ - Vf * (hv .* (Vf' * Φ))) / norm(Φ)
    return max(proj(Y.plus.V[:, 1:2], hcat(one.(v), v .^ 2)),
        proj(Y.minus.V[:, 1:1], reshape(v, :, 1)))
end

@testset "factorisation: full rank reproduces the values, low rank keeps the moments, $T" for T in (
    Float32, Float64)
    for rank in ((16, 16), (4, 3))
        (; dist, Y) = fixture(T; rank)
        f = dist.values
        @test Y isa LowRankParityDistribution
        @test Y isa VlasovMethods.DistributionFunction{T, 1, 1}
        @test eltype(Y) == T && size(Y) == size(f)
        @test eltype(Y.f0) == T
        @test ranks(Y) == rank
        @test (Y.plus.nfixed, Y.minus.nfixed) == (2, 1)
        for o in (Y.plus, Y.minus)
            @test eltype(o.X) == eltype(o.S) == eltype(o.V) == T
            @test orthonormality(o) ≤ 50 * eps(T)
            @test istriu(o.S)
        end
        @test fixed_mode_error(Y) ≤ 50 * eps(T)
        g = GridDistribution(Y)
        @test eltype(g.values) == T
        if rank == (16, 16)
            @test maximum(abs, g.values - f) ≤ 100 * eps(T) * maximum(abs, f)
        else
            for (a, b) in zip(velocity_moments(g), velocity_moments(dist))
                @test maximum(abs, a - b) ≤ 200 * eps(T) * maximum(abs, b)
            end
        end
    end
    # a state of high rank in both parts, which the ranks (4, 3) do not reproduce
    (; dist, Y) = fixture(T; rank = (4, 3),
        f₀ = (x, v) -> maxwellian(v - T(0.5) * sin(x / 2)) * (1 + T(0.1) * cos(x)))
    g = GridDistribution(Y)
    @test maximum(abs, g.values - dist.values) > 1e-6 * maximum(abs, dist.values)
    for (a, b) in zip(velocity_moments(g), velocity_moments(dist))
        @test maximum(abs, a - b) ≤ 200 * eps(T) * maximum(abs, b)
    end
    # the columns after the fixed modes are the leading right singular vectors of the part outside
    # them, so the weighted error of each part is the tail of the singular values of that part
    hx, hv = step(dist.x), step(dist.v)
    for (o, fpart, r) in zip((Y.plus, Y.minus), parity_split(dist.values, Y.f0), (4, 3))
        m = o.nfixed
        Vm = o.V[:, 1:m]
        σ = svdvals(sqrt(hx * hv) .* (fpart - (hv .* (fpart * Vm)) * Vm'))
        err = sqrt(hx * hv) * norm(fpart - o.X * o.S * o.V')
        @test norm(σ[(r - m + 1):end]) > 1e-5 * σ[1]
        @test abs(err - norm(σ[(r - m + 1):end])) ≤
              10 * eps(T) * sqrt(hx * hv) * norm(fpart)
    end
end

@testset "the parity of the bases, bit for bit, $T, nv = $nv" for T in (Float32, Float64),
    nv in (32, 33)

    for rank in ((16, 16), (4, 3))
        (; Y) = fixture(T; nv, rank)
        @test even_bits(Y.plus.V)
        @test odd_bits(Y.minus.V)
        isodd(nv) && @test all(iszero, Y.minus.V[cld(nv, 2), :])
    end
end

@testset "construction: refused inputs and the default background, $T" for T in (Float32, Float64)
    (; dist) = fixture(T)
    v = collect(dist.v)
    M = maxwellian.(v)
    nx, nv = size(dist.values)
    vals = dist.values
    @test_throws r"^ArgumentError: the low-rank parity distribution needs a velocity grid symmetric" LowRankParityDistribution(
        GridDistribution(copy(vals), (zero(T), T(4π)), (T(-5), T(6))), (4, 3))
    @test_throws r"^ArgumentError: the background f0 of the low-rank parity distribution is not even" LowRankParityDistribution(
        dist, (4, 3); background = M .* (1 .+ T(0.1) .* v))
    @test_throws r"^ArgumentError: the background f0 of the parity splitting is a function of v alone.*matrix" LowRankParityDistribution(
        dist, (4, 3); background = zeros(T, nx, nv))
    @test_throws r"^DimensionMismatch: the background of the parity splitting takes nv = \d+ values; got \d+$" LowRankParityDistribution(
        dist, (4, 3); background = M[1:(nv - 1)])
    finite = r"^ArgumentError: the values and the background of the low-rank parity distribution must be finite$"
    @test_throws finite LowRankParityDistribution(dist, (4, 3);
        background = [T(NaN); M[2:end]])
    for bad in (T(NaN), T(Inf))
        w = copy(vals)
        w[3, 5] = bad
        @test_throws finite LowRankParityDistribution(
            GridDistribution(dist.x, dist.v, w), (4, 3))
    end
    for rank in ((1, 3), (4, 0), (17, 3), (4, 17))
        @test_throws r"^ArgumentError: the rank -?\d+ of f[⁺⁻] is not in" LowRankParityDistribution(
            dist, rank)
    end

    # where cld(nv, 2) and fld(nv, 2) are below nx, they bound the ranks
    for (nv, bad) in ((24, ((13, 3), (4, 13))), (25, ((14, 3), (4, 13))))
        d = fixture(T; nv).dist
        for rank in bad
            @test_throws r"^ArgumentError: the rank 1[34] of f[⁺⁻] is not in" LowRankParityDistribution(
                d, rank)
        end
        @test ranks(LowRankParityDistribution(d, (cld(nv, 2), fld(nv, 2)))) ==
              (cld(nv, 2), fld(nv, 2))
    end

    # the default background: the x-mean of the even part, not of the values
    Y = LowRankParityDistribution(dist, (4, 3))
    meaneven = vec(sum((vals .+ vals[:, end:-1:1]) ./ 2; dims = 1)) ./ nx
    meanvals = vec(sum(vals; dims = 1)) ./ nx
    @test eltype(Y.f0) == T
    @test maximum(abs, Y.f0 - meaneven) ≤ 8 * eps(T) * maximum(abs, meaneven)
    @test maximum(abs, Y.f0 - meanvals) > 1e-3 * maximum(abs, meanvals)
    # a given background within the evenness bound is symmetrised
    b = M .+ 2 .* eps(T) .* maximum(M) .* (1:nv) ./ nv
    @test b != b[end:-1:1]
    Yb = LowRankParityDistribution(dist, (4, 3); background = b)
    @test Yb.f0 == Yb.f0[end:-1:1]
    @test maximum(abs, Yb.f0 - M) ≤ 4 * eps(T) * maximum(M)
    # the evenness bound takes the largest absolute value, so a negative background is accepted
    @test LowRankParityDistribution(dist, (4, 3); background = -M).f0 == -M

    # two rows at floatmax(T) in a column and its mirror: the even part of the column sums past
    # floatmax(T), its x-mean does not; the reference mean is taken in BigFloat
    w = copy(vals)
    w[1:2, 3] .= floatmax(T)
    w[1:2, nv - 2] .= floatmax(T)
    @test all(isfinite, w)
    Yw = LowRankParityDistribution(GridDistribution(dist.x, dist.v, w), (4, 3))
    mean = T.(vec(sum(big.(w) .+ big.(w[:, end:-1:1]); dims = 1)) ./ (2 * nx))
    @test eltype(Yw.f0) == T
    @test all(isfinite, Yw.f0)
    @test isapprox(Yw.f0, mean; rtol = 8 * eps(T))
end

@testset "the method object and its guards" begin
    m = LowRankParitySplitting((6, 4))
    @test m isa LowRankParitySplitting
    @test (m.rank, m.minrank, m.tol) == ((6, 4), (6, 4), (0, 0))
    m = LowRankParitySplitting((8, 8); tol = (1e-6, 1e-5), minrank = (2, 1))
    @test (m.rank, m.minrank, m.tol) == ((8, 8), (2, 1), (1e-6, 1e-5))
    @test_throws r"^ArgumentError: LowRankParitySplitting takes a rank" LowRankParitySplitting((
        1, 1))
    @test_throws r"^ArgumentError: LowRankParitySplitting takes a rank" LowRankParitySplitting((
        2, 0))
    @test_throws r"^ArgumentError: LowRankParitySplitting takes 2 ≤ minrank" LowRankParitySplitting(
        (4, 4); minrank = (
            5, 1))
    @test_throws r"^ArgumentError: LowRankParitySplitting takes 2 ≤ minrank" LowRankParitySplitting(
        (4, 4); minrank = (
            1, 1))
    @test_throws r"^ArgumentError: LowRankParitySplitting takes 2 ≤ minrank" LowRankParitySplitting(
        (4, 4); minrank = (
            2, 0))
    @test_throws r"^ArgumentError: LowRankParitySplitting takes 2 ≤ minrank" LowRankParitySplitting(
        (4, 4); minrank = (
            2, 5))
    for bad in (-1e-3, NaN, Inf)
        @test_throws r"^ArgumentError: LowRankParitySplitting takes finite tolerances" LowRankParitySplitting(
            (4, 4); tol = (bad, 0))
        @test_throws r"^ArgumentError: LowRankParitySplitting takes finite tolerances" LowRankParitySplitting(
            (4, 4); tol = (0, bad))
    end
    for T in (Float32, Float64)
        (; Y, field) = fixture(T)
        before = factors(Y)
        for rank in ((17, 4), (4, 17))
            @test_throws r"^ArgumentError: the rank 17 of f[⁺⁻] is not in" lowrank_step!(
                Y, LowRankParitySplitting(rank; minrank = (2, 1)), field, 0, 0.05)
            @test factors(Y) == before
        end
        # on 16 × 24 the even and the odd subspace of 12 dimensions bound the ranks
        (; Y, field) = fixture(T; nv = 24)
        before = factors(Y)
        for rank in ((13, 4), (4, 13))
            @test_throws r"^ArgumentError: the rank 13 of f[⁺⁻] is not in" lowrank_step!(
                Y, LowRankParitySplitting(rank; minrank = (2, 1)), field, 0, 0.05)
            @test factors(Y) == before
        end
        # a state below minrank is refused before any write: its trial spaces cannot reach it
        for (rank, pattern) in ((
            (2, 6), r"^ArgumentError: the rank 2 of f⁺ is below minrank"),
            ((8, 1), r"^ArgumentError: the rank 1 of f⁻ is below minrank"))
            (; Y, field) = fixture(T; rank)
            before = factors(Y)
            for τ in (0.05, 0)
                @test_throws pattern lowrank_step!(
                    Y, LowRankParitySplitting((8, 8)), field, 0, τ)
                @test factors(Y) == before
            end
        end
        # a state at minrank steps, and grows to the ranks of the method
        (; Y, field) = fixture(T)
        lowrank_step!(Y, LowRankParitySplitting((8, 8); minrank = (6, 6)), field, 0, 0.05)
        @test status(Y)
        @test ranks(Y) == (8, 8)
        @test eltype(Y.plus.S) == eltype(Y.minus.S) == T
    end
end

@testset "one step equals the dense transcription, $T" for T in (Float32, Float64)
    bound = T == Float64 ? 1e-12 : 1e-4
    for (method, rmax, rmin, tol) in (
        (LowRankParitySplitting((6, 6)), (6, 6), (6, 6), (zero(T), zero(T))),
        (LowRankParitySplitting((8, 8); tol = (1e-6, 1e-6), minrank = (2, 1)),
        (8, 8), (2, 1), (T(1e-6), T(1e-6))),
    # a tolerance above the norm leaves each part at its own least rank
        (LowRankParitySplitting((8, 8); tol = (10, 10), minrank = (5, 3)),
        (8, 8), (5, 3), (T(10), T(10))))
        (; Y, field, G) = fixture(T)
        f₀ = values_of(Y)
        d = dense_parity_case(Y.plus.space, G, Y.f0)
        op, om = dense_objects(Y)
        op, om = dense_parity_step(d, op, om, T(0.05); tol, rmax, rmin)
        @test lowrank_step!(Y, method, field, 0, 0.05) === Y
        @test rel(Y.plus.X * Y.plus.S * Y.plus.V', dense_object(op)) ≤ bound
        @test rel(Y.minus.X * Y.minus.S * Y.minus.V', dense_object(om)) ≤ bound
        @test ranks(Y) == (size(op.S, 1), size(om.S, 1))
        @test maximum(abs, values_of(Y) - f₀) > 1000 * eps(T) * maximum(abs, f₀)
        for o in (Y.plus, Y.minus)
            @test eltype(o.X) == eltype(o.S) == eltype(o.V) == T
        end
    end
    # A state of high rank whose density and drift are sums of eight Fourier modes in x with
    # seeded coefficients, so that no span of a few x factors holds the others.
    rng = Xoshiro(7)
    a, b, φ = T.(0.05 .* randn(rng, 8)), T.(0.2 .* randn(rng, 8)), T.(2π .* rand(rng, 8))
    profile(c, x) = sum(c[k] * cos(k * x / 2 + φ[k]) for k in 1:8)
    generic(x, v) = (1 + profile(a, x)) * maxwellian(v - profile(b, x))
    # On 64 × 128 at rank (4, 4) the closed space has 17 of 64 columns, so the K-step reaches the
    # result; on 16 × 256 at rank (6, 6) the odd basis of the f⁻ substep has 90 of 128 columns,
    # so the velocity range of the increment does. The oracle state and the state of high rank
    # are stepped on both grids.
    oracle(x, v) = (1 + T(0.2) * cos(x / 2)) * maxwellian(v) * (1 + T(0.3) * v)
    for (nx, nv, rank) in ((64, 128, (4, 4)), (16, 256, (6, 6))), f₀ in (oracle, generic)

        (; Y, field, G) = fixture(T; nx, nv, rank, f₀)
        d = dense_parity_case(Y.plus.space, G, Y.f0)
        op, om = dense_objects(Y)
        op, om = dense_parity_step(d, op, om, T(0.05);
            tol = (zero(T), zero(T)), rmax = rank, rmin = rank)
        lowrank_step!(Y, LowRankParitySplitting(rank), field, 0, 0.05)
        @test rel(Y.plus.X * Y.plus.S * Y.plus.V', dense_object(op)) ≤ bound
        @test rel(Y.minus.X * Y.minus.S * Y.minus.V', dense_object(om)) ≤ bound
        @test ranks(Y) == (size(op.S, 1), size(om.S, 1)) == rank
        for o in (Y.plus, Y.minus)
            @test eltype(o.X) == eltype(o.S) == eltype(o.V) == T
        end
    end
    # The state of high rank on 16 × 64, with other ranks, tolerances and least ranks per part. A
    # truncation to a fixed rank drops the directions of a smaller trial space to second order in
    # τ, and tolerances of 1e-10 keep them; in Float32 a tolerance below eps(T) sets the rank by
    # round-off, so it takes 1e-5.
    ε = T == Float64 ? 1e-10 : 1e-5
    for (method, rmax, rmin, tol) in (
        (LowRankParitySplitting((4, 4)), (4, 4), (4, 4), (zero(T), zero(T))),
        (LowRankParitySplitting((6, 5); tol = (1e-4, 1e-3), minrank = (3, 2)),
        (6, 5), (3, 2), (T(1e-4), T(1e-3))),
        (LowRankParitySplitting((12, 14); tol = (ε, ε), minrank = (3, 2)),
        (12, 14), (3, 2), (T(ε), T(ε))))
        (; Y, field, G) = fixture(T; nv = 64, rank = (4, 4), f₀ = generic)
        d = dense_parity_case(Y.plus.space, G, Y.f0)
        op, om = dense_objects(Y)
        op, om = dense_parity_step(d, op, om, T(0.05); tol, rmax, rmin)
        lowrank_step!(Y, method, field, 0, 0.05)
        @test rel(Y.plus.X * Y.plus.S * Y.plus.V', dense_object(op)) ≤ bound
        @test rel(Y.minus.X * Y.minus.S * Y.minus.V', dense_object(om)) ≤ bound
        @test ranks(Y) == (size(op.S, 1), size(om.S, 1))
    end
end

@testset "twenty steps keep the fixed modes and the parity, $T, nv = $nv" for T in (
        Float32, Float64),
    nv in (32, 33)

    (; Y, field) = fixture(T; nv)
    method = LowRankParitySplitting((6, 6))
    for n in 1:20
        lowrank_step!(Y, method, field, 0.05 * (n - 1), 0.05)
        @test (Y.plus.nfixed, Y.minus.nfixed) == (2, 1)
        @test fixed_mode_error(Y) ≤ 50 * eps(T)
        @test even_bits(Y.plus.V)
        @test odd_bits(Y.minus.V)
        @test ranks(Y) == (6, 6)
    end
end

# an even orthonormal basis of 12 columns whose first two span {1, v²}, and the coefficients
# K = g hv V of a seeded random even g
function truncation_case(T; seed = 3)
    (; dist) = fixture(T)
    space = GridFactorSpace(dist)
    nx, nv = size(space)
    hv = step(space.v)
    v = collect(space.v)
    rng = Xoshiro(seed)
    even(A) = (A .+ A[end:-1:1, :]) ./ 2
    g = permutedims(even(permutedims(T.(randn(rng, nx, nv)))))
    V, _ = orthonormalize_v(space, hcat(one.(v), v .^ 2, even(T.(randn(rng, nv, 10)))))
    return space, V, g * (hv .* V)
end

@testset "the truncation keeps the moments of the fixed modes, $T" for T in (Float32, Float64)
    space, V, K = truncation_case(T)
    hx, hv = step(space.x), step(space.v)
    X, S, V′ = VlasovMethods._truncate_keeping_moments(space, K, V, 2;
        tol = zero(T), minrank = 4, rank = 4)
    @test size(S) == (4, 4) && size(X, 2) == 4 && size(V′, 2) == 4
    @test eltype(X) == eltype(S) == eltype(V′) == T
    @test istriu(S)
    @test V′[:, 1:2] == V[:, 1:2]
    @test norm(hx .* (X' * X) - I) ≤ 50 * eps(T) && norm(hv .* (V′' * V′) - I) ≤ 50 * eps(T)
    em = rel(X * S * V′' * (hv .* V[:, 1:2]), K[:, 1:2])
    @test em ≤ 64 * eps(T)
    # the control: the weighted truncated SVD of the whole of K
    F = svd(sqrt(hx) .* K)
    Kc = (F.U[:, 1:4] * (F.S[1:4] .* F.Vt[1:4, :])) ./ sqrt(hx)
    @test rel(Kc * (V' * (hv .* V[:, 1:2])), K[:, 1:2]) ≥ 1e-3
end

@testset "the truncation's tolerance is relative, and its rank bounds hold, $T" for T in (
    Float32, Float64)
    space, V, K = truncation_case(T)
    hx = step(space.x)
    trunc(K; kw...) = VlasovMethods._truncate_keeping_moments(space, K, V, 2; kw...)
    σ = svdvals(sqrt(hx) .* K[:, 3:end])
    nrm = sqrt(hx) * norm(K)
    # 0.05 keeps every column, 0.3 drops some
    for tol in (T(0.05), T(0.3))
        _, S, _ = trunc(K; tol, minrank = 2, rank = 12)
        _, Ss, _ = trunc(T(1e-6) .* K; tol, minrank = 2, rank = 12)
        r = size(S, 1)
        @test size(Ss, 1) == r
        @test r > 2
        tol == T(0.3) && @test r < 12
        @test (r == 12 ? zero(T) : norm(σ[(r - 1):end])) ≤ tol * nrm
        @test norm(σ[(r - 2):end]) > tol * nrm
    end
    @test size(trunc(K; tol = T(10), minrank = 3, rank = 12)[2], 1) == 3
    @test size(trunc(K; tol = T(10), minrank = 2, rank = 12)[2], 1) == 2
    @test size(trunc(K; tol = zero(T), minrank = 2, rank = 4)[2], 1) == 4
    # with tol = 0 the tail of exact zeros is dropped: σ = (σ₁, 0, …, 0) keeps one column
    Kz = hcat(K[:, 1:3], zeros(T, size(K, 1), 9))
    @test size(trunc(Kz; tol = zero(T), minrank = 2, rank = 12)[2], 1) == 3
    # a tol < 1 whose least rank, 3 here, is below minrank: the clamp gives minrank
    @test size(trunc(Kz; tol = zero(T), minrank = 5, rank = 12)[2], 1) == 5
    # a tol ≥ 1 gives minrank, also where tol ‖f‖ is Inf ⋅ 0
    for tol in (one(T), T(10), T(Inf))
        @test size(trunc(K; tol, minrank = 3, rank = 12)[2], 1) == 3
        _, S, _ = trunc(zero(K); tol, minrank = 3, rank = 12)
        @test size(S, 1) == 3 && eltype(S) == T
    end
    # with zero moment columns the whole tail is ‖f‖, and at tol = 1 the threshold tol ‖f‖ keeps a
    # column above minrank = m in about a third of the seeds by round-off; a tol ≥ 1 keeps none
    for seed in 1:16
        _, Vs, Ks = truncation_case(T; seed)
        K0 = hcat(zeros(T, size(Ks, 1), 2), Ks[:, 3:end])
        _, S, _ = VlasovMethods._truncate_keeping_moments(space, K0, Vs, 2;
            tol = one(T), minrank = 2, rank = 12)
        @test size(S, 1) == 2
    end
    # minrank beyond the singular values of K⊥, two here: the rank is m plus their number
    X, S, V′ = VlasovMethods._truncate_keeping_moments(space, K[:, 1:4], V[:, 1:4], 2;
        tol = zero(T), minrank = 6, rank = 6)
    @test size(S) == (4, 4) && size(X, 2) == 4 && size(V′, 2) == 4
end

@testset "the closed space holds X̂, 1 and G X̂, $T" for T in (Float32, Float64)
    for (nx, nv, k, ncols) in ((64, 128, 8, 17), (16, 32, 12, 16))
        (; dist, G) = fixture(T; nx, nv)
        space = GridFactorSpace(dist)
        hx = step(space.x)
        X̂, _ = orthonormalize_x(space, T.(randn(Xoshiro(5), nx, k)))
        Xa = VlasovMethods._closed_space(space, X̂, G)
        @test eltype(Xa) == T
        @test size(Xa) == (nx, ncols)
        @test norm(hx .* (Xa' * Xa) - I) ≤ 50 * eps(T)
        for A in (X̂, ones(T, nx, 1), G * X̂)
            @test norm(A - Xa * (hx .* (Xa' * A))) ≤ 64 * eps(T) * norm(A)
        end
    end
end

@testset "an odd number of velocity nodes and the least ranks: energy over 400 steps, $T" for T in (
    Float32, Float64)
    # the substeps are implicit midpoint steps solved exactly, so the energy drifts by round-off: it
    # grows linearly with the step count by about the same number of eps(T) in Float32 and Float64,
    # at most 0.16 eps(Float32) and 0.47 eps(Float64) per step on Julia 1.13.4, with and without
    # --check-bounds=yes, where a truncation error would not scale with eps(T); the Float32 bound
    # takes one eps(Float32) per step, 400 eps(Float32) = 4.8e-5, against at most 65 eps(Float32) =
    # 7.7e-6 measured, and scaling f0 by 1 + 2 eps(T) after each step drifts by 630 to 840 eps in
    # both precisions; the Float64 bound is 1e-12, against at most 4.1e-14
    bound = T == Float64 ? 1e-12 : 400 * eps(Float32)
    for (nv, rank) in ((33, (6, 6)), (32, (2, 1)))
        (; dist, Y, field, G) = fixture(T; nv, β = 0, rank)
        method = LowRankParitySplitting(rank)
        H₀ = energy(dist, G, values_of(Y))
        drift = zero(T)
        for n in 1:400
            lowrank_step!(Y, method, field, 0.05 * (n - 1), 0.05)
            drift = max(drift, abs(energy(dist, G, values_of(Y)) - H₀) / abs(H₀))
        end
        @test eltype(Y.plus.S) == T
        @test ranks(Y) == rank
        @test drift ≤ bound
        @test maximum(abs, values_of(Y) - dist.values) > 1e-6 * maximum(abs, dist.values)
    end
end

@testset "full rank reproduces ParitySplitting over twenty steps, $T" for T in (Float32, Float64)
    (; dist, model, Y, field) = fixture(T; β = 0, rank = (16, 16))
    nx, nv = size(dist.values)
    method = LowRankParitySplitting((16, 16))
    for n in 1:20
        lowrank_step!(Y, method, field, 0.05 * (n - 1), 0.05)
    end
    z = mktempdir() do dir
        file = joinpath(dir, "run.h5")
        run!(ParitySplitting(model, (0, 1), 0.05), file)
        h5read(file, "z")
    end
    @test size(z, 2) == 21
    f = reshape(z[:, 21], nx, nv)
    @test eltype(f) == T
    @test norm(values_of(Y) - f) / norm(f) ≤ (T == Float64 ? 1e-10 : 1e-4)
    @test norm(f - reshape(z[:, 1], nx, nv)) > 1e-4 * norm(f)
end

@testset "the decided edges: a non-finite step, $T" for T in (Float32, Float64)
    (; Y, field) = fixture(T)
    method = LowRankParitySplitting((6, 6))
    before = factors(Y)
    pattern = r"^the step τ is not finite in the element type Float(32|64) of the state; got τ = (NaN|Inf|-Inf|1\.0e39)(32)?$"
    τs = T == Float32 ? (NaN, Inf, -Inf, 1e39) : (NaN, Inf, -Inf)
    for τ in τs
        e = try
            lowrank_step!(Y, method, field, 0, τ)
            nothing
        catch err
            err
        end
        @test e isa ArgumentError
        @test e isa ArgumentError && occursin(pattern, e.msg)
        @test factors(Y) == before
    end
end

@testset "the decided edges: a field of the bounded closure, $T" for T in (Float32, Float64)
    (; Y, G) = fixture(T)
    before = factors(Y)
    bounded = LowRankFields1D1V(Y.plus.space, G; closure = BoundedVelocityClosure())
    @test_throws r"^ArgumentError: .*periodic velocity closure" lowrank_step!(
        Y, LowRankParitySplitting((6, 6)), bounded, 0, 0.05)
    @test factors(Y) == before
end

@testset "the decided edges: the float type of τ, a zero step and a homogeneous state" begin
    (; Y, field) = fixture(Float32)
    Z = deepcopy(Y)
    method = LowRankParitySplitting((6, 6))
    lowrank_step!(Y, method, field, 0, 0.05)
    lowrank_step!(Z, method, field, 0.0f0, 0.05f0)
    @test factors(Y) == factors(Z)
    @test eltype(Y.plus.S) == Float32

    for T in (Float32, Float64)
        (; Y, field) = fixture(T)
        f₀ = values_of(Y)
        lowrank_step!(Y, LowRankParitySplitting((6, 6)), field, 0, 0)
        @test maximum(abs, values_of(Y) - f₀) ≤ 8 * eps(T) * maximum(abs, f₀)

        # a zero step of a rank-adaptive method returns the state unchanged, untruncated
        a = fixture(T; rank = (4, 3))
        before = factors(a.Y)
        adaptive = LowRankParitySplitting((4, 3); tol = (10, 10), minrank = (2, 1))
        for τ in (0, -0.0)
            @test lowrank_step!(a.Y, adaptive, a.field, 0, τ) === a.Y
            @test factors(a.Y) == before
            @test ranks(a.Y) == (4, 3)
        end
        # the control: a step of 0.05 truncates to minrank
        lowrank_step!(a.Y, adaptive, a.field, 0, 0.05)
        @test ranks(a.Y) == (2, 1)

        # τ < 0 is accepted, and a step back returns close to the start
        lowrank_step!(Y, LowRankParitySplitting((6, 6)), field, 0, 0.05)
        lowrank_step!(Y, LowRankParitySplitting((6, 6)), field, 0.05, -0.05)
        @test status(Y)
        @test rel(values_of(Y), f₀) ≤ 1e-3

        h = fixture(T; f₀ = (x, v) -> maxwellian(v))
        Yh = h.Y
        M = maximum(maxwellian.(collect(h.dist.v)))
        for n in 1:10
            lowrank_step!(Yh, LowRankParitySplitting((6, 6)), h.field, 0.1 * (n - 1), 0.1)
        end
        @test eltype(Yh.plus.S) == T
        @test maximum(abs, values_of(Yh) - h.dist.values) ≤ 64 * eps(T) * M
    end
end

@testset "the decided edges: a non-finite state, $T" for T in (Float32, Float64)
    for bad in (T(NaN), T(Inf))
        (; Y, field) = fixture(T)
        Y.plus.S[1, 1] = bad
        r = ranks(Y)
        @test lowrank_step!(Y, LowRankParitySplitting((6, 6)), field, 0, 0.05) === Y
        @test !status(Y)
        @test ranks(Y) == r
    end
    # each substep alone writes the NaN core of its own part, at its input rank
    method = LowRankParitySplitting((6, 6))
    (; Y, field) = fixture(T)
    Y.minus.S[1, 1] = T(NaN)
    X⁻, V⁻ = copy(Y.minus.X), copy(Y.minus.V)
    VlasovMethods._parity_fminus_substep!(Y, method, field, T(0.025))
    @test size(Y.minus.S) == (6, 6) && all(isnan, Y.minus.S)
    @test Y.minus.X == X⁻ && Y.minus.V == V⁻
    (; Y, field) = fixture(T)
    Y.plus.S[1, 1] = T(NaN)
    X⁺, V⁺ = copy(Y.plus.X), copy(Y.plus.V)
    VlasovMethods._parity_fplus_step!(Y, method, field, T(0.05))
    @test size(Y.plus.S) == (6, 6) && all(isnan, Y.plus.S)
    @test Y.plus.X == X⁺ && Y.plus.V == V⁺
end

@testset "the decided edges: a tolerance that converts to Inf, $T" for T in (Float32, Float64)
    # the zero state: ‖f‖ = 0, and 1e39 is Inf in Float32; floatmax is finite in Float64
    (; Y, field) = fixture(T; f₀ = (x, v) -> zero(T))
    huge = T == Float32 ? 1e39 : floatmax(Float64)
    method = LowRankParitySplitting((6, 6); tol = (huge, huge), minrank = (2, 1))
    @test lowrank_step!(Y, method, field, 0, 0.05) === Y
    @test status(Y)
    @test ranks(Y) == (2, 1)
    @test eltype(Y.plus.S) == eltype(Y.minus.S) == T
end

@testset "the decided edges: a truncated matrix whose norm overflows, $T" for T in (
    Float32, Float64)
    (; Y) = fixture(T)
    # every entry is finite, and √hx ‖K‖_F overflows to Inf
    K = fill(floatmax(T) / 4, 16, size(Y.minus.V, 2))
    @test all(isfinite, K) && !isfinite(sqrt(step(Y.minus.space.x)) * norm(K))
    for tol in (zero(T), T(1e-8))
        @test VlasovMethods._truncate_keeping_moments(Y.minus.space, K, Y.minus.V, 1;
            tol, minrank = 6, rank = 6) === nothing
    end
end

@testset "shared _parity_midpoint: non-finite iterates return without throwing, $T" for T in (
    Float32, Float64)
    y₀ = T[1 -2; 3 -4]
    τ = T(0.5)
    tol = 4096 * eps(T)
    abs_floor = 4 * eps(T) * norm(y₀)
    subject = "the K-substep midpoint of LowRankParitySplitting"

    for bad in (T(NaN), T(Inf), -T(Inf))
        # non-finite start y₀
        y_bad = copy(y₀)
        y_bad[1, 1] = bad
        y = VlasovMethods._parity_midpoint(
            z -> z, y_bad, τ; tol, max_iterations = 10, abs_floor, subject)
        @test y isa Matrix{T} && !all(isfinite, y)
        y_wrap = VlasovMethods._midpoint(z -> z, y_bad, τ, "K")
        @test y_wrap isa Matrix{T} && !all(isfinite, y_wrap)

        # non-finite iterate produced on evaluation 1, 2, or 3
        for fail_at in (1, 2, 3)
            n = Ref(0)
            R = z -> (n[] += 1; n[] == fail_at ? fill(bad, size(z)) : ones(T, size(z)))
            y_out = VlasovMethods._parity_midpoint(
                R, y₀, τ; tol, max_iterations = 10, abs_floor, subject)
            @test n[] == fail_at
            @test y_out isa Matrix{T} && !all(isfinite, y_out)
        end

        # non-finite iterate when max_iterations == 0 or 1
        y0_out = VlasovMethods._parity_midpoint(
            z -> fill(bad, size(z)), y₀, τ; tol, max_iterations = 0, abs_floor, subject)
        @test y0_out isa Matrix{T} && !all(isfinite, y0_out)
        n1 = Ref(0)
        y1_out = VlasovMethods._parity_midpoint(
            z -> (n1[] += 1; n1[] == 2 ? fill(bad, size(z)) : ones(T, size(z))),
            y₀, τ; tol, max_iterations = 1, abs_floor, subject)
        @test n1[] == 2 && y1_out isa Matrix{T} && !all(isfinite, y1_out)
    end
end

@testset "shared _parity_midpoint: finite difference overflow throws ErrorException, $T" for T in (
    Float32, Float64)
    τ = one(T)
    tol = 4096 * eps(T)
    subject = "the K-substep midpoint of LowRankParitySplitting"
    y₀ = zeros(T, 4, 2)
    bigval = floatmax(T) / 2

    # alternating finite iterates ±floatmax(T) / 2: ynext is finite, norm(ynext .- y) == Inf
    function alternating_R()
        n = Ref(0)
        return z -> begin
            n[] += 1
            return isodd(n[]) ? fill(bigval, size(z)) : fill(-bigval, size(z))
        end
    end

    function assert_error(f, pattern)
        e = try
            f()
            nothing
        catch err
            err
        end
        @test e isa ErrorException
        @test e isa ErrorException && occursin(pattern, e.msg)
    end

    assert_error(() -> VlasovMethods._midpoint(alternating_R(), y₀, τ, "K"),
        r"^the K-substep midpoint of LowRankParitySplitting did not converge in 10 iterations: ‖r‖/‖y − y₀‖ = Inf$")
    assert_error(
        () -> VlasovMethods._parity_midpoint(
            alternating_R(), y₀, τ; tol, max_iterations = 10, abs_floor = zero(T), subject),
        r"^the K-substep midpoint of LowRankParitySplitting did not converge in 10 iterations: ‖r‖/‖y − y₀‖ = Inf$")
    assert_error(
        () -> VlasovMethods._parity_midpoint(
            alternating_R(), y₀, τ; tol, max_iterations = 1, abs_floor = zero(T), subject),
        r"^the K-substep midpoint of LowRankParitySplitting did not converge in 1 iterations: ‖r‖/‖y − y₀‖ = Inf$")
    assert_error(
        () -> VlasovMethods._parity_midpoint(
            z -> fill(bigval, size(z)), y₀, τ; tol, max_iterations = 0,
            abs_floor = zero(T), subject),
        r"^the K-substep midpoint of LowRankParitySplitting did not converge in 0 iterations: ‖r‖/‖y − y₀‖ = Inf$")

    # norm(y .- y₀) == Inf (and norm(y₀) == Inf) with finite r: unconverged finite iterates must
    # still throw rather than pass via tol * Inf or abs_floor == Inf, while an exact fixed point
    # (r == 0) converges
    y_hi = fill(T(0.4) * floatmax(T), 4, 2)
    n_osc = Ref(0)
    R_osc = z -> begin
        n_osc[] += 1
        step = -T(0.8) * floatmax(T)
        δ = isodd(n_osc[]) ? T(0.01) * floatmax(T) : zero(T)
        return fill(step + δ, size(z))
    end
    assert_error(() -> VlasovMethods._midpoint(R_osc, y_hi, τ, "K"),
        r"^the K-substep midpoint of LowRankParitySplitting did not converge in 10 iterations: ‖r‖/‖y − y₀‖ = ")

    R_const = z -> fill(-T(0.8) * floatmax(T), size(z))
    y_fp = VlasovMethods._midpoint(R_const, y_hi, τ, "K")
    @test y_fp isa Matrix{T} && all(isfinite, y_fp)
    @test y_fp == y_hi .+ R_const(y_hi)
    # exact-equality boundary (r == 0 with tol == 0 and abs_floor == 0) on both the scaled and
    # unscaled residual checks
    y_fp_exact = VlasovMethods._parity_midpoint(
        R_const, y_hi, τ; tol = zero(T), max_iterations = 10, abs_floor = zero(T), subject)
    @test y_fp_exact isa Matrix{T} && y_fp_exact == y_hi .+ R_const(y_hi)
    y_zero_exact = VlasovMethods._parity_midpoint(
        z -> zeros(T, size(z)), y₀, τ; tol = zero(T), max_iterations = 10,
        abs_floor = zero(T), subject)
    @test y_zero_exact isa Matrix{T} && y_zero_exact == y₀

    # scaled residual check when norm(y .- y₀) == Inf and 0 < r < eps(T): r / s underflows to 0,
    # so convergence must be evaluated without dividing r or abs_floor by s
    δ = T == Float32 ? T(1e-8) : T(1e-17)
    huge = T(0.8) * floatmax(T)
    y0_chk = zeros(T, 3, 1)
    y_chk = T[0; huge; huge;;]
    ynext_chk = T[δ; huge; huge;;]
    r_u0, _, conv_u0 = VlasovMethods._parity_midpoint_check(
        y_chk, ynext_chk, y0_chk, zero(T), zero(T))
    @test r_u0 == δ && !conv_u0
    r_uf, _, conv_uf = VlasovMethods._parity_midpoint_check(
        y_chk, ynext_chk, y0_chk, zero(T), δ / 10)
    @test r_uf > δ / 10 && !conv_uf
    _, _, conv_eq = VlasovMethods._parity_midpoint_check(
        y_chk, ynext_chk, y0_chk, zero(T), δ)
    @test conv_eq
    _, _, conv_nan_tol = VlasovMethods._parity_midpoint_check(
        y_chk, ynext_chk, y0_chk, T(NaN), one(T))
    @test !conv_nan_tol
    _, _, conv_neg_tol = VlasovMethods._parity_midpoint_check(
        y_chk, ynext_chk, y0_chk, -one(T), one(T))
    @test !conv_neg_tol
    _, _, conv_nan_fl = VlasovMethods._parity_midpoint_check(
        y_chk, ynext_chk, y0_chk, tol, T(NaN))
    @test !conv_nan_fl
    _, _, conv_big_tol = VlasovMethods._parity_midpoint_check(
        y_chk, ynext_chk, y0_chk, one(T), zero(T))
    @test conv_big_tol
    s_chk = ldexp(one(T), exponent(huge))
    tiny_tol = nextfloat(zero(T))
    r_small = tiny_tol * s_chk
    _, _, conv_tiny_pass = VlasovMethods._parity_midpoint_check(
        y_chk, T[r_small; huge; huge;;], y0_chk, tiny_tol, zero(T))
    @test conv_tiny_pass
    _, _, conv_tiny_fail = VlasovMethods._parity_midpoint_check(
        y_chk, T[16 * r_small; huge; huge;;], y0_chk, tiny_tol, zero(T))
    @test !conv_tiny_fail
    r_nf, _, conv_nf = VlasovMethods._parity_midpoint_check(
        T[zero(T)], T[zero(T)], T[T(Inf)], tol, zero(T))
    @test r_nf == zero(T) && !conv_nf

    y0_ov = zeros(T, 4, 2)
    y0_ov[:, 1] .= T(0.6) * floatmax(T)
    for abs_fl in (zero(T), δ / 10)
        n_u = Ref(0)
        R_u = z -> begin
            n_u[] += 1
            out = copy(-y0_ov)
            out[1, 2] = n_u[] * δ
            return out
        end
        assert_error(
            () -> VlasovMethods._parity_midpoint(
                R_u, y0_ov, one(T); tol = zero(T), max_iterations = 10, abs_floor = abs_fl,
                subject),
            r"^the K-substep midpoint of LowRankParitySplitting did not converge in 10 iterations: ‖r‖/‖y − y₀‖ = ")
    end

    # contracting map with max_iterations ≥ 2 returns y_k (not y_{k+1}) once converged
    y_start = T[1 -2; 3 -4]
    c_lin = T[2 -1; 0.5 1.5]
    α = cbrt(tol / 4)
    R_contract = z -> c_lin .+ (2 * α) .* (z .- y_start)
    y1_c = y_start .+ R_contract(y_start)
    y2_c = y_start .+ R_contract(y_start ./ 2 .+ y1_c ./ 2)
    y3_c = y_start .+ R_contract(y_start ./ 2 .+ y2_c ./ 2)
    y4_c = y_start .+ R_contract(y_start ./ 2 .+ y3_c ./ 2)
    @test norm(y3_c .- y2_c) > tol * norm(y2_c .- y_start)
    @test norm(y4_c .- y3_c) ≤ tol * norm(y3_c .- y_start)
    @test y3_c != y4_c
    y_c = VlasovMethods._parity_midpoint(
        R_contract, y_start, one(T); tol, max_iterations = 10, abs_floor = zero(T), subject)
    @test y_c isa Matrix{T} && y_c == y3_c && y_c != y4_c

    # negative max_iterations is refused before R is called
    calls_neg = Ref(0)
    @test_throws r"^ArgumentError: _parity_midpoint requires max_iterations ≥ 0, got -1$" VlasovMethods._parity_midpoint(
        z -> (calls_neg[] += 1; z), y_start, one(T); tol, max_iterations = -1,
        abs_floor = zero(T), subject)
    @test calls_neg[] == 0

    # _parity_roundoff_floor scales finite Complex{T} near floatmax without hypot overflow,
    # and the two-array form scales A and B before adding when A .+ B overflows
    z_big = Complex(T(0.8) * floatmax(T), T(0.8) * floatmax(T))
    A_cplx = fill(z_big, 2, 2)
    s_cplx = ldexp(one(T), exponent(T(0.8) * floatmax(T)))
    fl_cplx = VlasovMethods._parity_roundoff_floor(T, A_cplx)
    @test fl_cplx isa T && isfinite(fl_cplx) && fl_cplx > zero(T)
    @test isapprox(fl_cplx, (4 * eps(T) * s_cplx) * norm(A_cplx ./ s_cplx); rtol = 8 *
                                                                                   eps(T))

    A_hi = fill(T(0.6) * floatmax(T), 2, 2)
    B_hi = fill(T(0.6) * floatmax(T), 2, 2)
    s_hi = ldexp(one(T), exponent(T(0.6) * floatmax(T)))
    @test !all(isfinite, A_hi .+ B_hi)
    fl_pair = VlasovMethods._parity_roundoff_floor(T, A_hi, B_hi)
    @test fl_pair isa T && isfinite(fl_pair) && fl_pair > zero(T)
    @test isapprox(
        fl_pair, (4 * eps(T) * s_hi) * norm(A_hi ./ s_hi .+ B_hi ./ s_hi); rtol = 8 *
                                                                                  eps(T))
    fl_pair_cplx = VlasovMethods._parity_roundoff_floor(
        T, fill(Complex(T(0.6) * floatmax(T), T(0.6) * floatmax(T)), 2, 2),
        fill(Complex(T(0.6) * floatmax(T), T(0.6) * floatmax(T)), 2, 2))
    @test fl_pair_cplx isa T && isfinite(fl_pair_cplx) && fl_pair_cplx > zero(T)
    @test !isfinite(VlasovMethods._parity_roundoff_floor(T, T[T(Inf)], T[zero(T)]))
    @test isnan(VlasovMethods._parity_roundoff_floor(T, T[zero(T)], T[T(NaN)]))
    @test VlasovMethods._parity_roundoff_floor(T, T[1, 2], T[3, 4]) ==
          4 * eps(T) * norm(T[4, 6])
end

# one warm step, then the bytes of the next, through a function barrier
function step_allocations(Y, method, field, τ)
    lowrank_step!(Y, method, field, 0, τ)
    return @allocated lowrank_step!(Y, method, field, 0, τ)
end
allocations(f::F, a::A) where {F, A} = (f(a); @allocated f(a))

@testset "at the fixed rank (4, 4) the bytes of a step grow with nx + nv, not nx nv, $T" for T in (
    Float32, Float64)
    # skipped where a run forces --check-bounds=yes
    if Base.JLOptions().check_bounds != 1
        method = LowRankParitySplitting((4, 4))
        bytes = map(((256, 512), (512, 1024))) do (nx, nv)
            (; Y, field) = fixture(T; nx, nv, rank = (4, 4))
            step_allocations(Y, method, field, 0.05)
        end
        @test bytes[2] / bytes[1] ≤ 3
        # Bytes of the form a nx + b nv + c have a zero mixed difference over two nx and two nv,
        # and an nx × nv array adds nx nv sizeof(T) to it, 128 × 256 × sizeof(T) here at least.
        mixed = map(((128, 256), (256, 256), (128, 512), (256, 512))) do (nx, nv)
            (; Y, field) = fixture(T; nx, nv, rank = (4, 4))
            step_allocations(Y, method, field, 0.05)
        end
        @test abs(mixed[4] - mixed[3] - mixed[2] + mixed[1]) ≤ 128 * 256 * sizeof(T) / 10
        # the control: the barrier sees an allocation
        @test allocations(collect, 1:4) > 0
    end
end
