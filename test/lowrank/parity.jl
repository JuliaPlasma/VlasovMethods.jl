using HDF5: h5read
using LinearAlgebra: LinearAlgebra, I, dot, istriu, mul!, norm, svd, svdvals
using PoissonSolvers: FFTWBasis, Potential
using Random: Xoshiro, rand, randn
using Test
using VlasovMethods
using VlasovMethods: LowRankFields1D1V, orthonormalize_v, orthonormalize_x

include("../helpers/dense_parity.jl")
include("../helpers/reference_lowrank_path.jl")

# Every fixture lies on x ∈ [0, 4π), v ∈ [-vmax, vmax] with vmax = 7.5 unless a test sets it,
# with `G` the Green's matrix of the model's FFT backend. The expected values come from the dense
# transcription of the algorithm in `test/helpers/dense_parity.jl`, from `ParitySplitting`, the
# full-rank parity splitting, or from the conservation laws of the formulation.

maxwellian(v) = exp(-v^2 / 2) / sqrt(2 * oftype(v, π))

# (1 + α cos(x/2)) M(v) (1 + β v) on nx × nv nodes, its model, its factorisation at `rank` and the
# workspace of the fields
function fixture(
        T; nx = 16, nv = 32, α = 0.2, β = 0.3, rank = (6, 6), background = nothing,
        f₀ = (x, v) -> (1 + T(α) * cos(x / 2)) * maxwellian(v) * (1 + T(β) * v), vmax = 7.5)
    xd = (zero(T), T(4π))
    dist = GridDistribution(zeros(T, nx, nv), xd, (T(-vmax), T(vmax)))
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
    @test_throws r"^ArgumentError: the background f0 of the low-rank parity distribution is a function of v alone.*matrix" LowRankParityDistribution(
        dist, (4, 3); background = zeros(T, nx, nv))
    @test_throws r"^DimensionMismatch: the background of the low-rank parity distribution takes nv = \d+ values; got \d+$" LowRankParityDistribution(
        dist, (4, 3); background = M[1:(nv - 1)])
    @test_throws r"^ArgumentError: the background of the low-rank parity distribution is nothing or a vector of nv values" LowRankParityDistribution(
        dist, (4, 3); background = 1)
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
    # background checks run before rank checks
    @test_throws r"^DimensionMismatch: the background of the low-rank parity distribution takes nv = \d+ values; got \d+$" LowRankParityDistribution(
        dist, (1, 3); background = ones(T, nv - 1))
    @test_throws r"^ArgumentError: the background f0 of the low-rank parity distribution is not even" LowRankParityDistribution(
        dist, (1, 3); background = M .* (1 .+ T(0.1) .* v))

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
    # --check-bounds=yes, where a truncation error would not scale with eps(T); the bound takes one
    # eps(T) per step, 400 eps(T), against at most 65 eps(Float32) and 187 eps(Float64) measured,
    # and scaling f0 by 1 + 2 eps(T) after each step drifts by 630 to 840 eps in both precisions
    bound = 400 * eps(T)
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

    # norm(y .- y₀) == Inf (and norm(y₀) == Inf) with finite r: iterates must throw rather than
    # pass via tol * Inf or abs_floor == Inf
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

    # finite residual and finite increment with abs_floor == Inf: must not pass convergence
    r_inf, ratio_inf, conv_inf = VlasovMethods._parity_midpoint_check(
        T[one(T)], T[T(101)], T[zero(T)], tol, T(Inf))
    @test r_inf == T(100) && ratio_inf == T(100) && !conv_inf
    n_osc_fin = Ref(0)
    δ_fin = T(0.01) * floatmax(T)
    R_osc_fin = z -> begin
        n_osc_fin[] += 1
        out = zeros(T, size(z))
        out[1, 1] = isodd(n_osc_fin[]) ? δ_fin : -δ_fin
        return out
    end
    @test !isfinite(VlasovMethods._parity_roundoff_floor(T, y_hi))
    assert_error(() -> VlasovMethods._midpoint(R_osc_fin, y_hi, τ, "K"),
        r"^the K-substep midpoint of LowRankParitySplitting did not converge in 10 iterations: ‖r‖/‖y − y₀‖ = ")
    assert_error(
        () -> VlasovMethods._midpoint(
            z -> begin
                out = zeros(T, size(z))
                out[1, 1] = δ_fin
                return out
            end, y_hi, τ, "K"; max_iterations = 0),
        r"^the K-substep midpoint of LowRankParitySplitting did not converge in 0 iterations: ‖r‖/‖y − y₀‖ = Inf$")
    fl_pair_ov = VlasovMethods._parity_roundoff_floor(
        T, fill(T(0.6) * floatmax(T), 2, 2), fill(T(0.6) * floatmax(T), 2, 2))
    @test !isfinite(fl_pair_ov)
    assert_error(
        () -> VlasovMethods._parity_midpoint(
            z -> z .+ T(10), zeros(T, 2, 2), one(T); tol, max_iterations = 10,
            abs_floor = fl_pair_ov, subject),
        r"^the K-substep midpoint of LowRankParitySplitting did not converge in 10 iterations: ‖r‖/‖y − y₀‖ = ")

    # exact-equality boundary (r == 0 with tol == 0 and abs_floor == 0)
    y_zero_exact = VlasovMethods._parity_midpoint(
        z -> zeros(T, size(z)), y₀, τ; tol = zero(T), max_iterations = 10,
        abs_floor = zero(T), subject)
    @test y_zero_exact isa Matrix{T} && y_zero_exact == y₀

    r_nf, _, conv_nf = VlasovMethods._parity_midpoint_check(
        T[zero(T)], T[zero(T)], T[T(Inf)], tol, zero(T))
    @test r_nf == zero(T) && !conv_nf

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

    # unscaled _parity_roundoff_floor in 1-arg and 2-arg forms, and non-finite propagation
    @test VlasovMethods._parity_roundoff_floor(T, T[1, 2]) == 4 * eps(T) * norm(T[1, 2])
    @test !isfinite(VlasovMethods._parity_roundoff_floor(T, T[T(Inf)]))
    @test isnan(VlasovMethods._parity_roundoff_floor(T, T[T(NaN)]))
    @test !isfinite(VlasovMethods._parity_roundoff_floor(T, T[T(Inf)], T[zero(T)]))
    @test isnan(VlasovMethods._parity_roundoff_floor(T, T[zero(T)], T[T(NaN)]))
    @test VlasovMethods._parity_roundoff_floor(T, T[1, 2], T[3, 4]) ==
          4 * eps(T) * norm(T[4, 6])
end

# minimum of five warm steps through `min_allocated`
function step_allocations(Y, method, field, τ)
    return min_allocated(lowrank_step!, Y, method, field, 0, τ)
end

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
        @test min_allocated(collect, 1:4) > 0
    end
end

@testset "Stage-2 solver options: constructor and step-time validation" begin
    m_def = LowRankParitySplitting((6, 4))
    @test m_def.stage2_solver === :fixedpoint
    @test m_def.solver_tol === nothing
    @test m_def.max_iterations == 10

    for (solver, stol, maxit) in (
        (:fixedpoint, nothing, 10), (:gmres, nothing, 10),
        (:fixedpoint, 0, 0), (:gmres, 1e-8, 25),
        (:gmres, 1.0f-5, typemax(Int32)))
        m = LowRankParitySplitting((6, 4);
            stage2_solver = solver, solver_tol = stol, max_iterations = maxit)
        @test m.stage2_solver === solver
        @test m.solver_tol === stol
        @test m.max_iterations == Int(maxit)
    end

    for bad_solver in (:newton, :picard, :invalid)
        @test_throws r"^ArgumentError: stage2_solver of LowRankParitySplitting must be :fixedpoint or :gmres; got " LowRankParitySplitting(
            (4, 4); stage2_solver = bad_solver)
    end
    for bad_tol in (-1e-3, -eps(), NaN, Inf, -Inf, Float32(-1e-5), Float32(NaN), Float32(Inf))
        @test_throws r"^ArgumentError: LowRankParitySplitting takes solver_tol === nothing or finite solver_tol ≥ 0; got solver_tol = " LowRankParitySplitting(
            (4, 4); solver_tol = bad_tol)
    end
    for bad_max in (-1, -10, Int64(typemax(Int32)) + 1)
        @test_throws r"^ArgumentError: LowRankParitySplitting takes 0 ≤ max_iterations ≤ typemax\(Int32\); got max_iterations = " LowRankParitySplitting(
            (4, 4); max_iterations = bad_max)
    end

    for T in (Float32, Float64)
        @test VlasovMethods._stage2_tol(LowRankParitySplitting((4, 4)), T) === 4096 * eps(T)
        @test VlasovMethods._stage2_tol(
            LowRankParitySplitting((4, 4); stage2_solver = :gmres), T) === 64 * eps(T)
        @test VlasovMethods._stage2_tol(
            LowRankParitySplitting((4, 4); solver_tol = 1e-6), T) === T(1e-6)
    end

    # solver_tol finite in Float64 but overflowing in Float32: refused before iszero(τ) and write
    (; Y, field) = fixture(Float32)
    before = factors(Y)
    for solver in (:fixedpoint, :gmres), τ in (0.05, 0)

        m_ov = LowRankParitySplitting((6, 6); stage2_solver = solver, solver_tol = 1e39)
        @test_throws r"^ArgumentError: the Stage-2 tolerance solver_tol of LowRankParitySplitting is not finite and non-negative in the element type Float32; got solver_tol = 1\.0e39$" lowrank_step!(
            Y, m_ov, field, 0, τ)
        @test factors(Y) == before
    end

    # :fixedpoint forwards max_iterations = 0 and refuses on non-stationary state without mutating Y
    for T in (Float32, Float64)
        (; Y, field) = fixture(T)
        before = factors(Y)
        m_fp0 = LowRankParitySplitting((6, 6); stage2_solver = :fixedpoint, max_iterations = 0)
        e = try
            lowrank_step!(Y, m_fp0, field, 0, 0.05)
            nothing
        catch err
            err
        end
        @test e isa ErrorException
        @test e isa ErrorException &&
              occursin(
            r"^the K-substep midpoint of LowRankParitySplitting did not converge in 0 iterations:",
            e.msg)
        @test factors(Y) == before
    end
end

@testset "grid potential-only fields and exact affine JVP on K, L, S, $T" for T in (
    Float32, Float64)
    (; Y, field, G) = fixture(T; nx = 24, nv = 32, rank = (4, 3))
    nx, nv = size(Y)
    f0 = Y.f0
    X₀, S₀, V₀ = Y.plus.X, Y.plus.S, Y.plus.V
    X⁻, S⁻, V⁻ = Y.minus.X, Y.minus.S, Y.minus.V
    r₀, r⁻ = size(S₀, 1), size(S⁻, 1)
    tail(r) = (r⁻ + 1):(r⁻ + r)
    τ = T(0.3)
    rng = Xoshiro(17)

    # BoundedVelocityClosure, size mismatch, aliasing, and r = 0 guards
    bounded = LowRankFields1D1V(Y.plus.space, G; closure = BoundedVelocityClosure())
    ϕ0 = zeros(T, nx)
    Ktmp = zeros(T, nx, r₀)
    Ltmp = zeros(T, nv, r₀)
    Stmp = zeros(T, r₀, r₀)
    @test_throws r"^ArgumentError: _kfield_potential! requires PeriodicVelocityClosure" VlasovMethods._kfield_potential!(
        Ktmp, X₀, V₀, bounded, ϕ0)
    @test_throws r"^ArgumentError: _lfield_potential! requires PeriodicVelocityClosure" VlasovMethods._lfield_potential!(
        Ltmp, X₀, V₀, bounded, ϕ0)
    @test_throws r"^ArgumentError: _sfield_potential! requires PeriodicVelocityClosure" VlasovMethods._sfield_potential!(
        Stmp, X₀, S₀, V₀, bounded, ϕ0)
    @test_throws r"^DimensionMismatch: _kfield! on a " VlasovMethods._kfield_potential!(
        zeros(T, nx + 1, r₀), X₀, V₀, field, ϕ0)
    @test_throws r"^DimensionMismatch: _lfield! on a " VlasovMethods._lfield_potential!(
        zeros(T, nv + 1, r₀), X₀, V₀, field, ϕ0)
    @test_throws r"^DimensionMismatch: _sfield! on a " VlasovMethods._sfield_potential!(
        zeros(T, r₀ + 1, r₀), X₀, S₀, V₀, field, ϕ0)
    @test_throws r"^ArgumentError: _kfield_potential!: the output K̇ shares memory with the input K$" VlasovMethods._kfield_potential!(
        X₀, X₀, V₀, field, ϕ0)
    @test_throws r"^ArgumentError: _lfield_potential!: the output L̇ shares memory with the input L$" VlasovMethods._lfield_potential!(
        V₀, X₀, V₀, field, ϕ0)
    @test_throws r"^ArgumentError: _sfield_potential!: the output Ṡ shares memory with the input S$" VlasovMethods._sfield_potential!(
        S₀, X₀, S₀, V₀, field, ϕ0)
    @test size(VlasovMethods._kfield_potential!(
        zeros(T, nx, 0), zeros(T, nx, 0), zeros(T, nv, 0), field, ϕ0)) == (nx, 0)
    @test size(VlasovMethods._lfield_potential!(
        zeros(T, nv, 0), zeros(T, nx, 0), zeros(T, nv, 0), field, ϕ0)) == (nv, 0)
    @test size(VlasovMethods._sfield_potential!(
        zeros(T, 0, 0), zeros(T, nx, 0), zeros(T, 0, 0), zeros(T, nv, 0), field, ϕ0)) ==
          (0, 0)

    # K-substep affine JVP
    Kc, Vc = hcat(X⁻ * S⁻, zeros(T, nx, r₀)), hcat(V⁻, V₀)
    K̇ = similar(Kc)
    yK0 = X₀ * S₀
    kstep(K) = VlasovMethods._kfield!(
        K̇, Kc, Vc, field, VlasovMethods._parity_potential(field, f0, K, V₀))[:, tail(r₀)]
    FK(y) = y .- yK0 .- τ .* kstep((yK0 .+ y) ./ 2)
    yK = yK0 .+ T(0.2) .* T.(randn(rng, size(yK0)))
    wK = T.(randn(rng, size(yK0)))
    ϕK = VlasovMethods._potential!(Vector{T}(undef, nx), wK, V₀, field)
    JwK = wK .-
          (τ / 2) .* VlasovMethods._kfield_potential!(K̇, Kc, Vc, field, ϕK)[:, tail(r₀)]
    dFK = FK(yK .+ wK) .- FK(yK)
    @test eltype(JwK) === T
    @test norm(JwK .- wK) > T(1e-4) * norm(wK)
    @test norm(JwK .- dFK) ≤ 32 * eps(T) * (norm(FK(yK .+ wK)) + norm(FK(yK)))
    # control: full _kfield! (with kinetic energy) fails the JVP identity
    JwK_full = wK .- (τ / 2) .* VlasovMethods._kfield!(K̇, Kc, Vc, field, ϕK)[:, tail(r₀)]
    @test norm(JwK_full .- dFK) > 32 * eps(T) * (norm(FK(yK .+ wK)) + norm(FK(yK)))

    # L-substep affine JVP
    Xc, Lc = hcat(X⁻, X₀), hcat(V⁻ * S⁻', zeros(T, nv, r₀))
    L̇ = similar(Lc)
    yL0 = V₀ * S₀'
    lstep(L) = VlasovMethods._lfield!(
        L̇, Xc, Lc, field, VlasovMethods._parity_potential(field, f0, X₀, L))[:, tail(r₀)]
    FL(y) = y .- yL0 .- τ .* lstep((yL0 .+ y) ./ 2)
    yL = yL0 .+ T(0.2) .* T.(randn(rng, size(yL0)))
    wL = T.(randn(rng, size(yL0)))
    ϕL = VlasovMethods._potential!(Vector{T}(undef, nx), X₀, wL, field)
    JwL = wL .-
          (τ / 2) .* VlasovMethods._lfield_potential!(L̇, Xc, Lc, field, ϕL)[:, tail(r₀)]
    dFL = FL(yL .+ wL) .- FL(yL)
    @test eltype(JwL) === T
    @test norm(JwL .- wL) > T(1e-4) * norm(wL)
    @test norm(JwL .- dFL) ≤ 32 * eps(T) * (norm(FL(yL .+ wL)) + norm(FL(yL)))
    JwL_full = wL .- (τ / 2) .* VlasovMethods._lfield!(L̇, Xc, Lc, field, ϕL)[:, tail(r₀)]
    @test norm(JwL_full .- dFL) > 32 * eps(T) * (norm(FL(yL .+ wL)) + norm(FL(yL)))

    # S-substep affine JVP with rectangular Xa (na) and V̂ (nb), na ≠ nb
    X̂ = VlasovMethods._basis_x(Y.plus.space, hcat(yK, X₀))
    V̂ = VlasovMethods._parity_basis(Y.plus.space, V₀[:, 1:2], hcat(V₀[:, 3:end], yL), +1)
    Xa = VlasovMethods._closed_space(Y.plus.space, X̂, field)
    na, nb = size(Xa, 2), size(V̂, 2)
    @test na != nb
    n = max(na, nb)
    Xs = hcat(X⁻, reference_pad(Xa, n))
    Vs = hcat(V⁻, reference_pad(V̂, n))
    Ss = zeros(T, r⁻ + n, r⁻ + n)
    Ss[1:r⁻, 1:r⁻] .= S⁻
    Ṡ = similar(Ss)
    yS0 = VlasovMethods.inner_x(Y.plus.space, Xa, X₀) * S₀ *
          VlasovMethods.inner_v(Y.plus.space, V₀, V̂)
    sstep(S) = VlasovMethods._sfield!(
        Ṡ, Xs, Ss, Vs, field, VlasovMethods._parity_potential(field, f0, Xa * S, V̂))[
        tail(na), tail(nb)]
    FS(y) = y .- yS0 .- τ .* sstep((yS0 .+ y) ./ 2)
    yS = yS0 .+ T(0.2) .* T.(randn(rng, na, nb))
    wS = T.(randn(rng, na, nb))
    ϕS = VlasovMethods._potential!(Vector{T}(undef, nx), Xa * wS, V̂, field)
    JwS = wS .-
          (τ / 2) .* VlasovMethods._sfield_potential!(Ṡ, Xs, Ss, Vs, field, ϕS)[
        tail(na), tail(nb)]
    dFS = FS(yS .+ wS) .- FS(yS)
    @test eltype(JwS) === T
    @test norm(JwS .- wS) > T(1e-4) * norm(wS)
    @test norm(JwS .- dFS) ≤ 32 * eps(T) * (norm(FS(yS .+ wS)) + norm(FS(yS)))
    JwS_full = wS .-
               (τ / 2) .* VlasovMethods._sfield!(Ṡ, Xs, Ss, Vs, field, ϕS)[
        tail(na), tail(nb)]
    @test norm(JwS_full .- dFS) > 32 * eps(T) * (norm(FS(yS .+ wS)) + norm(FS(yS)))
end

@testset "grid :gmres vs :fixedpoint, y₀ == 0, 400-step energy, refusal, non-finite and overflow, $T" for T in (
    Float32, Float64)
    # agreement with :fixedpoint on fixed-rank and adaptive steps
    bound = T == Float64 ? 1e-11 : 1e-4
    for (rank, tol, minrank) in (
        ((6, 6), (0, 0), (6, 6)),
        ((8, 8), (1e-6, 1e-6), (2, 1)))
        a = fixture(T; rank = (6, 6))
        b = fixture(T; rank = (6, 6))
        f₀ = values_of(a.Y)
        m_fp = LowRankParitySplitting(rank; tol, minrank, stage2_solver = :fixedpoint)
        m_gm = LowRankParitySplitting(rank; tol, minrank, stage2_solver = :gmres)
        lowrank_step!(a.Y, m_fp, a.field, 0, 0.05)
        @test lowrank_step!(b.Y, m_gm, b.field, 0, 0.05) === b.Y
        @test rel(values_of(b.Y), values_of(a.Y)) ≤ bound
        @test maximum(abs, values_of(b.Y) - f₀) > 1000 * eps(T) * maximum(abs, f₀)
        @test ranks(b.Y) == ranks(a.Y)
        @test (b.Y.plus.nfixed, b.Y.minus.nfixed) == (2, 1)
        @test even_bits(b.Y.plus.V) && odd_bits(b.Y.minus.V)
        @test eltype(b.Y.plus.S) == eltype(b.Y.minus.S) == T
    end

    # `solver_tol = 0`, which the constructor accepts, converges to the round-off floor of the
    # :fixedpoint path rather than to a zero residual, and gives the :fixedpoint step
    a0 = fixture(T; rank = (6, 6))
    b0 = fixture(T; rank = (6, 6))
    lowrank_step!(a0.Y, LowRankParitySplitting((6, 6); stage2_solver = :fixedpoint),
        a0.field, 0, 0.05)
    m_gm0 = LowRankParitySplitting((6, 6); solver_tol = 0, stage2_solver = :gmres)
    @test lowrank_step!(b0.Y, m_gm0, b0.field, 0, 0.05) === b0.Y
    @test rel(values_of(b0.Y), values_of(a0.Y)) ≤ bound

    # y₀ == 0: homogeneous (f⁺ = f⁻ = 0) and odd-only (f⁺ = 0, f⁻ ≠ 0)
    h = fixture(T; f₀ = (x, v) -> maxwellian(v))
    M = maximum(maxwellian.(collect(h.dist.v)))
    m_gm = LowRankParitySplitting((6, 6); stage2_solver = :gmres)
    for n in 1:10
        lowrank_step!(h.Y, m_gm, h.field, 0.1 * (n - 1), 0.1)
    end
    @test status(h.Y) && eltype(h.Y.plus.S) == T
    @test maximum(abs, values_of(h.Y) - h.dist.values) ≤ 64 * eps(T) * M

    vgrid = collect(h.dist.v)
    bg_M = maxwellian.(vgrid)
    odd_fn = (x, v) -> maxwellian(v) * (one(T) + T(0.3) * sin(x / 2) * v)
    odd_fp = fixture(T; background = bg_M, f₀ = odd_fn)
    odd_gm = fixture(T; background = bg_M, f₀ = odd_fn)
    @test norm(odd_gm.Y.plus.S) ≤ 64 * eps(T) * norm(odd_gm.Y.minus.S)
    odd_fp.Y.plus.S .= zero(T)
    odd_gm.Y.plus.S .= zero(T)
    H_odd0 = energy(odd_gm.dist, odd_gm.G, values_of(odd_gm.Y))
    lowrank_step!(odd_fp.Y, LowRankParitySplitting((6, 6); stage2_solver = :fixedpoint),
        odd_fp.field, 0, 0.05)
    lowrank_step!(odd_gm.Y, m_gm, odd_gm.field, 0, 0.05)
    @test status(odd_gm.Y) && eltype(odd_gm.Y.plus.S) == T
    @test norm(odd_gm.Y.plus.S) > 1000 * eps(T) * norm(odd_gm.Y.minus.S)
    @test rel(values_of(odd_gm.Y), values_of(odd_fp.Y)) ≤ bound
    @test abs(energy(odd_gm.dist, odd_gm.G, values_of(odd_gm.Y)) - H_odd0) / abs(H_odd0) ≤
          256 * eps(T)

    # 400-step energy conservation with :gmres (odd nv and least ranks)
    ebound = 400 * 64 * eps(T)
    for (nv, rank) in ((33, (6, 6)), (32, (2, 1)))
        (; dist, Y, field, G) = fixture(T; nv, β = 0, rank)
        method = LowRankParitySplitting(rank; stage2_solver = :gmres)
        H₀ = energy(dist, G, values_of(Y))
        drift = zero(T)
        for n in 1:400
            lowrank_step!(Y, method, field, 0.05 * (n - 1), 0.05)
            drift = max(drift, abs(energy(dist, G, values_of(Y)) - H₀) / abs(H₀))
        end
        @test eltype(Y.plus.S) == T
        @test ranks(Y) == rank
        @test (Y.plus.nfixed, Y.minus.nfixed) == (2, 1)
        @test even_bits(Y.plus.V) && odd_bits(Y.minus.V)
        @test drift ≤ ebound
        @test maximum(abs, values_of(Y) - dist.values) > 1e-6 * maximum(abs, dist.values)
    end

    # refusal with max_iterations = 0 leaves Y unchanged (rollback of Y.minus)
    (; Y, field) = fixture(T)
    before = factors(Y)
    m_fail = LowRankParitySplitting((6, 6); stage2_solver = :gmres, max_iterations = 0)
    e = try
        lowrank_step!(Y, m_fail, field, 0, 0.05)
        nothing
    catch err
        err
    end
    @test e isa ErrorException
    @test e isa ErrorException &&
          occursin(
        r"^the K-substep Newton–GMRES solve of LowRankParitySplitting returned MAXITERS, with ‖F‖ = .* after 0 iterations$",
        e.msg)
    @test factors(Y) == before

    # non-finite state under :gmres returns without throwing and sets status = false
    for bad in (T(NaN), T(Inf))
        for spoil! in (Z -> (Z.plus.S[1, 1] = bad), Z -> (Z.minus.S[1, 1] = bad))
            (; Y, field) = fixture(T)
            spoil!(Y)
            r = ranks(Y)
            @test lowrank_step!(Y, m_gm, field, 0, 0.05) === Y
            @test !status(Y)
            @test ranks(Y) == r
        end
    end

    # _midpoint_gmres non-finite predictor returns without throwing; finite-scale overflow throws
    y₀ = T[1 -2; 3 -4]
    for bad in (T(NaN), T(Inf), -T(Inf))
        y_nf = VlasovMethods._midpoint_gmres(
            z -> fill(bad, size(z)), z -> zero(z), y₀, T(0.5), "K";
            tol = 64 * eps(T), max_iterations = 10)
        @test y_nf isa Matrix{T} && !all(isfinite, y_nf)
    end
    y_ov = fill(T(0.6) * floatmax(T), 4, 2)
    @test all(isfinite, y_ov) && !isfinite(norm(y_ov))
    @test_throws r"^the K-substep Newton–GMRES solve of LowRankParitySplitting has non-finite residual scale" VlasovMethods._midpoint_gmres(
        z -> zeros(T, size(z)), z -> zeros(T, size(z)), y_ov, one(T), "K";
        tol = 64 * eps(T), max_iterations = 10)
    # finite y₀ == 0 and finite τ * r₀ whose norm overflows
    @test_throws r"^the L-substep Newton–GMRES solve of LowRankParitySplitting has non-finite residual scale" VlasovMethods._midpoint_gmres(
        z -> fill(T(0.6) * floatmax(T), size(z)), z -> zeros(T, size(z)),
        zeros(T, 4, 2), one(T), "L"; tol = 64 * eps(T), max_iterations = 10)
end

# `agree` allows STATE_BOUND * eps(T) between the states of two runs of a parity step that differ
# by round-off. The basis: a relative perturbation of size eps(T) of every entry of X and S of the
# start moves the state by at most 3.5 eps(T) in the `:fixedpoint` reference comparisons below, in
# Float64 and Float32 (`scripts/lowrank_reference_roundoff.jl`). The bound is the smallest power of
# two that is at least four times this. The factors of the weak directions move by 1e4 eps(T) and
# more.
const STATE_BOUND = 16

# The stepped state Z against that of its reference: the ranks exactly, the state to round-off,
# and orthonormal factors
function check_state(Z, Z_ref; bound = STATE_BOUND)
    T = eltype(Z)
    @test ranks(Z) == ranks(Z_ref)
    @test agree(values_of(Z), values_of(Z_ref); bound)
    @test orthonormality(Z.plus) ≤ 50 * eps(T)
    @test orthonormality(Z.minus) ≤ 50 * eps(T)
end

@testset "grid :gmres, three steps on the midpoint buffer against the reference" begin
    # The reference forms the midpoint of the Newton–GMRES residual by broadcast in every
    # residual call (`test/helpers/reference_lowrank_path.jl`). A step solves three midpoints,
    # those of the K-, the L- and the S-step of f⁺.
    cases = []
    for T in (Float64, Float32)
        (; Y, field) = fixture(T)
        for truncation in (:unweighted, :weighted)
            method = LowRankParitySplitting((6, 6); truncation, stage2_solver = :gmres)
            function three_steps()
                local Z = LowRankParityDistribution(copy(Y.f0),
                    (LowRankDistribution(p.space, copy(p.X), copy(p.S), copy(p.V);
                         nfixed = p.nfixed) for p in (Y.plus, Y.minus))...)
                for s in 1:3
                    lowrank_step!(Z, method, field, (s - 1) * 0.05, 0.05)
                end
                return Z
            end
            push!(cases, (; T, Y, Z = three_steps(), run = three_steps))
        end
    end
    refs = with_reference_path() do
        map(cases) do c
            calls = REFERENCE_CALLS[:midpoint_gmres]
            fields = REFERENCE_CALLS[:fields]
            steps = REFERENCE_CALLS[:steps]
            Z_ref = c.run()
            return (Z_ref, REFERENCE_CALLS[:midpoint_gmres] - calls,
                REFERENCE_CALLS[:fields] - fields, REFERENCE_CALLS[:steps] - steps)
        end
    end
    for (c, (Z_ref, gmres_calls, field_calls, step_calls)) in zip(cases, refs)
        @test gmres_calls == 3 * 3
        @test field_calls > 0
        # two f⁻ substeps and one f⁺ step per step
        @test step_calls == 3 * 3
        @test c.Z !== Z_ref
        @test status(c.Z) && eltype(c.Z.plus.S) === eltype(c.Z.minus.V) === c.T
        @test !isequal(factors(c.Z), factors(c.Y))
        # A relative perturbation of size eps(T) of every entry of X and S of the start moves the
        # state by at most 5 eps(T), in Float64 and Float32
        # (`scripts/lowrank_reference_roundoff.jl`). The bound is the smallest power of two that
        # is at least four times this.
        check_state(c.Z, Z_ref; bound = 32)
    end
end

const VM = VlasovMethods

# a copy of the parity state Y with its own arrays, on the space `space` of the same size
function copy_parity(Y, space = Y.plus.space)
    part(p) = LowRankDistribution(space, copy(p.X), copy(p.S), copy(p.V); nfixed = p.nfixed)
    return LowRankParityDistribution(copy(Y.f0), part(Y.plus), part(Y.minus))
end

@testset "the f⁻ block and the closures of the f⁺ step: whole-field columns and 0 bytes, $T" for T in (
    Float32, Float64)
    @info "check_bounds = $(Base.JLOptions().check_bounds)"
    (; Y, field) = fixture(T; nx = 24, nv = 32, rank = (4, 3))
    @test eltype(Y) === T
    check_parity_blocks(Y, field)
end

@testset "the potential and the velocity range of the grid workspace, $T" for T in (
    Float32, Float64)
    (; Y, field) = fixture(T)
    nx = size(Y)[1]
    for (K, V) in ((Y.plus.X * Y.plus.S, Y.plus.V), (Y.minus.X, Y.minus.V * Y.minus.S'))
        ϕ = VM._parity_potential!(Vector{T}(undef, nx), field, Y.f0, K, V)
        @test eltype(ϕ) === T
        @test agree(ϕ, VM._parity_potential(field, Y.f0, K, V))
    end
    Vg = hcat(Y.f0, Y.plus.V)
    range = VM._velocity_range!(field, Vg)
    @test eltype(range) === T
    @test agree(range, reference_velocity_range(field, Vg))
end

@testset "agree takes the bound of the call, 8 eps(T) by default, $T" for T in (Float64, Float32)
    a = T[1, 2, 3]
    b = a .* (1 + 32 * eps(T))
    @test agree(a, a .* (1 + 4 * eps(T)))
    @test !agree(a, b)
    @test !agree(a, b; bound = 16)
    @test agree(a, b; bound = 64)
end

@testset "round-off of the start moves the weak factors of a weighted step, not its state, $T" for T in (
    Float64, Float32)
    (; Y, field) = fixture(T)
    method = LowRankParitySplitting((6, 6); truncation = :weighted, weight_sigma = 2)
    function three_steps(Z)
        for s in 1:3
            lowrank_step!(Z, method, field, (s - 1) * T(0.05), T(0.05))
        end
        return Z
    end
    rng = Xoshiro(1)
    perturb!(A) = A .*= 1 .+ eps(T) .* rand(rng, (-1, 1), size(A))
    Yp = copy_parity(Y)
    foreach(perturb!, (Yp.plus.X, Yp.plus.S, Yp.minus.X, Yp.minus.S))
    Z, Zp = three_steps(copy_parity(Y)), three_steps(Yp)
    @test eltype(Zp) === T
    @test ranks(Zp) == ranks(Z)
    @test maximum(map(rel, factors(Zp), factors(Z))) > 1000 * eps(T)
    @test agree(values_of(Zp), values_of(Z); bound = STATE_BOUND)
end

@testset "reference comparisons across weight widths, velocity grids, moving ranks and NaN" begin
    # Collect the production results across all four scenarios first, then run every reference
    # comparison in one `with_reference_path` call to avoid repeated method invalidations.
    width_cases = map((Float64, Float32)) do T
        (; Y, field) = fixture(T)
        @test eltype(Y) === T
        one_width = LowRankParitySplitting((6, 6); truncation = :weighted, weight_sigma = 1)
        two_width = LowRankParitySplitting((6, 6); truncation = :weighted, weight_sigma = 2)
        lowrank_step!(copy_parity(Y), one_width, field, 0, T(0.05))
        function three_steps()
            local Z = copy_parity(Y)
            for s in 1:3
                lowrank_step!(Z, two_width, field, (s - 1) * T(0.05), T(0.05))
            end
            return Z
        end
        return (; T, two_width, Z = three_steps(), run = three_steps)
    end

    grid_cases = []
    for T in (Float64, Float32)
        # The field guard takes the same grid with a LinRange of v, whose nodes differ by
        # round-off: on [-7.3, 7.3] in both precisions.
        (; Y, field) = fixture(T; vmax = 7.3)
        space = Y.plus.space
        nv = size(Y)[2]
        lin = GridFactorSpace(space.x, LinRange(first(space.v), last(space.v), nv))
        @test any(collect(lin.v) .!= collect(space.v))
        method = LowRankParitySplitting((6, 6); truncation = :weighted)
        for Y₀ in (copy_parity(Y), copy_parity(Y, lin))
            step() = lowrank_step!(
                copy_parity(Y₀, Y₀.plus.space), method, field, 0, T(0.05))
            push!(grid_cases, (; T, Z = step(), run = step))
        end
    end

    rank_cases = map((Float64, Float32)) do T
        (; Y, field) = fixture(T)
        method = LowRankParitySplitting((6, 6); minrank = (3, 2), tol = (1e-3, 1e-3))
        function three_steps()
            local Z = copy_parity(Y)
            rs = [ranks(Z)]
            for s in 1:3
                lowrank_step!(Z, method, field, (s - 1) * T(0.05), T(0.05))
                push!(rs, ranks(Z))
            end
            return Z, rs
        end
        (Z, rs) = three_steps()
        return (; T, Z, rs, run = three_steps)
    end

    nan_cases = []
    for T in (Float64, Float32)
        # `_midpoint_gmres` returns a copy of a start that is not finite, so the step does not
        # throw and its status is false
        (; Y, field) = fixture(T)
        Y.plus.X[3, 2] = T(NaN)
        @test eltype(Y) === T
        for truncation in (:unweighted, :weighted)
            method = LowRankParitySplitting((6, 6); truncation, stage2_solver = :gmres)
            step() = lowrank_step!(copy_parity(Y), method, field, 0, T(0.05))
            push!(nan_cases, (; T, Z = step(), run = step))
        end
        # the start itself, not an Euler predictor from it, whose finite entries move
        y₀ = Y.plus.X * Y.plus.S
        y = VM._midpoint_gmres(y -> 2 .* y, y -> 2 .* y, y₀, T(0.05), "K";
            tol = 64 * eps(T), max_iterations = 10)
        @test y !== y₀ && isequal(y, y₀)
    end

    (width_refs, grid_refs, rank_refs, nan_refs) = with_reference_path() do
        wr = map(width_cases) do c
            calls = copy(REFERENCE_CALLS)
            Z_ref = c.run()
            return (Z_ref, REFERENCE_CALLS[:parity_midpoint] - calls[:parity_midpoint],
                REFERENCE_CALLS[:steps] - calls[:steps])
        end
        gr = map(c -> c.run(), grid_cases)
        rr = map(c -> c.run()[1], rank_cases)
        nr = map(c -> c.run(), nan_cases)
        return (wr, gr, rr, nr)
    end

    for (c, (Z_ref, mp_calls, step_calls)) in zip(width_cases, width_refs)
        # the f⁺ step of :fixedpoint, the default, iterates the midpoints of its K-, L- and S-step
        @test c.two_width.stage2_solver === :fixedpoint
        @test mp_calls == 3 * 3
        @test step_calls == 3 * 3
        @test c.Z !== Z_ref
        @test status(c.Z) && eltype(c.Z.plus.S) === c.T
        check_state(c.Z, Z_ref)
    end
    for (c, Z_ref) in zip(grid_cases, grid_refs)
        @test status(c.Z) && eltype(c.Z.plus.S) === c.T
        check_state(c.Z, Z_ref)
    end
    for (c, Z_ref) in zip(rank_cases, rank_refs)
        @test length(unique(c.rs)) > 1
        @test status(c.Z) && eltype(c.Z.plus.S) === c.T
        check_state(c.Z, Z_ref)
    end
    for (c, Z_ref) in zip(nan_cases, nan_refs)
        @test !status(c.Z)
        @test eltype(c.Z.plus.S) === eltype(c.Z.plus.X) === eltype(c.Z.minus.V) === c.T
        a, b = factors(c.Z), factors(Z_ref)
        @test map(size, a) == map(size, b)
        @test all(map((x, y) -> isnan.(x) == isnan.(y), a, b))
        @test all(map((x, y) -> agree(x[.!isnan.(x)], y[.!isnan.(y)]), a, b))
    end
end

@testset "held factors survive the next step, $T" for T in (Float64, Float32)
    (; Y, field) = fixture(T)
    for truncation in (:unweighted, :weighted), solver in (:fixedpoint, :gmres)

        method = LowRankParitySplitting((6, 6); truncation, stage2_solver = solver)
        Z = copy_parity(Y)
        lowrank_step!(Z, method, field, 0, T(0.05))
        held = (Z.plus.X, Z.plus.S, Z.plus.V, Z.minus.X, Z.minus.S, Z.minus.V)
        before = map(copy, held)
        lowrank_step!(Z, method, field, T(0.05), T(0.05))
        @test held == before
        @test !isequal(factors(Z)[2:end], before)
        @test eltype(Z.plus.S) === eltype(Z.plus.X) === eltype(Z.minus.V) === T
    end
end

@testset "discarded, $T, $truncation" for T in (Float64, Float32),
    truncation in (:unweighted, :weighted)

    (; dist, Y, field) = fixture(T; rank = (3, 2), f₀ = asymmetric(T))
    l2(f) = sqrt(step(dist.x) * step(dist.v)) * norm(f)
    check_parity_discarded(Y, field, T(0.05), l2; truncation)
end

# the Green's matrix `G`, which counts the potentials it evaluates and throws at number `last`
struct ThrowingGreen{T} <: AbstractMatrix{T}
    G::Matrix{T}
    calls::Base.RefValue{Int}
    last::Int
end

Base.size(A::ThrowingGreen) = size(A.G)
Base.getindex(A::ThrowingGreen, i::Int, j::Int) = A.G[i, j]
function LinearAlgebra.mul!(ϕ::AbstractVector, A::ThrowingGreen, ρ::AbstractVector)
    A.calls[] += 1
    A.calls[] == A.last && error("the potential $(A.last) of the test")
    return mul!(ϕ, A.G, ρ)
end

# The first and the last potential of a step are those of the two f⁻ substeps, and the others are
# those of the f⁺ step.
@testset "a step that throws in any substep leaves the state, $T, $truncation" for T in (
        Float64, Float32),
    truncation in (:unweighted, :weighted)

    (; Y, field) = fixture(T; rank = (3, 2), f₀ = asymmetric(T))
    method = LowRankParitySplitting((3, 2); truncation)
    Y.plus.discarded, Y.minus.discarded = T(0.25), T(0.5)
    everything(Z) = (factors(Z), Z.plus.nfixed, Z.minus.nfixed,
        Z.plus.discarded, Z.minus.discarded)
    before = everything(Y)
    function stepped(last)
        Z = undiscarded_copy(Y)
        Z.plus.discarded, Z.minus.discarded = Y.plus.discarded, Y.minus.discarded
        G = ThrowingGreen(Matrix{T}(field.G), Ref(0), last)
        w = LowRankFields1D1V(Z.plus.space, G)
        return Z, G, () -> lowrank_step!(Z, method, w, 0, T(0.05))
    end
    Z, G, step! = stepped(0)
    step!()
    n = G.calls[]
    @test n > 4
    @test everything(Z) != before
    for last in 1:n
        Z, _, step! = stepped(last)
        @test_throws "the potential $last of the test" step!()
        @test everything(Z) == before
    end
end

@testset "a weighted step of a Float16 state" begin
    # The LU factor of the weighted truncation takes element types that LAPACK does not, so a
    # Float16 state steps. `Potential(FFTWBasis)` refuses Float16, so the field takes the Green's
    # matrix of the Float32 fixture, rounded to Float16.
    T = Float16
    xd = (zero(T), T(4π))
    dist = GridDistribution(zeros(T, 16, 32), xd, (T(-7.5), T(7.5)))
    dist.values .= [(1 + T(0.2) * cos(x / 2)) * maxwellian(v) * (1 + T(0.3) * v)
                    for x in dist.x, v in dist.v]
    Y = LowRankParityDistribution(dist, (6, 6))
    field = LowRankFields1D1V(Y.plus.space, T.(fixture(Float32).G))
    @test eltype(Y) === T
    Z = copy_parity(Y)
    lowrank_step!(
        Z, LowRankParitySplitting((6, 6); truncation = :weighted), field, 0, T(0.05))
    @test eltype(Z.plus.S) === eltype(Z.plus.X) === eltype(Z.minus.V) === T
    @test status(Z)
    @test all(isfinite, Z.plus.X) && all(isfinite, Z.minus.X)
    @test !isequal(factors(Z), factors(Y))
end
