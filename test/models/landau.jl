using LinearAlgebra
import GeometricSolvers
using OffsetArrays: OffsetArray
using ParticleMethods: ParticleList
using Random
using SimpleSplines: BSplineBasis, UniformMesh, Free, TensorProductBasis,
                     TensorProductQuadrature
using StableRNGs: StableRNG
using StaticArrays: SMatrix, SVector
using Test
using VlasovMethods

const VM = VlasovMethods

include("../helpers/allocation_barriers.jl")

# `n1²` particles of uniform weight at the cell centres of an `n1 × n1` grid on the velocity
# domain `[-2, 2]²`, so that the L² projection stays positive (issue #306), and a clamped basis
# of `ncells × ncells` cells of degree `degree` (by default cubic on 8 × 8 cells: M = 121 basis
# functions, Q = 1600 quadrature points). Only the centres `(v₁, v₂)` with `keep((v₁, v₂))`
# hold a particle.
function landau_setup(::Type{T}, n1; γ = -3, ν = 1.0, keep = Returns(true),
        ncells = 8, degree = 3) where {T}
    g = [T(-2) + (T(i) - T(1) / 2) * T(4) / n1 for i in 1:n1]
    centres = [(a, b) for b in g for a in g if keep((a, b))]
    npart = length(centres)
    vars = (x = 1:1, v = 2:3, z = 1:3, w = 4:4)
    pdist = ParticleDistribution(1, 2, ParticleList(zeros(T, 4, npart); variables = vars))
    pdist.particles.v[1, :] .= first.(centres)
    pdist.particles.v[2, :] .= last.(centres)
    pdist.particles.w[1, :] .= one(T) / npart
    axis = BSplineBasis(UniformMesh(ncells, T(-2) .. T(2)), degree, Free())
    B = TensorProductBasis((axis, axis))
    sdist = SplineDistribution(1, 2, B, TensorProductQuadrature(B), zeros(T, size(B)...))
    return Landau(pdist, CollisionEntropy(sdist); γ, ν), pdist
end

# The controls: calls of each arity that allocate.
copy_first(a, b, c) = copy(a)
copy_first(a, b, c, d) = copy(a)
copy_first(a, b, c, d, e) = copy(a)
copy_first(a, b, c, d, e, g) = copy(a)

@testset "Landau hierarchy, fields, accessors, and cache" begin
    @test Landau <: VM.CollisionOperator
    @test VM.LandauCache <: VM.EntropyCache
    @test !hasfield(Landau, :dist)
    @test hasfield(Landau, :distribution)
    @test hasfield(Landau, :entropy)
    for T in (Float32, Float64)
        landau, pdist = landau_setup(T, 16; γ = 0, ν = 0.7)
        @test landau.distribution === pdist
        @test VM.distribution(landau) === pdist
        @test VM.entropy(landau) === landau.entropy
        @test landau.γ == 0
        @test landau.ν == 0.7
        @test parent(landau.cache) isa VM.LandauCache{T}
        @test parent(landau.cache) isa VM.EntropyCache{T}
    end
    # GeometricSolvers host `SVDFactorization` supports `Float16` and `BigFloat`.
    for T in (Float16, BigFloat)
        ν = T(7) / T(10)
        landau, pdist = landau_setup(T, 8; γ = 0, ν, ncells = 4, degree = 2)
        @test landau.distribution === pdist
        @test VM.distribution(landau) === pdist
        @test VM.entropy(landau) === landau.entropy
        @test landau.γ == 0
        @test landau.ν === ν
        @test parent(landau.cache) isa VM.LandauCache{T}
        @test parent(landau.cache) isa VM.EntropyCache{T}
    end
end

@testset "Landau in Float16 and BigFloat, $T, γ = $γ" for T in (Float16, BigFloat),
    γ in (-3, 0)
    # 4 × 4 quadratic cells (M = 36, Q = 144) with 8 × 8 particles (2N = 128 ≥ M − 1 = 35).
    ν = T(7) / T(10)
    landau, pdist = landau_setup(T, 8; γ, ν, ncells = 4, degree = 2)
    cache = landau.cache[T]
    sdist = cache.sdist
    M = length(sdist)
    v = copy(pdist.particles.v)
    v̇ = similar(v)

    @test @inferred(VM.collisional_vectorfield!(v̇, v, landau)) === v̇
    @test eltype(v̇) === T
    @test all(isfinite, v̇)
    @test any(!iszero, v̇)

    # Check the minimum-norm residual `K x = −ν L J` and range-of-Kᵀ orthogonality in `T`
    # (for `BigFloat`, where `Float64` would lose 60 digits) or in `Float64` (for `Float16`).
    WT = T === BigFloat ? BigFloat : Float64
    K = WT.(hcat(cache.K1, cache.K2))
    LJ = WT.(cache.LJ)
    x = WT.(vcat(v̇[1, :], v̇[2, :]))
    νw = WT(ν)
    @test norm(K * x + νw * LJ) ≤ 4 * M * eps(T) * νw * norm(LJ)
    @test norm(K * (-x) + νw * LJ) > νw * norm(LJ)
    KT = Matrix(transpose(K))
    F = qr(KT, ColumnNorm())
    Q = Matrix(F.Q)[:, 1:(M - 1)]
    @test norm(x - Q * (transpose(Q) * x)) ≤ 64 * eps(T) * norm(x)

    # Compare against the `Float64` vector field on the same mesh and particle lattice.
    l64, pd64 = landau_setup(Float64, 8; γ, ν = 0.7, ncells = 4, degree = 2)
    v̇64 = VM.collisional_vectorfield!(
        similar(pd64.particles.v), copy(pd64.particles.v), l64)
    rel_tol = T === BigFloat ? 1e-12 : 256 * Float64(eps(Float16))
    @test norm(Float64.(v̇) .- v̇64) ≤ rel_tol * norm(v̇64)

    if T === Float16 && Base.JLOptions().code_coverage == 0
        @test _alloc_efield(VM.compute_L!, cache.L, sdist, landau) == 0
        @test _alloc_efield(VM.collisional_vectorfield!, v̇, v, landau) == 0
        @test _alloc_efield(copy_first, v, v, v) > 0
    end
end

@testset "Landau Float16 Coulomb fine mesh and Float32 accumulation" begin
    # 16 × 16 cubic cells on [-2, 2]² (cell width 0.25 < 0.26; minimum quadrature spacing
    # 0.0234375 < 0.0248, where |u|⁻³ overflows Float16), Q = 6400, M = 361, 24 × 24 particles
    # (2N = 1152 ≥ M − 1 = 360).
    ν = Float16(7) / Float16(10)
    landau, pdist = landau_setup(Float16, 24; γ = -3, ν, ncells = 16, degree = 3)
    cache = landau.cache[Float16]
    sdist = cache.sdist
    M = length(sdist)
    v = copy(pdist.particles.v)
    v̇ = similar(v)

    @test @inferred(VM.collisional_vectorfield!(v̇, v, landau)) === v̇
    @test eltype(v̇) === Float16
    @test all(isfinite, v̇)
    @test any(!iszero, v̇)
    @test all(isfinite, cache.L)
    @test cache.L == transpose(cache.L)

    # Float32 accumulation of O(Q) reductions preserves L * 1 ≈ 0, positive semi-definiteness,
    # and accuracy against Float64.
    Lf = Float64.(cache.L)
    scale = maximum(abs, Lf)
    @test scale > 0
    @test maximum(abs, Lf * ones(M)) ≤ 5e-3 * scale
    @test minimum(eigvals(Symmetric(Lf))) ≥ -1e-3 * scale

    l64, pd64 = landau_setup(Float64, 24; γ = -3, ν = 0.7, ncells = 16, degree = 3)
    c64 = l64.cache[Float64]
    VM.collisional_vectorfield!(similar(pd64.particles.v), copy(pd64.particles.v), l64)
    @test norm(Lf - c64.L) ≤ 2e-2 * norm(c64.L)

    K = Float64.(hcat(cache.K1, cache.K2))
    LJ = Float64.(cache.LJ)
    x = Float64.(vcat(v̇[1, :], v̇[2, :]))
    νw = Float64(ν)
    @test norm(K * x + νw * LJ) ≤ 4 * M * eps(Float16) * νw * norm(LJ)
    F = qr(Matrix(transpose(K)), ColumnNorm())
    Qmat = Matrix(F.Q)[:, 1:(M - 1)]
    @test norm(x - Qmat * (transpose(Qmat) * x)) ≤ 64 * eps(Float16) * norm(x)
end

@testset "Landau buffers, $T, Np = $(n1^2), γ = $γ" for T in (Float32, Float64),
    n1 in (16, 24), γ in (-3, 0)
    landau, pdist = landau_setup(T, n1; γ, ν = 0.7)
    @test landau.γ == γ
    cache = landau.cache[T]
    sdist = cache.sdist
    @test length(sdist) == 121
    @test size(cache.D[1]) == (121, 1600)
    v = copy(pdist.particles.v)
    v̇ = similar(v)

    vf = _alloc_efield(VM.collisional_vectorfield!, v̇, v, landau)

    @test @inferred(VM.collisional_vectorfield!(v̇, v, landau)) === v̇
    @test eltype(v̇) === T
    @test @inferred(VM.compute_L!(cache.L, sdist, landau)) === cache.L
    @test @inferred(VM.compute_J!(cache.J, sdist, landau)) === cache.J
    @test @inferred(VM.compute_J!(cache.J, sdist, cache)) === cache.J
    @test @inferred(VM.compute_K!(cache.K1, cache.K2, v, sdist, landau)) ==
          (cache.K1, cache.K2)
    @test @inferred(VM._projection!(
        cache.rhs, cache.values, cache.mwork, v, pdist, sdist)) ===
          sdist.spline

    # the vector field `v̇ = −ν K⁺ L J` of the stacked `K = [K1 K2]`, `M × 2N`: it solves
    # `K x = −ν L J` (`L J` is orthogonal to the constants, which span the null space of `Kᵀ`
    # at the rank `M − 1`), and it is the minimum-norm solution, `x` in the range of `Kᵀ`. Here
    # `σ_{M−1} / σ₁` of `K` is 0.12 to 0.14, so the residual is the backward error of the SVD
    # solve, measured at up to `101 eps(T)` for `M = 121`, and the part of `x` outside the range
    # of `Kᵀ` is rounding, measured at up to `6 eps(T)`
    M = length(sdist)
    K = Float64.(hcat(cache.K1, cache.K2))
    LJ = Float64.(cache.LJ)
    x = Float64.(vcat(v̇[1, :], v̇[2, :]))
    @test rank(K; rtol = sqrt(eps(T))) == M - 1
    @test norm(K * x + landau.ν * LJ) ≤ 4 * M * eps(T) * landau.ν * norm(LJ)
    @test norm(x - transpose(K) * (transpose(K) \ x)) ≤ 64 * eps(T) * norm(x)
    # the controls: the per-component solves `K_c \ LJ` and the opposite sign each fail
    xc = vcat(cache.K1 \ cache.LJ, cache.K2 \ cache.LJ)
    @test norm(K * xc + landau.ν * LJ) > 1e-2 * landau.ν * norm(LJ)
    @test norm(K * (-x) + landau.ν * LJ) > landau.ν * norm(LJ)
    # the SVD solve against the pivoted QR of the stacked `K`: two backward-stable minimum-norm
    # solves of the consistent system differ by `O(κ eps(T))` relative, `κ = σ₁ / σ_{M−1}` the
    # condition number of `K` on its rank `M − 1`, 7.4 to 8.6 here; measured at 2.1 to 2.9 κ eps(T)
    s = svdvals(K)
    κ = s[1] / s[M - 1]
    xqr = -landau.ν .* (qr(hcat(cache.K1, cache.K2), ColumnNorm()) \ cache.LJ)
    @test norm(x - xqr) ≤ 8 * κ * eps(T) * norm(xqr)

    # coverage instrumentation allocates on every counted line, so under it the assertions
    # do not run rather than being weakened
    if Base.JLOptions().code_coverage == 0
        @test _alloc_efield(VM.compute_L!, cache.L, sdist, landau) == 0
        @test _alloc_efield(VM.compute_J!, cache.J, sdist, landau) == 0
        @test _alloc_efield(VM.compute_J!, cache.J, sdist, cache) == 0
        @test _alloc5(VM.compute_K!, cache.K1, cache.K2, v, sdist, landau) == 0
        @test _alloc6(
            VM._projection!, cache.rhs, cache.values, cache.mwork, v, pdist, sdist) ==
              0
        @test vf == 0
    end
    # the controls: each barrier sees an allocation
    @test _alloc_efield(projection, v, pdist, sdist) > 0
    @test _alloc_efield(copy_first, v, v, v) > 0
    @test _alloc4(copy_first, v, v, v, v) > 0
    @test _alloc5(copy_first, v, v, v, v, v) > 0
    @test _alloc6(copy_first, v, v, v, v, v, v) > 0
end

@testset "Landau shape, indexing, aliasing, and empty guards, $T" for T in (Float32, Float64)
    landau, pdist = landau_setup(T, 16; γ = -3, ν = 0.7)
    cache = landau.cache[T]
    sdist = cache.sdist
    v = copy(pdist.particles.v)
    N = size(v, 2)
    M = length(sdist)
    ref = VM.collisional_vectorfield!(similar(v), v, landau)

    # Shape mismatches in collisional_vectorfield! do not mutate v̇
    v̇_short = fill(T(42), 2, N - 1)
    @test_throws r"^DimensionMismatch: collisional_vectorfield!: v̇ has size" VM.collisional_vectorfield!(
        v̇_short, v, landau)
    @test all(==(T(42)), v̇_short)
    v̇_rows = fill(T(42), 3, N)
    @test_throws r"^DimensionMismatch: collisional_vectorfield!: v has size" VM.collisional_vectorfield!(
        v̇_rows, zeros(T, 3, N), landau)
    @test all(==(T(42)), v̇_rows)
    v̇_wrongN = fill(T(42), 2, N - 1)
    @test_throws r"^DimensionMismatch: collisional_vectorfield!: v has size" VM.collisional_vectorfield!(
        v̇_wrongN, v[:, 1:(N - 1)], landau)
    @test all(==(T(42)), v̇_wrongN)
    # A valid v̇ beside a v of the wrong particle count names v
    v̇_ok = fill(T(42), 2, N)
    @test_throws r"^DimensionMismatch: collisional_vectorfield!: v has size" VM.collisional_vectorfield!(
        v̇_ok, v[:, 1:(N - 1)], landau)
    @test all(==(T(42)), v̇_ok)

    # Empty velocities throw DomainError
    @test_throws r"^DomainError with \(2, 0\):\ncollisional_vectorfield!: velocity array must not be empty$" VM.collisional_vectorfield!(
        zeros(T, 2, 0), zeros(T, 2, 0), landau)

    # Non-1-based OffsetArray inputs throw ArgumentError without mutating v̇
    v̇_off = OffsetArray(fill(T(42), 2, N), 0:1, 0:(N - 1))
    @test_throws r"^ArgumentError: offset arrays are not supported" VM.collisional_vectorfield!(
        v̇_off, v, landau)
    @test all(==(T(42)), v̇_off)
    v̇_ok = fill(T(42), 2, N)
    @test_throws r"^ArgumentError: offset arrays are not supported" VM.collisional_vectorfield!(
        v̇_ok, OffsetArray(copy(v), 0:1, 0:(N - 1)), landau)
    @test all(==(T(42)), v̇_ok)

    # Overlapping views and identical arrays throw ArgumentError without mutating buffers
    buf = hcat(copy(v), fill(T(99), 2))
    @test_throws r"^ArgumentError: collisional_vectorfield!: output `v̇` must not alias input `v`$" VM.collisional_vectorfield!(
        view(buf, :, 2:(N + 1)), view(buf, :, 1:N), landau)
    @test buf[:, 1:N] == v && buf[:, N + 1] == fill(T(99), 2)
    v_same = copy(v)
    @test_throws r"^ArgumentError: collisional_vectorfield!: output `v̇` must not alias input `v`$" VM.collisional_vectorfield!(
        v_same, v_same, landau)
    @test v_same == v
    # Control: disjoint views into the same backing buffer succeed and match ref
    disjoint = hcat(copy(v), zeros(T, 2, N))
    VM.collisional_vectorfield!(view(disjoint, :, (N + 1):(2N)), view(disjoint, :, 1:N), landau)
    @test view(disjoint, :, (N + 1):(2N)) == ref

    # compute_K! shape, OffsetArray, and aliasing guards do not mutate K1/K2
    K1_guard = fill(T(7), M, N)
    K2_guard = fill(T(8), M, N)
    @test_throws r"^DimensionMismatch: compute_K!: K1 has size" VM.compute_K!(
        fill(T(7), M - 1, N), K2_guard, v, sdist, landau)
    @test all(==(T(8)), K2_guard)
    @test_throws r"^DimensionMismatch: compute_K!: K2 has size" VM.compute_K!(
        K1_guard, fill(T(8), M, N - 1), v, sdist, landau)
    @test all(==(T(7)), K1_guard)
    @test_throws r"^DimensionMismatch: compute_K!: v_array has size" VM.compute_K!(
        K1_guard, K2_guard, zeros(T, 3, N), sdist, landau)
    @test all(==(T(7)), K1_guard) && all(==(T(8)), K2_guard)
    @test_throws r"^ArgumentError: offset arrays are not supported" VM.compute_K!(
        OffsetArray(copy(K1_guard), 0:(M - 1), 0:(N - 1)), K2_guard, v, sdist, landau)
    @test_throws r"^ArgumentError: offset arrays are not supported" VM.compute_K!(
        K1_guard, K2_guard, OffsetArray(copy(v), 0:1, 0:(N - 1)), sdist, landau)
    @test all(==(T(7)), K1_guard) && all(==(T(8)), K2_guard)
    @test_throws r"^ArgumentError: compute_K!: output `K1` must not alias `K2`$" VM.compute_K!(
        K1_guard, K1_guard, v, sdist, landau)
    @test all(==(T(7)), K1_guard)
    alias_buf = zeros(T, M * N)
    v_alias = reshape(view(alias_buf, 1:(2N)), 2, N)
    v_alias .= v
    K_alias = reshape(view(alias_buf, 1:(M * N)), M, N)
    @test_throws r"^ArgumentError: compute_K!: output `K1` must not alias `v_array`$" VM.compute_K!(
        K_alias, K2_guard, v_alias, sdist, landau)
    @test v_alias == v && all(==(T(8)), K2_guard)
    @test_throws r"^ArgumentError: compute_K!: output `K2` must not alias `v_array`$" VM.compute_K!(
        K1_guard, K_alias, v_alias, sdist, landau)
    @test v_alias == v && all(==(T(7)), K1_guard)
    # Different basis order than cache's local buffers throws DimensionMismatch
    axis_lin = BSplineBasis(UniformMesh(8, T(-2) .. T(2)), 1, Free())
    B_lin = TensorProductBasis((axis_lin, axis_lin))
    sd_lin = SplineDistribution(
        1, 2, B_lin, TensorProductQuadrature(B_lin), zeros(T, size(B_lin)...))
    @test_throws r"^DimensionMismatch: compute_K!: values has size" VM.compute_K!(
        zeros(T, length(sd_lin), N), zeros(T, length(sd_lin), N), v, sd_lin, landau)

    # compute_L! and compute_J! shape and OffsetArray guards
    L_bad = fill(T(5), M - 1, M)
    @test_throws r"^DimensionMismatch: compute_L!: L has size" VM.compute_L!(
        L_bad, sdist, landau)
    @test all(==(T(5)), L_bad)
    L_off = OffsetArray(fill(T(5), M, M), 0:(M - 1), 0:(M - 1))
    @test_throws r"^ArgumentError: offset arrays are not supported" VM.compute_L!(
        L_off, sdist, landau)
    @test all(==(T(5)), L_off)
    J_bad = fill(T(5), M - 1)
    @test_throws r"^DimensionMismatch: compute_J!: J has size" VM.compute_J!(
        J_bad, sdist, landau)
    @test all(==(T(5)), J_bad)
    J_off = OffsetArray(fill(T(5), M), 0:(M - 1))
    @test_throws r"^ArgumentError: offset arrays are not supported" VM.compute_J!(
        J_off, sdist, landau)
    @test all(==(T(5)), J_off)
end

@testset "a stacked K below the rank M − 1 throws, $T" for T in (Float32, Float64)
    # Without the 4 particles of the corner cell [−2, −1.5]², the support of the corner basis
    # function, its row of K is zero: the rank is M − 2 = 119, one below the appendix's M − 1.
    # "Landau buffers" evaluates the rank M − 1 of the full lattice without a throw.
    landau, pdist = landau_setup(T, 16; keep = p -> !(p[1] < -1.5 && p[2] < -1.5))
    @test size(pdist.particles.v, 2) == 16^2 - 4
    v = copy(pdist.particles.v)
    err = try
        VM.collisional_vectorfield!(similar(v), v, landau)
        nothing
    catch e
        e
    end
    @test err isa DomainError
    @test err.val === 119
    msg = sprint(showerror, err)
    @test occursin("numerical rank 119, below the rank M − 1 = 120", msg)
    @test occursin(
        "the number of zero rows of K, of the basis functions with no particle " *
        "in their support, is 1",
        msg)
    # a solve that does not succeed throws with its return code, whatever the rank
    status = GeometricSolvers.LinearStatus(GeometricSolvers.SINGULAR, Int32(-1))
    failed = r"^Landau: the minimum-norm solve of the stacked K = \[K₁ K₂\] returned SINGULAR"
    @test_throws failed VM._throw_landau_rank(status, landau.cache[T].Kc)
end

@testset "the anisotropy decays at the closed rate of the Maxwell molecules" begin
    # The weighted lattice of `scripts/landau.jl --rate-check`: 60 × 60 velocities on
    # [−3.4, 3.4]², weighted by the bi-Maxwellian of the variances 0.5 and 0.3 and normalised to the density
    # one, and the quadratic spline on 16 × 16 cells of [−3.5, 3.5]², M = 324, so that
    # `dN ≥ M − 1` holds with d = 2 and N = 3600. At
    # γ = 0 the gap `T₁₁ − T₂₂` of the second moments decays at `−8ν (T₁₁ − T₂₂)`, the closed
    # form of `rate_checks` of `scripts/reference_forms.jl`. The spline discretisation gives
    # `−8.0053` at ν = 1, a relative error of 6.6e-4; the opposite sign gives `+8.005`, a
    # relative error of 2. The rate does not tell the stacked solve from the per-component
    # solves of each `K_c`; the residual and the minimum-norm checks of "Landau buffers" do.
    n, ν = 60, 0.7
    pdist = ParticleDistribution(1, 2, n^2)
    axis = range(-3.4, 3.4; length = n)
    for (k, (a, b)) in enumerate(Iterators.product(axis, axis))
        pdist.particles.v[:, k] .= (a, b)
        pdist.particles.w[1, k] = exp(-a^2 / (2 * 0.5) - b^2 / (2 * 0.3))
    end
    pdist.particles.w ./= sum(pdist.particles.w)
    sdist = SplineDistribution(1, 2, 17, 3, (-3.5, 3.5))
    landau = Landau(pdist, CollisionEntropy(sdist); γ = 0, ν)
    v = copy(pdist.particles.v)
    v̇ = similar(v)
    VM.collisional_vectorfield!(v̇, v, landau)

    w = vec(pdist.particles.w)
    c = v .- (v * w)
    gap = sum(w .* c[1, :] .^ 2) - sum(w .* c[2, :] .^ 2)
    rate = 2 * sum(w .* (c[1, :] .* v̇[1, :] .- c[2, :] .* v̇[2, :])) / gap
    @test abs(rate / (-8ν) - 1) ≤ 1e-2
end

@testset "the in-place 2D projection is the allocating one" begin
    landau, pdist = landau_setup(Float64, 16)
    cache = landau.cache[Float64]
    v = copy(pdist.particles.v)
    v[1, 1:7] .+= 0.1
    projection(v, pdist, cache.sdist)
    expected = copy(cache.sdist.coefficients)
    fill!(cache.sdist.coefficients, 0)
    VM._projection!(cache.rhs, cache.values, cache.mwork, v, pdist, cache.sdist)
    @test cache.sdist.coefficients == expected
    # the load array is cleared on each call, so a second call gives the same coefficients
    VM._projection!(cache.rhs, cache.values, cache.mwork, v, pdist, cache.sdist)
    @test cache.sdist.coefficients == expected
end

@testset "compute_L! reads the gradient tabulations stored in the cache" begin
    landau, pdist = landau_setup(Float64, 16)
    cache = landau.cache[Float64]
    sdist = cache.sdist
    projection(pdist.particles.v, pdist, sdist)

    # `LandauCache` stores the tabulations of its own quadrature grid
    @test cache.D == map(Matrix, VM.gradient_tabulations(sdist))

    L = VM.compute_L!(zeros(121, 121), sdist, landau)
    # `L` is quadratic in the tabulations, and a factor of 2 is exact in floating point, so
    # doubling the stored tables gives exactly 4L when `compute_L!` reads them
    foreach(D -> D .*= 2, cache.D)
    @test VM.compute_L!(zeros(121, 121), sdist, landau) == 4 .* L
    foreach(D -> D ./= 2, cache.D)
    @test VM.compute_L!(zeros(121, 121), sdist, landau) == L
end

@testset "compute_L! rescales the values of X in place and keeps its sparsity pattern" begin
    landau, pdist = landau_setup(Float64, 16)
    cache = landau.cache[Float64]
    sdist = cache.sdist
    projection(pdist.particles.v, pdist, sdist)
    D = map(copy, cache.D)

    VM.compute_L!(zeros(121, 121), sdist, landau)
    for c in 1:2
        # the same structure as `D`, and the values of `D` scaled by the weighted density
        @test cache.X[c].colptr == D[c].colptr
        @test cache.X[c].rowval == D[c].rowval
        @test cache.D[c] == D[c]
        @test cache.X[c] == D[c] * Diagonal(cache.s)
    end

    # a second call with a different density rescales the values again, on the same pattern
    colptr = map(X -> copy(X.colptr), cache.X)
    rowval = map(X -> copy(X.rowval), cache.X)
    sdist.coefficients .*= 2
    VM.compute_L!(zeros(121, 121), sdist, landau)
    for c in 1:2
        @test cache.X[c].colptr == colptr[c]
        @test cache.X[c].rowval == rowval[c]
        @test cache.X[c] == D[c] * Diagonal(cache.s)
    end
end

@testset "a Landau on a one-dimensional velocity space does not build" begin
    # `Landau` and `LandauCache` require two velocity dimensions on both the particle
    # distribution and the entropy's spline distribution, so any 1V argument raises `MethodError`
    pdist1 = ParticleDistribution(1, 1, 10)
    sdist1 = SplineDistribution(1, 1, 21, 4, (-6.0, 6.0), 0, Free())
    pdist2 = ParticleDistribution(1, 2, 10)
    sdist2 = SplineDistribution(1, 2, 4, 2, (-3.0, 3.0), 0, Free())
    @test_throws r"^MethodError: no method matching (?:VlasovMethods\.)?Landau\(" Landau(
        pdist1, CollisionEntropy(sdist1))
    @test_throws r"^MethodError: no method matching (?:VlasovMethods\.)?Landau\(" Landau(
        pdist1, CollisionEntropy(sdist2))
    @test_throws r"^MethodError: no method matching (?:VlasovMethods\.)?LandauCache\(" Landau(
        pdist2, CollisionEntropy(sdist1))
end

@testset "cross-precision collisional_vectorfield! on a Float64 Landau model" begin
    l64, _ = landau_setup(Float64, 16; γ = -3, ν = 0.7)
    l32, pd32 = landau_setup(Float32, 16; γ = -3, ν = 0.7)
    v32 = copy(pd32.particles.v)
    y32 = similar(v32)
    y32_ref = similar(v32)

    @test VM.collisional_vectorfield!(y32, v32, l64) === y32
    @test eltype(y32) === Float32
    @test all(isfinite, y32)
    VM.collisional_vectorfield!(y32_ref, v32, l32)
    @test norm(y32 .- y32_ref) ≤ 1e-4 * norm(y32_ref)
end

@testset "compute_L! refuses a spline distribution on another quadrature" begin
    pd = ParticleDistribution(1, 2, 100)
    g = v -> exp(-(v[1]^2 + v[2]^2) / 2) / (2π) + 0.05
    sd1 = SplineDistribution(1, 2, 4, 2, (-3.0, 3.0), 0, Free())
    sd2 = SplineDistribution(1, 2, 4, 2, (-2.5, 2.5), 0, Free())
    project_function(g, sd1)
    project_function(g, sd2)
    landau1 = Landau(pd, CollisionEntropy(sd1))
    M = length(sd1)
    @test length(sd2) == M

    # the same sizes on another domain: the stored tabulations are not those of `sd2`'s grid
    err = try
        VM.compute_L!(zeros(M, M), sd2, landau1)
        nothing
    catch e
        e
    end
    @test err isa ArgumentError
    @test startswith(err.msg, "compute_L!: `sdist` does not share the quadrature")

    # `similar` keeps the quadrature, so a copy of the cache's distribution is accepted
    sd1b = similar(Float64, sd1)
    sd1b.coefficients .= sd1.coefficients
    @test VM.compute_L!(zeros(M, M), sd1b, landau1) ==
          VM.compute_L!(zeros(M, M), sd1, landau1)

    # the same basis with another quadrature: sharing the basis is not enough
    sd3 = SplineDistribution(1, 2, sd1.basis, TensorProductQuadrature(sd1.basis; nq = 4),
        copy(sd1.coefficients))
    @test_throws ArgumentError VM.compute_L!(zeros(M, M), sd3, landau1)
end

@testset "compute_J! refuses, and compute_K! takes, a spline distribution on another quadrature" begin
    pd = ParticleDistribution(1, 2, 100)
    pd.particles.v .= [2 * sin(i * α) for i in 1:2, α in 1:100]
    pd.particles.w .= 1 / 100
    g = v -> exp(-(v[1]^2 + v[2]^2) / 2) / (2π) + 0.05
    sd1 = SplineDistribution(1, 2, 4, 2, (-3.0, 3.0), 0, Free())
    project_function(g, sd1)
    landau1 = Landau(pd, CollisionEntropy(sd1))
    M1 = length(sd1)
    N = size(pd.particles.v, 2)
    refuses_J(sd) =
        try
            VM.compute_J!(zeros(length(sd)), sd, landau1)
            nothing
        catch e
            e isa ArgumentError &&
                startswith(e.msg, "compute_J!: `sdist` does not share the quadrature")
        end

    # the same sizes on another domain, and another number of cells
    foreign = (SplineDistribution(1, 2, 4, 2, (-2.5, 2.5), 0, Free()),
        SplineDistribution(1, 2, 6, 2, (-3.0, 3.0), 0, Free()))
    for sd in foreign
        project_function(g, sd)
        @test refuses_J(sd) === true
    end

    # `similar` keeps the quadrature, so a copy of the cache's distribution is accepted
    sd1b = similar(Float64, sd1)
    sd1b.coefficients .= sd1.coefficients
    @test VM.compute_J!(zeros(M1), sd1b, landau1) == VM.compute_J!(zeros(M1), sd1, landau1)

    # the same basis with another quadrature: sharing the basis is not enough
    sd3 = SplineDistribution(1, 2, sd1.basis, TensorProductQuadrature(sd1.basis; nq = 4),
        copy(sd1.coefficients))
    @test refuses_J(sd3) === true

    # `compute_K!` reads no quadrature, so it takes any `sdist` of the cache's basis order and
    # gives the `K` of a `Landau` built on that distribution
    for sd in (foreign..., sd3)
        M = length(sd)
        K = VM.compute_K!(zeros(M, N), zeros(M, N), pd.particles.v, sd, landau1)
        landau = Landau(pd, CollisionEntropy(sd))
        @test K == VM.compute_K!(zeros(M, N), zeros(M, N), pd.particles.v, sd, landau)
        @test any(!iszero, K[1]) && any(!iszero, K[2])
    end
end

# A `Landau` of the exponent `γ` on a small basis, for the tests that read only its kernel.
function kernel_model(γ)
    pd = ParticleDistribution(1, 2, 100)
    sd = SplineDistribution(1, 2, 4, 2, (-3.0, 3.0), 0, Free())
    return Landau(pd, CollisionEntropy(sd); γ)
end

@testset "the kernel, $T" for T in (Float32, Float64)
    # 25 directions, and radii from 1e-2 to 1e2
    us = [SVector{2, T}(cos(2π * k / 25 + 0.1) * 10.0^((k - 12) / 6),
              sin(2π * k / 25 + 0.1) * 10.0^((k - 12) / 6)) for k in 0:24]
    vβ = zero(SVector{2, T})
    γs = (-5.5, -3, -1.5, 0, 1)

    # the Coulomb kernel of γ = -3, bit for bit, in the operations of the Coulomb formula
    coulomb = kernel_model(-3)
    @test coulomb.γ == -3
    @test Landau(ParticleDistribution(1, 2, 10),
        CollisionEntropy(SplineDistribution(1, 2, 4, 2, (-3.0, 3.0), 0, Free()))).γ == -3
    for u in us
        u1, u2 = u
        n2 = u1 * u1 + u2 * u2
        inv_n = inv(sqrt(n2))
        inv_n3 = inv_n / n2
        U11 = inv_n - u1 * u1 * inv_n3
        U12 = -u1 * u2 * inv_n3
        U22 = inv_n - u2 * u2 * inv_n3
        @test VM.kernel(u, vβ, coulomb) == SMatrix{2, 2, T}(U11, U12, U12, U22)
    end

    # Maxwell molecules, γ = 0: |u|² I − u uᵀ
    maxwell = kernel_model(0)
    for u in us
        u1, u2 = u
        n2 = u1 * u1 + u2 * u2
        U = VM.kernel(u, vβ, maxwell)
        @test maximum(abs, U - SMatrix{2, 2, T}(n2 - u1 * u1, -u1 * u2, -u1 * u2, n2 -
                                                                              u2 * u2)) ≤
              4 * eps(T) * n2
    end

    for γ in γs
        landau = kernel_model(γ)
        # the zero matrix at u = 0, in the element type of the velocities
        @test VM.kernel(vβ, vβ, landau) === zero(SMatrix{2, 2, T})
        for u in us
            U = @inferred VM.kernel(u + vβ, vβ, landau)
            @test eltype(U) === T
            @test U[1, 2] == U[2, 1]
            # the norm of u, and the expected values, in BigFloat
            n = sqrt(big(u[1])^2 + big(u[2])^2)
            # U u = 0, to the size |u|^{γ+2} |u| of the terms that cancel
            @test maximum(abs, big.(U) * big.(u)) ≤ 8 * eps(T) * n^(γ + 3)
            # the eigenvalues are 0 on u and |u|^{γ+2} on its complement
            λ = maximum(eigvals(Symmetric(Matrix(U))))
            @test abs(λ - n^(γ + 2)) ≤ 8 * eps(T) * n^(γ + 2)
        end
    end

    # radii where |u|³ or 1/|u|³ leaves the range of T: for γ ≠ -3 the kernel is finite and
    # accurate wherever its largest eigenvalue |u|^{γ+2} is a normal number of T
    small, large = cbrt(floatmin(T)) / 16, cbrt(floatmax(T)) * 16
    checked = 0
    for γ in γs, r in (small, large), k in 0:4
        γ == -3 && continue
        u = SVector{2, T}(r * cos(2π * k / 5 + 0.1), r * sin(2π * k / 5 + 0.1))
        λ = sqrt(big(u[1])^2 + big(u[2])^2)^(γ + 2)
        floatmin(T) / eps(T) ≤ λ ≤ floatmax(T) / 4 || continue
        U = VM.kernel(u, vβ, kernel_model(γ))
        @test all(isfinite, U)
        @test abs(maximum(eigvals(Symmetric(Matrix(U)))) - λ) ≤ 8 * eps(T) * λ
        checked += 1
    end
    # γ = -1.5 and γ = 0, each at both radii in five directions
    @test checked == 20
end

@testset "the kernel, Float16 Coulomb range" begin
    vβ = zero(SVector{2, Float16})
    coulomb = kernel_model(-3)
    @test VM.kernel(vβ, vβ, coulomb) === zero(SMatrix{2, 2, Float16})

    # |u| = 1/64 < 0.0248 overflows |u|⁻³ in Float16; exact Coulomb kernel is diag(0, 64)
    u_small = SVector(Float16(1 / 64), Float16(0))
    U_small = @inferred VM.kernel(u_small, vβ, coulomb)
    @test eltype(U_small) === Float16
    @test U_small == SMatrix{2, 2, Float16}(0, 0, 0, 64)

    # |u| = 300 > 255.9 overflows |u|² in Float16; exact Coulomb kernel is diag(0, 1/300)
    u_large = SVector(Float16(300), Float16(0))
    U_large = @inferred VM.kernel(u_large, vβ, coulomb)
    @test eltype(U_large) === Float16
    @test U_large == SMatrix{2, 2, Float16}(0, 0, 0, inv(Float16(300)))

    for r in (Float16(1 / 64), Float16(1 / 16), Float16(1), Float16(300)), k in 0:4

        u = SVector{2, Float16}(r * cos(2π * k / 5 + 0.1), r * sin(2π * k / 5 + 0.1))
        U = @inferred VM.kernel(u, vβ, coulomb)
        @test eltype(U) === Float16
        @test all(isfinite, U)
        @test U[1, 2] == U[2, 1]
        n = sqrt(big(u[1])^2 + big(u[2])^2)
        @test maximum(abs, big.(U) * big.(u)) ≤ 8 * eps(Float16)
        λ = maximum(eigvals(Symmetric(Matrix(U))))
        @test abs(λ - inv(n)) ≤ 8 * eps(Float16) * inv(n)
    end
end

@testset "refused exponents" begin
    pd = ParticleDistribution(1, 2, 100)
    ent = CollisionEntropy(SplineDistribution(1, 2, 4, 2, (-3.0, 3.0), 0, Free()))
    for γ in (-6, -7, -Inf, Inf, NaN)
        err = try
            Landau(pd, ent; γ)
            nothing
        catch e
            e
        end
        @test err isa ArgumentError
        @test err isa ArgumentError && occursin("γ > -6", err.msg)
    end
    # the control: one exponent just above the bound, and the most singular one of the tests below
    @test Landau(pd, ent; γ = -5.9).γ == -5.9
    @test Landau(pd, ent; γ = -5.5).γ == -5.5
end

# The kernel |u|^{γ+2} (I − u uᵀ/|u|²), written out apart from the package, with the value `U0`
# at u = 0.
function landau_kernel(u, γ, U0 = zeros(2, 2))
    n = norm(u)
    iszero(n) && return U0
    return n^(γ + 2) * (I - u * u' / n^2)
end

# The grid points, the weights s_a = W_a |f_s(v_a)| and the gradient tables D^c of `sd`'s
# quadrature, the grid enumerated with the first axis fastest, as `compute_L!` enumerates it.
function landau_grid(sd)
    X = quadrature_nodes(sd.quadrature)
    W = quadrature_weights(sd.quadrature)
    Q1, Q2 = length(X[1]), length(X[2])
    pts = [[X[1][a1], X[2][a2]] for a2 in 1:Q2 for a1 in 1:Q1]
    s = [W[1][a1] * W[2][a2] * abs(sd.spline((X[1][a1], X[2][a2])))
         for a2 in 1:Q2 for a1 in 1:Q1]
    return pts, s, map(Matrix, VM.gradient_tabulations(sd))
end

# 𝕃_ij = ½ Σ_ab s_a s_b Σ_cd (∂_c φ_i(v_a) − ∂_c φ_i(v_b)) U^cd_ab (∂_d φ_j(v_a) − ∂_d φ_j(v_b)).
function landau_double_sum(sd, γ)
    pts, s, D = landau_grid(sd)
    M = size(D[1], 1)
    L = zeros(M, M)
    for a in eachindex(pts), b in eachindex(pts)

        U = landau_kernel(pts[a] - pts[b], γ)
        for c in 1:2, d in 1:2

            ga = D[c][:, a] - D[c][:, b]
            gb = D[d][:, a] - D[d][:, b]
            L .+= (s[a] * s[b] * U[c, d] / 2) .* (ga * gb')
        end
    end
    return L
end

# 𝕃 in the expanded form of `compute_L!`: the kernel sums A^cd_a = Σ_b s_b U^cd_ab with a
# diagonal weighting, minus the coupled term. `Usum` and `Ucoupled` give the kernel of the
# grid points a and b in the first and in the second sum.
function landau_expanded(sd, Usum, Ucoupled)
    pts, s, D = landau_grid(sd)
    Q = length(pts)
    M = size(D[1], 1)
    L = zeros(M, M)
    for c in 1:2, d in 1:2

        P = [Usum(pts, a, b)[c, d] for a in 1:Q, b in 1:Q]
        C = [Ucoupled(pts, a, b)[c, d] for a in 1:Q, b in 1:Q]
        L .+= D[c] * Diagonal(s .* (P * s)) * D[d]' -
              (D[c] * Diagonal(s)) * C * (D[d] * Diagonal(s))'
    end
    return L
end

# The fixture of "𝕃 is positive semi-definite on a sign-changing projection" of
# `test/distributions/spline_distribution.jl`: 400 normal particles of seed 0xABBA, 7 knots of
# order 3 (quadratic splines) on [-4, 4]², and the projection of the unit Gaussian, which is
# negative at a node.
function quadratic_fixture(γ)
    Random.seed!(0xABBA)
    pd = ParticleDistribution(1, 2, 400)
    pd.particles.v .= randn(2, 400)
    pd.particles.w[1, :] .= 1 / 400
    sd = SplineDistribution(1, 2, 7, 3, (-4.0, 4.0), 0, Free())
    project_function(v -> exp(-(v[1]^2 + v[2]^2) / 2) / (2π), sd)
    return sd, Landau(pd, CollisionEntropy(sd); γ)
end

# The fixture of "L equals the defining double sum" of the same file: 200 normal particles of
# seed 0x51DEA1, scaled by 1/2, projected on 4 knots of order 2 (linear splines) on [-3, 3]².
function linear_fixture(γ)
    sd = SplineDistribution(1, 2, 4, 2, (-3.0, 3.0), 0, Free())
    Random.seed!(0x51DEA1)
    pd = ParticleDistribution(1, 2, 200)
    pd.particles.v .= randn(2, 200) ./ 2
    pd.particles.w[1, :] .= 1 / 200
    projection(pd.particles.v, pd, sd)
    return sd, Landau(pd, CollisionEntropy(sd); γ)
end

@testset "𝕃 for each γ" begin
    for γ in (-5.5, -3, 0), fixture in (quadratic_fixture, linear_fixture)

        sd, landau = fixture(γ)
        M = length(sd)
        L = VM.compute_L!(zeros(M, M), sd, landau)
        scale = maximum(abs, L)
        @test scale > 0
        @test maximum(abs, L - L') ≤ 1e-10 * scale
        @test maximum(abs, L * ones(M)) ≤ 1e-10 * scale
        @test minimum(eigvals(Symmetric(L))) ≥ -1e-12 * scale
        if fixture === linear_fixture
            Lslow = landau_double_sum(sd, γ)
            @test maximum(abs, L - Lslow) < 1e-10 * maximum(abs, Lslow)
        end
    end
    # the projection of the quadratic fixture changes sign at a node
    sd, _ = quadratic_fixture(-3)
    X = quadrature_nodes(sd.quadrature)
    @test minimum(sd.spline((a, b)) for a in X[1], b in X[2]) < 0
end

@testset "the coincident value does not matter" begin
    for γ in (-3, 0)
        sd, landau = linear_fixture(γ)
        M = length(sd)
        L = VM.compute_L!(zeros(M, M), sd, landau)
        scale = maximum(abs, L)
        # the coincident pairs are a = b: the points of one grid are distinct
        zero_at(pts, a, b) = landau_kernel(pts[a] - pts[b], γ)
        seven_at(pts, a, b) = landau_kernel(pts[a] - pts[b], γ, 7.0 * I(2))
        L0 = landau_expanded(sd, zero_at, zero_at)
        L7 = landau_expanded(sd, seven_at, seven_at)
        @test maximum(abs, L0 - L7) ≤ 1e-12 * scale
        @test maximum(abs, L0 - L) ≤ 1e-10 * scale
        @test maximum(abs, L7 - L) ≤ 1e-10 * scale
        # the control: the value 7 I in the kernel sums alone changes 𝕃, so the two sums cancel
        # the coincident terms only together
        @test maximum(abs, landau_expanded(sd, seven_at, zero_at) - L) > 1e-3 * scale
    end
end

# The linear fixture in the element type `T`: 200 normal particles of a `StableRNG`, scaled by
# 1/2, projected on 4 knots of order 2 on [-3, 3]², so Q = 36, below one row block.
function linear_fixture(::Type{T}, γ) where {T}
    sd = SplineDistribution(1, 2, 4, 2, (T(-3), T(3)), 0, Free())
    rng = StableRNG(Int(0x51DEA1))
    N = 200
    vars = (x = 1:1, v = 2:3, z = 1:3, w = 4:4)
    pd = ParticleDistribution(1, 2, ParticleList(zeros(T, 4, N); variables = vars))
    for α in 1:N, c in 1:2

        pd.particles.v[c, α] = randn(rng) / 2
    end
    pd.particles.w[1, :] .= one(T) / N
    projection(pd.particles.v, pd, sd)
    return sd, Landau(pd, CollisionEntropy(sd); γ)
end

# The cubic fixture of `landau_setup` with its projection: Q = 1600, so the last row block of
# `compute_L!` holds 1600 - 6 · 256 = 64 rows.
function cubic_fixture(::Type{T}, γ) where {T}
    landau, pdist = landau_setup(T, 16; γ)
    sd = landau.cache[T].sdist
    projection(pdist.particles.v, pdist, sd)
    return sd, landau
end

# 𝕃 by the formula of the *Method* section of `compute_L!`, dense and in `Float64`, from the
# cache's grid `pts`, weights `s` and tables `D`, and the sum of the absolute values of its terms.
function landau_dense(cache, γ)
    pts = [Float64.(p) for p in cache.pts]
    s = Float64.(cache.s)
    D = map(d -> Matrix{Float64}(d), cache.D)
    Q = length(pts)
    U = [VM.kernel(pts[a], pts[b], γ) for a in 1:Q, b in 1:Q]
    L = zeros(size(D[1], 1), size(D[1], 1))
    Labs = zero(L)
    for c in 1:2, d in 1:2

        Ucd = [U[a, b][c, d] for a in 1:Q, b in 1:Q]
        L .+= D[c] * Diagonal(s .* (Ucd * s)) * D[d]' -
              (D[c] * Diagonal(s)) * Ucd * (D[d] * Diagonal(s))'
        Labs .+= abs.(D[c]) * Diagonal(s .* (abs.(Ucd) * s)) * abs.(D[d])' +
                 (abs.(D[c]) * Diagonal(s)) * abs.(Ucd) * (abs.(D[d]) * Diagonal(s))'
    end
    return L, Labs
end

@testset "compute_L!: the kernel sums and 𝕃 of one sweep, $T, $(nameof(fixture)), γ = $γ" for T in (Float32, Float64),
    fixture in (linear_fixture, cubic_fixture), γ in (-3, 0)

    sd, landau = fixture(T, γ)
    cache = landau.cache[T]
    M = length(sd)
    Q = length(cache.s)
    @test Q == (fixture === linear_fixture ? 36 : 1600)
    L = VM.compute_L!(zeros(T, M, M), sd, landau)
    @test eltype(L) === T

    # A^{cd}_a = Σ_b s_b U^{cd}_ab, summed over b in increasing order in T: bitwise
    pts, s = cache.pts, cache.s
    for (A, (c, d)) in ((cache.A11, (1, 1)), (cache.A12, (1, 2)), (cache.A22, (2, 2)))
        Aref = similar(A)
        for a in 1:Q
            t = zero(T)
            for b in 1:Q
                t += s[b] * VM.kernel(pts[a], pts[b], landau)[c, d]
            end
            Aref[a] = t
        end
        @test A == Aref
    end

    # 𝕃 against the dense reference, entry by entry, to 8 Q eps(T) times the sum of the
    # absolute values of the terms
    Lref, Labs = landau_dense(cache, γ)
    @test all(abs.(Float64.(L) .- Lref) .≤ 8 * Q * eps(T) .* Labs)
    @test maximum(abs, Lref) > 0
end
