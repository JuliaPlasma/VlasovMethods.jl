import GeometricSolvers
using LinearAlgebra
using Logging: NullLogger, with_logger
using OffsetArrays: OffsetArray
using SimpleSplines: BSplineBasis, Dirichlet, Free, Periodic, SplineQuadrature,
                     TensorProductBasis, TensorProductQuadrature, UniformMesh,
                     basis_values, mass_matrix, nbasis, quadrature_nodes,
                     quadrature_weights, quadratures
using StableRNGs
using StaticArrays: SMatrix, SVector
using Test
using VlasovMethods

const VM = VlasovMethods

include("../helpers/allocation_barriers.jl")

# ------------------------------------------------------------------------------
# Independent quadrature & reference helpers
# ------------------------------------------------------------------------------

function _make_sdist_1d(::Type{T}, ncells::Int, a::Real, b::Real, p::Int;
        bc = Free()) where {T}
    basis = BSplineBasis(UniformMesh(ncells, T(a) .. T(b)), p, bc)
    q = SplineQuadrature(basis)
    return SplineDistribution(1, 1, basis, q, zeros(T, nbasis(basis)))
end

function _make_sdist_2d(::Type{T}, n1::Int, n2::Int, a::Real, b::Real, p::Int;
        bc = Free()) where {T}
    ax1 = BSplineBasis(UniformMesh(n1, T(a) .. T(b)), p, bc)
    ax2 = BSplineBasis(UniformMesh(n2, T(a) .. T(b)), p, bc)
    B = TensorProductBasis((ax1, ax2))
    q = TensorProductQuadrature(B)
    return SplineDistribution(1, 2, B, q, zeros(T, size(B)...))
end

function _quad_tables(sdist::SplineDistribution{T, <:Any, 1}) where {T}
    q = sdist.quadrature
    x = T.(quadrature_nodes(q))
    w = T.(quadrature_weights(q))
    Φ = SparseMatrixCSC_T(T, basis_values(q, 0))
    D1 = SparseMatrixCSC_T(T, basis_values(q, 1))
    pts = [SVector{1, T}(xi) for xi in x]
    Mmat = Matrix{T}(mass_matrix(q))
    return (; pts, w, Φ, D = (D1,), Mmat)
end

function _quad_tables(sdist::SplineDistribution{T, <:Any, 2}) where {T}
    q = sdist.quadrature
    q1, q2 = quadratures(q)
    X1, X2 = T.(quadrature_nodes(q1)), T.(quadrature_nodes(q2))
    W1, W2 = T.(quadrature_weights(q1)), T.(quadrature_weights(q2))
    Φ1, dΦ1 = SparseMatrixCSC_T(T, basis_values(q1, 0)),
    SparseMatrixCSC_T(T, basis_values(q1, 1))
    Φ2, dΦ2 = SparseMatrixCSC_T(T, basis_values(q2, 0)),
    SparseMatrixCSC_T(T, basis_values(q2, 1))
    Φ = kron(Φ2, Φ1)
    D1 = kron(Φ2, dΦ1)
    D2 = kron(dΦ2, Φ1)
    Q = length(X1) * length(X2)
    pts = Vector{SVector{2, T}}(undef, Q)
    w = Vector{T}(undef, Q)
    r = 0
    for j in eachindex(X2), i in eachindex(X1)

        r += 1
        pts[r] = SVector{2, T}(X1[i], X2[j])
        w[r] = W1[i] * W2[j]
    end
    Mmat = kron(Matrix{T}(mass_matrix(q2)), Matrix{T}(mass_matrix(q1)))
    return (; pts, w, Φ, D = (D1, D2), Mmat)
end

SparseMatrixCSC_T(::Type{T}, A) where {T} = T.(A)

function _project_l2!(sdist::SplineDistribution{T, <:Any, 1}, f) where {T}
    qt = _quad_tables(sdist)
    rhs = qt.Φ * [qt.w[a] * T(f(qt.pts[a][1])) for a in eachindex(qt.pts)]
    sdist.coefficients .= qt.Mmat \ rhs
    return sdist
end

function _project_l2!(sdist::SplineDistribution{T, <:Any, 2}, f) where {T}
    qt = _quad_tables(sdist)
    rhs = qt.Φ * [qt.w[a] * T(f(qt.pts[a])) for a in eachindex(qt.pts)]
    sdist.coefficients .= reshape(qt.Mmat \ rhs, size(sdist))
    return sdist
end

function _poly_coords(qt, ::Type{T}) where {T}
    d = length(qt.pts[1])
    c0 = qt.Mmat \ (qt.Φ * qt.w)
    c1 = ntuple(c -> qt.Mmat \ (qt.Φ * [qt.w[a] * qt.pts[a][c] for a in eachindex(qt.w)]), d)
    c2 = qt.Mmat \ (qt.Φ * [qt.w[a] * sum(abs2, qt.pts[a]) for a in eachindex(qt.w)])
    return (; c0 = T.(c0), c1 = map(v -> T.(v), c1), c2 = T.(c2))
end

function _spline_moments(qt, f̂::AbstractArray{T}) where {T}
    d = length(qt.pts[1])
    fv = vec(transpose(qt.Φ) * vec(f̂))
    mass = dot(qt.w, fv)
    P = ntuple(c -> sum(qt.w[a] * qt.pts[a][c] * fv[a] for a in eachindex(fv)), d)
    E = T(0.5) * sum(qt.w[a] * sum(abs2, qt.pts[a]) * fv[a] for a in eachindex(fv))
    return (; mass, P, E)
end

function _spline_entropy_ref(qt, f̂::AbstractArray{T}) where {T}
    fv = vec(transpose(qt.Φ) * vec(f̂))
    s = zero(T)
    for a in eachindex(fv)
        fa = fv[a]
        s += qt.w[a] * fa * log(abs(fa))
    end
    return s
end

# Independent direct O(Q²) double-sum reference for the covariant d-dimensional Dougherty
# collision matrix L_D(f̂), computed in Float64 and returned in T for clean reference accuracy.
function _ref_lb_double_sum(qt, f̂::AbstractArray{T}; mobility = abs) where {T}
    d = length(qt.pts[1])
    fv = vec(transpose(Float64.(qt.Φ)) * Float64.(vec(f̂)))
    w64 = Float64.(qt.w)
    s = [w64[a] * mobility(fv[a]) for a in eachindex(fv)]
    n_μ = sum(s)
    u_μ = ntuple(c -> sum(s[a] * Float64(qt.pts[a][c]) for a in eachindex(s)) / n_μ, d)
    θ_μ = sum(s[a] * sum((Float64(qt.pts[a][c]) - u_μ[c])^2 for c in 1:d)
    for a in eachindex(s)) / (d * n_μ)

    M = size(qt.Φ, 1)
    Q = length(s)
    Dmat = ntuple(c -> Matrix{Float64}(qt.D[c]), d)
    L1 = zeros(Float64, M, M)
    vvec = zeros(Float64, M)
    diff_c = zeros(Float64, M)
    for b in 1:Q, a in 1:Q

        sab = s[a] * s[b]
        for c in 1:d
            Dc = Dmat[c]
            uab_c = Float64(qt.pts[a][c]) - Float64(qt.pts[b][c])
            @inbounds for i in 1:M
                diff_c[i] = Dc[i, a] - Dc[i, b]
            end
            BLAS.ger!(0.5 * θ_μ * sab, diff_c, diff_c, L1)
            @inbounds for i in 1:M
                vvec[i] += sab * uab_c * diff_c[i]
            end
        end
    end
    L = L1 .- (1.0 / (4.0 * d * n_μ^2)) .* (vvec * transpose(vvec))
    return T.(L), T(n_μ), T(θ_μ)
end

function _bimodal_1d(v)
    return 0.7 * exp(-(v + 0.5)^2 / (2 * 0.4^2)) / sqrt(2π * 0.4^2) +
           0.3 * exp(-(v - 2.0)^2 / (2 * 0.8^2)) / sqrt(2π * 0.8^2) + 0.01
end

function _shifted_rot_bimax(v; u0 = SVector(0.35, -0.25), ϕ = π / 5,
        σ1² = 0.5, σ2² = 0.3, floor = 0.0)
    cϕ, sϕ = cos(ϕ), sin(ϕ)
    dx = v[1] - u0[1]
    dy = v[2] - u0[2]
    c1 = cϕ * dx + sϕ * dy
    c2 = -sϕ * dx + cϕ * dy
    return exp(-0.5 * (c1^2 / σ1² + c2^2 / σ2²)) / (2π * sqrt(σ1² * σ2²)) + floor
end

# ------------------------------------------------------------------------------
# 1. Pure B-spline MetriplecticLenardBernstein (1D and 2D, Float32 & Float64)
# ------------------------------------------------------------------------------

@testset "1D and 2D spline MetriplecticLenardBernstein brackets" begin
    for T in (Float32, Float64)
        tol = 64 * eps(T)
        rng = StableRNG(20261214)

        @testset "1D clamped bases ($T, p = $p)" for p in (2, 3)
            sdist = _make_sdist_1d(T, 8, -6, 6, p)
            _project_l2!(sdist, _bimodal_1d)
            qt = _quad_tables(sdist)
            pc = _poly_coords(qt, T)
            f̂ = copy(sdist.coefficients)
            x = T.(randn(rng, length(f̂)))
            ν = T(0.7)

            mlb_D = MetriplecticLenardBernstein(sdist, CollisionEntropy(sdist);
                ν = ν, bracket = DoughertyBracket())
            mlb_J = MetriplecticLenardBernstein(sdist, CollisionEntropy(sdist);
                ν = ν, bracket = JeyakumarBracket())

            L_ref, n_μ, θ_μ = _ref_lb_double_sum(qt, f̂)
            L_D = Matrix{T}(undef, length(f̂), length(f̂))
            L_J = Matrix{T}(undef, length(f̂), length(f̂))
            VM.assemble_bracket_matrix!(L_D, f̂, mlb_D)
            VM.assemble_bracket_matrix!(L_J, f̂, mlb_J)

            @test eltype(L_D) === T
            @test eltype(L_J) === T
            @test norm(L_D - L_ref) ≤ tol * norm(L_ref)
            @test norm(L_D - transpose(L_D)) ≤ tol * norm(L_D)
            ev = eigvals(Symmetric(Float64.(L_D)))
            @test minimum(ev) ≥ -Float64(tol) * maximum(ev)
            @test count(e -> abs(e) ≤ 10 * Float64(tol) * maximum(ev), ev) == 3

            # Factored O(Q) apply_bracket! matches direct double-sum reference
            y_D = similar(x)
            y_J = similar(x)
            VM.apply_bracket!(y_D, f̂, x, mlb_D)
            VM.apply_bracket!(y_J, f̂, x, mlb_J)
            @test eltype(y_D) === T
            @test eltype(y_J) === T
            y_ref = L_ref * x
            @test norm(y_D - y_ref) ≤ tol * norm(y_ref)
            @test norm(y_D - L_D * x) ≤ tol * norm(y_ref)

            # Jeyakumar scales Dougherty by n_μ / θ_μ
            scale_J = n_μ / θ_μ
            @test norm(L_J - scale_J .* L_D) ≤ tol * norm(L_J)
            @test norm(y_J - scale_J .* y_D) ≤ tol * norm(y_J)

            # Exact nullspace for {1, v, v^2}
            nL = norm(L_D)
            for cvec in (pc.c0, pc.c1[1], pc.c2)
                @test norm(L_D * cvec) ≤ tol * nL * norm(cvec)
                yc = similar(cvec)
                VM.apply_bracket!(yc, f̂, cvec, mlb_D)
                @test norm(yc) ≤ tol * nL * norm(cvec)
            end

            # Entropy value, gradient, and collisional vector field
            S_val = VM.entropy_value(f̂, mlb_D)
            @test S_val isa T
            @test isapprox(S_val, _spline_entropy_ref(qt, f̂); rtol = tol)

            ∇S = similar(f̂)
            VM.entropy_gradient!(∇S, f̂, mlb_D)
            @test eltype(∇S) === T
            ḟ_D = similar(f̂)
            ḟ_J = similar(f̂)
            VM.collisional_vectorfield!(ḟ_D, f̂, mlb_D)
            VM.collisional_vectorfield!(ḟ_J, f̂, mlb_J)
            @test eltype(ḟ_D) === T
            @test eltype(ḟ_J) === T

            J_ref = qt.Mmat \ ∇S
            ḟ_D_ref = -(ν / n_μ) .* (qt.Mmat \ (L_ref * J_ref))
            @test norm(ḟ_D - ḟ_D_ref) ≤ 2 * tol * norm(ḟ_D_ref)
            @test norm(ḟ_J - scale_J .* ḟ_D) ≤ 2 * tol * norm(ḟ_J)

            # Semi-discrete conservation and H-theorem
            nMf = norm(qt.Mmat * ḟ_D)
            @test abs(dot(pc.c0, qt.Mmat * ḟ_D)) ≤ 2 * tol * nMf * norm(pc.c0)
            @test abs(dot(pc.c1[1], qt.Mmat * ḟ_D)) ≤ 2 * tol * nMf * norm(pc.c1[1])
            @test abs(dot(pc.c2, qt.Mmat * ḟ_D)) ≤ 2 * tol * nMf * norm(pc.c2)
            @test dot(∇S, ḟ_D) < zero(T)

            # Sign-changing f̂: mobility = abs keeps PSD and exact conservation
            f̂_sign = copy(f̂)
            f̂_sign[1] = T(-0.02)
            f̂_sign[end] = T(-0.02)
            L_sign = similar(L_D)
            VM.assemble_bracket_matrix!(L_sign, f̂_sign, mlb_D)
            ev_s = eigvals(Symmetric(Float64.(L_sign)))
            @test minimum(ev_s) ≥ -Float64(tol) * maximum(ev_s)
            nLs = norm(L_sign)
            for cvec in (pc.c0, pc.c1[1], pc.c2)
                @test norm(L_sign * cvec) ≤ tol * nLs * norm(cvec)
            end
            ḟ_sign = similar(f̂_sign)
            VM.collisional_vectorfield!(ḟ_sign, f̂_sign, mlb_D)
            nMfs = norm(qt.Mmat * ḟ_sign)
            @test abs(dot(pc.c0, qt.Mmat * ḟ_sign)) ≤ 4 * tol * nMfs * norm(pc.c0)
            @test abs(dot(pc.c1[1], qt.Mmat * ḟ_sign)) ≤ 4 * tol * nMfs * norm(pc.c1[1])
            @test abs(dot(pc.c2, qt.Mmat * ḟ_sign)) ≤ 4 * tol * nMfs * norm(pc.c2)

            # Control: signed mobility = identity loses PSD on sign-changing f̂
            mlb_id = MetriplecticLenardBernstein(sdist, CollisionEntropy(sdist);
                ν = ν, bracket = DoughertyBracket(), mobility = identity)
            L_id = similar(L_D)
            VM.assemble_bracket_matrix!(L_id, f̂_sign, mlb_id)
            @test minimum(eigvals(Symmetric(Float64.(L_id)))) < -1e-4

            # Scale safety on 10^±8
            for k in (-8, -4, 4, 8)
                sc = T(10)^k
                f̂_sc = sc .* f̂
                y_sc = similar(x)
                VM.apply_bracket!(y_sc, f̂_sc, x, mlb_D)
                @test all(isfinite, y_sc)
                @test norm(y_sc - (sc * sc) .* y_D) ≤ 2 * tol * norm((sc * sc) .* y_D)
                ḟ_sc = similar(f̂)
                VM.collisional_vectorfield!(ḟ_sc, f̂_sc, mlb_D)
                @test all(isfinite, ḟ_sc)
                # log|s f| = log s + log|f|, and constants lie in ker(L_D), so ḟ scales as s
                @test norm(ḟ_sc - sc .* ḟ_D) ≤ 4 * tol * norm(sc .* ḟ_D)
            end

            # Subnormal positive densities stay finite without inv(n_μ) overflow
            if p == 2
                for sc in (T(0.01) * floatmin(T), nextfloat(zero(T)) * T(10))
                    f̂_sub = sc .* f̂
                    y_sub = similar(x)
                    VM.apply_bracket!(y_sub, f̂_sub, x, mlb_D)
                    @test all(isfinite, y_sub)
                    f̂_uni = fill(sc, size(sdist))
                    ḟ_sub = similar(f̂)
                    VM.apply_bracket!(y_sub, f̂_uni, x, mlb_D)
                    VM.collisional_vectorfield!(ḟ_sub, f̂_uni, mlb_D)
                    @test all(isfinite, y_sub)
                    @test all(isfinite, ḟ_sub)
                end
            end

            # Zero-allocation invariant (skipped where a run forces --check-bounds=yes)
            if p == 2 && Base.JLOptions().check_bounds != 1
                @test _alloc_energy(collect, x) > 0
                @test _alloc4(VM.apply_bracket!, y_D, f̂, x, mlb_D) == 0
                @test _alloc_efield(VM.entropy_gradient!, ∇S, f̂, mlb_D) == 0
                @test _alloc_energy(a -> VM.entropy_value(a, mlb_D), f̂) == 0
                @test _alloc_efield(VM.collisional_vectorfield!, ḟ_D, f̂, mlb_D) == 0
                f̂1 = f̂ .+ T(0.01) .* x
                @test _alloc5(
                    VM.discrete_gradient!, ∇S, f̂, f̂1, mlb_D, GonzalezGradient()) == 0
                @test _alloc5(VM.discrete_gradient!, ∇S, f̂, f̂1, mlb_D, AVFGradient(5)) == 0
            end
        end

        @testset "Large-drift compensated spread ($T)" begin
            # Narrow shifted domain where first-pass mean rounding error δu_μ inflates
            # uncompensated θ_μ = ∑ s_a (pa - u_μ)² well beyond 48 * eps(T) * θ_ref in Float32.
            u_shift = T === Float32 ? T(200) : T(2e6)
            half_w = T(0.2)
            sdist_sh = _make_sdist_1d(T, 256, u_shift - half_w, u_shift + half_w, 2)
            qt_sh = _quad_tables(sdist_sh)
            pc_sh = _poly_coords(qt_sh, T)
            # Skewed bimodal weights maximize left-to-right first-pass mean rounding error δu_μ
            f_sh(v) = begin
                ξ = (Float64(v) - Float64(u_shift)) / Float64(half_w)
                0.9 * exp(-((ξ + 0.7) / 0.15)^2) + 0.1 * exp(-((ξ - 0.7) / 0.15)^2) + 0.01
            end
            _project_l2!(sdist_sh, f_sh)
            mlb_sh = MetriplecticLenardBernstein(sdist_sh, CollisionEntropy(sdist_sh))
            cache_sh = mlb_sh.cache[T]
            _, θ_sh = VM._spline_mlb_moments!(cache_sh, sdist_sh.coefficients)
            # High-precision reference for θ_μ from the exact same quadrature nodes & weights
            s_ref = BigFloat.(cache_sh.w) .*
                    abs.(BigFloat.(transpose(cache_sh.Φ) * sdist_sh.coefficients))
            s_ref ./= sum(s_ref)
            u_ref = sum(s_ref[a] * BigFloat(cache_sh.pts[a][1]) for a in eachindex(s_ref))
            θ_ref = sum(
                s_ref[a] * (BigFloat(cache_sh.pts[a][1]) - u_ref)^2
            for a in eachindex(s_ref))
            @test abs(BigFloat(θ_sh) - θ_ref) ≤ 48 * BigFloat(eps(T)) * abs(θ_ref)
            # Verify energy nullspace residual on the shifted mesh
            y_c2 = similar(pc_sh.c2)
            VM.apply_bracket!(y_c2, sdist_sh.coefficients, pc_sh.c2, mlb_sh)
            y_test = similar(pc_sh.c2)
            VM.apply_bracket!(
                y_test, sdist_sh.coefficients, fill(one(T), size(sdist_sh)), mlb_sh)
            @test norm(y_test) ≤ tol * norm(sdist_sh.coefficients)
            @test all(isfinite, y_c2)
        end

        @testset "2D clamped bases ($T, p = $p)" for p in (2, 3)
            nc = p == 2 ? 3 : 2
            sdist = _make_sdist_2d(T, nc, nc, -3.5, 3.5, p)
            _project_l2!(sdist,
                v -> _shifted_rot_bimax(v; u0 = SVector(0.4, -0.3),
                    ϕ = π / 5, σ1² = 0.6, σ2² = 0.25, floor = 0.01))
            qt = _quad_tables(sdist)
            pc = _poly_coords(qt, T)
            f̂_mat = copy(sdist.coefficients)
            f̂_vec = vec(f̂_mat)
            M = length(f̂_vec)
            x_vec = T.(randn(rng, M))
            x_mat = reshape(copy(x_vec), size(f̂_mat))
            ν = T(0.7)

            mlb_D = MetriplecticLenardBernstein(sdist, CollisionEntropy(sdist);
                ν = ν, bracket = DoughertyBracket())
            mlb_J = MetriplecticLenardBernstein(sdist, CollisionEntropy(sdist);
                ν = ν, bracket = JeyakumarBracket())

            L_ref, n_μ, θ_μ = _ref_lb_double_sum(qt, f̂_mat)
            L_D = Matrix{T}(undef, M, M)
            L_J = Matrix{T}(undef, M, M)
            VM.assemble_bracket_matrix!(L_D, f̂_mat, mlb_D)
            VM.assemble_bracket_matrix!(L_J, f̂_vec, mlb_J)

            @test eltype(L_D) === T
            @test norm(L_D - L_ref) ≤ tol * norm(L_ref)
            @test norm(L_D - transpose(L_D)) ≤ tol * norm(L_D)
            ev = eigvals(Symmetric(Float64.(L_D)))
            @test minimum(ev) ≥ -Float64(tol) * maximum(ev)
            @test count(e -> abs(e) ≤ 10 * Float64(tol) * maximum(ev), ev) == 4

            # apply_bracket! works on both Matrix and flat Vector shapes
            y_vec = similar(x_vec)
            y_mat = similar(x_mat)
            VM.apply_bracket!(y_vec, f̂_vec, x_vec, mlb_D)
            VM.apply_bracket!(y_mat, f̂_mat, x_mat, mlb_D)
            y_ref = L_ref * x_vec
            @test eltype(y_vec) === T && eltype(y_mat) === T
            @test norm(y_vec - y_ref) ≤ tol * norm(y_ref)
            @test norm(vec(y_mat) - y_ref) ≤ tol * norm(y_ref)

            # Jeyakumar scaling
            scale_J = n_μ / θ_μ
            y_J = similar(x_mat)
            VM.apply_bracket!(y_J, f̂_mat, x_mat, mlb_J)
            @test norm(L_J - scale_J .* L_D) ≤ tol * norm(L_J)
            @test norm(vec(y_J) - scale_J .* vec(y_mat)) ≤ tol * norm(vec(y_J))

            # Exact 2D nullspace for {1, v1, v2, |v|^2}
            nL = norm(L_D)
            for cvec in (pc.c0, pc.c1[1], pc.c1[2], pc.c2)
                @test norm(L_D * cvec) ≤ tol * nL * norm(cvec)
                yc = similar(cvec)
                VM.apply_bracket!(yc, f̂_mat, cvec, mlb_D)
                @test norm(yc) ≤ tol * nL * norm(cvec)
            end

            # Sign-changing 2D f̂ with mobility = abs keeps PSD and exact conservation
            f̂_sign = copy(f̂_mat)
            f̂_sign[1, 1] = T(-0.1)
            f̂_sign[end, end] = T(-0.08)
            L_sign = similar(L_D)
            VM.assemble_bracket_matrix!(L_sign, f̂_sign, mlb_D)
            ev_s = eigvals(Symmetric(Float64.(L_sign)))
            @test minimum(ev_s) ≥ -Float64(tol) * maximum(ev_s)
            nLs = norm(L_sign)
            for cvec in (pc.c0, pc.c1[1], pc.c1[2], pc.c2)
                @test norm(L_sign * cvec) ≤ tol * nLs * norm(cvec)
            end

            # Collisional vector field in 2D (Matrix and flat Vector shapes)
            ḟ_D = similar(f̂_mat)
            ḟ_J = similar(f̂_mat)
            ḟ_D_vec = similar(f̂_vec)
            VM.collisional_vectorfield!(ḟ_D, f̂_mat, mlb_D)
            VM.collisional_vectorfield!(ḟ_J, f̂_mat, mlb_J)
            VM.collisional_vectorfield!(ḟ_D_vec, f̂_vec, mlb_D)
            @test eltype(ḟ_D) === T && eltype(ḟ_J) === T && eltype(ḟ_D_vec) === T
            @test norm(ḟ_D_vec - vec(ḟ_D)) ≤ tol * norm(vec(ḟ_D))
            @test norm(vec(ḟ_J) - scale_J .* vec(ḟ_D)) ≤ 2 * tol * norm(vec(ḟ_J))
            nMf = norm(qt.Mmat * vec(ḟ_D))
            for cvec in (pc.c0, pc.c1[1], pc.c1[2], pc.c2)
                @test abs(dot(cvec, qt.Mmat * vec(ḟ_D))) ≤ 4 * tol * nMf * norm(cvec)
            end

            # Zero-allocation check (skipped where a run forces --check-bounds=yes)
            if p == 2 && Base.JLOptions().check_bounds != 1
                ∇S_mat = similar(f̂_mat)
                @test _alloc4(VM.apply_bracket!, y_mat, f̂_mat, x_mat, mlb_D) == 0
                @test _alloc_efield(VM.entropy_gradient!, ∇S_mat, f̂_mat, mlb_D) == 0
                @test _alloc_energy(a -> VM.entropy_value(a, mlb_D), f̂_mat) == 0
                @test _alloc_efield(VM.collisional_vectorfield!, ḟ_D, f̂_mat, mlb_D) == 0
                @test _alloc_efield(VM.collisional_vectorfield!, ḟ_D_vec, f̂_vec, mlb_D) == 0
            end
        end

        @testset "Non-conserving bases warn and break nullspace ($T)" begin
            # Linear clamped basis (p = 1, Free()) has polynomial_reproduction == 1 < 2 and warns
            sdist_lin = _make_sdist_1d(T, 8, -6, 6, 1; bc = Free())
            @test_logs (:warn, r"polynomials only up to degree 1") MetriplecticLenardBernstein(
                sdist_lin, CollisionEntropy(sdist_lin))

            for bc in (Periodic(), Dirichlet())
                sdist_bad = _make_sdist_1d(T, 8, -6, 6, 3; bc = bc)
                _project_l2!(sdist_bad, _bimodal_1d)
                qt_bad = _quad_tables(sdist_bad)
                pc_bad = _poly_coords(qt_bad, T)
                mlb_bad = @test_logs (:warn, r"polynomials only up to degree") MetriplecticLenardBernstein(
                    sdist_bad, CollisionEntropy(sdist_bad))
                L_bad = Matrix{T}(undef, length(sdist_bad), length(sdist_bad))
                VM.assemble_bracket_matrix!(L_bad, sdist_bad.coefficients, mlb_bad)
                nL = norm(L_bad)
                @test norm(L_bad * pc_bad.c1[1]) > T(1e-3) * nL * norm(pc_bad.c1[1])
                @test norm(L_bad * pc_bad.c2) > T(1e-3) * nL * norm(pc_bad.c2)
            end
        end
    end
end

# ------------------------------------------------------------------------------
# 2. Pure B-spline 2D Landau (dense vs sparsified & Maxwell-molecule rate)
# ------------------------------------------------------------------------------

@testset "2D spline Landau dense, sparsified, and Maxwell-molecule rate" begin
    for T in (Float32, Float64)
        tol = 128 * eps(T)
        rng = StableRNG(20261215)

        sdist = _make_sdist_2d(T, 4, 4, -3.5, 3.5, 2)
        _project_l2!(sdist, v -> _shifted_rot_bimax(v; floor = 0.01))
        qt = _quad_tables(sdist)
        pc = _poly_coords(qt, T)
        f̂_mat = copy(sdist.coefficients)
        f̂_vec = vec(f̂_mat)
        M = length(f̂_vec)
        x_vec = T.(randn(rng, M))
        x_mat = reshape(copy(x_vec), size(f̂_mat))
        ν = T(0.7)

        @testset "γ = $γ ($T)" for γ in (0, -3)
            m_dense = Landau(sdist, CollisionEntropy(sdist);
                γ = γ, ν = ν, formulation = :dense)
            m_sparse = Landau(sdist, CollisionEntropy(sdist);
                γ = γ, ν = ν, formulation = :sparsified)

            L_dense = Matrix{T}(undef, M, M)
            L_sparse = Matrix{T}(undef, M, M)
            VM.assemble_bracket_matrix!(L_dense, f̂_mat, m_dense)
            VM.assemble_bracket_matrix!(L_sparse, f̂_mat, m_sparse)
            @test eltype(L_dense) === T
            @test norm(L_dense - L_sparse) ≤ tol * norm(L_dense)
            @test norm(L_dense - transpose(L_dense)) ≤ tol * norm(L_dense)
            ev = eigvals(Symmetric(Float64.(L_dense)))
            @test minimum(ev) ≥ -Float64(tol) * maximum(ev)

            # :sparsified matches :dense
            y_dense = similar(x_mat)
            y_sparse = similar(x_mat)
            y_sparse_vec = similar(x_vec)
            VM.apply_bracket!(y_dense, f̂_mat, x_mat, m_dense)
            VM.apply_bracket!(y_sparse, f̂_mat, x_mat, m_sparse)
            VM.apply_bracket!(y_sparse_vec, f̂_vec, x_vec, m_sparse)
            @test eltype(y_dense) === T && eltype(y_sparse) === T
            @test norm(vec(y_sparse) - vec(y_dense)) ≤ tol * norm(vec(y_dense))
            @test norm(y_sparse_vec - L_dense * x_vec) ≤ tol * norm(vec(y_dense))

            # Nullspace for {1, v1, v2, |v|^2} in both :dense and :sparsified
            nL = norm(L_dense)
            for cvec in (pc.c0, pc.c1[1], pc.c1[2], pc.c2)
                @test norm(L_dense * cvec) ≤ tol * nL * norm(cvec)
                yd = similar(cvec)
                ys = similar(cvec)
                VM.apply_bracket!(yd, f̂_mat, cvec, m_dense)
                VM.apply_bracket!(ys, f̂_mat, cvec, m_sparse)
                @test norm(yd) ≤ tol * nL * norm(cvec)
                @test norm(ys) ≤ tol * nL * norm(cvec)
            end

            # collisional_vectorfield! agrees between :dense, :sparsified, and flat Vector shapes
            ḟ_dense = similar(f̂_mat)
            ḟ_sparse = similar(f̂_mat)
            ḟ_sparse_vec = similar(f̂_vec)
            VM.collisional_vectorfield!(ḟ_dense, f̂_mat, m_dense)
            VM.collisional_vectorfield!(ḟ_sparse, f̂_mat, m_sparse)
            VM.collisional_vectorfield!(ḟ_sparse_vec, f̂_vec, m_sparse)
            @test eltype(ḟ_dense) === T && eltype(ḟ_sparse) === T &&
                  eltype(ḟ_sparse_vec) === T
            @test norm(vec(ḟ_sparse) - vec(ḟ_dense)) ≤ tol * norm(vec(ḟ_dense))
            @test norm(ḟ_sparse_vec - vec(ḟ_sparse)) ≤ tol * norm(vec(ḟ_dense))
            ∇S = similar(f̂_mat)
            VM.entropy_gradient!(∇S, f̂_mat, m_sparse)
            @test dot(vec(∇S), vec(ḟ_sparse)) < zero(T)
            nMf = norm(qt.Mmat * vec(ḟ_sparse))
            for cvec in (pc.c0, pc.c1[1], pc.c1[2], pc.c2)
                @test abs(dot(cvec, qt.Mmat * vec(ḟ_sparse))) ≤ 4 * tol * nMf * norm(cvec)
            end

            # Sign-changing f̂: mobility = abs keeps PSD, mobility = identity loses PSD
            f̂_sign = copy(f̂_mat)
            f̂_sign[1, 1] = T(-0.1)
            f̂_sign[end, end] = T(-0.08)
            L_abs = similar(L_dense)
            VM.assemble_bracket_matrix!(L_abs, f̂_sign, m_dense)
            ev_abs = eigvals(Symmetric(Float64.(L_abs)))
            @test minimum(ev_abs) ≥ -Float64(tol) * maximum(ev_abs)

            m_id = Landau(sdist, CollisionEntropy(sdist);
                γ = γ, ν = ν, formulation = :dense, mobility = identity)
            L_id = similar(L_dense)
            VM.assemble_bracket_matrix!(L_id, f̂_sign, m_id)
            @test minimum(eigvals(Symmetric(Float64.(L_id)))) < -1e-4

            # Scale safety on 10^±8, extreme scales (1f±20 / 1e±100, 1e±160), and subnormals (γ = 0)
            if γ == 0
                for k in (-8, -4, 4, 8)
                    sc = T(10)^k
                    f̂_sc = sc .* f̂_mat
                    ys_sc = similar(x_mat)
                    VM.apply_bracket!(ys_sc, f̂_sc, x_mat, m_sparse)
                    @test all(isfinite, ys_sc)
                    @test norm(vec(ys_sc) - (sc * sc) .* vec(y_sparse)) ≤
                          2 * tol * norm((sc * sc) .* vec(y_sparse))
                end

                # Extreme scales where unscaled s_a * s_b overflows/underflows without ldexp
                extreme_pairs = T === Float32 ?
                                ((1.0f20, 1.0f-35, 1.0f5), (1.0f-20, 1.0f35, 1.0f-5)) :
                                ((1e100, 1e-200, 1.0), (1e-100, 1e200, 1.0),
                    (1e160, 1e-300, 1e20), (1e-160, 1e300, 1e-20))
                for (sc, xsc, out_sc) in extreme_pairs
                    f̂_ext = sc .* f̂_mat
                    x_ext = xsc .* x_mat
                    ys_ext = similar(x_mat)
                    yd_ext = similar(x_mat)
                    VM.apply_bracket!(ys_ext, f̂_ext, x_ext, m_sparse)
                    VM.apply_bracket!(yd_ext, f̂_ext, x_ext, m_dense)
                    @test all(isfinite, ys_ext)
                    @test all(isfinite, yd_ext)
                    @test norm(vec(ys_ext) - out_sc .* vec(y_sparse)) ≤
                          4 * tol * norm(out_sc .* vec(y_sparse))
                    @test norm(vec(yd_ext) - out_sc .* vec(y_dense)) ≤
                          4 * tol * norm(out_sc .* vec(y_dense))
                end

                # Subnormal positive densities stay finite without inv(s_scale) overflow
                for sc in (floatmin(T) / 4, nextfloat(zero(T)) * T(100),
                    T(0.1) * floatmin(T))
                    f̂_sub = sc .* f̂_mat
                    ys_sub = similar(x_mat)
                    yd_sub = similar(x_mat)
                    VM.apply_bracket!(ys_sub, f̂_sub, x_mat, m_sparse)
                    VM.apply_bracket!(yd_sub, f̂_sub, x_mat, m_dense)
                    @test all(isfinite, ys_sub)
                    @test all(isfinite, yd_sub)
                    f̂_uni = fill(sc, size(sdist))
                    VM.apply_bracket!(ys_sub, f̂_uni, x_mat, m_sparse)
                    VM.apply_bracket!(yd_sub, f̂_uni, x_mat, m_dense)
                    @test all(isfinite, ys_sub)
                    @test all(isfinite, yd_sub)
                    VM.collisional_vectorfield!(ys_sub, f̂_uni, m_sparse)
                    VM.collisional_vectorfield!(yd_sub, f̂_uni, m_dense)
                    @test all(isfinite, ys_sub)
                    @test all(isfinite, yd_sub)
                end

                # Normal floatmin(T) on a small domain [-0.05, 0.05]^2 where w_a * f_h is subnormal
                sdist_sm = _make_sdist_2d(T, 4, 4, T(-0.05), T(0.05), 2)
                sdist_sm.coefficients .= floatmin(T)
                m_sm = Landau(sdist_sm, CollisionEntropy(sdist_sm);
                    γ = 0, ν = one(T), formulation = :sparsified)
                out_sm = similar(sdist_sm.coefficients)
                VM.collisional_vectorfield!(out_sm, sdist_sm.coefficients, m_sm)
                @test all(isfinite, out_sm)
            end

            # Zero-allocation check (skipped where a run forces --check-bounds=yes)
            if γ == 0 && Base.JLOptions().check_bounds != 1
                @test _alloc4(VM.apply_bracket!, y_sparse, f̂_mat, x_mat, m_sparse) == 0
                @test _alloc4(VM.apply_bracket!, y_dense, f̂_mat, x_mat, m_dense) == 0
                @test _alloc_efield(
                    VM.collisional_vectorfield!, ḟ_sparse, f̂_mat, m_sparse) == 0
                @test _alloc_efield(
                    VM.collisional_vectorfield!, ḟ_sparse_vec, f̂_vec, m_sparse) == 0
                @test _alloc_efield(
                    VM.collisional_vectorfield!, ḟ_dense, f̂_mat, m_dense) == 0
                f̂1_mat = f̂_mat .+ T(0.01) .* x_mat
                @test _alloc5(
                    VM.discrete_gradient!, ∇S, f̂_mat, f̂1_mat, m_sparse, GonzalezGradient()) ==
                      0
                @test _alloc5(
                    VM.discrete_gradient!, ∇S, f̂_mat, f̂1_mat, m_sparse, AVFGradient(5)) == 0
            end
        end

        @testset "Periodic 2D Landau warns and breaks conservation ($T)" begin
            sdist_p = _make_sdist_2d(T, 3, 3, -3.5, 3.5, 2; bc = Periodic())
            _project_l2!(sdist_p, v -> _shifted_rot_bimax(v; floor = 0.01))
            qt_p = _quad_tables(sdist_p)
            pc_p = _poly_coords(qt_p, T)
            m_p = @test_logs (:warn, r"polynomials only up to degree") Landau(
                sdist_p, CollisionEntropy(sdist_p); γ = 0, formulation = :dense)
            L_p = Matrix{T}(undef, length(sdist_p), length(sdist_p))
            VM.assemble_bracket_matrix!(L_p, sdist_p.coefficients, m_p)
            nLp = norm(L_p)
            @test norm(L_p * pc_p.c1[1]) > T(1e-2) * nLp * norm(pc_p.c1[1])
            @test norm(L_p * pc_p.c2) > T(1e-2) * nLp * norm(pc_p.c2)
        end
    end

    @testset "Resolved 12×12 Maxwell-molecule isotropisation rate (Float64)" begin
        sdist = _make_sdist_2d(Float64, 12, 12, -3.5, 3.5, 2)
        _project_l2!(sdist,
            v -> _shifted_rot_bimax(v; u0 = SVector(0.35, -0.25),
                ϕ = π / 5, σ1² = 0.5, σ2² = 0.3, floor = 0.0))
        qt = _quad_tables(sdist)
        f̂ = copy(sdist.coefficients)

        for ν in (1.0, 0.7)
            model = Landau(sdist, CollisionEntropy(sdist);
                γ = 0, ν = ν, formulation = :sparsified)
            ḟ = similar(f̂)
            VM.collisional_vectorfield!(ḟ, f̂, model)

            fv = vec(transpose(qt.Φ) * vec(f̂))
            ḟv = vec(transpose(qt.Φ) * vec(ḟ))
            n_m = dot(qt.w, fv)
            u1 = sum(qt.w[a] * qt.pts[a][1] * fv[a] for a in eachindex(fv)) / n_m
            u2 = sum(qt.w[a] * qt.pts[a][2] * fv[a] for a in eachindex(fv)) / n_m
            T11 = sum(qt.w[a] * (qt.pts[a][1] - u1)^2 * fv[a] for a in eachindex(fv)) / n_m
            T22 = sum(qt.w[a] * (qt.pts[a][2] - u2)^2 * fv[a] for a in eachindex(fv)) / n_m
            T12 = sum(qt.w[a] * (qt.pts[a][1] - u1) * (qt.pts[a][2] - u2) * fv[a]
            for a in eachindex(fv)) / n_m
            dT11 = sum(qt.w[a] * (qt.pts[a][1] - u1)^2 * ḟv[a] for a in eachindex(fv)) / n_m
            dT22 = sum(qt.w[a] * (qt.pts[a][2] - u2)^2 * ḟv[a] for a in eachindex(fv)) / n_m
            dT12 = sum(qt.w[a] * (qt.pts[a][1] - u1) * (qt.pts[a][2] - u2) * ḟv[a]
            for a in eachindex(fv)) / n_m

            λ_diag = -(dT11 - dT22) / (T11 - T22)
            λ_off = -dT12 / T12
            λ_exact = 8.0 * ν * n_m
            # Anisotropy decays positively at 8 ν n (flipped sign would amplify)
            @test λ_diag > 0 && λ_off > 0
            @test abs(λ_diag - λ_exact) / λ_exact < 0.03
            @test abs(λ_off - λ_exact) / λ_exact < 0.03
            # Wrong-rate control (4 ν n) is rejected cleanly
            λ_wrong = 4.0 * ν * n_m
            @test abs(λ_diag - λ_wrong) / λ_wrong > 0.3
            @test abs(λ_off - λ_wrong) / λ_wrong > 0.3
        end
    end
end

# ------------------------------------------------------------------------------
# 3. Discrete-gradient stepping, conservation, H-theorem & Mehler benchmark
# ------------------------------------------------------------------------------

@testset "Spline discrete-gradient stepping, H-theorem, and Mehler benchmark" begin
    @testset "1D spline MetriplecticLenardBernstein multi-step (Float64) & single-step (Float32)" begin
        f_init(v) = 0.6 * exp(-(v + 1.2)^2 / (2 * 0.45^2)) / sqrt(2π * 0.45^2) +
                    0.4 * exp(-(v - 1.5)^2 / (2 * 0.55^2)) / sqrt(2π * 0.55^2) + 0.01

        for T in (Float64, Float32)
            abstol = T === Float64 ? 1e-12 : 1.0f-5
            drift_tol = T === Float64 ? 1e-12 : 1.0f-5
            h_tol = T === Float64 ? 1e-13 : 1.0f-5
            nsteps = T === Float64 ? 4 : 1

            for (grad_name, grad) in (("AVF-5", AVFGradient(5)),
                ("Gonzalez", GonzalezGradient()))
                for bracket in (DoughertyBracket(), JeyakumarBracket())
                    sdist = _make_sdist_1d(T, 16, -5, 5, 3)
                    _project_l2!(sdist, f_init)
                    qt = _quad_tables(sdist)
                    model = MetriplecticLenardBernstein(sdist, CollisionEntropy(sdist);
                        ν = T(0.8), bracket = bracket)

                    m0 = _spline_moments(qt, sdist.coefficients)
                    S_prev = VM.entropy_value(sdist.coefficients, model)
                    f0 = copy(sdist.coefficients)

                    dt = T(0.1)
                    integ = CollisionIntegrator(model, dt;
                        scheme = DiscreteGradientScheme(grad), abstol = abstol)
                    for step in 1:nsteps
                        res = step!(integ)
                        @test res.residual ≤ abstol
                        @test eltype(sdist.coefficients) === T
                        S_cur = VM.entropy_value(sdist.coefficients, model)
                        @test S_cur - S_prev ≤ h_tol
                        @test S_cur < S_prev
                        S_prev = S_cur
                        m_cur = _spline_moments(qt, sdist.coefficients)
                        @test abs(m_cur.mass - m0.mass) / max(abs(m0.mass), one(T)) ≤
                              drift_tol
                        @test abs(m_cur.P[1] - m0.P[1]) / max(abs(m0.P[1]), one(T)) ≤
                              drift_tol
                        @test abs(m_cur.E - m0.E) / max(abs(m0.E), one(T)) ≤ drift_tol
                    end
                    @test sdist.coefficients != f0
                end
            end
        end

        # discrete_gradient_step! direct call, GMRES Newton, MidpointScheme, and run!
        sdist = _make_sdist_1d(Float64, 16, -5, 5, 3)
        _project_l2!(sdist, f_init)
        qt = _quad_tables(sdist)
        model = MetriplecticLenardBernstein(sdist, CollisionEntropy(sdist); ν = 0.8)
        m0 = _spline_moments(qt, sdist.coefficients)
        S0 = VM.entropy_value(sdist.coefficients, model)
        f0 = copy(sdist.coefficients)

        res = discrete_gradient_step!(model, 0.15; abstol = 1e-12,
            method = GeometricSolvers.Newton(;
                linsolve = GeometricSolvers.GMRES(; maxiter = 60, restart = 30),
                globalization = GeometricSolvers.Backtracking()))
        @test res.residual ≤ 1e-12
        @test sdist.coefficients != f0
        m1 = _spline_moments(qt, sdist.coefficients)
        S1 = VM.entropy_value(sdist.coefficients, model)
        @test abs(m1.mass - m0.mass) ≤ 1e-12
        @test abs(m1.P[1] - m0.P[1]) ≤ 1e-12
        @test abs(m1.E - m0.E) ≤ 1e-12
        @test S1 < S0

        # CollisionIntegrator with MidpointScheme and run!(integ, 2)
        sdist_mid = _make_sdist_1d(Float64, 16, -5, 5, 3)
        _project_l2!(sdist_mid, f_init)
        m_mid = MetriplecticLenardBernstein(sdist_mid, CollisionEntropy(sdist_mid); ν = 0.8)
        integ_mid = CollisionIntegrator(m_mid, 0.05; scheme = MidpointScheme(), abstol = 1e-12)
        run!(integ_mid, 2)
        @test integ_mid.step_count == 2
        m_mid1 = _spline_moments(qt, sdist_mid.coefficients)
        @test abs(m_mid1.mass - m0.mass) ≤ 1e-12
        @test abs(m_mid1.P[1] - m0.P[1]) ≤ 1e-12
        @test abs(m_mid1.E - m0.E) ≤ 1e-12
        @test VM.entropy_value(sdist_mid.coefficients, m_mid) < S0
    end

    @testset "2D spline MetriplecticLenardBernstein discrete-gradient step (Float32 & Float64)" begin
        for T in (Float64, Float32)
            abstol = T === Float64 ? 1e-12 : 1.0f-5
            drift_tol = T === Float64 ? 1e-12 : 1.0f-5
            sdist = _make_sdist_2d(T, 4, 4, -3.2, 3.2, 2)
            _project_l2!(sdist,
                v -> _shifted_rot_bimax(v; u0 = SVector(0.2, -0.15),
                    ϕ = π / 5, σ1² = 0.5, σ2² = 0.3, floor = 0.02))
            qt = _quad_tables(sdist)
            model = MetriplecticLenardBernstein(sdist, CollisionEntropy(sdist); ν = T(0.8))
            m0 = _spline_moments(qt, sdist.coefficients)
            S0 = VM.entropy_value(sdist.coefficients, model)
            f0 = copy(sdist.coefficients)

            res = discrete_gradient_step!(model, T(0.05); abstol = abstol)
            @test res.residual ≤ abstol
            @test eltype(sdist.coefficients) === T
            @test sdist.coefficients != f0
            m1 = _spline_moments(qt, sdist.coefficients)
            S1 = VM.entropy_value(sdist.coefficients, model)
            @test abs(m1.mass - m0.mass) / max(abs(m0.mass), one(T)) ≤ drift_tol
            @test abs(m1.P[1] - m0.P[1]) / max(abs(m0.P[1]), one(T)) ≤ drift_tol
            @test abs(m1.P[2] - m0.P[2]) / max(abs(m0.P[2]), one(T)) ≤ drift_tol
            @test abs(m1.E - m0.E) / max(abs(m0.E), one(T)) ≤ drift_tol
            @test S1 < S0
        end
    end

    @testset "2D spline Landau discrete-gradient stepping (Float64 γ ∈ {0, -3} & Float32)" begin
        f_2d(v) = exp(-0.5 * ((v[1] - 0.2)^2 / 0.5 + (v[2] + 0.15)^2 / 0.3)) /
                  (2π * sqrt(0.15)) + 0.02

        for γ in (0, -3)
            for grad in (GonzalezGradient(), AVFGradient(5))
                sdist = _make_sdist_2d(Float64, 5, 5, -3.2, 3.2, 2)
                _project_l2!(sdist, f_2d)
                qt = _quad_tables(sdist)
                model = Landau(sdist, CollisionEntropy(sdist);
                    γ = γ, ν = 0.8, formulation = :sparsified)
                m0 = _spline_moments(qt, sdist.coefficients)
                S_prev = VM.entropy_value(sdist.coefficients, model)
                f_prev = copy(sdist.coefficients)

                integ = CollisionIntegrator(model, 0.04;
                    scheme = DiscreteGradientScheme(grad), abstol = 1e-12)
                for _ in 1:3
                    f_before = copy(sdist.coefficients)
                    res = step!(integ)
                    @test res.residual ≤ 1e-12
                    S_cur = VM.entropy_value(sdist.coefficients, model)
                    @test S_cur - S_prev ≤ 1e-13
                    @test S_cur < S_prev
                    m_cur = _spline_moments(qt, sdist.coefficients)
                    @test abs(m_cur.mass - m0.mass) / max(abs(m0.mass), 1.0) ≤ 1e-12
                    @test abs(m_cur.P[1] - m0.P[1]) / max(abs(m0.P[1]), 1.0) ≤ 1e-12
                    @test abs(m_cur.P[2] - m0.P[2]) / max(abs(m0.P[2]), 1.0) ≤ 1e-12
                    @test abs(m_cur.E - m0.E) / max(abs(m0.E), 1.0) ≤ 1e-12

                    if grad isa GonzalezGradient
                        fmid = 0.5 .* (f_before .+ sdist.coefficients)
                        ∇̄S = similar(f_before)
                        VM.discrete_gradient!(∇̄S, f_before, sdist.coefficients, model, grad)
                        J̄ = reshape(qt.Mmat \ vec(∇̄S), size(f_before))
                        LJ̄ = similar(J̄)
                        VM.apply_bracket!(LJ̄, fmid, J̄, model)
                        dS_pred = -0.04 * 0.8 * dot(vec(J̄), vec(LJ̄))
                        @test abs((S_cur - S_prev) - dS_pred) < 1e-11
                    end
                    S_prev = S_cur
                end
                @test sdist.coefficients != f_prev
            end
        end

        # Float32 single-step conservation check for 2D spline Landau
        sdist32 = _make_sdist_2d(Float32, 4, 4, -3.2, 3.2, 2)
        _project_l2!(sdist32, f_2d)
        qt32 = _quad_tables(sdist32)
        m32 = Landau(sdist32, CollisionEntropy(sdist32);
            γ = 0, ν = 0.8f0, formulation = :sparsified)
        m0_32 = _spline_moments(qt32, sdist32.coefficients)
        S0_32 = VM.entropy_value(sdist32.coefficients, m32)
        f0_32 = copy(sdist32.coefficients)
        res32 = discrete_gradient_step!(m32, 0.04f0; abstol = 1.0f-5)
        @test res32.residual ≤ 1.0f-5
        @test eltype(sdist32.coefficients) === Float32
        @test sdist32.coefficients != f0_32
        m1_32 = _spline_moments(qt32, sdist32.coefficients)
        S1_32 = VM.entropy_value(sdist32.coefficients, m32)
        @test abs(m1_32.mass - m0_32.mass) / max(abs(m0_32.mass), 1.0f0) ≤ 1.0f-5
        @test abs(m1_32.P[1] - m0_32.P[1]) / max(abs(m0_32.P[1]), 1.0f0) ≤ 1.0f-5
        @test abs(m1_32.P[2] - m0_32.P[2]) / max(abs(m0_32.P[2]), 1.0f0) ≤ 1.0f-5
        @test abs(m1_32.E - m0_32.E) / max(abs(m0_32.E), 1.0f0) ≤ 1.0f-5
        @test S1_32 < S0_32

        # :dense Landau discrete-gradient step agrees with :sparsified
        sdist_d = _make_sdist_2d(Float64, 4, 4, -3.2, 3.2, 2)
        _project_l2!(sdist_d, f_2d)
        sdist_s = _make_sdist_2d(Float64, 4, 4, -3.2, 3.2, 2)
        sdist_s.coefficients .= sdist_d.coefficients
        m_d = Landau(
            sdist_d, CollisionEntropy(sdist_d); γ = 0, ν = 0.8, formulation = :dense)
        m_s = Landau(
            sdist_s, CollisionEntropy(sdist_s); γ = 0, ν = 0.8, formulation = :sparsified)
        res_d = discrete_gradient_step!(m_d, 0.04; abstol = 1e-12)
        res_s = discrete_gradient_step!(m_s, 0.04; abstol = 1e-12)
        @test res_d.residual ≤ 1e-12
        @test res_s.residual ≤ 1e-12
        @test norm(sdist_d.coefficients - sdist_s.coefficients) ≤
              1e-11 * norm(sdist_s.coefficients)

        # 2D MidpointScheme CollisionIntegrator for both 2D spline MLB and 2D spline Landau
        for mk_model in (
            sd -> MetriplecticLenardBernstein(sd, CollisionEntropy(sd); ν = 0.8),
            sd -> Landau(
            sd, CollisionEntropy(sd); γ = 0, ν = 0.8, formulation = :sparsified))
            sd_m2 = _make_sdist_2d(Float64, 4, 4, -3.2, 3.2, 2)
            _project_l2!(sd_m2, f_2d)
            qt_m2 = _quad_tables(sd_m2)
            mod_m2 = mk_model(sd_m2)
            m0_m2 = _spline_moments(qt_m2, sd_m2.coefficients)
            S0_m2 = VM.entropy_value(sd_m2.coefficients, mod_m2)
            integ_m2 = CollisionIntegrator(mod_m2, 0.04; scheme = MidpointScheme(), abstol = 1e-12)
            run!(integ_m2, 2)
            @test integ_m2.step_count == 2
            m1_m2 = _spline_moments(qt_m2, sd_m2.coefficients)
            @test abs(m1_m2.mass - m0_m2.mass) / max(abs(m0_m2.mass), 1.0) ≤ 1e-12
            @test abs(m1_m2.P[1] - m0_m2.P[1]) / max(abs(m0_m2.P[1]), 1.0) ≤ 1e-12
            @test abs(m1_m2.P[2] - m0_m2.P[2]) / max(abs(m0_m2.P[2]), 1.0) ≤ 1e-12
            @test abs(m1_m2.E - m0_m2.E) / max(abs(m0_m2.E), 1.0) ≤ 1e-12
            @test VM.entropy_value(sd_m2.coefficients, mod_m2) < S0_m2
        end
    end

    @testset "Preconditioned GMRES stepping on M > 128 meshes (1D MLB, 2D MLB, 2D Landau)" begin
        # 1D MLB M = 152 (> 128) with stiff dt = 0.1
        sd1_big = _make_sdist_1d(Float64, 150, -5, 5, 2)
        @test length(sd1_big) == 152
        _project_l2!(sd1_big, v -> exp(-0.5 * (v - 1)^2) + 0.5 * exp(-0.5 * (v + 1)^2) +
                                   0.02)
        qt1_big = _quad_tables(sd1_big)
        mlb1_big = MetriplecticLenardBernstein(sd1_big, CollisionEntropy(sd1_big); ν = 1.0)
        @test mlb1_big.solver.method.members[2].linsolve isa GeometricSolvers.GMRES
        @test mlb1_big.solver.method.members[2].linsolve.preconditioner isa
              VM._SplineStiffnessPreconditioner
        m0_1 = _spline_moments(qt1_big, sd1_big.coefficients)
        S0_1 = VM.entropy_value(sd1_big.coefficients, mlb1_big)
        integ1_big = CollisionIntegrator(mlb1_big, 0.1; abstol = 1e-11)
        res1_big = step!(integ1_big)
        @test res1_big.residual ≤ 1e-11
        m1_1 = _spline_moments(qt1_big, sd1_big.coefficients)
        @test abs(m1_1.mass - m0_1.mass) / max(abs(m0_1.mass), 1.0) ≤ 1e-11
        @test abs(m1_1.P[1] - m0_1.P[1]) / max(abs(m0_1.P[1]), 1.0) ≤ 1e-11
        @test abs(m1_1.E - m0_1.E) / max(abs(m0_1.E), 1.0) ≤ 1e-11
        @test VM.entropy_value(sd1_big.coefficients, mlb1_big) < S0_1

        # 2D MLB 12×12 (M = 196 > 128) with dt = 0.1
        sd2_big = _make_sdist_2d(Float64, 12, 12, -5, 5, 2)
        @test length(sd2_big) == 196
        _project_l2!(sd2_big,
            v -> exp(-0.5 * ((v[1] - 1)^2 + v[2]^2) / 0.5) +
                 exp(-0.5 * ((v[1] + 1)^2 + v[2]^2) / 0.5) + 0.02)
        qt2_big = _quad_tables(sd2_big)
        mlb2_big = MetriplecticLenardBernstein(sd2_big, CollisionEntropy(sd2_big); ν = 1.0)
        m0_2 = _spline_moments(qt2_big, sd2_big.coefficients)
        S0_2 = VM.entropy_value(sd2_big.coefficients, mlb2_big)
        res2_big = discrete_gradient_step!(mlb2_big, 0.1; abstol = 1e-10)
        @test res2_big.residual ≤ 1e-10
        m1_2 = _spline_moments(qt2_big, sd2_big.coefficients)
        @test abs(m1_2.mass - m0_2.mass) / max(abs(m0_2.mass), 1.0) ≤ 1e-10
        @test abs(m1_2.P[1] - m0_2.P[1]) / max(abs(m0_2.P[1]), 1.0) ≤ 1e-10
        @test abs(m1_2.P[2] - m0_2.P[2]) / max(abs(m0_2.P[2]), 1.0) ≤ 1e-10
        @test abs(m1_2.E - m0_2.E) / max(abs(m0_2.E), 1.0) ≤ 1e-10
        @test VM.entropy_value(sd2_big.coefficients, mlb2_big) < S0_2

        # 2D Landau 12×12 (M = 196 > 128) with γ = -3 (dt = 0.1) and γ = 0 (dt = 0.01)
        for (γ_big, dt_big) in ((-3, 0.1), (0, 0.01))
            sdL_big = _make_sdist_2d(Float64, 12, 12, -5, 5, 2)
            _project_l2!(sdL_big,
                v -> exp(-0.5 * (v[1]^2 + v[2]^2)) +
                     0.3 * exp(-((v[1] - 1.2)^2 + v[2]^2)) + 0.02)
            qtL_big = _quad_tables(sdL_big)
            lan_big = Landau(sdL_big, CollisionEntropy(sdL_big);
                γ = γ_big, ν = 1.0, formulation = :sparsified)
            @test lan_big.solver.method.members[2].linsolve isa GeometricSolvers.GMRES
            @test lan_big.solver.method.members[2].linsolve.preconditioner isa
                  VM._SplineStiffnessPreconditioner
            m0_L = _spline_moments(qtL_big, sdL_big.coefficients)
            S0_L = VM.entropy_value(sdL_big.coefficients, lan_big)
            integL = CollisionIntegrator(lan_big, dt_big)
            resL = step!(integL)
            @test resL.residual ≤ integL.abstol
            m1_L = _spline_moments(qtL_big, sdL_big.coefficients)
            @test abs(m1_L.mass - m0_L.mass) / max(abs(m0_L.mass), 1.0) ≤ 1e-11
            @test abs(m1_L.P[1] - m0_L.P[1]) / max(abs(m0_L.P[1]), 1.0) ≤ 1e-11
            @test abs(m1_L.P[2] - m0_L.P[2]) / max(abs(m0_L.P[2]), 1.0) ≤ 1e-11
            @test abs(m1_L.E - m0_L.E) / max(abs(m0_L.E), 1.0) ≤ 1e-11
            @test VM.entropy_value(sdL_big.coefficients, lan_big) < S0_L
        end
    end

    @testset "Warm step and residual allocation bounds (Float32 & Float64)" begin
        if Base.JLOptions().check_bounds != 1
            function _warm_dg_step_alloc(model::M, dt::T, abstol::T) where {M, T}
                discrete_gradient_step!(model, dt; abstol = abstol, gradient = AVFGradient(5))
                return @allocated discrete_gradient_step!(
                    model, dt; abstol = abstol, gradient = AVFGradient(5))
            end
            function _warm_integ_step_alloc(integ::IT) where {IT}
                step!(integ)
                return @allocated step!(integ)
            end
            function _warm_dg_residual_alloc(y::Y, x::X, p::P) where {Y, X, P}
                VM._dg_residual!(y, x, p)
                return @allocated VM._dg_residual!(y, x, p)
            end

            for T in (Float32, Float64)
                abstol = T === Float64 ? 1e-12 : T(1e-4)
                dt = T(0.02)

                # 1D spline MLB
                sd1 = _make_sdist_1d(T, 6, -3.5, 3.5, 2)
                _project_l2!(sd1, v -> exp(-0.5 * (v - 0.3)^2) + 0.05)
                mlb1 = MetriplecticLenardBernstein(sd1, CollisionEntropy(sd1))
                @test _warm_dg_step_alloc(mlb1, dt, abstol) ≤ 1024
                integ1 = CollisionIntegrator(mlb1, dt; abstol = abstol)
                @test _warm_integ_step_alloc(integ1) ≤ 1024
                c1 = mlb1.cache[T]
                x1 = copy(sd1.coefficients)
                y1 = similar(x1)
                p1 = (vn = sd1.coefficients, m = c1.m, ∇̄S = c1.∇̄S, f = c1.f,
                    model = mlb1, gradient = AVFGradient(5), h = dt, ν = T(mlb1.ν),
                    catch_domain_error = true,
                    domain_error = Ref{Union{Nothing, DomainError}}(nothing),
                    evals = Ref(0), last_res = Ref(zero(T)), last_x = c1.last_x)
                @test _warm_dg_residual_alloc(y1, x1, p1) == 0

                # 2D spline MLB
                sd2m = _make_sdist_2d(T, 4, 4, -3.5, 3.5, 2)
                _project_l2!(sd2m, v -> _shifted_rot_bimax(v; floor = 0.05))
                mlb2 = MetriplecticLenardBernstein(sd2m, CollisionEntropy(sd2m))
                @test _warm_dg_step_alloc(mlb2, dt, abstol) ≤ 1024
                integ2m = CollisionIntegrator(mlb2, dt; abstol = abstol)
                @test _warm_integ_step_alloc(integ2m) ≤ 1024

                # 2D spline Landau
                sd2l = _make_sdist_2d(T, 4, 4, -3.5, 3.5, 2)
                _project_l2!(sd2l, v -> _shifted_rot_bimax(v; floor = 0.05))
                lan2 = Landau(sd2l, CollisionEntropy(sd2l); γ = -3)
                @test _warm_dg_step_alloc(lan2, dt, abstol) ≤ 1024
                integ2l = CollisionIntegrator(lan2, dt; abstol = abstol)
                @test _warm_integ_step_alloc(integ2l) ≤ 1024
                c2 = lan2.cache[T]
                x2 = vec(copy(sd2l.coefficients))
                y2 = similar(x2)
                p2 = (vn = sd2l.coefficients, m = c2.m, ∇̄S = c2.∇̄S, f = c2.f,
                    model = lan2, gradient = AVFGradient(5), h = dt, ν = T(lan2.ν),
                    catch_domain_error = true,
                    domain_error = Ref{Union{Nothing, DomainError}}(nothing),
                    evals = Ref(0), last_res = Ref(zero(T)), last_x = c2.last_x)
                @test _warm_dg_residual_alloc(y2, x2, p2) == 0
            end
        end
    end

    @testset "Large-Δt discrete H-theorem identity & midpoint failure control" begin
        f_sharp(v) = 0.85 * exp(-(v - 1.3)^2 / (2 * 0.45^2)) / sqrt(2π * 0.45^2) +
                     0.15 * exp(-(v + 1.3)^2 / (2 * 0.45^2)) / sqrt(2π * 0.45^2) + 0.02

        sdist_gz = _make_sdist_1d(Float64, 12, -4, 4, 3)
        _project_l2!(sdist_gz, f_sharp)
        qt = _quad_tables(sdist_gz)
        f0 = copy(sdist_gz.coefficients)
        m_gz = MetriplecticLenardBernstein(sdist_gz, CollisionEntropy(sdist_gz); ν = 1.0)
        S0 = VM.entropy_value(f0, m_gz)

        dt_large = 1.5
        res_gz = discrete_gradient_step!(m_gz, dt_large;
            abstol = 1e-12, gradient = GonzalezGradient())
        @test res_gz.residual ≤ 1e-12
        f1_gz = copy(sdist_gz.coefficients)
        S1_gz = VM.entropy_value(f1_gz, m_gz)
        @test S1_gz < S0
        fmid_gz = 0.5 .* (f0 .+ f1_gz)
        ∇̄S_gz = similar(f0)
        VM.discrete_gradient!(∇̄S_gz, f0, f1_gz, m_gz, GonzalezGradient())
        J̄_gz = qt.Mmat \ ∇̄S_gz
        LJ_gz = similar(J̄_gz)
        VM.apply_bracket!(LJ_gz, fmid_gz, J̄_gz, m_gz)
        _, n_gz, _ = _ref_lb_double_sum(qt, fmid_gz)
        dS_gz_pred = -(dt_large / n_gz) * dot(J̄_gz, LJ_gz)
        @test abs((S1_gz - S0) - dS_gz_pred) < 1e-11

        # Control: midpoint gradient AVFGradient(1) violates the discrete H-theorem identity by > 1e-2
        sdist_mp = _make_sdist_1d(Float64, 12, -4, 4, 3)
        sdist_mp.coefficients .= f0
        m_mp = MetriplecticLenardBernstein(sdist_mp, CollisionEntropy(sdist_mp); ν = 1.0)
        res_mp = discrete_gradient_step!(m_mp, dt_large;
            abstol = 1e-12, gradient = AVFGradient(1))
        @test res_mp.residual ≤ 1e-12
        f1_mp = copy(sdist_mp.coefficients)
        S1_mp = VM.entropy_value(f1_mp, m_mp)
        fmid_mp = 0.5 .* (f0 .+ f1_mp)
        ∇S_mp = similar(f0)
        VM.entropy_gradient!(∇S_mp, fmid_mp, m_mp)
        J_mp = qt.Mmat \ ∇S_mp
        LJ_mp = similar(J_mp)
        VM.apply_bracket!(LJ_mp, fmid_mp, J_mp, m_mp)
        _, n_mp, _ = _ref_lb_double_sum(qt, fmid_mp)
        dS_mp_pred = -(dt_large / n_mp) * dot(J_mp, LJ_mp)
        @test abs((S1_mp - S0) - dS_mp_pred) > 1e-2
    end

    @testset "1D Mehler-kernel L2 and cumulant-decay benchmark (Float64)" begin
        sdist = _make_sdist_1d(Float64, 36, -7, 8, 2)
        qt = _quad_tables(sdist)
        α1, μ1, σ1 = 0.7, -0.8, 0.85
        α2, μ2, σ2 = 0.3, 1.8, 0.95
        u_eq = α1 * μ1 + α2 * μ2
        θ_eq = α1 * (σ1^2 + (μ1 - u_eq)^2) + α2 * (σ2^2 + (μ2 - u_eq)^2)
        ν = 1.0

        function f_mehler(v, t)
            m1 = u_eq + exp(-ν * t) * (μ1 - u_eq)
            m2 = u_eq + exp(-ν * t) * (μ2 - u_eq)
            s1² = θ_eq + exp(-2ν * t) * (σ1^2 - θ_eq)
            s2² = θ_eq + exp(-2ν * t) * (σ2^2 - θ_eq)
            return α1 * exp(-0.5 * (v - m1)^2 / s1²) / sqrt(2π * s1²) +
                   α2 * exp(-0.5 * (v - m2)^2 / s2²) / sqrt(2π * s2²)
        end

        _project_l2!(sdist, v -> f_mehler(v, 0.0))
        model = MetriplecticLenardBernstein(sdist, CollisionEntropy(sdist); ν = ν)
        m0 = _spline_moments(qt, sdist.coefficients)
        S_prev = VM.entropy_value(sdist.coefficients, model)

        function _cumulants(f̂_cur)
            fv = vec(transpose(qt.Φ) * f̂_cur)
            n = dot(qt.w, fv)
            u = sum(qt.w[a] * qt.pts[a][1] * fv[a] for a in eachindex(fv)) / n
            m2 = sum(qt.w[a] * (qt.pts[a][1] - u)^2 * fv[a] for a in eachindex(fv)) / n
            m3 = sum(qt.w[a] * (qt.pts[a][1] - u)^3 * fv[a] for a in eachindex(fv)) / n
            m4 = sum(qt.w[a] * (qt.pts[a][1] - u)^4 * fv[a] for a in eachindex(fv)) / n
            return m3, m4 - 3 * m2^2
        end

        dt = 0.02
        nsteps = 25
        integ = CollisionIntegrator(model, dt;
            scheme = DiscreteGradientScheme(AVFGradient(5)), abstol = 1e-12)
        ts = Float64[0.0]
        k3, k4 = _cumulants(sdist.coefficients)
        κ3s = Float64[k3]
        κ4s = Float64[k4]
        for s in 1:nsteps
            res = step!(integ)
            @test res.residual ≤ 1e-12
            S_cur = VM.entropy_value(sdist.coefficients, model)
            @test S_cur - S_prev ≤ 1e-13
            S_prev = S_cur
            m_cur = _spline_moments(qt, sdist.coefficients)
            @test abs(m_cur.mass - m0.mass) ≤ 1e-12
            @test abs(m_cur.P[1] - m0.P[1]) ≤ 1e-12
            @test abs(m_cur.E - m0.E) ≤ 1e-12
            push!(ts, s * dt)
            k3, k4 = _cumulants(sdist.coefficients)
            push!(κ3s, k3)
            push!(κ4s, k4)
        end

        t_end = nsteps * dt
        fv_end = vec(transpose(qt.Φ) * sdist.coefficients)
        fv_ex = [f_mehler(qt.pts[a][1], t_end) for a in eachindex(qt.pts)]
        l2_err = sqrt(sum(qt.w[a] * (fv_end[a] - fv_ex[a])^2 for a in eachindex(fv_end)))
        l2_ex = sqrt(sum(qt.w[a] * fv_ex[a]^2 for a in eachindex(fv_ex)))
        @test l2_err / l2_ex < 5e-3

        function _fit_decay(t, y)
            ly = log.(abs.(y))
            t̄ = sum(t) / length(t)
            ȳ = sum(ly) / length(ly)
            return -sum((t .- t̄) .* (ly .- ȳ)) / sum((t .- t̄) .^ 2)
        end
        rate3 = _fit_decay(ts, κ3s)
        rate4 = _fit_decay(ts, κ4s)
        @test abs(rate3 - 3ν) / (3ν) < 0.02
        @test abs(rate4 - 4ν) / (4ν) < 0.02
        # Failure controls: wrong rates 2ν and 5ν are rejected cleanly
        @test abs(rate3 - 2ν) / (2ν) > 0.2
        @test abs(rate4 - 5ν) / (5ν) > 0.1
    end
end

# ------------------------------------------------------------------------------
# 4. Edge-case refusals and state preservation (Float32 & Float64)
# ------------------------------------------------------------------------------

@testset "Edge-case refusals and state preservation" begin
    for T in (Float32, Float64)
        sdist1 = _make_sdist_1d(T, 6, -4, 4, 2)
        _project_l2!(sdist1, _bimodal_1d)
        mlb1 = MetriplecticLenardBernstein(sdist1, CollisionEntropy(sdist1))

        sdist2 = _make_sdist_2d(T, 3, 3, -3, 3, 2)
        _project_l2!(sdist2, v -> _shifted_rot_bimax(v; floor = 0.02))
        landau2 = Landau(sdist2, CollisionEntropy(sdist2); γ = 0, formulation = :sparsified)

        # Constructor guards
        for bad_γ in (-6, -7, T(NaN), T(Inf), -T(Inf))
            @test_throws r"^ArgumentError: Landau: the kernel exponent must be finite and γ > -6" Landau(
                sdist2, CollisionEntropy(sdist2); γ = bad_γ)
        end
        for bad_γ_bool in (true, false)
            @test_throws r"^ArgumentError: Landau: the kernel exponent γ must not be Bool" Landau(
                sdist2, CollisionEntropy(sdist2); γ = bad_γ_bool)
        end
        if T === Float32
            @test_throws r"^ArgumentError: Landau: the kernel exponent must be finite and γ > -6 in Float32" Landau(
                sdist2, CollisionEntropy(sdist2); γ = -5.999999999)
            @test_throws r"^ArgumentError: MetriplecticLenardBernstein: collision frequency ν" MetriplecticLenardBernstein(
                sdist1, CollisionEntropy(sdist1); ν = 1e100)
            @test_throws r"^ArgumentError: Landau: collision frequency ν" Landau(
                sdist2, CollisionEntropy(sdist2); ν = 1e100)
        end
        for bad_ν in (T(NaN), T(Inf), -T(Inf), true, false)
            @test_throws r"^ArgumentError: MetriplecticLenardBernstein: collision frequency ν" MetriplecticLenardBernstein(
                sdist1, CollisionEntropy(sdist1); ν = bad_ν)
            @test_throws r"^ArgumentError: Landau: collision frequency ν" Landau(
                sdist2, CollisionEntropy(sdist2); ν = bad_ν)
        end
        @test_throws r"^ArgumentError: Landau: formulation must be :dense or :sparsified" Landau(
            sdist2, CollisionEntropy(sdist2); formulation = :unknown)
        @test_throws r"^ArgumentError: Landau: pure spline Landau requires 2D velocity space" Landau(
            sdist1, CollisionEntropy(sdist1))

        # 3D SplineDistribution is refused by pure spline MetriplecticLenardBernstein
        ax3 = BSplineBasis(UniformMesh(2, T(-2) .. T(2)), 2, Free())
        B3 = TensorProductBasis((ax3, ax3, ax3))
        sdist3 = SplineDistribution(
            1, 3, B3, TensorProductQuadrature(B3), zeros(T, size(B3)...))
        @test_throws r"^ArgumentError: MetriplecticLenardBernstein: pure spline operator supports VD" MetriplecticLenardBernstein(
            sdist3, CollisionEntropy(sdist3))

        # Default Newton linear solver selects LUFactorization for M ≤ 128 and preconditioned GMRES for M > 128
        @test VM._spline_default_newton(64).members[1].linsolve isa
              GeometricSolvers.LUFactorization
        @test VM._spline_default_newton(196).members[1].linsolve isa GeometricSolvers.GMRES
        @test VM._spline_default_newton(sdist1).members[1].linsolve isa
              GeometricSolvers.LUFactorization
        sdist_gm = _make_sdist_1d(T, 130, -4, 4, 2)
        m_gm = VM._spline_default_newton(sdist_gm)
        @test m_gm.members[2].linsolve isa GeometricSolvers.GMRES
        @test m_gm.members[2].linsolve.preconditioner isa VM._SplineStiffnessPreconditioner

        sdist1_other = _make_sdist_1d(T, 6, -4, 4, 2)
        @test_throws r"^ArgumentError: MetriplecticLenardBernstein: `entropy\.distribution` must be a SplineDistribution" MetriplecticLenardBernstein(
            sdist1, CollisionEntropy(sdist1_other))
        @test_throws r"^ArgumentError: Landau: `entropy\.distribution` must be a SplineDistribution" Landau(
            sdist2, CollisionEntropy(_make_sdist_2d(T, 3, 3, -3, 3, 2)))

        # Zero f_h at quadrature nodes throws DomainError without mutating outputs or coefficients
        f_zero1 = zeros(T, size(sdist1))
        out1 = fill(T(7), size(sdist1))
        out1_ref = copy(out1)
        @test_throws r"^DomainError with .*:.*mobility-weighted mass n_μ"s VM.apply_bracket!(
            out1, f_zero1, sdist1.coefficients, mlb1)
        @test out1 == out1_ref
        @test_throws r"^DomainError with .*:.*log\|f_s\| is undefined"s VM.entropy_value(
            f_zero1, mlb1)
        @test_throws r"^DomainError with .*:.*log\|f_s\| is undefined"s VM.entropy_gradient!(
            out1, f_zero1, mlb1)
        @test out1 == out1_ref
        @test_throws r"^DomainError with .*:.*log\|f_s\| is undefined"s VM.collisional_vectorfield!(
            out1, f_zero1, mlb1)
        @test out1 == out1_ref

        f_zero2 = zeros(T, size(sdist2))
        out2 = fill(T(7), size(sdist2))
        out2_ref = copy(out2)
        @test_throws r"^DomainError with .*:.*log\|f_s\| is undefined"s VM.entropy_value(
            f_zero2, landau2)
        @test_throws r"^DomainError with .*:.*log\|f_s\| is undefined"s VM.entropy_gradient!(
            out2, f_zero2, landau2)
        @test out2 == out2_ref
        @test_throws r"^DomainError with .*:.*log\|f_s\| is undefined"s VM.collisional_vectorfield!(
            out2, f_zero2, landau2)
        @test out2 == out2_ref

        # NaN / Inf coefficients throw DomainError before mutating outputs or distribution.coefficients
        for badval in (T(NaN), T(Inf), -T(Inf))
            f_bad1 = copy(sdist1.coefficients)
            f_bad1[2] = badval
            @test_throws r"^DomainError with .*:.*spline coefficient array contains non-finite"s VM.apply_bracket!(
                out1, f_bad1, sdist1.coefficients, mlb1)
            @test out1 == out1_ref
            @test_throws r"^DomainError with .*:.*spline coefficient array contains non-finite"s VM.collisional_vectorfield!(
                out1, f_bad1, mlb1)
            @test out1 == out1_ref

            f_bad2 = copy(sdist2.coefficients)
            f_bad2[1, 2] = badval
            @test_throws r"^DomainError with .*:.*spline coefficient array contains non-finite"s VM.apply_bracket!(
                out2, f_bad2, sdist2.coefficients, landau2)
            @test out2 == out2_ref
            @test_throws r"^DomainError with .*:.*spline coefficient array contains non-finite"s VM.collisional_vectorfield!(
                out2, f_bad2, landau2)
            @test out2 == out2_ref
        end

        # Degenerate spread θ_μ ≤ eps(T) * ε_μ throws DomainError without mutating out
        # A custom mobility supported on a single unique peak quadrature node produces n_μ > 0
        # and zero spread θ_μ = 0.
        sdist_deg = _make_sdist_1d(T, 6, -4, 4, 2)
        _project_l2!(sdist_deg, _bimodal_1d)
        qt_deg = _quad_tables(sdist_deg)
        fv_deg = vec(transpose(qt_deg.Φ) * sdist_deg.coefficients)
        peak_val = maximum(fv_deg)
        peak_tol = 8 * eps(T) * abs(peak_val)
        mob_spike(y) = abs(y - peak_val) ≤ peak_tol ? abs(y) : zero(y)
        mlb_deg = MetriplecticLenardBernstein(
            sdist_deg, CollisionEntropy(sdist_deg); mobility = mob_spike)
        out_deg = fill(T(3), size(sdist_deg))
        out_deg_ref = copy(out_deg)
        @test_throws r"^DomainError with .*:.*mobility-weighted spread θ_μ"s VM.apply_bracket!(
            out_deg, sdist_deg.coefficients, sdist_deg.coefficients, mlb_deg)
        @test out_deg == out_deg_ref
        @test_throws r"^DomainError with .*:.*mobility-weighted spread θ_μ"s VM.collisional_vectorfield!(
            out_deg, sdist_deg.coefficients, mlb_deg)
        @test out_deg == out_deg_ref

        # Wrong shapes, 1-based indexing, and aliasing guards before mutation
        bad_shape1 = zeros(T, length(sdist1) + 1)
        @test_throws r"^DimensionMismatch: entropy_value: f̂ has size" VM.entropy_value(
            bad_shape1, mlb1)
        @test_throws r"^DimensionMismatch: apply_bracket!: out has size" VM.apply_bracket!(
            bad_shape1, copy(bad_shape1), copy(bad_shape1), mlb1)
        @test_throws r"^DimensionMismatch: apply_bracket!: out has size" VM.apply_bracket!(
            bad_shape1, sdist1.coefficients, sdist1.coefficients, mlb1)
        @test_throws r"^DimensionMismatch: collisional_vectorfield!: f̂̇ has size" VM.collisional_vectorfield!(
            bad_shape1, sdist1.coefficients, mlb1)
        @test_throws r"^DimensionMismatch: assemble_bracket_matrix!: L has size" VM.assemble_bracket_matrix!(
            zeros(T, length(sdist1), length(sdist1) + 1), sdist1.coefficients, mlb1)

        bad_shape2 = zeros(T, size(sdist2.coefficients, 1) + 1, size(sdist2.coefficients, 2))
        @test_throws r"^DimensionMismatch: apply_bracket!: out has size" VM.apply_bracket!(
            bad_shape2, sdist2.coefficients, sdist2.coefficients, landau2)
        @test_throws r"^DimensionMismatch: apply_bracket!: out has size .* to match x" VM.apply_bracket!(
            zeros(T, length(sdist2)), sdist2.coefficients, sdist2.coefficients, landau2)
        @test_throws r"^DimensionMismatch: collisional_vectorfield!: f̂̇ has size" VM.collisional_vectorfield!(
            bad_shape2, sdist2.coefficients, landau2)
        @test_throws r"^DimensionMismatch: assemble_bracket_matrix!: L has size" VM.assemble_bracket_matrix!(
            zeros(T, length(sdist2), length(sdist2) + 1), sdist2.coefficients, landau2)

        off1 = OffsetArray(copy(sdist1.coefficients), 0:(length(sdist1) - 1))
        @test_throws r"^ArgumentError: offset arrays are not supported" VM.apply_bracket!(
            out1, off1, sdist1.coefficients, mlb1)
        @test out1 == out1_ref
        @test_throws r"^ArgumentError: offset arrays are not supported" VM.collisional_vectorfield!(
            out1, off1, mlb1)
        @test out1 == out1_ref

        off2 = OffsetArray(copy(sdist2.coefficients),
            0:(size(sdist2.coefficients, 1) - 1), 0:(size(sdist2.coefficients, 2) - 1))
        @test_throws r"^ArgumentError: offset arrays are not supported" VM.apply_bracket!(
            out2, off2, sdist2.coefficients, landau2)
        @test out2 == out2_ref
        @test_throws r"^ArgumentError: offset arrays are not supported" VM.collisional_vectorfield!(
            out2, off2, landau2)
        @test out2 == out2_ref

        @test_throws r"^ArgumentError: apply_bracket!: output `out` must not alias input `x`" VM.apply_bracket!(
            out1, sdist1.coefficients, out1, mlb1)
        @test_throws r"^ArgumentError: apply_bracket!: output `out` must not alias input `f̂`" VM.apply_bracket!(
            out1, out1, sdist1.coefficients, mlb1)
        @test_throws r"^ArgumentError: collisional_vectorfield!: output `f̂̇` must not alias input `f̂`" VM.collisional_vectorfield!(
            out1, out1, mlb1)
        @test_throws r"^ArgumentError: apply_bracket!: output `out` must not alias input `x`" VM.apply_bracket!(
            out2, sdist2.coefficients, out2, landau2)
        @test_throws r"^ArgumentError: apply_bracket!: output `out` must not alias input `f̂`" VM.apply_bracket!(
            out2, out2, sdist2.coefficients, landau2)
        @test_throws r"^ArgumentError: collisional_vectorfield!: output `f̂̇` must not alias input `f̂`" VM.collisional_vectorfield!(
            out2, out2, landau2)
        L_alias1 = zeros(T, length(sdist1), length(sdist1))
        @test_throws r"^ArgumentError: assemble_bracket_matrix!: output `L` must not alias input `f̂`" VM.assemble_bracket_matrix!(
            L_alias1, view(L_alias1, :, 1), mlb1)
        L_alias2 = zeros(T, length(sdist2), length(sdist2))
        @test_throws r"^ArgumentError: assemble_bracket_matrix!: output `L` must not alias input `f̂`" VM.assemble_bracket_matrix!(
            L_alias2, view(L_alias2, :, 1), landau2)

        # Narrowing outputs are refused before mutating out
        if T === Float64
            out1_narrow = fill(3.0f0, size(sdist1))
            out1_narrow_ref = copy(out1_narrow)
            L1_narrow = fill(3.0f0, length(sdist1), length(sdist1))
            L1_narrow_ref = copy(L1_narrow)
            @test_throws r"^ArgumentError: apply_bracket!: output `out` of element type Float32 cannot hold Float64" VM.apply_bracket!(
                out1_narrow, sdist1.coefficients, sdist1.coefficients, mlb1)
            @test out1_narrow == out1_narrow_ref
            @test_throws r"^ArgumentError: assemble_bracket_matrix!: output `L` of element type Float32 cannot hold Float64" VM.assemble_bracket_matrix!(
                L1_narrow, sdist1.coefficients, mlb1)
            @test L1_narrow == L1_narrow_ref
            @test_throws r"^ArgumentError: entropy_gradient!: output `∇S` of element type Float32 cannot hold Float64" VM.entropy_gradient!(
                out1_narrow, sdist1.coefficients, mlb1)
            @test out1_narrow == out1_narrow_ref
            @test_throws r"^ArgumentError: collisional_vectorfield!: output `f̂̇` of element type Float32 cannot hold Float64" VM.collisional_vectorfield!(
                out1_narrow, sdist1.coefficients, mlb1)
            @test out1_narrow == out1_narrow_ref

            out2_narrow = fill(3.0f0, size(sdist2))
            out2_narrow_ref = copy(out2_narrow)
            L2_narrow = fill(3.0f0, length(sdist2), length(sdist2))
            L2_narrow_ref = copy(L2_narrow)
            @test_throws r"^ArgumentError: apply_bracket!: output `out` of element type Float32 cannot hold Float64" VM.apply_bracket!(
                out2_narrow, sdist2.coefficients, sdist2.coefficients, landau2)
            @test out2_narrow == out2_narrow_ref
            @test_throws r"^ArgumentError: assemble_bracket_matrix!: output `L` of element type Float32 cannot hold Float64" VM.assemble_bracket_matrix!(
                L2_narrow, sdist2.coefficients, landau2)
            @test L2_narrow == L2_narrow_ref
            @test_throws r"^ArgumentError: entropy_gradient!: output `∇S` of element type Float32 cannot hold Float64" VM.entropy_gradient!(
                out2_narrow, sdist2.coefficients, landau2)
            @test out2_narrow == out2_narrow_ref
            @test_throws r"^ArgumentError: collisional_vectorfield!: output `f̂̇` of element type Float32 cannot hold Float64" VM.collisional_vectorfield!(
                out2_narrow, sdist2.coefficients, landau2)
            @test out2_narrow == out2_narrow_ref
        end

        # Accepted-state validation rejects an accepted invalid state without mutating coefficients
        sdist_acc = _make_sdist_1d(T, 8, -4, 4, 2)
        _project_l2!(sdist_acc, _bimodal_1d)
        qt_acc = _quad_tables(sdist_acc)
        fv_acc = vec(transpose(qt_acc.Φ) * sdist_acc.coefficients)
        cap_acc = T(2) * maximum(abs, fv_acc)
        mob_cap(y) = abs(y) < cap_acc ? abs(y) : zero(y)
        mlb_acc = MetriplecticLenardBernstein(
            sdist_acc, CollisionEntropy(sdist_acc); mobility = mob_cap)
        ḟ_acc = similar(sdist_acc.coefficients)
        VM.collisional_vectorfield!(ḟ_acc, sdist_acc.coefficients, mlb_acc)
        ḟv_acc = vec(transpose(qt_acc.Φ) * ḟ_acc)
        # Pick h so every quadrature node of vn + h * ḟ exceeds cap_acc, making n_μ(m) == 0
        h_acc = T(10) * cap_acc / minimum(abs, ḟv_acc)
        saved_acc = copy(sdist_acc.coefficients)
        abstol_acc = T(2) * h_acc * max(norm(ḟ_acc, Inf), one(T))
        @test_throws r"^DomainError with .*:.*mobility-weighted mass n_μ"s discrete_gradient_step!(
            mlb_acc, h_acc; abstol = abstol_acc, gradient = AVFGradient(5))
        @test sdist_acc.coefficients == saved_acc
        @test_throws r"^DomainError with .*:.*log\|f_s\| is undefined"s VM._validate_accepted_state!(
            zeros(T, size(sdist2)), landau2)

        # Invalid Δt, abstol, reltol, max_iters refuse without mutating distribution.coefficients
        saved1 = copy(sdist1.coefficients)
        for bad_dt in (zero(T), -T(0.1), T(NaN), T(Inf))
            @test_throws r"^ArgumentError: Δt must be finite and positive" discrete_gradient_step!(
                mlb1, bad_dt; abstol = T(1e-5))
            @test_throws r"^ArgumentError: CollisionIntegrator: Δt must be finite and positive" CollisionIntegrator(
                mlb1, bad_dt)
        end
        @test_throws r"^ArgumentError: abstol must be finite and positive" discrete_gradient_step!(
            mlb1, T(0.1); abstol = zero(T))
        @test_throws r"^ArgumentError: abstol must be finite and positive" discrete_gradient_step!(
            mlb1, T(0.1); abstol = -T(1e-5))
        @test_throws r"^ArgumentError: max_iters must be at least 1" discrete_gradient_step!(
            mlb1, T(0.1); abstol = T(1e-5), max_iters = 0)
        @test_throws r"^ArgumentError: CollisionIntegrator: reltol must be finite and non-negative" CollisionIntegrator(
            mlb1, T(0.1); reltol = -T(1e-5))
        @test_throws r"^ArgumentError: CollisionIntegrator: max_iters must be at least 1" CollisionIntegrator(
            mlb1, T(0.1); max_iters = 0)
        @test sdist1.coefficients == saved1

        # Non-converging step leaves coefficients, step_count, and t untouched
        integ_nc = CollisionIntegrator(mlb1, T(0.5); abstol = eps(T) / 100, max_iters = 1)
        @test_throws r"^the discrete gradient iteration did not converge" step!(
            integ_nc)
        @test sdist1.coefficients == saved1
        @test integ_nc.step_count == 0
        @test integ_nc.t == zero(T)

        # Non-finite initial state in distribution.coefficients throws DomainError without mutating
        sdist_nan = _make_sdist_1d(T, 6, -4, 4, 2)
        _project_l2!(sdist_nan, _bimodal_1d)
        sdist_nan.coefficients[1] = T(NaN)
        mlb_nan = MetriplecticLenardBernstein(sdist_nan, CollisionEntropy(sdist_nan))
        saved_nan = copy(sdist_nan.coefficients)
        @test_throws r"^DomainError with .*:.*spline coefficient array contains non-finite"s discrete_gradient_step!(
            mlb_nan, T(0.1); abstol = T(1e-5))
        @test isequal(sdist_nan.coefficients, saved_nan)
    end
end
