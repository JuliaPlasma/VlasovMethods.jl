import ForwardDiff
import GeometricSolvers
using LinearAlgebra
using Base.CoreLogging: NullLogger, with_logger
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

# Smallest value of `f_h` at the quadrature nodes. The entropy gradient `1 + log|f_h|` is singular
# where `f_h` vanishes, so a stepping fixture keeps `f_h` positive at every node.
_min_node_value(qt, f̂) = minimum(transpose(qt.Φ) * vec(f̂))

# ------------------------------------------------------------------------------
# Rounding bounds of one collision step
# ------------------------------------------------------------------------------
#
# A step sets f̂⁺ = f̂ + h ḟ, ḟ = σ y, M y = z, z = 𝕃(f̂_m) J, where f̂_m = (f̂ + x) / 2 at the
# iterate x the solver stops at, and σ is the scalar of the model (−ν n_μ, −ν n_μ² / θ_μ or −ν).
# A conserved moment is m(f̂) = cᵀ f̂ with c = M c̄, and c̄ the coordinates of
# φ ∈ {1, v_c, |v|² / 2}. Since c̄ᵀ 𝕃 = 0 for every weight vector, m(f̂⁺) − m(f̂) = h σ c̄ᵀ z is
# zero in exact arithmetic for any x. The tests evaluate m exactly, in BigFloat, so the drift is
# the rounding of the step, with u = eps(T) / 2 and γₙ = n u / (1 − n u):
#   (i)   the update fl(fl(h ḟᵢ) + f̂ᵢ) and the product fl(σ yᵢ):  u Σ |cᵢ| (|f̂⁺ᵢ| + 2 |Δᵢ|),
#         Δ = f̂⁺ − f̂;
#   (ii)  the mass solve, a banded Cholesky solve of bandwidth p per axis, with backward error
#         |δM| ≤ γ_{3p+4} RᵀR per axis, where RᵀR = M because a B-spline mass matrix is totally
#         positive, and one rounding of the entries of M:  γ_{d(3p+4)+1} |c̄|ᵀ M |Δ|;
#   (iii) the bracket z = 𝕃 J along its longest chain of N operations:  h |σ| γ_N |c̄|ᵀ Z, where
#         `_bracket_abs` returns Z, the same evaluation in absolute values, with σ and N.
# The unit of a drift is eps(T) S, S = Σ_a |w_a φ(v_a)| (Φᵀ |f̂|)_a.

_γn(n, ::Type{T}) where {T} = (u = eps(T) / 2; n * u / (1 - n * u))

function _big_mass_solve(sdist::SplineDistribution{<:Any, <:Any, 1}, ck::Vector{BigFloat})
    Mb = BigFloat.(Matrix(mass_matrix(sdist.quadrature)))
    return Mb \ ck
end

function _big_mass_solve(sdist::SplineDistribution{<:Any, <:Any, 2}, ck::Vector{BigFloat})
    q1, q2 = quadratures(sdist.quadrature)
    M1 = BigFloat.(Matrix(mass_matrix(q1)))
    M2 = BigFloat.(Matrix(mass_matrix(q2)))
    C = reshape(ck, size(M1, 1), size(M2, 1))
    return vec((M1 \ C) / transpose(M2))
end

# The moment vectors c and c̄ of {1, v_c, |v|² / 2} in BigFloat, from the tables of `sdist`,
# and the Float64 tables of the absolute evaluations.
function _moment_data(sdist)
    qt = _quad_tables(sdist)
    d = length(qt.pts[1])
    Φb = BigFloat.(Matrix(qt.Φ))
    wb = BigFloat.(qt.w)
    pb = [BigFloat.(collect(p)) for p in qt.pts]
    φs = [fill(one(BigFloat), length(wb)), [getindex.(pb, c) for c in 1:d]...,
        [sum(abs2, p) / 2 for p in pb]]
    c = [Φb * (wb .* φ) for φ in φs]
    M64 = if sdist isa SplineDistribution{<:Any, <:Any, 1}
        Float64.(Matrix(mass_matrix(sdist.quadrature)))
    else
        q1, q2 = quadratures(sdist.quadrature)
        kron(Float64.(Matrix(mass_matrix(q2))), Float64.(Matrix(mass_matrix(q1))))
    end
    Dabs = [abs.(Float64.(Dc)) for Dc in qt.D]
    return (; qt, d, Q = length(wb), M = length(sdist), φs = [Float64.(φ) for φ in φs], c,
        c̄ = [_big_mass_solve(sdist, ck) for ck in c], M64, Dabs,
        Φ64 = Float64.(Matrix(qt.Φ)), w64 = Float64.(qt.w),
        p64 = [Float64.(collect(p)) for p in qt.pts],
        kD = maximum(count(!iszero, Dabs[1]; dims = 1)),
        nsupp = maximum(count(!iszero, Dabs[1]; dims = 2)),
        kΦ = maximum(count(!iszero, qt.Φ; dims = 1)))
end

# MetriplecticLenardBernstein, `_apply_normalized_lb!` with s̃ = s / n_μ. N counts θ_μ and u_μ
# (sums of Q terms, Q + d + 4), g₀ and g₁ (d n_supp + 3), the dots g₀ᵀJ and g₁ᵀJ (M + 2), DᵀJ
# (k_D), the scatter of D (θ s̃ DᵀJ) over c with the d + 1 rank terms (d n_supp + d + 1), and the
# rounded tables Φ, D, w, v (4). The bound of u_μ enters through |v_c| + |u_c|.
function _bracket_abs(md, model::MetriplecticLenardBernstein, f̂m, J)
    s = md.w64 .* abs.(transpose(md.Φ64) * Float64.(vec(f̂m)))
    n = sum(s)
    s̃ = s ./ n
    d = md.d
    Jabs = abs.(Float64.(vec(J)))
    u = [sum(s̃ .* getindex.(md.p64, c)) for c in 1:d]
    θ = sum(s̃[a] * sum(abs2, md.p64[a] .- u) for a in eachindex(s̃)) / d
    Z = zeros(md.M)
    G1 = zeros(md.M)
    for c in 1:d
        Dc = md.Dabs[c]
        Z .+= Dc * (θ .* s̃ .* (transpose(Dc) * Jabs))
        G0 = Dc * s̃
        Z .+= θ .* G0 .* dot(G0, Jabs)
        G1 .+= Dc * (s̃ .* (abs.(getindex.(md.p64, c)) .+ abs(u[c])))
    end
    Z .+= G1 .* dot(G1, Jabs) ./ d
    σ = model.bracket isa DoughertyBracket ? model.ν * n : model.ν * n^2 / θ
    N = md.Q + md.M + 2d * md.nsupp + md.kD + 2d + 14
    return Z, abs(Float64(σ)), N
end

# 2D Landau, `_apply_spline_landau_sparsified!`. N counts DᵀJ (k_D), s g (1), the kernel U
# (16: |u|^(γ+2), ûûᵀ, I − ûûᵀ), A and K (sums of Q terms of 3 operations, Q + 3), the flux (4),
# D₁ flux₁ + D₂ flux₂ (2 n_supp), and the rounded tables (4).
function _bracket_abs(md, model::Landau, f̂m, J)
    s = md.w64 .* abs.(transpose(md.Φ64) * Float64.(vec(f̂m)))
    Jabs = abs.(Float64.(vec(J)))
    g1 = transpose(md.Dabs[1]) * Jabs
    g2 = transpose(md.Dabs[2]) * Jabs
    F1 = zeros(md.Q)
    F2 = zeros(md.Q)
    for a in 1:(md.Q)
        A11 = A12 = A22 = K1 = K2 = 0.0
        pa = SVector{2}(md.p64[a])
        for b in 1:(md.Q)
            b == a && continue
            U = VM.kernel(pa, SVector{2}(md.p64[b]), model.γ)
            u11, u12, u22 = abs(U[1, 1]), abs(U[1, 2]), abs(U[2, 2])
            A11 += s[b] * u11
            A12 += s[b] * u12
            A22 += s[b] * u22
            K1 += s[b] * (u11 * g1[b] + u12 * g2[b])
            K2 += s[b] * (u12 * g1[b] + u22 * g2[b])
        end
        F1[a] = s[a] * (A11 * g1[a] + A12 * g2[a] + K1)
        F2[a] = s[a] * (A12 * g1[a] + A22 * g2[a] + K2)
    end
    Z = md.Dabs[1] * F1 .+ md.Dabs[2] * F2
    return Z, abs(Float64(model.ν)), md.Q + 2 * md.nsupp + md.kD + 28
end

# J = M⁻¹ ∇̄S(f̂, f̂⁺) of a discrete-gradient step, or M⁻¹ ∇S((f̂ + f̂⁺) / 2) of a midpoint step.
# The step evaluates J at its last iterate x, and ‖x − f̂⁺‖∞ ≤ abstol changes Z only at that order.
function _step_J(md, model, f̂0, f̂1; gradient = nothing)
    g = similar(f̂0)
    if gradient === nothing
        VM.entropy_gradient!(g, (f̂0 .+ f̂1) ./ 2, model)
    else
        VM.discrete_gradient!(g, f̂0, f̂1, model, gradient)
    end
    return md.M64 \ Float64.(vec(g))
end

# The drift of each moment over the step f̂0 → f̂1 and its bound, both in units of eps(T) S. The
# control adds the polynomial 1 + Σ_c v_c + |v|² / 2, scaled to ‖Δ‖∞, to the increment: its drift
# must exceed the same bound.
function _drift_check(md, model, f̂0::AbstractArray{T}, f̂1, h, J) where {T}
    u = eps(T) / 2
    p = round(Int, md.kD^(1 / md.d)) - 1
    Δb = BigFloat.(vec(f̂1)) .- BigFloat.(vec(f̂0))
    Δ = abs.(Float64.(Δb))
    Z, σ, N = _bracket_abs(md, model, (Float64.(f̂0) .+ Float64.(f̂1)) ./ 2, J)
    a0 = transpose(md.Φ64) * abs.(Float64.(vec(f̂0)))
    f1abs = abs.(Float64.(vec(f̂1)))
    poly = Float64.(sum(md.c̄))
    Δc = maximum(Δ) / maximum(abs, poly) .* poly
    K = length(md.c)
    drift, bound, control = zeros(K), zeros(K), zeros(K)
    for k in 1:K
        ck = abs.(Float64.(md.c[k]))
        c̄k = abs.(Float64.(md.c̄[k]))
        S = sum(abs.(md.w64 .* md.φs[k]) .* a0)
        B = u * (dot(ck, f1abs) + 2 * dot(ck, Δ)) +
            _γn(md.d * (3p + 4) + 1, T) * dot(c̄k, md.M64 * Δ) +
            h * σ * _γn(N, T) * dot(c̄k, Z)
        drift[k] = Float64(abs(dot(md.c[k], Δb))) / (eps(T) * S)
        bound[k] = B / (eps(T) * S)
        control[k] = abs(dot(Float64.(md.c[k]), Δb .+ Δc)) / (eps(T) * S)
    end
    return (; drift, bound, control)
end

# The discrete H-identity of a Gonzalez step: S(f̂⁺) − S(f̂) = ∇̄Sᵀ (f̂⁺ − f̂) with
# ∇̄S = ∇̄S(f̂, f̂⁺). The solver stops at x with f̂⁺ = f̂ + h F(x) and ‖x − f̂⁺‖∞ = residual, where
# F(x) = −ν M⁻¹ 𝕃((f̂ + x) / 2) M⁻¹ ∇̄S(f̂, x). The prediction dS = h ∇̄Sᵀ F(f̂⁺) therefore misses
# by h ∇̄Sᵀ (F(x) − F(f̂⁺)) ≈ g_φᵀ (x − f̂⁺) ≤ ‖g_φ‖₁ residual, with g_φ the ForwardDiff gradient
# of x ↦ h ∇̄Sᵀ F(x) at f̂⁺, a first-order Lipschitz estimate. Rounding adds four evaluations of
# S_h (two here, two inside ∇̄S), each Φᵀ f̂ (k_Φ terms) and a sum of Q terms:
# 4 γ_{Q+k_Φ+4} max Σ_a |w_a f_a log|f_a||; the product ∇S(f̂_m)ᵀ Δ inside ∇̄S:
# 2 γ_{M+Q+k_Φ+4} |∇S|ᵀ |Δ|; and the prediction h ν J̄ᵀ 𝕃 J̄: h ν (2 γ_N |J̄|ᵀ Z + γ_M |J̄|ᵀ |𝕃 J̄|).
# The control evaluates 𝕃 at f̂ instead of the midpoint.
function _h_identity_check(md, model, f̂0::AbstractArray{T}, f̂1, h, ν, residual) where {T}
    sz = size(f̂0)
    ∇̄S = similar(f̂0)
    VM.discrete_gradient!(∇̄S, f̂0, f̂1, model, GonzalezGradient())
    J̄ = reshape(md.qt.Mmat \ vec(∇̄S), sz)
    f̂m = (f̂0 .+ f̂1) ./ 2
    LJ̄ = similar(J̄)
    VM.apply_bracket!(LJ̄, f̂m, J̄, model)
    S0 = VM.entropy_value(f̂0, model)
    S1 = VM.entropy_value(f̂1, model)
    gap = abs((S1 - S0) + h * ν * dot(vec(J̄), vec(LJ̄)))
    LJc = similar(J̄)
    VM.apply_bracket!(LJc, f̂0, J̄, model)
    control = abs((S1 - S0) + h * ν * dot(vec(J̄), vec(LJc)))

    ∇̄v = vec(∇̄S)
    function φ(x)
        D = eltype(x)
        xa = reshape(x, sz)
        f0d = D.(f̂0)
        gd = similar(xa)
        VM.discrete_gradient!(gd, f0d, xa, model, GonzalezGradient())
        Md = D.(md.qt.Mmat)
        Jd = reshape(Md \ vec(gd), sz)
        Ld = similar(Jd)
        VM.apply_bracket!(Ld, (f0d .+ xa) ./ 2, Jd, model)
        return h * dot(∇̄v, -ν .* (Md \ vec(Ld)))
    end
    lipschitz = sum(abs, ForwardDiff.gradient(φ, vec(f̂1))) * residual

    fv0 = transpose(md.Φ64) * Float64.(vec(f̂0))
    fv1 = transpose(md.Φ64) * Float64.(vec(f̂1))
    E = max(sum(abs.(md.w64 .* fv0 .* log.(abs.(fv0)))),
        sum(abs.(md.w64 .* fv1 .* log.(abs.(fv1)))))
    NS = md.Q + md.kΦ + 4
    Z, _, N = _bracket_abs(md, model, Float64.(f̂m), J̄)
    ∇Sm = similar(f̂0)
    VM.entropy_gradient!(∇Sm, f̂m, model)
    Δ = abs.(Float64.(vec(f̂1)) .- Float64.(vec(f̂0)))
    Jabs = abs.(Float64.(vec(J̄)))
    rounding = 4 * _γn(NS, T) * E +
               2 * _γn(md.M + NS, T) * dot(abs.(Float64.(vec(∇Sm))), Δ) +
               h * abs(ν) *
               (2 * _γn(N, T) * dot(Jabs, Z) +
                _γn(md.M, T) * dot(Jabs, abs.(Float64.(vec(LJ̄)))))
    return (; gap, bound = lipschitz + rounding, lipschitz, rounding, control)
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

    @testset "Resolved Maxwell-molecule isotropisation rate, 12×12 and 24×24 (Float64)" begin
        function _isotropisation_rates(n, ν)
            sdist = _make_sdist_2d(Float64, n, n, -3.5, 3.5, 2)
            _project_l2!(sdist,
                v -> _shifted_rot_bimax(v; u0 = SVector(0.35, -0.25),
                    ϕ = π / 5, σ1² = 0.5, σ2² = 0.3, floor = 0.0))
            qt = _quad_tables(sdist)
            f̂ = copy(sdist.coefficients)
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

            return (-(dT11 - dT22) / (T11 - T22), -dT12 / T12, n_m)
        end

        for ν in (1.0, 0.7)
            λd_c, λo_c, n_c = _isotropisation_rates(12, ν)
            λd_f, λo_f, n_f = _isotropisation_rates(24, ν)
            # Anisotropy decays (a flipped sign would amplify it)
            @test λd_c > 0 && λo_c > 0 && λd_f > 0 && λo_f > 0
            # The rates converge to 8 ν n under refinement. The p = 2 basis reproduces the
            # quadratic moments exactly, so a rate errs only through f_h and ∇(log f_h), whose
            # errors are O(h³) and O(h²): halving h divides the error of a rate by at least 4.
            rel(λ, λ_ref) = abs(λ - λ_ref) / λ_ref
            @test rel(λd_f, 8ν * n_f) < rel(λd_c, 8ν * n_c) / 4
            @test rel(λo_f, 8ν * n_f) < rel(λo_c, 8ν * n_c) / 4
            # Wrong-rate control: the same test against 4 ν n fails
            @test !(rel(λd_f, 4ν * n_f) < rel(λd_c, 4ν * n_c) / 4)
            @test !(rel(λo_f, 4ν * n_f) < rel(λo_c, 4ν * n_c) / 4)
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
            nsteps = T === Float64 ? 4 : 1

            for (grad_name, grad) in (("AVF-5", AVFGradient(5)),
                ("Gonzalez", GonzalezGradient()))
                for bracket in (DoughertyBracket(), JeyakumarBracket())
                    sdist = _make_sdist_1d(T, 16, -5, 5, 3)
                    _project_l2!(sdist, f_init)
                    md = _moment_data(sdist)
                    model = MetriplecticLenardBernstein(sdist, CollisionEntropy(sdist);
                        ν = T(0.8), bracket = bracket)

                    S_prev = VM.entropy_value(sdist.coefficients, model)
                    f0 = copy(sdist.coefficients)

                    dt = T(0.1)
                    integ = CollisionIntegrator(model, dt;
                        scheme = DiscreteGradientScheme(grad), abstol = abstol)
                    for step in 1:nsteps
                        f_before = copy(sdist.coefficients)
                        res = step!(integ)
                        @test res.residual ≤ abstol
                        @test eltype(sdist.coefficients) === T
                        S_cur = VM.entropy_value(sdist.coefficients, model)
                        @test S_cur < S_prev
                        S_prev = S_cur
                        chk = _drift_check(md, model, f_before, sdist.coefficients, dt,
                            _step_J(
                                md, model, f_before, sdist.coefficients; gradient = grad))
                        @test all(chk.drift .≤ chk.bound)
                        @test all(chk.control .> chk.bound)
                    end
                    @test sdist.coefficients != f0
                end
            end
        end

        # discrete_gradient_step! direct call, GMRES Newton, MidpointScheme, and run!
        sdist = _make_sdist_1d(Float64, 16, -5, 5, 3)
        _project_l2!(sdist, f_init)
        md = _moment_data(sdist)
        model = MetriplecticLenardBernstein(sdist, CollisionEntropy(sdist); ν = 0.8)
        S0 = VM.entropy_value(sdist.coefficients, model)
        f0 = copy(sdist.coefficients)

        res = discrete_gradient_step!(model, 0.15; abstol = 1e-12,
            method = GeometricSolvers.Newton(;
                linsolve = GeometricSolvers.GMRES(; maxiter = 60, restart = 30),
                globalization = GeometricSolvers.Backtracking()))
        @test res.residual ≤ 1e-12
        @test sdist.coefficients != f0
        S1 = VM.entropy_value(sdist.coefficients, model)
        chk = _drift_check(md, model, f0, sdist.coefficients, 0.15,
            _step_J(md, model, f0, sdist.coefficients; gradient = AVFGradient(5)))
        @test all(chk.drift .≤ chk.bound)
        @test all(chk.control .> chk.bound)
        @test S1 < S0

        # CollisionIntegrator with MidpointScheme and run!, one step per call
        sdist_mid = _make_sdist_1d(Float64, 16, -5, 5, 3)
        _project_l2!(sdist_mid, f_init)
        m_mid = MetriplecticLenardBernstein(sdist_mid, CollisionEntropy(sdist_mid); ν = 0.8)
        integ_mid = CollisionIntegrator(m_mid, 0.05; scheme = MidpointScheme(), abstol = 1e-12)
        for _ in 1:2
            f_before = copy(sdist_mid.coefficients)
            run!(integ_mid, 1)
            chk = _drift_check(md, m_mid, f_before, sdist_mid.coefficients, 0.05,
                _step_J(md, m_mid, f_before, sdist_mid.coefficients))
            @test all(chk.drift .≤ chk.bound)
            @test all(chk.control .> chk.bound)
        end
        @test integ_mid.step_count == 2
        @test VM.entropy_value(sdist_mid.coefficients, m_mid) < S0
    end

    @testset "2D spline MetriplecticLenardBernstein discrete-gradient step (Float32 & Float64)" begin
        for T in (Float64, Float32)
            abstol = T === Float64 ? 1e-12 : 1.0f-5
            sdist = _make_sdist_2d(T, 4, 4, -3.2, 3.2, 2)
            _project_l2!(sdist,
                v -> _shifted_rot_bimax(v; u0 = SVector(0.2, -0.15),
                    ϕ = π / 5, σ1² = 0.5, σ2² = 0.3, floor = 0.1))
            md = _moment_data(sdist)
            @test _min_node_value(md.qt, sdist.coefficients) > 0
            model = MetriplecticLenardBernstein(sdist, CollisionEntropy(sdist); ν = T(0.8))
            S0 = VM.entropy_value(sdist.coefficients, model)
            f0 = copy(sdist.coefficients)

            res = discrete_gradient_step!(model, T(0.05); abstol = abstol)
            @test res.residual ≤ abstol
            @test eltype(sdist.coefficients) === T
            @test sdist.coefficients != f0
            S1 = VM.entropy_value(sdist.coefficients, model)
            chk = _drift_check(md, model, f0, sdist.coefficients, 0.05,
                _step_J(md, model, f0, sdist.coefficients; gradient = AVFGradient(5)))
            @test all(chk.drift .≤ chk.bound)
            @test all(chk.control .> chk.bound)
            @test S1 < S0
        end
    end

    @testset "2D spline Landau discrete-gradient stepping (Float64 γ ∈ {0, -3} & Float32)" begin
        f_2d(v) = exp(-0.5 * ((v[1] - 0.2)^2 / 0.5 + (v[2] + 0.15)^2 / 0.3)) /
                  (2π * sqrt(0.15)) + 0.1

        for γ in (0, -3)
            for grad in (GonzalezGradient(), AVFGradient(5))
                sdist = _make_sdist_2d(Float64, 5, 5, -3.2, 3.2, 2)
                _project_l2!(sdist, f_2d)
                md = _moment_data(sdist)
                @test _min_node_value(md.qt, sdist.coefficients) > 0
                model = Landau(sdist, CollisionEntropy(sdist);
                    γ = γ, ν = 0.8, formulation = :sparsified)
                S_prev = VM.entropy_value(sdist.coefficients, model)
                f_prev = copy(sdist.coefficients)

                integ = CollisionIntegrator(model, 0.04;
                    scheme = DiscreteGradientScheme(grad), abstol = 1e-12)
                for _ in 1:3
                    f_before = copy(sdist.coefficients)
                    res = step!(integ)
                    @test res.residual ≤ 1e-12
                    S_cur = VM.entropy_value(sdist.coefficients, model)
                    @test S_cur < S_prev
                    chk = _drift_check(md, model, f_before, sdist.coefficients, 0.04,
                        _step_J(md, model, f_before, sdist.coefficients; gradient = grad))
                    @test all(chk.drift .≤ chk.bound)
                    @test all(chk.control .> chk.bound)

                    if grad isa GonzalezGradient
                        hchk = _h_identity_check(md, model, f_before, sdist.coefficients,
                            0.04, 0.8, res.residual)
                        @test hchk.gap ≤ hchk.bound
                        @test hchk.control > hchk.bound
                    end
                    S_prev = S_cur
                end
                @test sdist.coefficients != f_prev
            end
        end

        # Float32 single-step conservation check for 2D spline Landau
        sdist32 = _make_sdist_2d(Float32, 5, 5, -3.2, 3.2, 2)
        _project_l2!(sdist32, f_2d)
        md32 = _moment_data(sdist32)
        @test _min_node_value(md32.qt, sdist32.coefficients) > 0
        m32 = Landau(sdist32, CollisionEntropy(sdist32);
            γ = 0, ν = 0.8f0, formulation = :sparsified)
        S0_32 = VM.entropy_value(sdist32.coefficients, m32)
        f0_32 = copy(sdist32.coefficients)
        res32 = discrete_gradient_step!(m32, 0.04f0; abstol = 1.0f-5)
        @test res32.residual ≤ 1.0f-5
        @test eltype(sdist32.coefficients) === Float32
        @test sdist32.coefficients != f0_32
        S1_32 = VM.entropy_value(sdist32.coefficients, m32)
        chk32 = _drift_check(md32, m32, f0_32, sdist32.coefficients, 0.04,
            _step_J(md32, m32, f0_32, sdist32.coefficients; gradient = AVFGradient(5)))
        @test all(chk32.drift .≤ chk32.bound)
        @test all(chk32.control .> chk32.bound)
        @test S1_32 < S0_32

        # :dense Landau discrete-gradient step agrees with :sparsified
        sdist_d = _make_sdist_2d(Float64, 5, 5, -3.2, 3.2, 2)
        _project_l2!(sdist_d, f_2d)
        sdist_s = _make_sdist_2d(Float64, 5, 5, -3.2, 3.2, 2)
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
            md_m2 = _moment_data(sd_m2)
            @test _min_node_value(md_m2.qt, sd_m2.coefficients) > 0
            mod_m2 = mk_model(sd_m2)
            S0_m2 = VM.entropy_value(sd_m2.coefficients, mod_m2)
            integ_m2 = CollisionIntegrator(mod_m2, 0.04; scheme = MidpointScheme(), abstol = 1e-12)
            for _ in 1:2
                f_before = copy(sd_m2.coefficients)
                run!(integ_m2, 1)
                chk = _drift_check(md_m2, mod_m2, f_before, sd_m2.coefficients, 0.04,
                    _step_J(md_m2, mod_m2, f_before, sd_m2.coefficients))
                @test all(chk.drift .≤ chk.bound)
                @test all(chk.control .> chk.bound)
            end
            @test integ_m2.step_count == 2
            @test VM.entropy_value(sd_m2.coefficients, mod_m2) < S0_m2
        end
    end

    @testset "Preconditioned GMRES stepping on M > 128 meshes (1D MLB, 2D MLB, 2D Landau)" begin
        # 1D MLB M = 152 (> 128) with stiff dt = 0.1
        sd1_big = _make_sdist_1d(Float64, 150, -5, 5, 2)
        @test length(sd1_big) == 152
        _project_l2!(sd1_big, v -> exp(-0.5 * (v - 1)^2) + 0.5 * exp(-0.5 * (v + 1)^2) +
                                   0.02)
        md1_big = _moment_data(sd1_big)
        mlb1_big = MetriplecticLenardBernstein(sd1_big, CollisionEntropy(sd1_big); ν = 1.0)
        @test mlb1_big.solver.method.members[2].linsolve isa GeometricSolvers.GMRES
        @test mlb1_big.solver.method.members[2].linsolve.preconditioner isa
              VM._SplineStiffnessPreconditioner
        S0_1 = VM.entropy_value(sd1_big.coefficients, mlb1_big)
        f0_1 = copy(sd1_big.coefficients)
        integ1_big = CollisionIntegrator(mlb1_big, 0.1; abstol = 1e-11)
        res1_big = step!(integ1_big)
        @test res1_big.residual ≤ 1e-11
        chk1 = _drift_check(md1_big, mlb1_big, f0_1, sd1_big.coefficients, 0.1,
            _step_J(
                md1_big, mlb1_big, f0_1, sd1_big.coefficients; gradient = AVFGradient(5)))
        @test all(chk1.drift .≤ chk1.bound)
        @test all(chk1.control .> chk1.bound)
        @test VM.entropy_value(sd1_big.coefficients, mlb1_big) < S0_1

        # 2D MLB 12×12 (M = 196 > 128) with dt = 0.1
        sd2_big = _make_sdist_2d(Float64, 12, 12, -5, 5, 2)
        @test length(sd2_big) == 196
        _project_l2!(sd2_big,
            v -> exp(-0.5 * ((v[1] - 1)^2 + v[2]^2) / 0.5) +
                 exp(-0.5 * ((v[1] + 1)^2 + v[2]^2) / 0.5) + 0.02)
        md2_big = _moment_data(sd2_big)
        mlb2_big = MetriplecticLenardBernstein(sd2_big, CollisionEntropy(sd2_big); ν = 1.0)
        S0_2 = VM.entropy_value(sd2_big.coefficients, mlb2_big)
        f0_2 = copy(sd2_big.coefficients)
        res2_big = discrete_gradient_step!(mlb2_big, 0.1; abstol = 1e-10)
        @test res2_big.residual ≤ 1e-10
        chk2 = _drift_check(md2_big, mlb2_big, f0_2, sd2_big.coefficients, 0.1,
            _step_J(
                md2_big, mlb2_big, f0_2, sd2_big.coefficients; gradient = AVFGradient(5)))
        @test all(chk2.drift .≤ chk2.bound)
        @test all(chk2.control .> chk2.bound)
        @test VM.entropy_value(sd2_big.coefficients, mlb2_big) < S0_2

        # 2D Landau 12×12 (M = 196 > 128) with γ = -3 (dt = 0.1) and γ = 0 (dt = 0.01)
        for (γ_big, dt_big) in ((-3, 0.1), (0, 0.01))
            sdL_big = _make_sdist_2d(Float64, 12, 12, -5, 5, 2)
            _project_l2!(sdL_big,
                v -> exp(-0.5 * (v[1]^2 + v[2]^2)) +
                     0.3 * exp(-((v[1] - 1.2)^2 + v[2]^2)) + 0.02)
            mdL_big = _moment_data(sdL_big)
            lan_big = Landau(sdL_big, CollisionEntropy(sdL_big);
                γ = γ_big, ν = 1.0, formulation = :sparsified)
            @test lan_big.solver.method.members[2].linsolve isa GeometricSolvers.GMRES
            @test lan_big.solver.method.members[2].linsolve.preconditioner isa
                  VM._SplineStiffnessPreconditioner
            S0_L = VM.entropy_value(sdL_big.coefficients, lan_big)
            f0_L = copy(sdL_big.coefficients)
            integL = CollisionIntegrator(lan_big, dt_big)
            resL = step!(integL)
            @test resL.residual ≤ integL.abstol
            chkL = _drift_check(mdL_big, lan_big, f0_L, sdL_big.coefficients, dt_big,
                _step_J(mdL_big, lan_big, f0_L, sdL_big.coefficients;
                    gradient = AVFGradient(5)))
            @test all(chkL.drift .≤ chkL.bound)
            @test all(chkL.control .> chkL.bound)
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
            function _warm_mp_alloc(integ::IT, nwarm::Int) where {IT}
                for _ in 1:nwarm
                    step!(integ)
                end
                return @allocated step!(integ)
            end
            function _warm_dg_residual_alloc(y::Y, x::X, p::P) where {Y, X, P}
                VM._dg_residual!(y, x, p)
                return @allocated VM._dg_residual!(y, x, p)
            end

            function _run_mp_ext6(model, dt::S, atol::S;
                    extrapolate::Bool = true) where {S}
                vn = VM.state_array(model)
                integ = CollisionIntegrator(model, dt;
                    scheme = MidpointScheme(), abstol = atol, extrapolate = extrapolate)
                exps = Int[]
                guesses = Vector{typeof(copy(vn))}()
                states = Vector{typeof(copy(vn))}()
                for _ in 1:6
                    e_b = VM._spline_step_scale_exponent(vn, model)
                    res = step!(integ)
                    @test res.residual ≤ atol
                    @test all(isfinite, vn)
                    push!(exps, e_b)
                    push!(guesses, ldexp.(integ.guess, e_b))
                    push!(states, copy(vn))
                end
                return (; exps, guesses, states, integ)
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
                sc_mp_ext = T === Float64 ? 1e160 : T(1.0f20)
                for (sc_m, ext_m, nwarm_m) in (
                    (one(T), false, 1),
                    (one(T), true, 4),
                    (sc_mp_ext, false, 1),
                    (sc_mp_ext, true, 4))
                    sd_mp_a = _make_sdist_1d(T, 6, -3.5, 3.5, 2)
                    sd_mp_a.coefficients .= sc_m
                    sd_mp_a.coefficients[1] *= T(2)
                    mlb_mp_a = MetriplecticLenardBernstein(
                        sd_mp_a, CollisionEntropy(sd_mp_a))
                    integ_mp_a = CollisionIntegrator(mlb_mp_a, T(0.01);
                        scheme = MidpointScheme(), abstol = abstol * sc_m,
                        extrapolate = ext_m)
                    @test _warm_mp_alloc(integ_mp_a, nwarm_m) ≤ 1024
                end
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

                # 2D M > 128 (12×12, M = 196) GMRES warm step and preconditioner allocations
                function _warm_precond_alloc(z::V, P::PT, v::V) where {V, PT}
                    GeometricSolvers.apply_preconditioner!(z, P, v)
                    return @allocated GeometricSolvers.apply_preconditioner!(z, P, v)
                end
                abstol_big = T === Float64 ? 1e-10 : T(1e-4)
                dt_big = T(0.1)
                sd2m_big = _make_sdist_2d(T, 12, 12, -5, 5, 2)
                _project_l2!(sd2m_big, v -> _shifted_rot_bimax(v; floor = 0.05))
                mlb2_big = MetriplecticLenardBernstein(
                    sd2m_big, CollisionEntropy(sd2m_big))
                P_big = mlb2_big.solver.method.members[2].linsolve.preconditioner
                v_big = ones(T, length(sd2m_big))
                z_big = similar(v_big)
                @test _warm_precond_alloc(z_big, P_big, v_big) == 0
                @test _warm_dg_step_alloc(mlb2_big, dt_big, abstol_big) ≤ 1024
                sd2m_big_i = _make_sdist_2d(T, 12, 12, -5, 5, 2)
                _project_l2!(sd2m_big_i, v -> _shifted_rot_bimax(v; floor = 0.05))
                integ2m_big = CollisionIntegrator(
                    MetriplecticLenardBernstein(sd2m_big_i, CollisionEntropy(sd2m_big_i)),
                    dt_big; abstol = abstol_big)
                @test _warm_integ_step_alloc(integ2m_big) ≤ 1024

                sd2l_big = _make_sdist_2d(T, 12, 12, -5, 5, 2)
                _project_l2!(sd2l_big, v -> _shifted_rot_bimax(v; floor = 0.05))
                lan2_big = Landau(sd2l_big, CollisionEntropy(sd2l_big); γ = -3)
                @test _warm_dg_step_alloc(lan2_big, dt_big, abstol_big) ≤ 1024
                sd2l_big_i = _make_sdist_2d(T, 12, 12, -5, 5, 2)
                _project_l2!(sd2l_big_i, v -> _shifted_rot_bimax(v; floor = 0.05))
                integ2l_big = CollisionIntegrator(
                    Landau(sd2l_big_i, CollisionEntropy(sd2l_big_i); γ = -3),
                    dt_big; abstol = abstol_big)
                @test _warm_integ_step_alloc(integ2l_big) ≤ 1024
                # Control: allocation barrier detects an allocating call
                _alloc_ctrl(a::A) where {A} = (collect(a); @allocated collect(a))
                @test _alloc_ctrl(v_big) > 0
            end
        end
    end

    @testset "Preconditioner view, overflow guard, and extreme-scale stepping (Float32 & Float64)" begin
        # Preconditioner overflow probe: ν = 1f36, h = 1f5 (Float32, M > 128)
        sd_ov_m = _make_sdist_2d(Float32, 12, 12, -5, 5, 2)
        _project_l2!(sd_ov_m, v -> _shifted_rot_bimax(v; floor = 0.05))
        mlb_ov = MetriplecticLenardBernstein(
            sd_ov_m, CollisionEntropy(sd_ov_m); ν = 1.0f36)
        P_ov_m = mlb_ov.solver.method.members[2].linsolve.preconditioner
        x_ov = vec(copy(sd_ov_m.coefficients))
        p_ov_m = (model = mlb_ov, h = 1.0f5, vn = sd_ov_m.coefficients)
        GeometricSolvers.refresh!(P_ov_m, nothing, x_ov, x_ov, p_ov_m)
        @test all(isfinite, P_ov_m.α)
        z_ov = similar(x_ov)
        GeometricSolvers.apply_preconditioner!(z_ov, P_ov_m, ones(Float32, length(x_ov)))
        @test all(isfinite, z_ov)
        @test !any(isnan, z_ov)

        sd_ov_l = _make_sdist_2d(Float32, 12, 12, -5, 5, 2)
        _project_l2!(sd_ov_l, v -> _shifted_rot_bimax(v; floor = 0.05))
        lan_ov = Landau(sd_ov_l, CollisionEntropy(sd_ov_l); γ = -3, ν = 1.0f36)
        P_ov_l = lan_ov.solver.method.members[2].linsolve.preconditioner
        VM.apply_bracket!(similar(sd_ov_l.coefficients), sd_ov_l.coefficients,
            sd_ov_l.coefficients, lan_ov)
        p_ov_l = (model = lan_ov, h = 1.0f5, vn = sd_ov_l.coefficients)
        GeometricSolvers.refresh!(P_ov_l, nothing, x_ov, x_ov, p_ov_l)
        @test all(isfinite, P_ov_l.α)
        GeometricSolvers.apply_preconditioner!(z_ov, P_ov_l, ones(Float32, length(x_ov)))
        @test all(isfinite, z_ov)
        @test !any(isnan, z_ov)

        function _step_1d_mlb(::Type{S}, sc::S, bracket, grad, mode::Symbol;
                bc = Free(), dt::S = S(0.01), atol::S = S(1e-4) * sc) where {S}
            sd = _make_sdist_1d(S, 6, -3.5, 3.5, 2; bc = bc)
            sd.coefficients .= sc
            sd.coefficients[1] *= S(2)
            mlb = MetriplecticLenardBernstein(sd, CollisionEntropy(sd); bracket = bracket)
            dt_eff = bracket isa DoughertyBracket ? dt : dt / sc
            if mode === :dg
                res = discrete_gradient_step!(mlb, dt_eff; abstol = atol, gradient = grad)
            elseif mode === :integ_dg
                integ = CollisionIntegrator(mlb, dt_eff;
                    scheme = DiscreteGradientScheme(grad), abstol = atol)
                res = step!(integ)
            else
                integ = CollisionIntegrator(mlb, dt_eff;
                    scheme = MidpointScheme(), abstol = atol)
                res = step!(integ)
            end
            return res, copy(sd.coefficients), mlb
        end

        function _run_mp_ext6(model, dt::S, atol::S;
                extrapolate::Bool = true) where {S}
            vn = VM.state_array(model)
            integ = CollisionIntegrator(model, dt;
                scheme = MidpointScheme(), abstol = atol, extrapolate = extrapolate)
            exps = Int[]
            guesses = Vector{typeof(copy(vn))}()
            states = Vector{typeof(copy(vn))}()
            for _ in 1:6
                e_b = VM._spline_step_scale_exponent(vn, model)
                res = step!(integ)
                @test res.residual ≤ atol
                @test all(isfinite, vn)
                push!(exps, e_b)
                push!(guesses, ldexp.(integ.guess, e_b))
                push!(states, copy(vn))
            end
            return (; exps, guesses, states, integ)
        end

        for T in (Float32, Float64)
            atol_base = T === Float64 ? 1e-10 : T(1e-4)

            # 2D M > 128 IndexCartesian view-backed SplineDistribution (discrete_gradient_step! & CollisionIntegrator)
            bx = BSplineBasis(UniformMesh(12, T(-5) .. T(5)), 2, Free())
            tp = TensorProductBasis((bx, bx))
            q_tp = TensorProductQuadrature(tp)
            buf1 = [T(exp(-0.5 * ((i - 7)^2 + (j - 7)^2)) + 0.1) for i in 1:20, j in 1:20]
            vview1 = view(buf1, 2:15, 2:15)
            @test IndexStyle(vview1) === IndexCartesian()
            sd_v1 = SplineDistribution(1, 2, tp, q_tp, vview1)
            mlb_v1 = MetriplecticLenardBernstein(sd_v1, CollisionEntropy(sd_v1))
            res_v1 = discrete_gradient_step!(mlb_v1, T(0.1); abstol = atol_base)
            @test res_v1.residual ≤ atol_base
            @test all(isfinite, sd_v1.coefficients)

            buf2 = copy(buf1)
            vview2 = view(buf2, 2:15, 2:15)
            @test IndexStyle(vview2) === IndexCartesian()
            sd_v2 = SplineDistribution(1, 2, tp, q_tp, vview2)
            integ_v2 = CollisionIntegrator(
                MetriplecticLenardBernstein(sd_v2, CollisionEntropy(sd_v2)),
                T(0.1); abstol = atol_base)
            res_v2 = step!(integ_v2)
            @test res_v2.residual ≤ atol_base
            @test all(isfinite, sd_v2.coefficients)

            # Minimal basis ncells = 1, p = 2 passes
            sd_min = _make_sdist_1d(T, 1, -2, 2, 2)
            sd_min.coefficients .= T[1.2, 0.8, 1.0]
            mlb_min = MetriplecticLenardBernstein(sd_min, CollisionEntropy(sd_min))
            res_min = discrete_gradient_step!(mlb_min, T(0.01); abstol = atol_base)
            @test res_min.residual ≤ atol_base
            @test all(isfinite, sd_min.coefficients)
            integ_min = CollisionIntegrator(mlb_min, T(0.01); abstol = atol_base)
            res_min2 = step!(integ_min)
            @test res_min2.residual ≤ atol_base

            # Direct ForwardDiff.Dual scaling in _spline_mlb_moments! and _spline_landau_weights!
            sd_d1 = _make_sdist_1d(T, 6, -3.5, 3.5, 2)
            sd_d1.coefficients .= fill(one(T), length(sd_d1))
            sd_d1.coefficients[1] = T(2)
            mlb_d1 = MetriplecticLenardBernstein(sd_d1, CollisionEntropy(sd_d1))
            for sc_d in (T(100) * floatmin(T), T(3.7) *
                                               (T === Float32 ? T(1.0f-20) : T(1e-160)),
                T(3.7) * (T === Float32 ? T(1.0f20) : T(1e160)))
                f_dual = [ForwardDiff.Dual(sc_d * sd_d1.coefficients[i],
                              i == 1 ? one(T) : zero(T), i == 2 ? one(T) : zero(T))
                          for i in eachindex(sd_d1.coefficients)]
                DualT = eltype(f_dual)
                n_d, θ_d = VM._spline_mlb_moments!(mlb_d1.cache[DualT], f_dual)
                @test isfinite(ForwardDiff.value(n_d)) && ForwardDiff.value(n_d) > zero(T)
                @test all(isfinite, ForwardDiff.partials(n_d))
                @test isfinite(ForwardDiff.value(θ_d)) && ForwardDiff.value(θ_d) > zero(T)
                @test all(isfinite, ForwardDiff.partials(θ_d))
            end

            sd_d2 = _make_sdist_2d(T, 3, 3, -3, 3, 2)
            _project_l2!(sd_d2, v -> _shifted_rot_bimax(v; floor = 0.05))
            for form in (:sparsified, :dense)
                lan_d2 = Landau(
                    sd_d2, CollisionEntropy(sd_d2); γ = -3, formulation = form)
                for sc_d in (T === Float32 ? (T(1.0f-25), T(1.0f22)) :
                             (T(1e-170), T(1e160)))
                    inv_sc = inv(sc_d)
                    x_d2 = [ForwardDiff.Dual(inv_sc * sd_d2.coefficients[i, j], zero(T), zero(T))
                            for i in axes(sd_d2.coefficients, 1),
                    j in axes(sd_d2.coefficients, 2)]
                    f_dual2 = [ForwardDiff.Dual(sc_d * sd_d2.coefficients[i, j],
                                   i == 1 && j == 1 ? sc_d : zero(T),
                                   i == 2 && j == 1 ? sc_d : zero(T))
                               for i in axes(sd_d2.coefficients, 1),
                    j in axes(sd_d2.coefficients, 2)]
                    out_d2 = similar(f_dual2)
                    VM.apply_bracket!(out_d2, f_dual2, x_d2, lan_d2)
                    @test all(
                        x -> isfinite(ForwardDiff.value(x)) &&
                             all(isfinite, ForwardDiff.partials(x)),
                        out_d2)
                    @test maximum(abs ∘ ForwardDiff.value, out_d2) > zero(T)
                    @test maximum(x -> maximum(abs, ForwardDiff.partials(x)), out_d2) >
                          zero(T)
                end
                if form === :dense
                    for sc_L in (T === Float32 ? (T(1.0f-15), T(1.0f15)) :
                                 (T(1e-120), T(1e120)))
                        f_dual_L = [ForwardDiff.Dual(sc_L * sd_d2.coefficients[i, j],
                                        i == 1 && j == 1 ? sc_L : zero(T),
                                        i == 2 && j == 1 ? sc_L : zero(T))
                                    for i in axes(sd_d2.coefficients, 1),
                        j in axes(sd_d2.coefficients, 2)]
                        L_d2 = Matrix{eltype(f_dual_L)}(undef, length(sd_d2), length(sd_d2))
                        VM.assemble_bracket_matrix!(L_d2, f_dual_L, lan_d2)
                        @test all(
                            x -> isfinite(ForwardDiff.value(x)) &&
                                 all(isfinite, ForwardDiff.partials(x)),
                            L_d2)
                        @test maximum(abs ∘ ForwardDiff.value, L_d2) > zero(T)
                        @test maximum(x -> maximum(abs, ForwardDiff.partials(x)), L_d2) >
                              zero(T)
                    end
                end
            end

            # Reference 1D MLB step at sc = 1 for scale-invariance checks
            c1_unit = fill(one(T), 8)
            c1_unit[1] = T(2)
            atol_rel = T(1e-4)

            sc_ext_lo = T(3.7) * (T === Float32 ? T(1.0f-20) : T(1e-160))
            sc_ext_hi = T(3.7) * (T === Float32 ? T(1.0f20) : T(1e160))
            nonpow2_scales = (T(3.7) * T(1e-8), T(3.7) * T(1e8), sc_ext_lo, sc_ext_hi)

            # 1D MLB across Dougherty & Jeyakumar, AVFGradient(5) & GonzalezGradient(), DG & Midpoint
            for bracket in (DoughertyBracket(), JeyakumarBracket())
                for grad in (AVFGradient(5), GonzalezGradient())
                    scale_tol = grad isa AVFGradient ? 64 * eps(T) :
                                max(64 * eps(T), 2 * atol_base)
                    for mode in (:dg, :integ_dg)
                        _, c_ref, _ = _step_1d_mlb(T, one(T), bracket, grad, mode;
                            atol = atol_base)
                        max_ref = maximum(abs, c_ref)
                        for sc in nonpow2_scales
                            res, c_sc, _ = _step_1d_mlb(T, sc, bracket, grad, mode;
                                atol = atol_base * sc)
                            @test res.residual ≤ atol_base * sc
                            @test all(isfinite, c_sc)
                            @test abs(maximum(abs, c_sc) / sc - max_ref) / max_ref ≤
                                  scale_tol
                        end
                    end
                end
                # MidpointScheme in CollisionIntegrator
                _, c_ref_mp, _ = _step_1d_mlb(
                    T, one(T), bracket, AVFGradient(5), :integ_mp;
                    atol = atol_base)
                max_ref_mp = maximum(abs, c_ref_mp)
                for sc in nonpow2_scales
                    res, c_sc, _ = _step_1d_mlb(T, sc, bracket, AVFGradient(5), :integ_mp;
                        atol = atol_base * sc)
                    @test res.residual ≤ atol_base * sc
                    @test all(isfinite, c_sc)
                    @test abs(maximum(abs, c_sc) / sc - max_ref_mp) / max_ref_mp ≤
                          64 * eps(T)
                end
            end

            # Dirichlet basis extreme-scale entropy shift exactness (AVF, Gonzalez, & Midpoint)
            sc_dir = ldexp(one(T), -35)
            atol_dir = atol_base * sc_dir
            dt_dir = T(0.001)
            for grad in (AVFGradient(5), GonzalezGradient())
                sd_dir = _make_sdist_1d(T, 6, -3.5, 3.5, 2; bc = Dirichlet())
                sd_dir.coefficients .= sc_dir
                sd_dir.coefficients[1] *= T(2)
                f0_dir = copy(sd_dir.coefficients)
                mlb_dir = with_logger(NullLogger()) do
                    MetriplecticLenardBernstein(sd_dir, CollisionEntropy(sd_dir))
                end
                res_dir = discrete_gradient_step!(
                    mlb_dir, dt_dir; abstol = atol_dir, gradient = grad)
                @test res_dir.residual ≤ atol_dir
                f1_dir = copy(sd_dir.coefficients)
                ∇̄S_dir = similar(f0_dir)
                VM.discrete_gradient!(∇̄S_dir, f0_dir, f1_dir, mlb_dir, grad)
                rhs_dir = similar(f0_dir)
                VM._apply_dg_rhs!(
                    rhs_dir, (f0_dir .+ f1_dir) ./ 2, ∇̄S_dir, T(mlb_dir.ν), mlb_dir)
                @test maximum(abs, f1_dir .- (f0_dir .+ dt_dir .* rhs_dir)) ≤ 4 * atol_dir
            end
            sd_dir_mp = _make_sdist_1d(T, 6, -3.5, 3.5, 2; bc = Dirichlet())
            sd_dir_mp.coefficients .= sc_dir
            sd_dir_mp.coefficients[1] *= T(2)
            f0_dir_mp = copy(sd_dir_mp.coefficients)
            mlb_dir_mp = with_logger(NullLogger()) do
                MetriplecticLenardBernstein(sd_dir_mp, CollisionEntropy(sd_dir_mp))
            end
            integ_dir_mp = CollisionIntegrator(
                mlb_dir_mp, dt_dir; scheme = MidpointScheme(), abstol = atol_dir)
            res_dir_mp = step!(integ_dir_mp)
            @test res_dir_mp.residual ≤ atol_dir
            f1_dir_mp = copy(sd_dir_mp.coefficients)
            rhs_dir_mp = similar(f0_dir_mp)
            VM.collisional_vectorfield!(rhs_dir_mp, (f0_dir_mp .+ f1_dir_mp) ./ 2, mlb_dir_mp)
            @test maximum(abs, f1_dir_mp .- (f0_dir_mp .+ dt_dir .* rhs_dir_mp)) ≤
                  4 * atol_dir

            # Extreme boundary scales: floatmin(T), floatmax(T)/4, floatmin(T)/4, 100*nextfloat(0)
            _, c_ref_lo, _ = _step_1d_mlb(
                T, one(T), DoughertyBracket(), AVFGradient(5), :dg;
                atol = atol_rel)
            max_ref_lo = maximum(abs, c_ref_lo)
            for sc in (floatmin(T), floatmax(T) / 4, floatmin(T) / 4)
                atol_s = atol_rel * sc
                res, c_sc, _ = _step_1d_mlb(T, sc, DoughertyBracket(), AVFGradient(5), :dg;
                    atol = atol_s)
                @test res.residual ≤ atol_s
                @test all(isfinite, c_sc)
                @test abs(maximum(abs, c_sc) / sc - max_ref_lo) / max_ref_lo ≤ 64 * eps(T)
            end

            # Deep subnormal 100 * nextfloat(zero(T))
            sc_tiny = T(100) * nextfloat(zero(T))
            atol_tiny = T(10) * nextfloat(zero(T))
            res_tiny, c_tiny, _ = _step_1d_mlb(
                T, sc_tiny, DoughertyBracket(), AVFGradient(5), :dg; atol = atol_tiny)
            @test res_tiny.residual ≤ atol_tiny
            @test all(isfinite, c_tiny)
            @test abs(maximum(abs, c_tiny) / sc_tiny - max_ref_lo) / max_ref_lo ≤ T(0.05)

            # Overflowing abstol_g guard: ldexp(abstol, -e) == Inf falls back to one(T)
            atol_ov = T === Float64 ? 1e-12 : T(1.0f-4)
            sd_e2 = _make_sdist_1d(T, 6, -3.5, 3.5, 2)
            sd_e2.coefficients .= sc_tiny .* c1_unit
            e_e2 = exponent(maximum(abs, sd_e2.coefficients))
            @test !isfinite(ldexp(atol_ov, -e_e2))
            mlb_e2 = MetriplecticLenardBernstein(sd_e2, CollisionEntropy(sd_e2))
            res_e2 = discrete_gradient_step!(mlb_e2, T(0.1); abstol = atol_ov)
            @test res_e2.residual ≤ ldexp(one(T), e_e2)
            @test res_e2.iterations > 1
            @test all(isfinite, sd_e2.coefficients)

            sd_e2_mp = _make_sdist_1d(T, 6, -3.5, 3.5, 2)
            sd_e2_mp.coefficients .= sc_tiny .* c1_unit
            mlb_e2_mp = MetriplecticLenardBernstein(sd_e2_mp, CollisionEntropy(sd_e2_mp))
            integ_e2_mp = CollisionIntegrator(
                mlb_e2_mp, T(0.1); scheme = MidpointScheme(), abstol = atol_ov)
            res_e2_mp = step!(integ_e2_mp)
            @test res_e2_mp.residual ≤ ldexp(one(T), e_e2)
            @test res_e2_mp.iterations > 1
            @test all(isfinite, sd_e2_mp.coefficients)

            # Post-unscaling overflow guard (_validate_unscaled_spline_state!): scaled m is finite
            # while ldexp(m, max_e) overflows to Inf; throws DomainError without mutating state
            max_e = exponent(floatmax(T))
            c_post_ov = T[1.8, 1.8, 0.01, 1.8, 1.8, 1.8, 1.8, 1.8]
            atol_post_ov = ldexp(atol_base, max_e)
            for mode_ov in (:dg, :mp)
                sd_pov = _make_sdist_1d(T, 6, -3.5, 3.5, 2)
                sd_pov.coefficients .= ldexp.(c_post_ov, max_e)
                saved_pov = copy(sd_pov.coefficients)
                mlb_pov = MetriplecticLenardBernstein(sd_pov, CollisionEntropy(sd_pov))
                if mode_ov === :dg
                    @test_throws r"^DomainError with .*:.*spline coefficient array contains non-finite"s discrete_gradient_step!(
                        mlb_pov, T(0.1); abstol = atol_post_ov)
                    @test sd_pov.coefficients == saved_pov
                else
                    integ_pov = CollisionIntegrator(
                        mlb_pov, T(0.1); scheme = MidpointScheme(), abstol = atol_post_ov)
                    @test_throws r"^DomainError with .*:.*spline coefficient array contains non-finite"s step!(
                        integ_pov)
                    @test sd_pov.coefficients == saved_pov
                    @test integ_pov.step_count == 0
                    @test integ_pov.t == zero(T)
                end
            end

            # Pre-scaling validation guard (_validate_unscaled_spline_state! on entry):
            # unscaled Dirichlet boundary node underflows to 0 while scaled state is valid
            sd_pre_uf = _make_sdist_1d(T, 6, -3.5, 3.5, 2; bc = Dirichlet())
            sd_pre_uf.coefficients .= T(100) * nextfloat(zero(T))
            sd_pre_uf.coefficients[end - 1] = nextfloat(zero(T))
            sd_pre_uf.coefficients[end] = nextfloat(zero(T))
            saved_pre_uf = copy(sd_pre_uf.coefficients)
            mlb_pre_uf = with_logger(NullLogger()) do
                MetriplecticLenardBernstein(sd_pre_uf, CollisionEntropy(sd_pre_uf))
            end
            @test_throws r"^DomainError with .*:.*log\|f_s\| is undefined"s discrete_gradient_step!(
                mlb_pre_uf, T(0.1); abstol = T(10) * nextfloat(zero(T)))
            @test sd_pre_uf.coefficients == saved_pre_uf
            integ_pre_uf = CollisionIntegrator(mlb_pre_uf, T(0.1);
                scheme = MidpointScheme(), abstol = T(10) * nextfloat(zero(T)))
            @test_throws r"^DomainError with .*:.*log\|f_s\| is undefined"s step!(integ_pre_uf)
            @test sd_pre_uf.coefficients == saved_pre_uf
            @test integ_pre_uf.step_count == 0
            @test integ_pre_uf.t == zero(T)

            # MidpointScheme extrapolate = true (6 steps reaching HermiteExtrapolation ti >= 4)
            # across Dougherty, Jeyakumar, Dirichlet, 2D Landau(γ = -3), extreme scales, and e-crossings
            # 1D Dougherty & Jeyakumar at extreme scales (comparing states and Hermite guesses to sc = 1)
            sc_mp_hi = T === Float32 ? T(1.0f20) : T(1e160)
            sc_mp_lo = T === Float32 ? T(1.0f-20) : T(1e-160)
            for bracket in (DoughertyBracket(), JeyakumarBracket())
                sd_ref6 = _make_sdist_1d(T, 6, -3.5, 3.5, 2)
                sd_ref6.coefficients .= c1_unit
                ref6 = _run_mp_ext6(
                    MetriplecticLenardBernstein(
                        sd_ref6, CollisionEntropy(sd_ref6); bracket = bracket),
                    T(0.01), atol_base)
                scales_b = bracket isa DoughertyBracket && T === Float64 ?
                           (sc_mp_hi, sc_mp_lo, floatmin(Float64) / 4) :
                           (sc_mp_hi, sc_mp_lo)
                for sc_b in scales_b
                    dt_b = bracket isa DoughertyBracket ? T(0.01) : T(0.01) / sc_b
                    sd_b = _make_sdist_1d(T, 6, -3.5, 3.5, 2)
                    sd_b.coefficients .= sc_b .* c1_unit
                    r6 = _run_mp_ext6(
                        MetriplecticLenardBernstein(
                            sd_b, CollisionEntropy(sd_b); bracket = bracket),
                        dt_b, atol_base * sc_b)
                    @test all(!=(0), r6.exps)
                    for k in 1:6
                        scale_ref = maximum(abs, ref6.states[k])
                        @test maximum(abs, r6.states[k] ./ sc_b .- ref6.states[k]) ≤
                              max(128 * eps(T) * scale_ref, 8 * atol_base)
                        @test maximum(abs, r6.guesses[k] ./ sc_b .- ref6.guesses[k]) ≤
                              max(128 * eps(T) * scale_ref, 8 * atol_base)
                    end
                end
            end

            # Dirichlet extreme scale with MidpointScheme extrapolate = true (startup & Hermite)
            sd_dir_e = _make_sdist_1d(T, 6, -3.5, 3.5, 2; bc = Dirichlet())
            sd_dir_e.coefficients .= sc_dir
            sd_dir_e.coefficients[1] *= T(2)
            prev_dir = copy(sd_dir_e.coefficients)
            mlb_dir_e = with_logger(NullLogger()) do
                MetriplecticLenardBernstein(sd_dir_e, CollisionEntropy(sd_dir_e))
            end
            r_dir_ext = _run_mp_ext6(mlb_dir_e, dt_dir, atol_dir; extrapolate = true)

            sd_dir_ne = _make_sdist_1d(T, 6, -3.5, 3.5, 2; bc = Dirichlet())
            sd_dir_ne.coefficients .= prev_dir
            mlb_dir_ne = with_logger(NullLogger()) do
                MetriplecticLenardBernstein(sd_dir_ne, CollisionEntropy(sd_dir_ne))
            end
            r_dir_noext = _run_mp_ext6(mlb_dir_ne, dt_dir, atol_dir; extrapolate = false)
            for k in 1:6
                @test maximum(abs, r_dir_ext.states[k] .- r_dir_noext.states[k]) ≤
                      16 * atol_dir
                step_chg = maximum(abs, r_dir_ext.states[k] .- prev_dir)
                @test maximum(abs, r_dir_ext.guesses[k] .- r_dir_ext.states[k]) ≤
                      T(0.1) * step_chg
                prev_dir = r_dir_ext.states[k]
            end

            # 2D Landau (γ = -3) at extreme scale with MidpointScheme extrapolate = true (6 steps)
            sd2l_mp_unit = _make_sdist_2d(T, 4, 4, -3.5, 3.5, 2)
            _project_l2!(sd2l_mp_unit, v -> _shifted_rot_bimax(v; floor = 0.05))
            c2_mp_unit = copy(sd2l_mp_unit.coefficients)
            ref_lan6 = _run_mp_ext6(
                Landau(sd2l_mp_unit, CollisionEntropy(sd2l_mp_unit); γ = -3),
                T(0.01), atol_base)
            sd2l_mp_hi = _make_sdist_2d(T, 4, 4, -3.5, 3.5, 2)
            sd2l_mp_hi.coefficients .= sc_mp_hi .* c2_mp_unit
            r_lan6 = _run_mp_ext6(
                Landau(sd2l_mp_hi, CollisionEntropy(sd2l_mp_hi); γ = -3),
                T(0.01) / sc_mp_hi, atol_base * sc_mp_hi)
            @test all(!=(0), r_lan6.exps)
            for k in 1:6
                scale_ref = maximum(abs, ref_lan6.states[k])
                @test maximum(abs, r_lan6.states[k] ./ sc_mp_hi .- ref_lan6.states[k]) ≤
                      max(128 * eps(T) * scale_ref, 8 * atol_base)
                @test maximum(abs, r_lan6.guesses[k] ./ sc_mp_hi .- ref_lan6.guesses[k]) ≤
                      max(128 * eps(T) * scale_ref, 8 * atol_base)
            end

            # e-crossing trajectories across abs(exponent) == 32 (both 33 -> 0 and 0 -> -33 at ti = 4)
            c_cross = T[1.0, 1.0, 1.0, 2.1, 1.0, 1.0, 1.0, 1.0]
            sd_cr_ref = _make_sdist_1d(T, 6, -3.5, 3.5, 2)
            sd_cr_ref.coefficients .= c_cross
            ref_cross = _run_mp_ext6(
                MetriplecticLenardBernstein(sd_cr_ref, CollisionEntropy(sd_cr_ref)),
                T(0.005), atol_base)
            for (shift_e, expected_exps) in (
                (32, [33, 33, 33, 0, 0, 0]),
                (-33, [0, 0, 0, -33, -33, -33]))
                sd_cr = _make_sdist_1d(T, 6, -3.5, 3.5, 2)
                sd_cr.coefficients .= ldexp.(c_cross, shift_e)
                r_cr = _run_mp_ext6(
                    MetriplecticLenardBernstein(sd_cr, CollisionEntropy(sd_cr)),
                    T(0.005), ldexp(atol_base, shift_e + 1))
                @test r_cr.exps == expected_exps
                for k in 1:6
                    scale_ref = maximum(abs, ref_cross.states[k])
                    @test maximum(
                        abs, ldexp.(r_cr.states[k], -shift_e) .- ref_cross.states[k]) ≤
                          max(128 * eps(T) * scale_ref, 16 * atol_base)
                    @test maximum(
                        abs, ldexp.(r_cr.guesses[k], -shift_e) .- ref_cross.guesses[k]) ≤
                          max(128 * eps(T) * scale_ref, 16 * atol_base)
                end
            end
            if T === Float64
                sc_sub = floatmin(Float64) / 4
                res_e2a, c_e2a, _ = _step_1d_mlb(
                    Float64, sc_sub, DoughertyBracket(), AVFGradient(5), :dg;
                    dt = 0.01, atol = 1e-12)
                @test res_e2a.residual ≤ 1e-12
                @test all(isfinite, c_e2a)
            end

            # 2D MLB (M = 196 GMRES) at non-power-of-2 scales
            # Inexact Newton-GMRES stops at absolute residual `atol_base * sc`, so two solves
            # agree within `max(64 * eps(T) * max_ref, 2 * atol_base)` in `c / sc`.
            sd2m_ref = _make_sdist_2d(T, 12, 12, -5, 5, 2)
            _project_l2!(sd2m_ref, v -> _shifted_rot_bimax(v; floor = 0.05))
            c2_unit = copy(sd2m_ref.coefficients)
            mlb2_ref = MetriplecticLenardBernstein(sd2m_ref, CollisionEntropy(sd2m_ref))
            res2m_ref = discrete_gradient_step!(mlb2_ref, T(0.1); abstol = atol_base)
            @test res2m_ref.residual ≤ atol_base
            max2m_ref = maximum(abs, sd2m_ref.coefficients)
            gmres_tol_2m = max(64 * eps(T) * max2m_ref, 2 * atol_base)

            for sc in nonpow2_scales
                sd2m_s = _make_sdist_2d(T, 12, 12, -5, 5, 2)
                sd2m_s.coefficients .= sc .* c2_unit
                mlb2_s = MetriplecticLenardBernstein(sd2m_s, CollisionEntropy(sd2m_s))
                res2m_s = discrete_gradient_step!(mlb2_s, T(0.1); abstol = atol_base * sc)
                @test res2m_s.residual ≤ atol_base * sc
                @test abs(maximum(abs, sd2m_s.coefficients) / sc - max2m_ref) ≤
                      gmres_tol_2m
            end
            # 2D MLB (M = 196) CollisionIntegrator MidpointScheme at extreme scale
            sd2m_mp = _make_sdist_2d(T, 12, 12, -5, 5, 2)
            sd2m_mp.coefficients .= sc_ext_lo .* c2_unit
            integ2m_mp = CollisionIntegrator(
                MetriplecticLenardBernstein(sd2m_mp, CollisionEntropy(sd2m_mp)),
                T(0.1); scheme = MidpointScheme(), abstol = atol_base * sc_ext_lo)
            res2m_mp = step!(integ2m_mp)
            @test res2m_mp.residual ≤ atol_base * sc_ext_lo
            @test all(isfinite, sd2m_mp.coefficients)

            # 2D Landau (γ = -3, M = 196 GMRES, dt = 0.1 / sc) at non-power-of-2 scales
            sd2l_ref = _make_sdist_2d(T, 12, 12, -5, 5, 2)
            sd2l_ref.coefficients .= c2_unit
            lan2_ref = Landau(sd2l_ref, CollisionEntropy(sd2l_ref); γ = -3)
            res2l_ref = discrete_gradient_step!(lan2_ref, T(0.1); abstol = atol_base)
            @test res2l_ref.residual ≤ atol_base
            max2l_ref = maximum(abs, sd2l_ref.coefficients)
            gmres_tol_2l = max(64 * eps(T) * max2l_ref, 2 * atol_base)

            for sc in nonpow2_scales
                sd2l_s = _make_sdist_2d(T, 12, 12, -5, 5, 2)
                sd2l_s.coefficients .= sc .* c2_unit
                lan2_s = Landau(sd2l_s, CollisionEntropy(sd2l_s); γ = -3)
                res2l_s = discrete_gradient_step!(lan2_s, T(0.1) / sc;
                    abstol = atol_base * sc)
                @test res2l_s.residual ≤ atol_base * sc
                @test abs(maximum(abs, sd2l_s.coefficients) / sc - max2l_ref) ≤
                      gmres_tol_2l
            end
            # 2D Landau (M = 196) CollisionIntegrator (DiscreteGradientScheme & MidpointScheme) at extreme scale
            for (sc_l, sch_l) in (
                (sc_ext_lo, DiscreteGradientScheme(AVFGradient(5))),
                (sc_ext_hi, MidpointScheme()))
                sd2l_i = _make_sdist_2d(T, 12, 12, -5, 5, 2)
                sd2l_i.coefficients .= sc_l .* c2_unit
                integ2l_i = CollisionIntegrator(
                    Landau(sd2l_i, CollisionEntropy(sd2l_i); γ = -3),
                    T(0.1) / sc_l; scheme = sch_l, abstol = atol_base * sc_l)
                res2l_i = step!(integ2l_i)
                @test res2l_i.residual ≤ atol_base * sc_l
                @test all(isfinite, sd2l_i.coefficients)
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

        # A wider output holds the vector field of the state's element type. The Float64 product
        # of the Float32 solve and the Float32 scalar is exact, and the Float32 product rounds
        # once, so the two differ by at most eps(Float32) / 2 per entry.
        if T === Float32
            mlb2 = MetriplecticLenardBernstein(sdist2, CollisionEntropy(sdist2))
            for (sd, model) in ((sdist1, mlb1), (sdist2, mlb2), (sdist2, landau2))
                ḟ32 = similar(sd.coefficients)
                VM.collisional_vectorfield!(ḟ32, sd.coefficients, model)
                ḟ64 = zeros(Float64, size(sd))
                VM.collisional_vectorfield!(ḟ64, sd.coefficients, model)
                @test all(abs.(ḟ64 .- ḟ32) .≤ eps(Float32) / 2 .* abs.(ḟ64))
            end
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

        # Empty array and zero / non-finite initial states throw DimensionMismatch / DomainError
        @test_throws r"^DimensionMismatch: apply_bracket!: f̂ has size" VM.apply_bracket!(
            out1, T[], sdist1.coefficients, mlb1)
        sdist_zero = _make_sdist_1d(T, 6, -4, 4, 2)
        mlb_zero = MetriplecticLenardBernstein(sdist_zero, CollisionEntropy(sdist_zero))
        saved_zero = copy(sdist_zero.coefficients)
        @test_throws r"^DomainError with .*:.*log\|f_s\| is undefined"s discrete_gradient_step!(
            mlb_zero, T(0.1); abstol = T(1e-5))
        @test sdist_zero.coefficients == saved_zero

        # Non-finite initial state in distribution.coefficients throws DomainError without mutating
        for bad_init in (T(NaN), T(Inf), -T(Inf))
            sdist_nan = _make_sdist_1d(T, 6, -4, 4, 2)
            _project_l2!(sdist_nan, _bimodal_1d)
            sdist_nan.coefficients[1] = bad_init
            mlb_nan = MetriplecticLenardBernstein(sdist_nan, CollisionEntropy(sdist_nan))
            saved_nan = copy(sdist_nan.coefficients)
            @test_throws r"^DomainError with .*:.*spline coefficient array contains non-finite"s discrete_gradient_step!(
                mlb_nan, T(0.1); abstol = T(1e-5))
            @test isequal(sdist_nan.coefficients, saved_nan)
        end
    end
end
