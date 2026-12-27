# Pure B-spline Galerkin metriplectic Lenard–Bernstein (Dougherty and Jeyakumar) collision
# operator in 1D and 2D velocity spaces via dispatch on `SplineDistribution`.

const _SplineMLB{VD} = MetriplecticLenardBernstein{
    <:Any, <:Any, VD, <:SplineDistribution}
const _AnySplineMLB = MetriplecticLenardBernstein{
    <:Any, <:Any, <:Any, <:SplineDistribution}

_state_array(dist::SplineDistribution) = dist.coefficients

# Zero-allocation CSC products supporting both `Vector` and `Matrix` coefficient arrays via
# linear indexing.
function _spmat_t_mul!(y::AbstractVector, A::SparseMatrixCSC, x::AbstractArray)
    rv = rowvals(A)
    nz = nonzeros(A)
    T = eltype(y)
    @inbounds for col in axes(A, 2)
        acc = zero(T)
        for k in nzrange(A, col)
            acc += nz[k] * x[rv[k]]
        end
        y[col] = acc
    end
    return y
end

function _spmat_mul!(y::AbstractArray, A::SparseMatrixCSC, x::AbstractVector;
        add::Bool = false)
    rv = rowvals(A)
    nz = nonzeros(A)
    add || fill!(y, zero(eltype(y)))
    @inbounds for col in axes(A, 2)
        xc = x[col]
        for k in nzrange(A, col)
            y[rv[k]] += nz[k] * xc
        end
    end
    return y
end

function _spline_tabulations(
        sdist::SplineDistribution{<:Any, <:Any, 1}, ::Type{PT}) where {PT}
    q = sdist.quadrature
    x = quadrature_nodes(q)
    w_raw = quadrature_weights(q)
    Φ = SparseMatrixCSC{PT, Int}(basis_values(q, 0))
    D1 = SparseMatrixCSC{PT, Int}(basis_values(q, 1))
    Q = length(x)
    pts = Vector{SVector{1, PT}}(undef, Q)
    w = Vector{PT}(undef, Q)
    @inbounds for a in 1:Q
        pts[a] = SVector{1, PT}(PT(x[a]))
        w[a] = PT(w_raw[a])
    end
    return Φ, (D1,), pts, w
end

function _spline_tabulations(
        sdist::SplineDistribution{<:Any, <:Any, 2}, ::Type{PT}) where {PT}
    q = sdist.quadrature
    q1, q2 = quadratures(q)
    X1, X2 = quadrature_nodes(q1), quadrature_nodes(q2)
    W1, W2 = quadrature_weights(q1), quadrature_weights(q2)
    Φ1 = SparseMatrixCSC{PT, Int}(basis_values(q1, 0))
    dΦ1 = SparseMatrixCSC{PT, Int}(basis_values(q1, 1))
    Φ2 = SparseMatrixCSC{PT, Int}(basis_values(q2, 0))
    dΦ2 = SparseMatrixCSC{PT, Int}(basis_values(q2, 1))
    Φ = kron(Φ2, Φ1)
    D1 = kron(Φ2, dΦ1)
    D2 = kron(dΦ2, Φ1)
    Q1, Q2 = length(X1), length(X2)
    Q = Q1 * Q2
    pts = Vector{SVector{2, PT}}(undef, Q)
    w = Vector{PT}(undef, Q)
    r = 0
    @inbounds for a2 in 1:Q2, a1 in 1:Q1

        r += 1
        pts[r] = SVector{2, PT}(PT(X1[a1]), PT(X2[a2]))
        w[r] = PT(W1[a1]) * PT(W2[a2])
    end
    return Φ, (D1, D2), pts, w
end

function _spline_mass_workspace(
        sdist::SplineDistribution{<:Any, <:Any, 1}, ::Type{T}) where {T}
    return nothing
end

function _spline_mass_workspace(
        sdist::SplineDistribution{<:Any, <:Any, VD}, ::Type{T}) where {T, VD}
    return mass_workspace(mass_operator(sdist), T)
end

@inline function _spline_mass_solve!(
        y::AbstractArray, sdist::SplineDistribution{<:Any, <:Any, 1}, x::AbstractArray,
        ::Nothing)
    return mass_solve!(y, mass_operator(sdist), x)
end

@inline function _spline_mass_solve!(
        y::AbstractArray, sdist::SplineDistribution{<:Any, <:Any, VD}, x::AbstractArray,
        mwork) where {VD}
    return mass_solve!(y, mass_operator(sdist), x, mwork)
end

function _warn_conservation_basis(name::Symbol, b)
    m = polynomial_reproduction(b)
    if m < 2
        @warn """
        $(name) built on a basis that reproduces polynomials only up to degree $(m). \
        Exact mass, momentum, and kinetic energy conservation requires reproducing 1, v, \
        and |v|² (degree ≥ 2): Free() gives degree p, Periodic() gives 0, and Dirichlet() \
        gives -1.""" maxlog=1
    end
    return nothing
end

@noinline function _throw_spline_entropy_mismatch(name::Symbol)
    throw(ArgumentError(
        "$(name): `entropy.distribution` must be a SplineDistribution sharing the quadrature of `distribution`"))
end

@noinline function _throw_spline_nonfinite(fn::Symbol)
    throw(DomainError(NaN, "$(fn): spline coefficient array contains non-finite entries"))
end

@noinline function _throw_spline_size(fn::Symbol, name::Symbol, got, sdist)
    expected = ndims(sdist) == 1 ? "$(size(sdist))" :
               "$(size(sdist)) or ($(length(sdist)),)"
    throw(DimensionMismatch("$(fn): $(name) has size $(got), expected $(expected)"))
end

@noinline function _throw_spline_shape_pair(fn::Symbol, a::Symbol, b::Symbol, sza, szb)
    throw(DimensionMismatch("$(fn): $(a) has size $(sza), expected $(szb) to match $(b)"))
end

@noinline function _throw_spline_alias(fn::Symbol, out::Symbol, inp::Symbol)
    throw(ArgumentError("$(fn): output `$(out)` must not alias input `$(inp)`"))
end

@noinline function _throw_spline_narrowing(fn::Symbol, out::Symbol, outT, inT)
    throw(ArgumentError(
        "$(fn): output `$(out)` of element type $(outT) cannot hold $(inT) values without narrowing"))
end

@noinline function _throw_spline_matrix_size(fn::Symbol, got, expected)
    throw(DimensionMismatch("$(fn): L has size $(got), expected $(expected)"))
end

@noinline function _throw_spline_mobility_mass(n_μ)
    throw(DomainError(n_μ,
        "spline MetriplecticLenardBernstein: mobility-weighted mass n_μ must be finite and positive"))
end

@noinline function _throw_spline_spread(θ_μ)
    throw(DomainError(θ_μ,
        "spline MetriplecticLenardBernstein: mobility-weighted spread θ_μ is not resolved above eps * ε_μ"))
end

function _check_spline_eltype(
        fn::Symbol, out::Symbol, arr::AbstractArray, ::Type{T}) where {T}
    promote_type(eltype(arr), T) === eltype(arr) ||
        _throw_spline_narrowing(fn, out, eltype(arr), T)
    return nothing
end

function _check_spline_ν(name::Symbol, ν, ::Type{T}) where {T}
    (ν isa Real && !(ν isa Bool) && isfinite(ν) && isfinite(T(ν))) ||
        throw(ArgumentError(
            "$(name): collision frequency ν must be a finite real number in $(T), got ν = $(ν)"))
    return nothing
end

function _check_spline_shape(
        fn::Symbol, name::Symbol, a::AbstractArray, sdist::SplineDistribution)
    sz = size(a)
    ok = (sz == size(sdist)) || (ndims(sdist) > 1 && sz == (length(sdist),))
    ok || _throw_spline_size(fn, name, sz, sdist)
    Base.require_one_based_indexing(a)
    return nothing
end

function _check_spline_coeffs_finite(fn::Symbol, f̂::AbstractArray)
    all(isfinite, f̂) || _throw_spline_nonfinite(fn)
    return nothing
end

# Checks that `f` has a non-zero finite primal value so `log|f|` is finite and differentiable,
# delegating the refusal to `_check_log_defined`.
@inline function _check_spline_log_defined(f, v, ::Type{PT}) where {PT}
    if !(abs(f) ≥ nextfloat(zero(PT)) && isfinite(f))
        _check_log_defined(isfinite(f) ? zero(PT) : f, v)
    end
    return nothing
end

# Frozen-stiffness Kronecker fast-diagonalization right preconditioner for matrix-free
# Newton–GMRES on pure B-spline collision systems with `M > 128`. Inverts
# `I + ∑_c α_c M_c⁻¹ K_c` in O(M^(1 + 1/VD)) operations with zero allocations using the
# per-axis generalized eigendecompositions `K_c V_c = M_c V_c Λ_c`.
struct _SplineStiffnessPreconditioner{T, VD, MT <: AbstractArray{T, VD}}
    V::NTuple{VD, Matrix{T}}
    Vinv::NTuple{VD, Matrix{T}}
    λ::NTuple{VD, Vector{T}}
    tmp::MT
    tmp2::MT
    α::MVector{VD, T}
end

function Base.show(io::IO, P::_SplineStiffnessPreconditioner{T, VD}) where {T, VD}
    print(io, "_SplineStiffnessPreconditioner{", T, ", ", VD, "}(", size(P.tmp), ")")
end

function _build_1d_stiffness_eig(q, ::Type{T}) where {T}
    M1 = Symmetric(Matrix{Float64}(mass_matrix(q)))
    D1 = basis_values(q, 1)
    w = Float64.(quadrature_weights(q))
    K1 = Symmetric(Matrix{Float64}(D1 * Diagonal(w) * transpose(D1)))
    F = eigen(K1, M1)
    λ = T.(max.(F.values, 0.0))
    V = T.(F.vectors)
    Vinv = T.(transpose(F.vectors) * Matrix(M1))
    return V, Vinv, λ
end

function _SplineStiffnessPreconditioner(sdist::SplineDistribution{T, <:Any, 1}) where {T}
    V1, Vinv1, λ1 = _build_1d_stiffness_eig(sdist.quadrature, T)
    n = length(λ1)
    return _SplineStiffnessPreconditioner{T, 1, Vector{T}}(
        (V1,), (Vinv1,), (λ1,), Vector{T}(undef, n), Vector{T}(undef, n),
        MVector{1, T}(zero(T)))
end

function _SplineStiffnessPreconditioner(sdist::SplineDistribution{T, <:Any, 2}) where {T}
    q1, q2 = quadratures(sdist.quadrature)
    V1, Vinv1, λ1 = _build_1d_stiffness_eig(q1, T)
    V2, Vinv2, λ2 = _build_1d_stiffness_eig(q2, T)
    n1, n2 = length(λ1), length(λ2)
    return _SplineStiffnessPreconditioner{T, 2, Matrix{T}}(
        (V1, V2), (Vinv1, Vinv2), (λ1, λ2),
        Matrix{T}(undef, n1, n2), Matrix{T}(undef, n1, n2),
        MVector{2, T}(zero(T), zero(T)))
end

function GeometricSolvers.refresh!(P::_SplineStiffnessPreconditioner, prob, x, Fx, p)
    return _update_spline_preconditioner!(P, p.model, x, p.h, p.vn)
end

function _update_spline_preconditioner!(
        P::_SplineStiffnessPreconditioner{T, VD}, model::_AnySplineMLB,
        x::AbstractVector, h, vn::AbstractArray) where {T, VD}
    cache = model.cache[T]
    vbuf = cache.v
    k = 0
    @inbounds for idx in eachindex(vbuf, vn)
        k += 1
        vbuf[idx] = (vn[idx] + x[k]) / 2
    end
    _spmat_t_mul!(cache.fv, cache.Φ, vbuf)
    fv = cache.fv
    w = cache.w
    pts = cache.pts
    mob = cache.mobility

    max_s = zero(T)
    @inbounds for a in eachindex(fv, w)
        asa = abs(w[a] * mob(fv[a]))
        if isnan(asa) || asa > max_s
            max_s = asa
        end
    end
    if !(isfinite(max_s) && max_s > zero(T))
        @inbounds for d in 1:VD
            P.α[d] = zero(T)
        end
        return nothing
    end
    e = exponent(max_s)
    n_sc = zero(T)
    u = zero(SVector{VD, T})
    @inbounds for a in eachindex(fv, w, pts)
        sa = ldexp(w[a] * mob(fv[a]), -e)
        n_sc += sa
        u += sa * pts[a]
    end
    if !(isfinite(n_sc) && n_sc > zero(T))
        @inbounds for d in 1:VD
            P.α[d] = zero(T)
        end
        return nothing
    end
    u /= n_sc
    θ = zero(T)
    @inbounds for a in eachindex(fv, w, pts)
        sa = ldexp(w[a] * mob(fv[a]), -e)
        ca = pts[a] - u
        c2 = zero(T)
        for c in 1:VD
            c2 += ca[c] * ca[c]
        end
        θ += sa * c2
    end
    θ /= (T(VD) * n_sc)
    n_μ = ldexp(n_sc, e)
    c_eff = model.bracket isa DoughertyBracket ? θ : n_μ
    α_raw = T(0.5 * Float64(h) * Float64(model.ν) * Float64(c_eff))
    α = (c_eff > zero(T) && isfinite(α_raw) && α_raw > zero(T)) ? α_raw : zero(T)
    @inbounds for d in 1:VD
        P.α[d] = α
    end
    return nothing
end

function GeometricSolvers.apply_preconditioner!(
        z, P::_SplineStiffnessPreconditioner{T, 1}, v) where {T}
    mul!(P.tmp, P.Vinv[1], v)
    α = P.α[1]
    λ = P.λ[1]
    @inbounds for i in eachindex(P.tmp, λ)
        P.tmp[i] /= (one(T) + α * λ[i])
    end
    mul!(z, P.V[1], P.tmp)
    return z
end

function GeometricSolvers.apply_preconditioner!(
        z, P::_SplineStiffnessPreconditioner{T, 2}, v) where {T}
    n1, n2 = size(P.tmp)
    copyto!(P.tmp2, v)
    mul!(P.tmp, P.Vinv[1], P.tmp2)
    mul!(P.tmp2, P.tmp, transpose(P.Vinv[2]))
    α1 = P.α[1]
    α2 = P.α[2]
    λ1 = P.λ[1]
    λ2 = P.λ[2]
    @inbounds for j in 1:n2, i in 1:n1

        P.tmp2[i, j] /= (one(T) + α1 * λ1[i] + α2 * λ2[j])
    end
    mul!(P.tmp, P.V[1], P.tmp2)
    mul!(P.tmp2, P.tmp, transpose(P.V[2]))
    copyto!(z, P.tmp2)
    return z
end

function _spline_default_newton(sdist::SplineDistribution{T}) where {T}
    if length(sdist) ≤ 128
        return GeometricSolvers.Fallback(
            GeometricSolvers.Newton(; linsolve = GeometricSolvers.LUFactorization(),
                globalization = GeometricSolvers.Backtracking()),
            GeometricSolvers.Newton(; linsolve = GeometricSolvers.LUFactorization(),
                globalization = GeometricSolvers.Static()))
    end
    P = _SplineStiffnessPreconditioner(sdist)
    linsolve = GeometricSolvers.GMRES(; maxiter = 100, restart = 50,
        preconditioner = P,
        forcing = GeometricSolvers.EisenstatWalkerChoice2(T; η₀ = T(0.1), η_max = T(0.2)))
    return GeometricSolvers.Fallback(
        GeometricSolvers.Switch(
            GeometricSolvers.Newton(;
                linsolve = linsolve, globalization = GeometricSolvers.Static(T(0.5))),
            GeometricSolvers.Newton(;
                linsolve = linsolve, globalization = GeometricSolvers.Backtracking());
            threshold = T(0.05)),
        GeometricSolvers.Newton(;
            linsolve = linsolve, globalization = GeometricSolvers.Backtracking()))
end

# Work arrays for pure B-spline `MetriplecticLenardBernstein` in element type `T` (with primal
# floating-point type `PT`, which equals `T` for floats and the primal type for dual numbers).
struct SplineMLBCache{T, PT, VD, ST <: SplineDistribution{<:Any, <:Any, VD}, MT,
    ARR <: AbstractArray{T, VD}, MWT} <: Cache{T}
    sdist::ST
    mobility::MT

    Φ::SparseMatrixCSC{PT, Int}
    D::NTuple{VD, SparseMatrixCSC{PT, Int}}
    pts::Vector{SVector{VD, PT}}
    w::Vector{PT}
    Φw::Vector{PT}

    fv::Vector{T}
    s::Vector{T}
    sc::Vector{T}
    g::Vector{T}
    g0::NTuple{VD, Vector{T}}
    g1::Vector{T}
    Df::NTuple{VD, Vector{T}}
    J::ARR
    LJ::ARR

    v::ARR
    dS::ARR
    m::ARR
    ∇̄S::ARR
    f::ARR
    scaled_vn::ARR
    x0::Vector{T}
    last_x::Vector{T}
    dg_cache::DiscreteGradientCache{T}
    mwork::MWT
end

function SplineMLBCache{T}(
        sdist::SplineDistribution{<:Any, <:Any, VD}, mobility::MT,
        Φ::SparseMatrixCSC{PT, Int}, D::NTuple{VD, SparseMatrixCSC{PT, Int}},
        pts::Vector{SVector{VD, PT}}, w::Vector{PT},
        Φw::Vector{PT} = Φ * w) where {T, PT, VD, MT}
    M = length(sdist)
    Q = length(w)
    sz = size(sdist)
    mwork = _spline_mass_workspace(sdist, T)
    return SplineMLBCache{T, PT, VD, typeof(sdist), MT, Array{T, VD}, typeof(mwork)}(
        sdist, mobility, Φ, D, pts, w, Φw,
        Vector{T}(undef, Q), Vector{T}(undef, Q), Vector{T}(undef, Q), Vector{T}(undef, Q),
        ntuple(_ -> Vector{T}(undef, M), Val(VD)), Vector{T}(undef, M),
        ntuple(_ -> Vector{T}(undef, Q), Val(VD)),
        zeros(T, sz), zeros(T, sz),
        zeros(T, sz), zeros(T, sz), zeros(T, sz), zeros(T, sz), zeros(T, sz), zeros(T, sz),
        Vector{T}(undef, M), Vector{T}(undef, M),
        DiscreteGradientCache(GonzalezGradient(), T, M), mwork)
end

function SplineMLBCache{T}(
        sdist::SplineDistribution{<:Any, <:Any, VD}, mobility::MT) where {T, VD, MT}
    PT = typeof(eps(zero(T)))
    Φ, D, pts, w = _spline_tabulations(sdist, PT)
    return SplineMLBCache{T}(sdist, mobility, Φ, D, pts, w)
end

function SplineMLBCache(
        sdist::SplineDistribution{T}, mobility::MT) where {T, MT}
    return SplineMLBCache{T}(sdist, mobility)
end

Base.eltype(::Type{<:SplineMLBCache{T}}) where {T} = T

function Cache(AT::Type, c::SplineMLBCache{<:Any, PT}) where {PT}
    APT = typeof(eps(zero(AT)))
    if APT === PT
        return SplineMLBCache{AT}(c.sdist, c.mobility, c.Φ, c.D, c.pts, c.w, c.Φw)
    else
        return SplineMLBCache{AT}(c.sdist, c.mobility)
    end
end

function CacheType(
        AT::Type, ::SplineMLBCache{<:Any, <:Any, 1, ST, MT}) where {ST, MT}
    APT = typeof(eps(zero(AT)))
    return SplineMLBCache{AT, APT, 1, ST, MT, Vector{AT}, Nothing}
end

function CacheType(
        AT::Type, ::SplineMLBCache{<:Any, <:Any, VD, ST, MT}) where {VD, ST, MT}
    APT = typeof(eps(zero(AT)))
    return SplineMLBCache{
        AT, APT, VD, ST, MT, Array{AT, VD}, SimpleSplines.KroneckerMassWorkspace{AT, VD}}
end

@doc raw"""
    MetriplecticLenardBernstein(distribution::SplineDistribution{T, XD, VD},
        entropy::CollisionEntropy; ν = one(T), bracket = DoughertyBracket(), mobility = abs)

Pure B-spline Galerkin metriplectic Lenard–Bernstein collision operator on `distribution` in
`VD ∈ (1, 2)` velocity dimensions.

The semi-discrete equations of motion are

```math
\mathbb{M}\,\dot{\hat{f}} = -\frac{\nu}{n_\mu}\, \mathbb{L}(\hat{f})\,
  \mathbb{M}^{-1}\nabla_{\hat{f}} S_h(\hat{f}) ,
```

where ``\mathbb{L} = \mathbb{L}_{\mathrm{D}}`` for [`DoughertyBracket`](@ref) and
``\mathbb{L} = \mathbb{L}_{\mathrm{J}} = (n_\mu / \theta_\mu)\,\mathbb{L}_{\mathrm{D}}`` for
[`JeyakumarBracket`](@ref) (so ``\mathbb{M}\dot{\hat{f}} = -(\nu/\theta_\mu)\mathbb{L}_{\mathrm{D}} J``).
With weights ``s_a = \omega_a\,\mathrm{mobility}(f_h(v_a))`` and ``\mu``-consistent moments
``(n_\mu, u_\mu, \theta_\mu)``, ``\mathbb{L}_{\mathrm{D}}`` factors in ``O(Q)`` operations into
a sparse weighted stiffness term minus a rank-``(d + 1)`` outer product.

With the default `mobility = abs`, ``\mathbb{L}(\hat{f})`` is symmetric and positive
semi-definite even when ``f_h`` changes sign, and annihilates the coordinate vectors of
``\{1, v_c, |v|^2\}`` on any basis with `polynomial_reproduction(basis) ≥ 2`. The constructor
logs a warning once if `polynomial_reproduction(distribution.basis) < 2`.
"""
function MetriplecticLenardBernstein(
        dist::SplineDistribution{T, XD, VD}, ent::CollisionEntropy;
        ν::D = one(T), bracket::LenardBernsteinBracket = DoughertyBracket(),
        mobility::MT = abs) where {T, XD, VD, D, MT}
    VD in (1, 2) || throw(ArgumentError(
        "MetriplecticLenardBernstein: pure spline operator supports VD ∈ (1, 2), got VD = $(VD)"))
    _check_spline_ν(:MetriplecticLenardBernstein, ν, T)
    ent.distribution isa SplineDistribution &&
    ent.distribution.quadrature === dist.quadrature ||
        _throw_spline_entropy_mismatch(:MetriplecticLenardBernstein)
    _warn_conservation_basis(:MetriplecticLenardBernstein, dist.basis)
    cache = CacheDict(SplineMLBCache(dist, mobility))
    solver = _dg_solver(T, length(dist), _spline_default_newton(dist))
    return MetriplecticLenardBernstein(dist, ent, ν, cache, solver, bracket)
end

# Compute normalized mobility weights `s̃ = s / n_μ` in `cache.s`, two-pass compensated
# μ-consistent moments `(n_μ, u_μ, δu_μ, ε_μ, θ_μ)`, and normalized gradient-moment vectors
# `cache.g0` and `cache.g1`. Validates `n_μ > 0` and `θ_μ > eps(PT) * ε_μ`.
function _spline_mlb_moments!(
        cache::SplineMLBCache{T, PT, VD}, f̂::AbstractArray) where {T, PT, VD}
    _spmat_t_mul!(cache.fv, cache.Φ, f̂)
    fv = cache.fv
    s = cache.s
    w = cache.w
    pts = cache.pts
    mob = cache.mobility

    max_s = zero(T)
    @inbounds for a in eachindex(fv, w, s)
        sa = w[a] * mob(fv[a])
        s[a] = sa
        asa = abs(sa)
        if isnan(asa) || asa > max_s
            max_s = asa
        end
    end

    (isfinite(max_s) && max_s > zero(PT)) || _throw_spline_mobility_mass(max_s)
    u_μ = zero(SVector{VD, T})
    if T === PT
        e = exponent(max_s)
        n_scaled = zero(T)
        @inbounds for a in eachindex(s)
            sa = ldexp(s[a], -e)
            s[a] = sa
            n_scaled += sa
        end
        (isfinite(n_scaled) && n_scaled > zero(PT)) ||
            _throw_spline_mobility_mass(ldexp(n_scaled, e))
        n_μ = ldexp(n_scaled, e)
        isfinite(n_μ) || _throw_spline_mobility_mass(n_μ)
        inv_n = inv(n_scaled)
        @inbounds for a in eachindex(s, pts)
            sa = s[a] * inv_n
            s[a] = sa
            u_μ += sa * pts[a]
        end
    else
        emax = exponent(floatmax(PT))
        e_safe = clamp(exponent(max_s), -(emax - 16), emax - 16)
        sf = ldexp(one(PT), -e_safe)
        n_scaled = zero(T)
        @inbounds for a in eachindex(s)
            sa = s[a] * sf
            s[a] = sa
            n_scaled += sa
        end
        (isfinite(n_scaled) && n_scaled > zero(PT)) ||
            _throw_spline_mobility_mass(n_scaled * ldexp(one(PT), e_safe))
        n_μ = n_scaled * ldexp(one(PT), e_safe)
        isfinite(n_μ) || _throw_spline_mobility_mass(n_μ)
        @inbounds for a in eachindex(s, pts)
            sa = s[a] / n_scaled
            s[a] = sa
            u_μ += sa * pts[a]
        end
    end

    δu_μ = zero(SVector{VD, T})
    @inbounds for a in eachindex(s, pts)
        δu_μ += s[a] * (pts[a] - u_μ)
    end

    ε_μ = zero(T)
    θ_μ = zero(T)
    @inbounds for a in eachindex(s, pts)
        sa = s[a]
        pa = pts[a]
        ca = (pa - u_μ) - δu_μ
        v2 = zero(T)
        c2 = zero(T)
        for c in 1:VD
            v2 += pa[c] * pa[c]
            c2 += ca[c] * ca[c]
        end
        ε_μ += sa * v2
        θ_μ += sa * c2
    end
    θ_μ /= PT(VD)
    (isfinite(θ_μ) && isfinite(ε_μ) && θ_μ > eps(PT) * ε_μ) || _throw_spline_spread(θ_μ)

    g0 = cache.g0
    g1 = cache.g1
    sc = cache.sc
    D = cache.D
    fill!(g1, zero(T))
    for c in 1:VD
        Dc = D[c]
        _spmat_mul!(g0[c], Dc, s)
        @inbounds for a in eachindex(s, pts, sc)
            sc[a] = s[a] * ((pts[a][c] - u_μ[c]) - δu_μ[c])
        end
        _spmat_mul!(g1, Dc, sc; add = true)
    end
    return n_μ, θ_μ
end

# Apply the normalized PSD Dougherty operator `L̃_D(f̂) * x = (1 / n_μ²) L_D(f̂) * x` into `out`,
# assuming `_spline_mlb_moments!(cache, f̂)` has already populated `cache.s`, `cache.g0`, `cache.g1`.
function _apply_normalized_lb!(
        out::AbstractArray, cache::SplineMLBCache{T, PT, VD}, x::AbstractArray,
        θ_μ) where {T, PT, VD}
    D = cache.D
    s = cache.s
    sc = cache.sc
    g0 = cache.g0
    g1 = cache.g1
    Df = cache.Df

    fill!(out, zero(eltype(out)))
    for c in 1:VD
        Dc = D[c]
        Dcx = Df[c]
        _spmat_t_mul!(Dcx, Dc, x)
        @inbounds for a in eachindex(Dcx, s, sc)
            sc[a] = θ_μ * s[a] * Dcx[a]
        end
        _spmat_mul!(out, Dc, sc; add = true)

        dot_g0 = zero(T)
        g0c = g0[c]
        @inbounds for i in eachindex(g0c)
            dot_g0 += g0c[i] * x[i]
        end
        coeff0 = θ_μ * dot_g0
        @inbounds for i in eachindex(g0c)
            out[i] -= coeff0 * g0c[i]
        end
    end

    dot_g1 = zero(T)
    @inbounds for i in eachindex(g1)
        dot_g1 += g1[i] * x[i]
    end
    coeff1 = dot_g1 / PT(VD)
    @inbounds for i in eachindex(g1)
        out[i] -= coeff1 * g1[i]
    end
    return out
end

_spline_lb_bracket_scale(n_μ, θ_μ, ::DoughertyBracket) = (n_μ, n_μ)
_spline_lb_bracket_scale(n_μ, θ_μ, ::JeyakumarBracket) = (n_μ, (n_μ / θ_μ) * n_μ)

_spline_lb_ode_scale(ν, n_μ, θ_μ, ::DoughertyBracket) = -(ν * n_μ)
_spline_lb_ode_scale(ν, n_μ, θ_μ, ::JeyakumarBracket) = -(ν * (n_μ / θ_μ) * n_μ)

@doc raw"""
    apply_bracket!(out, f̂, x, model::MetriplecticLenardBernstein{<:Any, <:Any, VD, <:SplineDistribution})

Apply the symmetric spline Lenard–Bernstein metric bracket
``\mathbb{L}(\hat{f})\,x`` (``\mathbb{L}_{\mathrm{D}}`` for [`DoughertyBracket`](@ref) or
``\mathbb{L}_{\mathrm{J}} = (n_\mu / \theta_\mu)\,\mathbb{L}_{\mathrm{D}}`` for
[`JeyakumarBracket`](@ref)) in ``O(Q)`` operations without allocating or forming a dense matrix.
The bracket is positive semi-definite with `mobility = abs`, and with `mobility = identity`
only where ``f_h`` is positive at every quadrature node.

Validates array shapes, 1-based indexing, non-aliasing, finite `f̂`, positive mobility mass
``n_\mu``, and non-degenerate spread ``\theta_\mu > \epsilon\,\varepsilon_\mu`` before writing `out`.
"""
function apply_bracket!(out::AbstractArray, f̂::AbstractArray{Tf}, x::AbstractArray{Tx},
        model::_SplineMLB{VD}) where {Tf, Tx, VD}
    sdist = model.distribution
    T = promote_type(Tf, Tx)
    _check_spline_shape(:apply_bracket!, :out, out, sdist)
    _check_spline_shape(:apply_bracket!, :f̂, f̂, sdist)
    _check_spline_shape(:apply_bracket!, :x, x, sdist)
    size(out) == size(x) ||
        _throw_spline_shape_pair(:apply_bracket!, :out, :x, size(out), size(x))
    _check_spline_eltype(:apply_bracket!, :out, out, T)
    Base.mightalias(out, f̂) && _throw_spline_alias(:apply_bracket!, :out, :f̂)
    Base.mightalias(out, x) && _throw_spline_alias(:apply_bracket!, :out, :x)
    _check_spline_coeffs_finite(:apply_bracket!, f̂)

    cache = model.cache[T]
    n_μ, θ_μ = _spline_mlb_moments!(cache, f̂)
    _apply_normalized_lb!(out, cache, x, θ_μ)
    s1, s2 = _spline_lb_bracket_scale(n_μ, θ_μ, model.bracket)
    @inbounds for i in eachindex(out)
        out[i] = (out[i] * s1) * s2
    end
    return out
end

@doc raw"""
    assemble_bracket_matrix!(L, f̂, model::MetriplecticLenardBernstein{<:Any, <:Any, VD, <:SplineDistribution})

Assemble the symmetric ``M \times M`` spline Lenard–Bernstein collision matrix
``\mathbb{L}(\hat{f})`` (``\mathbb{L}_{\mathrm{D}}`` for [`DoughertyBracket`](@ref),
``(n_\mu / \theta_\mu)\,\mathbb{L}_{\mathrm{D}}`` for [`JeyakumarBracket`](@ref)) into `L`.
"""
function assemble_bracket_matrix!(
        L::AbstractMatrix, f̂::AbstractArray{T}, model::_SplineMLB{VD}) where {T, VD}
    sdist = model.distribution
    M = length(sdist)
    _check_spline_shape(:assemble_bracket_matrix!, :f̂, f̂, sdist)
    size(L) == (M, M) ||
        _throw_spline_matrix_size(:assemble_bracket_matrix!, size(L), (M, M))
    Base.require_one_based_indexing(L)
    _check_spline_eltype(:assemble_bracket_matrix!, :L, L, T)
    Base.mightalias(L, f̂) && _throw_spline_alias(:assemble_bracket_matrix!, :L, :f̂)
    _check_spline_coeffs_finite(:assemble_bracket_matrix!, f̂)

    cache = model.cache[T]
    PT = typeof(eps(zero(T)))
    n_μ, θ_μ = _spline_mlb_moments!(cache, f̂)

    s = cache.s
    D = cache.D
    g0 = cache.g0
    g1 = cache.g1
    Q = length(s)

    fill!(L, zero(eltype(L)))
    for c in 1:VD
        Dc = D[c]
        rv = rowvals(Dc)
        nz = nonzeros(Dc)
        @inbounds for a in 1:Q
            w_a = θ_μ * s[a]
            rng = nzrange(Dc, a)
            for kj in rng
                j = rv[kj]
                wj = w_a * nz[kj]
                for ki in rng
                    L[rv[ki], j] += nz[ki] * wj
                end
            end
        end
        g0c = g0[c]
        @inbounds for j in 1:M
            g0j = θ_μ * g0c[j]
            for i in 1:M
                L[i, j] -= g0c[i] * g0j
            end
        end
    end
    inv_d = inv(PT(VD))
    @inbounds for j in 1:M
        g1j = inv_d * g1[j]
        for i in 1:M
            L[i, j] -= g1[i] * g1j
        end
    end

    s1, s2 = _spline_lb_bracket_scale(n_μ, θ_μ, model.bracket)
    @inbounds for j in 1:M, i in 1:M

        L[i, j] = (L[i, j] * s1) * s2
    end
    @inbounds for i in 1:M, j in 1:(i - 1)

        m = (L[i, j] + L[j, i]) / 2
        L[i, j] = m
        L[j, i] = m
    end
    return L
end

function _spline_entropy_value(
        f̂::AbstractArray{T}, sdist::SplineDistribution, cache) where {T}
    _check_spline_shape(:entropy_value, :f̂, f̂, sdist)
    _check_spline_coeffs_finite(:entropy_value, f̂)
    PT = typeof(eps(zero(T)))
    _spmat_t_mul!(cache.fv, cache.Φ, f̂)
    fv = cache.fv
    w = cache.w
    pts = cache.pts
    S = zero(T)
    @inbounds for a in eachindex(fv, w, pts)
        fa = fv[a]
        _check_spline_log_defined(fa, pts[a], PT)
        S += w[a] * fa * log(abs(fa))
    end
    return S
end

function _spline_entropy_gradient_core!(∇S::AbstractArray, f̂::AbstractArray{T}, cache) where {T}
    PT = typeof(eps(zero(T)))
    _spmat_t_mul!(cache.fv, cache.Φ, f̂)
    fv = cache.fv
    w = cache.w
    pts = cache.pts
    g = cache.g
    @inbounds for a in eachindex(fv, w, pts, g)
        fa = fv[a]
        _check_spline_log_defined(fa, pts[a], PT)
        g[a] = w[a] * (one(fa) + log(abs(fa)))
    end
    _spmat_mul!(∇S, cache.Φ, g)
    return ∇S
end

function _spline_entropy_gradient!(
        ∇S::AbstractArray, f̂::AbstractArray{T}, sdist::SplineDistribution, cache) where {T}
    _check_spline_shape(:entropy_gradient!, :∇S, ∇S, sdist)
    _check_spline_shape(:entropy_gradient!, :f̂, f̂, sdist)
    size(∇S) == size(f̂) ||
        _throw_spline_shape_pair(:entropy_gradient!, :∇S, :f̂, size(∇S), size(f̂))
    _check_spline_eltype(:entropy_gradient!, :∇S, ∇S, T)
    Base.mightalias(∇S, f̂) && _throw_spline_alias(:entropy_gradient!, :∇S, :f̂)
    _check_spline_coeffs_finite(:entropy_gradient!, f̂)
    return _spline_entropy_gradient_core!(∇S, f̂, cache)
end

function _apply_dg_rhs!(f̂̇::AbstractArray, f̂::AbstractArray{Tf}, ∇S::AbstractArray{Tg},
        ν, model::_AnySplineMLB) where {Tf, Tg}
    T = promote_type(Tf, Tg)
    sdist = model.distribution
    cache = model.cache[T]
    _check_spline_coeffs_finite(:collisional_vectorfield!, f̂)
    n_μ, θ_μ = _spline_mlb_moments!(cache, f̂)
    _spline_mass_solve!(cache.J, sdist, ∇S, cache.mwork)
    _apply_normalized_lb!(cache.LJ, cache, cache.J, θ_μ)
    # The mass workspace has element type T: a wider output takes the solve in `cache.J`.
    if size(f̂̇) == size(sdist) && eltype(f̂̇) === T
        _spline_mass_solve!(f̂̇, sdist, cache.LJ, cache.mwork)
    else
        _spline_mass_solve!(cache.J, sdist, cache.LJ, cache.mwork)
        copyto!(f̂̇, cache.J)
    end
    PT = typeof(eps(zero(T)))
    scale = _spline_lb_ode_scale(PT(ν), n_μ, θ_μ, model.bracket)
    @inbounds for i in eachindex(f̂̇)
        f̂̇[i] *= scale
    end
    return f̂̇
end

function collisional_vectorfield!(
        f̂̇::AbstractArray, f̂::AbstractArray{T}, model::_AnySplineMLB) where {T}
    sdist = model.distribution
    _check_spline_shape(:collisional_vectorfield!, :f̂̇, f̂̇, sdist)
    _check_spline_shape(:collisional_vectorfield!, :f̂, f̂, sdist)
    size(f̂̇) == size(f̂) ||
        _throw_spline_shape_pair(:collisional_vectorfield!, :f̂̇, :f̂, size(f̂̇), size(f̂))
    _check_spline_eltype(:collisional_vectorfield!, :f̂̇, f̂̇, T)
    Base.mightalias(f̂̇, f̂) && _throw_spline_alias(:collisional_vectorfield!, :f̂̇, :f̂)
    _check_spline_coeffs_finite(:collisional_vectorfield!, f̂)

    cache = model.cache[T]
    Base.mightalias(f̂̇, cache.dS) && _throw_vf_cache_alias()
    _spline_entropy_gradient_core!(cache.dS, f̂, cache)
    return _apply_dg_rhs!(f̂̇, f̂, cache.dS, model.ν, model)
end

function _validate_spline_mlb_state!(f̂::AbstractArray{T}, model::_AnySplineMLB) where {T}
    _check_spline_coeffs_finite(:discrete_gradient_step!, f̂)
    cache = model.cache[T]
    _spline_entropy_value(f̂, model.distribution, cache)
    _spline_mlb_moments!(cache, f̂)
    return nothing
end

function _validate_initial_state!(f̂::AbstractArray{T}, model::_AnySplineMLB) where {T}
    return _validate_spline_mlb_state!(f̂, model)
end

function _validate_accepted_state!(f̂::AbstractArray{T}, model::_AnySplineMLB) where {T}
    return _validate_spline_mlb_state!(f̂, model)
end
