# Pure B-spline Galerkin metriplectic 2D Landau collision operator (Kraus & Hirvijoki 2017)
# via dispatch on `SplineDistribution`, supporting both chunked `:dense` assembly and
# matrix-free `:sparsified` (A, K) application.

const _SplineLandau = Landau{<:Any, <:Any, <:Any, 2, <:SplineDistribution}
const _AnySplineLandau = Landau{<:Any, <:Any, <:Any, <:Any, <:SplineDistribution}

struct SplineLandauDenseBuffers{T, PT}
    L::Matrix{T}
    X::NTuple{2, SparseMatrixCSC{T, Int}}
    U11::Matrix{PT}
    U12::Matrix{PT}
    U22::Matrix{PT}
    XU::Matrix{T}
    XUt::Matrix{T}
    sA::Vector{T}
end

function SplineLandauDenseBuffers{T, PT}(
        D::NTuple{2, SparseMatrixCSC{PT, Int}}, M::Int, Q::Int) where {T, PT}
    nblk = min(_LANDAU_CHUNK, Q)
    X = map(d -> SparseMatrixCSC{T, Int}(d), D)
    return SplineLandauDenseBuffers{T, PT}(
        zeros(T, M, M), X,
        Matrix{PT}(undef, Q, nblk), Matrix{PT}(undef, Q, nblk), Matrix{PT}(undef, Q, nblk),
        Matrix{T}(undef, M, Q), Matrix{T}(undef, Q, M), Vector{T}(undef, Q))
end

# Work arrays for pure B-spline 2D `Landau` in element type `T` (with primal type `PT`).
# In `:sparsified` mode `dense === nothing`, keeping memory O(Q + M); in `:dense` mode
# `dense` holds `_LANDAU_CHUNK`-blocked buffers, keeping memory O(Q * chunk + M^2).
struct SplineLandauCache{T, PT, ST <: SplineDistribution{<:Any, <:Any, 2}, F, MT,
    DENSE <: Union{Nothing, SplineLandauDenseBuffers{T, PT}}} <: Cache{T}
    sdist::ST
    mobility::MT

    Φ::SparseMatrixCSC{PT, Int}
    D::NTuple{2, SparseMatrixCSC{PT, Int}}
    pts::Vector{SVector{2, PT}}
    w::Vector{PT}
    Φw::Vector{PT}

    fv::Vector{T}
    s::Vector{T}
    g::Vector{T}
    g1::Vector{T}
    g2::Vector{T}
    sg1::Vector{T}
    sg2::Vector{T}
    A11::Vector{T}
    A12::Vector{T}
    A22::Vector{T}
    K1::Vector{T}
    K2::Vector{T}
    flux1::Vector{T}
    flux2::Vector{T}
    J::Matrix{T}
    LJ::Matrix{T}

    v::Matrix{T}
    dS::Matrix{T}
    m::Matrix{T}
    ∇̄S::Matrix{T}
    f::Matrix{T}
    scaled_vn::Matrix{T}
    x0::Vector{T}
    last_x::Vector{T}
    mwork::SimpleSplines.KroneckerMassWorkspace{T, 2}
    dense::DENSE
    last_s_exp::Base.RefValue{Int}
end

function SplineLandauCache{T}(
        sdist::SplineDistribution{<:Any, <:Any, 2}, ::Val{F}, mobility::MT,
        Φ::SparseMatrixCSC{PT, Int}, D::NTuple{2, SparseMatrixCSC{PT, Int}},
        pts::Vector{SVector{2, PT}}, w::Vector{PT},
        Φw::Vector{PT} = Φ * w) where {T, PT, F, MT}
    M = length(sdist)
    Q = length(w)
    sz = size(sdist)
    dense = F === :dense ? SplineLandauDenseBuffers{T, PT}(D, M, Q) : nothing
    mwork = mass_workspace(mass_operator(sdist), T)
    return SplineLandauCache{T, PT, typeof(sdist), F, MT, typeof(dense)}(
        sdist, mobility, Φ, D, pts, w, Φw,
        Vector{T}(undef, Q), Vector{T}(undef, Q), Vector{T}(undef, Q),
        Vector{T}(undef, Q), Vector{T}(undef, Q), Vector{T}(undef, Q), Vector{T}(undef, Q),
        zeros(T, Q), zeros(T, Q), zeros(T, Q),
        Vector{T}(undef, Q), Vector{T}(undef, Q), Vector{T}(undef, Q), Vector{T}(undef, Q),
        zeros(T, sz), zeros(T, sz),
        zeros(T, sz), zeros(T, sz), zeros(T, sz), zeros(T, sz), zeros(T, sz), zeros(T, sz),
        Vector{T}(undef, M), Vector{T}(undef, M), mwork, dense, Ref(0))
end

function SplineLandauCache{T}(
        sdist::SplineDistribution{<:Any, <:Any, 2}, fval::Val{F},
        mobility::MT) where {T, F, MT}
    PT = typeof(eps(zero(T)))
    Φ, D, pts, w = _spline_tabulations(sdist, PT)
    return SplineLandauCache{T}(sdist, fval, mobility, Φ, D, pts, w)
end

function SplineLandauCache(
        sdist::SplineDistribution{T, <:Any, 2}, fval::Val{F}, mobility::MT) where {T, F, MT}
    return SplineLandauCache{T}(sdist, fval, mobility)
end

Base.eltype(::Type{<:SplineLandauCache{T}}) where {T} = T

function Cache(AT::Type, c::SplineLandauCache{<:Any, PT, <:Any, F}) where {PT, F}
    APT = typeof(eps(zero(AT)))
    if APT === PT
        return SplineLandauCache{AT}(
            c.sdist, Val(F), c.mobility, c.Φ, c.D, c.pts, c.w, c.Φw)
    else
        return SplineLandauCache{AT}(c.sdist, Val(F), c.mobility)
    end
end

function CacheType(
        AT::Type, ::SplineLandauCache{<:Any, <:Any, ST, F, MT}) where {ST, F, MT}
    APT = typeof(eps(zero(AT)))
    DENSE = F === :dense ? SplineLandauDenseBuffers{AT, APT} : Nothing
    return SplineLandauCache{AT, APT, ST, F, MT, DENSE}
end

@doc raw"""
    Landau(distribution::SplineDistribution{T, XD, 2}, entropy::CollisionEntropy;
        γ = -3, ν = 1.0, formulation = :sparsified, mobility = abs)

Pure B-spline Galerkin metriplectic 2D Landau collision operator on `distribution`:

```math
\mathbb{M}\,\dot{\hat{f}} = -\nu\, \mathbb{L}_{\mathrm{L}}(\hat{f})\,
  \mathbb{M}^{-1}\nabla_{\hat{f}} S_h(\hat{f}) ,
```

with Landau kernel ``U(u) = |u|^{\gamma+2}(\mathbb{I} - \hat{u}\hat{u}^\mathsf{T})`` for
finite ``\gamma > -6`` (in the element type of `distribution`).

Two mathematically identical application modes are selected by `formulation`:

- `:sparsified` (default): matrix-free ``(A, K)`` application without forming the dense
  ``M \times M`` matrix ``\mathbb{L}_{\mathrm{L}}``, using ``O(Q + M)`` storage.
- `:dense`: chunked `_LANDAU_CHUNK` assembly of ``\mathbb{L}_{\mathrm{L}}`` followed by
  matrix–vector multiplication, using ``O(Q \cdot \text{chunk} + M^2)`` storage.

With `mobility = abs`, ``\mathbb{L}_{\mathrm{L}}`` is unconditionally symmetric positive
semi-definite even on sign-changing ``f_h``; `mobility = identity` selects the signed
Kraus–Hirvijoki mobility on positive ``f_h``. Logs a warning once if
`polynomial_reproduction(distribution.basis) < 2`.
"""
function Landau(
        dist::SplineDistribution{T, XD, VD}, ent::CollisionEntropy;
        γ::G = -3, ν::D = 1.0, formulation::Symbol = :sparsified,
        mobility::MT = abs) where {T, XD, VD, G <: Real, D, MT}
    VD == 2 || throw(ArgumentError(
        "Landau: pure spline Landau requires 2D velocity space (VD == 2), got VD = $(VD)"))
    γ isa Bool && throw(ArgumentError(
        "Landau: the kernel exponent γ must not be Bool, got γ = $(γ)"))
    _check_landau_exponent(γ, :Landau)
    isfinite(T(γ)) && T(γ) > -6 || throw(ArgumentError(
        "Landau: the kernel exponent must be finite and γ > -6 in $(T), got γ = $(γ)"))
    _check_spline_ν(:Landau, ν, T)
    formulation in (:dense, :sparsified) || throw(ArgumentError(
        "Landau: formulation must be :dense or :sparsified, got :$(formulation)"))
    ent.distribution isa SplineDistribution &&
    ent.distribution.quadrature === dist.quadrature ||
        _throw_spline_entropy_mismatch(:Landau)
    _warn_conservation_basis(:Landau, dist.basis)
    cache = CacheDict(SplineLandauCache(dist, Val(formulation), mobility))
    solver = _dg_solver(T, length(dist), _spline_default_newton(dist))
    return Landau(dist, ent, ν, γ, cache, solver)
end

# Populate `cache.s` scaled by `2^(-e)` and return the power-of-two exponent `e` so `cache.s`
# stays away from overflow/underflow in `s_a * s_b` products for both primal (`T === PT`) and
# dual/generic (`T !== PT`) element types without introducing rounding error.
function _spline_landau_weights!(
        cache::SplineLandauCache{T, PT}, f̂::AbstractArray) where {T, PT}
    _spmat_t_mul!(cache.fv, cache.Φ, f̂)
    fv = cache.fv
    w = cache.w
    s = cache.s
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
    if isfinite(max_s) && max_s > zero(PT)
        if T === PT
            e = exponent(max_s)
            @inbounds for a in eachindex(s)
                s[a] = ldexp(s[a], -e)
            end
            cache.last_s_exp[] = e
            return e
        else
            emax_half = exponent(floatmax(PT)) ÷ 2
            e_safe = clamp(exponent(max_s), -emax_half, emax_half)
            if e_safe != 0
                sf = ldexp(one(PT), -e_safe)
                @inbounds for a in eachindex(s)
                    s[a] *= sf
                end
            end
            cache.last_s_exp[] = e_safe
            return e_safe
        end
    end
    cache.last_s_exp[] = 0
    return 0
end

# Sparsified matrix-free application `out = L_L(f̂) * x` using one symmetric O(Q²) sweep for
# `(A, K)` with O(Q) storage and zero allocations.
function _apply_spline_landau_sparsified!(
        out::AbstractArray, cache::SplineLandauCache{T, PT}, f̂::AbstractArray,
        x::AbstractArray, γ) where {T, PT}
    s_exp = _spline_landau_weights!(cache, f̂)
    D1, D2 = cache.D
    pts = cache.pts
    s = cache.s
    g1 = cache.g1
    g2 = cache.g2
    sg1 = cache.sg1
    sg2 = cache.sg2
    A11 = cache.A11
    A12 = cache.A12
    A22 = cache.A22
    K1 = cache.K1
    K2 = cache.K2
    flux1 = cache.flux1
    flux2 = cache.flux2
    Q = length(s)

    _spmat_t_mul!(g1, D1, x)
    _spmat_t_mul!(g2, D2, x)
    @inbounds for a in 1:Q
        sa = s[a]
        sg1[a] = sa * g1[a]
        sg2[a] = sa * g2[a]
        A11[a] = zero(T)
        A12[a] = zero(T)
        A22[a] = zero(T)
        K1[a] = zero(T)
        K2[a] = zero(T)
    end

    @inbounds for a in 1:(Q - 1)
        pa = pts[a]
        sa = s[a]
        sg1a = sg1[a]
        sg2a = sg2[a]
        a11 = A11[a]
        a12 = A12[a]
        a22 = A22[a]
        k1 = K1[a]
        k2 = K2[a]
        for b in (a + 1):Q
            U = kernel(pa, pts[b], γ)
            u11 = U[1, 1]
            u12 = U[1, 2]
            u22 = U[2, 2]
            sb = s[b]
            a11 += sb * u11
            a12 += sb * u12
            a22 += sb * u22
            sg1b = sg1[b]
            sg2b = sg2[b]
            k1 += u11 * sg1b + u12 * sg2b
            k2 += u12 * sg1b + u22 * sg2b

            A11[b] += sa * u11
            A12[b] += sa * u12
            A22[b] += sa * u22
            K1[b] += u11 * sg1a + u12 * sg2a
            K2[b] += u12 * sg1a + u22 * sg2a
        end
        A11[a] = a11
        A12[a] = a12
        A22[a] = a22
        K1[a] = k1
        K2[a] = k2
    end

    @inbounds for a in 1:Q
        sa = s[a]
        g1a = g1[a]
        g2a = g2[a]
        flux1[a] = sa * (A11[a] * g1a + A12[a] * g2a - K1[a])
        flux2[a] = sa * (A12[a] * g1a + A22[a] * g2a - K2[a])
    end

    _spmat_mul!(out, D1, flux1)
    _spmat_mul!(out, D2, flux2; add = true)
    if s_exp != 0
        if T === PT
            @inbounds for i in eachindex(out)
                out[i] = ldexp(ldexp(out[i], s_exp), s_exp)
            end
        else
            us = ldexp(one(PT), s_exp)
            @inbounds for i in eachindex(out)
                out[i] = (out[i] * us) * us
            end
        end
    end
    return out
end

# Chunked `_LANDAU_CHUNK` assembly of the symmetric `M × M` matrix `L = L_L(f̂)` scaled by
# `ldexp(1, -2 * s_exp)`, returning `s_exp::Int` so `:dense` `apply_bracket!` can multiply by
# `x` before unscaling without intermediate overflow/underflow.
function _assemble_spline_landau_L_scaled!(
        L::AbstractMatrix, cache::SplineLandauCache{T, PT},
        dbufs::SplineLandauDenseBuffers{T, PT}, f̂::AbstractArray, γ) where {T, PT}
    s_exp = _spline_landau_weights!(cache, f̂)
    D = cache.D
    pts = cache.pts
    s = cache.s
    A11 = cache.A11
    A12 = cache.A12
    A22 = cache.A22
    Q = length(s)
    M = size(L, 1)

    @inbounds for a in 1:Q
        A11[a] = zero(T)
        A12[a] = zero(T)
        A22[a] = zero(T)
    end
    @inbounds for a in 1:(Q - 1)
        pa = pts[a]
        sa = s[a]
        t11 = A11[a]
        t12 = A12[a]
        t22 = A22[a]
        for b in (a + 1):Q
            U = kernel(pa, pts[b], γ)
            u11 = U[1, 1]
            u12 = U[1, 2]
            u22 = U[2, 2]
            sb = s[b]
            t11 += sb * u11
            t12 += sb * u12
            t22 += sb * u22
            A11[b] += sa * u11
            A12[b] += sa * u12
            A22[b] += sa * u22
        end
        A11[a] = t11
        A12[a] = t12
        A22[a] = t22
    end
    Acd = ((A11, A12), (A12, A22))

    fill!(L, zero(eltype(L)))
    sA = dbufs.sA
    for c in 1:2, d in 1:2

        A = Acd[c][d]
        @inbounds for a in 1:Q
            sA[a] = s[a] * A[a]
        end
        Dc, Dd = D[c], D[d]
        rv_c, nz_c = rowvals(Dc), nonzeros(Dc)
        rv_d, nz_d = rowvals(Dd), nonzeros(Dd)
        @inbounds for a in 1:Q
            sAa = sA[a]
            rng_c = nzrange(Dc, a)
            for kd in nzrange(Dd, a)
                j = rv_d[kd]
                wj = sAa * nz_d[kd]
                for kc in rng_c
                    L[rv_c[kc], j] += nz_c[kc] * wj
                end
            end
        end
    end

    Xs = dbufs.X
    for c in 1:2
        Dc, Xc = D[c], Xs[c]
        nz_d = nonzeros(Dc)
        nz_x = nonzeros(Xc)
        @inbounds for a in 1:Q
            sa = s[a]
            for k in nzrange(Dc, a)
                nz_x[k] = nz_d[k] * sa
            end
        end
    end

    U11 = dbufs.U11
    U12 = dbufs.U12
    U22 = dbufs.U22
    XU = dbufs.XU
    XUt = dbufs.XUt
    chunk = size(U11, 2)

    for lo in 1:chunk:Q
        hi = min(lo + chunk - 1, Q)
        nb = hi - lo + 1
        Ub11 = view(U11, :, 1:nb)
        Ub12 = view(U12, :, 1:nb)
        Ub22 = view(U22, :, 1:nb)
        @inbounds for (ii, a) in enumerate(lo:hi)
            pa = pts[a]
            for b in 1:Q
                U = kernel(pa, pts[b], γ)
                Ub11[b, ii] = U[1, 1]
                Ub12[b, ii] = U[1, 2]
                Ub22[b, ii] = U[2, 2]
            end
        end
        Ucd = ((Ub11, Ub12), (Ub12, Ub22))

        for c in 1:2, d in 1:2

            Xc, Xd = Xs[c], Xs[d]
            Ub = Ucd[c][d]
            rv_c, nz_c = rowvals(Xc), nonzeros(Xc)
            rv_d, nz_d = rowvals(Xd), nonzeros(Xd)
            fill!(XUt, zero(T))
            @inbounds for ii in 1:nb, k in nzrange(Xc, lo + ii - 1)

                r = rv_c[k]
                x = nz_c[k]
                @simd for b in 1:Q
                    XUt[b, r] += x * Ub[b, ii]
                end
            end
            transpose!(XU, XUt)
            @inbounds for b in 1:Q, k in nzrange(Xd, b)

                j = rv_d[k]
                x = nz_d[k]
                @simd for i in 1:M
                    L[i, j] -= x * XU[i, b]
                end
            end
        end
    end

    @inbounds for i in 1:M, j in 1:(i - 1)

        m = (L[i, j] + L[j, i]) / 2
        L[i, j] = m
        L[j, i] = m
    end
    return s_exp
end

function _assemble_spline_landau_L!(
        L::AbstractMatrix, cache::SplineLandauCache{T, PT},
        dbufs::SplineLandauDenseBuffers{T, PT}, f̂::AbstractArray, γ) where {T, PT}
    s_exp = _assemble_spline_landau_L_scaled!(L, cache, dbufs, f̂, γ)
    if s_exp != 0
        M = size(L, 1)
        if T === PT
            @inbounds for j in 1:M, i in 1:M

                L[i, j] = ldexp(ldexp(L[i, j], s_exp), s_exp)
            end
        else
            us = ldexp(one(PT), s_exp)
            @inbounds for j in 1:M, i in 1:M

                L[i, j] = (L[i, j] * us) * us
            end
        end
    end
    return L
end

function _apply_spline_landau_dispatch!(
        out::AbstractArray, cache::SplineLandauCache{T, PT, <:Any, :sparsified},
        f̂::AbstractArray, x::AbstractArray, γ) where {T, PT}
    return _apply_spline_landau_sparsified!(out, cache, f̂, x, γ)
end

function _apply_spline_landau_dispatch!(
        out::AbstractArray, cache::SplineLandauCache{T, PT, <:Any, :dense},
        f̂::AbstractArray, x::AbstractArray, γ) where {T, PT}
    L = cache.dense.L
    s_exp = _assemble_spline_landau_L_scaled!(L, cache, cache.dense, f̂, γ)
    M = size(L, 1)
    @inbounds for i in 1:M
        acc = zero(eltype(out))
        for j in 1:M
            acc += L[i, j] * x[j]
        end
        out[i] = acc
    end
    if s_exp != 0
        if T === PT
            @inbounds for i in eachindex(out)
                out[i] = ldexp(ldexp(out[i], s_exp), s_exp)
            end
        else
            us = ldexp(one(PT), s_exp)
            @inbounds for i in eachindex(out)
                out[i] = (out[i] * us) * us
            end
        end
    end
    return out
end

@doc raw"""
    apply_bracket!(out, f̂, x, model::Landau{<:Any, <:Any, <:Any, 2, <:SplineDistribution})

Apply the symmetric positive semi-definite 2D spline Landau collision operator
``\mathbb{L}_{\mathrm{L}}(\hat{f})\,x`` into `out`, using either matrix-free `:sparsified`
``(A, K)`` evaluation or chunked `:dense` assembly according to the model's `formulation`.

Validates array shapes, 1-based indexing, non-aliasing, and finite `f̂` before writing `out`.
"""
function apply_bracket!(out::AbstractArray, f̂::AbstractArray{Tf}, x::AbstractArray{Tx},
        model::_SplineLandau) where {Tf, Tx}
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
    return _apply_spline_landau_dispatch!(out, cache, f̂, x, model.γ)
end

@doc raw"""
    assemble_bracket_matrix!(L, f̂, model::Landau{<:Any, <:Any, <:Any, 2, <:SplineDistribution})

Assemble the symmetric ``M \times M`` spline Landau collision matrix
``\mathbb{L}_{\mathrm{L}}(\hat{f})`` into `L` using chunked `_LANDAU_CHUNK` kernel blocks.
"""
function assemble_bracket_matrix!(
        L::AbstractMatrix, f̂::AbstractArray{T}, model::_SplineLandau) where {T}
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
    dbufs = cache.dense === nothing ?
            SplineLandauDenseBuffers{T, PT}(cache.D, M, length(cache.w)) : cache.dense
    return _assemble_spline_landau_L!(L, cache, dbufs, f̂, model.γ)
end

function _apply_dg_rhs!(f̂̇::AbstractArray, f̂::AbstractArray{Tf}, ∇S::AbstractArray{Tg},
        ν, model::_SplineLandau) where {Tf, Tg}
    T = promote_type(Tf, Tg)
    PT = typeof(eps(zero(T)))
    sdist = model.distribution
    cache = model.cache[T]
    _check_spline_coeffs_finite(:collisional_vectorfield!, f̂)
    _spline_mass_solve!(cache.J, sdist, ∇S, cache.mwork)
    _apply_spline_landau_dispatch!(cache.LJ, cache, f̂, cache.J, model.γ)
    if size(f̂̇) == size(sdist)
        _spline_mass_solve!(f̂̇, sdist, cache.LJ, cache.mwork)
    else
        _spline_mass_solve!(cache.J, sdist, cache.LJ, cache.mwork)
        copyto!(f̂̇, cache.J)
    end
    scale = -PT(ν)
    @inbounds for i in eachindex(f̂̇)
        f̂̇[i] *= scale
    end
    return f̂̇
end

function collisional_vectorfield!(
        f̂̇::AbstractArray, f̂::AbstractArray{T}, model::_SplineLandau) where {T}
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

function _update_spline_preconditioner!(
        P::_SplineStiffnessPreconditioner{T, 2}, model::_SplineLandau,
        x::AbstractVector, h, vn::AbstractArray) where {T}
    cache = model.cache[T]
    e = cache.last_s_exp[]
    A11 = cache.A11
    A22 = cache.A22
    Q = length(A11)
    a1 = zero(T)
    a2 = zero(T)
    @inbounds for i in 1:Q
        a1 += A11[i]
        a2 += A22[i]
    end
    a1 = ldexp(a1 / T(Q), e)
    a2 = ldexp(a2 / T(Q), e)
    c = 0.5 * Float64(h) * Float64(model.ν)
    α1 = T(c * Float64(a1))
    α2 = T(c * Float64(a2))
    P.α[1] = (a1 > zero(T) && isfinite(α1) && α1 > zero(T)) ? α1 : zero(T)
    P.α[2] = (a2 > zero(T) && isfinite(α2) && α2 > zero(T)) ? α2 : zero(T)
    return nothing
end

function _validate_spline_landau_state!(f̂::AbstractArray{T}, model::_SplineLandau) where {T}
    _check_spline_coeffs_finite(:discrete_gradient_step!, f̂)
    _spline_entropy_value(f̂, model.distribution, model.cache[T])
    return nothing
end

function _validate_initial_state!(f̂::AbstractArray{T}, model::_SplineLandau) where {T}
    return _validate_spline_landau_state!(f̂, model)
end

function _validate_accepted_state!(f̂::AbstractArray{T}, model::_SplineLandau) where {T}
    return _validate_spline_landau_state!(f̂, model)
end

# Shared entropy, discrete-gradient, and `CollisionIntegrator` hooks for pure B-spline
# metriplectic collision operators (`MetriplecticLenardBernstein` and `Landau`).
const _AbstractSplineMetriplectic = Union{_AnySplineMLB, _SplineLandau}

function entropy_value(f̂::AbstractArray{T}, model::_AbstractSplineMetriplectic) where {T}
    return _spline_entropy_value(f̂, model.distribution, model.cache[T])
end

function entropy_gradient!(
        ∇S::AbstractArray, f̂::AbstractArray{T}, model::_AbstractSplineMetriplectic) where {T}
    return _spline_entropy_gradient!(∇S, f̂, model.distribution, model.cache[T])
end

_supports_discrete_gradient(::_AbstractSplineMetriplectic) = true
_allows_dg_jacobian(::_AbstractSplineMetriplectic) = true
_default_dg_gradient(::_AbstractSplineMetriplectic) = AVFGradient(5)
_default_dg_method(m::_AbstractSplineMetriplectic) = _spline_default_newton(m.distribution)
_is_default_dg_method(::_AbstractSplineMetriplectic, method) = false
_dg_node_buffer(m::_AbstractSplineMetriplectic, ::Type{T}) where {T} = m.cache[T].v
_dg_grad_buffer(m::_AbstractSplineMetriplectic, ::Type{T}) where {T} = m.cache[T].dS
_model_dg_solver(m::_AbstractSplineMetriplectic) = m.solver
_check_step_model(::_AbstractSplineMetriplectic) = nothing

function _default_scheme(::_AbstractSplineMetriplectic, ::Nothing)
    DiscreteGradientScheme(AVFGradient(5))
end
function _default_scheme(::_AbstractSplineMetriplectic, gradient::DiscreteGradient)
    return DiscreteGradientScheme(gradient)
end
function _default_method(m::_AbstractSplineMetriplectic, ::CollisionScheme)
    return _spline_default_newton(m.distribution)
end
_default_max_iters(::_AbstractSplineMetriplectic, ::CollisionScheme) = 100
_default_solver_norm(::_AbstractSplineMetriplectic) = GeometricSolvers.MaxNorm()
_allows_jacobian(::_AbstractSplineMetriplectic, ::CollisionScheme) = true
_catch_trial_domain_error(::_AbstractSplineMetriplectic) = true
_endpoint_rhs_history(::_AbstractSplineMetriplectic) = false
_default_extrapolate(::_AbstractSplineMetriplectic, ::MidpointScheme) = false

function _spline_step_scale_exponent(
        vn::AbstractArray{T}, model::_AbstractSplineMetriplectic) where {T}
    mob = model.cache[T].mobility
    (mob === abs || mob === identity) || return 0
    max_v = zero(T)
    @inbounds for i in eachindex(vn)
        a = abs(vn[i])
        if isnan(a) || a > max_v
            max_v = a
        end
    end
    (isfinite(max_v) && max_v > zero(T) && abs(exponent(max_v)) > 32) || return 0
    return exponent(max_v)
end

_spline_is_deg2(model::_AnySplineMLB) = !(model.bracket isa DoughertyBracket)
_spline_is_deg2(::_SplineLandau) = true
function _spline_scaled_vn(vn, model::_AbstractSplineMetriplectic, ::Type{T}) where {T}
    model.cache[T].scaled_vn
end
_spline_phi_w(model::_AbstractSplineMetriplectic, ::Type{T}) where {T} = model.cache[T].Φw
function _spline_entropy_shift(
        e::Int, model::_AbstractSplineMetriplectic, ::Type{T}) where {T}
    (e == 0 || polynomial_reproduction(model.distribution.basis) ≥ 0) && return zero(T)
    return T(e) * log(T(2))
end

function _validate_unscaled_spline_state!(
        f̂::AbstractArray{T}, model::_AbstractSplineMetriplectic) where {T}
    _check_spline_coeffs_finite(:discrete_gradient_step!, f̂)
    _spline_entropy_value(f̂, model.distribution, model.cache[T])
    return nothing
end
