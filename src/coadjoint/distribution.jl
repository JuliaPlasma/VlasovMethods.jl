@doc raw"""
    AbstractCoadjointBasis{T <: AbstractFloat}

Abstract supertype of 1D spatial bases for the 1D1V coadjoint-orbit density-operator
representation ``\rho = U \Lambda U^\dagger`` in floating-point precision `T`.

Concrete subtypes are the periodic [`CoadjointFourierBasis`](@ref) and
[`CoadjointSplineBasis`](@ref), and the reflecting-wall [`CoadjointSineBasis`](@ref).
Callers access the basis precision via `eltype(b)`, the number of degrees of freedom via
`length(b)` (or `b.N`), the domain via `b.domain`, its length (the period of a periodic basis)
via `b.L`, and the semiclassical parameter via `b.hbar`.
"""
abstract type AbstractCoadjointBasis{T <: AbstractFloat} end

Base.eltype(::AbstractCoadjointBasis{T}) where {T <: AbstractFloat} = T
Base.length(b::AbstractCoadjointBasis) = b.N

@doc raw"""
    coadjoint_hbar(L::Real, V_eff::Real, rank::Integer)

Return the decoupled semiclassical parameter

```math
\hbar(r) = \frac{L V_{\mathrm{eff}}}{\pi r}
```

in `T = promote_type(typeof(float(L)), typeof(float(V_eff)))`, where `L` is the spatial period,
`V_eff` is the effective velocity half-width, and `rank` is the target coadjoint-orbit rank ``r``.

Throws an `ArgumentError` unless `L` and `V_eff` are finite and strictly positive in `T`,
`rank ≥ 1`, and the resulting `hbar` is finite and strictly positive in `T`.

Evaluates in plain `T` arithmetic and does not rescale intermediate quantities, so arguments
whose product `L * V_eff`, rank `T(rank)` or quotient approach `floatmin(T)` or `floatmax(T)`
(reached easily in `Float16`) can underflow or overflow; a result that is then not finite and
strictly positive throws the `ArgumentError` above.
"""
function coadjoint_hbar(L::Real, V_eff::Real, rank::Integer)
    T = promote_type(typeof(float(L)), typeof(float(V_eff)))
    L_T = convert(T, L)
    V_T = convert(T, V_eff)
    isfinite(L_T) && L_T > zero(T) ||
        throw(ArgumentError("coadjoint_hbar: L must be finite and positive in $T, got $L"))
    isfinite(V_T) && V_T > zero(T) ||
        throw(ArgumentError("coadjoint_hbar: V_eff must be finite and positive in $T, got $V_eff"))
    rank >= 1 ||
        throw(ArgumentError("coadjoint_hbar: rank must be ≥ 1, got $rank"))
    hbar = (L_T * V_T) / (T(π) * T(rank))
    isfinite(hbar) && hbar > zero(T) ||
        throw(ArgumentError(
            "coadjoint_hbar: resulting hbar = $hbar is not finite and positive in $T"))
    return hbar
end

function _check_coadjoint_grid(::Type{T}, domain::Tuple{Real, Real}, N::Integer,
        hbar::Real, caller::AbstractString) where {T <: AbstractFloat}
    T <: Union{Float32, Float64} ||
        throw(ArgumentError(
            "$caller requires T = Float32 or Float64, which LAPACK factorises, got T = $T"))
    N >= 4 && iseven(N) ||
        throw(ArgumentError("$caller requires an even N ≥ 4, got N = $N"))
    a = convert(T, domain[1])
    b = convert(T, domain[2])
    L = b - a
    isfinite(a) && isfinite(b) && isfinite(L) && L > zero(T) ||
        throw(ArgumentError(
            "$caller requires a finite domain (a, b) with b > a in $T, got ($a, $b)"))
    hbar_T = convert(T, hbar)
    isfinite(hbar_T) && hbar_T > zero(T) ||
        throw(ArgumentError(
            "$caller requires finite hbar > 0 in $T, got $hbar (converted to $hbar_T)"))
    hbar_T >= floatmin(T) ||
        throw(ArgumentError(
            "$caller requires hbar ≥ floatmin($T) = $(floatmin(T)), got subnormal $hbar_T"))
    N_int = Int(N)
    hx = L / T(N_int)
    hv = (T(2) * T(π) * hbar_T) / L
    isfinite(hx) && hx > zero(T) && isfinite(hv) && hv >= floatmin(T) ||
        throw(ArgumentError(
            "$caller grid spacings (hx = $hx, hv = $hv) require finite hx > 0 and hv ≥ floatmin($T)"))
    all(j -> a + T(j) * hx > a + T(j - 1) * hx, 1:(N_int - 1)) &&
    a + T(N_int - 1) * hx < b ||
        throw(ArgumentError(
            "$caller grid nodes a + j * hx collapse in $T for domain ($a, $b) and N = $N_int; " *
            "use a higher precision or shift the domain"))
    return a, b, L, N_int, hbar_T, hx, hv
end

@doc raw"""
    CoadjointFourierBasis{T <: AbstractFloat}(domain::Tuple{Real, Real}, N::Integer; hbar::Real)
    CoadjointFourierBasis(domain::Tuple{Real, Real}, N::Integer; hbar::Real)
    CoadjointFourierBasis(L::Real, N::Integer; hbar::Real)

Uniform periodic Fourier spectral basis on `domain = (a, b)` with period ``L = b - a``, even
mode count `N ≥ 4`, and semiclassical parameter `hbar > 0` in floating-point precision
`T ∈ {Float32, Float64}`, the element types that LAPACK factorises.

Stores the spatial nodes `x`, discrete wavenumbers `k` (in FFTW order), momentum-lattice
velocities `v = hbar .* k`, zero-mean periodic Poisson Green multipliers `G_hat`
(`0` at mode 1, `1 / k[m]^2` otherwise), and kinetic eigenvalues `T_kin = v.^2 / 2`.
When `T` is not given explicitly, it is promoted from the endpoints of `domain` (or `L`), and
`hbar` is converted to `T` before validation.

Throws an `ArgumentError` for any other `T`, odd `N`, `N < 4`, non-finite or non-increasing
`domain`, non-finite, non-positive or subnormal `hbar` in `T`, a subnormal `hv`, nodes that
collapse in `T`, or extreme `(L, hbar)` scales that overflow the spectral operators in `T`.
"""
struct CoadjointFourierBasis{T <: AbstractFloat} <: AbstractCoadjointBasis{T}
    domain::Tuple{T, T}
    N::Int
    L::T
    hx::T
    hv::T
    hbar::T
    x::Vector{T}
    k::Vector{T}
    v::Vector{T}
    G_hat::Vector{T}
    T_kin::Vector{T}

    function CoadjointFourierBasis{T}(
            domain::Tuple{Real, Real}, N::Integer; hbar::Real) where {T <: AbstractFloat}
        a, b, L, N_int, hbar_T, hx, hv = _check_coadjoint_grid(
            T, domain, N, hbar, "CoadjointFourierBasis")
        x = T[a + T(j - 1) * hx for j in 1:N_int]
        half_N = N_int ÷ 2
        k_scale = (T(2) * T(π)) / L
        k = T[j == 1 ? zero(T) : k_scale * T(j <= half_N ? j - 1 : j - 1 - N_int)
              for j in 1:N_int]
        v = hbar_T .* k
        G_hat = T[iszero(km) ? zero(T) : inv(km)^2 for km in k]
        T_kin = (v ./ T(2)) .* v
        all(isfinite, k) && all(isfinite, v) && all(isfinite, G_hat) &&
        all(isfinite, T_kin) ||
            throw(ArgumentError(
                "CoadjointFourierBasis spectral operators overflowed in $T for L = $L, hbar = $hbar_T"))
        return new{T}((a, b), N_int, L, hx, hv, hbar_T, x, k, v, G_hat, T_kin)
    end
end

function CoadjointFourierBasis(domain::Tuple{Real, Real}, N::Integer; hbar::Real)
    T = promote_type(typeof(float(domain[1])), typeof(float(domain[2])))
    return CoadjointFourierBasis{T}(domain, N; hbar)
end

function CoadjointFourierBasis(L::Real, N::Integer; hbar::Real)
    T = typeof(float(L))
    return CoadjointFourierBasis{T}((zero(T), convert(T, L)), N; hbar)
end

function _validate_spline_dims(N::Integer, p::Integer)
    p >= 1 ||
        throw(ArgumentError("CoadjointSplineBasis requires degree ≥ 1, got degree = $p"))
    N > p ||
        throw(ArgumentError(
            "CoadjointSplineBasis requires N > degree, got N = $N, degree = $p"))
    return nothing
end

function _validate_spline_xbasis(
        xbasis::PeriodicBSplineBasis{T}, hbar::Real) where {T <: AbstractFloat}
    xbasis.mesh isa UniformMesh ||
        throw(ArgumentError(
            "CoadjointSplineBasis requires a PeriodicBSplineBasis on a UniformMesh, " *
            "got $(nameof(typeof(xbasis.mesh)))"))
    N = nbasis(xbasis)
    p = degree(xbasis)
    _validate_spline_dims(N, p)
    dom = domain(xbasis)
    a_raw = leftendpoint(dom)
    b_raw = rightendpoint(dom)
    a, b, L, N_int, hbar_T, hx, hv = _check_coadjoint_grid(
        T, (a_raw, b_raw), N, hbar, "CoadjointSplineBasis")
    return a, b, L, N_int, p, hbar_T, hx, hv
end

function _build_spline_operators(xbasis::PeriodicBSplineBasis{T}, L::T,
        N_int::Int, p::Int, hbar_T::T) where {T <: AbstractFloat}
    quad = SplineQuadrature(xbasis; nq = max(5, quadrature_order(p)))
    B0 = basis_values(quad, 0)
    B0T = SparseMatrixCSC(transpose(B0))
    wq = collect(T, quadrature_weights(quad))
    xq = collect(T, quadrature_nodes(quad))
    m_int = collect(T, basis_integrals(quad))
    M = mass_matrix(quad)
    K = stiffness_matrix(quad)
    D = derivative_matrix(quad)

    M_eig = real.(fft(Vector{T}(M[:, 1])))
    K_eig = real.(fft(Vector{T}(K[:, 1])))
    K_pinv_eig = T[m == 1 ? zero(T) : inv(K_eig[m]) for m in 1:N_int]
    T_eig = K_eig .* (T(0.5) .* (hbar_T ./ M_eig))
    T_eig[1] = zero(T)

    half_N = N_int ÷ 2
    k_scale = (T(2) * T(π)) / L
    k = T[j == 1 ? zero(T) : k_scale * T(j <= half_N ? j - 1 : j - 1 - N_int)
          for j in 1:N_int]
    v = hbar_T .* k

    all(isfinite, M_eig) && all(>(zero(T)), M_eig) &&
    all(isfinite, K_eig) && all(isfinite, K_pinv_eig) &&
    all(isfinite, T_eig) && all(isfinite, k) && all(isfinite, v) ||
        throw(ArgumentError(
            "CoadjointSplineBasis spectral operators overflowed in $T for L = $L, hbar = $hbar_T"))
    return quad, k, v, B0, B0T, wq, xq, m_int, M, K, D, M_eig, K_eig, K_pinv_eig, T_eig
end

@doc raw"""
    CoadjointSplineBasis(xbasis::PeriodicBSplineBasis{T}; hbar::Real)
    CoadjointSplineBasis{T}(domain::Tuple{Real, Real}, N::Integer, degree::Integer = 3; hbar::Real)
    CoadjointSplineBasis(domain::Tuple{Real, Real}, N::Integer, degree::Integer = 3; hbar::Real)
    CoadjointSplineBasis(L::Real, N::Integer, degree::Integer = 3; hbar::Real)

Uniform periodic B-spline Galerkin basis for the 1D1V coadjoint-orbit representation in precision
`T ∈ {Float32, Float64}`, the element types that LAPACK factorises. Wraps a
`PeriodicBSplineBasis{T}` on a `UniformMesh` with even `N = nbasis(xbasis) ≥ 4`, polynomial
`degree ≥ 1` (`N > degree`), finite positive period `L = b - a`, and `hbar > 0` in `T`.

Precomputes the `SplineQuadrature` with `nq = max(5, quadrature_order(degree(xbasis)))`, sparse
evaluation and Galerkin matrices (`B0`, `B0T`, `M`, `K`, `D`), quadrature nodes `xq`, weights `wq`,
basis integrals `m_int`, and circulant eigenvalues `M_eig`, `K_eig`, `K_pinv_eig` (`0` at mode 1),
and `T_eig = (hbar / 2) .* (K_eig ./ M_eig)` (`0` at mode 1). `T_eig` approximates
`T_kin ./ hbar` of a [`CoadjointFourierBasis`](@ref) with the same `(L, N, hbar)`.

Throws an `ArgumentError` for any other `T`, non-uniform spline meshes, odd `N`, `N < 4`,
`degree < 1`, `N ≤ degree`, non-finite or non-increasing domains, non-finite, non-positive or
subnormal `hbar` in `T`, a subnormal `hv`, nodes that collapse in `T`, or extreme `(L, hbar)`
scales that overflow the spectral operators in `T`.
"""
struct CoadjointSplineBasis{
    T <: AbstractFloat, XB <: PeriodicBSplineBasis{T}, QT <: SplineQuadrature{T}} <:
       AbstractCoadjointBasis{T}
    xbasis::XB
    quadrature::QT
    domain::Tuple{T, T}
    N::Int
    L::T
    hx::T
    hv::T
    hbar::T
    k::Vector{T}
    v::Vector{T}
    B0::SparseMatrixCSC{T, Int}
    B0T::SparseMatrixCSC{T, Int}
    wq::Vector{T}
    xq::Vector{T}
    m_int::Vector{T}
    M::SparseMatrixCSC{T, Int}
    K::SparseMatrixCSC{T, Int}
    D::SparseMatrixCSC{T, Int}
    M_eig::Vector{T}
    K_eig::Vector{T}
    K_pinv_eig::Vector{T}
    T_eig::Vector{T}

    function CoadjointSplineBasis(
            xbasis::XB; hbar::Real) where {
            T <: AbstractFloat, XB <: PeriodicBSplineBasis{T}}
        a, b, L, N_int, p, hbar_T, hx, hv = _validate_spline_xbasis(xbasis, hbar)
        quad, k, v, B0, B0T, wq, xq, m_int, M, K, D, M_eig,
        K_eig, K_pinv_eig, T_eig = _build_spline_operators(
            xbasis, L, N_int, p, hbar_T)
        return new{T, XB, typeof(quad)}(
            xbasis, quad, (a, b), N_int, L, hx, hv, hbar_T, k, v,
            B0, B0T, wq, xq, m_int, M, K, D, M_eig, K_eig, K_pinv_eig, T_eig)
    end

    function CoadjointSplineBasis{T}(
            domain::Tuple{Real, Real}, N::Integer, degree::Integer = 3;
            hbar::Real) where {T <: AbstractFloat}
        a, b, L, N_int, hbar_T, hx, hv = _check_coadjoint_grid(
            T, domain, N, hbar, "CoadjointSplineBasis")
        p = Int(degree)
        _validate_spline_dims(N_int, p)
        xbasis = PeriodicBSplineBasis(UniformMesh(N_int, a .. b), p)
        quad, k, v, B0, B0T, wq, xq, m_int, M, K, D, M_eig,
        K_eig, K_pinv_eig, T_eig = _build_spline_operators(
            xbasis, L, N_int, p, hbar_T)
        return new{T, typeof(xbasis), typeof(quad)}(
            xbasis, quad, (a, b), N_int, L, hx, hv, hbar_T, k, v,
            B0, B0T, wq, xq, m_int, M, K, D, M_eig, K_eig, K_pinv_eig, T_eig)
    end
end

function CoadjointSplineBasis(domain::Tuple{Real, Real}, N::Integer, degree::Integer = 3;
        hbar::Real)
    T = promote_type(typeof(float(domain[1])), typeof(float(domain[2])))
    return CoadjointSplineBasis{T}(domain, N, degree; hbar)
end

function CoadjointSplineBasis(L::Real, N::Integer, degree::Integer = 3; hbar::Real)
    T = typeof(float(L))
    return CoadjointSplineBasis{T}((zero(T), convert(T, L)), N, degree; hbar)
end

# Apply M^p via the circulant mass eigenvalues of a uniform periodic B-spline basis.
function _apply_M_pow(
        basis::CoadjointSplineBasis{T}, X::AbstractMatrix{Complex{T}}, p::T) where {T}
    fac = basis.M_eig .^ p
    return Matrix{Complex{T}}(ifft(fac .* fft(X, 1), 1))
end

function _validate_orbit_factors(basis::AbstractCoadjointBasis{T},
        U::AbstractMatrix{<:Number}, Λ::AbstractVector{<:Real}) where {T <: AbstractFloat}
    Base.require_one_based_indexing(U, Λ)
    N = length(basis)
    size(U, 1) == N || throw(DimensionMismatch(
        "CoadjointOrbitDistribution: U has $(size(U, 1)) rows, expected $N"))
    r = size(U, 2)
    length(Λ) == r || throw(DimensionMismatch(
        "CoadjointOrbitDistribution: Λ has length $(length(Λ)), expected $r"))
    1 <= r <= N || throw(ArgumentError(
        "CoadjointOrbitDistribution: rank r = $r must lie in 1:$N"))
    U_T = Matrix{Complex{T}}(U)
    Λ_T = Vector{T}(Λ)
    all(isfinite, U_T) || throw(ArgumentError(
        "CoadjointOrbitDistribution: U contains non-finite entries in Complex{$T}"))
    all(isfinite, Λ_T) || throw(ArgumentError(
        "CoadjointOrbitDistribution: Λ contains non-finite entries in $T"))
    all(>=(zero(T)), Λ_T) || throw(ArgumentError(
        "CoadjointOrbitDistribution: Λ entries must be non-negative in $T"))
    return U_T, Λ_T
end

@doc raw"""
    CoadjointOrbitDistribution{T <: AbstractFloat, BT <: AbstractCoadjointBasis{T}} <: DistributionFunction{T, 1, 1}

Low-rank positive phase-space density operator on a rank-``r`` coadjoint orbit of ``\mathrm{U}(N)``,

```math
\rho = U \Lambda U^\dagger , \qquad \Lambda = \operatorname{diag}(\Lambda_1, \dots, \Lambda_r) \ge 0 ,
```

where the ``N \times r`` matrix `U` holds discrete Euclidean-orthonormal orbitals
(``U^\dagger U = I_r``) on a [`CoadjointFourierBasis`](@ref) or a [`CoadjointSineBasis`](@ref),
or ``M``-orthonormal spline coefficient vectors (``U^\dagger M U = I_r``) on a
[`CoadjointSplineBasis`](@ref).

Fields:

  - `basis::BT` (`const`): spatial basis;
  - `U::Matrix{Complex{T}}`: ``N \times r`` orbital matrix;
  - `Λ::Vector{T}`: length-``r`` vector of non-negative orbital weights.

`U` and `Λ` can be rebound, because a step that changes the rank, such as
[`coadjoint_collision_step!`](@ref), replaces them by arrays of another shape.

    CoadjointOrbitDistribution(basis, U, Λ)

Direct constructor converting `U` to a fresh `Matrix{Complex{T}}` and `Λ` to a fresh `Vector{T}`.
Throws `DimensionMismatch` if `size(U, 1) != length(basis)` or `length(Λ) != size(U, 2)`, and
`ArgumentError` if `size(U, 2)` is outside `1:length(basis)`, if converted `U` or `Λ` contains
any non-finite entry, or if any entry of `Λ` is negative. It does not check or enforce the
orthonormality of `U`: supply ``U^\dagger U = I_r`` on a Fourier or sine basis or
``U^\dagger M U = I_r`` on a spline basis when `Λ` is to hold the spectrum of ``\rho``.

    CoadjointOrbitDistribution(basis, f0; rmax = length(basis), rtol = T(1e-10), rescale_mass = true)

Construct a positive rank-``r`` coadjoint-orbit distribution from a phase-space function
`f0(x, v)` via positive square-root factorisation. Negative values of `f0` are clipped to zero;
any non-finite value throws `ArgumentError`. When `f0` is identically zero (or non-positive
everywhere), returns rank `1` with `Λ = [zero(T)]` and a canonical unit orthonormal orbital.
Otherwise keeps `r = min(rmax, r_tol)` modes with ``\Lambda_a \ge \mathrm{rtol} \cdot \Lambda_1``,
and at least one mode, so `rtol > 1` keeps rank `1`; it rescales `Λ` to preserve total projected
mass when `rescale_mass` is `true`. Throws an `ArgumentError` on a [`CoadjointSineBasis`](@ref).
"""
mutable struct CoadjointOrbitDistribution{
    T <: AbstractFloat, BT <: AbstractCoadjointBasis{T}} <: DistributionFunction{T, 1, 1}
    const basis::BT
    U::Matrix{Complex{T}}
    Λ::Vector{T}

    function CoadjointOrbitDistribution(basis::BT, U::AbstractMatrix{<:Number},
            Λ::AbstractVector{<:Real}) where {
            T <: AbstractFloat, BT <: AbstractCoadjointBasis{T}}
        U_T, Λ_T = _validate_orbit_factors(basis, U, Λ)
        return new{T, BT}(basis, U_T, Λ_T)
    end
end

# `U` and `Λ` are assignable, so a kernel that indexes them `@inbounds` checks their shape first.
function _check_distribution_shape(d::CoadjointOrbitDistribution, context::AbstractString)
    size(d.U, 1) == length(d.basis) || throw(DimensionMismatch(
        "$context: d.U has $(size(d.U, 1)) rows, expected $(length(d.basis))"))
    length(d.Λ) == size(d.U, 2) || throw(DimensionMismatch(
        "$context: d.Λ has length $(length(d.Λ)), expected $(size(d.U, 2))"))
    return nothing
end

function _build_positive_factor(basis::CoadjointFourierBasis{T}, f0) where {T <:
                                                                            AbstractFloat}
    N = basis.N
    a = first(basis.domain)
    hx = basis.hx
    hv = basis.hv
    x = basis.x
    k = basis.k
    v = basis.v
    sqrt_hx_hv = sqrt(hx) * sqrt(hv)
    A = zeros(Complex{T}, N, N)
    for m in 1:N
        vm = v[m]
        km = k[m]
        for j in 1:N
            f_raw = f0(x[j], vm)
            fv = convert(T, f_raw)
            isfinite(fv) || throw(ArgumentError(
                "CoadjointOrbitDistribution: f0 returned non-finite value $f_raw at ($(x[j]), $vm)"))
            if fv > zero(T)
                A[j, m] = (sqrt_hx_hv * sqrt(fv)) * cis(km * (x[j] - a))
            end
        end
    end
    return A
end

function _build_positive_factor(basis::CoadjointSplineBasis{T}, f0) where {T <:
                                                                           AbstractFloat}
    N = basis.N
    Nq = length(basis.xq)
    a = first(basis.domain)
    sqrt_hv = sqrt(basis.hv)
    xq = basis.xq
    wq = basis.wq
    k = basis.k
    v = basis.v
    # G = B0 * Phi_w, one velocity column at a time: column m of the Nq × N quadrature
    # block Phi_w lives only in phi_w, so the block is never stored whole.
    G = Matrix{Complex{T}}(undef, N, N)
    phi_w = Vector{Complex{T}}(undef, Nq)
    for m in 1:N
        vm = v[m]
        km = k[m]
        for q in 1:Nq
            f_raw = f0(xq[q], vm)
            fv = convert(T, f_raw)
            isfinite(fv) || throw(ArgumentError(
                "CoadjointOrbitDistribution: f0 returned non-finite value $f_raw at ($(xq[q]), $vm)"))
            phi_w[q] = fv > zero(T) ?
                       ((wq[q] * sqrt_hv) * sqrt(fv)) * cis(km * (xq[q] - a)) :
                       zero(Complex{T})
        end
        mul!(view(G, :, m), basis.B0, phi_w)
    end
    return _apply_M_pow(basis, G, T(-0.5))
end

function _canonical_unit_orbital(basis::CoadjointFourierBasis{T}) where {T}
    U = zeros(Complex{T}, basis.N, 1)
    U[1, 1] = one(Complex{T})
    return U
end

function _canonical_unit_orbital(basis::CoadjointSplineBasis{T}) where {T}
    e1 = zeros(Complex{T}, basis.N, 1)
    e1[1, 1] = one(Complex{T})
    return _apply_M_pow(basis, e1, T(-0.5))
end

_unwhiten_orbitals(::CoadjointFourierBasis, U::Matrix) = U

function _unwhiten_orbitals(
        basis::CoadjointSplineBasis{T}, U::Matrix{Complex{T}}) where {T}
    return _apply_M_pow(basis, U, T(-0.5))
end

function CoadjointOrbitDistribution(basis::AbstractCoadjointBasis{T}, f0;
        rmax::Integer = length(basis), rtol::Real = T(1e-10),
        rescale_mass::Bool = true) where {T <: AbstractFloat}
    N = length(basis)
    1 <= rmax <= N || throw(ArgumentError(
        "CoadjointOrbitDistribution: rmax = $rmax must lie in 1:$N"))
    rtol_T = convert(T, rtol)
    isfinite(rtol_T) && rtol_T >= zero(T) || throw(ArgumentError(
        "CoadjointOrbitDistribution: rtol must be finite and ≥ 0 in $T, got $rtol"))

    U_raw = _build_positive_factor(basis, f0)
    F = svd!(U_raw)
    Λ_all = Vector{T}(F.S .^ 2)

    if iszero(Λ_all[1])
        return CoadjointOrbitDistribution(basis, _canonical_unit_orbital(basis), zeros(T, 1))
    end

    thresh = rtol_T * Λ_all[1]
    r_tol = max(1, count(>=(thresh), Λ_all))
    r = min(Int(rmax), r_tol)
    U_sel = _unwhiten_orbitals(basis, Matrix{Complex{T}}(F.U[:, 1:r]))
    Λ_sel = Vector{T}(Λ_all[1:r])
    if rescale_mass && r < N
        Λ_sel .*= sum(Λ_all) / sum(Λ_sel)
    end
    return CoadjointOrbitDistribution(basis, U_sel, Λ_sel)
end

Base.eltype(::CoadjointOrbitDistribution{T}) where {T} = T
Base.size(d::CoadjointOrbitDistribution) = size(d.U)
Base.size(d::CoadjointOrbitDistribution, dim::Integer) = size(d.U, dim)

@doc raw"""
    evaluate(d::CoadjointOrbitDistribution, x, v)

Evaluate the Wigner function of `d` at the scalar phase-space point `(only(x), only(v))`,
returning a scalar of type `eltype(d)`. Enables calling `d(x, v)` through the
`DistributionFunction{T, 1, 1}` interface.
"""
function evaluate(d::CoadjointOrbitDistribution{T}, x, v) where {T}
    return wigner_distribution(d, SVector{1}(only(x)), SVector{1}(only(v)))[1, 1]
end
