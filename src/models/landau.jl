# The number of rows of the kernel blocks of `compute_L!`: the `Q × Q` kernel is built and
# consumed `_LANDAU_CHUNK` rows at a time.
const _LANDAU_CHUNK = 256

# Float32 accumulation buffers for `compute_L!` when `T === Float16`, so `O(Q)` reductions
# stay in `Float32` without allocating and round back to `Float16` on output. Empty for other
# element types.
struct _LandauF32Acc
    A11::Vector{Float32}
    A12::Vector{Float32}
    A22::Vector{Float32}
    sA::Vector{Float32}
    XU::Matrix{Float32}
    XUt::NTuple{4, Matrix{Float32}}
    L::Matrix{Float32}
end

function _LandauF32Acc(::Type{T}, M::Int, Q::Int) where {T}
    if T === Float16
        return _LandauF32Acc(
            Vector{Float32}(undef, Q),
            Vector{Float32}(undef, Q),
            Vector{Float32}(undef, Q),
            Vector{Float32}(undef, Q),
            Matrix{Float32}(undef, M, Q),
            ntuple(_ -> Matrix{Float32}(undef, Q, M), 4),
            Matrix{Float32}(undef, M, M))
    end
    return _LandauF32Acc(
        Float32[], Float32[], Float32[], Float32[],
        Matrix{Float32}(undef, 0, 0),
        ntuple(_ -> Matrix{Float32}(undef, 0, 0), 4),
        Matrix{Float32}(undef, 0, 0))
end

# The cache of the Landau operator on a two-dimensional velocity space. Beside the operator's
# own arrays (`J`, `L`, `LJ`, `K1`, `K2`) it holds every buffer of one vector-field evaluation,
# so that fixed-precision (`Float16`, `Float32` or `Float64`) calls to the projection,
# `compute_K!`, `compute_J!` and `compute_L!` allocate nothing:
#
# - `D`: the gradient tabulations of `sdist`'s quadrature grid, built once here, sparse;
# - `pts`, `s`, `A11`, `A12`, `A22`, `sA`: the grid points, the weighted density and the
#   kernel sums of `compute_L!`, one entry per grid point;
# - `X`, `U11`, `U12`, `U22`, `XU`, `XUt`: the sparse factors (`X`, sparsity pattern of `D`,
#   rescaled in place by `compute_L!`), the kernel blocks (`Q × nblk`), the four `Q × M`
#   accumulated contractions `XUt`, and the `M × Q` transpose buffer `XU` of the coupled term;
# - `acc`: `Float32` accumulation buffers for `compute_L!` when `T === Float16` (empty for
#   other element types);
# - `g`, `Jc`: the sample of `1 + log|f_s|` on the grid and its projection, of `compute_J!`;
# - `rhs`: the load array of the particle projection;
# - `values`, `ders`: the per-axis buffers of `evaluate!` and `evaluate_all!`;
# - `work`, `mwork`: the contraction and mass-solve workspaces of SimpleSplines;
# - `Kc`: the stacked `[K1 K2]`, `M × 2N`, of the minimum-norm solve;
# - `solver`: the `Ref` of the SVD `LinearSolver` of GeometricSolvers of an `M × 2N` matrix,
#   built once with the cache and refactorised with `refactorize!!` on each evaluation, which
#   writes into its buffers.
struct LandauCache{T, PT <: ParticleDistribution, ST <: SplineDistribution{T},
    LS <: Ref{<:GeometricSolvers.LinearSolver{T}}} <: EntropyCache{T}
    pdist::PT
    sdist::ST

    v::Matrix{T}
    v̇::Matrix{T}

    J::Vector{T}
    L::Matrix{T}
    LJ::Vector{T}
    K1::Matrix{T}
    K2::Matrix{T}

    D::NTuple{2, SparseMatrixCSC{T, Int}}
    pts::Vector{SVector{2, T}}
    s::Vector{T}
    A11::Vector{T}
    A12::Vector{T}
    A22::Vector{T}
    sA::Vector{T}
    X::NTuple{2, SparseMatrixCSC{T, Int}}
    U11::Matrix{T}
    U12::Matrix{T}
    U22::Matrix{T}
    XU::Matrix{T}
    XUt::NTuple{4, Matrix{T}}
    acc::_LandauF32Acc

    g::Matrix{T}
    Jc::Matrix{T}
    rhs::Matrix{T}
    values::NTuple{2, Vector{T}}
    ders::NTuple{2, Vector{T}}
    work::SimpleSplines.ContractWorkspace{T, SimpleSplines.KroneckerMassWorkspace{T, 2}}
    mwork::SimpleSplines.KroneckerMassWorkspace{T, 2}

    Kc::Matrix{T}
    solver::LS

    function LandauCache{T}(pdist::ParticleDistribution{<:Any, <:Any, 2},
            sdist::SplineDistribution{T, <:Any, 2}, solver::Ref) where {T}
        M = length(sdist)
        N = size(pdist.particles.v, 2)
        q = sdist.quadrature
        Q = prod(quadrature_grid_size(q))
        nblk = min(_LANDAU_CHUNK, Q)

        v = zeros(T, size(pdist.particles.v))
        v̇ = zeros(T, size(pdist.particles.v))

        J = zeros(T, M)
        L = zeros(T, (M, M))
        LJ = zeros(T, M)
        K1 = zeros(T, (M, N))
        K2 = zeros(T, (M, N))

        D = map(d -> SparseMatrixCSC{T, Int}(d), gradient_tabulations(sdist))
        X = map(copy, D)
        U = ntuple(_ -> Matrix{T}(undef, Q, nblk), 3)
        bufs = () -> _local_buffers(sdist.basis, T)

        new{T, typeof(pdist), typeof(sdist), typeof(solver)}(pdist, sdist, v, v̇, J, L, LJ,
            K1, K2, D, Vector{SVector{2, T}}(undef, Q), ntuple(_ -> Vector{T}(undef, Q), 5)...,
            X, U..., Matrix{T}(undef, M, Q), ntuple(_ -> Matrix{T}(undef, Q, M), 4),
            _LandauF32Acc(T, M, Q),
            Matrix{T}(undef, quadrature_grid_size(q)...), zeros(T, size(sdist)),
            zeros(T, size(sdist)), bufs(), bufs(), contract_workspace(q, T),
            mass_workspace(mass_operator(sdist), T), zeros(T, (M, 2N)), solver)
    end
end

# The solver's type depends on the shape of the stacked matrix, which `init` reads at run time,
# so the cache takes it as an argument, and a call of a union of its types is split.
function LandauCache{T}(pdist::ParticleDistribution{<:Any, <:Any, 2},
        sdist::SplineDistribution{T, <:Any, 2}) where {T}
    LandauCache{T}(pdist, sdist, _stacked_solver(T, length(sdist), size(pdist.particles.v, 2)))
end

function LandauCache(pdist::ParticleDistribution{T, <:Any, 2},
        sdist::SplineDistribution{T, <:Any, 2}) where {T}
    LandauCache{T}(pdist, sdist)
end

# The SVD solver of the stacked `M × 2N` matrix, in a `Ref`. For `N = 0` particles,
# `GeometricSolvers.LinearProblem` throws an `ArgumentError`.
function _stacked_solver(::Type{T}, M, N) where {T}
    A = zeros(T, (M, 2N))
    return Ref(GeometricSolvers.init(
        GeometricSolvers.LinearProblem(A), GeometricSolvers.SVDFactorization()))
end

# The type of the solver of a re-typed `c` of the element type `AT`: the type of `c`'s solver with
# `AT` for `c`'s element type `T` in every parameter, so that its buffers are those of `AT` and its
# shape is that of `c`'s `M × 2N` matrix. Computed from the types alone, so that the lookup in
# `CacheDict` stays inferable.
function _solver_type(AT::Type, ::LandauCache{T, <:Any, <:Any, LS}) where {T, LS}
    _retype(AT, T, LS)
end

function _retype_param(AT, T, p)
    p === T && return AT
    p isa DataType && !isempty(p.parameters) || return p
    return p.name.wrapper{[_retype_param(AT, T, q) for q in p.parameters]...}
end

@generated _retype(::Type{AT}, ::Type{T}, ::Type{X}) where {AT, T, X} = _retype_param(AT, T, X)

@collision_cache LandauCache _solver_type(AT, c)

@doc raw"""
    Landau(distribution, entropy; γ = -3, ν = one(eltype(distribution)))

The Landau collision operator of the MP-L manuscript on the particles of `distribution`, a
`ParticleDistribution` of two velocity components, with the entropy `entropy`, a
[`CollisionEntropy`](@ref) of a `SplineDistribution` of two velocity dimensions, the exponent `γ`
of the [`kernel`](@ref) and the collision frequency `ν`.

This is the method of the manuscript's appendix. Its vector field is
``\dot{v} = -\nu \, \mathbb{K}^{+} \mathbb{L} \, \mathbb{L}_k``, the minimum-norm solution of
``\mathbb{K}_1 \dot{v}_1 + \mathbb{K}_2 \dot{v}_2 = -\nu \, \mathbb{L} \, \mathbb{L}_k`` for the
stacked matrix ``\mathbb{K} = [\mathbb{K}_1 \; \mathbb{K}_2]`` of `M` rows and `2N` columns, with
``\mathbb{K}_c`` of [`compute_K!`](@ref), ``\mathbb{L}`` of [`compute_L!`](@ref) and
``\mathbb{L}_k`` of [`compute_J!`](@ref).
The solve is the SVD of `GeometricSolvers.LinearProblem` with
`GeometricSolvers.SVDFactorization()`, truncated at the numerical rank of ``\mathbb{K}``, the
number of its singular values above `√max(M, 2N) eps σ₁`. The appendix needs the rank `M − 1`,
for which `2N ≥ M − 1` and a particle in the support of every basis function; at a lower rank
`collisional_vectorfield!` throws a `DomainError` that names the rank and the number of basis
functions with no particle in their support.
[`CollisionIntegrator`](@ref) with [`MidpointScheme`](@ref) takes implicit-midpoint steps of it.
[`PairwiseLandau`](@ref) is the particle-pair scheme of the manuscript's main text,
sharing the Landau [`kernel`](@ref), exponent check, [`compute_K!`](@ref) and
[`compute_J!`](@ref).

`γ = -3` is the Coulomb case and `γ = 0` the Maxwell molecules. The constructor throws an
`ArgumentError` unless `γ` is finite and `γ > -6`, or when `distribution` has no particles. The
model keeps one cache of work arrays per element type of the velocities, with the solver of the
SVD, which each evaluation refactorises with `GeometricSolvers.refactorize!!`, so a
fixed-precision evaluation (`Float16`, `Float32` or `Float64`) of the vector field allocates
nothing. Host `Float16`, `Float32`, `Float64` and `BigFloat` element types are supported.
"""
struct Landau{
    D, G <: Real, XD, VD, DT <: DistributionFunction{<:Any, XD, VD}, ET <: Entropy,
    CT <: CacheDict, ST} <: CollisionOperator
    distribution::DT # distribution function
    entropy::ET      # entropy
    ν::D             # collision frequency
    γ::G             # exponent of the kernel |u|^{γ+2} (I − ûûᵀ)

    cache::CT
    solver::ST

    function Landau(dist::ParticleDistribution{<:Any, XD, 2}, ent::Entropy; γ::G = -3,
            ν::D = one(eltype(dist))) where {D, G <: Real, XD}
        _check_landau_exponent(γ, :Landau)
        cache = CacheDict(LandauCache(dist, ent.distribution))
        new{D, G, XD, 2, typeof(dist), typeof(ent), typeof(cache), Nothing}(
            dist, ent, ν, γ, cache, nothing)
    end

    function Landau(dist::DT, ent::ET, ν::D, γ::G,
            cache::CT, solver::ST) where {D, G <: Real, XD, VD,
            DT <: DistributionFunction{<:Any, XD, VD}, ET <: Entropy, CT <: CacheDict, ST}
        new{D, G, XD, VD, DT, ET, CT, ST}(dist, ent, ν, γ, cache, solver)
    end
end

const _ParticleLandau = Landau{<:Any, <:Any, <:Any, <:Any, <:ParticleDistribution}

function _validate_accepted_state!(v::AbstractArray{T}, landau::_ParticleLandau) where {T}
    cache = landau.cache[T]
    _projection!(cache.rhs, cache.values, cache.mwork, v, landau.distribution, cache.sdist)
    return nothing
end

# In two dimensions the integrand of 𝕃 behaves as |u|^{γ+4} near u = 0 for splines of degree at
# least 2, where both gradient differences are of order |u|, and ∫ r^{γ+5} dr converges at
# r = 0 exactly for γ > -6.
function _check_landau_exponent(γ, name::Symbol)
    isfinite(γ) && γ > -6 ||
        throw(ArgumentError("$(name): the kernel exponent must be finite and γ > -6, got γ = $γ"))
    return nothing
end

function compute_J!(J::AbstractArray, sdist::SplineDistribution{T, XD, VD},
        landau::_ParticleLandau) where {T, XD, VD}
    return compute_J!(J, sdist, landau.cache[T])
end

@doc raw"""
    kernel(v_α, v_β, γ::Real)
    kernel(v_α, v_β, model::Union{Landau, PairwiseLandau})

The Landau collision kernel

```math
U(u) = |u|^{\gamma + 2} \left( \mathbb{I} - \frac{u \otimes u}{|u|^2} \right) ,
\qquad u = v_\alpha - v_\beta ,
```

with the exponent ``\gamma`` (or `model.γ`): the orthogonal projector onto the complement of
``u``, scaled by ``|u|^{\gamma + 2}``. ``\gamma = -3``, the default of `Landau` and
`PairwiseLandau`, is the Coulomb kernel ``|u|^{-1} (\mathbb{I} - u \otimes u / |u|^2)``, and
``\gamma = 0`` is the kernel of Maxwell molecules, ``|u|^2 \mathbb{I} - u \otimes u``. Only the
first two components of the velocities are read.

The properties the conservation proofs rest on hold for the expression implemented here: ``U``
is symmetric, ``U(v_\alpha, v_\beta) = U(v_\beta, v_\alpha)``, and ``U u = 0`` up to rounding.

# The coincident point

At ``u = 0`` the kernel is the zero matrix, for every ``\gamma``. For ``\gamma > -2`` zero is
the limit of ``U``; for ``\gamma \le -2`` ``U`` has no limit there. The value does not enter
``\mathbb{L}`` of [`compute_L!`](@ref), the one caller that reaches ``u = 0``: there ``U(v, v')``
multiplies the gradient differences ``\nabla \varphi_i(v) - \nabla \varphi_i(v')``, which vanish at
``v = v'``, so the coincident term of the quadrature sum is ``0^{\mathsf T} U \, 0``, and any
finite value at ``u = 0`` gives the same ``\mathbb{L}``. The two factors of the double integral
share their Gauß-Legendre nodes, and the quadrature error of ``\mathbb{L}`` decreases under cell
refinement even for the singular ``\gamma = -3`` kernel.

# The exponent

`Landau` and `PairwiseLandau` accept a finite ``\gamma > -6`` and throw an `ArgumentError`
otherwise. In two dimensions both gradient differences are of order ``|u|`` near ``u = 0`` for
splines of degree at least 2, whose gradients are Lipschitz, so the integrand of ``\mathbb{L}``
behaves as ``|u|^{\gamma + 4}`` and ``\int r^{\gamma + 5} \, dr`` converges at ``r = 0`` exactly
for ``\gamma > -6``. For linear splines the gradients jump across the cell edges: the gradient
differences are of order one on the pairs that straddle an edge, a fraction of order ``|u|`` of
the pairs at distance ``|u|``, so the integral of the continuum converges exactly for
``\gamma > -5``. The quadrature sum of [`compute_L!`](@ref) is finite for every accepted
``\gamma``.
"""
function kernel(v_α::AbstractVector{T}, v_β::AbstractVector{T}, γ::Real) where {T}
    # inlined into the sweeps of `compute_L!` and `apply_G!`, which call it once per pair
    @inline
    u1 = v_α[1] - v_β[1]
    u2 = v_α[2] - v_β[2]
    # `γ` is converted to `T` so that the kernel stays in `T`
    e = T(γ) + 2

    if e == -1 && T !== Float16
        # the Coulomb kernel of γ = -3, without a power
        n2 = u1 * u1 + u2 * u2
        iszero(n2) && return @SMatrix [zero(T) zero(T); zero(T) zero(T)]

        nd = sqrt(n2)
        inv_n = inv(nd)
        inv_n3 = inv_n / n2

        U11 = inv_n - u1 * u1 * inv_n3
        U12 = -u1 * u2 * inv_n3
        U22 = inv_n - u2 * u2 * inv_n3
        return @SMatrix [U11 U12;
                         U12 U22]
    end

    # |u|^{γ+2} (I − û ûᵀ) with the unit vector û, so that neither |u|² nor |u|^{-3} is formed,
    # either of which leaves the range of `T` at radii where the kernel does not. `Float16`
    # Coulomb (`e == -1`) takes this path too because `|u|⁻³` overflows `Float16` for
    # `|u| < 0.0248` and `|u|²` overflows for `|u| > 255.9`.
    iszero(u1) && iszero(u2) && return @SMatrix [zero(T) zero(T); zero(T) zero(T)]
    nd = hypot(u1, u2)
    û1 = u1 / nd
    û2 = u2 / nd
    p = e == -1 ? inv(nd) : nd^e

    U11 = p * û2 * û2
    U12 = -p * û1 * û2
    U22 = p * û1 * û1
    return @SMatrix [U11 U12;
                     U12 U22]
end

@inline function kernel(v_α::AbstractVector{T}, v_β::AbstractVector{T},
        landau::Landau) where {T}
    return kernel(v_α, v_β, landau.γ)
end

@noinline function _throw_compute_K_size(name::Symbol, got, expected)
    throw(DimensionMismatch("compute_K!: $(name) has size $(got), expected $(expected)"))
end

@noinline function _throw_compute_K_alias(a::Symbol, b::Symbol)
    throw(ArgumentError("compute_K!: output `$(a)` must not alias `$(b)`"))
end

function _compute_K!(K1::AbstractArray, K2::AbstractArray, v_array::AbstractArray{T},
        sdist::SplineDistribution{<:Any, <:Any, 2}, w::AbstractMatrix,
        values::NTuple{2, <:AbstractVector}, ders::NTuple{2, <:AbstractVector}) where {T}
    B = sdist.basis
    bs = bases(B)
    M = length(sdist)
    N = size(w, 2)
    size(v_array) == (2, N) || _throw_compute_K_size(:v_array, size(v_array), (2, N))
    size(K1) == (M, N) || _throw_compute_K_size(:K1, size(K1), (M, N))
    size(K2) == (M, N) || _throw_compute_K_size(:K2, size(K2), (M, N))
    for k in 1:2
        lw = local_width(bs[k])
        length(values[k]) == lw || _throw_compute_K_size(:values, length(values[k]), lw)
        length(ders[k]) == lw || _throw_compute_K_size(:ders, length(ders[k]), lw)
    end
    Base.require_one_based_indexing(K1, K2, v_array)
    Base.mightalias(K1, K2) && _throw_compute_K_alias(:K1, :K2)
    Base.mightalias(K1, v_array) && _throw_compute_K_alias(:K1, :v_array)
    Base.mightalias(K2, v_array) && _throw_compute_K_alias(:K2, :v_array)

    fill!(K1, zero(eltype(K1)))
    fill!(K2, zero(eltype(K2)))

    lin = LinearIndices(B)

    for α in axes(v_array, 2)
        v = view(v_array, :, α)
        wα = w[1, α]

        j₀ = ntuple(k -> evaluate_all!(values[k], bs[k], v[k], 0), 2)
        for k in 1:2
            evaluate_all!(ders[k], bs[k], v[k], 1)
        end

        for t1 in eachindex(values[1]), t2 in eachindex(values[2])

            i = basis_index(bs[1], j₀[1] + t1 - 1)
            j = basis_index(bs[2], j₀[2] + t2 - 1)
            (1 ≤ i ≤ size(B, 1) && 1 ≤ j ≤ size(B, 2)) || continue

            k = lin[i, j]
            K1[k, α] += wα * ders[1][t1] * values[2][t2]
            K2[k, α] += wα * values[1][t1] * ders[2][t2]
        end
    end

    return K1, K2
end

@doc raw"""
    compute_K!(K1, K2, v_array, sdist, model)

The matrix ``\mathbb{K}_{k,\alpha} = w_\alpha \, \nabla \varphi_k(v_\alpha)`` of the Landau
manuscript's appendix, split into its two velocity components, shared by [`Landau`](@ref) and
[`PairwiseLandau`](@ref).

!!! note "Both matrices are cleared first"
    They are cache arrays, allocated once and written only at the entries whose basis functions
    the current particle positions overlap. Without the `fill!` the entries written on earlier
    calls survive: as particles move between cells, ``\mathbb{K}`` accumulates spurious
    nonzeros from previous Picard iterations and previous time steps, and
    ``\mathbb{K}^{+}`` is then the pseudo-inverse of a matrix that is not
    ``w_\alpha \nabla \varphi_k(v_\alpha)``.

Every index is bounded **per component** before being flattened. Testing only the flat index
does not bound the components: with `i = 0`, `j = 3`, `M = 10` the flat index
`(j-1)M + i = 20` passes a `1 ≤ k ≤ M²` test and decodes to `(10, 2)`, so an out-of-support
contribution is aliased onto an unrelated basis function instead of being discarded. Wrapping
goes through `basis_index`, which is periodic-aware, so the gradient is evaluated with the same
wrap as the spline it differentiates.

The evaluation buffers are those of `model.cache[T]`, with `T` the element type of
`v_array`, so a fixed-precision (`Float16`, `Float32` or `Float64`) call allocates nothing. They depend only on the order of the basis, and no
quadrature is read, so the result is exact on any `sdist` of the cache's basis order.
Throws `DimensionMismatch` on wrong shapes and `ArgumentError` on non-1-based indexing or
aliasing between `K1`, `K2`, and `v_array` before mutating either output.
"""
function compute_K!(K1::AbstractArray, K2::AbstractArray, v_array::AbstractArray{T},
        sdist::SplineDistribution{<:Any, <:Any, 2}, landau::_ParticleLandau) where {T}
    cache = landau.cache[T]
    return _compute_K!(
        K1, K2, v_array, sdist, landau.distribution.particles.w, cache.values, cache.ders)
end

@doc raw"""
    gradient_tabulations(sdist)

The sparse tables ``D^c_{k,a} = \partial_c \varphi_k(v_a)`` of the two velocity components of
the basis gradient at every point of the tensor-product quadrature grid, as an `M × Q` pair.

Built as Kronecker products of the one-dimensional tabulations the quadrature already holds:
``\partial_1 (\varphi_i \otimes \varphi_j) = \varphi_i' \otimes \varphi_j``, so
`D¹ = kron(Φ₂, Φ₁')` and `D² = kron(Φ₂', Φ₁)` — with the row and column orderings that
`LinearIndices` and the grid enumeration already use. Nothing is evaluated that the quadrature
had not already tabulated.
"""
function gradient_tabulations(sdist::SplineDistribution{T, XD, 2}) where {T, XD}
    q1, q2 = quadratures(sdist.quadrature)
    Φ1, dΦ1 = basis_values(q1, 0), basis_values(q1, 1)
    Φ2, dΦ2 = basis_values(q2, 0), basis_values(q2, 1)
    return kron(Φ2, dΦ1), kron(dΦ2, Φ1)
end

@noinline function _throw_foreign_quadrature(f::Symbol)
    throw(ArgumentError("$(f): `sdist` does not share the quadrature of the spline " *
                        "distribution of `landau`'s cache, whose buffers it uses"))
end

@noinline function _throw_compute_L_size(got, expected)
    throw(DimensionMismatch("compute_L!: L has size $(got), expected $(expected)"))
end

@doc raw"""
    compute_L!(L, sdist, landau)

The symmetric matrix

```math
\mathbb{L}_{ij} = \frac{1}{2} \int_\Omega \! \int_\Omega
  \big( \nabla \varphi_i(v) - \nabla \varphi_i(v') \big) \cdot
  |f_s(v)| \, U(v,v') \, |f_s(v')| \cdot
  \big( \nabla \varphi_j(v) - \nabla \varphi_j(v') \big) \, dv \, dv'
```

of the Landau manuscript's `eq:discrete-landau-matrix`, from its appendix bracket
`eq:landau_bracket_modified` with the mobility ``M(f) = |f|``. ``U`` is the
[`kernel`](@ref) of the exponent ``\gamma`` = `landau.γ`, the Coulomb kernel for the default
``\gamma = -3``.

# Mobility

The bracket allows any mobility ``M(f) \ge 0``. With ``M(f) = f``, ``\mathbb{L}`` loses positive
semi-definiteness where ``f_s`` changes sign, and with it the discrete H-theorem. With
``|f_s|``, every term of the quadrature sum is a non-negative weight times a positive
semi-definite form, so ``\mathbb{L}`` is symmetric and positive semi-definite for every finite
``f_s``. Where the basis functions sum to one, ``\mathbb{L} \mathbb{1} = 0`` as well, because
the gradient of their sum vanishes. A non-finite ``f_s`` is not checked here:
`collisional_vectorfield!` calls [`compute_J!`](@ref) first, which throws.

# Method

Expanding the two differences gives four terms. With ``U`` symmetric in its arguments and in
its indices, relabelling ``v \leftrightarrow v'`` shows the first and fourth are equal and the
second and third are equal, so the factor of one half cancels and

```math
\mathbb{L} = \sum_{c,d} D^c \operatorname{diag}(s \odot A^{cd}) (D^d)^{\mathsf T}
           - \sum_{c,d} \big( D^c \operatorname{diag}(s) \big) \, U^{cd} \,
             \big( D^d \operatorname{diag}(s) \big)^{\mathsf T} ,
\qquad A^{cd}_a = \sum_b s_b \, U^{cd}_{ab} ,
```

with ``s_a = w_a |f_s(v_a)|`` and ``D^c`` the gradient tables above. This is an identity, not
an approximation: the same quadrature sum, rearranged.

Both terms are products of sparse ``M \times Q`` factors, which hold a few stored entries per
grid point. The second is the genuinely coupled one, and its ``Q \times Q`` kernel is built and
consumed in row blocks of `_LANDAU_CHUNK = 256` rows, or `Q` where `Q < 256`, so that nothing
of that size is ever held. The sweep that builds a block also sums ``A^{cd}_a`` over ``b`` for
the rows ``a`` of the block, and the first term, a single pass over the grid, follows the
sweep.

# Buffers

Every array of the assembly is a buffer of `landau.cache[T]`, the `LandauCache` of the element
type of `sdist`, and the gradient tables are the ones that `LandauCache` builds once from its
own spline distribution, so a fixed-precision (`Float16`, `Float32` or `Float64`) call allocates
nothing. An `sdist` whose quadrature is not that
same object raises an `ArgumentError`; `collisional_vectorfield!` passes the cache's
distribution itself, and `similar` keeps the quadrature.

``U^{cd}`` is symmetric in ``(c,d)``, so each block is swept once and its three independent
components serve all four contractions and ``A^{cd}``. The whole assembly therefore costs
``Q^2`` kernel evaluations, one sweep of the grid pairs: one evaluation per ordered pair of
grid points.
"""
function compute_L!(L::AbstractArray, sdist::SplineDistribution{T, XD, 2},
        landau::_ParticleLandau) where {T, XD}
    cache = landau.cache[T]
    sdist.quadrature === cache.sdist.quadrature || _throw_foreign_quadrature(:compute_L!)
    M = length(sdist)
    size(L) == (M, M) || _throw_compute_L_size(size(L), (M, M))
    Base.require_one_based_indexing(L)
    q = sdist.quadrature
    X = quadrature_nodes(q)
    W = quadrature_weights(q)
    Q1, Q2 = length(X[1]), length(X[2])
    Q = Q1 * Q2
    fs = sdist.spline

    # The grid, enumerated with the first axis fastest -- the same order the Kronecker
    # products in `gradient_tabulations` produce for their columns.
    PT = typeof(eps(zero(T)))
    pts = cache.pts
    s = cache.s
    r = 0
    for a2 in 1:Q2, a1 in 1:Q1

        r += 1
        p = SVector(PT(X[1][a1]), PT(X[2][a2]))
        pts[r] = p
        s[r] = PT(W[1][a1]) * PT(W[2][a2]) *
               abs(evaluate!(cache.values, fs.basis, fs.coefficients, p))
    end

    # The tabulations of the cache's quadrature grid, which `LandauCache` builds once.
    D = cache.D

    # A^{cd}_a = Σ_b s_b U^{cd}(v_a, v_b), symmetric in (c,d), so three components. The sweep
    # of the second term below forms them for the rows of each block. For `Float16`, `O(Q)`
    # reductions accumulate in `Float32` buffers of `cache.acc` and round back to `Float16`.
    AccT = T === Float16 ? Float32 : T
    A11 = T === Float16 ? cache.acc.A11 : cache.A11
    A12 = T === Float16 ? cache.acc.A12 : cache.A12
    A22 = T === Float16 ? cache.acc.A22 : cache.A22
    Lacc = T === Float16 ? cache.acc.L : L

    fill!(Lacc, zero(AccT))

    # Second term: the coupled one. Xc = D^c diag(s) has the sparsity pattern of D^c, so its
    # stored values are rescaled in place. The Q×Q kernel is built in row blocks so that only
    # `chunk × Q` of it exists at a time, with `chunk` the number of rows of the cache's
    # blocks. One sweep per block fills all three independent components -- the kernel is
    # symmetric in (c,d) -- and also sums A^{cd}_a = Σ_b s_b U^{cd}_{ab} in increasing b order
    # while accumulating the four `Q × M` contractions into `XUt`; the `Xd` contractions run
    # once after the block loop. Calling `kernel` inside the (c,d) loop instead would sweep the
    # Q² pairs four more times and discard three components of every result.
    Xs = cache.X
    for c in 1:2
        Dc, Xc = D[c], Xs[c]
        for a in 1:Q, k in nzrange(Dc, a)

            nonzeros(Xc)[k] = nonzeros(Dc)[k] * s[a]
        end
    end
    U11 = cache.U11
    U12 = cache.U12
    U22 = cache.U22
    XU = T === Float16 ? cache.acc.XU : cache.XU
    XUt = T === Float16 ? cache.acc.XUt : cache.XUt
    chunk = size(U11, 2)

    for idx in 1:4
        fill!(XUt[idx], zero(AccT))
    end

    for lo in 1:chunk:Q
        hi = min(lo + chunk - 1, Q)
        nb = hi - lo + 1

        Ub11 = view(U11, :, 1:nb)
        Ub12 = view(U12, :, 1:nb)
        Ub22 = view(U22, :, 1:nb)
        for (ii, a) in enumerate(lo:hi)
            pa = pts[a]
            t11 = zero(AccT)
            t12 = zero(AccT)
            t22 = zero(AccT)
            @inbounds for b in 1:Q
                U = kernel(pa, pts[b], landau)
                Ub11[b, ii] = U[1, 1]
                Ub12[b, ii] = U[1, 2]
                Ub22[b, ii] = U[2, 2]
                sb = convert(AccT, s[b])
                t11 += sb * convert(AccT, U[1, 1])
                t12 += sb * convert(AccT, U[1, 2])
                t22 += sb * convert(AccT, U[2, 2])
            end
            A11[a] = t11
            A12[a] = t12
            A22[a] = t22
        end
        Ucd = ((Ub11, Ub12), (Ub12, Ub22))

        for c in 1:2, d in 1:2

            # (M × nb) * (nb × Q): sparse X^c[:, lo:hi] adds, for each of its stored entries,
            # a column of the block to a column of XUt = (X^c U^{cd})ᵀ, so every pass runs
            # along a column.
            Xc = Xs[c]
            rv_c, nz_c = rowvals(Xc), nonzeros(Xc)
            Ub = Ucd[c][d]
            XUt_cd = XUt[(c - 1) * 2 + d]
            @inbounds for ii in 1:nb, k in nzrange(Xc, lo + ii - 1)

                r = rv_c[k]
                x = convert(AccT, nz_c[k])
                @simd for b in 1:Q
                    XUt_cd[b, r] += x * convert(AccT, Ub[b, ii])
                end
            end
        end
    end

    if T === Float16
        @inbounds for a in 1:Q
            cache.A11[a] = T(A11[a])
            cache.A12[a] = T(A12[a])
            cache.A22[a] = T(A22[a])
        end
    end

    for c in 1:2, d in 1:2

        Xd = Xs[d]
        rv_d, nz_d = rowvals(Xd), nonzeros(Xd)
        transpose!(XU, XUt[(c - 1) * 2 + d])
        @inbounds for b in 1:Q, k in nzrange(Xd, b)

            j = rv_d[k]
            x = convert(AccT, nz_d[k])
            @simd for i in 1:M
                Lacc[i, j] -= x * XU[i, b]
            end
        end
    end

    # First term: a diagonal weighting of the grid, one contraction per component pair. Each
    # grid point a adds the outer product of the stored entries of column a of D^c and D^d.
    Acd = ((A11, A12), (A12, A22))
    sA = T === Float16 ? cache.acc.sA : cache.sA
    for c in 1:2, d in 1:2

        @inbounds for a in 1:Q
            sA[a] = convert(AccT, s[a]) * Acd[c][d][a]
        end
        Dc, Dd = D[c], D[d]
        rv_c, nz_c = rowvals(Dc), nonzeros(Dc)
        rv_d, nz_d = rowvals(Dd), nonzeros(Dd)
        @inbounds for a in 1:Q
            sAa = sA[a]
            rng_c = nzrange(Dc, a)
            for kd in nzrange(Dd, a)
                j = rv_d[kd]
                wj = sAa * convert(AccT, nz_d[kd])
                for kc in rng_c
                    Lacc[rv_c[kc], j] += convert(AccT, nz_c[kc]) * wj
                end
            end
        end
    end

    # Symmetric by construction; enforce it exactly, as the manuscript's L_ij is symmetric and
    # the positive semi-definiteness of the bracket is stated for the symmetric form.
    if T === Float16
        @inbounds for i in 1:M
            L[i, i] = T(Lacc[i, i])
            for j in 1:(i - 1)
                m = T((Lacc[i, j] + Lacc[j, i]) / 2)
                L[i, j] = m
                L[j, i] = m
            end
        end
    else
        for i in 1:M, j in 1:(i - 1)

            m = (L[i, j] + L[j, i]) / 2
            L[i, j] = m
            L[j, i] = m
        end
    end

    return L
end

function collisional_vectorfield!(
        v̇::AbstractArray, v::AbstractArray{ST}, landau::_ParticleLandau) where {ST}
    _check_vectorfield_dims(v̇, v, landau)
    cache = landau.cache[ST]

    # project v onto the cache's spline distribution
    sdist = cache.sdist

    _projection!(cache.rhs, cache.values, cache.mwork, v, landau.distribution, sdist)

    # compute K matrices
    compute_K!(cache.K1, cache.K2, v, sdist, landau)

    # compute J vector. Before `compute_L!`, although the two are independent: `compute_J!`
    # is where a zero or a non-finite f_s on the quadrature grid is refused, and it costs O(Q)
    # against the O(Q²) kernel sum below.
    compute_J!(cache.J, sdist, cache)

    # compute L_ij matrix
    compute_L!(cache.L, sdist, landau)

    # solve for vector field
    if ST === Float16
        # Accumulate the O(M) symmetric product `L * J` in Float32 so Float16 rounding does
        # not leak `LJ` out of the range of `Kᵀ`.
        L, J, LJ = cache.L, cache.J, cache.LJ
        @inbounds for i in axes(L, 1)
            acc = 0.0f0
            for j in axes(L, 2)
                acc += Float32(L[j, i]) * Float32(J[j])
            end
            LJ[i] = Float16(acc)
        end
    else
        mul!(cache.LJ, cache.L, cache.J)
    end

    # The minimum-norm solution of the stacked system `[K1 K2] [v̇₁; v̇₂] = LJ`, stacked in the
    # cache's `Kc`: the SVD of `Kcᵀ`, of `Kc` where `2N ≤ M`, truncated at its numerical rank,
    # the number of singular values above `√max(M, 2N) eps(ST) σ₁`. The step from eq(147) to
    # eq:particle_ode_final of the appendix uses K K⁺ = I on L J, which needs the rank M − 1
    # (the constants span the null space of Kᵀ, and L J is orthogonal to them), and for it
    # `dN ≥ M − 1` and a particle in the support of every basis function; a lower rank throws.
    # The cache's solver factorises `Kc` into its own buffers, and `x` is its solution buffer.
    N = size(v, 2)
    M = length(cache.LJ)
    copyto!(view(cache.Kc, :, 1:N), cache.K1)
    copyto!(view(cache.Kc, :, (N + 1):(2N)), cache.K2)
    solver = cache.solver[] = GeometricSolvers.refactorize!!(cache.solver[], cache.Kc)
    x, status = GeometricSolvers.solve!(solver, cache.LJ)
    status.code === GeometricSolvers.SUCCESS && status.rank ≥ M - 1 ||
        _throw_landau_rank(status, cache.Kc)

    # The sign of the appendix's `v̇ = −K⁺ L J`, and the collision frequency, as every other
    # collision model here scales by it.
    ν = ST(landau.ν)
    v̇[1, :] .= -ν .* view(x, 1:N)
    v̇[2, :] .= -ν .* view(x, (N + 1):(2N))

    return v̇
end

# The refusal of the minimum-norm solve of `collisional_vectorfield!` of `Landau`: a solve that
# did not succeed, or a stacked `K` of `M` rows below the rank `M − 1` of the appendix, with the
# number of its zero rows, of the basis functions with no particle in their support.
@noinline function _throw_landau_rank(status, K)
    M = size(K, 1)
    status.code === GeometricSolvers.SUCCESS || error(
        "Landau: the minimum-norm solve of the stacked K = [K₁ K₂] returned $(status.code)")
    zero_rows = count(k -> all(iszero, view(K, k, :)), axes(K, 1))
    throw(DomainError(Int(status.rank),
        "Landau: the stacked K = [K₁ K₂] of $M rows has the numerical rank $(status.rank), " *
        "below the rank M − 1 = $(M - 1) that v̇ = −ν K⁺ L J needs (dN ≥ M − 1 and a " *
        "particle in the support of every basis function); the number of zero rows of K, " *
        "of the basis functions with no particle in their support, is $zero_rows"))
end
