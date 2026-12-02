# The number of rows of the kernel blocks of `compute_L!`: the `Q × Q` kernel is built and
# consumed `_LANDAU_CHUNK` rows at a time.
const _LANDAU_CHUNK = 256

# The cache of the Landau operator on a two-dimensional velocity space. Beside the operator's
# own arrays (`J`, `L`, `LJ`, `K1`, `K2`) it holds every buffer of one vector-field evaluation,
# so that the projection, `compute_K!`, `compute_J!` and `compute_L!` allocate nothing:
#
# - `D`: the gradient tabulations of `sdist`'s quadrature grid, built once here, sparse;
# - `pts`, `s`, `A11`, `A12`, `A22`, `sA`: the grid points, the weighted density and the
#   kernel sums of `compute_L!`, one entry per grid point;
# - `X`, `U11`, `U12`, `U22`, `XUt`, `XU`: the factors, the kernel blocks (one row per grid
#   point, one column per row of the block) and the product of the two, `Q × M` and then
#   transposed, of its coupled term; `X` has the sparsity pattern of `D`, and `compute_L!`
#   rescales its stored values;
# - `g`, `Jc`: the sample of `1 + log|f_s|` on the grid and its projection, of `compute_J!`;
# - `rhs`: the load array of the particle projection;
# - `vals`, `ders`: the per-axis buffers of `evaluate!` and `evaluate_all!`;
# - `work`, `mwork`: the contraction and mass-solve workspaces of SimpleSplines;
# - `guess`: the Picard iterate of `Picard_iterate_Landau_nls!`;
# - `last_x`: the flattened iterate of the most recent residual evaluation of
#   `Picard_iterate_Landau_nls!` or `discrete_gradient_step!`;
# - `stacked`: the state of the minimum-norm solve of `collisional_vectorfield!` of `Landau`,
#   `(Kc, solver)` of `_stacked_solve`, or `nothing` in the cache of the `Landau` of a
#   `PairwiseLandau`, which never solves the stacked system.
struct LandauCache{T, PT <: ParticleDistribution, ST <: SplineDistribution{T},
    SS <: Union{Nothing, NamedTuple{(:Kc, :solver)}}} <: Cache{T}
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
    XUt::Matrix{T}

    g::Matrix{T}
    Jc::Matrix{T}
    rhs::Matrix{T}
    vals::NTuple{2, Vector{T}}
    ders::NTuple{2, Vector{T}}
    work::SimpleSplines.ContractWorkspace{T, SimpleSplines.KroneckerMassWorkspace{T, 2}}
    mwork::SimpleSplines.KroneckerMassWorkspace{T, 2}

    guess::Matrix{T}
    last_x::Vector{T}
    stacked::SS

    function LandauCache{T}(pdist, sdist, stacked) where {T}
        M = length(sdist)
        N = size(pdist.particles.v, 2)
        q = sdist.quadrature
        Q = prod(quadrature_grid_size(q))
        nblk = min(_LANDAU_CHUNK, Q)

        v = zero(pdist.particles.v)
        v̇ = zero(pdist.particles.v)

        J = zeros(T, M)
        L = zeros(T, (M, M))
        LJ = zeros(T, M)
        K1 = zeros(T, (M, N))
        K2 = zeros(T, (M, N))

        D = map(d -> SparseMatrixCSC{T, Int}(d), gradient_tabulations(sdist))
        X = map(copy, D)
        U = ntuple(_ -> Matrix{T}(undef, Q, nblk), 3)
        bufs = () -> _local_buffers(sdist.basis, T)

        new{T, typeof(pdist), typeof(sdist), typeof(stacked)}(pdist, sdist, v, v̇, J, L, LJ,
            K1, K2, D, Vector{SVector{2, T}}(undef, Q), ntuple(_ -> Vector{T}(undef, Q), 5)...,
            X, U..., Matrix{T}(undef, M, Q), Matrix{T}(undef, Q, M),
            Matrix{T}(undef, quadrature_grid_size(q)...), zeros(T, size(sdist)),
            zeros(T, size(sdist)), bufs(), bufs(), contract_workspace(q, T),
            mass_workspace(mass_operator(sdist), T), zero(v), Vector{T}(undef, length(v)),
            stacked)
    end
end

# The solver's type depends on the shape of the stacked matrix, which `init` reads at run time,
# so the cache takes the stacked state as an argument, and a call of a union of its types is
# split. The re-typing of `@collision_cache` calls the form of two arguments, which always
# builds the stacked state: a `Nothing` beside the solver's types would widen the union past
# what a call splits. With `stacked = false` the cache holds no stacked state.
function LandauCache{T}(pdist, sdist) where {T}
    LandauCache{T}(pdist, sdist, _stacked_solve(T, length(sdist), size(pdist.particles.v, 2)))
end

function LandauCache(pdist::ParticleDistribution{T}, sdist::SplineDistribution{T};
        stacked::Bool = true) where {T}
    stacked ? LandauCache{T}(pdist, sdist) : LandauCache{T}(pdist, sdist, nothing)
end

# The state of the minimum-norm solve of the stacked `M × 2N` matrix: the buffer `Kc` of the
# stacked `[K1 K2]` and the `Ref` of its SVD `LinearSolver` of GeometricSolvers, built once with
# the cache and refactorised with `refactorize!!` on each evaluation, which writes into its
# buffers. `LinearProblem` refuses a matrix of no columns: for no particles the solver has one
# column, and no evaluation reaches it, because `compute_J!` throws first on the projection of
# no particles, which is zero.
function _stacked_solve(::Type{T}, M, N) where {T}
    A = zeros(T, (M, max(2N, 1)))
    solver = Ref(GeometricSolvers.init(
        GeometricSolvers.LinearProblem(A), GeometricSolvers.SVDFactorization()))
    return _stacked_state(zeros(T, (M, 2N)), solver)
end

# The call on the union of the solver's types is split, so that the state is a union of named
# tuples of concrete types, not a named tuple of a union, which no call splits.
_stacked_state(Kc, solver) = (; Kc, solver)

# A cache without the stacked state. The bound of the spline distribution repeats that of the
# struct: with `<:Any` in its place, the type is no subtype of `LandauCache`, and a method of it
# is not more specific than one of `LandauCache`.
const _UnstackedLandauCache = LandauCache{
    T, <:ParticleDistribution, <:SplineDistribution{T}, Nothing} where {T}

# A cache without the stacked state re-types to a cache without it.
function Cache(AT, c::_UnstackedLandauCache)
    LandauCache{AT}(c.pdist, similar(AT, c.sdist), nothing)
end

# The type of the stacked state of a re-typed `c` of the element type `AT`: the type of `c`'s
# state with `AT` for `c`'s element type `T` in every parameter, so that its buffers are those of
# `AT` and its shape is that of `c`'s `M × 2N` matrix, or `Nothing`. Computed from the types
# alone, so that the lookup in `CacheDict` stays inferable.
function _stacked_type(AT::Type, ::LandauCache{T, <:Any, <:Any, SS}) where {T, SS}
    _retype(AT, T, SS)
end

function _retype_param(AT, T, p)
    p === T && return AT
    p isa DataType && !isempty(p.parameters) || return p
    return p.name.wrapper{[_retype_param(AT, T, q) for q in p.parameters]...}
end

@generated _retype(::Type{AT}, ::Type{T}, ::Type{X}) where {AT, T, X} = _retype_param(AT, T, X)

@collision_cache LandauCache _stacked_type(AT, c)

@doc raw"""
    Landau(dist, ent; γ = -3, ν = 1.0, stacked = true)

The Landau collision operator of the MP-L manuscript on the particles of `dist`, a
`ParticleDistribution` of two velocity components, with the entropy `ent`, a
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
[`Picard_iterate_Landau_nls!`](@ref) takes one implicit-midpoint step of it.
[`PairwiseLandau`](@ref) holds a `Landau` of the same arguments and `stacked = false`, and
takes its projection, its matrices and its kernel from it.

`γ = -3` is the Coulomb case and `γ = 0` the Maxwell molecules. The constructor throws an
`ArgumentError` unless `γ` is finite and `γ > -6`. The model keeps one cache of work arrays per
element type of the velocities, with the stacked matrix and the solver of the SVD, which each
evaluation refactorises with `GeometricSolvers.refactorize!!`, so an evaluation of the vector
field allocates nothing. The element type is `Float32` or `Float64`: the SVD of
GeometricSolvers supports no other, so a `Landau` of `Float16` or `BigFloat` velocities throws a
`MethodError` at construction. With `stacked = false` the caches hold neither the stacked matrix
nor the solver, the element type is not restricted by them, and `collisional_vectorfield!`
throws an `ArgumentError`.
"""
struct Landau{
    D, G <: Real, XD, VD, DT <: DistributionFunction{<:Any, XD, VD}, ET <: Entropy,
    CT <: CacheDict, LST} <: VlasovModel
    dist::DT    # distribution function
    entropy::ET # entropy
    ν::D        # collision frequency
    γ::G        # exponent of the kernel |u|^{γ+2} (I − ûûᵀ)

    cache::CT
    solver::LST

    function Landau(dist::DistributionFunction{<:Any, XD, VD}, ent::Entropy; γ::G = -3,
            ν::D = 1.0, stacked::Bool = true) where {D, G <: Real, XD, VD}
        _check_landau_exponent(γ)
        cache = CacheDict(LandauCache(dist, ent.dist; stacked))
        solver = _landau_solver(eltype(dist.particles.v), length(dist.particles.v))
        new{D, G, XD, VD, typeof(dist), typeof(ent), typeof(cache), typeof(solver)}(
            dist, ent, ν, γ, cache, solver)
    end
end

# In two dimensions the integrand of 𝕃 behaves as |u|^{γ+4} near u = 0 for splines of degree at
# least 2, where both gradient differences are of order |u|, and ∫ r^{γ+5} dr converges at
# r = 0 exactly for γ > -6.
function _check_landau_exponent(γ)
    isfinite(γ) && γ > -6 ||
        throw(ArgumentError("Landau: the kernel exponent must be finite and γ > -6, got γ = $γ"))
    return nothing
end

@doc raw"""
    compute_J!(J, sdist, landau::Landau)

The vector

```math
\mathbb{L}_k = \sum_i \mathbb{M}^{-1}_{ik} \int_\Omega \varphi_i(v)
               \left[ 1 + \log \Big| \sum_j f_j \varphi_j(v) \Big| \right] dv
```

of the Landau manuscript's `eq:defn_Lk` — the ``L^2`` projection of ``1 + \log |f_s|`` onto the
spline basis: ``\mathbb{M}^{-1}`` times the gradient of the entropy
``S_h = \int f_s \log |f_s| \, dv`` of `eq:disc_entropy` with respect to the coefficients of
``f_s``.

``\log |f_s|`` is defined where the ``L^2`` projection of a particle distribution undershoots
below zero. A quadrature node where ``f_s`` is zero or not finite throws a `DomainError`.

Written as a projection rather than as one quadrature per coefficient. The integrand is
sampled once on the tensor-product Gauß-Legendre grid the basis already carries and contracted
against the one-dimensional tabulations, so the cost is the grid size rather than the grid size
times the number of coefficients. The quadrature is the one the mass matrix is assembled on, so
the two halves of `eq:defn_Lk` are computed over the same domain.

The sample, the evaluation buffers and the projection's workspace are those of
`landau.cache[T]`, the `LandauCache` of the element type of `sdist`, so a call allocates
nothing. An `sdist` whose quadrature is not that of the cache's spline distribution raises an
`ArgumentError`, as in [`compute_L!`](@ref).
"""
function compute_J!(J, sdist::SplineDistribution{T, XD, VD}, landau::Landau) where {
        T, XD, VD}
    cache = landau.cache[T]
    sdist.quadrature === cache.sdist.quadrature || _throw_foreign_quadrature(:compute_J!)
    q = sdist.quadrature
    fs = sdist.spline
    X = quadrature_nodes(q)

    g = cache.g
    for (r, pt) in enumerate(Iterators.product(X...))
        f = evaluate!(cache.vals, fs.basis, fs.coefficients, pt)
        _check_log_defined(f, pt)
        g[r] = 1 + log(abs(f))
    end

    l2_projection!(cache.Jc, q, g, cache.work)
    copyto!(J, cache.Jc)
    return J
end

@doc raw"""
    kernel(v_α, v_β, landau::Landau)

The Landau collision kernel

```math
U(u) = |u|^{\gamma + 2} \left( \mathbb{I} - \frac{u \otimes u}{|u|^2} \right) ,
\qquad u = v_\alpha - v_\beta ,
```

with the exponent ``\gamma`` = `landau.γ`: the orthogonal projector onto the complement of
``u``, scaled by ``|u|^{\gamma + 2}``. ``\gamma = -3``, the default of `Landau`, is the Coulomb
kernel ``|u|^{-1} (\mathbb{I} - u \otimes u / |u|^2)``, and ``\gamma = 0`` is the kernel of
Maxwell molecules, ``|u|^2 \mathbb{I} - u \otimes u``. Only the first two components of the
velocities are read.

The properties the conservation proofs rest on hold for the expression implemented here: ``U``
is symmetric, ``U(v_\alpha, v_\beta) = U(v_\beta, v_\alpha)``, and ``U u = 0`` up to rounding.

# The coincident point

At ``u = 0`` the kernel is the zero matrix, for every ``\gamma``. For ``\gamma > -2`` zero is
the limit of ``U``; for ``\gamma \le -2`` ``U`` has no limit there. The value does not enter
``\mathbb{L}`` of [`compute_L!`](@ref), the one caller that reaches ``u = 0``: there ``U(v, v')``
multiplies the gradient differences ``\nabla \varphi_i(v) - \nabla \varphi_i(v')``, which vanish at
``v = v'``, so the coincident term of the quadrature sum is ``0^{\mathsf T} U \, 0``, and any
finite value at ``u = 0`` gives the same ``\mathbb{L}``. The two factors of the double integral
share their Gauß-Legendre nodes, and the error of ``\mathbb{L}`` falls under cell refinement:
for the projected unit Gaussian on ``[-4, 4]^2`` and ``\gamma = -3``, measured in the relative
Frobenius norm against a rule of eight more nodes per cell on the same basis, at an order of
about 1.8 for quadratic splines on 4 to 16 cells, and for cubic splines of about 2.6 from 4 to 8
cells and 1.7 from 8 to 16.

# The exponent

`Landau` accepts a finite ``\gamma > -6`` and throws an `ArgumentError` otherwise. In two
dimensions both gradient differences are of order ``|u|`` near ``u = 0`` for splines of degree
at least 2, whose gradients are Lipschitz, so the integrand of ``\mathbb{L}`` behaves as
``|u|^{\gamma + 4}`` and ``\int r^{\gamma + 5} \, dr`` converges at ``r = 0`` exactly for
``\gamma > -6``. For linear splines the gradients jump across the cell edges: the gradient
differences are of order one on the pairs that straddle an edge, a fraction of order ``|u|`` of
the pairs at distance ``|u|``, so the integral of the continuum converges exactly for
``\gamma > -5``. The quadrature sum of [`compute_L!`](@ref) is finite for every accepted
``\gamma``.
"""
function kernel(v_α::AbstractVector{T}, v_β::AbstractVector{T}, landau::Landau) where {T}
    # inlined into the two sweeps of `compute_L!`, which call it once per pair of grid points
    @inline
    u1 = v_α[1] - v_β[1]
    u2 = v_α[2] - v_β[2]
    # `γ` is converted to `T` so that the kernel stays in `T`
    e = T(landau.γ) + 2

    if e == -1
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
    # either of which leaves the range of `T` at radii where the kernel does not
    iszero(u1) && iszero(u2) && return @SMatrix [zero(T) zero(T); zero(T) zero(T)]
    nd = hypot(u1, u2)
    û1 = u1 / nd
    û2 = u2 / nd
    p = nd^e

    U11 = p * û2 * û2
    U12 = -p * û1 * û2
    U22 = p * û1 * û1
    return @SMatrix [U11 U12;
                     U12 U22]
end

@doc raw"""
    compute_K!(K1, K2, v_array, sdist, landau)

The matrix ``\mathbb{K}_{k,\alpha} = w_\alpha \, \nabla \varphi_k(v_\alpha)`` of the Landau
manuscript's appendix, split into its two velocity components.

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

The evaluation buffers are those of `landau.cache[T]`, with `T` the element type of
`v_array`, so a call allocates nothing. They depend only on the order of the basis, and no
quadrature is read, so the result is exact on any `sdist` of the cache's basis order.
"""
function compute_K!(K1, K2, v_array::AbstractArray{T}, sdist, landau::Landau) where {T}
    cache = landau.cache[T]

    fill!(K1, zero(eltype(K1)))
    fill!(K2, zero(eltype(K2)))

    B = sdist.basis
    bs = bases(B)
    lin = LinearIndices(B)
    w = landau.dist.particles.w

    vals = cache.vals
    ders = cache.ders

    for α in axes(v_array, 2)
        v = view(v_array, :, α)
        wα = w[1, α]

        j₀ = ntuple(k -> evaluate_all!(vals[k], bs[k], v[k], 0), 2)
        for k in 1:2
            evaluate_all!(ders[k], bs[k], v[k], 1)
        end

        for t1 in eachindex(vals[1]), t2 in eachindex(vals[2])

            i = basis_index(bs[1], j₀[1] + t1 - 1)
            j = basis_index(bs[2], j₀[2] + t2 - 1)
            (1 ≤ i ≤ size(B, 1) && 1 ≤ j ≤ size(B, 2)) || continue

            k = lin[i, j]
            K1[k, α] += wα * ders[1][t1] * vals[2][t2]
            K2[k, α] += wα * vals[1][t1] * ders[2][t2]
        end
    end

    return K1, K2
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
grid point. The first is a single pass over the grid; the second is the genuinely coupled one,
and its ``Q \times Q`` kernel is built and consumed in row blocks of `_LANDAU_CHUNK = 256`
rows, or `Q` where `Q < 256`, so that nothing of that size is ever held.

# Buffers

Every array of the assembly is a buffer of `landau.cache[T]`, the `LandauCache` of the element
type of `sdist`, and the gradient tables are the ones that `LandauCache` builds once from its
own spline distribution, so a call allocates nothing. An `sdist` whose quadrature is not that
same object raises an `ArgumentError`; `collisional_vectorfield!` passes the cache's
distribution itself, and `similar` keeps the quadrature.

``U^{cd}`` is symmetric in ``(c,d)``, so each block is swept once and its three independent
components serve all four contractions. The whole assembly therefore costs ``O(Q^2)`` kernel
evaluations, two sweeps of the grid pairs in total: one for ``A^{cd}`` and one for the blocks.
"""
function compute_L!(L, sdist::SplineDistribution{T, XD, 2}, landau::Landau) where {T, XD}
    cache = landau.cache[T]
    sdist.quadrature === cache.sdist.quadrature || _throw_foreign_quadrature(:compute_L!)
    q = sdist.quadrature
    X = quadrature_nodes(q)
    W = quadrature_weights(q)
    Q1, Q2 = length(X[1]), length(X[2])
    Q = Q1 * Q2
    M = length(sdist)
    fs = sdist.spline

    # The grid, enumerated with the first axis fastest -- the same order the Kronecker
    # products in `gradient_tabulations` produce for their columns.
    pts = cache.pts
    s = cache.s
    r = 0
    for a2 in 1:Q2, a1 in 1:Q1

        r += 1
        p = SVector(X[1][a1], X[2][a2])
        pts[r] = p
        s[r] = W[1][a1] * W[2][a2] *
               abs(evaluate!(cache.vals, fs.basis, fs.coefficients, p))
    end

    # The tabulations of the cache's quadrature grid, which `LandauCache` builds once.
    D = cache.D

    # A^{cd}_a = Σ_b s_b U^{cd}(v_a, v_b). Symmetric in (c,d), so three components.
    A11 = cache.A11
    A12 = cache.A12
    A22 = cache.A22
    for a in 1:Q
        t11 = zero(T)
        t12 = zero(T)
        t22 = zero(T)
        for b in 1:Q
            U = kernel(pts[a], pts[b], landau)
            sb = s[b]
            t11 += sb * U[1, 1]
            t12 += sb * U[1, 2]
            t22 += sb * U[2, 2]
        end
        A11[a] = t11
        A12[a] = t12
        A22[a] = t22
    end

    Acd = ((A11, A12), (A12, A22))

    fill!(L, zero(T))

    # First term: a diagonal weighting of the grid, one contraction per component pair. Each
    # grid point a adds the outer product of the stored entries of column a of D^c and D^d.
    sA = cache.sA
    for c in 1:2, d in 1:2

        sA .= s .* Acd[c][d]
        Dc, Dd = D[c], D[d]
        for a in 1:Q, kd in nzrange(Dd, a)

            j = rowvals(Dd)[kd]
            w = sA[a] * nonzeros(Dd)[kd]
            for kc in nzrange(Dc, a)
                L[rowvals(Dc)[kc], j] += nonzeros(Dc)[kc] * w
            end
        end
    end

    # Second term: the coupled one. Xc = D^c diag(s) has the sparsity pattern of D^c, so its
    # stored values are rescaled in place. The Q×Q kernel is built in row blocks so that only
    # `chunk × Q` of it exists at a time, with `chunk` the number of rows of the cache's
    # blocks. One sweep per block fills all three independent components -- the kernel is
    # symmetric in (c,d) -- and the four contractions are read off them. Calling `kernel`
    # inside the (c,d) loop instead would sweep the Q² pairs four more times and discard
    # three components of every result.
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
    XU = cache.XU
    XUt = cache.XUt
    chunk = size(U11, 2)

    for lo in 1:chunk:Q
        hi = min(lo + chunk - 1, Q)
        nb = hi - lo + 1

        Ub11 = view(U11, :, 1:nb)
        Ub12 = view(U12, :, 1:nb)
        Ub22 = view(U22, :, 1:nb)
        for (ii, a) in enumerate(lo:hi)
            @inbounds for b in 1:Q
                U = kernel(pts[a], pts[b], landau)
                Ub11[b, ii] = U[1, 1]
                Ub12[b, ii] = U[1, 2]
                Ub22[b, ii] = U[2, 2]
            end
        end
        Ucd = ((Ub11, Ub12), (Ub12, Ub22))

        for c in 1:2, d in 1:2

            # (M × nb) * (nb × Q) * (Q × M). The sparse X^c[:, lo:hi] adds, for each of its
            # entries, a column of the block to a column of XUt = (X^c[:, lo:hi] U^{cd})ᵀ, so
            # that every pass runs along a column; X^d then spreads the columns of XU over
            # those of L.
            Xc, Xd = Xs[c], Xs[d]
            Ub = Ucd[c][d]
            fill!(XUt, zero(T))
            for ii in 1:nb, k in nzrange(Xc, lo + ii - 1)

                r = rowvals(Xc)[k]
                x = nonzeros(Xc)[k]
                @inbounds @simd for b in 1:Q
                    XUt[b, r] += x * Ub[b, ii]
                end
            end
            transpose!(XU, XUt)
            for b in 1:Q, k in nzrange(Xd, b)

                j = rowvals(Xd)[k]
                x = nonzeros(Xd)[k]
                @inbounds @simd for i in 1:M
                    L[i, j] -= x * XU[i, b]
                end
            end
        end
    end

    # Symmetric by construction; enforce it exactly, as the manuscript's L_ij is symmetric and
    # the positive semi-definiteness of the bracket is stated for the symmetric form.
    for i in 1:M, j in 1:(i - 1)

        m = (L[i, j] + L[j, i]) / 2
        L[i, j] = m
        L[j, i] = m
    end

    return L
end

# spline-to-spline? version 
function collisional_vectorfield!(v̇::AbstractArray{ST}, v::AbstractArray{ST}, params, landau::Landau) where {ST}
    cache = landau.cache[ST]

    # project v onto the cache's spline distribution
    sdist = cache.sdist

    _projection!(cache.rhs, cache.vals, cache.mwork, v, landau.dist, sdist)

    # compute K matrices
    compute_K!(cache.K1, cache.K2, v, sdist, landau)

    # compute J vector. Before `compute_L!`, although the two are independent: `compute_J!`
    # is where a zero or a non-finite f_s on the quadrature grid is refused, and it costs O(Q)
    # against the O(Q²) kernel sum below.
    compute_J!(cache.J, sdist, landau)

    # compute L_ij matrix
    compute_L!(cache.L, sdist, landau)

    # solve for vector field
    mul!(cache.LJ, cache.L, cache.J)

    # The minimum-norm solution of the stacked system `[K1 K2] [v̇₁; v̇₂] = LJ`, stacked in the
    # cache's `Kc`: the SVD of `Kcᵀ`, of `Kc` where `2N ≤ M`, truncated at its numerical rank,
    # the number of singular values above `√max(M, 2N) eps(ST) σ₁`. The step from eq(147) to
    # eq:particle_ode_final of the appendix uses K K⁺ = I on L J, which needs the rank M − 1
    # (the constants span the null space of Kᵀ, and L J is orthogonal to them), and for it
    # `dN ≥ M − 1` and a particle in the support of every basis function; a lower rank throws.
    # The cache's solver factorises `Kc` into its own buffers, and `x` is its solution buffer.
    N = size(v, 2)
    M = length(cache.LJ)
    (; Kc, solver) = _stacked(cache)
    copyto!(view(Kc, :, 1:N), cache.K1)
    copyto!(view(Kc, :, (N + 1):(2N)), cache.K2)
    s = solver[] = GeometricSolvers.refactorize!!(solver[], Kc)
    x, status = GeometricSolvers.solve!(s, cache.LJ)
    status.code === GeometricSolvers.SUCCESS && status.rank ≥ M - 1 ||
        _throw_landau_rank(status, Kc)

    # The sign of the appendix's `v̇ = −K⁺ L J`, and the collision frequency, as every other
    # collision model here scales by it.
    v̇[1, :] .= -landau.ν .* view(x, 1:N)
    v̇[2, :] .= -landau.ν .* view(x, (N + 1):(2N))

    return nothing
end

# The stacked state of `cache`; a `Landau` built with `stacked = false` holds none.
_stacked(cache::LandauCache) = cache.stacked
function _stacked(::_UnstackedLandauCache)
    throw(ArgumentError("Landau: the model holds no stacked solve, built with " *
                        "`stacked = false`, and has no vector field of its own"))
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
