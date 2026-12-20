# Arrays of the element type T by key and size: the same array for the same key and size on every
# call, a new one on the first call, of unspecified contents. Arrays of distinct keys or sizes
# share no memory, so a field may hold its scratch at every rank it has seen.
struct _BufferStore{T}
    vectors::Dict{Tuple{Symbol, Int}, Vector{T}}
    matrices::Dict{Tuple{Symbol, Int, Int}, Matrix{T}}
    pivots::Dict{Tuple{Symbol, Int}, Vector{Int}}
end

function _BufferStore{T}() where {T}
    return _BufferStore{T}(Dict{Tuple{Symbol, Int}, Vector{T}}(),
        Dict{Tuple{Symbol, Int, Int}, Matrix{T}}(), Dict{Tuple{Symbol, Int}, Vector{Int}}())
end

function _store!(s::_BufferStore{T}, key::Symbol, n::Integer) where {T}
    return get!(() -> Vector{T}(undef, n), s.vectors, (key, Int(n)))
end
function _store!(s::_BufferStore{T}, key::Symbol, m::Integer, n::Integer) where {T}
    return get!(() -> Matrix{T}(undef, m, n), s.matrices, (key, Int(m), Int(n)))
end
function _store_pivots!(s::_BufferStore, key::Symbol, n::Integer)
    return get!(() -> Vector{Int}(undef, n), s.pivots, (key, Int(n)))
end

@doc raw"""
    LowRankFields1D1V(arakawa::Arakawa{T}, G::AbstractMatrix{T}, v::AbstractVector;
                      closure = PeriodicVelocityClosure())
    LowRankFields1D1V(space::GridFactorSpace, G; closure = PeriodicVelocityClosure())
    LowRankFields1D1V(dist::LowRankDistribution, G; closure = PeriodicVelocityClosure())

The workspace of the K-, L- and S-fields of 1D1V Vlasov–Poisson on an `nx × nv` grid, in the
element type `T`: the bracket `arakawa`, the ``n_x \times n_x`` Green's matrix `G` of the
x-grid, as [`_green_matrix`](@ref) builds it, the closure `closure` of the velocity grid, and the
kinetic energy `kinetic` of the velocity nodes `v`, in `T`. With the
[`PeriodicVelocityClosure`](@ref), `kinetic = collect(v) .^ 2 ./ 2`, and the fields are those of
the full-order right-hand side [`_grid_1d1v_rhs!`](@ref) on the same bracket, `G` and nodes.
With the [`BoundedVelocityClosure`](@ref), `kinetic` is zero at the end nodes ``j = 1`` and
``j = n_v``, and the fields are those of [`_grid_1d1v_bounded_rhs!`](@ref).

The first method throws a `DimensionMismatch` when `size(G) != (nx, nx)` or
`length(v) != nv`, and a `TypeError` for a `closure` other than
[`PeriodicVelocityClosure`](@ref) and [`BoundedVelocityClosure`](@ref). The second builds the bracket
`Arakawa(nx, nv, step(space.x), step(space.v))` of the grid of `space`, with
`(nx, nv) = size(space)`, and takes the nodes `space.v`. The third is the second on the space of
`dist`, so it throws a `MethodError` for a distribution on a space other than a
[`GridFactorSpace`](@ref), because the stencil and its weights belong to the grid.

The functions [`_kfield!`](@ref), [`_lfield!`](@ref), [`_sfield!`](@ref) and
[`_potential!`](@ref) take the workspace.

The workspace also holds mutable scratch: `scratch`, the arrays of the fields and the potentials
by name and size, so that a warm in-place evaluation allocates nothing at every rank it has
seen; and `buffers`, arrays by name and size for a step that takes the workspace. The use of one
workspace from two tasks at once is therefore unsupported: each task takes its own.
"""
struct LowRankFields1D1V{T, GT <: AbstractMatrix{T}, CT}
    arakawa::Arakawa{T}
    G::GT
    kinetic::Vector{T}
    closure::CT
    scratch::_BufferStore{T}
    buffers::_BufferStore{T}

    function LowRankFields1D1V(
            arakawa::Arakawa{T}, G::AbstractMatrix{T}, v::AbstractVector;
            closure = PeriodicVelocityClosure()) where {T}
        nx, nv = arakawa.nx, arakawa.nv
        size(G) == (nx, nx) || throw(DimensionMismatch(
            "LowRankFields1D1V on a $nx × $nv grid takes G of size ($nx, $nx); got $(size(G))"))
        length(v) == nv || throw(DimensionMismatch(
            "LowRankFields1D1V on a $nx × $nv grid takes $nv velocity nodes; got $(length(v))"))
        closure isa VelocityClosure ||
            throw(TypeError(:LowRankFields1D1V, "keyword closure", VelocityClosure, closure))
        _check_closure(:LowRankFields1D1V, closure)
        kinetic = Vector{T}(collect(v) .^ 2 ./ 2)
        if closure isa BoundedVelocityClosure
            kinetic[1] = kinetic[nv] = zero(T)
        end
        new{T, typeof(G), typeof(closure)}(arakawa, G, kinetic, closure, _BufferStore{T}(),
            _BufferStore{T}())
    end
end

function LowRankFields1D1V(space::GridFactorSpace, G::AbstractMatrix;
        closure = PeriodicVelocityClosure())
    nx, nv = size(space)
    return LowRankFields1D1V(Arakawa(nx, nv, step(space.x), step(space.v)), G, space.v;
        closure)
end

function LowRankFields1D1V(dist::LowRankDistribution, G::AbstractMatrix;
        closure = PeriodicVelocityClosure())
    LowRankFields1D1V(dist.space, G; closure)
end

# The closure types are defined with the full-order model, which is included after this file,
# so the fields branch on the closure at run time; the branch is on a type parameter of the
# workspace, and the compiler folds it.
_bounded(w::LowRankFields1D1V) = w.closure isa BoundedVelocityClosure

# The stores of a field workspace `w`, of the grid or of the spline space. `_scratch!` serves the
# fields and the potentials of `w`. `_buffer!` and `_pivots!` serve the steps that take `w`: the
# same array for the same key and size on every call, of unspecified contents, never one that
# shares memory with an array of another key or size or with the scratch.
_scratch!(w, key::Symbol, n::Integer) = _store!(w.scratch, key, n)
_scratch!(w, key::Symbol, m::Integer, n::Integer) = _store!(w.scratch, key, m, n)
_buffer!(w, key::Symbol, n::Integer) = _store!(w.buffers, key, n)
_buffer!(w, key::Symbol, m::Integer, n::Integer) = _store!(w.buffers, key, m, n)
_pivots!(w, key::Symbol, n::Integer) = _store_pivots!(w.buffers, key, n)

# The factored form of Arakawa's Jacobian. With the offsets d (of h) and e (of f) in -1:1 per
# direction, [h, f]_I = factor Σ_{d,e} A[d, e] h_{I+d} f_{I+e}, periodic in both directions. For
# h = ϕ ⊗ 1 + 1 ⊗ k, the term of ϕ sums A over the v offset of d and the term of k over its x
# offset, so for each offset e of f the stencil sums ϕ̃_e[i] = Σ_dx c_dx ϕ[i + dx] and
# k̃_e[j] = Σ_dv c_dv k[j + dv] carry all of h. A factor of f shifted by e then enters through
# shifted `r × r` (or slice) Gram matrices formed with `mul!`, and no nx × nv array is formed.

# the periodic neighbour i of 1:n, for an i in 0:(n + 1)
_wrap(i, n) = i < 1 ? i + n : (i > n ? i - n : i)

# the coefficients of ϕ[i + dx] and of k[j + dv], dx and dv in -1:1, for the offset (ex, ev) of f
function _ϕ_coefficients(A, ex, ev)
    ntuple(m -> sum(A[m, dv + 2, ex + 2, ev + 2] for dv in -1:1), 3)
end
function _k_coefficients(A, ex, ev)
    ntuple(m -> sum(A[dx + 2, m, ex + 2, ev + 2] for dx in -1:1), 3)
end

# u[i] = c[1] y[i - 1] + c[2] y[i] + c[3] y[i + 1], periodic
function _stencil_sum!(u, y, c)
    n = length(y)
    for i in 1:n
        u[i] = c[1] * y[_wrap(i - 1, n)] + c[2] * y[i] + c[3] * y[_wrap(i + 1, n)]
    end
    return u
end

# the stencil sums ϕ̃ of length nx and k̃ of length nv of the scratch of `w`
_stencil_scratch!(w) = (_scratch!(w, :ϕ̃, w.arakawa.nx), _scratch!(w, :k̃, w.arakawa.nv))

# The sums of the three helpers below run in i = 1 … n, for an s in -1:1. The i with i + s in 1:n
# run without a wrap, and the one i whose i + s wraps, i = 1 for s < 0 and i = n for s > 0, is
# added before or after them, so the order of the sum is that of i = 1 … n.
_interior(n, s) = max(1, 1 - s):min(n, n - s)

# Shifted-matrix and row-scaling helpers for the BLAS-backed periodic and bounded fields below.
# `_shifted_matrix!` and `_scale_rows!` overwrite every entry of their output without reading it,
# so poisoned scratch arrays never leak; `_add_scaled_rows!` accumulates into `out`.

# Ys[i, a] = Y[wrap(i + s, n), a] for s in -1:1; returns Y unchanged for s == 0.
function _shifted_matrix!(Ys::Matrix{T}, Y::Matrix{T}, s::Int) where {T}
    s == 0 && return Y
    n = size(Y, 1)
    if s < 0
        @inbounds for a in axes(Y, 2)
            Ys[1, a] = Y[n, a]
            for i in 2:n
                Ys[i, a] = Y[i - 1, a]
            end
        end
    else
        @inbounds for a in axes(Y, 2)
            for i in 1:(n - 1)
                Ys[i, a] = Y[i + 1, a]
            end
            Ys[n, a] = Y[1, a]
        end
    end
    return Ys
end

# Z[i, a] = u[i] * Y[i, a]
function _scale_rows!(Z::Matrix{T}, Y::AbstractMatrix{T}, u::AbstractVector{T}) where {T}
    @inbounds for a in axes(Y, 2)
        for i in axes(Y, 1)
            Z[i, a] = u[i] * Y[i, a]
        end
    end
    return Z
end

# out[i, b] += p[i] * tmp[i, b]
function _add_scaled_rows!(out::Matrix{T}, p::AbstractVector{T}, tmp::Matrix{T}) where {T}
    @inbounds for b in axes(out, 2)
        for i in axes(out, 1)
            out[i, b] += p[i] * tmp[i, b]
        end
    end
    return out
end

# M[a, b] = Σ_i Y[i + s, a] Y[i, b], periodic in i (scalar form, used by the reference tests)
function _shifted_gram!(M, Y, s)
    n = size(Y, 1)
    for b in axes(M, 2), a in axes(M, 1)

        m = zero(eltype(M))
        s < 0 && (m += Y[n, a] * Y[1, b])
        for i in _interior(n, s)
            m += Y[i + s, a] * Y[i, b]
        end
        s > 0 && (m += Y[1, a] * Y[n, b])
        M[a, b] = m
    end
    return M
end

# M[a, b] = Σ_i Y[i + s, a] u[i] Y[i, b], periodic in i
function _shifted_gram!(M, Y, s, u)
    n = size(Y, 1)
    for b in axes(M, 2), a in axes(M, 1)

        m = zero(eltype(M))
        s < 0 && (m += Y[n, a] * u[1] * Y[1, b])
        for i in _interior(n, s)
            m += Y[i + s, a] * u[i] * Y[i, b]
        end
        s > 0 && (m += Y[1, a] * u[n] * Y[n, b])
        M[a, b] = m
    end
    return M
end

# out[i, b] += Σ_a Y[i + s, a] (p[i] P[a, b] + Q[a, b]), periodic in i
function _shifted_apply!(out, Y, s, p, P, Q)
    n = size(Y, 1)
    for b in axes(out, 2), a in axes(Y, 2)

        pab, qab = P[a, b], Q[a, b]
        s < 0 && (out[1, b] += Y[n, a] * (p[1] * pab + qab))
        for i in _interior(n, s)
            out[i, b] += Y[i + s, a] * (p[i] * pab + qab)
        end
        s > 0 && (out[n, b] += Y[1, a] * (p[n] * pab + qab))
    end
    return out
end

# The bounded closure reads f and h as zero on and beyond the end nodes, so the velocity sums run
# over the unknowns j = 2 … nv-1 only, and Ph = ϕ ⊗ χ + 1 ⊗ (χ ∘ v²/2) has rank 2 too. The term
# of ϕ then no longer sums A over the v offset dv of h alone: for each dv, the coefficient of
# ϕ[i + dx] is A[dx, dv, e] and the weight of the velocity sum is χ[j + dv], which restricts the
# sum to the j whose neighbour j + dv is an unknown. The term of k keeps the stencil sum of the cut
# kinetic energy. The sums run on the periodic helpers, over copies of the velocity factors whose
# rows 1 and nv are zero: a term with j or j + ev outside the unknowns is then zero, and the wrap
# reaches only those zero rows. No entry of a factor outside the unknowns enters a sum.

# the coefficients of ϕ[i + dx], dx in -1:1, for the offset dv of h and the offset (ex, ev) of f
_ϕ_coefficients(A, ex, ev, dv) = ntuple(m -> A[m, dv + 2, ex + 2, ev + 2], 3)

# rows 1 and n of the n × r matrix Y set to zero
function _zero_end_rows!(Y)
    n = size(Y, 1)
    for b in axes(Y, 2)
        Y[1, b] = Y[n, b] = zero(eltype(Y))
    end
    return Y
end

# the copy of Y with zero rows 1 and n, in the scratch of `w` under `key`
_end_cut_copy!(w, key, Y) = _zero_end_rows!(copyto!(_scratch!(w, key, size(Y)...), Y))

# u[j] = χ[j + dv], periodic in j, with χ the indicator of the unknowns 2:(n - 1)
function _shifted_indicator!(u, dv)
    n = length(u)
    for j in 1:n
        u[j] = 1 < _wrap(j + dv, n) < n
    end
    return u
end

# the sum of the rows of V that the density reads, all rows or the unknowns of the bounded
# closure, as a view of a 1 × r row of the scratch: `sum!` reduces as `sum(V; dims = 1)` does
function _velocity_sum(V, w)
    u = _scratch!(w, :u, 1, size(V, 2))
    _bounded(w) ? sum!(u, view(V, 2:(w.arakawa.nv - 1), :)) : sum!(u, V)
    return view(u, 1, :)
end

# the inputs in their order, by a `map` over the tuple, which the compiler unrolls: a loop over
# the pairs of a named tuple boxes it
function _check_alias(name, outname, out, inputs::NamedTuple)
    map(keys(inputs), values(inputs)) do label, x
        Base.mightalias(out, x) && throw(ArgumentError(
            "$name: the output $outname shares memory with the input $label"))
        return nothing
    end
    return nothing
end

_ϕ_wanted(ϕ, nx) = ϕ === nothing ? "" : ", and ϕ of length $nx"
_ϕ_got(ϕ) = ϕ === nothing ? "" : ", and ϕ of length $(length(ϕ))"

function _check_kfield(K̇, K, V, w, ϕ = nothing)
    nx, nv = w.arakawa.nx, w.arakawa.nv
    r = size(K, 2)
    size(K̇) == size(K) == (nx, r) && size(V) == (nv, r) &&
    (ϕ === nothing || length(ϕ) == nx) ||
        throw(DimensionMismatch(
            "_kfield! on a $nx × $nv grid takes K̇ and K of $nx rows and V of $nv rows, " *
            "with $r columns each$(_ϕ_wanted(ϕ, nx)); got K̇ of size $(size(K̇)), " *
            "K of size $(size(K)) and V of size $(size(V))$(_ϕ_got(ϕ))"))
    return nothing
end

function _check_lfield(L̇, X, L, w, ϕ = nothing)
    nx, nv = w.arakawa.nx, w.arakawa.nv
    r = size(L, 2)
    size(L̇) == size(L) == (nv, r) && size(X) == (nx, r) &&
    (ϕ === nothing || length(ϕ) == nx) ||
        throw(DimensionMismatch(
            "_lfield! on a $nx × $nv grid takes L̇ and L of $nv rows and X of $nx rows, " *
            "with $r columns each$(_ϕ_wanted(ϕ, nx)); got L̇ of size $(size(L̇)), " *
            "X of size $(size(X)) and L of size $(size(L))$(_ϕ_got(ϕ))"))
    return nothing
end

function _check_sfield(Ṡ, X, S, V, w, ϕ = nothing)
    nx, nv = w.arakawa.nx, w.arakawa.nv
    r = size(X, 2)
    size(X) == (nx, r) && size(V) == (nv, r) && size(Ṡ) == size(S) == (r, r) &&
    (ϕ === nothing || length(ϕ) == nx) ||
        throw(DimensionMismatch(
            "_sfield! on a $nx × $nv grid takes X of $nx rows, V of $nv rows, and Ṡ and S " *
            "of size r × r, with r the columns of X and V$(_ϕ_wanted(ϕ, nx)); got Ṡ of size " *
            "$(size(Ṡ)), X of size $(size(X)), S of size $(size(S)) and V of size " *
            "$(size(V))$(_ϕ_got(ϕ))"))
    return nothing
end

@doc raw"""
    _kfield!(K̇, K, V, w::LowRankFields1D1V)
    _kfield!(K̇, K, V, w::LowRankFields1D1V, ϕ)
    _kfield!(K̇, K, V, w::LowRankFields1D1V, ϕ, cols)

Write the K-field of 1D1V Vlasov–Poisson into `K̇` and return it:

```math
\dot{K} = h_v \, F(K V^\mathsf{T}) \, V , \qquad F(f) = [h, f] ,
\qquad h = \phi \otimes 1 + 1 \otimes \tfrac{v^2}{2} ,
```

where ``F`` is the right-hand side of [`_grid_1d1v_rhs!`](@ref) on the bracket, `G` and the
velocity nodes of the workspace `w`, `K` is `nx × r`, `V` is `nv × r`, and `K̇` is `nx × r`.
Without `ϕ` the potential is that of ``f = K V^\mathsf{T}``, from [`_potential!`](@ref); with
`ϕ`, a `Vector` of length `nx`, the potential is the given `ϕ`, frozen. The factors are
`Matrix`es of the element type `T` of `w`; `V` need not be orthonormal.

On a workspace with the [`BoundedVelocityClosure`](@ref), ``F`` is the bounded field
``F_b(f) = \chi \circ [P h, \chi \circ f]`` of [`_grid_1d1v_bounded_rhs!`](@ref), with
``P h = \chi \circ (\phi \otimes 1 + 1 \otimes v^2/2)`` also at a frozen `ϕ`: rows ``1`` and
``n_v`` of `V` are read as zero, and the velocity sums run over the unknowns.

The field is evaluated on the factors, without the ``n_x \times n_v`` array: ``h`` has rank 2,
so each term of Arakawa's stencil projects onto `V` through ``r \times r`` matrices of shifted
columns, at a cost of ``O((n_x + n_v) r^2)`` beyond the product with `G`.

Throws a `DimensionMismatch` before any write when the sizes do not fit the grid of `w` and the
rank `r = size(K, 2)`, and an `ArgumentError` when `K̇` shares memory with `K`, `V` or `ϕ`. At
`r = 0` it returns the empty `K̇`. A non-finite entry propagates to the result, unchecked.

With `cols`, a `UnitRange{Int}` within `1:r`, `K̇` of size `nx × length(cols)` receives the
columns `cols` of the field at the frozen `ϕ`, the field of the test functions `V[:, cols]`. The
block is evaluated directly on `V[:, cols]`, without forming the full `r`-column field, and
agrees with that block of the whole field up to floating-point round-off. An empty `cols`
returns the empty `K̇`. Throws an `ArgumentError` before any write for a range outside `1:r` and
on a workspace with the [`BoundedVelocityClosure`](@ref), and a `DimensionMismatch` for `K̇` of
another size.

The scratch of the evaluation is that of `w`, so a warm call allocates nothing at every rank that
`w` has seen.
"""
function _kfield!(K̇::Matrix{T}, K::Matrix{T}, V::Matrix{T},
        w::LowRankFields1D1V{T}) where {T}
    _check_kfield(K̇, K, V, w)
    ϕ = _potential!(_scratch!(w, :ϕ, w.arakawa.nx), K, V, w)
    return _kfield!(K̇, K, V, w, ϕ)
end

function _kfield!(K̇::Matrix{T}, K::Matrix{T}, V::Matrix{T}, w::LowRankFields1D1V{T},
        ϕ::Vector{T}) where {T}
    _check_kfield(K̇, K, V, w, ϕ)
    _check_alias("_kfield!", "K̇", K̇, (K = K, V = V, ϕ = ϕ))
    _bounded(w) && return _bounded_kfield!(K̇, K, V, w, ϕ)
    return _periodic_kfield!(K̇, K, V, w, ϕ, true)
end

# The K-, L- and S-fields of the periodic closure, after the checks of `_kfield!`, `_lfield!` and
# `_sfield!` or of their potential-only twins: with `kinetic`, the fields of
# h = ϕ ⊗ 1 + 1 ⊗ v²/2; without, those of h = ϕ ⊗ 1. `cols` (and `rows` for the S-field) select
# the columns (and rows) of the test functions, so a block call computes only its requested slice.
function _periodic_kfield!(
        K̇, K, V, w, ϕ, kinetic::Bool, cols::UnitRange{Int} = 1:size(K, 2))
    isempty(K̇) && return K̇
    (; arakawa) = w
    A, nx, nv = arakawa.A, arakawa.nx, arakawa.nv
    r, nc = size(K, 2), length(cols)
    T = eltype(K̇)
    ϕ̃, k̃ = _stencil_scratch!(w)
    Vc = view(V, :, cols)
    Vs_buf = _scratch!(w, :Vs, nv, r)
    Ks_buf = _scratch!(w, :Ks, nx, r)
    Vk = kinetic ? _scratch!(w, :Vk, nv, nc) : Vs_buf
    M0 = _scratch!(w, :M0, r, nc)
    Mk = kinetic ? _scratch!(w, :Mk, r, nc) : M0
    tmp = _scratch!(w, :tmp, nx, nc)

    fill!(K̇, zero(T))
    for ev in -1:1
        Vs = _shifted_matrix!(Vs_buf, V, ev)
        mul!(M0, Vs', Vc)
        for ex in -1:1
            Ks = _shifted_matrix!(Ks_buf, K, ex)
            _stencil_sum!(ϕ̃, ϕ, _ϕ_coefficients(A, ex, ev))
            mul!(tmp, Ks, M0)
            _add_scaled_rows!(K̇, ϕ̃, tmp)
            if kinetic
                _stencil_sum!(k̃, w.kinetic, _k_coefficients(A, ex, ev))
                _scale_rows!(Vk, Vc, k̃)
                mul!(Mk, Vs', Vk)
                mul!(K̇, Ks, Mk, true, true)
            end
        end
    end
    return rmul!(K̇, arakawa.factor * arakawa.hv)
end

function _periodic_lfield!(
        L̇, X, L, w, ϕ, kinetic::Bool, cols::UnitRange{Int} = 1:size(L, 2))
    isempty(L̇) && return L̇
    (; arakawa) = w
    A, nx, nv = arakawa.A, arakawa.nx, arakawa.nv
    r, nc = size(L, 2), length(cols)
    T = eltype(L̇)
    ϕ̃, k̃ = _stencil_scratch!(w)
    Xc = view(X, :, cols)
    Xs_buf = _scratch!(w, :Xs, nx, r)
    Ls_buf = _scratch!(w, :Ls, nv, r)
    Xϕ = _scratch!(w, :Xϕ, nx, nc)
    Nϕ = _scratch!(w, :Nϕ, r, nc)
    N0 = kinetic ? _scratch!(w, :N0, r, nc) : Nϕ
    tmp = kinetic ? _scratch!(w, :tmp, nv, nc) : Ls_buf

    fill!(L̇, zero(T))
    for ex in -1:1
        Xs = _shifted_matrix!(Xs_buf, X, ex)
        if kinetic
            mul!(N0, Xs', Xc)
        end
        for ev in -1:1
            Ls = _shifted_matrix!(Ls_buf, L, ev)
            _stencil_sum!(ϕ̃, ϕ, _ϕ_coefficients(A, ex, ev))
            _scale_rows!(Xϕ, Xc, ϕ̃)
            mul!(Nϕ, Xs', Xϕ)
            mul!(L̇, Ls, Nϕ, true, true)
            if kinetic
                _stencil_sum!(k̃, w.kinetic, _k_coefficients(A, ex, ev))
                mul!(tmp, Ls, N0)
                _add_scaled_rows!(L̇, k̃, tmp)
            end
        end
    end
    return rmul!(L̇, arakawa.factor * arakawa.hx)
end

function _periodic_sfield!(Ṡ, X, S, V, w, ϕ, kinetic::Bool,
        rows::UnitRange{Int} = 1:size(S, 1), cols::UnitRange{Int} = 1:size(S, 2))
    isempty(Ṡ) && return Ṡ
    (; arakawa) = w
    A, nx, nv = arakawa.A, arakawa.nx, arakawa.nv
    r, nr, nc = size(S, 1), length(rows), length(cols)
    ϕ̃, k̃ = _stencil_scratch!(w)
    Xr, Vc = view(X, :, rows), view(V, :, cols)
    Xs_buf = _scratch!(w, :Xs, nx, r)
    Vs_buf = _scratch!(w, :Vs, nv, r)
    Xϕ = _scratch!(w, :Xϕ, nx, nr)
    Vk = kinetic ? _scratch!(w, :Vk, nv, nc) : Vs_buf
    Nϕ = _scratch!(w, :Nϕ, r, nr)
    M0s = (_scratch!(w, :M0_m1, r, nc), _scratch!(w, :M0_0, r, nc),
        _scratch!(w, :M0_p1, r, nc))
    for (idx, ev) in enumerate(-1:1)
        Vs = _shifted_matrix!(Vs_buf, V, ev)
        mul!(M0s[idx], Vs', Vc)
    end
    N0 = kinetic ? _scratch!(w, :N0, r, nr) : Nϕ
    Mk = kinetic ? _scratch!(w, :Mk, r, nc) : M0s[1]
    B = _scratch!(w, :B, r, nc)

    fill!(Ṡ, zero(eltype(Ṡ)))
    for ex in -1:1
        Xs = _shifted_matrix!(Xs_buf, X, ex)
        if kinetic
            mul!(N0, Xs', Xr)
        end
        for (idx, ev) in enumerate(-1:1)
            _stencil_sum!(ϕ̃, ϕ, _ϕ_coefficients(A, ex, ev))
            _scale_rows!(Xϕ, Xr, ϕ̃)
            mul!(Nϕ, Xs', Xϕ)
            mul!(B, S, M0s[idx])
            mul!(Ṡ, Nϕ', B, true, true)
            if kinetic
                Vs = _shifted_matrix!(Vs_buf, V, ev)
                _stencil_sum!(k̃, w.kinetic, _k_coefficients(A, ex, ev))
                _scale_rows!(Vk, Vc, k̃)
                mul!(Mk, Vs', Vk)
                mul!(B, S, Mk)
                mul!(Ṡ, N0', B, true, true)
            end
        end
    end
    return rmul!(Ṡ, arakawa.factor * arakawa.hx * arakawa.hv)
end

@doc raw"""
    _lfield!(L̇, X, L, w::LowRankFields1D1V)
    _lfield!(L̇, X, L, w::LowRankFields1D1V, ϕ)
    _lfield!(L̇, X, L, w::LowRankFields1D1V, ϕ, cols)

Write the L-field of 1D1V Vlasov–Poisson into `L̇` and return it:

```math
\dot{L} = h_x \, F(X L^\mathsf{T})^\mathsf{T} X ,
```

with ``F`` as in [`_kfield!`](@ref), `X` of size `nx × r`, and `L` and `L̇` of size `nv × r`.
Without `ϕ` the potential is that of ``f = X L^\mathsf{T}``, from
[`_potential!`](@ref)`(ϕ, X, L, w)`; with `ϕ`, the potential is the given `ϕ`, frozen. `X` need
not be orthonormal. The evaluation, the closure, the edges and the errors are those of
[`_kfield!`](@ref), with `L̇` in place of `K̇` and the rank `r = size(L, 2)`; on a workspace with
the [`BoundedVelocityClosure`](@ref), rows ``1`` and ``n_v`` of `L` are read as zero, and rows
``1`` and ``n_v`` of `L̇` are zero. With `cols`, `L̇` of size `nv × length(cols)` receives the
columns `cols` of the field at the frozen `ϕ`, those of the test functions `X[:, cols]`, as the
block of [`_kfield!`](@ref) does.
"""
function _lfield!(L̇::Matrix{T}, X::Matrix{T}, L::Matrix{T},
        w::LowRankFields1D1V{T}) where {T}
    _check_lfield(L̇, X, L, w)
    ϕ = _potential!(_scratch!(w, :ϕ, w.arakawa.nx), X, L, w)
    return _lfield!(L̇, X, L, w, ϕ)
end

function _lfield!(L̇::Matrix{T}, X::Matrix{T}, L::Matrix{T}, w::LowRankFields1D1V{T},
        ϕ::Vector{T}) where {T}
    _check_lfield(L̇, X, L, w, ϕ)
    _check_alias("_lfield!", "L̇", L̇, (X = X, L = L, ϕ = ϕ))
    _bounded(w) && return _bounded_lfield!(L̇, X, L, w, ϕ)
    return _periodic_lfield!(L̇, X, L, w, ϕ, true)
end

@doc raw"""
    _sfield!(Ṡ, X, S, V, w::LowRankFields1D1V)
    _sfield!(Ṡ, X, S, V, w::LowRankFields1D1V, ϕ)
    _sfield!(Ṡ, X, S, V, w::LowRankFields1D1V, ϕ, rows, cols)

Write the S-field of 1D1V Vlasov–Poisson into `Ṡ` and return it:

```math
\dot{S} = h_x h_v \, X^\mathsf{T} F(X S V^\mathsf{T}) \, V ,
```

with ``F`` as in [`_kfield!`](@ref), `X` of size `nx × r`, `V` of size `nv × r`, and `S` and
`Ṡ` of size `r × r`. Without `ϕ` the potential is that of ``f = X S V^\mathsf{T}``, from
[`_potential!`](@ref)`(ϕ, X, S, V, w)`; with `ϕ`, the potential is the given `ϕ`, frozen. `X`
and `V` need not be orthonormal. At `r = 1` the field vanishes, up to round-off, by the
antisymmetry of Arakawa's form. The evaluation, the closure, the edges and the errors are those
of [`_kfield!`](@ref), with `Ṡ` in place of `K̇` and the rank `r = size(X, 2)`. With `rows` and
`cols`, each a `UnitRange{Int}` within `1:r`, `Ṡ` of size `length(rows) × length(cols)`
receives the block `rows × cols` of the field at the frozen `ϕ`, that of the test functions
`X[:, rows]` and `V[:, cols]`, as the block of [`_kfield!`](@ref) does.
"""
function _sfield!(Ṡ::Matrix{T}, X::Matrix{T}, S::Matrix{T}, V::Matrix{T},
        w::LowRankFields1D1V{T}) where {T}
    _check_sfield(Ṡ, X, S, V, w)
    ϕ = _potential!(_scratch!(w, :ϕ, w.arakawa.nx), X, S, V, w)
    return _sfield!(Ṡ, X, S, V, w, ϕ)
end

function _sfield!(Ṡ::Matrix{T}, X::Matrix{T}, S::Matrix{T}, V::Matrix{T},
        w::LowRankFields1D1V{T}, ϕ::Vector{T}) where {T}
    _check_sfield(Ṡ, X, S, V, w, ϕ)
    _check_alias("_sfield!", "Ṡ", Ṡ, (X = X, S = S, V = V, ϕ = ϕ))
    _bounded(w) && return _bounded_sfield!(Ṡ, X, S, V, w, ϕ)
    return _periodic_sfield!(Ṡ, X, S, V, w, ϕ, true)
end

# The K-, L- and S-fields of the bounded closure, after the checks of `_kfield!`, `_lfield!` and
# `_sfield!`: the sums of those fields with the velocity sums over the unknowns, the weight
# χ[j + dv] of the term of ϕ for each offset dv of h, and the cut kinetic energy of `w`. The copies
# V̄ of V and L̄ of L with zero end rows and the weight χ[j + dv] are arrays of the scratch of `w`.
function _bounded_kfield!(K̇, K, V, w, ϕ)
    isempty(K̇) && return K̇
    (; arakawa, kinetic) = w
    A, nx, nv = arakawa.A, arakawa.nx, arakawa.nv
    r = size(K, 2)
    T = eltype(K̇)
    ϕ̃, k̃ = _stencil_scratch!(w)
    V̄, χ = _end_cut_copy!(w, :V̄, V), _scratch!(w, :χ, nv)
    V̄s_buf = _scratch!(w, :Vs, nv, r)
    Ks_buf = _scratch!(w, :Ks, nx, r)
    Vw = _scratch!(w, :Vk, nv, r)
    Ms = (_scratch!(w, :Mb_m1, r, r), _scratch!(w, :Mb_0, r, r),
        _scratch!(w, :Mb_p1, r, r))
    Mk = _scratch!(w, :Mk, r, r)
    tmp = _scratch!(w, :tmp, nx, r)

    fill!(K̇, zero(T))
    for ev in -1:1
        V̄s = _shifted_matrix!(V̄s_buf, V̄, ev)
        for (didx, dv) in enumerate(-1:1)
            _scale_rows!(Vw, V̄, _shifted_indicator!(χ, dv))
            mul!(Ms[didx], V̄s', Vw)
        end
        for ex in -1:1
            Ks = _shifted_matrix!(Ks_buf, K, ex)
            _stencil_sum!(k̃, kinetic, _k_coefficients(A, ex, ev))
            _scale_rows!(Vw, V̄, k̃)
            mul!(Mk, V̄s', Vw)
            mul!(K̇, Ks, Mk, true, true)
            for (didx, dv) in enumerate(-1:1)
                _stencil_sum!(ϕ̃, ϕ, _ϕ_coefficients(A, ex, ev, dv))
                mul!(tmp, Ks, Ms[didx])
                _add_scaled_rows!(K̇, ϕ̃, tmp)
            end
        end
    end
    return rmul!(K̇, arakawa.factor * arakawa.hv)
end

# Rows 1 and nv of the sums hold terms of the end nodes, so they are set to zero after the sums.
function _bounded_lfield!(L̇, X, L, w, ϕ)
    isempty(L̇) && return L̇
    (; arakawa, kinetic) = w
    A, nx, nv = arakawa.A, arakawa.nx, arakawa.nv
    r = size(L, 2)
    T = eltype(L̇)
    ϕ̃, k̃ = _stencil_scratch!(w)
    L̄, χ = _end_cut_copy!(w, :L̄, L), _scratch!(w, :χ, nv)
    Xs_buf = _scratch!(w, :Xs, nx, r)
    L̄s_buf = _scratch!(w, :Ls, nv, r)
    Xϕ = _scratch!(w, :Xϕ, nx, r)
    Nϕ, N0 = _scratch!(w, :Nϕ, r, r), _scratch!(w, :N0, r, r)
    tmp = _scratch!(w, :tmp, nv, r)

    fill!(L̇, zero(T))
    for ex in -1:1
        Xs = _shifted_matrix!(Xs_buf, X, ex)
        mul!(N0, Xs', X)
        for ev in -1:1
            L̄s = _shifted_matrix!(L̄s_buf, L̄, ev)
            _stencil_sum!(k̃, kinetic, _k_coefficients(A, ex, ev))
            mul!(tmp, L̄s, N0)
            _add_scaled_rows!(L̇, k̃, tmp)
            for dv in -1:1
                _stencil_sum!(ϕ̃, ϕ, _ϕ_coefficients(A, ex, ev, dv))
                _scale_rows!(Xϕ, X, ϕ̃)
                mul!(Nϕ, Xs', Xϕ)
                mul!(tmp, L̄s, Nϕ)
                _add_scaled_rows!(L̇, _shifted_indicator!(χ, dv), tmp)
            end
        end
    end
    _zero_end_rows!(L̇)
    return rmul!(L̇, arakawa.factor * arakawa.hx)
end

function _bounded_sfield!(Ṡ, X, S, V, w, ϕ)
    isempty(Ṡ) && return Ṡ
    (; arakawa, kinetic) = w
    A, nx, nv = arakawa.A, arakawa.nx, arakawa.nv
    r = size(S, 1)
    ϕ̃, k̃ = _stencil_scratch!(w)
    V̄, χ = _end_cut_copy!(w, :V̄, V), _scratch!(w, :χ, nv)
    Xs_buf = _scratch!(w, :Xs, nx, r)
    V̄s_buf = _scratch!(w, :Vs, nv, r)
    Xϕ = _scratch!(w, :Xϕ, nx, r)
    Vw = _scratch!(w, :Vk, nv, r)
    Nϕ, N0 = _scratch!(w, :Nϕ, r, r), _scratch!(w, :N0, r, r)
    Ms = (_scratch!(w, :Mb_m1, r, r), _scratch!(w, :Mb_0, r, r),
        _scratch!(w, :Mb_p1, r, r))
    Mk, B = _scratch!(w, :Mk, r, r), _scratch!(w, :B, r, r)

    fill!(Ṡ, zero(eltype(Ṡ)))
    for ev in -1:1
        V̄s = _shifted_matrix!(V̄s_buf, V̄, ev)
        for (didx, dv) in enumerate(-1:1)
            _scale_rows!(Vw, V̄, _shifted_indicator!(χ, dv))
            mul!(Ms[didx], V̄s', Vw)
        end
        for ex in -1:1
            Xs = _shifted_matrix!(Xs_buf, X, ex)
            mul!(N0, Xs', X)
            _stencil_sum!(k̃, kinetic, _k_coefficients(A, ex, ev))
            _scale_rows!(Vw, V̄, k̃)
            mul!(Mk, V̄s', Vw)
            mul!(B, S, Mk)
            mul!(Ṡ, N0', B, true, true)
            for (didx, dv) in enumerate(-1:1)
                _stencil_sum!(ϕ̃, ϕ, _ϕ_coefficients(A, ex, ev, dv))
                _scale_rows!(Xϕ, X, ϕ̃)
                mul!(Nϕ, Xs', Xϕ)
                mul!(B, S, Ms[didx])
                mul!(Ṡ, Nϕ', B, true, true)
            end
        end
    end
    return rmul!(Ṡ, arakawa.factor * arakawa.hx * arakawa.hv)
end

@doc raw"""
    _potential!(ϕ, K, V, w::LowRankFields1D1V)
    _potential!(ϕ, X, S, V, w::LowRankFields1D1V)

Write the potential ``\phi = G \rho`` of factored data into the `Vector` `ϕ` of length `nx` and
return it, with `G` of the workspace `w` and the density

```math
\rho = h_v K (V^\mathsf{T} 1) \quad \text{of } f = K V^\mathsf{T} , \qquad
\rho = h_v X S (V^\mathsf{T} 1) \quad \text{of } f = X S V^\mathsf{T} ,
```

the density ``\rho_i = h_v \sum_j f_{ij}`` of [`_grid_1d1v_rhs!`](@ref), without the
``n_x \times n_v`` array. On a workspace with the [`BoundedVelocityClosure`](@ref), ``1`` is
``\chi``, the indicator of the unknowns ``j = 2, …, n_v - 1``, which gives the density
``\rho_i = h_v \sum_{j=2}^{n_v-1} f_{ij}`` of [`_grid_1d1v_bounded_rhs!`](@ref). The potential of
``f = X L^\mathsf{T}`` is `_potential!(ϕ, X, L, w)`. The factors are `Matrix`es of the element
type `T` of `w`.

Throws a `DimensionMismatch` before any write when the sizes do not fit the grid of `w` and the
rank, and an `ArgumentError` when `ϕ` shares memory with a factor. At the rank 0 it writes zeros.
A non-finite entry propagates to the result, unchecked.
"""
function _potential!(ϕ::Vector{T}, K::Matrix{T}, V::Matrix{T},
        w::LowRankFields1D1V{T}) where {T}
    nx, nv = w.arakawa.nx, w.arakawa.nv
    length(ϕ) == size(K, 1) == nx && size(V, 1) == nv && size(K, 2) == size(V, 2) ||
        throw(DimensionMismatch(
            "_potential! on a $nx × $nv grid takes ϕ of length $nx, K of $nx rows and V of " *
            "$nv rows, with as many columns each; got ϕ of length $(length(ϕ)), K of size " *
            "$(size(K)) and V of size $(size(V))"))
    _check_alias("_potential!", "ϕ", ϕ, (K = K, V = V))
    return _green!(ϕ, K, _velocity_sum(V, w), w)
end

function _potential!(ϕ::Vector{T}, X::Matrix{T}, S::Matrix{T}, V::Matrix{T},
        w::LowRankFields1D1V{T}) where {T}
    nx, nv = w.arakawa.nx, w.arakawa.nv
    r = size(X, 2)
    length(ϕ) == nx && size(X) == (nx, r) && size(V) == (nv, r) && size(S) == (r, r) ||
        throw(DimensionMismatch(
            "_potential! on a $nx × $nv grid takes ϕ of length $nx, X of $nx rows, V of " *
            "$nv rows and S of size r × r, with r the columns of X and V; got ϕ of length " *
            "$(length(ϕ)), X of size $(size(X)), S of size $(size(S)) and V of size " *
            "$(size(V))"))
    _check_alias("_potential!", "ϕ", ϕ, (X = X, S = S, V = V))
    return _green!(ϕ, X, mul!(_scratch!(w, :Su, r), S, _velocity_sum(V, w)), w)
end

# ϕ = G ρ with the density ρ = hv Y u
function _green!(ϕ, Y, u, w)
    ρ = mul!(_scratch!(w, :ρ, size(Y, 1)), Y, u)
    ρ .*= w.arakawa.hv
    return mul!(ϕ, w.G, ρ)
end

# Potential-only K-, L- and S-fields for the periodic velocity closure: the `ϕ ⊗ 1` part of
# `_kfield!`, `_lfield!` and `_sfield!` without the state-independent kinetic-energy term `1 ⊗ k`.
# Used by the exact affine Jacobian–vector products of `LowRankParitySplitting` under `:gmres`.
# Each evaluates the body of its field without the kinetic term. Their blocks, with `cols` and
# with `rows, cols`, are those of the fields, below.
function _kfield_potential!(K̇::Matrix{T}, K::Matrix{T}, V::Matrix{T},
        w::LowRankFields1D1V{T}, ϕ::Vector{T}) where {T}
    _check_kfield(K̇, K, V, w, ϕ)
    _check_alias("_kfield_potential!", "K̇", K̇, (K = K, V = V, ϕ = ϕ))
    _bounded(w) && throw(ArgumentError(
        "_kfield_potential! requires PeriodicVelocityClosure; got $(typeof(w.closure))"))
    return _periodic_kfield!(K̇, K, V, w, ϕ, false)
end

function _lfield_potential!(L̇::Matrix{T}, X::Matrix{T}, L::Matrix{T},
        w::LowRankFields1D1V{T}, ϕ::Vector{T}) where {T}
    _check_lfield(L̇, X, L, w, ϕ)
    _check_alias("_lfield_potential!", "L̇", L̇, (X = X, L = L, ϕ = ϕ))
    _bounded(w) && throw(ArgumentError(
        "_lfield_potential! requires PeriodicVelocityClosure; got $(typeof(w.closure))"))
    return _periodic_lfield!(L̇, X, L, w, ϕ, false)
end

function _sfield_potential!(Ṡ::Matrix{T}, X::Matrix{T}, S::Matrix{T}, V::Matrix{T},
        w::LowRankFields1D1V{T}, ϕ::Vector{T}) where {T}
    _check_sfield(Ṡ, X, S, V, w, ϕ)
    _check_alias("_sfield_potential!", "Ṡ", Ṡ, (X = X, S = S, V = V, ϕ = ϕ))
    _bounded(w) && throw(ArgumentError(
        "_sfield_potential! requires PeriodicVelocityClosure; got $(typeof(w.closure))"))
    return _periodic_sfield!(Ṡ, X, S, V, w, ϕ, false)
end

# The blocks of the fields at a frozen ϕ, for the grid and the spline workspace: the columns `cols`
# of the K- and the L-field and of their potential-only twins, and the rows `rows` of the columns
# `cols` of the S-fields, each range within 1:r. On the grid workspace the block methods evaluate
# only the requested slice directly; `_field_block!` evaluates the whole field in scratch and
# copies the slice for the spline workspace.

function _check_block_range(name, what, range, r)
    isempty(range) || (first(range) ≥ 1 && last(range) ≤ r) ||
        throw(ArgumentError("$name: the $what $range lie outside 1:$r"))
    return nothing
end

function _check_block_closure(name, w::LowRankFields1D1V)
    _bounded(w) && throw(ArgumentError(
        "$name of a block requires PeriodicVelocityClosure; got $(typeof(w.closure))"))
    return nothing
end

# the block `rows × cols` of the field `f!` of the factors `args` at ϕ into `out`, with `rows = :`
# for every row; `dims` is the size of the whole field, whose columns are the r test functions.
# Every check runs before the write into `out`.
function _field_block!(f!, name, outname, out, args::NamedTuple, w, ϕ, dims, rows, cols)
    _check_block_closure(name, w)
    r = dims[2]
    _check_block_range(name, "columns", cols, r)
    rows isa Colon || _check_block_range(name, "rows", rows, r)
    whole = f!(_scratch!(w, :block, dims...), values(args)..., w, ϕ)
    m = rows isa Colon ? dims[1] : length(rows)
    size(out) == (m, length(cols)) || throw(DimensionMismatch(
        "$name writes a block of size ($m, $(length(cols))); got an output of size " *
        "$(size(out))"))
    _check_alias(name, outname, out, merge(args, (ϕ = ϕ,)))
    return copyto!(out, view(whole, rows, cols))
end

function _check_grid_block(name, outname, out, args::NamedTuple, w, ϕ, dims, rows, cols)
    _check_block_closure(name, w)
    r = dims[2]
    _check_block_range(name, "columns", cols, r)
    rows isa Colon || _check_block_range(name, "rows", rows, r)
    m = rows isa Colon ? dims[1] : length(rows)
    size(out) == (m, length(cols)) || throw(DimensionMismatch(
        "$name writes a block of size ($m, $(length(cols))); got an output of size " *
        "$(size(out))"))
    _check_alias(name, outname, out, merge(args, (ϕ = ϕ,)))
    return nothing
end

function _kfield!(K̇::Matrix{T}, K::Matrix{T}, V::Matrix{T}, w::LowRankFields1D1V{T},
        ϕ::Vector{T}, cols::UnitRange{Int}) where {T}
    _check_grid_block("_kfield!", "K̇", K̇, (K = K, V = V), w, ϕ, size(K), :, cols)
    _check_kfield(K, K, V, w, ϕ)
    return _periodic_kfield!(K̇, K, V, w, ϕ, true, cols)
end

function _lfield!(L̇::Matrix{T}, X::Matrix{T}, L::Matrix{T}, w::LowRankFields1D1V{T},
        ϕ::Vector{T}, cols::UnitRange{Int}) where {T}
    _check_grid_block("_lfield!", "L̇", L̇, (X = X, L = L), w, ϕ, size(L), :, cols)
    _check_lfield(L, X, L, w, ϕ)
    return _periodic_lfield!(L̇, X, L, w, ϕ, true, cols)
end

function _sfield!(Ṡ::Matrix{T}, X::Matrix{T}, S::Matrix{T}, V::Matrix{T},
        w::LowRankFields1D1V{T}, ϕ::Vector{T}, rows::UnitRange{Int},
        cols::UnitRange{Int}) where {T}
    _check_grid_block("_sfield!", "Ṡ", Ṡ, (X = X, S = S, V = V), w, ϕ, size(S), rows, cols)
    _check_sfield(S, X, S, V, w, ϕ)
    return _periodic_sfield!(Ṡ, X, S, V, w, ϕ, true, rows, cols)
end

function _kfield_potential!(K̇::Matrix{T}, K::Matrix{T}, V::Matrix{T},
        w::LowRankFields1D1V{T}, ϕ::Vector{T}, cols::UnitRange{Int}) where {T}
    _check_grid_block("_kfield_potential!", "K̇", K̇, (K = K, V = V), w, ϕ, size(K), :, cols)
    _check_kfield(K, K, V, w, ϕ)
    return _periodic_kfield!(K̇, K, V, w, ϕ, false, cols)
end

function _lfield_potential!(L̇::Matrix{T}, X::Matrix{T}, L::Matrix{T},
        w::LowRankFields1D1V{T}, ϕ::Vector{T}, cols::UnitRange{Int}) where {T}
    _check_grid_block("_lfield_potential!", "L̇", L̇, (X = X, L = L), w, ϕ, size(L), :, cols)
    _check_lfield(L, X, L, w, ϕ)
    return _periodic_lfield!(L̇, X, L, w, ϕ, false, cols)
end

function _sfield_potential!(Ṡ::Matrix{T}, X::Matrix{T}, S::Matrix{T}, V::Matrix{T},
        w::LowRankFields1D1V{T}, ϕ::Vector{T}, rows::UnitRange{Int},
        cols::UnitRange{Int}) where {T}
    _check_grid_block(
        "_sfield_potential!", "Ṡ", Ṡ, (X = X, S = S, V = V), w, ϕ, size(S), rows, cols)
    _check_sfield(S, X, S, V, w, ϕ)
    return _periodic_sfield!(Ṡ, X, S, V, w, ϕ, false, rows, cols)
end
