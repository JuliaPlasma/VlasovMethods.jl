"""
    lowrank_step!(Y, method, field, t, τ)

Advance the [`LowRankDistribution`](@ref) `Y` by one step of length `τ` from the time `t` of the
dynamical low-rank `method`, in place, and return `Y`. `field` is the right-hand side of the
method. The methods are [`BUG`](@ref), [`AugmentedBUG`](@ref) and [`MidpointBUG`](@ref), and
[`ProjectorSplitting`](@ref); the docstring of each method names its algorithm and the fields
that it takes. The steps of [`LowRankParitySplitting`](@ref) and [`LowRankParityMidpoint`](@ref)
advance a [`LowRankParityDistribution`](@ref) in place of a `LowRankDistribution`.

`t` and `τ` are converted to the element type `T` of `Y` before their first use. For a built-in
field workspace ([`VlasovMethods.LowRankFields1D1V`](@ref) or
[`VlasovMethods.SplineLowRankFields1D1V`](@ref)), the step checks that `field` matches the state's
factor space (workspace kind, element type, and grid up to round-off or spline space) before
checking `τ` and before any write, throwing an `ArgumentError` on mismatch; custom fields that
join [`ProjectorSplitting`](@ref) through `_lowrank_*` pass untouched. A `τ` that is not
finite in `T` throws an `ArgumentError` before any write, whose message prints `τ` as it was
given: on a `Float32` state, the finite `τ = 1e300` reads `got τ = 1.0e300`. The step assigns new
factors to `Y`, possibly of another rank, and sets `nfixed = 0`; the parity steps of
`LowRankParitySplitting` and `LowRankParityMidpoint` keep the unweighted fixed modes of both parts
(`nfixed = 2` and `1`) under `truncation = :unweighted`, and store `nfixed = 0` under
`truncation = :weighted`.
The entries of `Y` are not checked.

The step sets `Y.discarded` to the ``L^2`` norm of the part of ``f`` that its own truncation
drops, not added to that of earlier steps: the norm of the dropped singular values for
`AugmentedBUG` and `MidpointBUG`, and zero for `BUG` and `ProjectorSplitting`, which do not
truncate. The parity steps set it on both parts of `Y`. It is `NaN` where a core that is not finite
skips the truncation, and a step that throws or, for the parity steps, that has `τ = 0` leaves it.

[`LowRankIntegrator`](@ref) and [`run!`](@ref) take a run of steps of a `LowRankDistribution`.
"""
function lowrank_step! end

# τ in the element type T of the state, refused where it is not finite in T
function _finite_step(τ, ::Type{T}) where {T}
    τT = T(τ)
    isfinite(τT) || throw(ArgumentError(
        "the step τ is not finite in the element type $T of the state; got τ = $τ"))
    return τT
end

# Validate a built-in low-rank field workspace against the state's factor space before any
# substep or write. Custom user fields that join `ProjectorSplitting` via `_lowrank_*` pass
# untouched through the no-op fallback.
_check_field_workspace(::AbstractFactorSpace, field, context = "lowrank_step!") = nothing

function _check_field_workspace(space::AbstractFactorSpace{TS},
        field::SplineLowRankFields1D1V{TF}, context = "lowrank_step!") where {TS, TF}
    space isa SplineFactorSpace || throw(ArgumentError(
        "$context takes a field of the state's factor space; got a " *
        "SplineLowRankFields1D1V on a state of a $(nameof(typeof(space)))"))
    TS === TF || throw(ArgumentError(
        "$context takes a field of the element type $TS of the state; got $TF"))
    if field.space !== space
        field.space.xbasis == space.xbasis || throw(ArgumentError(
            "$context takes a SplineLowRankFields1D1V built on the state's spline space; " *
            "the field's x basis does not match the state's"))
        field.space.vbasis == space.vbasis || throw(ArgumentError(
            "$context takes a SplineLowRankFields1D1V built on the state's spline space; " *
            "the field's v basis does not match the state's"))
    end
    return nothing
end

function _check_field_workspace(space::AbstractFactorSpace{TS},
        field::LowRankFields1D1V{TF}, context = "lowrank_step!") where {TS, TF}
    space isa GridFactorSpace || throw(ArgumentError(
        "$context takes a field of the state's factor space; got a " *
        "LowRankFields1D1V on a state of a $(nameof(typeof(space)))"))
    TS === TF || throw(ArgumentError(
        "$context takes a field of the element type $TS of the state; got $TF"))
    nx, nv = size(space)
    a = field.arakawa
    (a.nx, a.nv) == (nx, nv) || throw(ArgumentError(
        "$context takes a LowRankFields1D1V of grid size ($nx, $nv); " *
        "got ($(a.nx), $(a.nv))"))
    # The same grid in another form (a LinRange for a range, the spacings and nodes given to
    # the three-argument constructor) differs by round-off: a spacing by about one ulp, and a
    # node by a few ulps of max|v|, so v²/2 by a few eps(T) max(v²)/2 (at most 1.0 eps(T)
    # relative and 4.01 eps(T) max(v²)/2 over 20000 random grids in each precision, as
    # scripts/workspace_guard_roundoff.jl measures). The tolerances are 4 eps(T) relative for a
    # spacing and 8 eps(T) max(v²)/2 for v²/2. The tolerance is (8 eps(T) m)(m/2) with
    # m = max|v|, which stays finite where m² overflows, so an Inf or NaN v²/2 fails it.
    hx, hv = step(space.x), step(space.v)
    (abs(a.hx - hx) ≤ 4 * eps(TS) * abs(hx) && abs(a.hv - hv) ≤ 4 * eps(TS) * abs(hv)) ||
        throw(ArgumentError(
            "$context takes a LowRankFields1D1V with grid spacings ($hx, $hv); " *
            "got ($(a.hx), $(a.hv))"))
    bounded = _bounded(field)
    v = space.v
    kinetic = field.kinetic
    m = TS(max(abs(first(v)), abs(last(v))))
    tol = (8 * eps(TS) * m) * (m / 2)
    for j in 1:nv
        expected = (bounded && (j == 1 || j == nv)) ? zero(TS) : TS(v[j]^2 / 2)
        abs(kinetic[j] - expected) ≤ tol || throw(ArgumentError(
            "$context takes a LowRankFields1D1V matching the velocity grid of the state; " *
            "field.kinetic[$j] = $(kinetic[j]) differs from expected $expected"))
    end
    return nothing
end

@doc raw"""
    invariants(field, Y)

The invariants of the low-rank state `Y`, a [`LowRankDistribution`](@ref) or a
[`LowRankParityDistribution`](@ref), as the named tuple
`(; mass, momentum, energy, evolved_energy, l2, minimum, discarded)` in the element type of `Y`.
`field` is the workspace that [`lowrank_step!`](@ref) takes for `Y`, a
[`VlasovMethods.LowRankFields1D1V`](@ref) or a [`VlasovMethods.SplineLowRankFields1D1V`](@ref).

The first six are those of `invariants(model, state)` for the full-order state of the same values,
with the gauge of `field`, except for `evolved_energy` with the [`BoundedVelocityClosure`](@ref):
the integrals are the rectangle sums over the nodes of the grid, or the tensor quadrature of the
two spline bases, and `minimum` is the least value at these nodes. `energy` is the physical energy
``H = \int\!\!\int \frac{v^2}{2} f \, dx \, dv + \frac{1}{2} \int (\phi')^2 \, dx``.
`evolved_energy` is the energy whose gradient the fields of `field` take:

| `field` | `evolved_energy` |
|:--|:--|
| a grid with the [`PeriodicVelocityClosure`](@ref) | `energy` |
| a grid with the [`BoundedVelocityClosure`](@ref) | ``H`` without the two end nodes of the velocity grid, in the kinetic energy and in the density |
| splines with [`UnshiftedKineticEnergy`](@ref) | `energy` |
| splines with [`ShiftedKineticEnergy`](@ref) | ``\tilde{H} = H - (V^2/2) M``, with the mass ``M`` |

`discarded` is the ``L^2`` norm of the part that the truncation of the last step dropped: the field
`Y.discarded`, or `hypot(Y.plus.discarded, Y.minus.discarded)` of a parity state, whose parts are
orthogonal in ``L^2``. After a step of [`LowRankParitySplitting`](@ref), which truncates ``f^-``
twice, it is an upper bound of that norm.

The values come from the factors, without an ``n_x \times n_v`` array; `minimum` reads the
``n_x n_v`` values one velocity node at a time. The call changes neither `Y` nor a value of `field`
that a step reads. A state that holds a `NaN` or an `Inf` does not throw: its mass, energies and
norm are not finite. Throws an `ArgumentError` for a `field` that does not match the factor space of
`Y`, by the check of `lowrank_step!`.
"""
function invariants(field::Union{LowRankFields1D1V, SplineLowRankFields1D1V},
        Y::LowRankDistribution)
    _check_field_workspace(Y.space, field, "invariants")
    return (; _factored_invariants(field, Y.space, Y.X * Y.S, Y.V)..., Y.discarded)
end

# The invariants but `discarded` of f = K Wᵀ, for factors that need not be orthonormal, as the
# values of the grid nodes.
function _factored_invariants(field::LowRankFields1D1V, space, K::Matrix{T},
        W::Matrix{T}) where {T}
    hx, hv = step(space.x), step(space.v)
    v = Vector{T}(space.v)
    mx = hx .* vec(sum(K; dims = 1))
    sums = vec(sum(W; dims = 1))
    # the energy of the kinetic energy k per velocity node and the velocity sums u of W
    function energy(k, u)
        ρ = hv .* (K * u)
        return hv * dot(mx, W' * k) + hx * dot(ρ, field.G, ρ) / 2
    end
    physical = energy(v .^ 2 ./ 2, sums)
    evolved = _bounded(field) ? energy(field.kinetic, _velocity_sum(W, field)) : physical
    return (; mass = hv * dot(mx, sums), momentum = hv * dot(mx, W' * v),
        energy = physical, evolved_energy = evolved,
        l2 = sqrt(hx * hv) * _factored_norm(K, W), minimum = _factored_minimum(K, W))
end

# as the coefficients of the spline basis, with the tables and weights of the tensor quadrature
function _factored_invariants(field::SplineLowRankFields1D1V, space, K::Matrix{T},
        W::Matrix{T}) where {T}
    (; wx, wv, k0, k1) = field
    Kq, Wq = field.Φ0 * K, field.Ψ0 * W
    mx = Kq' * wx
    integral(g) = dot(mx, Wq' * (wv .* g))
    ϕ = _potential!(Vector{T}(undef, size(K, 1)), K, W, field)
    field_energy = dot(ϕ, space.Mx * (K * (W' * field.ιv))) / 2
    return (; mass = integral(one(T)), momentum = integral(k1),
        energy = integral(k1 .^ 2 ./ 2) + field_energy,
        evolved_energy = integral(k0) + field_energy,
        l2 = _factored_norm(sqrt.(wx) .* Kq, sqrt.(wv) .* Wq),
        minimum = _factored_minimum(Kq, Wq))
end

# ‖K Wᵀ‖_F = ‖R_K R_Wᵀ‖_F with the triangular factors of the QR of K and of W
_factored_norm(K, W) = norm(qr(K).R * qr(W).R')

# the least entry of K Wᵀ, one column at a time
function _factored_minimum(K::Matrix{T}, W::Matrix{T}) where {T}
    f = Vector{T}(undef, size(K, 1))
    return minimum(minimum(mul!(f, K, w)) for w in eachrow(W))
end

# One step of the classical RK4 tableau, b = (1, 2, 2, 1)/6, of ẏ = rhs(y, s) over [t, t + τ],
# with `rhs!(ẏ, y, s)` writing ẏ and returning it: every substep of the low-rank steps. The four
# stages and the stage input are the five arrays of `stages`, from `_rk4_stages!`, and the result
# is written into `y₁`, which aliases neither `y` nor `stages`, and returned.
function _rk4!(rhs!, y₁, y, t, τ, stages)
    s1, s2, s3, s4, yₛ = stages
    k1 = rhs!(s1, y, t)
    yₛ .= y .+ (τ / 2) .* k1
    k2 = rhs!(s2, yₛ, t + τ / 2)
    yₛ .= y .+ (τ / 2) .* k2
    k3 = rhs!(s3, yₛ, t + τ / 2)
    yₛ .= y .+ τ .* k3
    k4 = rhs!(s4, yₛ, t + τ)
    y₁ .= y .+ (τ / 6) .* (k1 .+ 2 .* k2 .+ 2 .* k3 .+ k4)
    return y₁
end

# The RK4 stages of one low-rank step, one set of five arrays per shape of state, which every
# `_rk4!` call of the step on a state of that shape reuses: the stages of one call are dead once
# it returns, and each result goes to an array of its caller.
_rk4_workspace(::Type{T}) where {T} = Dict{NTuple{2, Int}, NTuple{5, Matrix{T}}}()

function _rk4_stages!(workspace::Dict{NTuple{2, Int}, NTuple{5, Matrix{T}}},
        y::AbstractMatrix{T}) where {T}
    get!(() -> ntuple(_ -> Matrix{T}(undef, size(y)), 5), workspace, size(y))
end

# The RK4 stages on a built-in field workspace: five arrays of its store, by the full shape of the
# state, which every step on that workspace reuses.
function _rk4_stages!(w::Union{LowRankFields1D1V{T}, SplineLowRankFields1D1V{T}},
        y::AbstractMatrix{T}) where {T}
    m, n = size(y)
    return (
        _buffer!(w, :rk4_k1, m, n), _buffer!(w, :rk4_k2, m, n), _buffer!(w, :rk4_k3, m, n),
        _buffer!(w, :rk4_k4, m, n), _buffer!(w, :rk4_y, m, n))
end

# An m × n array for an intermediate of a step, of unspecified contents: an array of the store of
# a built-in field workspace, the same on every step, or a new one beside the RK4 workspace of a
# field of another kind.
function _step_buffer!(::Dict{NTuple{2, Int}, NTuple{5, Matrix{T}}}, key, m, n) where {T}
    Matrix{T}(undef, m, n)
end
function _step_buffer!(w::Union{LowRankFields1D1V, SplineLowRankFields1D1V}, key, m, n)
    _buffer!(w, key, m, n)
end

"""
    LowRankIntegrator(Y, method, field, tspan, tstep)

The run of a dynamical low-rank `method` from the [`LowRankDistribution`](@ref) `Y` over the
span `tspan = (t₀, t₁)` with the step `tstep`, for a method with a [`lowrank_step!`](@ref) on
the workspace `field` that keeps the rank, or for `AugmentedBUG(tol; rmin, rmax)`, whose rank
stays within `rmax`; [`run!`](@ref) refuses a step that grows the rank beyond. The fields `Y`,
`method`, `field`, `tspan` and `tstep` hold them, the times promoted to one type. [`run!`](@ref)
advances `Y`.

Throws an `ArgumentError` for a built-in workspace `field` that does not match `Y.space` (kind,
element type, or grid/spline space), for a step that is not finite and positive, for a span that
is not finite or has `t₁ < t₀`, for a span of `typemax(Int)` steps or more, and for a span whose
grid `t₀:tstep:t₁` does not increase strictly in the element type of `Y`, in which every step reads
its time: on a `Float32` state, the grid `16777216.0:1.0:16777218.0` repeats its first time.
"""
struct LowRankIntegrator{YT <: LowRankDistribution, MT, FT, TT <: Real} <: VlasovMethod
    Y::YT
    method::MT
    field::FT
    tspan::Tuple{TT, TT}
    tstep::TT

    function LowRankIntegrator(Y::YT, method::MT, field::FT, tspan::Tuple{Real, Real},
            tstep::Real) where {YT <: LowRankDistribution, MT, FT}
        _check_field_workspace(Y.space, field, "LowRankIntegrator")
        t₀, t₁, Δt = promote(tspan..., tstep)
        isfinite(Δt) && Δt > 0 || throw(ArgumentError(
            "LowRankIntegrator takes a finite and positive step; got $tstep"))
        isfinite(t₀) && isfinite(t₁) && t₀ ≤ t₁ || throw(ArgumentError(
            "LowRankIntegrator takes a finite span (t₀, t₁) with t₀ ≤ t₁; got $tspan"))
        (float(t₁) - float(t₀)) / float(Δt) < typemax(Int) || throw(ArgumentError(
            "LowRankIntegrator takes a span of fewer than typemax(Int) steps; got $tspan and " *
            "the step $tstep"))
        # every step reads its time in the element type T of Y; a step above twice the spacing
        # of T and of the times at the largest |t| keeps the grid strictly increasing in T
        T, m = eltype(Y), max(abs(t₀), abs(t₁))
        Δt > 2 * (eps(T(m)) + eps(float(m))) ||
            issorted((T(t) for t in t₀:Δt:t₁); lt = <=) ||
            throw(ArgumentError(
                "LowRankIntegrator takes a span whose times t₀:tstep:t₁ increase strictly in " *
                "the element type $T of the state; got a repeated time for $tspan and the step " *
                "$tstep"))
        new{YT, MT, FT, typeof(Δt)}(Y, method, field, (t₀, t₁), Δt)
    end
end

# the columns of the stored factors: the largest rank that the method can reach
_stored_rank(method, Y) = size(Y.S, 1)

# a method without rank bounds takes the rank of every state
_check_rank_bounds(method, r) = nothing

# the step of a run, which `lowrank_step!` converts to the element type of Y
function _check_run_step(Y, tstep)
    h = eltype(Y)(tstep)
    isfinite(h) && h > 0 || throw(ArgumentError(
        "the step $tstep is zero or not finite in the element type $(eltype(Y)) of the state"))
    return nothing
end

# the element type T, refused before the file opens where HDF5 has no datatype for it
function _check_hdf5_type(::Type{T}) where {T}
    try
        HDF5.datatype(T)
    catch e
        e isa InterruptException && rethrow()
        throw(ArgumentError(
            "run! writes the times and the state to HDF5, which has no datatype for $T"))
    end
    return nothing
end

"""
    run!(int::LowRankIntegrator, h5file)

Advance the state `Y` of `int` over the times `t₀:tstep:t₁`, the initial time included, in place
with `lowrank_step!(Y, method, field, tₙ, tstep)`, write every state into the HDF5 file
`h5file`, and return `Y`. The file is created, or overwritten, and closed on return, also when a
step throws. Before the file is opened, `run!` throws an `ArgumentError` for a state whose rank
is outside `rmin:rmax` of an `AugmentedBUG(tol; rmin, rmax)`, for a `tstep` that is zero or not
finite in the element type of `Y`, and for an element type of the times or of `Y` that HDF5 does
not store, such as `Int128`, `Float16` or `BigFloat`; an existing file is then left unchanged.

Time `t₀` is the initial state, written before any step, and step `s` is the `s`-th call of
`lowrank_step!`, which writes the time `t₀ + s · tstep`. The file holds the datasets `t` of the
`nt` times, `rank` of the `nt` ranks, `discarded` of the `nt` values of `Y.discarded` after each
step, in the element type of `Y` and zero at `t₀`, and `X` of size `(nx, R, nt)`, `S` of size
`(R, R, nt)` and `V` of size `(nv, R, nt)`, zero beyond the rank of each state, with `R` the rank
of `Y` or, for `AugmentedBUG(tol; rmin, rmax)`, `min(rmax, nx, nv)`.

A step that leaves `all(isfinite, Y.S)` false stops the run without an error: nothing is written
for it, its `rank`, `discarded` and factors stay zero, and the file attribute `status` is
`"failed at step <s>"`. A step that leaves a rank `r > R` stops the run the same way, with
`status` set to `"failed at step <s>: rank <r> beyond the <R> stored columns"`, and then throws
an `ArgumentError`. A step that throws sets `status` to `"failed at step <s>: <E>"`, with `E`
the name of the type of the exception, and the exception propagates from `run!`. A run that
completes sets `status` to `"ok"`.
"""
function run!(int::LowRankIntegrator, h5file)
    (; Y, method, field, tstep) = int
    t₀, t₁ = int.tspan
    times = t₀:tstep:t₁
    nt = length(times)
    nx, nv = size(Y)
    _check_rank_bounds(method, size(Y.S, 1))
    _check_run_step(Y, tstep)
    R = _stored_rank(method, Y)
    DT = eltype(Y)
    _check_hdf5_type(eltype(times))
    _check_hdf5_type(DT)

    h5open(h5file, "w") do h5
        h5t = create_dataset(h5, "t", eltype(times), (nt,); chunk = (1,))
        h5r = create_dataset(h5, "rank", Int, (nt,); chunk = (1,))
        h5d = create_dataset(h5, "discarded", DT, (nt,); chunk = (1,))
        h5X = create_dataset(h5, "X", DT, (nx, R, nt); chunk = (nx, R, 1))
        h5S = create_dataset(h5, "S", DT, (R, R, nt); chunk = (R, R, 1))
        h5V = create_dataset(h5, "V", DT, (nv, R, nt); chunk = (nv, R, 1))

        # the factors of Y in the first columns of R, zero beyond
        function store!(n)
            X, S, V = zeros(DT, nx, R), zeros(DT, R, R), zeros(DT, nv, R)
            X[:, axes(Y.X, 2)] .= Y.X
            S[axes(Y.S)...] .= Y.S
            V[:, axes(Y.V, 2)] .= Y.V
            h5t[n], h5r[n] = times[n], size(Y.S, 1)
            # no step of the run made the initial state
            h5d[n] = n == 1 ? zero(DT) : Y.discarded
            h5X[:, :, n], h5S[:, :, n], h5V[:, :, n] = X, S, V
            return nothing
        end

        store!(1)
        status, err = "ok", nothing
        for s in 1:(nt - 1)
            try
                lowrank_step!(Y, method, field, times[s], tstep)
            catch e
                attrs(h5)["status"] = "failed at step $s: $(nameof(typeof(e)))"
                rethrow()
            end
            if !all(isfinite, Y.S)
                status = "failed at step $s"
                break
            end
            r = size(Y.S, 1)
            if r > R
                status = "failed at step $s: rank $r beyond the $R stored columns"
                err = ArgumentError("step $s of the run changes the rank to $r, beyond the \
                    $R columns that run! stores; run! takes a method that keeps the rank, or \
                    AugmentedBUG(tol; rmin, rmax)")
                break
            end
            store!(s + 1)
        end
        attrs(h5)["status"] = status
        isnothing(err) || throw(err)
    end

    return Y
end
