@doc raw"""
    parity_split(f::AbstractMatrix, f0::AbstractVector)

The parity parts `(f⁺, f⁻)` of the `nx × nv` grid values `f` about the background `f0`, a vector
over the `nv` velocity nodes, by the reflection ``(R f)_{ij} = f_{i, n_v + 1 - j}``:

```math
f^- = \tfrac{1}{2} (f - R f) , \qquad f^+ = \tfrac{1}{2} (f + R f) - 1 \otimes f_0 .
```

On a velocity grid symmetric about 0, ``R`` maps ``v`` to ``-v``, so ``f^-`` is odd and, for an
even `f0`, ``f^+`` is even. For a floating-point `f`, both parts have its element type.
[`parity_merge`](@ref) inverts the split. An `f0` whose length is not `size(f, 2)` throws a
`DimensionMismatch`.
"""
function parity_split(f::AbstractMatrix, f0::AbstractVector)
    Base.require_one_based_indexing(f, f0)
    length(f0) == size(f, 2) || throw(DimensionMismatch(
        "parity_split takes a background of size(f, 2) = $(size(f, 2)) values; got $(length(f0))"))
    T = eltype(f)
    Rf = f[:, end:-1:1]
    # halved before the sum, so that the sum of two values up to floatmax(T) does not overflow
    fm = f ./ 2 .- Rf ./ 2
    fp = f ./ 2 .+ Rf ./ 2 .- T.(f0)'
    return fp, fm
end

"""
    parity_merge(f0::AbstractVector, fp::AbstractMatrix, fm::AbstractMatrix)

The grid values `1 ⊗ f0 + fp + fm` of the background `f0` and the parity parts `fp` and `fm` of
[`parity_split`](@ref), which this inverts. Parts of two sizes, or an `f0` whose length is not
`size(fp, 2)`, throw a `DimensionMismatch`.
"""
function parity_merge(f0::AbstractVector, fp::AbstractMatrix, fm::AbstractMatrix)
    size(fp) == size(fm) && length(f0) == size(fp, 2) || throw(DimensionMismatch(
        "parity_merge takes two parts of one size and a background of size(fp, 2) values; " *
        "got parts of size $(size(fp)) and $(size(fm)) and $(length(f0)) values"))
    return f0' .+ fp .+ fm
end

@doc raw"""
    ParitySplitting(model::VlasovPoisson{1, 1, <:GridDistribution}, tspan::Tuple, tstep::Real;
                    background = nothing, tol = 4eps(T), max_iterations = 10)

The parity Strang splitting of the grid 1D1V Vlasov–Poisson model `model` over `tspan` with the
step `tstep`, with `T` the element type of `model.distribution.values`; [`run!`](@ref) advances
it. On a velocity grid symmetric about 0, the state is ``f = 1 \otimes f_0 + f^+ + f^-``, with
``f_0`` an even background over ``v``, ``f^+`` even and ``f^-`` odd ([`parity_split`](@ref)). With
``P(f, h)`` the model's bracket term, ``h(g) = G \rho(g) \otimes 1 + 1 \otimes v^2 / 2``,
``\rho(g) = h_v \sum_j g_{\cdot j}``, ``G`` = `model.work` and ``F_0 = 1 \otimes f_0``, the
equations are

```math
\dot{f}^+ = P(f^-, h(F_0 + f^+)) , \qquad \dot{f}^- = P(F_0 + f^+, h(F_0 + f^+)) ,
```

and one step of ``\tau`` is

1. ``f^- \leftarrow f^- + \tfrac{\tau}{2} P(F_0 + f^+, h(F_0 + f^+))``, exact for the ``f^-``
   equation, whose right-hand side does not depend on ``f^-``;
2. ``f^+ \leftarrow y``, the implicit midpoint step of the ``f^+`` equation with ``f^-`` frozen,
   the solution of ``y - f^+ - \tau P(f^-, h(F_0 + (f^+ + y) / 2)) = 0``;
3. the half step of 1 again.

``P(f^-, \cdot)`` with ``f^-`` frozen is skew-gradient for the discrete energy
``H = h_x h_v \sum f v^2 / 2 + (h_x / 2) \rho^\mathsf{T} G \rho``, which depends on the even part
of ``f`` alone, so step 2 keeps ``H`` to the tolerance of its solve, and steps 1 and 3 do not
change it. The splitting is of second order and keeps the mass; it does not keep the ``L^2`` norm.

Step 2 is linear in ``y`` and is solved by GeometricSolvers' `Newton` with the matrix-free `GMRES`,
`FixedForcing(1e-3)`, and a `JVPFunction` of the derivative
``w \mapsto w - \tfrac{\tau}{2} P(f^-, (G \rho(w)) \otimes 1)``, from ``y = f^+``, to the absolute
residual test ``\|F\|_2 \le \mathrm{tol} \, \|F_0 + f^+ + f^-\|_2``, the norm of the state, in at
most `max_iterations` Newton steps; the relative residual and step tests are off. A solve that
does not return `SUCCESS` makes [`run!`](@ref) throw an `ErrorException` that names its status
code, ``\|F\|`` and the iterations.

`background` is ``f_0``, a vector over the `nv` velocity nodes; `nothing` takes the x-mean of the
even part of the initial values,
``f_{0,j} = \frac{1}{n_x} \sum_i (f_{ij} + f_{i, n_v + 1 - j}) / 2``. ``f_0`` is replaced by
``(f_0 + \mathrm{reverse}(f_0)) / 2``. The grid model refuses a matrix. Every step uses ``f_0``
only in the sum ``F_0 + f^+``, which is the even part of the state for any ``f_0``, so the result
does not depend on `background` beyond rounding. The method stores a copy of the initial values,
from which every run starts, and `tspan`, `tstep` and `tol` converted to `T`. It runs on the
periodic velocity closure of the model's bracket term, in `Float32` and `Float64`, and an odd
`nv` is accepted.

The constructor throws

  - an `ArgumentError` when the v-grid is not symmetric,
    ``|v_j + v_{n_v + 1 - j}| > 10 \, \mathrm{eps}(T) \max(|v_1|, |v_{n_v}|)`` for some ``j``;
  - an `ArgumentError` when ``f_0`` is not even,
    ``|f_{0,j} - f_{0, n_v + 1 - j}| > 10 \, \mathrm{eps}(T) \max |f_0|`` for some ``j``;
  - an `ArgumentError` when `background` is a matrix, or neither `nothing` nor a vector;
  - a `DimensionMismatch` when `background` does not hold `nv` values;
  - an `ArgumentError` when the initial values or `background` hold a `NaN` or an `Inf`;
  - an `ArgumentError` when `tstep` is not finite and positive in `T`, when `tspan` is not two
    finite `Real` times in `T` or runs backward, when `tol` is not finite and non-negative in `T`,
    when `max_iterations` is outside `0:typemax(Int32)`, or when any of `tstep`, `tspan` entries,
    `tol` or `max_iterations` is a `Bool`.

The time grid `GeometricIntegrators.TimeSeries(t₀, t₁, τ)` throws an `InexactError` when its
number of steps does not fit an `Int`, as for `tspan = (0, 1)` and `tstep = floatmin(T)`.
"""
struct ParitySplitting{T, M <: VlasovPoisson, B <: AbstractVecOrMat{T}, W} <: VlasovMethod
    model::M
    tspan::Tuple{T, T}
    tstep::T
    background::B
    initial::Matrix{T}
    tol::T
    max_iterations::Int
    work::W
end

# Validate and convert the time-grid and solver arguments shared by the parity and Galerkin
# constructors into the distribution's element type `T`.
function _validate_time_solver_args(
        ::Type{T}, tspan::Tuple, tstep::Real, tol::Real, max_iterations::Integer) where {T}
    τ = T(tstep)
    !(tstep isa Bool) && isfinite(τ) && τ > zero(T) || throw(ArgumentError(
        "the step tstep is not finite and positive in the element type $T of the distribution; " *
        "got tstep = $tstep"))
    length(tspan) == 2 &&
    all(t -> t isa Real && !(t isa Bool) && isfinite(T(t)), tspan) ||
        throw(ArgumentError(
            "the time span tspan is not two finite times in the element type $T; got $tspan"))
    t₀, t₁ = T(tspan[1]), T(tspan[2])
    t₁ ≥ t₀ || throw(ArgumentError(
        "the time span tspan does not point forward; got tspan = $tspan"))
    # Build the time grid at construction so a step count that overflows `Int` throws here.
    GeometricIntegrators.TimeSeries(t₀, t₁, τ)
    tol_T = T(tol)
    !(tol isa Bool) && isfinite(tol_T) && tol_T ≥ zero(T) || throw(ArgumentError(
        "the tolerance tol is not finite and non-negative in the element type $T; got tol = $tol"))
    !(max_iterations isa Bool) && 0 ≤ max_iterations ≤ typemax(Int32) ||
        throw(ArgumentError(
            "max_iterations is not between 0 and typemax(Int32); got $max_iterations"))
    return (t₀, t₁, τ, tol_T, Int(max_iterations))
end

function ParitySplitting(model::VlasovPoisson{1, 1, <:GridDistribution}, tspan::Tuple,
        tstep::Real; background = nothing,
        tol::Real = 4 * eps(eltype(model.distribution.values)),
        max_iterations::Integer = 10)
    dist = model.distribution
    values = dist.values
    T = eltype(values)
    nx, nv = size(values)

    t₀, t₁, τ, tol_T, max_iter = _validate_time_solver_args(
        T, tspan, tstep, tol, max_iterations)

    v = dist.v
    f0 = _parity_checks(values, v, background, "the parity splitting", "the initial values")

    arakawa = Arakawa(nx, nv, step(dist.x), step(v))
    return ParitySplitting(model, (t₀, t₁), τ, f0, Matrix{T}(values), tol_T,
        max_iter, arakawa)
end

# The checks of a parity construction, `subject`, on `values` at the velocity nodes `v`: a
# velocity grid symmetric about 0, finite `values` (named `values_noun` in the message) and a
# finite background that is even in v. Returns the background of `_parity_background`,
# symmetrised.
function _parity_checks(values::AbstractMatrix{T}, v, background, subject,
        values_noun) where {T}
    nv = size(values, 2)
    vmax = max(abs(v[1]), abs(v[nv]))
    all(j -> abs(v[j] + v[nv + 1 - j]) ≤ 10 * eps(T) * vmax, 1:nv) || throw(ArgumentError(
        "$subject needs a velocity grid symmetric about 0; got v from $(v[1]) to $(v[nv])"))

    f0 = _parity_background(values, background)
    all(isfinite, values) && all(isfinite, f0) || throw(ArgumentError(
        "$values_noun and the background of $subject must be finite"))
    f0bound = 10 * eps(T) * maximum(abs, f0)
    all(j -> abs(f0[j] - f0[nv + 1 - j]) ≤ f0bound, 1:nv) ||
        throw(ArgumentError("the background f0 of $subject is not even in v"))
    return f0 ./ 2 .+ reverse(f0) ./ 2
end

# The background `f0` of `ParitySplitting` in the element type of `values`: the x-mean of the
# even part of `values` for `nothing`, the given vector, converted, otherwise. The division by
# `2nx` before the sum keeps the mean of finite values from overflowing in the sum.
function _parity_background(values::AbstractMatrix{T}, ::Nothing) where {T}
    nx = size(values, 1)
    return vec(sum(values ./ (2nx) .+ values[:, end:-1:1] ./ (2nx); dims = 1))
end

function _parity_background(values::AbstractMatrix{T}, f0::AbstractVector) where {T}
    length(f0) == size(values, 2) || throw(DimensionMismatch(
        "the background of the parity splitting takes nv = $(size(values, 2)) values; got " *
        "$(length(f0))"))
    return collect(T, f0)
end

function _parity_background(values, f0::AbstractMatrix)
    throw(ArgumentError(
        "the background f0 of the parity splitting is a function of v alone, a vector of nv " *
        "values; got a $(size(f0, 1)) × $(size(f0, 2)) matrix, and an x-dependent background " *
        "is not stationary"))
end

function _parity_background(values, f0)
    throw(ArgumentError(
        "the background of the parity splitting is nothing or a vector of nv values; got a " *
        "$(typeof(f0))"))
end

# The bracket term `P(g, h) = poisson_apply(Arakawa(nx, nv, hx, hv), g, h) / (hx hv)` of the grid
# model, on states stored as vectors of `nx * nv` values, x fastest.
_parity_bracket(a::Arakawa, g, h) = _parity_bracket!(similar(g), a, g, h)

# The field part `G ρ(g) ⊗ 1` of the Hamiltonian, with `ρ(g) = hv Σⱼ g`, as a vector.
function _parity_field(m::ParitySplitting, g)
    a = m.work
    return _parity_field!(
        similar(g), similar(g, a.nx), similar(g, a.nx), a, m.model.work, g)
end

# The bracket term `_parity_bracket(a, g, h)`, written into `out`, which shares memory with
# neither `g` nor `h`.
function _parity_bracket!(out, a::Arakawa, g, h)
    poisson_apply!(out, a, g, h)
    out ./= a.hx * a.hv
    return out
end

# The field part `G ρ(g) ⊗ 1` of the Hamiltonian, plus the kinetic part `kinetic` where it is
# given, written into `h`; `ρ` and `ϕ` are buffers of `nx` values, and `g` and `h` hold `nx * nv`.
function _parity_field!(h, ρ, ϕ, a::Arakawa, G, g, kinetic = nothing)
    nx, nv = a.nx, a.nv
    fill!(ρ, zero(eltype(ρ)))
    for j in 1:nv, i in 1:nx

        ρ[i] += g[(j - 1) * nx + i]
    end
    ρ .*= a.hv
    mul!(ϕ, G, ρ)
    for j in 1:nv, i in 1:nx

        k = (j - 1) * nx + i
        h[k] = kinetic === nothing ? ϕ[i] : ϕ[i] + kinetic[k]
    end
    return h
end

# Union-splitting barrier: `GeometricSolvers.init` returns a small `Union` of solver types,
# and merging `NamedTuple`s across that union widens the result to abstract `NamedTuple`.
_with_y_solver(work, y, solver) = (; work..., y, solver)

# The buffers of the steps of the grid `ParitySplitting` `m`: `ρ` and `ϕ` over x, `g`, `h`, `P`
# and `y` over the state, and `solver` for the implicit midpoint solve of f⁺.
function _parity_buffers(m::ParitySplitting{T}) where {T}
    nx, nv = m.work.nx, m.work.nv
    work = (
        ρ = Vector{T}(undef, nx), ϕ = Vector{T}(undef, nx), g = Vector{T}(undef, nx * nv),
        h = Vector{T}(undef, nx * nv), P = Vector{T}(undef, nx * nv))
    residual!(r, y, p) = _parity_fplus_residual!(
        r, y, m, p.kinetic, p.F0, p.fp, p.fm, p.τ, work)
    jvp!(Jv, y, w, p) = _parity_fplus_jvp!(Jv, w, m, p.fm, p.τ, work)
    method = GeometricSolvers.Newton(;
        linsolve = GeometricSolvers.GMRES(;
            forcing = GeometricSolvers.FixedForcing(T(1e-3))),
        jacobian = GeometricSolvers.JVPFunction(jvp!))
    empty_vec = Vector{T}(undef, 0)
    p₀ = (kinetic = empty_vec, F0 = empty_vec, fp = empty_vec, fm = empty_vec, τ = zero(T))
    y = Vector{T}(undef, nx * nv)
    solver = GeometricSolvers.init(
        GeometricSolvers.NonlinearProblem(residual!), fill(T(NaN), nx * nv), method, p₀)
    return _with_y_solver(work, y, solver)
end

# the half step of f⁻: f⁻ + τ/2 P(F0 + f⁺, h(F0 + f⁺)), with the kinetic part `kinetic` of h
function _parity_fminus_step(m::ParitySplitting, kinetic, F0, fp, fm, τ,
        buffers = _parity_buffers(m))
    (; ρ, ϕ, g, h, P) = buffers
    g .= F0 .+ fp
    _parity_field!(h, ρ, ϕ, m.work, m.model.work, g, kinetic)
    return fm .+ (τ / 2) .* _parity_bracket!(P, m.work, g, h)
end

# The residual F(y) = y - f⁺ - τ P(f⁻, h(F0 + (f⁺ + y)/2)) of the implicit midpoint step of f⁺
# with f⁻ frozen, written into `r`.
function _parity_fplus_residual!(r, y, m::ParitySplitting, kinetic, F0, fp, fm, τ,
        buffers = _parity_buffers(m))
    (; ρ, ϕ, g, h, P) = buffers
    g .= F0 .+ (fp .+ y) ./ 2
    _parity_field!(h, ρ, ϕ, m.work, m.model.work, g, kinetic)
    r .= y .- fp .- τ .* _parity_bracket!(P, m.work, fm, h)
    return r
end

# The derivative w ↦ w - τ/2 P(f⁻, G ρ(w) ⊗ 1) of the residual, which is affine in y, written
# into `Jv`.
function _parity_fplus_jvp!(Jv, w, m::ParitySplitting, fm, τ, buffers = _parity_buffers(m))
    (; ρ, ϕ, h, P) = buffers
    _parity_field!(h, ρ, ϕ, m.work, m.model.work, w)
    Jv .= w .- (τ / 2) .* _parity_bracket!(P, m.work, fm, h)
    return Jv
end

# The implicit midpoint step of f⁺ with f⁻ frozen: the solution y of
# `_parity_fplus_residual!` = 0.
function _parity_fplus_step(m::ParitySplitting{T}, kinetic, F0, fp, fm, τ,
        buffers = _parity_buffers(m)) where {T}
    buffers.g .= F0 .+ fp .+ fm
    options = GeometricSolvers.Options(
        T; f_abstol = m.tol * norm(buffers.g), f_reltol = 0,
        x_reltol = 0, max_iterations = m.max_iterations)
    p = (kinetic = kinetic, F0 = F0, fp = fp, fm = fm, τ = T(τ))
    buffers.y .= fp
    y, status = GeometricSolvers.solve!(buffers.solver, buffers.y, p; options)
    status.code === GeometricSolvers.SUCCESS || error(
        "the f⁺ solve of the parity splitting returned $(status.code), with ‖F‖ = " *
        "$(status.fnorm) after $(status.iterations) iterations")
    return copy(y)
end

# one step of τ: the half step of f⁻, the implicit midpoint step of f⁺, the half step of f⁻
function _parity_step(m::ParitySplitting{T}, kinetic, F0, fp, fm, τ,
        buffers = _parity_buffers(m)) where {T}
    τ = T(τ)
    fm = _parity_fminus_step(m, kinetic, F0, fp, fm, τ, buffers)
    fp = _parity_fplus_step(m, kinetic, F0, fp, fm, τ, buffers)
    fm = _parity_fminus_step(m, kinetic, F0, fp, fm, τ, buffers)
    return fp, fm
end

function _record_h5_step!(h5z, h5t, times, step_fn::F, s::Int) where {F}
    @nospecialize times
    z = step_fn(s)
    h5z[:, s + 1] = z
    h5t[s + 1] = times[s]
    return z
end

# Write a time-stepping trajectory to `h5file` with datasets `z` (`(n, nt)`, chunk `(n, 1)`)
# and `t` (`(nt,)`, chunk `(1,)`) in element type `T`. Closes `h5file` on return and on throw,
# and returns the final state vector (`z0` when `nt == 1`).
function _run_h5_trajectory!(step_fn::F, h5file, ::Type{T}, tspan::Tuple{T, T}, tstep::T,
        z0::AbstractVector{T}; show_progress::Bool = true) where {F, T}
    times = GeometricIntegrators.TimeSeries(tspan[1], tspan[2], tstep)
    nt = length(times)
    n = length(z0)
    z = z0
    h5 = h5open(h5file, "w")
    try
        h5z = create_dataset(h5, "z", T, ((n, nt), (n, -1)), chunk = (n, 1))
        h5t = create_dataset(h5, "t", T, ((nt,), (-1,)), chunk = (1,))
        h5z[:, 1] = z0
        h5t[1] = tspan[1]
        if show_progress
            @showprogress 5 for s in 1:(nt - 1)
                z = _record_h5_step!(h5z, h5t, times, step_fn, s)
            end
        else
            for s in 1:(nt - 1)
                z = _record_h5_step!(h5z, h5t, times, step_fn, s)
            end
        end
    finally
        close(h5)
    end
    return z
end

"""
    run!(method::ParitySplitting{T, <:VlasovPoisson{1, 1, <:GridDistribution}}, h5file)

Advance the parity splitting `method` over its time span from the copy of the initial values
that it stores, write every state into the HDF5 file `h5file`, copy the final state into the
model's distribution, and return that distribution.

The time grid is `GeometricIntegrators.TimeSeries(t₀, t₁, τ)`, the grid of
`run!(::GeometricIntegrator, h5file)`: one time per state, the initial one included, ending at the
last whole step at or below `t₁`. The file holds the dataset `z` of the size `(nx * nv, ntime)`,
one column `vec(parity_merge(f0, f⁺, f⁻))` per state, and the dataset `t` of the `ntime` times,
both in the element type of the distribution. The file is created, or overwritten, and closed on
return, also when a step throws; the distribution is then left as it was. A progress bar is
shown for a run of more than five seconds.
"""
function run!(method::ParitySplitting{T, <:VlasovPoisson{1, 1, <:GridDistribution}},
        h5file) where {T}
    (; model, tspan, tstep, background) = method
    nx, nv = size(method.initial)
    kinetic = repeat(collect(model.distribution.v) .^ 2 ./ 2; inner = nx)
    F0 = repeat(background; inner = nx)
    fp0, fm0 = parity_split(method.initial, background)
    fp_ref, fm_ref = Ref(vec(fp0)), Ref(vec(fm0))
    # the state of the parts `fp` and `fm`, as a vector of `nx * nv` values
    state(fp, fm) = vec(parity_merge(background, reshape(fp, nx, nv), reshape(fm, nx, nv)))
    buffers = _parity_buffers(method)
    z0 = state(fp_ref[], fm_ref[])

    z_final = _run_h5_trajectory!(h5file, T, tspan, tstep, z0; show_progress = true) do _
        fp_ref[], fm_ref[] = _parity_step(
            method, kinetic, F0, fp_ref[], fm_ref[], tstep, buffers)
        return state(fp_ref[], fm_ref[])
    end

    model.distribution.values .= reshape(z_final, nx, nv)
    return model.distribution
end

# Largest real or imaginary component magnitude of a scalar, avoiding `hypot` overflow on
# finite `Complex` values near `floatmax`.
_parity_max_component(x::Real) = abs(x)
_parity_max_component(x::Complex) = max(abs(real(x)), abs(imag(x)))

# Round-off floor `4 * eps(T) * norm(A)`, scaling by a power of two when `A` is finite and
# `norm(A)` overflows so that the floor stays finite.
function _parity_roundoff_floor(::Type{T}, A) where {T}
    n = norm(A)
    isfinite(n) && return 4 * eps(T) * n
    all(isfinite, A) || return n
    s = ldexp(one(T), exponent(maximum(_parity_max_component, A)))
    return (4 * eps(T) * s) * norm(A ./ s)
end

# Two-array round-off floor `4 * eps(T) * norm(A .+ B)`, scaling both arrays by a power of two
# before adding when finite `A` and `B` overflow `A .+ B` or `norm(A .+ B)`.
function _parity_roundoff_floor(::Type{T}, A, B) where {T}
    S = A .+ B
    n = norm(S)
    isfinite(n) && return 4 * eps(T) * n
    all(isfinite, A) && all(isfinite, B) || return n
    m = max(maximum(_parity_max_component, A), maximum(_parity_max_component, B))
    s = ldexp(one(T), exponent(m))
    return (4 * eps(T) * s) * norm(A ./ s .+ B ./ s)
end

# Residual check for a finite candidate iterate `y` and its finite successor `ynext` from `y₀`.
# Returns `(r, ratio, converged)`. When `norm(ynext .- y)` overflows on finite iterates, reports
# `converged = false` so the caller throws. When `norm(y .- y₀)` overflows while `r` is finite,
# scales the increment by a power of two without dividing `r` or `abs_floor` by `s` so neither
# `tol * Inf` nor underflow of `r / s` accepts an unconverged iterate.
function _parity_midpoint_check(y, ynext, y₀, tol, abs_floor)
    T = real(eltype(y₀))
    r = norm(ynext .- y)
    isfinite(r) || return r, T(Inf), false
    increment = norm(y .- y₀)
    if isfinite(increment)
        return r, r / increment, r ≤ tol * increment + abs_floor
    end
    m = max(maximum(_parity_max_component, y), maximum(_parity_max_component, y₀))
    isfinite(m) || return r, r / increment, false
    s = ldexp(one(T), exponent(m))
    inc_s = norm(y ./ s .- y₀ ./ s)
    return r, (r / s) / inc_s, (r - abs_floor) ≤ (tol * s) * inc_s
end

# Shared implicit-midpoint fixed-point iteration `y = y₀ + τ R((y₀ + y)/2)` for full-order spline
# `ParitySplitting` and `LowRankParitySplitting`. Iterates `y_{k+1} = y₀ + τ R((y₀ + y_k)/2)` from
# `y₁ = y₀ + τ R(y₀)` up to `max_iterations` updates.
#
# Any non-finite iterate (`!all(isfinite, ynext)`) is returned immediately without throwing, so
# low-rank truncation reports `status = false`; the full-order spline step throws on it. When all
# iterates are finite and the residual norm `r = norm(ynext .- y)` overflows (`!isfinite(r)`), or
# `max_iterations` updates do not meet `r ≤ tol * ‖y - y₀‖ + abs_floor`, an `ErrorException` is
# thrown naming `subject`, `max_iterations`, and `‖r‖/‖y − origin_label‖`.
#
# Two iterations solve the step exactly where the derivative `J` of the map has `J² = 0` (a field
# linear in the density alone, `f⁻` frozen in the `f⁺` substep, and a vanishing boundary term
# `[f⁻]` at `±V` of the density rate), so `LowRankParitySplitting` on a grid state returns `y₂`
# after three evaluations of `R`. On the clamped spline basis the density rate depends on the
# potential through `f⁻(±V)`, so the iteration takes more steps where `f⁻(±V)` is not small.
function _parity_midpoint(R, y₀, τ; tol, max_iterations, abs_floor, subject,
        origin_label = "y₀")
    max_iterations ≥ 0 || throw(ArgumentError(
        "_parity_midpoint requires max_iterations ≥ 0, got $(max_iterations)"))
    T = real(eltype(y₀))
    τ_T = oftype(zero(T), τ)
    tol_T = oftype(zero(T), tol)
    floor_T = oftype(zero(T), abs_floor)
    r₀ = R(y₀)
    y1 = y₀ .+ τ_T .* r₀
    all(isfinite, y1) || return y1
    if max_iterations == 0
        r0 = norm(τ_T .* r₀)
        isfinite(r0) && r0 ≤ floor_T && return copy(y₀)
        throw(ErrorException(
            "$subject did not converge in 0 iterations: ‖r‖/‖y − $(origin_label)‖ = Inf"))
    end
    # the midpoint and the two iterates in three arrays of this call, reused by every iteration;
    # `R` reads the midpoint before it returns, and its result is read at once
    mid = similar(y1)
    y = y₀ .+ τ_T .* R(mid .= y₀ ./ 2 .+ y1 ./ 2)
    all(isfinite, y) || return y
    if max_iterations == 1
        _, ratio, converged = _parity_midpoint_check(y1, y, y₀, tol_T, floor_T)
        converged && return y1
        throw(ErrorException(
            "$subject did not converge in 1 iterations: ‖r‖/‖y − $(origin_label)‖ = $ratio"))
    end
    ratio = T(NaN)
    ynext = similar(y)
    for _ in 2:max_iterations
        ynext .= y₀ .+ τ_T .* R(mid .= y₀ ./ 2 .+ y ./ 2)
        all(isfinite, ynext) || return ynext
        r, ratio, converged = _parity_midpoint_check(y, ynext, y₀, tol_T, floor_T)
        converged && return y
        isfinite(r) || break
        y, ynext = ynext, y
    end
    throw(ErrorException(
        "$subject did not converge in $max_iterations iterations: " *
        "‖r‖/‖y − $(origin_label)‖ = $ratio"))
end
