@doc raw"""
    parity_split(f::AbstractMatrix, f0::AbstractMatrix)

The parity parts `(f⁺, f⁻)` of the `nx × nv` matrix `f` about the `nx × nv` background `f0` by
the velocity reflection ``(R_v f)_{ij} = f_{i, n_v + 1 - j}``:

```math
f^- = \tfrac{1}{2} (f - R_v f) , \qquad f^+ = \tfrac{1}{2} (f + R_v f) - f_0 .
```

For a floating-point `f`, both parts have `eltype(f)`, and the halving precedes the sum so pairs
up to `floatmax(T)` do not overflow. [`parity_merge`](@ref) inverts the split. Throws a
`DimensionMismatch` unless `size(f0) == size(f)`.
"""
function parity_split(f::AbstractMatrix, f0::AbstractMatrix)
    Base.require_one_based_indexing(f, f0)
    size(f0) == size(f) || throw(DimensionMismatch(
        "parity_split takes a matrix background of size(f) = $(size(f)); got $(size(f0))"))
    T = eltype(f)
    Rf = f[:, end:-1:1]
    # halved before the sum, so that the sum of two values up to floatmax(T) does not overflow
    fm = f ./ 2 .- Rf ./ 2
    fp = f ./ 2 .+ Rf ./ 2 .- T.(f0)
    return fp, fm
end

"""
    parity_merge(f0::AbstractMatrix, fp::AbstractMatrix, fm::AbstractMatrix)

The merged matrix `f0 + fp + fm` of the matrix background `f0` and the parity parts `fp` and `fm`
of [`parity_split`](@ref), which this inverts. Throws a `DimensionMismatch` unless `f0`, `fp` and
`fm` have one size.
"""
function parity_merge(f0::AbstractMatrix, fp::AbstractMatrix, fm::AbstractMatrix)
    Base.require_one_based_indexing(f0, fp, fm)
    size(fp) == size(fm) == size(f0) || throw(DimensionMismatch(
        "parity_merge takes a matrix background and two parts of one size; " *
        "got background of size $(size(f0)) and parts of size $(size(fp)) and $(size(fm))"))
    return f0 .+ fp .+ fm
end

@doc raw"""
    ParitySplitting(model::VlasovPoisson{1, 1, <:TensorSplineDistribution{T}}, tspan::Tuple,
                    tstep::Real; background = nothing, stage2_solver::Symbol = :fixedpoint,
                    tol::Real = stage2_solver === :fixedpoint ? 4096 * eps(T) : 64 * eps(T),
                    max_iterations::Integer = 10)

The full-order parity Strang splitting of the spline 1D1V Vlasov–Poisson model `model` over
`tspan` with the step `tstep`, with `T` the element type of `model.distribution`;
[`run!`](@ref) advances it. On a clamped `Free()` `BSplineBasis` over a uniform symmetric velocity
mesh ``[-V, V]``, velocity reflection ``R_v`` reverses the velocity coefficient index,
``(R_v A)_{ij} = A_{i, n_v + 1 - j}``, and grades the cyclically averaged spline bracket ``\bar{T}``:
``F_h(\text{even})`` is odd and ``F_h(\text{odd})`` is even whenever ``h = \phi(x) + (v^2 - s)/2``
is even, under either [`UnshiftedKineticEnergy`](@ref) (``s = 0``) or
[`ShiftedKineticEnergy`](@ref) (``s = V^2``).

Splitting the coefficient matrix as ``A = F_0 + f^+ + f^-`` with an ``R_v``-even background
``F_0`` (either ``1 \otimes f_0(v)`` or an ``x``-dependent ``R_v``-even matrix ``f_0(x, v)``),
even ``f^+`` and odd ``f^-`` ([`parity_split`](@ref)), one step of ``\tau`` is

1. ``f^- \leftarrow f^- + \tfrac{\tau}{2} F_{h(F_0 + f^+)}(F_0 + f^+)``, exact with ``f^+`` frozen;
2. ``f^+ \leftarrow y``, the implicit midpoint step of ``f^+`` with ``f^-`` frozen, solving
   ``y - f^+ - \tau F_{h(F_0 + (f^+ + y) / 2)}(f^-) = 0``;
3. the half step of 1 again at the updated ``f^+``.

Stage 2 is linear in ``y`` and skew-gradient for the quadratic energy [`_spline_energy`](@ref)
(``H`` unshifted, ``\tilde{H}`` shifted), which depends on ``F_0 + f^+`` alone, so each step
conserves the model's quadratic energy to the Stage 2 solve tolerance by construction, with no
projection. The splitting is of second order and time-reversible.

The composed splitting step (with explicit ``f^-`` half steps) is stable only while
``\tau \le 2/\rho``, with ``\rho`` the largest frequency of the field ``F_h`` at a fixed Hamiltonian
``h``, which grows with the mesh. Above the limit ``f^-`` can grow. Where a half step of ``f^-``
leaves the ``L^2`` norm of the state above 1.01 times that of the initial state, `run!` estimates
``\rho`` from below by a power iteration, and it throws an `ErrorException` that names the growth,
`tstep` and ``2/\rho`` where ``\tau > 2/\rho`` for the estimate. The growth alone is no error,
because a stable step also moves the norm. A run above the limit that shows no such growth is not
reported, and far above the limit the Stage 2 solve can fail before the growth shows.

`stage2_solver` selects the Stage 2 linear solver:

  - `:fixedpoint` (the default): iterated midpoint fixed-point iteration with at most
    `max_iterations` updates to ``\|y_{k+1} - y_k\|_2 \le \mathrm{tol}\, \|y_k - f^+\|_2 +
    4\,\mathrm{eps}(T)\, \|F_0 + f^+\|_2`` (`tol = 4096 * eps(T)` by default), throwing an
    `ErrorException` on a non-finite iterate, on finite non-convergence and on difference
    overflow;
  - `:gmres`: GeometricSolvers' `Newton` with matrix-free `GMRES` (`maxiter = 100`,
    `FixedForcing(1e-3)`) and the exact affine `JVPFunction`
    ``w \mapsto w - \tfrac{\tau}{2} F_{\phi(w)}(f^-)`` to the absolute residual test
    ``\|F\|_2 \le \mathrm{tol}\, \|F_0 + f^+ + f^-\|_2`` (`tol = 64 * eps(T)` by default, relative
    residual and step tests off), throwing an `ErrorException` naming the status code, ``\|F\|``
    and iterations unless `SUCCESS` is returned.

`background` is `nothing` (the x-mean of the even part of the initial coefficients), a velocity
vector of length `nv`, or an `nx × nv` ``R_v``-even matrix, converted to `T` and symmetrised on
store. Every stage uses the background only in the sum ``F_0 + f^+``, which is the even part of
the coefficients for any ``F_0``, so the result does not depend on `background` beyond rounding.
The method holds a copy of the initial coefficients, from which every [`run!`](@ref) starts.

The constructor throws

  - an `ArgumentError` unless `stage2_solver` is `:fixedpoint` or `:gmres`;
  - an `ArgumentError` unless the bracket of `model` is the [`CyclicBracket`](@ref);
  - an `ArgumentError` unless the velocity basis is a clamped `Free()` `BSplineBasis` on a
    `UniformMesh` over a symmetric interval ``[-V, V]``;
  - an `ArgumentError` when the initial coefficients or the converted `background` hold a non-finite
    entry, or when `background` is not even in `v` within ``10\,\mathrm{eps}(T)\max|f_0|``;
  - a `DimensionMismatch` when a vector `background` does not have length `nv` or a matrix
    `background` does not have size `(nx, nv)`;
  - an `ArgumentError` when `background` is neither `nothing`, a vector nor a matrix;
  - an `ArgumentError` when `tstep` is not finite and positive in `T`, when `tspan` is not two
    finite `Real` times in `T` or runs backward, when `tol` is not finite and non-negative in `T`,
    when `max_iterations` is outside `0:typemax(Int32)`, or when any of `tstep`, `tspan` entries,
    `tol` or `max_iterations` is a `Bool`;
  - an `InexactError` when `GeometricIntegrators.TimeSeries(t₀, t₁, τ)` overflows `Int`.
"""
function ParitySplitting(model::VlasovPoisson{1, 1, <:TensorSplineDistribution{T}},
        tspan::Tuple, tstep::Real; background = nothing, stage2_solver::Symbol = :fixedpoint,
        tol::Real = stage2_solver === :fixedpoint ? 4096 * eps(T) : 64 * eps(T),
        max_iterations::Integer = 10) where {T}
    stage2_solver === :fixedpoint || stage2_solver === :gmres ||
        throw(ArgumentError(
            "stage2_solver of ParitySplitting must be :fixedpoint or :gmres; got " *
            "$(repr(stage2_solver))"))

    _require_cyclic_bracket(model, "ParitySplitting")
    dist = model.distribution
    A = dist.coefficients

    t₀, t₁, τ, tol_T, max_iter = _validate_time_solver_args(
        T, tspan, tstep, tol, max_iterations)

    vbasis = dist.vbasis
    vbasis isa BSplineBasis || throw(ArgumentError(
        "spline ParitySplitting needs the clamped Free() velocity basis, a BSplineBasis; " *
        "got a $(nameof(typeof(vbasis)))"))
    a, b = leftendpoint(domain(vbasis)), rightendpoint(domain(vbasis))
    SimpleSplines.mesh(vbasis) isa UniformMesh && a == -b || throw(ArgumentError(
        "spline ParitySplitting needs a uniform velocity mesh on a symmetric interval [-V, V]; " *
        "got a $(nameof(typeof(SimpleSplines.mesh(vbasis)))) on $a .. $b"))

    f0 = _spline_parity_background(A, background)
    solver = stage2_solver === :fixedpoint ? _SplineParityFixedPoint() :
             _SplineParityGMRES()
    return ParitySplitting(
        model, (t₀, t₁), τ, f0, Matrix{T}(A), tol_T, max_iter, solver)
end

# The Stage 2 solvers of spline `ParitySplitting`, held in its `work` field and selected by
# `stage2_solver`: iterated midpoint fixed-point iteration (`:fixedpoint`) and Newton–GMRES
# (`:gmres`).
struct _SplineParityFixedPoint end
struct _SplineParityGMRES end

# The guard of the spline parity methods, whose field is that of `CyclicBracket`.
function _require_cyclic_bracket(model, name)
    model.bracket isa CyclicBracket || throw(ArgumentError(
        "spline $name steps the CyclicBracket; got a model with the " *
        "$(nameof(typeof(model.bracket))), which GalerkinMidpoint steps"))
    return nothing
end

# Validate finiteness of the initial coefficients `A` and of the converted `background` (`nothing`,
# a velocity vector of length `nv`, or an `nx × nv` v-even matrix), check v-evenness, and return
# the symmetrised background in `T`.
function _spline_parity_background(A::AbstractMatrix{T}, ::Nothing) where {T}
    all(isfinite, A) || throw(ArgumentError(
        "the initial coefficients and the background of spline ParitySplitting must be finite"))
    f0 = _parity_background(A, nothing)
    return f0 ./ 2 .+ reverse(f0) ./ 2
end

function _spline_parity_background(A::AbstractMatrix{T}, background::AbstractVector) where {T}
    Base.require_one_based_indexing(background)
    nv = size(A, 2)
    length(background) == nv || throw(DimensionMismatch(
        "the background of spline ParitySplitting takes nv = $nv values; " *
        "got $(length(background))"))
    f0 = collect(T, background)
    all(isfinite, A) && all(isfinite, f0) || throw(ArgumentError(
        "the initial coefficients and the background of spline ParitySplitting must be finite"))
    f0bound = 10 * eps(T) * maximum(abs, f0)
    all(j -> abs(f0[j] - f0[nv + 1 - j]) ≤ f0bound, 1:nv) ||
        throw(ArgumentError("the background f0 of spline ParitySplitting is not even in v"))
    return f0 ./ 2 .+ reverse(f0) ./ 2
end

function _spline_parity_background(A::AbstractMatrix{T}, background::AbstractMatrix) where {T}
    Base.require_one_based_indexing(background)
    nx, nv = size(A)
    size(background) == (nx, nv) || throw(DimensionMismatch(
        "the matrix background of spline ParitySplitting takes size $(size(A)); " *
        "got $(size(background))"))
    f0 = Matrix{T}(background)
    all(isfinite, A) && all(isfinite, f0) || throw(ArgumentError(
        "the initial coefficients and the background of spline ParitySplitting must be finite"))
    f0bound = 10 * eps(T) * maximum(abs, f0)
    all(j -> all(i -> abs(f0[i, j] - f0[i, nv + 1 - j]) ≤ f0bound, 1:nx), 1:nv) ||
        throw(ArgumentError("the background f0 of spline ParitySplitting is not even in v"))
    return f0 ./ 2 .+ f0[:, end:-1:1] ./ 2
end

function _spline_parity_background(A, background)
    throw(ArgumentError(
        "the background of spline ParitySplitting must be nothing, a vector of nv values, " *
        "or an nx × nv matrix; got $(typeof(background))"))
end

# The bracket field Mx⁻¹ T̄(Φ, h, A) Mv⁻¹ of the spline model for Hamiltonian values `hg`.
function _spline_parity_field(model, hg, A)
    dist = model.distribution
    r = _averaged_bracket(dist, model.work, hg, A)
    return _tensor_mass_solve(dist.xquadrature, dist.vquadrature, r)
end

# Stage 1 / Stage 3 explicit half step of f⁻: f⁻ + (τ/2) F_{h(F0 + f⁺)}(F0 + f⁺).
function _spline_parity_fminus_step(m::ParitySplitting, F0, fp, fm, τ)
    model = m.model
    dist = model.distribution
    shift = _kinetic_shift(dist.vbasis, model.energy_gauge)
    g = F0 .+ fp
    hg = _hamiltonian_values(dist, _spline_potential(model, g), true, shift)
    return fm .+ (τ / 2) .* _spline_parity_field(model, hg, g)
end

# Stage 2 midpoint residual F(y) = y - f⁺ - τ F_{h(F0 + (f⁺ + y)/2)}(f⁻), written into `r`.
function _spline_parity_fplus_residual!(r, y, m::ParitySplitting, F0, fp, fm, τ)
    model = m.model
    dist = model.distribution
    shift = _kinetic_shift(dist.vbasis, model.energy_gauge)
    ym = reshape(y, size(fp))
    gmid = F0 .+ (fp .+ ym) ./ 2
    hgmid = _hamiltonian_values(dist, _spline_potential(model, gmid), true, shift)
    r .= y .- vec(fp) .- τ .* vec(_spline_parity_field(model, hgmid, fm))
    return r
end

# Exact affine JVP w ↦ w - (τ/2) F_{φ(w)}(f⁻) of `_spline_parity_fplus_residual!`, written into `Jv`.
# `kinetic = false` drops the y-independent kinetic-energy term (v² - shift)/2.
function _spline_parity_fplus_jvp!(Jv, w, m::ParitySplitting, fm, τ)
    model = m.model
    dist = model.distribution
    W = reshape(w, size(fm))
    hW = _hamiltonian_values(dist, _spline_potential(model, W), false)
    Jv .= w .- (τ / 2) .* vec(_spline_parity_field(model, hW, fm))
    return Jv
end

# Stage 2 implicit midpoint step of f⁺ with f⁻ frozen, by iterated fixed-point.
function _spline_parity_fplus_step(
        m::ParitySplitting{T, <:Any, <:Any, _SplineParityFixedPoint},
        F0, fp, fm, τ) where {T}
    model = m.model
    dist = model.distribution
    shift = _kinetic_shift(dist.vbasis, model.energy_gauge)
    R(y) = _spline_parity_field(model,
        _hamiltonian_values(dist, _spline_potential(model, F0 .+ y), true, shift), fm)
    y = _parity_midpoint(R, fp, τ;
        tol = m.tol, max_iterations = m.max_iterations,
        abs_floor = _parity_roundoff_floor(T, F0, fp),
        subject = "the f⁺ midpoint solve of spline ParitySplitting",
        origin_label = "f⁺")
    # The full-order step has no status to report, so a non-finite iterate throws, and `run!`
    # leaves the coefficients unchanged.
    all(isfinite, y) || error(
        "the f⁺ midpoint solve of spline ParitySplitting reached a non-finite iterate")
    return y
end

# Stage 2 implicit midpoint step of f⁺ with f⁻ frozen, by Newton–GMRES.
function _spline_parity_fplus_step(
        m::ParitySplitting{T, <:Any, <:Any, _SplineParityGMRES}, F0, fp, fm, τ) where {T}
    residual!(r, y, p) = _spline_parity_fplus_residual!(r, y, m, F0, fp, fm, τ)
    jvp!(Jv, y, w, p) = _spline_parity_fplus_jvp!(Jv, w, m, fm, τ)
    method = GeometricSolvers.Newton(;
        linsolve = GeometricSolvers.GMRES(;
            maxiter = 100, forcing = GeometricSolvers.FixedForcing(T(1e-3))),
        jacobian = GeometricSolvers.JVPFunction(jvp!))
    options = GeometricSolvers.Options(T; f_abstol = m.tol * norm(F0 .+ fp .+ fm),
        f_reltol = 0, x_reltol = 0, max_iterations = m.max_iterations)
    y, status = GeometricSolvers.solve(
        GeometricSolvers.NonlinearProblem(residual!), copy(vec(fp)), method; options)
    status.code === GeometricSolvers.SUCCESS || error(
        "the f⁺ solve of the spline parity splitting returned $(status.code), with " *
        "‖F‖ = $(status.fnorm) after $(status.iterations) iterations")
    return reshape(y, size(fp))
end

# The L² norm of the spline of the coefficients A. The quadratic form takes A / ‖A‖, so it neither
# overflows nor underflows with the scale of A; for A = 0 the norm is NaN.
function _spline_l2_norm(dist, A)
    Mx, Mv = mass_matrix(dist.xquadrature), mass_matrix(dist.vquadrature)
    s = norm(A)
    C = A ./ s
    return s * sqrt(dot(C, Mx * C * Mv))
end

# An estimate from below of the largest frequency ρ of the bracket field A ↦ F_h(A) at the
# Hamiltonian of the even part `g`, by 20 power steps. The field is skew in the L² inner product,
# so ‖F_h(A)‖/‖A‖ ≤ ρ in the L² norm for every A. The start is rough in both directions, because
# the mode of ρ is, and a smooth start holds little of it.
function _spline_parity_frequency(model, g::AbstractMatrix{T}) where {T}
    dist = model.distribution
    shift = _kinetic_shift(dist.vbasis, model.energy_gauge)
    hg = _hamiltonian_values(dist, _spline_potential(model, g), true, shift)
    A = T[(-1)^(i + j) * (i + j) for i in axes(g, 1), j in axes(g, 2)]
    ρ = zero(T)
    for _ in 1:20
        A = _spline_parity_field(model, hg, A ./ _spline_l2_norm(dist, A))
        ρ = _spline_l2_norm(dist, A)
    end
    return ρ
end

# Throw where a half step of f⁻ leaves the L² norm of the state above 1.01 times that of the
# initial state and the step τ is above the stability limit 2/ρ. Growth alone does not decide: a
# stable step also moves the norm. A growth that is not finite, that of the zero state or of a
# state that overflows, throws nothing: an overflow is left to the Stage 2 solve.
function _check_spline_parity_growth(m::ParitySplitting{T}, F0, fp, fm, τ,
        initial_l2 = _spline_l2_norm(m.model.distribution, m.initial)) where {T}
    dist = m.model.distribution
    growth = _spline_l2_norm(dist, F0 .+ fp .+ fm) / initial_l2
    T(1.01) < growth < T(Inf) || return nothing
    ρ = _spline_parity_frequency(m.model, F0 .+ fp)
    τ * ρ > 2 && error(
        "the spline ParitySplitting is unstable at this step: a half step of f⁻ took the L² " *
        "norm of the state to $growth times that of the initial state, and " *
        "tstep = $τ is above the stability limit 2/ρ ≈ $(2 / ρ), with ρ the largest " *
        "frequency of the field; take a smaller tstep")
    return nothing
end

# One Strang step of τ: half step of f⁻, implicit midpoint step of f⁺, half step of f⁻. Each half
# step of f⁻ is checked for the growth of an unstable step.
function _spline_parity_step(m::ParitySplitting, F0, fp, fm, τ,
        initial_l2 = _spline_l2_norm(m.model.distribution, m.initial))
    fm = _spline_parity_fminus_step(m, F0, fp, fm, τ)
    _check_spline_parity_growth(m, F0, fp, fm, τ, initial_l2)
    fp = _spline_parity_fplus_step(m, F0, fp, fm, τ)
    fm = _spline_parity_fminus_step(m, F0, fp, fm, τ)
    _check_spline_parity_growth(m, F0, fp, fm, τ, initial_l2)
    return fp, fm
end

"""
    run!(method::ParitySplitting{T, <:VlasovPoisson{1, 1, <:TensorSplineDistribution}}, h5file)

Advance the spline parity splitting `method` over its time span from the copy of the initial
coefficients that it stores, write every state into the HDF5 file `h5file`, update
`model.distribution.coefficients` with the final state, and return `model.distribution`.

The time grid is `GeometricIntegrators.TimeSeries(t₀, t₁, τ)`. The file holds the dataset `z` of
size `(nx * nv, length(times))`, one column `vec(parity_merge(background, f⁺, f⁻))` per state,
and the dataset `t` of length `length(times)`, both in the element type `T` of the distribution.
The file is created or overwritten and closed on return, also when a step throws; on failure,
`model.distribution.coefficients` is left unchanged. A progress bar is shown for runs longer than
five seconds.
"""
function run!(
        method::ParitySplitting{T, <:VlasovPoisson{1, 1, <:TensorSplineDistribution}},
        h5file) where {T}
    (; model, tspan, tstep, background) = method
    nx, nv = size(method.initial)
    F0 = background isa AbstractVector ? repeat(permutedims(background), nx, 1) : background
    fp0, fm0 = parity_split(method.initial, background)
    fp_ref, fm_ref = Ref(fp0), Ref(fm0)
    state(fp, fm) = vec(parity_merge(background, fp, fm))
    initial_l2 = _spline_l2_norm(model.distribution, method.initial)
    z0 = state(fp_ref[], fm_ref[])

    z_final = _run_h5_trajectory!(h5file, T, tspan, tstep, z0; show_progress = true) do _
        fp_ref[], fm_ref[] = _spline_parity_step(
            method, F0, fp_ref[], fm_ref[], tstep, initial_l2)
        return state(fp_ref[], fm_ref[])
    end

    model.distribution.coefficients .= reshape(z_final, nx, nv)
    return model.distribution
end
