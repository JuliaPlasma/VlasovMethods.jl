# Full-order Schur-reduced coupled implicit-midpoint parity integrator (`ParityMidpoint`)
# on a `GridDistribution` 1D1V Vlasov–Poisson model.

# Half-velocity packing for velocity-even `nx × nv` matrices (`A[:, nv + 1 - j] == A[:, j]`).
function _pack_even_mat(A::AbstractMatrix{T}) where {T}
    nh = cld(size(A, 2), 2)
    return Matrix{T}(view(A, :, 1:nh))
end

function _unpack_even_mat!(A::AbstractMatrix{T}, H::AbstractMatrix{T}) where {T}
    nx, nv = size(A)
    nh = cld(nv, 2)
    for j in 1:nh, i in 1:nx

        val = H[i, j]
        A[i, j] = val
        A[i, nv + 1 - j] = val
    end
    return A
end

function _unpack_even_mat(H::AbstractMatrix{T}, nv::Int) where {T}
    return _unpack_even_mat!(Matrix{T}(undef, size(H, 1), nv), H)
end

@doc raw"""
    ParityMidpoint(model::VlasovPoisson{1, 1, <:GridDistribution}, tspan::Tuple, tstep::Real;
                   background = nothing, tol = 64 * eps(T), max_iterations = 20)

The full-order Schur-reduced coupled implicit-midpoint parity integrator of the grid 1D1V
Vlasov–Poisson model `model` over `tspan` with the step `tstep`, with `T` the element type of
`model.distribution.values`; [`run!`](@ref) advances it.

Splitting the state as ``f = 1 \otimes f_0 + f^+ + f^-`` with an even background ``f_0(v)``,
even ``f^+`` and odd ``f^-`` ([`parity_split`](@ref)), the coupled implicit midpoint equations
with midpoints ``\bar{f}^+ = (f_0^+ + f_1^+)/2`` and ``\bar{f}^- = (f_0^- + f_1^-)/2`` are

```math
f_1^+ - f_0^+ = \tau P(\bar{f}^-, h(F_0 + \bar{f}^+)) , \qquad
f_1^- - f_0^- = \tau P(F_0 + \bar{f}^+, h(F_0 + \bar{f}^+)) .
```

Eliminating ``\bar{f}^- = f_0^- + (\tau / 2) P(F_0 + \bar{f}^+, h(F_0 + \bar{f}^+))`` algebraically
yields a half-size nonlinear system in the even midpoint ``\bar{f}^+`` (solved on its
``n_x \times \lceil n_v / 2 \rceil`` half-velocity entries by GeometricSolvers' `Newton` with
matrix-free `GMRES` and the exact analytic Schur JVP), after which ``f_1^+ = 2\bar{f}^+ - f_0^+``
and ``f_1^- = f_0^- + \tau P(F_0 + \bar{f}^+, h(F_0 + \bar{f}^+))``.

The method is second order, unconditionally ``L^2``-stable (no parity-splitting CFL limit),
``\mathcal{R}``-time-reversible, and conserves total energy ``H``, ``L^2`` Casimir
``\mathcal{C}_2``, total mass and momentum to the solve tolerance `tol`.

Constructor validation matches [`ParitySplitting`](@ref).
"""
struct ParityMidpoint{T, M <: VlasovPoisson, B <: AbstractVecOrMat{T}, W} <: VlasovMethod
    model::M
    tspan::Tuple{T, T}
    tstep::T
    background::B
    initial::Matrix{T}
    tol::T
    max_iterations::Int
    work::W
end

function ParityMidpoint(model::VlasovPoisson{1, 1, <:GridDistribution}, tspan::Tuple,
        tstep::Real; background = nothing,
        tol::Real = 64 * eps(eltype(model.distribution.values)),
        max_iterations::Integer = 20)
    dist = model.distribution
    values = dist.values
    T = eltype(values)
    nx, nv = size(values)

    τ = T(tstep)
    isfinite(τ) && τ > zero(T) || throw(ArgumentError(
        "the step tstep is not finite and positive in the element type $T of the distribution; " *
        "got tstep = $tstep"))
    length(tspan) == 2 && all(t -> t isa Real && isfinite(T(t)), tspan) ||
        throw(ArgumentError(
            "the time span tspan is not two finite times in the element type $T; got $tspan"))
    t₀, t₁ = T(tspan[1]), T(tspan[2])
    t₁ ≥ t₀ || throw(ArgumentError(
        "the time span tspan does not point forward; got tspan = $tspan"))
    GeometricIntegrators.TimeSeries(t₀, t₁, τ)
    tol_T = T(tol)
    isfinite(tol_T) && tol_T ≥ zero(T) || throw(ArgumentError(
        "the tolerance tol is not finite and non-negative in the element type $T; got tol = $tol"))
    0 ≤ max_iterations ≤ typemax(Int32) || throw(ArgumentError(
        "max_iterations is not between 0 and typemax(Int32); got $max_iterations"))

    f0 = _parity_checks(values, dist.v, background, "the parity midpoint integrator",
        "the initial values")
    arakawa = Arakawa(nx, nv, step(dist.x), step(dist.v))
    return ParityMidpoint(model, (t₀, t₁), τ, f0, Matrix{T}(values), tol_T,
        Int(max_iterations), arakawa)
end

# Writes into `y`, of `nx * nv` values, the velocity-even state whose first `cld(nv, 2)` columns
# are the values of `x`, x fastest.
function _unpack_even_vec!(y, x, nx, nv)
    for j in 1:cld(nv, 2), i in 1:nx

        val = x[(j - 1) * nx + i]
        y[(j - 1) * nx + i] = val
        y[(nv - j) * nx + i] = val
    end
    return y
end

# Union-splitting barrier: `GeometricSolvers.init` returns a small `Union` of solver types,
# and merging `NamedTuple`s across that union widens the result to abstract `NamedTuple`.
_with_solver(work, solver) = (; work..., solver)

# The buffers of the step of the grid `ParityMidpoint` `m`: `ρ` and `ϕ` over x, `x_c` over the
# half-velocity unknowns, `solver` for the Schur midpoint solve, and the others over the state.
# `x_c` holds NaN, which no iterate equals, here and again at the start of every
# `_grid_parity_midpoint_step`, because the buffers outlive a step and f⁻ changes between steps;
# the first Jacobian–vector product of a step then fills the cache of the iterate.
function _grid_parity_midpoint_buffers(m::ParityMidpoint{T}) where {T}
    nx, nv = m.work.nx, m.work.nv
    state() = Vector{T}(undef, nx * nv)
    work = (ρ = Vector{T}(undef, nx), ϕ = Vector{T}(undef, nx),
        x_c = fill(T(NaN), nx * cld(nv, 2)), y = state(), g = state(), h = state(),
        q = state(), P = state(), g_c = state(), h_c = state(), m_c = state(), W = state(),
        δϕ = state(), t1 = state(), t2 = state())
    residual!(r, x, p) = _grid_parity_midpoint_residual!(
        r, x, m, p.kinetic, p.F0, p.fp, p.fm, p.τ, work)
    jvp!(Jv, x, w, p) = _grid_parity_midpoint_jvp!(
        Jv, x, w, m, p.kinetic, p.F0, p.fm, p.τ, work)
    method = GeometricSolvers.Newton(;
        linsolve = GeometricSolvers.GMRES(;
            maxiter = 100, restart = 30, forcing = GeometricSolvers.FixedForcing(T(1e-3))),
        jacobian = GeometricSolvers.JVPFunction(jvp!))
    empty_vec = Vector{T}(undef, 0)
    p₀ = (kinetic = empty_vec, F0 = empty_vec, fp = empty_vec, fm = empty_vec, τ = zero(T))
    solver = GeometricSolvers.init(
        GeometricSolvers.NonlinearProblem(residual!), fill(T(NaN), nx * cld(nv, 2)),
        method, p₀)
    return _with_solver(work, solver)
end

# The residual R(x) = 2 (y - f⁺) - τ P(m, h) of the Schur midpoint system on the half-velocity
# unknowns `x`, written into `r`, with y the even state of x, g = F0 + y, h = h(g) and
# m = f⁻ + τ/2 P(g, h). `F0`, `fp` and `fm` are vectors of `nx * nv` values.
function _grid_parity_midpoint_residual!(r, x, m::ParityMidpoint, kinetic, F0, fp, fm, τ,
        buffers = _grid_parity_midpoint_buffers(m))
    (; ρ, ϕ, y, g, h, q, P) = buffers
    a = m.work
    _unpack_even_vec!(y, x, a.nx, a.nv)
    g .= F0 .+ y
    _parity_field!(h, ρ, ϕ, a, m.model.work, g, kinetic)
    _parity_bracket!(q, a, g, h)
    q .= fm .+ (τ / 2) .* q
    _parity_bracket!(P, a, q, h)
    n = length(r)
    r .= 2 .* (view(y, 1:n) .- view(fp, 1:n)) .- τ .* view(P, 1:n)
    return r
end

# The derivative of `_grid_parity_midpoint_residual!` at `x` in the direction `w`, written into
# `Jv`. g, h and m at `x` are cached in `g_c`, `h_c` and `m_c` of `buffers`, keyed on `x_c`.
function _grid_parity_midpoint_jvp!(
        Jv, x, w, m::ParityMidpoint, kinetic, F0, fm, τ,
        buffers = _grid_parity_midpoint_buffers(m))
    (; ρ, ϕ, x_c, y, g_c, h_c, m_c, W, δϕ, t1, t2) = buffers
    a = m.work
    G = m.model.work
    if x != x_c
        x_c .= x
        _unpack_even_vec!(y, x, a.nx, a.nv)
        g_c .= F0 .+ y
        _parity_field!(h_c, ρ, ϕ, a, G, g_c, kinetic)
        _parity_bracket!(m_c, a, g_c, h_c)
        m_c .= fm .+ (τ / 2) .* m_c
    end
    _unpack_even_vec!(W, w, a.nx, a.nv)
    _parity_field!(δϕ, ρ, ϕ, a, G, W)
    _parity_bracket!(t1, a, W, h_c)
    _parity_bracket!(t2, a, g_c, δϕ)
    t1 .= (τ / 2) .* (t1 .+ t2)
    _parity_bracket!(t2, a, m_c, δϕ)
    _parity_bracket!(δϕ, a, t1, h_c)
    n = length(Jv)
    Jv .= 2 .* view(W, 1:n) .- τ .* (view(t2, 1:n) .+ view(δϕ, 1:n))
    return Jv
end

function _grid_parity_midpoint_step(m::ParityMidpoint{T}, kinetic, F0, fp, fm, τ,
        buffers = _grid_parity_midpoint_buffers(m)) where {T}
    nx, nv = size(fp)
    a = m.work
    G = m.model.work
    F0v, fpv, fmv = vec(F0), vec(fp), vec(fm)
    (; ρ, ϕ, x_c, y, g, h, q, solver) = buffers
    fill!(x_c, T(NaN))
    g .= F0v .+ fpv .+ fmv
    scale = norm(g)
    p = (kinetic = kinetic, F0 = F0v, fp = fpv, fm = fmv, τ = T(τ))
    options = GeometricSolvers.Options(T;
        f_abstol = m.tol * scale, f_reltol = 0, x_reltol = 0, rate_test = false,
        max_iterations = m.max_iterations)
    x, status = GeometricSolvers.solve!(solver, vec(_pack_even_mat(fp)), p; options)
    status.code === GeometricSolvers.SUCCESS || error(
        "the Schur midpoint solve of grid ParityMidpoint returned $(status.code), with " *
        "‖F‖ = $(status.fnorm) after $(status.iterations) iterations")

    _unpack_even_vec!(y, x, nx, nv)
    g .= F0v .+ y
    _parity_field!(h, ρ, ϕ, a, G, g, kinetic)
    _parity_bracket!(q, a, g, h)
    fp_new = 2 .* reshape(y, nx, nv) .- fp
    fm_new = fm .+ τ .* reshape(q, nx, nv)
    fp_new .= (fp_new .+ fp_new[:, end:-1:1]) ./ 2
    fm_new .= (fm_new .- fm_new[:, end:-1:1]) ./ 2
    return fp_new, fm_new
end

"""
    run!(method::ParityMidpoint{T, <:VlasovPoisson{1, 1, <:GridDistribution}}, h5file)

Advance the grid parity midpoint integrator `method` over its time span from the copy of the
initial values that it stores, write every state into the HDF5 file `h5file`, copy the final
state into `model.distribution.values`, and return `model.distribution`.

The HDF5 layout (`z` and `t`) and failure guarantees match [`ParitySplitting`](@ref).
"""
function run!(method::ParityMidpoint{T, <:VlasovPoisson{1, 1, <:GridDistribution}},
        h5file) where {T}
    (; model, tspan, tstep, background) = method
    nx, nv = size(method.initial)
    times = GeometricIntegrators.TimeSeries(tspan[1], tspan[2], tstep)
    kinetic = repeat(collect(T, model.distribution.v) .^ 2 ./ 2; inner = nx)
    F0 = repeat(permutedims(background), nx, 1)
    fp, fm = parity_split(method.initial, background)
    state(fp, fm) = vec(parity_merge(background, fp, fm))
    buffers = _grid_parity_midpoint_buffers(method)

    h5 = h5open(h5file, "w")
    try
        h5z = create_dataset(
            h5, "z", T, ((nx * nv, length(times)), (nx * nv, -1)), chunk = (nx * nv, 1))
        h5t = create_dataset(h5, "t", T, ((length(times),), (-1,)), chunk = (1,))
        h5z[:, 1] = state(fp, fm)
        h5t[1] = tspan[1]

        @showprogress 5 for n in 1:(length(times) - 1)
            fp, fm = _grid_parity_midpoint_step(method, kinetic, F0, fp, fm, tstep, buffers)
            h5z[:, n + 1] = state(fp, fm)
            h5t[n + 1] = times[n]
        end
    finally
        close(h5)
    end

    model.distribution.values .= parity_merge(background, fp, fm)
    return model.distribution
end
