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

function _grid_parity_midpoint_phi(m::ParityMidpoint, g_mat::AbstractMatrix)
    a = m.work
    ρ = a.hv .* vec(sum(g_mat; dims = 2))
    return repeat(m.model.work * ρ, a.nv)
end

function _grid_parity_midpoint_field(m::ParityMidpoint, a_mat::AbstractMatrix, h_vec::AbstractVector)
    return reshape(_parity_bracket(m.work, vec(a_mat), h_vec), m.work.nx, m.work.nv)
end

function _grid_parity_midpoint_step(m::ParityMidpoint{T}, kinetic, F0, fp, fm, τ) where {T}
    nx, nv = size(fp)
    nh = cld(nv, 2)
    scale = max(norm(F0 .+ fp .+ fm), one(T))

    x_cache = fill(T(NaN), nx * nh)
    y_buf = similar(fp)
    W_buf = similar(fp)
    g_cache = similar(fp)
    h_cache = Vector{T}(undef, nx * nv)
    m_cache = similar(fm)

    function residual!(r, x, p)
        _unpack_even_mat!(y_buf, reshape(x, nx, nh))
        g = F0 .+ y_buf
        h = _grid_parity_midpoint_phi(m, g) .+ kinetic
        q = _grid_parity_midpoint_field(m, g, h)
        mm = fm .+ (τ / 2) .* q
        R = 2 .* (y_buf .- fp) .- τ .* _grid_parity_midpoint_field(m, mm, h)
        r .= vec(view(R, :, 1:nh))
        return r
    end

    function jvp!(Jv, x, w, p)
        if x != x_cache
            x_cache .= x
            _unpack_even_mat!(y_buf, reshape(x, nx, nh))
            g_cache .= F0 .+ y_buf
            h_cache .= _grid_parity_midpoint_phi(m, g_cache) .+ kinetic
            q = _grid_parity_midpoint_field(m, g_cache, h_cache)
            m_cache .= fm .+ (τ / 2) .* q
        end
        _unpack_even_mat!(W_buf, reshape(w, nx, nh))
        δϕ = _grid_parity_midpoint_phi(m, W_buf)
        δq = _grid_parity_midpoint_field(m, W_buf, h_cache) .+
             _grid_parity_midpoint_field(m, g_cache, δϕ)
        δm = (τ / 2) .* δq
        JR = 2 .* W_buf .-
             τ .* (_grid_parity_midpoint_field(m, m_cache, δϕ) .+
              _grid_parity_midpoint_field(m, δm, h_cache))
        Jv .= vec(view(JR, :, 1:nh))
        return Jv
    end

    solver = GeometricSolvers.Newton(;
        linsolve = GeometricSolvers.GMRES(;
            maxiter = 100, restart = 30, forcing = GeometricSolvers.FixedForcing(1e-3)),
        jacobian = GeometricSolvers.JVPFunction(jvp!))
    options = GeometricSolvers.Options(T;
        f_abstol = m.tol * scale, f_reltol = 0, x_reltol = 0, rate_test = false,
        max_iterations = m.max_iterations)
    x, status = GeometricSolvers.solve(
        GeometricSolvers.NonlinearProblem(residual!), vec(_pack_even_mat(fp)), solver; options)
    status.code === GeometricSolvers.SUCCESS || error(
        "the Schur midpoint solve of grid ParityMidpoint returned $(status.code), with " *
        "‖F‖ = $(status.fnorm) after $(status.iterations) iterations")

    y_sol = _unpack_even_mat(reshape(x, nx, nh), nv)
    g_sol = F0 .+ y_sol
    h_sol = _grid_parity_midpoint_phi(m, g_sol) .+ kinetic
    fp_new = 2 .* y_sol .- fp
    fm_new = fm .+ τ .* _grid_parity_midpoint_field(m, g_sol, h_sol)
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

    h5 = h5open(h5file, "w")
    try
        h5z = create_dataset(
            h5, "z", T, ((nx * nv, length(times)), (nx * nv, -1)), chunk = (nx * nv, 1))
        h5t = create_dataset(h5, "t", T, ((length(times),), (-1,)), chunk = (1,))
        h5z[:, 1] = state(fp, fm)
        h5t[1] = tspan[1]

        @showprogress 5 for n in 1:(length(times) - 1)
            fp, fm = _grid_parity_midpoint_step(method, kinetic, F0, fp, fm, tstep)
            h5z[:, n + 1] = state(fp, fm)
            h5t[n + 1] = times[n]
        end
    finally
        close(h5)
    end

    model.distribution.values .= parity_merge(background, fp, fm)
    return model.distribution
end
