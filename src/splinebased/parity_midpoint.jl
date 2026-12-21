# Full-order Schur-reduced coupled implicit-midpoint parity integrator (`ParityMidpoint`)
# on a `TensorSplineDistribution` 1D1V Vlasov–Poisson model.

@doc raw"""
    ParityMidpoint(model::VlasovPoisson{1, 1, <:TensorSplineDistribution{T}}, tspan::Tuple,
                   tstep::Real; background = nothing, tol::Real = 64 * eps(T),
                   max_iterations::Integer = 20)

The full-order Schur-reduced coupled implicit-midpoint parity integrator of the spline 1D1V
Vlasov–Poisson model `model` over `tspan` with the step `tstep`, with `T` the element type of
`model.distribution`; [`run!`](@ref) advances it.

On a clamped `Free()` `BSplineBasis` over a uniform symmetric velocity mesh ``[-V, V]``,
splitting ``A = F_0 + f^+ + f^-`` and eliminating the odd midpoint ``\bar{f}^-`` algebraically
yields a half-size nonlinear system in the ``n_x \times \lceil n_v / 2 \rceil`` even midpoint
coefficients ``\bar{f}^+``, solved by GeometricSolvers' `Newton` with matrix-free `GMRES` and
the exact analytic Schur JVP.

The solution coincides with monolithic [`GalerkinMidpoint`](@ref) to solver tolerance: it is
second order, unconditionally ``L^2``-stable (no parity-splitting CFL limit),
``\mathcal{R}``-time-reversible, and conserves the quadratic energy (``H`` under
[`UnshiftedKineticEnergy`](@ref) or ``\tilde{H}`` under [`ShiftedKineticEnergy`](@ref)) and
the ``L^2`` Casimir ``\mathcal{C}_2`` to `tol`.

Constructor validation matches spline [`ParitySplitting`](@ref).
"""
function ParityMidpoint(model::VlasovPoisson{1, 1, <:TensorSplineDistribution{T}},
        tspan::Tuple, tstep::Real; background = nothing,
        tol::Real = 64 * eps(T), max_iterations::Integer = 20) where {T}
    _require_cyclic_bracket(model, "ParityMidpoint")
    dist = model.distribution
    A = dist.coefficients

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

    vbasis = dist.vbasis
    vbasis isa BSplineBasis || throw(ArgumentError(
        "spline ParityMidpoint needs the clamped Free() velocity basis, a BSplineBasis; " *
        "got a $(nameof(typeof(vbasis)))"))
    a, b = leftendpoint(domain(vbasis)), rightendpoint(domain(vbasis))
    SimpleSplines.mesh(vbasis) isa UniformMesh && a == -b || throw(ArgumentError(
        "spline ParityMidpoint needs a uniform velocity mesh on a symmetric interval [-V, V]; " *
        "got a $(nameof(typeof(SimpleSplines.mesh(vbasis)))) on $a .. $b"))

    f0 = _spline_parity_background(A, background)
    return ParityMidpoint(model, (t₀, t₁), τ, f0, Matrix{T}(A), tol_T,
        Int(max_iterations), nothing)
end

function _spline_parity_midpoint_step(m::ParityMidpoint{T}, F0, fp, fm, τ) where {T}
    model = m.model
    dist = model.distribution
    shift = _kinetic_shift(dist.vbasis, model.energy_gauge)
    nx, nv = size(fp)
    nh = cld(nv, 2)
    scale = norm(F0 .+ fp .+ fm)

    x_cache = fill(T(NaN), nx * nh)
    y_buf = similar(fp)
    W_buf = similar(fp)
    g_cache = similar(fp)
    hg_cache = Ref(_hamiltonian_values(dist, zeros(T, nx), true, shift))
    m_cache = similar(fm)

    function residual!(r, x, p)
        _unpack_even_mat!(y_buf, reshape(x, nx, nh))
        g = F0 .+ y_buf
        hg = _hamiltonian_values(dist, _spline_potential(model, g), true, shift)
        q = _spline_parity_field(model, hg, g)
        mm = fm .+ (τ / 2) .* q
        R = 2 .* (y_buf .- fp) .- τ .* _spline_parity_field(model, hg, mm)
        r .= vec(view(R, :, 1:nh))
        return r
    end

    function jvp!(Jv, x, w, p)
        if x != x_cache
            x_cache .= x
            _unpack_even_mat!(y_buf, reshape(x, nx, nh))
            g_cache .= F0 .+ y_buf
            hg_cache[] = _hamiltonian_values(dist, _spline_potential(model, g_cache), true, shift)
            q = _spline_parity_field(model, hg_cache[], g_cache)
            m_cache .= fm .+ (τ / 2) .* q
        end
        hg = hg_cache[]
        _unpack_even_mat!(W_buf, reshape(w, nx, nh))
        hW = _hamiltonian_values(dist, _spline_potential(model, W_buf), false)
        δq = _spline_parity_field(model, hg, W_buf) .+
             _spline_parity_field(model, hW, g_cache)
        δm = (τ / 2) .* δq
        JR = 2 .* W_buf .-
             τ .* (_spline_parity_field(model, hW, m_cache) .+
              _spline_parity_field(model, hg, δm))
        Jv .= vec(view(JR, :, 1:nh))
        return Jv
    end

    solver = GeometricSolvers.Newton(;
        linsolve = GeometricSolvers.GMRES(;
            maxiter = 100, restart = 30, forcing = GeometricSolvers.FixedForcing(T(1e-3))),
        jacobian = GeometricSolvers.JVPFunction(jvp!))
    options = GeometricSolvers.Options(T;
        f_abstol = m.tol * scale, f_reltol = 0, x_reltol = 0, rate_test = false,
        max_iterations = m.max_iterations)
    x, status = GeometricSolvers.solve(
        GeometricSolvers.NonlinearProblem(residual!), vec(_pack_even_mat(fp)), solver; options)
    status.code === GeometricSolvers.SUCCESS || error(
        "the Schur midpoint solve of spline ParityMidpoint returned $(status.code), with " *
        "‖F‖ = $(status.fnorm) after $(status.iterations) iterations")

    y_sol = _unpack_even_mat(reshape(x, nx, nh), nv)
    g_sol = F0 .+ y_sol
    hg_sol = _hamiltonian_values(dist, _spline_potential(model, g_sol), true, shift)
    fp_new = 2 .* y_sol .- fp
    fm_new = fm .+ τ .* _spline_parity_field(model, hg_sol, g_sol)
    fp_new .= (fp_new .+ fp_new[:, end:-1:1]) ./ 2
    fm_new .= (fm_new .- fm_new[:, end:-1:1]) ./ 2
    return fp_new, fm_new
end

"""
    run!(method::ParityMidpoint{T, <:VlasovPoisson{1, 1, <:TensorSplineDistribution}}, h5file)

Advance the spline parity midpoint integrator `method` over its time span from the copy of the
initial coefficients that it stores, write every state into the HDF5 file `h5file`, update
`model.distribution.coefficients` with the final state, and return `model.distribution`.

The HDF5 layout (`z` and `t`) and failure guarantees match spline [`ParitySplitting`](@ref).
"""
function run!(
        method::ParityMidpoint{T, <:VlasovPoisson{1, 1, <:TensorSplineDistribution}},
        h5file) where {T}
    (; model, tspan, tstep, background) = method
    nx, nv = size(method.initial)
    times = GeometricIntegrators.TimeSeries(tspan[1], tspan[2], tstep)
    F0 = background isa AbstractVector ? repeat(permutedims(background), nx, 1) : background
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
            fp, fm = _spline_parity_midpoint_step(method, F0, fp, fm, tstep)
            h5z[:, n + 1] = state(fp, fm)
            h5t[n + 1] = times[n]
        end
    finally
        close(h5)
    end

    model.distribution.coefficients .= parity_merge(background, fp, fm)
    return model.distribution
end
