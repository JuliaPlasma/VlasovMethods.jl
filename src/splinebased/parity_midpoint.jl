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
the ``L^2`` Casimir ``\mathcal{C}_2`` to the target of its solve.

The solve stops at ``\|F\|_2 \le \max(\mathrm{tol} \, \|A\|_2, \varphi)`` for the residual ``F`` of
the reduced system, after at most `max_iterations` Newton iterations, and throws an
`ErrorException` otherwise. The round-off floor ``\varphi`` is four times the round-off measured in
the linear part of ``F`` at the start of the step, and at most ``\sqrt{\mathrm{eps}(T)} \,
\|A\|_2``. It grows with the mesh and the step and depends on the gauge. `tol` is therefore a lower
limit of the target, and `tol = 0` stops at the floor.

Constructor validation matches spline [`ParitySplitting`](@ref).
"""
function ParityMidpoint(model::VlasovPoisson{1, 1, <:TensorSplineDistribution{T}},
        tspan::Tuple, tstep::Real; background = nothing,
        tol::Real = 64 * eps(T), max_iterations::Integer = 20) where {T}
    _require_cyclic_bracket(model, "ParityMidpoint")
    dist = model.distribution
    A = dist.coefficients

    t₀, t₁, τ, tol_T, max_iter = _validate_time_solver_args(
        T, tspan, tstep, tol, max_iterations)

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
        max_iter, nothing)
end

# The round-off of the linear part of the Schur residual of a step of τ, in the norm of that
# residual, as `_midpoint_noise!` measures it for `GalerkinMidpoint`: for the fixed Hamiltonian of
# g = F0 + f⁺, L(s) = 2 g/s − τ F_h(f⁻/s + (τ/2) F_h(g/s)) is linear in 1/s, so 3 L(3) − L(1) is
# zero in exact arithmetic. The derivative of the residual at f⁺ is no measure here: it has no term
# F_h(f⁻), so where f⁻ is large its round-off can be less than that of the residual.
function _spline_parity_midpoint_noise(model, F0, fp, fm, τ)
    dist = model.distribution
    shift = _kinetic_shift(dist.vbasis, model.energy_gauge)
    g = F0 .+ fp
    hg = _hamiltonian_values(dist, _spline_potential(model, g), true, shift)
    function L(s)
        f̄m = fm ./ s .+ (τ / 2) .* _spline_parity_field(model, hg, g ./ s)
        return 2 .* g ./ s .- τ .* _spline_parity_field(model, hg, f̄m)
    end
    return norm(view(3 .* L(3) .- L(1), :, 1:cld(size(fp, 2), 2)))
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

    noise = _spline_parity_midpoint_noise(model, F0, fp, fm, τ)
    # A shorter restart stalls on fine meshes, where τ times the largest frequency is large.
    solver = GeometricSolvers.Newton(;
        linsolve = GeometricSolvers.GMRES(;
            maxiter = 100, restart = 100, forcing = GeometricSolvers.FixedForcing(T(1e-3))),
        jacobian = GeometricSolvers.JVPFunction(jvp!))
    options = GeometricSolvers.Options(T;
        f_abstol = _midpoint_target(m.tol, scale, noise), f_reltol = 0, x_reltol = 0,
        rate_test = false, max_iterations = m.max_iterations)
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
    F0 = background isa AbstractVector ? repeat(permutedims(background), nx, 1) : background
    fp0, fm0 = parity_split(method.initial, background)
    fp_ref, fm_ref = Ref(fp0), Ref(fm0)
    state(fp, fm) = vec(parity_merge(background, fp, fm))
    z0 = state(fp_ref[], fm_ref[])

    z_final = _run_h5_trajectory!(h5file, T, tspan, tstep, z0; show_progress = true) do _
        fp_ref[], fm_ref[] = _spline_parity_midpoint_step(
            method, F0, fp_ref[], fm_ref[], tstep)
        return state(fp_ref[], fm_ref[])
    end

    model.distribution.coefficients .= reshape(z_final, nx, nv)
    return model.distribution
end
