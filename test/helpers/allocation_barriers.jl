# Fixed-arity allocation barriers shared by the electric-field, reduced-march, model,
# Landau-solver, moment, collision, discrete-gradient, spline-collision and low-rank field test
# files. It is included by `test/electric_field.jl`, `test/particles/electric_field.jl`,
# `test/particles/time_marching.jl`, `test/particles/reduced_equations.jl`,
# `test/models/vlasov_poisson.jl`, `test/models/vlasov_with_external_fields.jl`,
# `test/models/landau.jl`, `test/models/landau_pairwise.jl`, `test/integration/landau_solver.jl`,
# `test/gridbased/moments.jl`, `test/gridbased/collisions.jl`, `test/methods/discrete_gradient.jl`,
# `test/splinebased/metriplectic_collisions.jl` and `test/lowrank/fields.jl`, and is listed in no
# `runtests.jl`.

@isdefined(min_allocated) || include(joinpath(@__DIR__, "allocations.jl"))

# Fixed-arity wrappers around `min_allocated` (minimum of 5 warm readings after one warm-up call)
# with concretely typed arguments.
# `_alloc_efield` also takes the Landau and pairwise Landau calls of three arguments:
# `collisional_vectorfield!(v̇, v, model)`, `compute_L!(L, sdist, landau)`, `compute_J!` and
# `projection(v, pdist, sdist)`.
function _alloc_update(f::F, a::A, b::B, c::C, d::D) where {F, A, B, C, D}
    return min_allocated(f, a, b, c, d)
end
function _alloc_efield(f::F, a::A, b::B, c::C) where {F, A, B, C}
    return min_allocated(f, a, b, c)
end
function _alloc_energy(f::F, a::A) where {F, A}
    return min_allocated(f, a)
end

# A call of four arguments: the leapfrog step `leapfrog_step!(IC, efield, Δt, t)`, the gradient
# `∇H!(g, t, x, params)`, the vector fields `v_advection!`, `v_drift!` and `v_lorentz!` of
# `(ż, t, z, params)`, the index `getindex(ct, I, J, K)` of a `CollisionTensor`, and the pairwise
# Landau operator `apply_G!(y, v, x, model)`.
function _alloc4(f::F, a::A, b::B, c::C, d::D) where {F, A, B, C, D}
    return min_allocated(f, a, b, c, d)
end

# A call of five arguments: the advection solution `s_advection!(z, t, z̄, t̄, params)`, the
# discrete gradient `discrete_gradient!(∇̄S, v0, v1, model, rule)`, the Landau matrices
# `compute_K!(K1, K2, v, sdist, model)`, and the guess
# `_collision_startup_guess!(v, vn, t, Δt, landau)` of the collision integrator.
function _alloc5(f::F, a::A, b::B, c::C, d::D, e::E) where {F, A, B, C, D, E}
    return min_allocated(f, a, b, c, d, e)
end

# A call of six arguments: the moments `_apply_∫dv!(y, f, ci, li, h₁, h₂)` and `_apply_∫dvᵀ!`, and
# the Landau projection `_projection!(rhs, values, work, v, pdist, sdist)`.
function _alloc6(f::F, a::A, b::B, c::C, d::D, e::E, g::G) where {F, A, B, C, D, E, G}
    return min_allocated(f, a, b, c, d, e, g)
end

# A call of seven arguments: the save `save_solution(SS, IC, Ψ, efield, p, t, ts)`, and the
# moments `_apply_∫vdv!(y, f, v, ci, li, h₁, h₂)`, `_apply_∫v²dv!`, `_apply_∫dv_μ!` and
# `_apply_∫dvᵀ_μ!`.
function _alloc_save(f::F, a::A, b::B, c::C, d::D, e::E, g::G,
        h::H) where {F, A, B, C, D, E, G, H}
    return min_allocated(f, a, b, c, d, e, g, h)
end

# A call of eight arguments: the block `_sfield!(Ṡ, X, S, V, w, ϕ, rows, cols)` of the low-rank
# S-field and its potential-only twin `_sfield_potential!`.
function _alloc8(f::F, a::A, b::B, c::C, d::D, e::E, g::G, h::H,
        k::K) where {F, A, B, C, D, E, G, H, K}
    return min_allocated(f, a, b, c, d, e, g, h, k)
end
