using ForwardDiff
import GeometricSolvers
using LinearAlgebra
using ParticleMethods: ParticleList
using SimpleSplines: SplineQuadrature, local_width
using StableRNGs
using Test
using VlasovMethods

# One Picard step of the metriplectic Lenard–Bernstein model. The reference is the result of the
# `NonlinearSolve` solve at commit `8419ed7`; `test/helpers/generate_metriplectic_reference.jl`
# writes it in a scratch environment with `NLsolve` and `LineSearches`.
const N = 64
const NKNOT = 17
const ΔT = 1e-3
const REFERENCE = joinpath(@__DIR__, "..", "data", "lenard_bernstein_metriplectic_reference.txt")

# The absolute tolerance `3e-16·√N`, about `eps(Float64)·‖v‖₂` for this file's particles on
# [-2, 2]. The `Float32` solve scales it by `eps(Float32)/eps(Float64)`. `reltol` is
# fixed at `1e-50`, so `abstol` is the only active tolerance; the solve passes `reltol` through to
# `GeometricSolvers`.
abstol_float64() = 3.0e-16 * sqrt(N)
abstol_float32() = 3.0e-16 * sqrt(N) * eps(Float32) / eps(Float64)

# The velocity domain is the support of the uniform particle cloud, so the projected
# distribution stays positive and the entropy derivative is defined everywhere. `domain` widens
# it to `[-domain, domain]`, and `ν` is the collision frequency.
function metriplectic_setup(::Type{T}, n::Int = N; ν = 1.0, domain = 2) where {T}
    vars = (x = 1:1, v = 2:2, z = 1:2, w = 3:3)
    pdist = ParticleDistribution(1, 1, ParticleList(zeros(T, 3, n); variables = vars))
    v0 = collect(range(T(-2), T(2); length = n))
    pdist.particles.v[1, :] .= v0
    pdist.particles.w[1, :] .= T(1) / n

    axis = BSplineBasis(UniformMesh(NKNOT - 1, -T(domain) .. T(domain)), 3, Free())
    sdist = SplineDistribution(1, 1, axis, SplineQuadrature(axis), zeros(T, nbasis(axis)))

    mlb = MetriplecticLenardBernstein(
        pdist, CollisionEntropy(sdist); ν = ν, bracket = JeyakumarBracket())
    return mlb, v0
end

# The message of the projection's `DomainError` when the default step of the model with
# `ν = 1e6` moves particles out of the domain [-2, 2].
const DEFAULT_DOMAIN_MESSAGE = "64 of 64 particles left the velocity domain. Their weight " *
                               "would be dropped from the spline projection while they keep " *
                               "moving, and f_s would then be zero at their position, making " *
                               "f_s'/f_s a division by zero. Enlarge the domain, or give the " *
                               "mesh oversized end cells with `length_big_cell`."

function step_args(v0, mlb, abstol, ::Type{T};
        ti::Int = 1, vn_minus_one = v0, dv_history = zeros(T, N, 2)) where {T}
    (zeros(T, N), v0, vn_minus_one, dv_history, ti,
        zero(T), T(ΔT), 3, T(0.5), abstol, 1.0e-50, mlb)
end

# The default call, so that the `maxiters` default of the solve is exercised.
function solve_step(v0, mlb, abstol, ::Type{T}) where {T}
    Picard_iterate_over_particles(step_args(v0, mlb, abstol, T)...)
end

function step_residual(v, v0, mlb, ::Type{T}) where {T}
    r = similar(v)
    VlasovMethods.f!(r, v, v0, (dist = mlb.distribution, ent = mlb.entropy), T(ΔT), mlb)
    return r
end

# The exception the solve throws, or `nothing` when it returns.
function solve_outcome(args...; kwargs...)
    try
        Picard_iterate_over_particles(args...; kwargs...)
        return nothing
    catch e
        return e
    end
end

const REFERENCE_V = parse.(Float64, readlines(REFERENCE))

# The in-place step at `t = 0`, from `vn` with a zero history by default.
function step!(v, vn, mlb, abstol, ::Type{T}; ti::Int = 4, reltol = 1.0e-50,
        kwargs...) where {T}
    Picard_iterate_over_particles!(v, vn, vn, zeros(T, length(vn), 2), ti, zero(T), T(ΔT),
        abstol, reltol, mlb; kwargs...)
end

# The exception the in-place step throws, or `nothing` when it returns.
function step_outcome(args...; kwargs...)
    try
        Picard_iterate_over_particles!(args...; kwargs...)
        return nothing
    catch e
        return e
    end
end

# `@allocated` through a fixed-arity barrier whose arguments have concrete types, so that a Julia
# 1.11 closure or splat boxing is not counted. The call runs once before it is measured.
function step_bytes(f::F, v::V, vn::V, vm::V, H::HT, ti::Int, t::S, Δt::S, a::A, r::R,
        mlb::M) where {F, V, HT, S, A, R, M}
    f(v, vn, vm, H, ti, t, Δt, a, r, mlb)
    return @allocated f(v, vn, vm, H, ti, t, Δt, a, r, mlb)
end

# The wrapper behind the signature of the in-place step: the control, which allocates its result.
function wrapper_step!(v, vn, vm, H, ti, t, Δt, a, r, mlb)
    copyto!(v, Picard_iterate_over_particles(v, vn, vm, H, ti, t, Δt, 3, 0.5, a, r, mlb))
end

# The seeded state of `test/helpers/generate_metriplectic_trajectory.jl`: the cell centres of
# [-2, 2], each moved by a draw uniform in ±1/64, with weights 1/N.
function seeded_setup()
    mlb, _ = metriplectic_setup(Float64)
    v0 = [-2 + (i - 0.5) * 4 / N for i in 1:N] .+
         (rand(StableRNG(20261010), N) .- 0.5) ./ 32
    mlb.distribution.particles.v[1, :] .= v0
    return mlb, v0
end

# Ten steps, `ti = 1:10` at `t = (ti - 1)·Δt`, from `vn = vn_minus_one = v0` and a zero history;
# after each step `vn_minus_one` takes `vn`, and `vn` the result of `step(vn, vm, H, ti, t)`.
function march(step, v0)
    states = Vector{Float64}[]
    vn, vm, H = copy(v0), copy(v0), zeros(N, 2)
    for ti in 1:10
        v = step(vn, vm, H, ti, (ti - 1) * ΔT)
        push!(states, copy(v))
        vm, vn = vn, v
    end
    return states
end

const TRAJECTORY = let
    stored = parse.(Float64,
        readlines(joinpath(@__DIR__, "..", "data",
            "lenard_bernstein_metriplectic_trajectory.txt")))
    [stored[((k - 1) * N + 1):(k * N)] for k in 1:(length(stored) ÷ N)]
end

# The tolerance `rtol = 64·eps(Float64)` matches the pins in `collision_operators.jl`:
# Anderson acceleration reaches the same fixed point to the solve tolerance, with last-bit
# differences from the stored unaccelerated Picard trajectory.
function matches_trajectory(states)
    length(states) == length(TRAJECTORY) || return false
    return all(isapprox.(states, TRAJECTORY; rtol = 64 * eps(Float64)))
end

@testset "Metriplectic Lenard–Bernstein solve" begin
    @testset "Float64" begin
        mlb, v0 = metriplectic_setup(Float64)
        abstol = abstol_float64()
        v = @inferred Picard_iterate_over_particles(step_args(v0, mlb, abstol, Float64)...)
        @test maximum(abs, v .- REFERENCE_V) ≤ abstol
        @test norm(step_residual(v, v0, mlb, Float64)) ≤ abstol
    end

    @testset "Float32" begin
        mlb, v0 = metriplectic_setup(Float32)
        abstol = abstol_float32()
        v = solve_step(v0, mlb, abstol, Float32)
        @test maximum(abs, v .- Float32.(REFERENCE_V)) ≤ abstol
        @test norm(step_residual(v, v0, mlb, Float32)) ≤ abstol
    end

    # The default bracket in a Picard step. The residual of `f!` is `r = Δt F − (v − v0)`, and
    # the field `F` conserves momentum and energy, so `Σ w r` bounds the change of momentum and
    # `Σ w (v + v0) r` that of energy, up to the rounding of the sums.
    @testset "a Dougherty step converges and conserves momentum and energy" begin
        mlb, v0 = metriplectic_setup(Float64)
        dmlb = MetriplecticLenardBernstein(mlb.distribution, mlb.entropy)
        @test dmlb.bracket isa DoughertyBracket
        abstol = abstol_float64()
        v = solve_step(v0, dmlb, abstol, Float64)
        r = step_residual(v, v0, dmlb, Float64)
        w = vec(dmlb.distribution.particles.w)
        @test norm(r) ≤ abstol
        @test maximum(abs, v .- v0) > 100 * abstol
        @test abs(dot(w, v) - dot(w, v0)) ≤
              norm(w) * norm(r) + 8 * eps(Float64) * dot(w, abs.(v0))
        @test abs(dot(w, v .^ 2) - dot(w, v0 .^ 2)) ≤
              norm(w .* (v .+ v0)) * norm(r) + 8 * eps(Float64) * dot(w, v0 .^ 2)
    end

    @testset "the solve writes nothing to stdout" begin
        mlb, v0 = metriplectic_setup(Float64)
        mktemp() do path, io
            redirect_stdout(io) do
                solve_step(v0, mlb, abstol_float64(), Float64)
            end
            flush(io)
            @test filesize(path) == 0
        end
    end

    # The Hermite guess of the next step reads both columns of `dv_history`: column 1 must hold
    # the field at the solved iterate, and column 2 the column 1 that the step received.
    @testset "the stored derivative is the field at the solved iterate" begin
        mlb, v0 = metriplectic_setup(Float64)
        dv_history = zeros(Float64, N, 2)
        previous = collect(range(1.0, 2.0; length = N))
        dv_history[:, 1] .= previous
        v = Picard_iterate_over_particles(
            step_args(v0, mlb, abstol_float64(), Float64; dv_history = dv_history)...)
        expected = similar(v)
        VlasovMethods.collisional_vectorfield!(expected, v, mlb)
        @test dv_history[:, 1] == expected
        @test dv_history[:, 2] == previous
    end

    # The exit fixed-point update `vn + Δt v̇((vn + v_k)/2)` at the accepted iterate `v_k`. With a
    # zero history, the `ti ≥ 4` Hermite guess is the cubic through `vn_minus_one` and `vn` with
    # zero slopes, `5 vn_minus_one − 4 vn`, and `abstol = 1` accepts it, so that is `v_k`. The
    # midpoint differs from `vn` and from `v_k`, so a field at either of them fails, and so does
    # a step without the update, which returns `v_k`, about 0.01 away.
    @testset "the step takes the fixed-point update at the accepted iterate" begin
        @testset "$(nameof(typeof(bracket)))" for bracket in (
            DoughertyBracket(), JeyakumarBracket())
            mlb, v0 = metriplectic_setup(Float64)
            mlb = MetriplecticLenardBernstein(mlb.distribution, mlb.entropy; bracket)
            vm = v0 .- 5.0e-4 .* v0 .* (1 .+ sin.(1:N) ./ 2)
            v_k = 5 .* vm .- 4 .* v0
            v = similar(v0)
            Picard_iterate_over_particles!(
                v, v0, vm, zeros(N, 2), 4, 0.0, ΔT, 1.0, 1.0e-50, mlb)
            f = similar(v0)
            VlasovMethods.collisional_vectorfield!(f, (v0 .+ v_k) ./ 2, mlb)
            @test maximum(abs, v .- v_k) > 1.0e-3
            @test isapprox(v, v0 .+ ΔT .* f; rtol = 8 * eps(Float64))
        end
    end

    # The `ti ≥ 4` Hermite guess reads `vn_minus_one`, but the step's residual depends on `vn`
    # alone: a perturbed `vn_minus_one` changes the starting guess and not the fixed point.
    @testset "the ti ≥ 4 solve uses vn, not vn_minus_one, in the residual" begin
        mlb, v0 = metriplectic_setup(Float64)
        abstol = abstol_float64()
        va = Picard_iterate_over_particles(step_args(v0, mlb, abstol, Float64; ti = 4)...)
        vb = Picard_iterate_over_particles(
            step_args(v0, mlb, abstol, Float64; ti = 4, vn_minus_one = (1 - 1e-6) .* v0)...)
        @test maximum(abs, va .- REFERENCE_V) ≤ abstol
        @test maximum(abs, va .- vb) ≤ 10abstol
        @test norm(step_residual(vb, v0, mlb, Float64)) ≤ abstol
    end

    # `maxiters = 3`, two iterations, so the reported count is not the `0` the NaN test reports:
    # a message that hard-codes `0` passes the NaN test but fails this one.
    @testset "a non-converging solve throws the residual and the iteration count" begin
        mlb, v0 = metriplectic_setup(Float64)
        abstol = abstol_float64()
        caught = solve_outcome(step_args(v0, mlb, abstol, Float64)...; maxiters = 3)
        @test caught isa ErrorException
        message = caught === nothing ? "" : sprint(showerror, caught)
        captured = match(r"residual = ([0-9.eE+-]+), iterations = ([0-9]+)", message)
        @test captured !== nothing
        @test captured.captures[2] == "2"
        @test parse(Float64, captured.captures[1]) > abstol
    end

    # A non-finite collision frequency keeps the projected density positive while the residual
    # becomes `NaN`, so the first non-finite value is met at `F(x₀)` inside `GeometricSolvers`.
    @testset "a solve that meets a NaN throws the residual and the iteration count" begin
        mlb, v0 = metriplectic_setup(Float64)
        nanmlb = MetriplecticLenardBernstein(
            mlb.distribution, mlb.entropy; ν = NaN, bracket = mlb.bracket)
        caught = solve_outcome(step_args(v0, nanmlb, abstol_float64(), Float64; ti = 4)...)
        @test caught isa ErrorException
        message = caught === nothing ? "" : sprint(showerror, caught)
        captured = match(r"residual = ([^,]+), iterations = ([0-9]+)", message)
        @test captured !== nothing
        @test captured.captures[2] == "0"
        @test isnan(parse(Float64, captured.captures[1]))
    end

    # A large collision frequency drives the particles out of the velocity support, and the
    # projection then throws its own `DomainError` from inside the solve; it reaches the caller
    # unchanged.
    @testset "an exception from the model reaches the caller" begin
        mlb, v0 = metriplectic_setup(Float64)
        fastmlb = MetriplecticLenardBernstein(
            mlb.distribution, mlb.entropy; ν = 1e6, bracket = mlb.bracket)
        caught = solve_outcome(step_args(v0, fastmlb, abstol_float64(), Float64; ti = 4)...)
        @test caught isa DomainError
    end

    # The stored states are those of the solve at commit `472dd42`, which
    # `test/helpers/generate_metriplectic_trajectory.jl` writes; `matches_trajectory` compares
    # each state within `rtol = 64·eps(Float64)`.
    @testset "ten wrapper steps of a seeded state give the stored trajectory" begin
        @test length(TRAJECTORY) == 10
        mlb, v0 = seeded_setup()
        abstol = abstol_float64()
        wrapper(vn, vm, H, ti, t) = Picard_iterate_over_particles(
            zeros(N), vn, vm, H, ti, t, ΔT, 3, 0.5, abstol, 1.0e-50, mlb)
        @test matches_trajectory(march(wrapper, v0))
    end

    @testset "ten in-place steps of a seeded state give the stored trajectory" begin
        mlb, v0 = seeded_setup()
        abstol = abstol_float64()
        inplace(vn, vm, H, ti, t) = Picard_iterate_over_particles!(
            similar(vn), vn, vm, H, ti, t, ΔT, abstol, 1.0e-50, mlb)
        @test matches_trajectory(march(inplace, v0))
    end

    # The start-up steps `ti < 4` build an `ODEProblem` for their guess and allocate; the claim
    # covers the Hermite steps `ti ≥ 4`. Each precision and length has its own model.
    @testset "the in-place step allocates nothing at ti ≥ 4" begin
        if Base.JLOptions().code_coverage == 0
            for T in (Float32, Float64), n in (64, 256)

                mlb, v0 = metriplectic_setup(T, n)
                abstol = 3.0e-16 * sqrt(n) * eps(T) / eps(Float64)
                @test step_bytes(Picard_iterate_over_particles!, similar(v0), v0, copy(v0),
                    zeros(T, n, 2), 4, zero(T), T(ΔT), abstol, 1.0e-50, mlb) == 0
                @test step_bytes(wrapper_step!, similar(v0), v0, copy(v0),
                    zeros(T, n, 2), 4, zero(T), T(ΔT), abstol, 1.0e-50, mlb) > 0
            end
        end
    end

    @testset "the in-place step and the wrapper give the same step" begin
        mlb, v0 = metriplectic_setup(Float64)
        abstol = abstol_float64()
        wrapper_method = GeometricSolvers.Anderson(GeometricSolvers.Picard(; damping = 0.5), 3)
        for ti in (1, 4)
            v = step!(similar(v0), v0, mlb, abstol, Float64; ti = ti)
            vw = Picard_iterate_over_particles(
                step_args(v0, mlb, abstol, Float64; ti = ti)...)
            @test v != v0
            @test maximum(abs, v .- vw) ≤ 2 * abstol
            @test step!(similar(v0), v0, mlb, abstol, Float64;
                ti = ti, method = wrapper_method) == vw
        end
    end

    @testset "the in-place step in each precision" begin
        for (T, abstol) in ((Float64, abstol_float64()), (Float32, abstol_float32()))
            mlb, v0 = metriplectic_setup(T)
            v = step!(similar(v0), v0, mlb, abstol, T; ti = 1)
            @test eltype(v) === T
            @test maximum(abs, v .- T.(REFERENCE_V)) ≤ abstol
        end
    end

    # A call with a tighter `maxiters` enforces the new limit without affecting subsequent calls
    # at the default `maxiters`. `maxiters = 5` gives each of the two members of the default
    # method two iterations.
    @testset "a change of maxiters takes effect in the in-place step" begin
        mlb, v0 = metriplectic_setup(Float64)
        abstol = abstol_float64()
        v_default = step!(similar(v0), v0, mlb, abstol, Float64)
        caught = step_outcome(
            similar(v0), v0, v0, zeros(N, 2), 4, 0.0, ΔT, abstol, 1.0e-50,
            mlb; maxiters = 5)
        @test caught isa ErrorException
        message = caught === nothing ? "" : sprint(showerror, caught)
        @test occursin("did not converge", message)
        @test occursin("iterations = 4", message)
        @test step!(similar(v0), v0, mlb, abstol, Float64) == v_default
    end

    # A call with `abstol = reltol = 0` and `maxiters = 3` runs one iteration of each of the two
    # members of the default method and throws.
    @testset "a new model holds a solver of its particle count" begin
        mlb, v0 = metriplectic_setup(Float64)
        caught = step_outcome(similar(v0), v0, v0, zeros(N, 2), 4, 0.0, ΔT, 0.0, 0.0, mlb;
            maxiters = 3)
        @test caught isa ErrorException
        message = caught === nothing ? "" : sprint(showerror, caught)
        @test occursin("did not converge", message)
        @test occursin("iterations = 2", message)
    end

    # A caller's `Fallback` of two members gives each `fld(maxiters - 1, 2)` iterations, each from
    # the guess. A slow first member fails, and the second converges exactly when its share
    # reaches the budget it needs alone, with the result it gives alone.
    @testset "a caller's Fallback shares maxiters equally between its members" begin
        mlb, v0 = metriplectic_setup(Float64)
        abstol = abstol_float64()
        slow = GeometricSolvers.Picard(; damping = 1.0e-3)
        fast = GeometricSolvers.Anderson(GeometricSolvers.Picard(; damping = 0.5), 3)
        outcome(method, maxiters) = step_outcome(
            similar(v0), v0, v0, zeros(N, 2), 4, 0.0, ΔT, abstol, 1.0e-50, mlb;
            maxiters, method)
        # the smallest budget at which `fast` alone converges
        k = findfirst(n -> outcome(fast, n) === nothing, 1:100)
        @test k !== nothing && k ≥ 3
        @test outcome(slow, k) isa ErrorException
        fallback = GeometricSolvers.Fallback(slow, fast)
        @test step!(similar(v0), v0, mlb, abstol, Float64;
            maxiters = 2 * (k - 1) + 1, method = fallback) ==
              step!(similar(v0), v0, mlb, abstol, Float64; maxiters = k, method = fast)
        caught = outcome(fallback, 2 * (k - 1))
        @test caught isa ErrorException
        message = caught === nothing ? "" : sprint(showerror, caught)
        @test occursin("iterations = $(2 * (k - 2))", message)
    end

    @testset "a change of abstol or reltol takes effect in the in-place step" begin
        mlb, v0 = metriplectic_setup(Float64)
        abstol = abstol_float64()
        v_default = step!(similar(v0), v0, mlb, abstol, Float64)
        @test step!(similar(v0), v0, mlb, 1e-6, Float64) != v_default
        @test step!(similar(v0), v0, mlb, abstol, Float64) == v_default
        # At `abstol = 0` the solve converges through `reltol = 1e-6` and not at `reltol = 1e-50`.
        @test step_outcome(similar(v0), v0, v0, zeros(N, 2), 4, 0.0, ΔT, 0.0, 1e-6, mlb) ===
              nothing
        caught = step_outcome(
            similar(v0), v0, v0, zeros(N, 2), 4, 0.0, ΔT, 0.0, 1.0e-50, mlb)
        @test caught isa ErrorException
        message = caught === nothing ? "" : sprint(showerror, caught)
        @test occursin("did not converge", message)
    end

    @testset "the in-place step refuses a wrong length and an aliased output" begin
        mlb, v0 = metriplectic_setup(Float64)
        abstol = abstol_float64()
        vn, vm, H = copy(v0), copy(v0), zeros(N, 2)
        outcome(v) = step_outcome(v, vn, vm, H, 4, 0.0, ΔT, abstol, 1.0e-50, mlb)

        caught = outcome(zeros(N - 1))
        @test caught isa DimensionMismatch
        @test caught !== nothing &&
              caught.msg == "the output `v` has 63 entries and `vn` has 64"
        caught = outcome(vn)
        @test caught isa ArgumentError
        @test caught !== nothing && caught.msg == "the output `v` shares memory with `vn`"
        caught = outcome(vm)
        @test caught isa ArgumentError
        @test caught !== nothing &&
              caught.msg == "the output `v` shares memory with `vn_minus_one`"
        caught = outcome(view(H, :, 1))
        @test caught isa ArgumentError
        @test caught !== nothing &&
              caught.msg == "the output `v` shares memory with `dv_history`"
    end

    # The history update after the solve would overwrite a `vn` that is a column of `dv_history`.
    @testset "the in-place step refuses a vn that shares memory with dv_history" begin
        mlb, v0 = metriplectic_setup(Float64)
        H = zeros(N, 2)
        H[:, 1] .= v0
        caught = step_outcome(zeros(N), view(H, :, 1), copy(v0), H, 4, 0.0, ΔT,
            abstol_float64(), 1.0e-50, mlb)
        @test caught isa ArgumentError
        @test caught !== nothing && caught.msg == "`vn` shares memory with `dv_history`"
        @test H[:, 1] == v0
    end

    # The shape is checked before the solve, so a refused call leaves `v` and `dv_history` as they
    # were. At `ti = 1` the solve does not read the history, so only the check can refuse it.
    @testset "the in-place step refuses a dv_history of another shape" begin
        mlb, v0 = metriplectic_setup(Float64)
        for H in (ones(N - 1, 2), ones(N, 1), ones(N, 3))
            v, H₀ = zeros(N), copy(H)
            caught = step_outcome(
                v, v0, copy(v0), H, 1, 0.0, ΔT, abstol_float64(), 1.0e-50, mlb)
            @test caught isa DimensionMismatch
            @test caught !== nothing &&
                  caught.msg ==
                  "`dv_history` has size $(size(H)) and the model has 64 particles"
            @test iszero(v)
            @test H == H₀
        end
    end

    # The Hermite guess of `ti ≥ 4` broadcasts a one-entry `vn_minus_one` over the particles, so
    # only the check refuses it there. The check holds at every `ti`.
    @testset "the in-place step refuses a vn_minus_one of another length" begin
        mlb, v0 = metriplectic_setup(Float64)
        for ti in (1, 4), m in (1, N - 1, N + 1)

            v, H = zeros(N), ones(N, 2)
            H₀ = copy(H)
            caught = step_outcome(
                v, v0, fill(0.5, m), H, ti, 0.0, ΔT, abstol_float64(), 1.0e-50, mlb)
            @test caught isa DimensionMismatch
            @test caught !== nothing &&
                  caught.msg ==
                  "`vn_minus_one` has $m entries and the model has 64 particles"
            @test iszero(v)
            @test H == H₀
        end
    end

    # The history update after the solve would overwrite a `vn_minus_one` that is a column of
    # `dv_history`. At `ti = 1` the solve does not read `vn_minus_one`, so only the check
    # refuses it.
    @testset "the in-place step refuses a vn_minus_one that shares memory with dv_history" begin
        mlb, v0 = metriplectic_setup(Float64)
        v, H = zeros(N), zeros(N, 2)
        H[:, 2] .= v0
        caught = step_outcome(v, copy(v0), view(H, :, 2), H, 1, 0.0, ΔT,
            abstol_float64(), 1.0e-50, mlb)
        @test caught isa ArgumentError
        @test caught !== nothing &&
              caught.msg == "`vn_minus_one` shares memory with `dv_history`"
        @test iszero(v)
        @test H[:, 2] == v0
    end

    # The cache of another element type holds work arrays only, so the vector field takes the dual
    # numbers of a Jacobian. Their values are the field, and their partials its derivative along
    # the velocities, here against a central difference.
    @testset "the vector field takes dual numbers" begin
        mlb, v0 = metriplectic_setup(Float64)
        function field(v)
            v̇ = similar(v)
            VlasovMethods.collisional_vectorfield!(v̇, v, mlb)
            return v̇
        end
        v = 0.99 .* v0
        dual = field(ForwardDiff.Dual.(v, v))
        @test isapprox(ForwardDiff.value.(dual), field(v); rtol = 64 * eps(Float64))
        h = 1e-6
        central = (field((1 + h) .* v) .- field((1 - h) .* v)) ./ 2h
        @test isapprox(ForwardDiff.partials.(dual, 1), central; rtol = 1e-6)
    end

    # A model holds buffers of its particle count and does not rebuild them to another length.
    @testset "the in-place step refuses a vn of another length than the model's" begin
        mlb, v0 = metriplectic_setup(Float64)
        abstol = abstol_float64()
        v_first = step!(similar(v0), v0, mlb, abstol, Float64)
        w = v0[1:(N - 1)]
        caught = step_outcome(
            zeros(N - 1), w, copy(w), zeros(N - 1, 2), 4, 0.0, ΔT, abstol,
            1.0e-50, mlb)
        @test caught isa DimensionMismatch
        @test caught !== nothing &&
              caught.msg == "`vn` has 63 entries and the model has 64 particles"
        @test step!(similar(v0), v0, mlb, abstol, Float64) == v_first
    end

    # On a `Dirichlet` basis the block of a cell at either end reaches past the basis; those
    # terms are absent, as in the point evaluation of `SimpleSplines`.
    @testset "the buffered spline value is the point evaluation" begin
        for bc in (Free(), Dirichlet())
            b = BSplineBasis(UniformMesh(NKNOT - 1, -2.0 .. 2.0), 3, bc)
            c = collect(range(1.0, 2.0; length = nbasis(b)))
            values = zeros(local_width(b))
            for x in (-2.0, -1.9, -0.3, 1.95, 2.0)
                @test VlasovMethods._spline_value!(values, b, c, x) == evaluate(b, c, x)
            end
        end
    end

    @testset "the in-place step passes the failures of the solve to the caller" begin
        mlb, v0 = metriplectic_setup(Float64)
        abstol = abstol_float64()
        nanmlb = MetriplecticLenardBernstein(
            mlb.distribution, mlb.entropy; ν = NaN, bracket = mlb.bracket)
        caught = step_outcome(
            similar(v0), v0, v0, zeros(N, 2), 4, 0.0, ΔT, abstol, 1.0e-50,
            nanmlb)
        @test caught isa ErrorException
        message = caught === nothing ? "" : sprint(showerror, caught)
        @test occursin("did not converge", message)
        @test occursin("iterations = 0", message)
        fastmlb = MetriplecticLenardBernstein(
            mlb.distribution, mlb.entropy; ν = 1e6, bracket = mlb.bracket)
        caught = step_outcome(
            similar(v0), v0, v0, zeros(N, 2), 4, 0.0, ΔT, abstol, 1.0e-50,
            fastmlb)
        @test caught isa DomainError
    end

    # Multi-seed convergence regression guard: shifted-normal particles with both brackets
    # converge across seeds where unaccelerated Picard fails.
    @testset "shifted-normal multi-seed convergence and custom methods" begin
        for bracket in (DoughertyBracket(), JeyakumarBracket())
            for seed in 1:5
                rng = StableRNG(seed)
                npart = 200
                vars = (x = 1:1, v = 2:2, z = 1:2, w = 3:3)
                pdist = ParticleDistribution(
                    1, 1, ParticleList(zeros(Float64, 3, npart); variables = vars))
                v0 = 2.0 .+ randn(rng, npart)
                pdist.particles.v[1, :] .= v0
                pdist.particles.w[1, :] .= 1.0 / npart
                axis = BSplineBasis(UniformMesh(38, -10.0 .. 10.0), 3, Free())
                sdist = SplineDistribution(
                    1, 1, axis, SplineQuadrature(axis), zeros(Float64, nbasis(axis)))
                mlb = MetriplecticLenardBernstein(
                    pdist, CollisionEntropy(sdist); ν = 1.0, bracket)
                abstol = 8 * eps(Float64) * norm(v0)
                h = 8e-4
                H = zeros(Float64, npart, 2)
                v, vn, vm = similar(v0), copy(v0), copy(v0)
                for k in 1:63
                    Picard_iterate_over_particles!(
                        v, vn, vm, H, k, k * h, h, abstol, 1e-50, mlb)
                    v, vn, vm = vm, v, vn
                end
                w = vec(pdist.particles.w)
                E0 = dot(w, v0 .^ 2) / 2
                E1 = dot(w, vn .^ 2) / 2
                @test abs(E1 - E0) / E0 ≤ 1e-12
                @test abs(dot(w, vn) - dot(w, v0)) ≤ 1e-12 * abs(dot(w, v0))
            end
        end

        # Caller-selected `GeometricSolvers` methods via the `method` keyword.
        mlb, v0 = metriplectic_setup(Float64)
        abstol = abstol_float64()
        for m in (GeometricSolvers.Picard(), GeometricSolvers.Broyden(4))
            v = step!(similar(v0), v0, mlb, abstol, Float64; ti = 4, method = m)
            @test norm(step_residual(v, v0, mlb, Float64)) ≤ abstol
            @test maximum(abs, v .- REFERENCE_V) ≤ abstol
        end
    end

    @testset "a Jacobian method, a caller's Fallback and the wrapper's method choice" begin
        mlb, v0 = metriplectic_setup(Float64)
        abstol = abstol_float64()

        # `Newton` evaluates the Jacobian of the residual through ForwardDiff.
        v = step!(similar(v0), v0, mlb, abstol, Float64; ti = 1,
            method = GeometricSolvers.Newton())
        @test norm(step_residual(v, v0, mlb, Float64)) ≤ abstol
        @test maximum(abs, v .- REFERENCE_V) ≤ abstol

        # A `Fallback` of two members gives each `fld(maxiters - 1, 2)` iterations.
        fallback = GeometricSolvers.Fallback(
            GeometricSolvers.Picard(), GeometricSolvers.Anderson(4))
        v = step!(similar(v0), v0, mlb, abstol, Float64; ti = 4, method = fallback)
        @test maximum(abs, v .- REFERENCE_V) ≤ abstol
        caught = step_outcome(similar(v0), v0, v0, zeros(N, 2), 4, 0.0, ΔT, 0.0, 0.0, mlb;
            maxiters = 7, method = fallback)
        @test caught isa ErrorException
        message = caught === nothing ? "" : sprint(showerror, caught)
        @test occursin("iterations = 6", message)

        # The wrapper takes a given `method`, and `Picard(; damping = β)` for `m == 0`.
        picard = GeometricSolvers.Picard(; damping = 0.5)
        for ti in (1, 4)
            v = step!(similar(v0), v0, mlb, abstol, Float64; ti = ti, method = picard)
            @test Picard_iterate_over_particles(zeros(N), v0, v0, zeros(N, 2), ti, 0.0, ΔT,
                3, 0.5, abstol, 1.0e-50, mlb; method = picard) == v
            @test Picard_iterate_over_particles(zeros(N), v0, v0, zeros(N, 2), ti, 0.0, ΔT,
                0, 0.5, abstol, 1.0e-50, mlb) == v
        end
    end

    # The residual is `NaN` at a trial point where the model throws a `DomainError`, for every
    # method, and a failed solve throws the last such `DomainError`.
    @testset "a trial outside the velocity domain" begin
        newton = GeometricSolvers.Newton()
        backtracking = GeometricSolvers.Newton(;
            globalization = GeometricSolvers.Backtracking())
        new_domain_error() = Ref{Union{Nothing, DomainError}}(nothing)

        # The return code of a solve of `method` from the guess `x` at `abstol = 1e-12`, with the
        # residual and the options of the step.
        function solve_code(mlb, v0, x, method)
            params = (
                dist = mlb.distribution, ent = mlb.entropy, vn = v0, Δt = ΔT, mlb = mlb,
                domain_error = new_domain_error())
            options = VlasovMethods._mlb_options(Float64, 1.0e-12, 1.0e-50,
                VlasovMethods._member_iterations(method, 1000))
            solver = VlasovMethods._mlb_solver(zeros(N), method, options)
            return VlasovMethods._run_solve!(solver, copy(x), params, options)[2].code
        end

        # At `1.5 v0` the midpoint `1.25 v0` leaves the domain [-2, 2]; at `v0` it does not. The
        # `Ref` keeps the error over the valid evaluation, for the step to throw on a failed solve.
        @testset "the residual keeps the last DomainError it caught" begin
            mlb, v0 = metriplectic_setup(Float64)
            domain_error = new_domain_error()
            params = (
                dist = mlb.distribution, ent = mlb.entropy, vn = v0, Δt = ΔT, mlb = mlb,
                domain_error = domain_error)
            y = similar(v0)
            VlasovMethods._mlb_residual!(y, 1.5 .* v0, params)
            @test all(isnan, y)
            caught = domain_error[]
            @test caught isa DomainError
            VlasovMethods._mlb_residual!(y, v0, params)
            @test y == .-step_residual(v0, v0, mlb, Float64)
            @test domain_error[] === caught
        end

        # A trial of another length makes the broadcast of the midpoint throw a
        # `DimensionMismatch`, which is no `DomainError`: the residual rethrows the error of `f!`.
        @testset "the residual rethrows an exception other than a DomainError" begin
            mlb, v0 = metriplectic_setup(Float64)
            domain_error = new_domain_error()
            params = (
                dist = mlb.distribution, ent = mlb.entropy, vn = v0, Δt = ΔT, mlb = mlb,
                domain_error = domain_error)
            x = v0[1:(end - 1)]
            model_error = try
                VlasovMethods.f!(similar(x), x, v0, params, ΔT, mlb)
            catch e
                e
            end
            caught = try
                VlasovMethods._mlb_residual!(similar(x), x, params)
            catch e
                e
            end
            @test model_error isa DimensionMismatch
            @test caught isa DimensionMismatch && caught.msg == model_error.msg
            @test domain_error[] === nothing
        end

        # Each case is the domain `[-d, d]`, the collision frequency `ν` and the Hermite guess
        # `5 vm − 4 v0` of `ti = 4` from `vm = (1 − s) v0`. At each, the first trial of a
        # globalized Newton solve, the full Newton step from the guess, puts the midpoint of some
        # particles outside the domain, so the residual there is `NaN` and the solve must back
        # off. Each case has one root near `v0`: the default method from the guesses
        # `vm = (1 − g) v0`, `g ∈ -0.1:0.01:0.1`, and `DogLeg`, `LevenbergMarquardt` and
        # `StrongWolfe` from `g ∈ s .+ (-0.01:0.005:0.01)` give steps within 5.6e-13 of each other
        # at `abstol = 1e-12`, where they converge. Each globalized step must match the step of
        # the default method within `100 abstol`, 180 times that spread; another root of these
        # residuals lies 0.006 or more away. The roots move 0.05 or more from `v0`.
        @testset "a globalized Newton step backs off where the full step leaves the domain" begin
            abstol = 1.0e-12
            cases = ((2.1, 5.0, 0.02), (3.0, 50.0, -0.01), (3.0, 70.0, 0.01))
            globalizations = (GeometricSolvers.DogLeg(),
                GeometricSolvers.LevenbergMarquardt(), GeometricSolvers.StrongWolfe())
            for (d, ν, s) in cases
                mlb, v0 = metriplectic_setup(Float64, N; ν = ν, domain = d)
                vm = (1 - s) .* v0
                guess = 5 .* vm .- 4 .* v0
                J = ForwardDiff.jacobian(x -> step_residual(x, v0, mlb, Float64), guess)
                trial = guess .- J \ step_residual(guess, v0, mlb, Float64)
                @test maximum(abs, (trial .+ v0) ./ 2) > d
                root = similar(v0)
                @test step_outcome(root, v0, vm, zeros(N, 2), 4, 0.0, ΔT, abstol, 1.0e-50,
                    mlb) === nothing
                @test maximum(abs, root .- v0) > 0.05
                for g in globalizations
                    v = similar(v0)
                    caught = step_outcome(v, v0, vm, zeros(N, 2), 4, 0.0, ΔT, abstol,
                        1.0e-50, mlb; method = GeometricSolvers.Newton(; globalization = g))
                    @test caught === nothing && maximum(abs, v .- root) ≤ 100 * abstol
                end
            end
        end

        # `LevenbergMarquardt` at `ν = 1e4` on [-2.1, 2.1] and `Backtracking` at the cases of
        # the testset above (K182) meet trials outside the domain and end `STALLED` or
        # `MAXITERS`; `LevenbergMarquardt` at `ν = 1e6` on [-2, 2] ends `MAXITERS`. The step then
        # throws the last `DomainError` of the model, not the generic error.
        @testset "a failed globalized solve throws the DomainError of its trials" begin
            levenberg = GeometricSolvers.Newton(;
                globalization = GeometricSolvers.LevenbergMarquardt())
            cases = ((levenberg, 2.1, 1.0e4, 0.0, GeometricSolvers.STALLED),
                (levenberg, 2.0, 1.0e6, 0.0, GeometricSolvers.MAXITERS),
                (backtracking, 2.1, 5.0, 0.02, GeometricSolvers.MAXITERS),
                (backtracking, 3.0, 50.0, -0.01, GeometricSolvers.MAXITERS),
                (backtracking, 3.0, 70.0, 0.01, GeometricSolvers.MAXITERS))
            for (method, d, ν, s, code) in cases
                mlb, v0 = metriplectic_setup(Float64, N; ν = ν, domain = d)
                vm = (1 - s) .* v0
                @test solve_code(mlb, v0, 5 .* vm .- 4 .* v0, method) === code
                caught = step_outcome(similar(v0), v0, vm, zeros(N, 2), 4, 0.0, ΔT,
                    1.0e-12, 1.0e-50, mlb; method = method)
                @test caught isa DomainError
                @test caught isa DomainError && caught.val == (-d .. d) &&
                      occursin(r"^[0-9]+ of 64 particles left the velocity domain\.",
                          caught.msg)
            end
        end

        # On [-2.1, 2.1] at `ν = 20` from `vm = v0`, the first member of the default method,
        # `Anderson(4)`, leaves the domain and ends `NONFINITE`; the `Fallback` then runs its
        # damped second member from the guess, which converges. Its step is that of the second
        # member alone with the same `499` iterations, and the `Ref` of the model holds the error
        # of the first member.
        @testset "the default method runs its second member after the first leaves the domain" begin
            mlb, v0 = metriplectic_setup(Float64, N; ν = 20.0, domain = 2.1)
            abstol = abstol_float64()
            first_member, second_member = VlasovMethods._MLB_DEFAULT_METHOD.members
            @test solve_code(mlb, v0, v0, first_member) === GeometricSolvers.NONFINITE
            caught = step_outcome(similar(v0), v0, v0, zeros(N, 2), 4, 0.0, ΔT, abstol,
                1.0e-50, mlb; method = first_member)
            @test caught isa DomainError
            v = similar(v0)
            @test step_outcome(v, v0, v0, zeros(N, 2), 4, 0.0, ΔT, abstol, 1.0e-50, mlb) ===
                  nothing
            @test mlb.picard.domain_error[] isa DomainError
            v2 = similar(v0)
            @test step_outcome(v2, v0, v0, zeros(N, 2), 4, 0.0, ΔT, abstol, 1.0e-50, mlb;
                method = second_member, maxiters = 500) === nothing
            @test maximum(abs, v .- v2) ≤ 10 * abstol
            @test maximum(abs, v .- v0) > 0.05
        end

        # A guess outside the domain leaves no valid iterate: the solve ends on its `NaN`
        # residual, and the step throws the projection's `DomainError`, as the default does.
        @testset "a solve without a valid iterate throws the model's DomainError" begin
            mlb, v0 = metriplectic_setup(Float64, N; ν = 20.0, domain = 2.1)
            vm = 1.04 .* v0          # the guess 5 vm − 4 v0 = 1.2 v0 reaches ±2.4
            for method in (newton, backtracking, VlasovMethods._MLB_DEFAULT_METHOD)
                caught = step_outcome(similar(v0), v0, vm, zeros(N, 2), 4, 0.0, ΔT,
                    1.0e-12, 1.0e-50, mlb; method = method)
                @test caught isa DomainError
                @test caught !== nothing &&
                      startswith(caught.msg, "4 of 64 particles left the velocity domain.")
            end
        end

        # `abstol = 1e10` accepts the guess `v0`, whose midpoint is inside the domain; the
        # update `v0 + Δt v̇(v0)` at `ν = 1e4` is not, and the field at it throws.
        @testset "an accepted state outside the domain throws DomainError" begin
            mlb, v0 = metriplectic_setup(Float64, N; ν = 1.0e4, domain = 2.1)
            for method in (backtracking, VlasovMethods._MLB_DEFAULT_METHOD)
                caught = step_outcome(similar(v0), v0, v0, zeros(N, 2), 4, 0.0, ΔT, 1.0e10,
                    1.0e-50, mlb; method = method)
                @test caught isa DomainError
                @test caught !== nothing &&
                      occursin("particles left the velocity domain", caught.msg)
            end
        end

        # Both members of the default method leave the domain: the step throws the error of the
        # model, with its interval and its message.
        @testset "the default method keeps the error of the model" begin
            mlb, v0 = metriplectic_setup(Float64)
            fastmlb = MetriplecticLenardBernstein(
                mlb.distribution, mlb.entropy; ν = 1e6, bracket = mlb.bracket)
            caught = step_outcome(similar(v0), v0, v0, zeros(N, 2), 4, 0.0, ΔT,
                abstol_float64(), 1.0e-50, fastmlb)
            @test caught isa DomainError
            @test caught !== nothing && caught.val == (-2.0 .. 2.0) &&
                  caught.msg == DEFAULT_DOMAIN_MESSAGE
        end
    end
end
