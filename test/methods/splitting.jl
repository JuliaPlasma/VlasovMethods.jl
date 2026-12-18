using GeometricBase: timesteps
using GeometricEquations: ntime
using GeometricIntegrators: GeometricIntegrators
using GeometricSolutions: GeometricSolutions
using HDF5: HDF5, h5open
using ParticleMethods: ParticleTrajectory
using StaticArrays
using Test
using VlasovMethods

include("../helpers/external_fields.jl")

@testset "run!(::SplittingMethod, h5file), $T" for T in (Float64, Float32)
    # The gyro benchmark's grid: ten periods at a step of `T_g/32`, 320 steps in exact arithmetic,
    # ending one ulp below `10 * T_g`.
    m, B₀ = T(3), T(1.7)
    q = T(2)
    T_g = 2 * T(π) * m / (abs(q) * B₀)
    x₀ = SVector{3, T}(0.3, -0.2, 0.1)
    v₀ = SVector{3, T}(0.7, 0.4, 0.25)
    field = UniformField(zero(SVector{3, T}), SVector{3, T}(0, 0, B₀))
    # a weight other than the helper's zero, which the external fields do not read
    dist = one_particle(T, x₀, v₀)
    dist.particles.w .= T(0.75)
    model = VlasovWithExternalFields(dist, field; charge = q, mass = m)
    method = SplittingMethod(model, (zero(T), prevfloat(10 * T_g)), T_g / 32)

    # `T_g/32` is exact, and `10 * T_g` is half an ulp or less off `320Δt`. The span ends one ulp
    # below that, so the last step of `320Δt` ends past `t₁`: the equation's `ntime` counts it,
    # 320 steps. The solution's grid takes it from GeometricSolutions 0.7.1, 321 points, and drops
    # it up to 0.7.0, whose grid is `t₀:Δt:t₁`, 319 steps on 320 points. `run!` writes one slice
    # per point of the solution's grid on both (K93, K127).
    @test ntime(method.equation) == 320
    @test length(zero(T):(T_g / 32):prevfloat(10 * T_g)) == 320
    sol = GeometricIntegrators.integrate(method.integrator)
    @test length(sol.t) == (pkgversion(GeometricSolutions) ≥ v"0.7.1" ? 321 : 320)

    h5file = joinpath(mktempdir(), "splitting.hdf5")
    @test run!(method, h5file) === model.distribution
    h5open(h5file, "r") do h5
        traj = ParticleTrajectory(h5)

        # one step per time point of the solution, the initial state at the first of them
        @test length(traj) == length(sol.t)
        @test traj[1].z == sol.q[0]
        @test all(traj[n + 1].z == sol.q[n] for n in 1:ntime(sol))
        @test timesteps(traj) == [sol.t[n] for n in 0:ntime(sol)]
        # the last step is the state the run leaves in the model's particles
        @test traj[end].z == sol.q[end]
        @test traj[end].z == model.distribution.particles.z
        # every step holds the weights of the model's list
        @test all(traj[k].w == model.distribution.particles.w for k in eachindex(traj))
    end
end

# A model of the first `ParticleDistribution` form, whose weights are a per-particle parameter and
# no row of the state: the file holds them once, beside the variables, and each step holds the
# `xdim + vdim` rows of the state only.
@testset "run!(::SplittingMethod, h5file) with the weights as a per-particle parameter" begin
    xdim, vdim, npart = 3, 3, 4
    dist = ParticleDistribution(xdim, vdim, npart)
    dist.particles.z .= reshape(range(-1.1, 1.3; length = (xdim + vdim) * npart),
        xdim + vdim, npart)
    dist.particles.w .= [0.1 0.25 0.4 0.75]
    w₀ = copy(dist.particles.w)
    field = UniformField(SVector(0.1, -0.2, 0.05), SVector(0.3, 0.2, 1.7))
    model = VlasovWithExternalFields(dist, field; charge = 2.0, mass = 3.0)
    method = SplittingMethod(model, (0.0, 0.5), 0.1)
    sol = GeometricIntegrators.integrate(method.integrator)

    h5file = joinpath(mktempdir(), "splitting_weights.hdf5")
    run!(method, h5file)
    h5open(h5file, "r") do h5
        # `w` is stored once, as a per-particle parameter, and is no variable
        @test haskey(h5["particle_parameters"], "w")
        @test read(h5["particle_parameters"]["w"]) == w₀
        @test !haskey(h5["variables"], "w")
        @test size(h5["particles"]) == (xdim + vdim, npart, length(sol.t))

        traj = ParticleTrajectory(h5)
        @test length(traj) == length(sol.t)
        @test all(size(traj[k].list) == (xdim + vdim, npart) for k in eachindex(traj))
        @test traj[1].w == traj[end].w == model.distribution.particles.w == w₀
        @test traj[end].z == sol.q[end]
    end
end

# The first step is the initial state of the problem, which the method copied from the model's
# particles when it was built; a later change of the particles reaches neither.
@testset "run!(::SplittingMethod, h5file) writes the initial state of the problem, $T" for T in (
    Float64, Float32)
    x₀ = SVector{3, T}(0.3, -0.2, 0.1)
    v₀ = SVector{3, T}(0.7, 0.4, 0.25)
    field = UniformField(zero(SVector{3, T}), SVector{3, T}(0, 0, 1))
    model = VlasovWithExternalFields(one_particle(T, x₀, v₀), field)
    method = SplittingMethod(model, (zero(T), one(T)), T(0.1))
    z₀ = copy(method.equation.ics.q)
    model.distribution.particles.z .= 0

    h5file = joinpath(mktempdir(), "splitting_initial.hdf5")
    run!(method, h5file)
    h5open(h5file, "r") do h5
        @test ParticleTrajectory(h5)[1].z == z₀
    end
end

# A field that throws at the time `t_fail` or later. The Lorentz kick of a step reads the field at
# the start of the step, so a step of `0.1` from zero throws at the third step for `t_fail = 0.15`.
struct FailingField{T}
    t_fail::T
end

function VlasovMethods.electric_field(field::FailingField, t, x::SVector{3, T}) where {T}
    t ≥ field.t_fail && error("the field fails at t = $t")
    return zero(SVector{3, T})
end

function VlasovMethods.magnetic_field(::FailingField, t, x::SVector{3, T}) where {T}
    SVector{3, T}(0, 0, 1)
end

@testset "run!(::SplittingMethod, h5file) keeps the steps before a step that throws, $T" for T in (
    Float64, Float32)
    x₀ = SVector{3, T}(0.3, -0.2, 0.1)
    v₀ = SVector{3, T}(0.7, 0.4, 0.25)
    tspan, tstep = (zero(T), one(T)), T(0.1)
    model = VlasovWithExternalFields(one_particle(T, x₀, v₀), FailingField(T(0.15)))
    z₀ = copy(model.distribution.particles.z)
    method = SplittingMethod(model, tspan, tstep)
    # the same field before `t_fail`, with no failure
    uniform = UniformField(zero(SVector{3, T}), SVector{3, T}(0, 0, 1))
    sol = GeometricIntegrators.integrate(SplittingMethod(
        VlasovWithExternalFields(one_particle(T, x₀, v₀), uniform), tspan, tstep).integrator)

    h5file = joinpath(mktempdir(), "splitting_fails.hdf5")
    # The garbage collector is off from the run to the count of the open handles of the file, so
    # that no finalizer closes a handle that `run!` leaves open.
    gc_enabled = GC.enable(false)
    nhandles = try
        @test_throws r"^the field fails at t = " run!(method, h5file)
        h5open(h5 -> HDF5.API.h5f_get_obj_count(h5, HDF5.API.H5F_OBJ_FILE), h5file, "r")
    finally
        GC.enable(gc_enabled)
    end
    # the file was closed: only the handle of the reader is open
    @test nhandles == 1
    # the model is not changed
    @test model.distribution.particles.z == z₀
    # the file holds the initial state and two steps
    h5open(h5file, "r") do h5
        traj = ParticleTrajectory(h5)
        @test length(traj) == 3
        @test all(traj[n + 1].z == sol.q[n] for n in 0:2)
        @test timesteps(traj) == [sol.t[n] for n in 0:2]
    end
end
