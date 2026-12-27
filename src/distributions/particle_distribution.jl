@doc raw"""
    ParticleDistribution(xdim, vdim, npart; kwargs...)
    ParticleDistribution(xdim, vdim, particles::ParticleList)

The distribution function as the Klimontovich measure of ``N`` particles,

```math
f_p(x, v) = \sum_{\alpha = 1}^{N} w_\alpha \, \delta(x - x_\alpha) \, \delta(v - v_\alpha) ,
```

with `xdim` position and `vdim` velocity components per particle. It is a
`DistributionFunction{DT, xdim, vdim}`, beside `SplineDistribution` and `GridDistribution`.

The field `particles` is a `ParticleList` of ParticleMethods. The first form gives it the
variables `x`, the `xdim × N` positions, `v`, the `vdim × N` velocities, and `z`, the
`(xdim + vdim) × N` phase-space coordinates, positions first. All three are views of one
`(xdim + vdim) × N` matrix, so a write to one of them changes the others. The weights `w` are a
per-particle parameter of the list, a `1 × N` matrix stored beside the variables, because no
method of this package changes them during a run; `w[1, n]` is the weight of particle `n`.

The first form allocates `npart` particles of `Float64` zeros, with zero weights, and passes
`kwargs` to the `ParticleList` constructor. A caller's `particle_parameters` are stored beside
`w`; passing `variables` in `kwargs` or naming `w` in `particle_parameters` throws an
`ArgumentError`. The second form wraps an existing list, whose
element type is the element type of the distribution. Its list may hold `w` as a variable, for a
scheme that changes the weights.

```julia
dist = ParticleDistribution(1, 1, 1000)
dist.particles.w .= 1 / 1000
```
"""
struct ParticleDistribution{DT, XD, VD, PT <: ParticleList{DT}} <:
       DistributionFunction{DT, XD, VD}
    particles::PT

    function ParticleDistribution(xdim, vdim, particles::PT) where {PT <: ParticleList}
        new{eltype(particles), xdim, vdim, PT}(particles)
    end
end

function ParticleDistribution(
        xdim, vdim, npart::Int; particle_parameters = NamedTuple(), kwargs...)
    haskey(kwargs, :variables) && throw(ArgumentError(
        "ParticleDistribution sets the variables x, v, and z; pass a ParticleList to the " *
        "second form to choose custom variables"))
    haskey(particle_parameters, :w) && throw(ArgumentError(
        "ParticleDistribution sets the per-particle parameter w; write the weights into " *
        "dist.particles.w, or pass a ParticleList to the second form"))
    z = zeros(xdim+vdim, npart)
    vars = (
        x = 1:xdim,
        v = (xdim + 1):(xdim + vdim),
        z = 1:(xdim + vdim)
    )
    pparams = merge(particle_parameters, (w = zeros(1, npart),))
    list = ParticleList(z; variables = vars, particle_parameters = pparams, kwargs...)
    ParticleDistribution(xdim, vdim, list)
end

Base.eltype(::ParticleDistribution{T}) where {T} = T
Base.size(dist::ParticleDistribution) = size(dist.particles)

# function ParticleDistribution(h5::H5DataStore, path::AbstractString = "/")
#     g = h5[path]
#     name = _name(g)

#     minimum = read(g["minimum"])
#     maximum = read(g["maximum"])
#     samples = read(g["samples"])

#     Parameter(name, minimum, maximum, samples)
# end

# function h5save(h5::H5DataStore, dist::ParticleDistribution; path::AbstractString = "/")
#     n = length(dist.particles)
#     g = _create_group(h5, path)

#     attributes(g)["XD"] = xdim(dist)
#     attributes(g)["VD"] = vdim(dist)

#     z = create_dataset(h5, "z", eltype(dist.particles), ((n, 1), (n, -1)), chunk=(n,1))
#     t = create_dataset(h5, "t", eltype(dist.particles), ((1,), (-1,)), chunk=(1,))

#     t[1] = 0
# end

# function h5load(::Type{Parameter}, h5::H5DataStore; path::AbstractString = "/")
#     Parameter(h5, path)
# end
