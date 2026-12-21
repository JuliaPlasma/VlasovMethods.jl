# Landau and two-stream rates of the projector splitting in Float32; Float64 runs in
# `test/verification/projector_splitting_rates.jl`.

using Test
using VlasovMethods

include(joinpath(@__DIR__, "..", "helpers", "projector_splitting_rates.jl"))

projector_splitting_rate_tests(Float32)
