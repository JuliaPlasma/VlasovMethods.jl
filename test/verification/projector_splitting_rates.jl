# Landau and two-stream rates of the projector splitting in Float64; Float32 runs in
# `test/verification/projector_splitting_rates_float32.jl`.

using Test
using VlasovMethods

include(joinpath(@__DIR__, "..", "helpers", "projector_splitting_rates.jl"))

projector_splitting_rate_tests(Float64)
