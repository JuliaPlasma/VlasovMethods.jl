# The two-stream growth rate of the spline Galerkin model in Float64; the run and the root are
# in `test/helpers/spline_galerkin.jl`, and `spline_galerkin_two_stream_rates_float32.jl` runs it
# in Float32.

using Test
using VlasovMethods

include(joinpath(@__DIR__, "..", "helpers", "spline_galerkin.jl"))

@testset "two-stream rate (Float64)" begin
    two_stream_rate_test(Float64)
end
