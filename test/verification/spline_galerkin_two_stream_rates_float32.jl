# The two-stream growth rate of the spline Galerkin model in Float32; the run and the root are
# in `test/helpers/spline_galerkin.jl`, and `spline_galerkin_two_stream_rates.jl` runs it in
# Float64.

using Test
using VlasovMethods

include(joinpath(@__DIR__, "..", "helpers", "spline_galerkin.jl"))

@testset "two-stream rate (Float32)" begin
    two_stream_rate_test(Float32)
end
