# The linear Landau damping rate of the spline Galerkin model in Float64; the run and the root
# are in `test/helpers/spline_galerkin.jl`, and `spline_galerkin_landau_rates_float32.jl` runs
# it in Float32.

using Test
using VlasovMethods

include(joinpath(@__DIR__, "..", "helpers", "spline_galerkin.jl"))

@testset "linear Landau rate (Float64)" begin
    landau_rate_test(Float64)
end
