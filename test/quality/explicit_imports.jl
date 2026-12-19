using CairoMakie
using ExplicitImports
using GeometricMachineLearning
using Test
using VlasovMethods

# The extensions load with `GeometricMachineLearning` and with `CairoMakie`, so their modules
# exist from here on.
const EXT = Base.get_extension(VlasovMethods, :MultiModalAutoEncoderExt)
const MAKIE_EXT = Base.get_extension(VlasovMethods, :VlasovMethodsMakieExt)

@testset "ExplicitImports" begin
    @test EXT isa Module
    @test MAKIE_EXT isa Module

    # The package imports each name explicitly, lists no explicit import that it does not use,
    # takes each explicit import and each qualified access from the module that owns the name, and
    # qualifies no name with its own module.
    @test check_no_implicit_imports(VlasovMethods) === nothing
    @test check_no_stale_explicit_imports(VlasovMethods) === nothing
    @test check_all_explicit_imports_via_owners(VlasovMethods) === nothing
    @test check_all_qualified_accesses_via_owners(VlasovMethods) === nothing
    @test check_no_self_qualified_accesses(VlasovMethods) === nothing
    # Each explicit import and each qualified access names a public name, except the internals
    # of Base, LinearAlgebra, FFTW and HDF5 below, for which those packages declare no public
    # alternative, and the imports of `multiindex`, `linearindex` and `TanhActivation`, which
    # MultiIndexArrays and AbstractNeuralNetworks do not declare public (K82 in KNOWN_ISSUES.md).
    # `Base.Experimental.register_error_hint` is the route that Julia documents for an error
    # hint.
    @test check_all_qualified_accesses_are_public(VlasovMethods;
        ignore = (:Callable, :Experimental, :RefValue, :checked_add, :liblapack_name,
            :mightalias, :mul_with_overflow, :register_error_hint, :BlasInt,
            Symbol("@blasfunc"), :RODFT00, :plan_r2r!, :r2r!, :H5DataStore)) === nothing
    @test check_all_explicit_imports_are_public(VlasovMethods;
        ignore = (:multiindex, :linearindex, :TanhActivation)) === nothing

    # The multi-modal extension imports each name explicitly, from the module that owns it and
    # declares it public, imports nothing it does not use, and qualifies no name with its own
    # module.
    @test check_no_implicit_imports(EXT) === nothing
    @test check_no_stale_explicit_imports(EXT) === nothing
    @test check_all_explicit_imports_via_owners(EXT) === nothing
    @test check_all_qualified_accesses_via_owners(EXT) === nothing
    @test check_no_self_qualified_accesses(EXT) === nothing
    @test check_all_explicit_imports_are_public(EXT) === nothing
    @test check_all_qualified_accesses_are_public(EXT) === nothing

    # The plotting extension imports each name explicitly and imports nothing it does not use.
    @test check_no_implicit_imports(MAKIE_EXT) === nothing
    @test check_no_stale_explicit_imports(MAKIE_EXT) === nothing
end
