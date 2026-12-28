using AbstractNeuralNetworks
using CairoMakie
using ElectromagneticFields
using ExplicitImports
using GeometricMachineLearning
using GeometricOptimizers
using Test
using VlasovMethods

# Non-public qualified accesses to upstream internals that have no public spelling;
# `Base.Experimental.register_error_hint` is the documented route for an error hint, and
# `Base.broadcastable` the documented one for a type that broadcasts as a scalar.
const NON_PUBLIC_QUALIFIED = (
    :broadcastable, :Callable, :Experimental, :RefValue,               # Base
    :liblapack_name, :mightalias,                                      # Base
    :register_error_hint,                                              # Base.Experimental
    :RODFT00, :plan_r2r!, :r2r!,                                       # FFTW
    :initial_guess!, :method, :solver,                                 # GeometricIntegratorsBase
    :H5DataStore,                                                      # HDF5
    :BlasInt,                                                          # LinearAlgebra
    Symbol("@blasfunc"))                                               # LinearAlgebra.BLAS

test_explicit_imports(VlasovMethods;
    all_qualified_accesses_are_public = (; ignore = NON_PUBLIC_QUALIFIED))

# All four extensions load with the packages above and pass every ExplicitImports check.
for ext_name in (
    :MultiModalAutoEncoderExt,
    :VlasovMethodsElectromagneticFieldsExt,
    :VlasovMethodsHNNExt,
    :VlasovMethodsMakieExt
)
    ext = Base.get_extension(VlasovMethods, ext_name)
    @test ext isa Module
    test_explicit_imports(ext)
end
