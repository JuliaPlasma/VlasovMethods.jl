using TOML
using Test
using VlasovMethods

# The 28 functions that the package declares and its extensions give methods, by group: the
# plotting functions of `VlasovMethodsMakieExt`, the trainer of `VlasovMethodsHNNExt` and the
# multi-modal frontends of `MultiModalAutoEncoderExt`.
const PLOTTING = (:plot_distribution, :plot_particles, :plot_series, :plot_groups,
    :plot_damping, :plot_phase_space, :plot_velocity_projections,
    :animate_velocity_projections, :plot_collision_distribution, :plot_drift, :plot_entropy,
    :plot_error, :plot_convergence, :plot_cost, :plot_landau_distribution,
    :plot_landau_conservation, :plot_landau_entropy, :plot_landau_moments,
    :animate_landau_evolution, :animate_landau_comparison)
const HNN = (:train_hnn,)
const MULTIMODAL = (:build_spline_parity_factors, :build_grid_parity_factors,
    :tie_continuum_frontends!, :dual_parity_modes, :klimontovich_deposition,
    :klimontovich_bridge_loss, :kruskal_oberman_free_energy)
const STUBS = (PLOTTING..., HNN..., MULTIMODAL...)

# The phrase that the hint writes and no other text of a `MethodError` holds.
const HINT = "is defined in the package extension"

# The printed error of `f()`, which no function of `STUBS` and not `velocity_moments` has a method
# for, whether its extension is loaded or not.
function printed_error(f)
    exception = try
        f()
        nothing
    catch thrown
        thrown
    end
    @test exception isa MethodError
    return sprint(showerror, exception)
end

@testset "the hint of a function whose extension is not loaded" begin
    # The environment of this file holds the packages of every extension, and a runner may have
    # loaded them in an earlier file, so the calls run in a new process that loads only the
    # package. The process takes the stub names in `ARGS`, and prints each printed error, which
    # extensions are loaded and which of their packages are loaded as TOML.
    program = """
        using TOML
        using VlasovMethods

        errors = Dict{String, String}()
        for name in ARGS
            exception = try
                getfield(VlasovMethods, Symbol(name))()
                nothing
            catch thrown
                thrown
            end
            errors[name] = exception isa MethodError ? sprint(showerror, exception) :
                           "not a MethodError: " * repr(exception)
        end
        loaded = Dict(string(extension) => Base.get_extension(VlasovMethods, extension) !== nothing
                      for extension in (:VlasovMethodsMakieExt, :VlasovMethodsHNNExt,
                          :MultiModalAutoEncoderExt))
        packages = Dict(string(package) => any(m -> nameof(m) === package, Base.loaded_modules_array())
                        for package in (:CairoMakie, :AbstractNeuralNetworks, :GeometricOptimizers,
                            :GeometricMachineLearning))
        TOML.print(Dict("errors" => errors, "loaded" => loaded, "packages" => packages))
        """
    command = `$(Base.julia_cmd()) --startup-file=no --project=$(Base.active_project()) -e $program $(string.([STUBS..., :velocity_moments]))`
    output = IOBuffer()
    process = run(pipeline(ignorestatus(command); stdout = output, stderr = stderr))
    @test success(process)
    result = TOML.parse(String(take!(output)))
    errors = result["errors"]

    # The process loads no extension, so each call meets a function with no methods. Of the
    # packages of the extensions, it loads `AbstractNeuralNetworks` alone.
    @test result["loaded"] == Dict("VlasovMethodsMakieExt" => false,
        "VlasovMethodsHNNExt" => false, "MultiModalAutoEncoderExt" => false)
    @test result["packages"] == Dict(
        "CairoMakie" => false, "AbstractNeuralNetworks" => true,
        "GeometricOptimizers" => false, "GeometricMachineLearning" => false)

    @testset "plotting" begin
        for name in PLOTTING
            message = errors[string(name)]
            @test startswith(message, "MethodError: no method matching $name()")
            hint = "`$name` $HINT `VlasovMethodsMakieExt`, which loads with CairoMakie: " *
                   "run `using CairoMakie` first."
            @test occursin(hint, message)
            @test !occursin("GeometricMachineLearning", message)
            @test !occursin("GeometricOptimizers", message)
        end
    end

    @testset "train_hnn" begin
        # `ReducedComplexityModeling`, a dependency of the package, loads `AbstractNeuralNetworks`;
        # the extension also needs `GeometricOptimizers`, so it is not loaded, and the hint names
        # both packages.
        message = errors["train_hnn"]
        @test startswith(message, "MethodError: no method matching train_hnn()")
        hint = "`train_hnn` $HINT `VlasovMethodsHNNExt`, which loads with " *
               "AbstractNeuralNetworks and GeometricOptimizers: " *
               "run `using AbstractNeuralNetworks, GeometricOptimizers` first."
        @test occursin(hint, message)
        @test !occursin("CairoMakie", message)
        @test !occursin("GeometricMachineLearning", message)
    end

    @testset "multi-modal frontends" begin
        for name in MULTIMODAL
            message = errors[string(name)]
            @test startswith(message, "MethodError: no method matching $name()")
            hint = "`$name` $HINT `MultiModalAutoEncoderExt`, which loads with " *
                   "GeometricMachineLearning: run `using GeometricMachineLearning` first."
            @test occursin(hint, message)
            @test !occursin("CairoMakie", message)
            @test !occursin("GeometricOptimizers", message)
        end
    end

    @testset "a function that is not an extension's" begin
        message = errors["velocity_moments"]
        @test startswith(message, "MethodError: no method matching velocity_moments()")
        @test !occursin(HINT, message)
    end
end

# The packages of the three extensions, loaded here, after `VlasovMethods`.
using AbstractNeuralNetworks
using CairoMakie
using GeometricMachineLearning
using GeometricOptimizers

@testset "no hint where the extension is loaded" begin
    @test Base.get_extension(VlasovMethods, :VlasovMethodsMakieExt) isa Module
    @test Base.get_extension(VlasovMethods, :VlasovMethodsHNNExt) isa Module
    @test Base.get_extension(VlasovMethods, :MultiModalAutoEncoderExt) isa Module
    for name in (STUBS..., :velocity_moments)
        message = printed_error(getfield(VlasovMethods, name))
        @test startswith(message, "MethodError: no method matching $name()")
        @test !occursin(HINT, message)
    end
end
