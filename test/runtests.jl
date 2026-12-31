using ParallelTestRunner
using VlasovMethods

const TESTS = [
    "core" => [
        "Spline Distribution" => "distributions/spline_distribution.jl",
        "Grid Distribution" => "distributions/grid_distribution.jl",
        "Tensor Spline Distribution" => "distributions/tensor_spline_distribution.jl",
        "Low-Rank Distribution" => "lowrank/distribution.jl",
        "Low-Rank Fields" => "lowrank/fields.jl",
        "Low-Rank BUG" => "lowrank/bug.jl",
        "Projector Splitting" => "lowrank/projector_splitting.jl",
        "Projector Splitting, Implicit Midpoint" => "lowrank/projector_splitting_midpoint.jl",
        "Low-Rank Spline Space" => "lowrank/spline_space.jl",
        "Low-Rank BUG on Splines" => "lowrank/spline_bug.jl",
        "Implicit Midpoint on Splines" => "lowrank/spline_midpoint.jl",
        "Low-Rank Workspace Guard" => "lowrank/workspace_guard.jl",
        "Particle Distribution" => "distributions/particle_distribution.jl",
        "Bump Example" => "examples/bump.jl",
        "Bump-on-Tail Example" => "examples/bumpontail.jl",
        "Double Maxwellian Example" => "examples/doublemaxwellian.jl",
        "Normal Distribution Example" => "examples/normal.jl",
        "Shifted Normal Example" => "examples/shiftednormalv.jl",
        "Shifted Uniform Example" => "examples/shifteduniform.jl",
        "Sum of Maxwellians Example" => "examples/sum_maxwellian.jl",
        "Uniform Distribution Example" => "examples/uniform.jl",
        "Projections" => "projections/projections.jl",
        "Moment Projections" => "projections/moment_projections.jl",
        "Reduced Tensors" => "gridbased/reduced_tensors.jl",
        "Geometric Integrator" => "methods/geometric_integrator.jl",
        "Splitting Method" => "methods/splitting.jl",
        "Parameter Order" => "integration/parameter_order.jl",
        "Cache Dict" => "cache.jl",
        "Vlasov–Poisson" => "integration/vlasov_poisson.jl",
        "Vlasov with External Fields" => "models/vlasov_with_external_fields.jl",
        "ElectromagneticFields Extension" => "integration/electromagnetic_fields_ext.jl",
        "SODE Ensemble" => "integration/sodeensemble.jl",
        "Names" => "integration/names.jl",
        "Extension Hints" => "integration/extension_hints.jl",
        "Moments" => "gridbased/moments.jl",
        "Vlasov–Poisson Advection" => "models/vlasov_poisson.jl",
        "Grid 1D1V Vlasov–Poisson" => "gridbased/vlasov_poisson_1d1v.jl",
        "Parity Splitting" => "gridbased/parity.jl",
        "Parity Midpoint" => "gridbased/parity_midpoint.jl",
        "Low-Rank Parity Splitting" => "lowrank/parity.jl",
        "Low-Rank Parity Splitting on Splines" => "lowrank/spline_parity.jl",
        "Low-Rank Parity Midpoint" => "lowrank/parity_midpoint.jl",
        "Coadjoint-Orbit Distribution" => "coadjoint/distribution.jl",
        "Coadjoint-Orbit Integrator" => "coadjoint/integrator.jl",
        "Coadjoint-Orbit Sine Basis" => "coadjoint/sine_basis.jl",
        "Coadjoint-Orbit Lindblad Collisions" => "coadjoint/collisions.jl",
        "Coadjoint-Orbit Readouts" => "coadjoint/readout.jl",
        "Coadjoint-Orbit Vlasov–Maxwell Distribution" => "coadjoint/maxwell_distribution.jl",
        "Coadjoint-Orbit Vlasov–Maxwell Integrator" => "coadjoint/maxwell_integrator.jl",
        "Coadjoint-Orbit 2D2V Vlasov–Poisson" => "coadjoint/distribution_2d.jl",
        "Coadjoint-Orbit 2D2V Vlasov–Maxwell" => "coadjoint/maxwell_2d.jl",
        "Coadjoint-Orbit 3D3V Vlasov–Poisson" => "coadjoint/distribution_3d.jl",
        "Coadjoint-Orbit 3D3V Vlasov–Maxwell" => "coadjoint/maxwell_3d.jl",
        "Coadjoint-Orbit External Magnetic Field" => "coadjoint/magnetic.jl",
        "Coadjoint-Orbit Adiabatic & Guiding-Center" => "coadjoint/adiabatic.jl",
        "Spline 1D1V Vlasov–Poisson" => "splinebased/vlasov_poisson_1d1v.jl",
        "Wall-Projected Spline Bracket" => "splinebased/wall_projected_bracket.jl",
        "Spline Parity Splitting" => "splinebased/parity.jl",
        "Spline Parity Midpoint" => "splinebased/parity_midpoint.jl",
        "Snapshots" => "particles/snapshots.jl",
        "Electric Field" => "electric_field.jl",
        "Reduced Electric Field" => "particles/electric_field.jl",
        "Reduced March" => "particles/time_marching.jl",
        "Flow-Map Potential" => "flowmap/potential.jl",
        "Flow-Map Diagnostics" => "flowmap/diagnostics.jl",
        "Flow-Map Integrator" => "flowmap/integrator.jl",
        "Flow-Map Structure" => "flowmap/structure.jl",
        "Flow-Map Solution" => "flowmap/solution.jl",
        "Diagnostics" => "particles/diagnostics.jl",
        "Collision Diagnostics" => "collisions/diagnostics.jl",
        "Reduced Equations" => "particles/reduced_equations.jl",
        "Bump-on-tail Scripts" => "integration/bump_on_tail_scripts.jl",
        "Spline Parity Scripts" => "integration/spline_parity_scripts.jl"
    ],
    "quality" => [
        "Aqua" => "quality/aqua.jl",
        "JET" => "quality/jet.jl",
        "ExplicitImports" => "quality/explicit_imports.jl",
        "Source Scan" => "quality/source_scan.jl",
        "Plotting" => "plotting.jl",
        "Plotting extension" => "integration/makie_extension.jl"
    ],
    "slow" => [
        "Bump-on-tail Runs" => "integration/bump_on_tail_runs.jl",
        "Flow-Map Runs" => "integration/flow_map_runs.jl",
        "Flow-Map Sizes" => "integration/flow_map_sizes.jl",
        "HNN" => "hnn.jl",
        "Multi-modal Vlasov Frontends" => "rom/multimodal_vlasov_frontends.jl",
        "GeometricIntegrators Scaling" => "integration/geometric_integrators_scaling.jl"
    ],
    "collisions" => [
        "Landau Solver" => "integration/landau_solver.jl",
        "Metriplectic Solve" => "integration/metriplectic_solve.jl",
        "Collision Operators" => "integration/collision_operators.jl",
        "Lenard–Bernstein Buffers" => "models/lenard_bernstein_buffers.jl",
        "Lenard–Bernstein Solver" => "models/lenard_bernstein_solver.jl",
        "Metriplectic Lenard–Bernstein Brackets" => "models/lenard_bernstein_metriplectic.jl",
        "Spline Metriplectic Collisions" => "splinebased/metriplectic_collisions.jl",
        "Landau Buffers" => "models/landau.jl",
        "Pairwise Landau" => "models/landau_pairwise.jl",
        "Collision Frequency" => "models/collision_frequency.jl",
        "Discrete Gradient" => "methods/discrete_gradient.jl",
        "Collision Solver Budget" => "methods/method.jl",
        "Reference Cases" => "examples/reference_cases.jl",
        "Collisions" => "gridbased/collisions.jl"
    ],
    "verification" => [
        "Reduced March at T = 1000" => "verification/time_marching.jl",
        "Reduced Equations at T = 100" => "verification/reduced_equations.jl",
        "Bounded Velocity Closure Runs" => "verification/bounded_closure.jl",
        "Low-Rank BUG Landau Rates" => "verification/lowrank_bug_landau_rates.jl",
        "Low-Rank BUG Two-Stream Rates" => "verification/lowrank_bug_two_stream_rates.jl",
        "Low-Rank BUG Two-Stream Rates, Float32" => "verification/lowrank_bug_two_stream_rates_float32.jl",
        "Projector Splitting Rates" => "verification/projector_splitting_rates.jl",
        "Projector Splitting Rates, Float32" => "verification/projector_splitting_rates_float32.jl",
        "Low-Rank Parity Splitting Runs" => "verification/lowrank_parity.jl",
        "Parity Splitting Runs" => "verification/parity.jl"
    ],
    "galerkin" => [
        "Spline Galerkin Energy" => "verification/spline_galerkin_energy.jl",
        "Spline Galerkin Energy, Float32" => "verification/spline_galerkin_energy_float32.jl",
        "Spline Galerkin Landau Rates" => "verification/spline_galerkin_landau_rates.jl",
        "Spline Galerkin Landau Rates, Float32" => "verification/spline_galerkin_landau_rates_float32.jl",
        "Spline Galerkin Two-Stream Rates" => "verification/spline_galerkin_two_stream_rates.jl",
        "Spline Galerkin Two-Stream Rates, Float32" => "verification/spline_galerkin_two_stream_rates_float32.jl"
    ]
]

const SELECTED = filter(!startswith("--"), ARGS)
const GROUPS = isempty(SELECTED) ?
               ["core", "quality", "slow", "collisions", "verification", "galerkin"] :
               SELECTED
const UNKNOWN = setdiff(SELECTED, first.(TESTS))
isempty(UNKNOWN) ||
    error("no test group ", join(UNKNOWN, ", "), " in runtests.jl; its groups are ", join(first.(TESTS), ", "))

runtests(VlasovMethods, filter(startswith("--"), ARGS);
    testsuite = Dict(label => :(include($(joinpath(@__DIR__, path))))
    for (group, files) in TESTS if group in GROUPS for (label, path) in files),
    serial = [label for (group, files) in TESTS if group in ("metal", "cuda")
              for (label, _) in files],
    serial_position = :after,
    retries = 0,
    exeflags = ["--threads=$(Threads.nthreads())"],
    max_default_jobs = max(1, Sys.CPU_THREADS ÷ Threads.nthreads()))
