using VlasovMethods
using Documenter

DocMeta.setdocmeta!(VlasovMethods, :DocTestSetup, :(using VlasovMethods); recursive = true)

makedocs(;
    modules = [VlasovMethods],
    authors = "Michael Kraus",
    repo = Remotes.GitHub("JuliaPlasma", "VlasovMethods.jl"),
    sitename = "VlasovMethods.jl",
    format = Documenter.HTML(;
        prettyurls = get(ENV, "CI", "false") == "true",
        canonical = "https://JuliaPlasma.github.io/VlasovMethods.jl",
        edit_link = "main",
        assets = String[]
    ),
    pages = [
        "Home" => "index.md",
        "Getting started" => "manual/getting_started.md",
        "Distribution functions" => [
            "Representations" => "manual/distributions.md",
            "Initial conditions" => "manual/initial_conditions.md",
            "Projections" => "manual/projections.md"
        ],
        "Collisionless models" => [
            "Running a model" => "manual/methods.md",
            "Vlasov–Poisson" => "manual/vlasov_poisson.md",
            "The flow-map method" => "manual/flowmap.md",
            "External electromagnetic fields" => "manual/external_fields.md"
        ],
        "Collision operators" => [
            "Lenard–Bernstein collisions" => "manual/lenard_bernstein.md",
            "Landau collisions" => "manual/landau.md",
            "Collision diagnostics and benchmarks" => "manual/collision_diagnostics.md"
        ],
        "Model reduction" => [
            "Grid-based reduced tensors" => "manual/grid_tensors.md",
            "Reduced-order models" => "manual/reduced_order.md",
            "Multi-modal autoencoder frontends" => "manual/autoencoder.md"
        ],
        "Dynamical low rank" => [
            "Low-rank distributions" => "manual/lowrank.md",
            "Library" => "library/lowrank.md",
            "Coadjoint-orbit library" => "library/coadjoint.md",
            "Coadjoint-orbit library in 2D and 3D" => "library/coadjoint_2d_3d.md"
        ],
        "Plotting" => "manual/plotting.md",
        "Scripts" => [
            "Overview" => "scripts/index.md",
            "Symplectic model reduction" => "scripts/reduced_basis.md",
            "The collision manuscripts" => "scripts/collisions.md",
            "The flow-map runs" => "scripts/flow_map.md",
            "Errors against stored numbers" => "scripts/flow_map_sizes.md"
        ],
        "Library" => [
            "Overview" => "library/index.md",
            "Distributions and projections" => "library/distributions.md",
            "Models and methods" => "library/models.md",
            "Landau collisions" => "library/landau.md",
            "Reduction" => "library/reduction.md",
            "Plotting" => "library/plotting.md"
        ]
    ]
)

deploydocs(;
    repo = "github.com/JuliaPlasma/VlasovMethods.jl",
    devurl = "latest",
    devbranch = "main"
)
