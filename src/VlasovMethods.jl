module VlasovMethods

using FFTW: FFTW, fft, fft!, ifft, ifft!, plan_fft, plan_fft!, plan_ifft, plan_ifft!
using HDF5: HDF5, attributes, attrs, create_dataset, create_group, h5open
using LinearAlgebra: LinearAlgebra, Diagonal, Hermitian, I, Symmetric, UpperTriangular,
                     cholesky, dot, eigen, issuccess, ldiv!, lmul!, lu!, mul!, norm, qr,
                     qr!, rank, rmul!, schur, svd, svd!, svdvals, transpose!, ×, ⋅
using MultiIndexArrays: multiindex, linearindex, GridTensor, MultiIndexAxis,
                        MultiIndexLazyArray
using Parameters: Parameters, @unpack
using ParticleMethods: ParticleMethods, ParticleList, charge, mass
using PoissonSolvers: PoissonSolvers, PoissonSolver, PoissonSolverFFT,
                      PoissonSolverMatrixFree, PoissonSolverSpline, Potential
using ProgressMeter: ProgressMeter, @showprogress
using Random: Random, AbstractRNG, MersenneTwister, randexp
using ReducedBasisMethods: ReducedTensor
using Sobol: Sobol, SobolSeq
using SparseArrays: SparseMatrixCSC, nonzeros, nzrange, rowvals, sparse
using SpecialFunctions: SpecialFunctions, erf, erfc, erfinv, expint
using StaticArrays: StaticArrays, @SMatrix, MVector, SVector

# The particle sums of the Lenard-Bernstein coefficients add one term at a time to a running sum
# and its error, which keeps the sum in the type of the state to a few ulp.
using GeometricBase.Utils: compensated_summation

# `invariants` of a model and a state adds methods to GeometricBase's function, whose name the
# GeometricIntegrators packages export too, so that the name is one binding for a user of both.
import GeometricBase: invariants, reset!

using SimpleSplines: SimpleSplines, (..), AbstractBSplineBasis, BSplineBasis, Constraint,
                     CyclicBandedLU, Dirichlet, Free, GeneralMesh, GradedMesh,
                     KroneckerMass, Natural, Neumann, Periodic, PeriodicBSplineBasis,
                     RandomMesh, RecombinedBSplineBasis, Robin, Spline, SplineQuadrature,
                     TensorProductBasis, TensorProductQuadrature, UniformMesh, bases,
                     basis_index, basis_integrals, basis_values, breakpoints,
                     contract_workspace, degree, derivative_matrix, domain, evaluate!,
                     evaluate_all, evaluate_all!, l2_projection, l2_projection!,
                     leftendpoint, local_width, mass_solve!, mass_workspace, meshwidth,
                     nbasis, ncells, order, polynomial_reproduction,
                     quadrature_grid_size, quadrature_nodes, quadrature_order,
                     quadrature_weights, quadratures, rightendpoint, stiffness_matrix, ⊗
import SimpleSplines: basis, coefficients, derivative, evaluate, mass_matrix, mass_operator

# The reduced bases of a snapshot sweep are `ReducedBasisMethods`', and the parameter samples that
# index the snapshots are `ReducedComplexityModeling`'s. `h5save` and `h5load` are that package's
# generics, so the methods of `Snapshots` join them rather than GeometricBase's, to which
# ParticleMethods adds its methods.
using ReducedBasisMethods: ReducedBasis, PODSVD, PODEVD, CotangentLiftSVD, CotangentLiftEVD,
                           ComplexSVD, lift
using ReducedComplexityModeling: ParameterSpace
import ReducedComplexityModeling: h5save, h5load

import GeometricEquations

# `import` and not `using`: `GeometricSolvers` exports generic names (`Newton`, `solve`), and
# every use here is qualified as `GeometricSolvers.…`.
import GeometricSolvers

using GeometricBrackets: Arakawa, poisson_apply

# `import A.B` binds only `B`, so the bare module name needs an import of its own for the call
# sites that qualify names as `GeometricIntegrators.…`.
import GeometricIntegrators
import GeometricIntegrators.Integrators
import GeometricIntegratorsBase
import GeometricIntegratorsBase: AbstractDiscreteGradient, AbstractGeometricIntegrator,
                                 discrete_gradient!

# The `Extrapolators` submodule was flattened in GeometricIntegrators 0.18: the names live in
# GeometricIntegratorsBase and are re-exported at the top level, so they are imported from
# there rather than through a submodule path.
import GeometricIntegrators: extrapolate!, HermiteExtrapolation, MidpointExtrapolation
import GeometricIntegrators: DiscreteGradientCache, GonzalezGradient, MeanValueGradient,
                             AVFGradient

# utilities

include("cache.jl")

# abstract types

include("distributions/distribution.jl")
include("projections/projection.jl")
include("methods/method.jl")
include("models/model.jl")
include("examples/example.jl")
include("sampling/sampling.jl")
include("entropies/entropy.jl")

export initialize!

# The spline machinery lives in SimpleSplines: the tensor-product basis, its mass matrix, the
# L² projection and the local evaluation of a basis and its gradient at a point, with per-axis
# degrees, domains and boundary conditions, and with the Kronecker structure of the mass
# operator used rather than assembled. These names are re-exported so that a caller working
# with a `SplineDistribution` does not have to depend on SimpleSplines directly.
export Spline, derivative
export BSplineBasis, PeriodicBSplineBasis, RecombinedBSplineBasis, TensorProductBasis
export UniformMesh, GradedMesh, RandomMesh, GeneralMesh
export Free, Periodic, Dirichlet, Neumann, Natural, Robin, Constraint
export polynomial_reproduction
# `..` builds a domain and every mesh constructor takes one, so it is re-exported for the same
# reason SimpleSplines re-exports it: `UniformMesh(40, -10 .. 10)` failing with `.. not
# defined` is a poor first experience.
export ..
export ncells, nbasis, degree, order, breakpoints, meshwidth, domain
export evaluate, evaluate_all, evaluate_all!, basis_index, local_width
export quadrature_nodes, quadrature_weights, basis_values
export l2_projection, l2_projection!, mass_operator, mass_matrix, mass_solve!

# distribution functions

include("distributions/maxwellian.jl")
include("distributions/particle_distribution.jl")
include("distributions/spline_distribution.jl")
include("distributions/grid_distribution.jl")
include("distributions/tensor_spline_distribution.jl")
include("lowrank/grid_space.jl")
include("lowrank/distribution.jl")
include("lowrank/fields.jl")
include("lowrank/spline_space.jl")
include("lowrank/spline_fields.jl")
include("lowrank/integrator.jl")
include("lowrank/bug.jl")
include("lowrank/projector_splitting.jl")
include("lowrank/projector_splitting_midpoint.jl")
include("lowrank/spline_midpoint.jl")

export ParticleDistribution
export SplineDistribution
export GridDistribution, velocity_moments
export TensorSplineDistribution
export LowRankDistribution, GridFactorSpace
export SplineFactorSpace
export BUG, AugmentedBUG, MidpointBUG, lowrank_step!, LowRankIntegrator
export ProjectorSplitting
export ImplicitMidpointSubsteps
export check_conservation_basis, project_function, project_Maxwellian

# plotting

include("plotting.jl")

export plot_distribution, plot_particles, plot_series, plot_groups, plot_damping,
       plot_phase_space, plot_velocity_projections, animate_velocity_projections
export plot_conservation, plot_entropy, plot_moments, plot_error, plot_convergence,
       plot_cost
export animate_collision_evolution, animate_collision_comparison

# entropy models

include("entropies/collision_entropy.jl")

export CollisionEntropy

# projections

include("projections/potential.jl")
include("projections/distribution.jl")
include("projections/density.jl")

export projection

# numerical methods

include("methods/splitting.jl")
include("methods/geometric_integrator.jl")

export run!
export SplittingMethod
export GeometricIntegrator

# Vlasov models

include("models/vlasov_model.jl")

include("models/collision_operator.jl")
include("models/landau.jl")
include("models/lenard_bernstein.jl")
include("models/lenard_bernstein_conservative.jl")
include("models/lenard_bernstein_metriplectic.jl")
include("models/rescaled_lenard_bernstein_conservative.jl")
include("models/vlasov_poisson.jl")

# The pairwise Landau scheme shares the Landau kernel and exponent check, and its time step
# names `PairwiseLandau`.
include("models/landau_pairwise.jl")
include("methods/discrete_gradient.jl")
include("methods/collision_integrator.jl")

# The `ElectromagneticFields` adapter lives in `ext/VlasovMethodsElectromagneticFieldsExt.jl`
# and loads when both packages are loaded. The field interface is defined by the included model.
include("models/vlasov_with_external_fields.jl")

export VlasovPoisson, UnshiftedKineticEnergy, ShiftedKineticEnergy
export CyclicBracket, WallProjectedBracket
export VlasovWithExternalFields, UniformField, electric_field, magnetic_field
export sodeensemble
export LenardBernstein
export ConservativeLenardBernstein
export RescaledConservativeLenardBernstein
export MetriplecticLenardBernstein
export DoughertyBracket, JeyakumarBracket, LenardBernsteinBracket
export Landau
export PairwiseLandau, GonzalezGradient, MeanValueGradient, AVFGradient,
       discrete_gradient_step!
export CollisionIntegrator, CollisionGeometricIntegrator, DiscreteGradientScheme,
       MidpointScheme, step!

# Example Problems

include("examples/bumpontail.jl")
include("examples/normal.jl")
include("examples/uniform.jl")
include("examples/shiftednormalv.jl")
include("examples/shifteduniform.jl")
include("examples/doublemaxwellian.jl")
include("examples/bump.jl")
include("examples/sum_maxwellian.jl")

# The 2D reference cases of the Landau collision methods: the seeded bi-Maxwellian and double
# Maxwellian, whose moments `test/examples/reference_cases.jl` checks, and the BKW solution, whose
# closed form `scripts/reference_forms.jl` derives. They sample from the seed they hold rather than
# from the global RNG, which the types above seed, so that a sample survives the order in which a
# test run reaches them.
include("examples/anisotropic_bimaxwellian.jl")
include("examples/double_maxwellian_2d.jl")
include("examples/bkw_distribution.jl")
include("examples/skewed_bimodal.jl")
include("examples/ring_distribution.jl")

export BumpOnTail, NormalDistribution, UniformDistribution, ShiftedNormalV,
       ShiftedUniformDistribution, DoubleMaxwellian, Bump, SumMaxwellian
export AnisotropicBiMaxwellian, DoubleMaxwellian2D, BKWDistribution,
       SkewedBimodal, RingDistribution

# grid-based phase-space discretisation

include("gridbased/moments.jl")

include("gridbased/reduced_tensors.jl")

export bracket_tensor, PotentialReducedTensor, VelocityReducedMatrix, FullyReducedTensor

include("gridbased/collisions.jl")

# The grid 1D1V Vlasov–Poisson scheme adds methods whose signatures name `VlasovPoisson` and
# `GeometricIntegrator`, so it is included after both.
include("gridbased/vlasov_poisson_1d1v.jl")

export PeriodicVelocityClosure, BoundedVelocityClosure

# The parity Strang splitting and Schur-reduced parity midpoint integrator step the grid 1D1V
# model with its bracket term and Green's matrix.
include("gridbased/parity.jl")
include("gridbased/parity_midpoint.jl")

export ParitySplitting, ParityMidpoint, parity_split, parity_merge

# The low-rank parity integrators call `parity_split` and `_parity_checks` of the full-rank one.
include("lowrank/parity.jl")
include("lowrank/spline_parity.jl")
include("lowrank/parity_midpoint.jl")

export LowRankParityDistribution, LowRankParitySplitting, LowRankParityMidpoint

# The 1D1V coadjoint-orbit low-rank representation: periodic Fourier and B-spline bases,
# positive density-operator distribution, exact operator invariants, and CFL-free
# exact-Lie–Poisson split-step time integrators.
include("coadjoint/distribution.jl")
include("coadjoint/invariants.jl")
include("coadjoint/integrator.jl")

# 1D1V coadjoint-orbit reflecting-wall Dirichlet sine basis, its density and potential,
# invariants, and split-step integrators.
include("coadjoint/sine_basis.jl")

# CPTP Kraus Lindblad (linear quantum Fokker–Planck) collisions on the 1D1V Fourier orbit.
include("coadjoint/collisions.jl")

# 1D2V Coulomb-gauge coadjoint-orbit Vlasov–Maxwell state, fields, invariants, and integrators.
include("coadjoint/maxwell_distribution.jl")
include("coadjoint/maxwell_integrator.jl")

# Wigner and Husimi readouts of the 1D1V distribution and the 1D2V Vlasov–Maxwell state.
include("coadjoint/readout.jl")

# 2D2V periodic Fourier coadjoint-orbit Vlasov–Poisson and Vlasov–Maxwell states and integrators.
include("coadjoint/magnetic.jl")
include("coadjoint/distribution_2d.jl")
include("coadjoint/maxwell_2d.jl")

# 3D3V periodic Fourier coadjoint-orbit Vlasov–Poisson and Vlasov–Maxwell states and integrators.
include("coadjoint/distribution_3d.jl")
include("coadjoint/maxwell_3d.jl")
include("coadjoint/adiabatic.jl")

export CoadjointFourierBasis, CoadjointSplineBasis, CoadjointOrbitDistribution,
       coadjoint_hbar, coadjoint_magnetic_hbar, coadjoint_landau_distribution,
       coadjoint_landau_maxwell_state, coadjoint_adiabatic_electrons!,
       coadjoint_guiding_center_distribution, coadjoint_seed_density!,
       coadjoint_invariants, wigner_distribution, husimi_distribution
export CoadjointSplitting, CoadjointWorkspace, coadjoint_step!, CoadjointIntegrator
export CoadjointLindbladCollision, CoadjointCollisionWorkspace, coadjoint_collision_step!
export CoadjointMaxwellState, coadjoint_maxwell_fields, coadjoint_maxwell_invariants
export CoadjointMaxwellSplitting, CoadjointMaxwellWorkspace, coadjoint_maxwell_step!,
       CoadjointMaxwellIntegrator
export CoadjointFourierBasis2D, CoadjointOrbitDistribution2D
export CoadjointMaxwellState2D
export CoadjointFourierBasis3D, CoadjointOrbitDistribution3D, CoadjointMaxwellState3D
export CoadjointSineBasis

# The spline 1D1V Vlasov–Poisson model on a `TensorSplineDistribution`, its implicit midpoint
# step and its parity methods name `VlasovPoisson` and `VlasovMethod` in their signatures, so
# they are included after the models and the methods; the parity methods add methods to
# `ParitySplitting` and `ParityMidpoint` of `gridbased/`.
include("splinebased/vlasov_poisson_1d1v.jl")
include("splinebased/parity.jl")
include("splinebased/parity_midpoint.jl")
include("splinebased/metriplectic_lenard_bernstein.jl")
include("splinebased/metriplectic_landau.jl")

export GalerkinMidpoint
export invariants

# The particle-based reduction: the snapshots of a sweep, the reduced bases of the particle and
# of the field snapshot matrix they hold, and the reduced electric field over the full-order
# field of `src/electric_field.jl`.

include("particles/snapshots.jl")

export Snapshots, particle_basis, field_basis

# The full-order electric field, after `models/vlasov_poisson.jl` and `projections/potential.jl`,
# whose `_electric_field` and `_deposit!` it is built on, and before the reduced field of
# `src/particles/electric_field.jl`, which needs the `ElectricField` it defines.
include("electric_field.jl")

export ElectricField, PoissonField, ScaledField

include("particles/electric_field.jl")

export ReducedElectricField, DEIMElectricField

# The reduced march of the analytic quadratic model, after the reduced field above: the leapfrog
# with the χ-scaled timestep, its integrator parameters and its cache. The save and the step are
# internal.
include("particles/time_marching.jl")

export IntegratorParameters, ReducedIntegratorCache, integrate_vp, reduced_integrate_vp

# The flow-map method for the 1D1V Vlasov–Poisson equation: the potential of the windows, the
# method with its run, the result with its evaluation, and the diagnostics.
include("flowmap/potential.jl")
include("flowmap/integrator.jl")
include("flowmap/solution.jl")
include("flowmap/diagnostics.jl")

export FlowMapIntegrator, FourierModes, SpaceTimePotential, FlowMapSolution, flow_map_labels
export dual_residual, loop_integral

# The diagnostics of a sweep. Each takes arrays rather than the `Snapshots` a march writes, so a
# caller whose data is no `Snapshots` uses the same functions.
include("particles/diagnostics.jl")
include("collisions/diagnostics.jl")

export best_and_worst, energy_drift, field_energy_error, growth_rate, potential_error,
       saved_indices, trajectory_errors
export anisotropy_decay_rate, commensurate_bin_edges, weighted_histogram_2d,
       bkw_fourth_moment, relative_entropy, discrete_h_residual, fisher_information,
       positivity_metrics, density_errors, decay_rate, mehler_density, bkw_density,
       bkw_entropy

# The Hamiltonian of the analytic quadratic model, which the reduced ODE and PODE forms of
# `ReducedBasisMethods` take as `∇H!`, and the lift of one of their solutions back to `(q, p)`.
include("particles/reduced_equations.jl")

export AnalyticHamiltonian, lift_solution

# The HNN of the reduced field: the trainer is a package extension, so this declares it and exports
# it, and nothing here loads `GeometricOptimizers`.

include("hnn.jl")

export train_hnn

# The Vlasov frontends of the multi-modal symplectic autoencoder: the parity layers of a spline
# and of a grid, their tie, the dual parity modes, the Klimontovich deposition and its bridge
# loss, and the Kruskal–Oberman free energy. Their methods are a package extension, so this
# declares and exports them, and nothing here loads `GeometricMachineLearning`.

include("rom/multimodal.jl")

export build_spline_parity_factors, build_grid_parity_factors, tie_continuum_frontends!,
       dual_parity_modes, klimontovich_deposition, klimontovich_bridge_loss,
       kruskal_oberman_free_energy

# The functions above that have no methods until a package extension loads, each group with its
# extension and the packages that load it. A call of one of them while its extension is not
# loaded raises a `MethodError`, and the error hint below names the packages to load.
const _EXTENSION_FUNCTIONS = (
    (:VlasovMethodsMakieExt, ("CairoMakie",),
        (plot_distribution, plot_particles, plot_series, plot_groups, plot_damping,
            plot_phase_space, plot_velocity_projections, animate_velocity_projections,
            plot_conservation, plot_entropy, plot_moments, plot_error, plot_convergence,
            plot_cost, animate_collision_evolution, animate_collision_comparison)),
    (:VlasovMethodsHNNExt, ("AbstractNeuralNetworks", "GeometricOptimizers"), (train_hnn,)),
    (:MultiModalAutoEncoderExt, ("GeometricMachineLearning",),
        (build_spline_parity_factors, build_grid_parity_factors,
            tie_continuum_frontends!, dual_parity_modes, klimontovich_deposition,
            klimontovich_bridge_loss, kruskal_oberman_free_energy)))

# Print the hint of a `MethodError` of a function of `_EXTENSION_FUNCTIONS` whose extension is not
# loaded; print nothing for another function, or where the extension is loaded and the arguments
# match none of its methods.
function _extension_hint(io::IO, exception::MethodError)
    for (extension, packages, functions) in _EXTENSION_FUNCTIONS
        if exception.f in functions &&
           Base.get_extension(VlasovMethods, extension) === nothing
            name = nameof(exception.f)
            print(io, "\n\n`", name,
                "` has its methods in the package extension `", extension,
                "`, which loads with ", join(packages, " and "), ": run `using ",
                join(packages, ", "), "` first.")
        end
    end
    return nothing
end

function __init__()
    Base.Experimental.register_error_hint(MethodError) do io, exception, argtypes, kwargs
        _extension_hint(io, exception)
    end
end

end
