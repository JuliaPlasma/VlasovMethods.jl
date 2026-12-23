@doc raw"""
    VlasovPoisson(dist::TensorSplineDistribution, potential::Potential;
                  energy_gauge = UnshiftedKineticEnergy(), bracket = CyclicBracket())

The spline Galerkin model of 1D1V Vlasov–Poisson on the tensor spline space of `dist`,
``f = \sum_{ij} A_{ij} \Phi_{ij}`` with ``\Phi_{ij}(x, v) = B_i(x) C_j(v)``. Its field is the
Galerkin field of the cyclically averaged form [`_averaged_form`](@ref),

```math
\mathbb{M}_x \dot{A} \, \mathbb{M}_v = r , \qquad r_{ij} = \bar{T}(\Phi_{ij}, h, f) , \qquad
h = \phi(x) + \frac{v^2 - s}{2} ,
```

with ``s = 0`` for the default [`UnshiftedKineticEnergy`](@ref) and ``s = V^2`` for
[`ShiftedKineticEnergy`](@ref) on a symmetric velocity domain ``[-V, V]``, and with
``\phi = \sum_k \hat\phi_k B_k(x)``, ``\hat\phi`` the solve of `potential.solver` for the
load vector ``\mathbb{M}_x \hat\rho - \bar\rho \, \iota_x`` of the density
``\hat\rho = A \iota_v``, ``(\iota_v)_j = \int C_j \, dv``, ``(\iota_x)_k = \int B_k \, dx``:
the solution of ``-\phi'' = \rho - \bar\rho`` with ``\int \phi \, dx = 0``, for
``\rho = \int f \, dv`` and its mean ``\bar\rho = \int \rho \, dx / L`` on the x-domain of length
``L``, on a uniform or a nonuniform x-mesh. The averaged form is totally antisymmetric, so the
field keeps the quadratic energy [`_spline_energy`](@ref) (``H`` unshifted, or
``\tilde{H} = H - (V^2 / 2) M`` shifted). The mass [`_spline_mass`](@ref) is not kept: its rate is
the boundary flux ``\frac{1}{3} \int \phi'(x) (f(x, V) - f(x, -V)) \, dx`` on the velocity domain
``[-V, V]`` under either gauge, which vanishes where ``f`` does. [`GalerkinMidpoint`](@ref)
steps the model.

With `bracket = `[`WallProjectedBracket`](@ref)`()` the form is
``T'(\Phi_{ij}, h, f) = \bar{T}(P \Phi_{ij}, P h, P f)``, and the field keeps the mass, ``H`` and
the ``L^2`` norm under either gauge.

The model's `work` is the matrix of the weights of the tensor quadrature of the two bases. The
constructor throws a `TypeError` for an `energy_gauge` other than [`UnshiftedKineticEnergy`](@ref)
and [`ShiftedKineticEnergy`](@ref) and for a `bracket` other than [`CyclicBracket`](@ref) and
[`WallProjectedBracket`](@ref), an `ArgumentError` if `ShiftedKineticEnergy()` is passed on an
asymmetric velocity domain, an `ArgumentError` if `WallProjectedBracket()` is passed with a
velocity basis other than a clamped `Free()` `BSplineBasis`, an `ArgumentError` unless
`potential.solver` is a `PoissonSolverSpline`, and an `ArgumentError` unless the potential's basis
is the x-basis of `dist`: a `PeriodicBSplineBasis` of the same element type, number of functions,
degree and breakpoints.
"""
VlasovPoisson(dist::TensorSplineDistribution, potential::Potential)

function _work(dist::TensorSplineDistribution, potential::Potential)
    solver = potential.solver
    solver isa PoissonSolverSpline || throw(ArgumentError(
        "the potential of the spline Vlasov–Poisson model solves -φ'' = ρ by a " *
        "PoissonSolverSpline on the x-basis of the distribution; got a " *
        "$(nameof(typeof(solver)))"))
    b, xb = basis(potential), dist.xbasis
    same = b isa PeriodicBSplineBasis && eltype(b) === eltype(xb) &&
           nbasis(b) == nbasis(xb) &&
           degree(b) == degree(xb) && breakpoints(b) == breakpoints(xb)
    same || throw(ArgumentError(
        "the potential of the spline Vlasov–Poisson model is on the x-basis of the " *
        "distribution, $(nbasis(xb)) functions of degree $(degree(xb)) in $(eltype(xb)) on " *
        "$(first(breakpoints(xb))) .. $(last(breakpoints(xb))); got $(nbasis(b)) functions of " *
        "degree $(degree(b)) in $(eltype(b)) on $(first(breakpoints(b))) .. " *
        "$(last(breakpoints(b)))"))
    return quadrature_weights(dist.xquadrature) * quadrature_weights(dist.vquadrature)'
end

function _check_coefficients(dist::TensorSplineDistribution, A::AbstractMatrix)
    size(A) == size(dist.coefficients) || throw(DimensionMismatch(
        "a coefficient matrix of the distribution has the size $(size(dist.coefficients)); " *
        "got $(size(A))"))
    return nothing
end

# the values of the spline of A and of its two first derivatives at the nodes of the tensor
# quadrature: (a, ∂ₓa, ∂ᵥa)
function _tensor_values(dist::TensorSplineDistribution, A::AbstractMatrix)
    X0, X1 = basis_values(dist.xquadrature, 0), basis_values(dist.xquadrature, 1)
    V0, V1 = basis_values(dist.vquadrature, 0), basis_values(dist.vquadrature, 1)
    XA = transpose(X0) * A
    return (XA * V0, (transpose(X1) * A) * V0, XA * V1)
end

@doc raw"""
    _galerkin_form(dist::TensorSplineDistribution, a, b, c)

The Galerkin trilinear form of the canonical bracket on the coefficient matrices `a`, `b` and
`c` of the bases of `dist`,

```math
T(a, b, c) = \int\!\!\int a \, (\partial_x b \, \partial_v c - \partial_v b \, \partial_x c)
\, dx \, dv ,
```

by the tensor rule of the two default `SplineQuadrature`s, whose ``\lceil 3p/2 \rceil`` Gauß
points per cell integrate the product exactly for the degree ``p``. On a clamped velocity basis
``T`` is antisymmetric in ``(b, c)``, and in ``(a, b)`` only up to the boundary terms at the ends
of the velocity domain. Throws a `DimensionMismatch` unless each matrix has the size of the
coefficients of `dist`.
"""
function _galerkin_form(
        dist::TensorSplineDistribution, a::AbstractMatrix, b::AbstractMatrix,
        c::AbstractMatrix)
    foreach(m -> _check_coefficients(dist, m), (a, b, c))
    W = quadrature_weights(dist.xquadrature) * quadrature_weights(dist.vquadrature)'
    a0, _, _ = _tensor_values(dist, a)
    _, bx, bv = _tensor_values(dist, b)
    _, cx, cv = _tensor_values(dist, c)
    return sum(W .* a0 .* (bx .* cv .- bv .* cx))
end

@doc raw"""
    _averaged_form(dist::TensorSplineDistribution, a, b, c)

The cyclic average of [`_galerkin_form`](@ref),

```math
\bar{T}(a, b, c) = \frac{1}{3} \left( T(a, b, c) + T(b, c, a) + T(c, a, b) \right) ,
```

which is totally antisymmetric on any bases, the Galerkin analogue of Arakawa's bracket. With the
energy gradient ``h``, ``\bar{T}(h, h, f) = 0``.
"""
function _averaged_form(
        dist::TensorSplineDistribution, a::AbstractMatrix, b::AbstractMatrix,
        c::AbstractMatrix)
    return (_galerkin_form(dist, a, b, c) + _galerkin_form(dist, b, c, a) +
            _galerkin_form(dist, c, a, b)) / 3
end

# the load vector b = Mx ρ̂ of the density ρ̂ = A ι_v, (ι_v)ⱼ = ∫ Cⱼ dv, and the coefficients φ̂
# of the potential of A, or of the load b: the solution of -φ'' = ρ - ρ̄ for the mean
# ρ̄ = ∫ρ dx / L, whose load b - ρ̄ ι_x, (ι_x)ₖ = ∫ Bₖ dx, sums to zero, taken with ∫φ dx = 0, so
# that φ̂ is the gradient of the field energy ½ φ̂ᵀ b in b. On a uniform mesh ι_x is constant, and
# both steps change the solver's mean-free solution by round-off only.
function _spline_load(model, A)
    dist = model.distribution
    mass_matrix(dist.xquadrature) * (A * basis_integrals(dist.vquadrature))
end
_spline_potential(model, A) = _load_potential(model, _spline_load(model, A))
function _load_potential(model, b)
    ι = basis_integrals(model.distribution.xquadrature)
    L = sum(ι)
    φ̂ = PoissonSolvers.solve(model.potential.solver, b .- (sum(b) / L) .* ι)
    return φ̂ .- dot(ι, φ̂) / L
end

# h = φ + (v² - shift)/2, or φ alone, at the nodes of the tensor quadrature, with its two
# derivatives: h is a matrix, ∂ₓh a column and ∂ᵥh a row, which the products of the bracket
# broadcast
function _hamiltonian_values(dist, φ̂, kinetic::Bool, shift = zero(eltype(φ̂)))
    T = eltype(φ̂)
    X0, X1 = basis_values(dist.xquadrature, 0), basis_values(dist.xquadrature, 1)
    v = permutedims(quadrature_nodes(dist.vquadrature))
    k = kinetic ? one(T) : zero(T)
    return (transpose(X0) * φ̂ .+ k .* (v .^ 2 .- shift) ./ 2, transpose(X1) * φ̂, k .* v)
end

# r[i, j] = T̄(Φᵢⱼ, h, f) for the h of `_hamiltonian_values` and the f of A, the sum of
#   T(Φ, h, f) = ∫ Φ (hₓ f_v − h_v fₓ),  T(h, f, Φ) = ∫ h (fₓ Φ_v − f_v Φₓ),
#   T(f, Φ, h) = ∫ f (Φₓ h_v − Φ_v hₓ),
# collected by the factor of the test function: G00 multiplies Φ, G01 Φ_v and G10 Φₓ
function _averaged_bracket(dist, W, (h, hx, hv), A)
    f, fx, fv = _tensor_values(dist, A)
    X0, X1 = basis_values(dist.xquadrature, 0), basis_values(dist.xquadrature, 1)
    V0, V1 = basis_values(dist.vquadrature, 0), basis_values(dist.vquadrature, 1)
    G00 = W .* (hx .* fv .- hv .* fx)
    G01 = W .* (h .* fx .- f .* hx)
    G10 = W .* (f .* hv .- h .* fv)
    r = X0 * (G00 * transpose(V0) .+ G01 * transpose(V1)) .+ X1 * (G10 * transpose(V0))
    return r ./ 3
end

# The projection P g = g - ℓ₁(g) 1 of `WallProjectedBracket`, ℓ₁(g) the x-mean of the mean of
# the two wall traces of g. The end functions of the clamped v-basis are 1 at their wall and all
# others 0, so ℓ₁(Φᵢⱼ) = (ι_x)ᵢ / 2L for j = 1 and j = nv, and 0 otherwise. The coefficients of 1
# are ones, by the partition of unity.

# the shift s of the Hamiltonian φ + (v² - s)/2 that the bracket of the model takes: that of the
# gauge, or s/2 = ℓ₁(v²/2), with which it is P h, because ∫φ dx = 0
_hamiltonian_shift(model) = _hamiltonian_shift(model, model.bracket)
function _hamiltonian_shift(model, ::CyclicBracket)
    _kinetic_shift(model.distribution.vbasis, model.energy_gauge)
end
function _hamiltonian_shift(model, ::WallProjectedBracket)
    I = domain(model.distribution.vbasis)
    return (leftendpoint(I)^2 + rightendpoint(I)^2) / 2
end

# P f from `f`, the values or the coefficients of the spline of A, in place
_project_state!(f, ::CyclicBracket, dist, A) = f
function _project_state!(f, ::WallProjectedBracket, dist, A)
    ι = basis_integrals(dist.xquadrature)
    ℓ = @views (dot(ι, A[:, begin]) + dot(ι, A[:, end])) / (2 * sum(ι))
    f .-= ℓ
    return f
end

# The coefficients of the projected state, copying `A` only when the bracket projects it
_projected_coefficients(::CyclicBracket, dist, A) = A
function _projected_coefficients(bracket::WallProjectedBracket, dist, A)
    _project_state!(copy(A), bracket, dist, A)
end

# T̄(P Φᵢⱼ, ·, ·) = r[i, j] - ℓ₁(Φᵢⱼ) T̄(1, ·, ·) from r[i, j] = T̄(Φᵢⱼ, ·, ·), in place, with
# T̄(1, ·, ·) = Σ r
_project_load!(r, ::CyclicBracket, dist) = r
function _project_load!(r, ::WallProjectedBracket, dist)
    ι = basis_integrals(dist.xquadrature)
    c = sum(r) / (2 * sum(ι))
    @views r[:, begin] .-= c .* ι
    @views r[:, end] .-= c .* ι
    return r
end

@doc raw"""
    _spline_1d1v_rhs!(Ȧ, model::VlasovPoisson{1, 1, <:TensorSplineDistribution}, A)

Write the field of the spline Galerkin model at the coefficients `A` into `Ȧ`, and return `Ȧ`:

```math
\dot{A} = \mathbb{M}_x^{-1} r \, \mathbb{M}_v^{-1} , \qquad
r_{ij} = \bar{T}(\Phi_{ij}, h, f) , \qquad h = \phi(f) + \frac{v^2 - s}{2} ,
```

with ``f`` the spline of `A`, ``\bar{T}`` the form [`_averaged_form`](@ref), and ``s = 0`` for
[`UnshiftedKineticEnergy`](@ref) or ``s = V^2`` for [`ShiftedKineticEnergy`](@ref). For the
[`WallProjectedBracket`](@ref), ``r_{ij} = \bar{T}(P \Phi_{ij}, P h, P f)``. The field is
in the element type of `A`, the element type of the model. Throws a `DimensionMismatch` unless `Ȧ`
and `A` have the size of the coefficients of the model's distribution.
"""
function _spline_1d1v_rhs!(Ȧ::AbstractMatrix,
        model::VlasovPoisson{1, 1, <:TensorSplineDistribution{T}},
        A::AbstractMatrix{T}) where {T}
    dist = model.distribution
    _check_coefficients(dist, Ȧ)
    _check_coefficients(dist, A)
    shift = _hamiltonian_shift(model)
    hg = _hamiltonian_values(dist, _spline_potential(model, A), true, shift)
    PA = _projected_coefficients(model.bracket, dist, A)
    r = _project_load!(_averaged_bracket(dist, model.work, hg, PA), model.bracket, dist)
    Ȧ .= _tensor_mass_solve(dist.xquadrature, dist.vquadrature, r)
    return Ȧ
end

function _spline_kinetic_energy(
        dist::TensorSplineDistribution{T}, A::AbstractMatrix{T}, shift) where {T}
    qv = dist.vquadrature
    kinetic = basis_values(qv, 0) *
              (quadrature_weights(qv) .* (quadrature_nodes(qv) .^ 2 .- shift) ./ 2)
    return dot(basis_integrals(dist.xquadrature), A * kinetic)
end

@doc raw"""
    _spline_energy(model::VlasovPoisson{1, 1, <:TensorSplineDistribution}, A[, s])

The energy of the spline Galerkin model at the coefficients `A`,

```math
H_s = \sum_{ij} \Big( \int B_i \, dx \Big) A_{ij} \Big( \int C_j \frac{v^2 - s}{2} \, dv \Big)
+ \frac{1}{2} \hat\phi^\mathsf{T} (\mathbb{M}_x \hat\rho) ,
```

with ``s = 0`` for [`UnshiftedKineticEnergy`](@ref) (the physical energy ``H``) and ``s = V^2``
for [`ShiftedKineticEnergy`](@ref) (the shifted energy ``\tilde{H} = H - (V^2 / 2) M``). The
default `s` is that of the gauge of `model`; `s = 0` gives ``H`` in either gauge. The energy is
quadratic in `A`, with the gradient ``\nabla H_s = \mathbb{M}_x \hat{h}_s \, \mathbb{M}_v`` for the
coefficients ``\hat{h}_s`` of ``h_s = \phi + (v^2 - s)/2``. For the default `s` of the model's
gauge, ``h_s`` is the Hamiltonian ``h`` of [`_spline_1d1v_rhs!`](@ref), so
``\nabla H_s \cdot \dot{A} = \bar{T}(h, h, f) = 0`` with the [`CyclicBracket`](@ref) (for another
`s`, the rate differs by ``((s_{\text{model}} - s)/2)\,\dot{M}``). With the
[`WallProjectedBracket`](@ref), ``\dot{M} = 0`` and ``\nabla H_s \cdot \dot{A} = T'(h_s, h, f) = 0``
for any `s`.
"""
function _spline_energy(model::VlasovPoisson{1, 1, <:TensorSplineDistribution{T}},
        A::AbstractMatrix{T},
        shift = _kinetic_shift(model.distribution.vbasis, model.energy_gauge)) where {T}
    dist = model.distribution
    _check_coefficients(dist, A)
    load = _spline_load(model, A)
    φ̂ = _load_potential(model, load)
    return _spline_kinetic_energy(dist, A, shift) + dot(φ̂, load) / 2
end

@doc raw"""
    _spline_mass(model::VlasovPoisson{1, 1, <:TensorSplineDistribution}, A)

The mass ``\sum_{ij} (\int B_i \, dx) A_{ij} (\int C_j \, dv)`` of the coefficients `A`. Its rate
under the field of the [`CyclicBracket`](@ref) is the boundary flux of [`VlasovPoisson`](@ref) on a
tensor spline distribution, and zero under that of the [`WallProjectedBracket`](@ref).
"""
function _spline_mass(model::VlasovPoisson{1, 1, <:TensorSplineDistribution{T}},
        A::AbstractMatrix{T}) where {T}
    dist = model.distribution
    _check_coefficients(dist, A)
    return dot(basis_integrals(dist.xquadrature), A * basis_integrals(dist.vquadrature))
end

@doc raw"""
    GalerkinMidpoint(model::VlasovPoisson{1, 1, <:TensorSplineDistribution}, tspan::Tuple,
        tstep::Real; tol = 4eps(T), max_iterations = 10)

The implicit midpoint rule for the spline Galerkin model `model` over the time span `tspan` with
the step `tstep`, both converted to the element type `T` of the distribution. One step of ``\tau``
from ``A`` is ``A \leftarrow Y``, the solution of

```math
F(Y) = Y - A - \tau \, \mathbb{M}_x^{-1} r(\bar{f}) \, \mathbb{M}_v^{-1} = 0 ,
```

with ``\bar{f}`` the spline of ``(A + Y)/2`` and ``r`` the matrix of [`_spline_1d1v_rhs!`](@ref)
with ``h = \phi(\bar{f}) + (v^2 - s)/2`` for the gauge of `model`. The field is the gradient of
the quadratic energy [`_spline_energy`](@ref) under a totally antisymmetric form, so the step
keeps that energy to the tolerance of the solve. With the [`WallProjectedBracket`](@ref) it also
keeps the mass and the energy ``H`` of [`UnshiftedKineticEnergy`](@ref), under either gauge.

The solve is GeometricSolvers' Newton method on the vector `vec(Y)`, from `vec(A)`, with GMRES
of one unrestarted Krylov cycle of dimension 100 and the constant forcing ``10^{-3}``, and the
exact Jacobian-vector product

```math
W - \frac{\tau}{2} \mathbb{M}_x^{-1} \left( r_{\phi(W)}(\bar{f}) + r_{h(\bar{f})}(W) \right)
\mathbb{M}_v^{-1} ,
```

with ``r_h(f)`` the matrix ``r`` for the Hamiltonian ``h`` and the state ``f``; the first term
takes ``h = \phi(W)``, without the kinetic energy. It stops at
``\|F\|_2 \le \max(\mathrm{tol} \, \|A\|_2, \varphi)``, with the Euclidean norm of the entries, after
at most `max_iterations` Newton iterations. Here ``\varphi`` is the round-off floor of the residual,

```math
\varphi = \min \left( 4 \, \|3 J(a/3) - J(a)\|_2 , \sqrt{\mathrm{eps}(T)} \, \|A\|_2 \right) ,
\qquad a = \mathrm{vec}(A) ,
```

with ``J`` the derivative above at ``Y = A``. ``J`` is linear, so the difference is the round-off
of its evaluation, which grows with the mesh and the step and depends on the gauge. `tol` is
therefore a lower limit of the target, and `tol = 0` stops at the floor.

The method holds a copy of the coefficients of the distribution at construction, which every
[`run!`](@ref) starts from. The constructor throws an `ArgumentError` when a coefficient is not
finite, when `tstep` is not finite and positive in `T`, when `tspan` is not two finite `Real`
times in `T` or runs backward, when `tol` is not finite and non-negative in `T`, when
`max_iterations` is outside `0:typemax(Int32)`, or when any of `tstep`, `tspan` entries, `tol`
or `max_iterations` is a `Bool`, and an `InexactError` when
`GeometricIntegrators.TimeSeries(t₀, t₁, τ)` overflows `Int`.
"""
struct GalerkinMidpoint{T, MT <: VlasovPoisson, AT <: AbstractMatrix{T}} <: VlasovMethod
    model::MT
    tspan::Tuple{T, T}
    tstep::T
    initial::AT
    tol::T
    max_iterations::Int
end

function GalerkinMidpoint(model::VlasovPoisson{1, 1, <:TensorSplineDistribution{T}},
        tspan::Tuple, tstep::Real; tol::Real = 4eps(T),
        max_iterations::Integer = 10) where {T}
    A = model.distribution.coefficients
    all(isfinite, A) || throw(ArgumentError(
        "the coefficients of the distribution of GalerkinMidpoint are finite; got " *
        "$(A[findfirst(!isfinite, A)]) at $(Tuple(findfirst(!isfinite, A)))"))
    t₀, t₁, τ, tol_T, max_iter = _validate_time_solver_args(
        T, tspan, tstep, tol, max_iterations)
    initial = copy(A)
    return GalerkinMidpoint{T, typeof(model), typeof(initial)}(
        model, (t₀, t₁), τ, initial, tol_T, max_iter)
end

# Reusable workspace for `GalerkinMidpoint` residual, Jacobian-vector product, and multi-step `run!`.
# Holds all quadrature-grid and coefficient-sized scratch arrays, the Kronecker mass operator and
# workspace, precomputed kinetic-energy node vectors, the cached midpoint state `(f̄_val, f̄_x,
# f̄_v)` and `(hf_mat, hfx)` keyed by `f̄_y`, and the two vectors of `_midpoint_noise!`.
struct _GalerkinMidpointWorkspace{T, KM, KW}
    km::KM
    mwork::KW
    A::Matrix{T}
    y_guess::Vector{T}
    f̄::Matrix{T}
    W::Matrix{T}
    f̄_y::Vector{T}
    X0_A::Matrix{T}
    X1_A::Matrix{T}
    f̄_val::Matrix{T}
    f̄_x::Matrix{T}
    f̄_v::Matrix{T}
    w_val::Matrix{T}
    w_x::Matrix{T}
    w_v::Matrix{T}
    G00::Matrix{T}
    G01::Matrix{T}
    G10::Matrix{T}
    T0::Matrix{T}
    T1::Matrix{T}
    R::Matrix{T}
    M_out::Matrix{T}
    rho::Vector{T}
    load::Vector{T}
    rhs_p::Vector{T}
    phi::Vector{T}
    hW::Vector{T}
    hWx::Vector{T}
    hf_mat::Matrix{T}
    hfx::Vector{T}
    hfv::LinearAlgebra.Transpose{T, Vector{T}}
    kv::Vector{T}
    noise_w::Vector{T}
    noise_J::Vector{T}
end

function _galerkin_midpoint_workspace(
        model::VlasovPoisson{1, 1, <:TensorSplineDistribution{T}}) where {T}
    dist = model.distribution
    xq, vq = dist.xquadrature, dist.vquadrature
    nx, nv = size(dist.coefficients)
    Qx = length(quadrature_nodes(xq))
    Qv = length(quadrature_nodes(vq))
    km = KroneckerMass(mass_operator(xq), mass_operator(vq))
    mwork = mass_workspace(km, T)
    v_nodes = quadrature_nodes(vq)
    shift = _hamiltonian_shift(model)
    kv = T[(v_nodes[j]^2 - shift) / 2 for j in 1:Qv]
    hfv = transpose(collect(T, v_nodes))
    return _GalerkinMidpointWorkspace{T, typeof(km), typeof(mwork)}(
        km, mwork,
        Matrix{T}(undef, nx, nv),
        Vector{T}(undef, nx * nv),
        Matrix{T}(undef, nx, nv),
        Matrix{T}(undef, nx, nv),
        fill(T(NaN), nx * nv),
        Matrix{T}(undef, Qx, nv),
        Matrix{T}(undef, Qx, nv),
        Matrix{T}(undef, Qx, Qv),
        Matrix{T}(undef, Qx, Qv),
        Matrix{T}(undef, Qx, Qv),
        Matrix{T}(undef, Qx, Qv),
        Matrix{T}(undef, Qx, Qv),
        Matrix{T}(undef, Qx, Qv),
        Matrix{T}(undef, Qx, Qv),
        Matrix{T}(undef, Qx, Qv),
        Matrix{T}(undef, Qx, Qv),
        Matrix{T}(undef, Qx, nv),
        Matrix{T}(undef, Qx, nv),
        Matrix{T}(undef, nx, nv),
        Matrix{T}(undef, nx, nv),
        Vector{T}(undef, nx),
        Vector{T}(undef, nx),
        Vector{T}(undef, nx),
        Vector{T}(undef, nx),
        Vector{T}(undef, Qx),
        Vector{T}(undef, Qx),
        Matrix{T}(undef, Qx, Qv),
        Vector{T}(undef, Qx),
        hfv,
        kv,
        Vector{T}(undef, nx * nv),
        Vector{T}(undef, nx * nv))
end

function _tensor_values!(val::Matrix{T}, fx::Matrix{T}, fv::Matrix{T},
        ws::_GalerkinMidpointWorkspace{T}, dist::TensorSplineDistribution{T},
        A::AbstractMatrix{T}) where {T}
    X0, X1 = basis_values(dist.xquadrature, 0), basis_values(dist.xquadrature, 1)
    V0, V1 = basis_values(dist.vquadrature, 0), basis_values(dist.vquadrature, 1)
    mul!(ws.X0_A, transpose(X0), A)
    mul!(ws.X1_A, transpose(X1), A)
    mul!(val, ws.X0_A, V0)
    mul!(fx, ws.X1_A, V0)
    mul!(fv, ws.X0_A, V1)
    return val, fx, fv
end

# the values and the derivatives of the state that the bracket of the model takes: the spline of
# A, or its projection, which has the same derivatives
function _state_values!(val::Matrix{T}, fx::Matrix{T}, fv::Matrix{T},
        ws::_GalerkinMidpointWorkspace{T}, model, A::AbstractMatrix{T}) where {T}
    _tensor_values!(val, fx, fv, ws, model.distribution, A)
    _project_state!(val, model.bracket, model.distribution, A)
    return val, fx, fv
end

function _spline_potential!(ws::_GalerkinMidpointWorkspace{T}, model,
        A::AbstractMatrix{T}) where {T}
    dist = model.distribution
    mul!(ws.rho, A, basis_integrals(dist.vquadrature))
    mul!(ws.load, mass_matrix(dist.xquadrature), ws.rho)
    ι = basis_integrals(dist.xquadrature)
    L = sum(ι)
    mean_b = sum(ws.load) / L
    @. ws.rhs_p = ws.load - mean_b * ι
    PoissonSolvers.solve!(ws.phi, model.potential.solver, ws.rhs_p)
    mean_φ = dot(ι, ws.phi) / L
    @. ws.phi -= mean_φ
    return ws.phi
end

function _fill_hamiltonian_kinetic!(ws::_GalerkinMidpointWorkspace{T},
        dist::TensorSplineDistribution{T}, φ̂::Vector{T}) where {T}
    X0, X1 = basis_values(dist.xquadrature, 0), basis_values(dist.xquadrature, 1)
    mul!(ws.hW, transpose(X0), φ̂)
    mul!(ws.hfx, transpose(X1), φ̂)
    hf_mat = ws.hf_mat
    hW = ws.hW
    kv_row = transpose(ws.kv)
    @. hf_mat = hW + kv_row
    return (hf_mat, ws.hfx, ws.hfv)
end

function _contract_averaged_bracket!(ws::_GalerkinMidpointWorkspace{T},
        dist::TensorSplineDistribution{T}) where {T}
    X0, X1 = basis_values(dist.xquadrature, 0), basis_values(dist.xquadrature, 1)
    V0, V1 = basis_values(dist.vquadrature, 0), basis_values(dist.vquadrature, 1)
    mul!(ws.T0, ws.G00, transpose(V0))
    mul!(ws.T0, ws.G01, transpose(V1), one(T), one(T))
    mul!(ws.T1, ws.G10, transpose(V0))
    mul!(ws.R, X0, ws.T0)
    mul!(ws.R, X1, ws.T1, one(T), one(T))
    three = T(3)
    R = ws.R
    @. R /= three
    return R
end

# The store of one implicit midpoint step from A: the last iterate `y` of the residual, and the
# Hamiltonian values `h̄` of its midpoint, which the derivative at the same iterate reuses instead
# of solving the potential again. `y` starts as NaN, which equals no iterate, so the derivative
# reads `h̄`, unset before, only after a residual has set both.
function _midpoint_cache(A)
    T = eltype(A)
    return (y = fill(T(NaN), length(A)),
        h̄ = Ref{Tuple{Matrix{T}, Vector{T}, LinearAlgebra.Transpose{T, Vector{T}}}}())
end

@noinline function _throw_midpoint_length_error(n::Int, lengths::Vararg{Int})
    throw(DimensionMismatch(
        "expected midpoint arrays of length $n, got $(join(lengths, ", "))"))
end

# The residual F(y) = y − a − τ Mx⁻¹ r(f̄) Mv⁻¹ of the implicit midpoint step of τ from the
# coefficients A, a = vec(A), at the iterate y = vec(Y), with f̄ the spline of (A + Y)/2. With a
# `cache` of `_midpoint_cache`, it stores a copy of y and the Hamiltonian values of f̄ there.
function _midpoint_residual!(r, model, A, τ, y, cache,
        ws::_GalerkinMidpointWorkspace{T}) where {T}
    Base.require_one_based_indexing(r, A, y)
    dist = model.distribution
    f̄ = ws.f̄
    n = length(f̄)
    (length(r) == n && length(A) == n && length(y) == n) ||
        _throw_midpoint_length_error(n, length(r), length(A), length(y))
    map!((a, b) -> (a + b) / 2, f̄, A, y)
    _state_values!(ws.f̄_val, ws.f̄_x, ws.f̄_v, ws, model, f̄)
    φ̂ = _spline_potential!(ws, model, f̄)
    h̄ = _fill_hamiltonian_kinetic!(ws, dist, φ̂)
    if cache !== nothing
        copyto!(cache.y, y)
        cache.h̄[] = h̄
        copyto!(ws.f̄_y, y)
    else
        fill!(ws.f̄_y, T(NaN))
    end
    Wmat = model.work
    hf_mat, hfx, hfv = h̄
    f_val, f_x, f_v = ws.f̄_val, ws.f̄_x, ws.f̄_v
    @. ws.G00 = Wmat * (hfx * f_v - hfv * f_x)
    @. ws.G01 = Wmat * (hf_mat * f_x - f_val * hfx)
    @. ws.G10 = Wmat * (f_val * hfv - hf_mat * f_v)
    _contract_averaged_bracket!(ws, dist)
    _project_load!(ws.R, model.bracket, dist)
    mass_solve!(ws.M_out, ws.km, ws.R, ws.mwork)
    map!((yi, ai, mi) -> yi - ai - τ * mi, r, y, A, ws.M_out)
    return r
end

function _midpoint_residual!(r, model, A, τ, y, cache = nothing)
    ws = _galerkin_midpoint_workspace(model)
    return _midpoint_residual!(r, model, A, τ, y, cache, ws)
end

# The derivative of `_midpoint_residual!` at y in the direction w. The field is bilinear in
# (h, f), and φ(W) enters h without the kinetic term, so the derivative is exact. φ(W) has a zero
# x-mean, so it is its own projection under `WallProjectedBracket`. With a `cache`
# whose stored iterate equals y in every element, it takes the stored Hamiltonian values of f̄,
# which are those it computes otherwise; a NaN in y never equals the stored copy.
function _midpoint_jvp!(Jv, model, A, τ, y, w, cache,
        ws::_GalerkinMidpointWorkspace{T}) where {T}
    Base.require_one_based_indexing(Jv, A, y, w)
    dist = model.distribution
    n = length(ws.f̄)
    (length(Jv) == n && length(A) == n && length(y) == n && length(w) == n) ||
        _throw_midpoint_length_error(n, length(Jv), length(A), length(y), length(w))
    aliases_ws = cache !== nothing && isassigned(cache.h̄) &&
                 (cache.h̄[][1] === ws.hf_mat || cache.h̄[][2] === ws.hfx)
    hit = cache !== nothing && cache.y == y && (!aliases_ws || ws.f̄_y == y)
    if hit
        hf_mat, hfx, hfv = cache.h̄[]
        if !aliases_ws && ws.f̄_y != y
            fill!(ws.f̄_y, T(NaN))
            f̄ = ws.f̄
            map!((a, b) -> (a + b) / 2, f̄, A, y)
            _state_values!(ws.f̄_val, ws.f̄_x, ws.f̄_v, ws, model, f̄)
        end
    else
        if aliases_ws
            fill!(cache.y, T(NaN))
        end
        fill!(ws.f̄_y, T(NaN))
        f̄ = ws.f̄
        map!((a, b) -> (a + b) / 2, f̄, A, y)
        _state_values!(ws.f̄_val, ws.f̄_x, ws.f̄_v, ws, model, f̄)
        φ̂f = _spline_potential!(ws, model, f̄)
        hf_mat, hfx, hfv = _fill_hamiltonian_kinetic!(ws, dist, φ̂f)
    end
    W = ws.W
    copyto!(W, w)
    _state_values!(ws.w_val, ws.w_x, ws.w_v, ws, model, W)
    φ̂W = _spline_potential!(ws, model, W)
    X0, X1 = basis_values(dist.xquadrature, 0), basis_values(dist.xquadrature, 1)
    mul!(ws.hW, transpose(X0), φ̂W)
    mul!(ws.hWx, transpose(X1), φ̂W)
    Wmat = model.work
    hW, hWx = ws.hW, ws.hWx
    f_val, f_x, f_v = ws.f̄_val, ws.f̄_x, ws.f̄_v
    w_val, w_x, w_v = ws.w_val, ws.w_x, ws.w_v
    # Bracket(hW, f̄) with hvW == 0, fused with Bracket(hf, W).
    @. ws.G00 = Wmat * (hWx * f_v + hfx * w_v - hfv * w_x)
    @. ws.G01 = Wmat * (hW * f_x - f_val * hWx + hf_mat * w_x - w_val * hfx)
    @. ws.G10 = Wmat * (-hW * f_v + w_val * hfv - hf_mat * w_v)
    _contract_averaged_bracket!(ws, dist)
    _project_load!(ws.R, model.bracket, dist)
    mass_solve!(ws.M_out, ws.km, ws.R, ws.mwork)
    half_τ = τ / 2
    map!((wi, mi) -> wi - half_τ * mi, Jv, w, ws.M_out)
    return Jv
end

function _midpoint_jvp!(Jv, model, A, τ, y, w, cache = nothing)
    ws = _galerkin_midpoint_workspace(model)
    return _midpoint_jvp!(Jv, model, A, τ, y, w, cache, ws)
end

# The target of ‖F‖₂ of a midpoint solve from a state of the norm `scale`: `tol * scale`, or the
# round-off floor of the residual where that is larger. The floor is four times the measured
# `noise`: the least residual that Newton's method reaches is 0.3 to 1.9 times the noise in the
# cases of `scripts/spline_residual_floor.jl`, on cubic splines. It is at most √eps(T) ‖A‖, so
# that no solve accepts a state with fewer than half of the digits. A noise that is not finite
# takes that bound, because the comparison is false for it.
function _midpoint_target(tol::T, scale::T, noise::T) where {T}
    bound = sqrt(eps(T)) * scale
    tol_target = ifelse(iszero(tol), zero(T), tol * scale)
    return max(tol_target, 4 * noise < bound ? 4 * noise : bound)
end

# The round-off of the linear part of the residual of a step of τ from the coefficients `ws.A`,
# a = vec(A) = `ws.y_guess`: ‖3 J(a/3) − J(a)‖₂ for the derivative J of the residual at y = a, which
# is linear, so that the difference is zero in exact arithmetic. The factor 3 is no power of two:
# with one, the scaling is exact and the round-off cancels. Overwrites the stored midpoint of `ws`.
function _midpoint_noise!(ws::_GalerkinMidpointWorkspace, model, τ)
    a, w, J = ws.y_guess, ws.noise_w, ws.noise_J
    @. w = a / 3
    _midpoint_jvp!(w, model, ws.A, τ, a, w, nothing, ws)
    _midpoint_jvp!(J, model, ws.A, τ, a, a, nothing, ws)
    @. J = 3 * w - J
    return norm(J)
end

function _midpoint_solver(method::GalerkinMidpoint{T}, ws::_GalerkinMidpointWorkspace{T},
        cache) where {T}
    model, τ = method.model, method.tstep
    A_step = ws.A
    residual!(r, y, p) = _midpoint_residual!(r, model, A_step, τ, y, cache, ws)
    jvp!(Jv, y, w, p) = _midpoint_jvp!(Jv, model, A_step, τ, y, w, cache, ws)
    newton = GeometricSolvers.Newton(;
        linsolve = GeometricSolvers.GMRES(;
            maxiter = 100, forcing = GeometricSolvers.FixedForcing(T(1e-3))),
        jacobian = GeometricSolvers.JVPFunction(jvp!))
    options = GeometricSolvers.Options(T; f_abstol = zero(T), f_reltol = zero(T),
        x_reltol = zero(T), max_iterations = method.max_iterations)
    return GeometricSolvers.init(
        GeometricSolvers.NonlinearProblem(residual!), ws.y_guess, newton; options)
end

function _midpoint_step!(solver, ws::_GalerkinMidpointWorkspace{T}, cache,
        method::GalerkinMidpoint{T}, A::AbstractMatrix{T}, s::Integer) where {T}
    copyto!(ws.A, A)
    copyto!(ws.y_guess, vec(A))
    if cache !== nothing
        fill!(cache.y, T(NaN))
    end
    noise = _midpoint_noise!(ws, method.model, method.tstep)
    fill!(ws.f̄_y, T(NaN))
    target = _midpoint_target(method.tol, norm(ws.A), noise)
    options = GeometricSolvers.Options(T; f_abstol = target, f_reltol = zero(T),
        x_reltol = zero(T), max_iterations = method.max_iterations)
    y, status = GeometricSolvers.solve!(solver, ws.y_guess; options)
    status.code === GeometricSolvers.SUCCESS || error(
        "the implicit midpoint solve of GalerkinMidpoint at step $s returned $(status.code): " *
        "‖F‖ = $(status.fnorm) against the target $target after $(status.iterations) " *
        "iterations")
    return y
end

# One implicit midpoint step of the method from A, the step `s` of a run; an error unless the
# solve ends with SUCCESS. The residual and the derivative share `cache`, which this step owns;
# `nothing` solves the potential of the midpoint in every derivative.
function _midpoint_step(method::GalerkinMidpoint{T}, A::AbstractMatrix{T}, s::Integer,
        cache = _midpoint_cache(A)) where {T}
    ws = _galerkin_midpoint_workspace(method.model)
    solver = _midpoint_solver(method, ws, cache)
    y = _midpoint_step!(solver, ws, cache, method, A, s)
    return reshape(copy(y), size(A))
end

"""
    run!(method::GalerkinMidpoint, h5file)

Advance `method` over its time span from the copy of the initial coefficients that it holds,
write every state into the HDF5 file `h5file`, write the last state into the coefficients of the
model's distribution, and return the distribution.

The time grid is `GeometricIntegrators.TimeSeries(t₀, t₁, τ)`, one time per state, the initial
one included, as for [`run!`](@ref)`(::GeometricIntegrator, h5file)`. The file holds the dataset
`z` of the size `(nx * nv, ntime)`, one column `vec(A)` per state, and the dataset `t` of the
`ntime` times, both in the element type of the distribution. The file is created, or
overwritten, and closed on return, also when a step throws. A solve that does not converge raises
an `ErrorException` that names its return code, `‖F‖` and the number of iterations, and leaves the
distribution unchanged.
"""
function run!(method::GalerkinMidpoint, h5file)
    dist = method.model.distribution
    T = eltype(dist)
    A = copy(method.initial)
    ws = _galerkin_midpoint_workspace(method.model)
    cache = _midpoint_cache(A)
    solver = _midpoint_solver(method, ws, cache)
    z0 = copy(vec(A))

    z_final = _run_h5_trajectory!(
        h5file, T, method.tspan, method.tstep, z0; show_progress = false) do s
        y = _midpoint_step!(solver, ws, cache, method, A, s)
        copyto!(A, y)
        return y
    end

    dist.coefficients .= reshape(z_final, size(A))
    return dist
end

@doc raw"""
    invariants(model::VlasovPoisson, state)

The invariants of a full-order 1D1V `state` of `model`, whose distribution is a
[`TensorSplineDistribution`](@ref) or a [`GridDistribution`](@ref), as the named tuple
`(; mass, momentum, energy, evolved_energy, l2, minimum)` in the element type of the distribution:

| field | value |
|:--|:--|
| `mass` | ``M = \int\!\!\int f \, dx \, dv`` |
| `momentum` | ``\int\!\!\int v f \, dx \, dv`` |
| `energy` | the physical energy ``H = \int\!\!\int \frac{v^2}{2} f \, dx \, dv + \frac{1}{2} \int (\phi')^2 \, dx`` |
| `evolved_energy` | the energy of the model's gauge |
| `l2` | the norm ``\|f\|_{L^2}`` |
| `minimum` | the least value of ``f`` at the nodes |

`state` is the matrix of the spline coefficients or of the node values, in the size of the
distribution, or its `vec`, the form of a column of the dataset `z` that [`run!`](@ref) writes. The
state and the distribution of `model` are not changed.

On a spline model the integrals and the nodes are those of the tensor quadrature of the two bases,
so `minimum` is no bound of ``f`` between the nodes. `evolved_energy` is `energy` with
[`UnshiftedKineticEnergy`](@ref) and ``\tilde{H} = H - (V^2 / 2) M`` with
[`ShiftedKineticEnergy`](@ref). A step with the [`CyclicBracket`](@ref) keeps `evolved_energy` to
the tolerance of its solve, so in the shifted gauge `energy` changes by ``(V^2 / 2) \, \Delta M``. A
step with the [`WallProjectedBracket`](@ref) keeps both energies under either gauge.

On a grid model the integrals are the rectangle sums of [`velocity_moments`](@ref) over all nodes,
with the field energy ``\frac{h_x}{2} \rho^\mathsf{T} G \rho`` of the model's Green's matrix, and
`evolved_energy` is `energy`. The closure of the velocity grid is a keyword of
[`GeometricIntegrator`](@ref) and not known to `model`: with the [`BoundedVelocityClosure`](@ref)
the kept energy leaves out the two end nodes, so it is `evolved_energy` only where ``f`` vanishes
there.

A state that holds a `NaN` or an `Inf` does not throw: its mass, energies and norm are not finite,
and `minimum` is `NaN` for a `NaN`. Throws a `DimensionMismatch` for a state of another size or
length, and a `MethodError` for one of another element type than the distribution.
"""
function invariants(model::VlasovPoisson{1, 1, <:TensorSplineDistribution{T}},
        A::AbstractMatrix{T}) where {T}
    dist = model.distribution
    mass = _spline_mass(model, A)
    W, v = model.work, quadrature_nodes(dist.vquadrature)
    f = transpose(basis_values(dist.xquadrature, 0)) * A * basis_values(dist.vquadrature, 0)
    load = _spline_load(model, A)
    pot = dot(_load_potential(model, load), load) / 2
    energy = _spline_kinetic_energy(dist, A, zero(T)) + pot
    shift = _kinetic_shift(dist.vbasis, model.energy_gauge)
    evolved_energy = iszero(shift) ? energy : _spline_kinetic_energy(dist, A, shift) + pot
    return (; mass, momentum = sum(W .* f .* transpose(v)),
        energy, evolved_energy, l2 = norm(sqrt.(W) .* f), minimum = minimum(f))
end

function invariants(
        model::VlasovPoisson{
            1, 1, <:Union{TensorSplineDistribution{T}, GridDistribution{T}}},
        a::AbstractVector{T}) where {T}
    return invariants(model, reshape(a, size(model.distribution)))
end
