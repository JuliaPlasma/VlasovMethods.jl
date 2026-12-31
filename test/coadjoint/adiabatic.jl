using LinearAlgebra
using OffsetArrays
using Test
using VlasovMethods

include("../helpers/allocations.jl")
include("../helpers/losses.jl")

function _alloc_adiabatic_mul!(basis)
    return min_allocated(
        coadjoint_adiabatic_electrons!, basis; C_Te = 1.5, zonal = :zero, mx_max = 2)
end

function _alloc_adiabatic_mul_cutoffs!(basis::CoadjointFourierBasis2D)
    return min_allocated(
        coadjoint_adiabatic_electrons!, basis;
        C_Te = 1.5, zonal = :zero, mx_max = 2, my_max = 1)
end

function _alloc_adiabatic_mul_cutoffs!(basis::CoadjointFourierBasis3D)
    return min_allocated(
        coadjoint_adiabatic_electrons!, basis;
        C_Te = 1.5, zonal = :zero, mx_max = 2, my_max = 1, mz_max = 1)
end

function _alloc_adiabatic_step!(d::D, m::M, ws::W, τ::T) where {D, M, W, T}
    return min_allocated(coadjoint_step!, d, m, ws, τ)
end

function _density_2d(d::CoadjointOrbitDistribution2D{T}) where {T}
    Nx, Ny, R = size(d.U)
    vol = d.basis.hx * d.basis.hy
    n = zeros(T, Nx, Ny)
    @inbounds for a in 1:R
        w = d.Λ[a] / vol
        for j in 1:Ny, i in 1:Nx

            n[i, j] += w * abs2(d.U[i, j, a])
        end
    end
    return n
end

function _density_3d(d::CoadjointOrbitDistribution3D{T}) where {T}
    Nx, Ny, Nz, R = size(d.U)
    vol = d.basis.hx * d.basis.hy * d.basis.hz
    n = zeros(T, Nx, Ny, Nz)
    @inbounds for a in 1:R
        w = d.Λ[a] / vol
        for l in 1:Nz, j in 1:Ny, i in 1:Nx
            n[i, j, l] += w * abs2(d.U[i, j, l, a])
        end
    end
    return n
end

_density(d::CoadjointOrbitDistribution2D) = _density_2d(d)
_density(d::CoadjointOrbitDistribution3D) = _density_3d(d)

# Largest density change and relative energy change after nsteps steps of size τ from make().
function _stationarity_drift(make, τ, nsteps)
    d = make()
    n0 = _density(d)
    E0 = coadjoint_invariants(d).energy
    ws = CoadjointWorkspace(d)
    m = CoadjointSplitting(order = 2)
    for _ in 1:nsteps
        coadjoint_step!(d, m, ws, τ)
    end
    dn = maximum(abs.(_density(d) .- n0))
    dE = abs(coadjoint_invariants(d).energy - E0) / max(abs(E0), one(E0))
    return dn, dE, maximum(n0), length(d.U)
end

# A guiding-center state without potential is stationary up to the second-order splitting error
# of the magnetic substep (K210). In Float64 that error dominates, so halving τ at a fixed final
# time divides the density drift by 4. In Float32 rounding dominates: one rounding of relative
# size eps(T) per entry of the N × R orbital matrix and step, accumulated as a random walk over
# its length(U) entries, bounds the drift by sqrt(length(U)) * nsteps * eps(T) times the density,
# and the energy drift by the same factor.
function _test_stationary(make, ::Type{T}, nsteps) where {T}
    dn, dE, nmax, NR = _stationarity_drift(make, T(0.1), nsteps)
    bound = sqrt(T(NR)) * nsteps * eps(T)
    @test dE < bound
    if T === Float64
        dn_half, _ = _stationarity_drift(make, T(0.05), 2 * nsteps)
        @test 3.5 < dn / dn_half < 4.5
    else
        @test dn < bound * nmax
    end
end

@testset "Coadjoint-Orbit Adiabatic & Guiding-Center" begin
    @testset "Exports and argument validation" begin
        for sym in (:coadjoint_adiabatic_electrons!,
            :coadjoint_guiding_center_distribution, :coadjoint_seed_density!)
            @test isdefined(VlasovMethods, sym)
            @test Base.ispublic(VlasovMethods, sym)
        end

        Lx, Ly, Lz = 4.0 * Float64(π), 4.0 * Float64(π), 4.0 * Float64(π)
        B0 = 1.0
        # N_Φ = 8 divides Ny = 8
        ħ = coadjoint_magnetic_hbar(Lx, Ly, B0, Float64(π), 16; q = 1.0)
        b2 = CoadjointFourierBasis2D(Lx, Ly, 8, 8; hbar = ħ)
        b3 = CoadjointFourierBasis3D(Lx, Ly, Lz, 8, 8, 4; hbar = ħ)

        # coadjoint_adiabatic_electrons! guards
        @test_throws r"^ArgumentError: coadjoint_adiabatic_electrons!: C_Te must be a real number, not Bool$" coadjoint_adiabatic_electrons!(
            b2; C_Te = true)
        @test_throws r"^ArgumentError: coadjoint_adiabatic_electrons!: C_Te must be finite and positive" coadjoint_adiabatic_electrons!(
            b2; C_Te = 0.0)
        @test_throws r"^ArgumentError: coadjoint_adiabatic_electrons!: C_Te must be finite and positive" coadjoint_adiabatic_electrons!(
            b2; C_Te = -1.0)
        @test_throws r"^ArgumentError: coadjoint_adiabatic_electrons!: C_Te must be finite and positive" coadjoint_adiabatic_electrons!(
            b2; C_Te = Inf)
        @test_throws r"^ArgumentError: coadjoint_adiabatic_electrons!: mx_max must be nothing or a non-negative integer" coadjoint_adiabatic_electrons!(
            b2; mx_max = -1)
        @test_throws r"^ArgumentError: coadjoint_adiabatic_electrons!: my_max must be nothing or a non-negative integer" coadjoint_adiabatic_electrons!(
            b2; my_max = true)
        @test_throws r"^ArgumentError: coadjoint_adiabatic_electrons!: C_Te must be a real number, not Bool$" coadjoint_adiabatic_electrons!(
            b3; C_Te = false)
        @test_throws r"^ArgumentError: coadjoint_adiabatic_electrons!: mz_max must be nothing or a non-negative integer" coadjoint_adiabatic_electrons!(
            b3; mz_max = -2)
        # `zonal` takes :adiabatic or :zero; a bad value throws before it writes basis.G_hat
        for b in (b2, b3), bad in (:modified, :Zero)

            G_before = copy(b.G_hat)
            @test_throws r"^ArgumentError: coadjoint_adiabatic_electrons!: zonal must be :adiabatic or :zero, got :" coadjoint_adiabatic_electrons!(
                b; zonal = bad)
            @test b.G_hat == G_before
        end
        # `modified` is not a keyword of coadjoint_adiabatic_electrons!
        @test_throws MethodError coadjoint_adiabatic_electrons!(b2; modified = true)

        # coadjoint_guiding_center_distribution guards
        n1 = _ -> 1.0
        T1 = _ -> 1.0
        @test_throws r"^ArgumentError: coadjoint_guiding_center_distribution: requires nonzero external magnetic field B0" coadjoint_guiding_center_distribution(
            b2, n1, T1; q = 1.0, B0 = 0.0)
        @test_throws r"^ArgumentError: coadjoint_guiding_center_distribution: requires nonzero external magnetic field B0" coadjoint_guiding_center_distribution(
            b3, n1, T1; q = 1.0, B0 = 0.0)
        @test_throws r"^ArgumentError: coadjoint_guiding_center_distribution: mass_fraction must be a real number in \(0, 1\], got Bool" coadjoint_guiding_center_distribution(
            b2, n1, T1; q = 1.0, B0 = B0, mass_fraction = true)
        @test_throws r"^ArgumentError: coadjoint_guiding_center_distribution: mass_fraction must be finite and in \(0, 1\]" coadjoint_guiding_center_distribution(
            b2, n1, T1; q = 1.0, B0 = B0, mass_fraction = 0.0)
        @test_throws r"^ArgumentError: coadjoint_guiding_center_distribution: mass_fraction must be finite and in \(0, 1\]" coadjoint_guiding_center_distribution(
            b2, n1, T1; q = 1.0, B0 = B0, mass_fraction = 1.1)
        @test_throws r"^ArgumentError: coadjoint_guiding_center_distribution: rmax = 0 must be an integer in 1:64$" coadjoint_guiding_center_distribution(
            b2, n1, T1; q = 1.0, B0 = B0, rmax = 0)
        @test_throws r"^ArgumentError: coadjoint_guiding_center_distribution: n_rx must be finite and non-negative" coadjoint_guiding_center_distribution(
            b2, _ -> -0.1, T1; q = 1.0, B0 = B0)
        @test_throws r"^ArgumentError: coadjoint_guiding_center_distribution: T_rx must be finite and positive" coadjoint_guiding_center_distribution(
            b2, n1, _ -> 0.0; q = 1.0, B0 = B0)
        @test_throws r"^ArgumentError: coadjoint_guiding_center_distribution: T_par_rx must be finite and positive" coadjoint_guiding_center_distribution(
            b3, n1, T1; q = 1.0, B0 = B0, T_par_rx = _ -> -1.0)
        @test_throws r"^ArgumentError: coadjoint_guiding_center_distribution: rmax = 7 must be at least the number of guiding-center columns N_Φ = 8$" coadjoint_guiding_center_distribution(
            b2, n1, T1; q = 1.0, B0 = B0, rmax = 7)
        @test_throws r"^ArgumentError: coadjoint_guiding_center_distribution: rmax = 7 must be at least the number of guiding-center columns N_Φ = 8$" coadjoint_guiding_center_distribution(
            b3, n1, T1; q = 1.0, B0 = B0, rmax = 7)
        @test coadjoint_guiding_center_distribution(
            b2, n1, T1; q = 1.0, B0 = B0, rmax = 8) isa
              CoadjointOrbitDistribution2D{Float64}

        # N_Φ = 3 divides Ny = 12 but not Ny = 8; Nx = 8 does not matter
        ħ3 = Lx * Ly / (2π * 3)
        b2_nphi3 = CoadjointFourierBasis2D(Lx, Ly, 8, 8; hbar = ħ3)
        @test_throws r"^ArgumentError: coadjoint_guiding_center_distribution: the flux quantum number N_Φ = 3 must divide Ny = 8$" coadjoint_guiding_center_distribution(
            b2_nphi3, n1, T1; q = 1.0, B0 = B0)
        b3_nphi3 = CoadjointFourierBasis3D(Lx, Ly, Lz, 8, 8, 4; hbar = ħ3)
        @test_throws r"^ArgumentError: coadjoint_guiding_center_distribution: the flux quantum number N_Φ = 3 must divide Ny = 8$" coadjoint_guiding_center_distribution(
            b3_nphi3, n1, T1; q = 1.0, B0 = B0)
        b2_ny12 = CoadjointFourierBasis2D(Lx, Ly, 8, 12; hbar = ħ3)
        @test coadjoint_guiding_center_distribution(b2_ny12, n1, T1; q = 1.0, B0 = B0) isa
              CoadjointOrbitDistribution2D{Float64}

        # coadjoint_seed_density! guards
        d2 = coadjoint_landau_distribution(
            b2, (_, _) -> 1.0, E -> exp(-E) / (2π); q = 1.0, B0 = B0, rmax = 16)
        d3 = coadjoint_landau_distribution(
            b3, (_, _, _) -> 1.0, E -> exp(-E) / (2π), vz -> exp(-0.5 * vz^2) / sqrt(2π);
            q = 1.0, B0 = B0, rmax = 16)
        @test_throws r"^ArgumentError: coadjoint_seed_density!: tol must be a non-negative real number, got Bool" coadjoint_seed_density!(
            d2, ones(8, 8); tol = true)
        @test_throws r"^ArgumentError: coadjoint_seed_density!: tol must be finite and non-negative" coadjoint_seed_density!(
            d2, ones(8, 8); tol = -1e-6)
        @test_throws r"^DimensionMismatch: coadjoint_seed_density!: modulation array size \(4, 4\) does not match grid size \(8, 8\)$" coadjoint_seed_density!(
            d2, ones(4, 4))
        @test_throws r"^DimensionMismatch: coadjoint_seed_density!: modulation array size \(8, 8, 2\) does not match grid size \(8, 8, 4\)$" coadjoint_seed_density!(
            d3, ones(8, 8, 2))
        bad2 = ones(8, 8)
        bad2[2, 3] = -0.5
        @test_throws r"^ArgumentError: coadjoint_seed_density!: modulation must be finite and non-negative" coadjoint_seed_density!(
            d2, bad2)
        @test_throws r"^ArgumentError: coadjoint_seed_density!: modulation entries must be real numbers" coadjoint_seed_density!(
            d2, fill(true, 8, 8))
        @test_throws r"^ArgumentError: coadjoint_seed_density!: modulation entries must be real numbers" coadjoint_seed_density!(
            d2, trues(8, 8))
        @test_throws r"^ArgumentError: coadjoint_seed_density!: modulation entries must be real numbers" coadjoint_seed_density!(
            d3, fill(true, 8, 8, 4))
        @test_throws r"^ArgumentError: coadjoint_seed_density!: modulation entries must be real numbers" coadjoint_seed_density!(
            d3, trues(8, 8, 4))
        @test_throws r"^ArgumentError: coadjoint_seed_density!: modulation entries must be real numbers" coadjoint_seed_density!(
            d2, fill(1.0 + 0.0im, 8, 8))
        @test_throws r"^ArgumentError: coadjoint_seed_density!: modulation callable must return a real number" coadjoint_seed_density!(
            d2, (_, _) -> 1.0 + 0.0im)
        @test_throws r"^ArgumentError: coadjoint_seed_density!: modulation callable must return a real number" coadjoint_seed_density!(
            d3, (_, _, _) -> 1.0 + 0.0im)
        @test_throws r"^ArgumentError: offset arrays are not supported" coadjoint_seed_density!(
            d2, OffsetArray(ones(8, 8), 0:7, 0:7))
        @test_throws r"^ArgumentError: offset arrays are not supported" coadjoint_seed_density!(
            d3, OffsetArray(ones(8, 8, 4), 0:7, 0:7, 0:3))
        @test_throws r"^ArgumentError: coadjoint_seed_density!: modulation must be finite and non-negative" coadjoint_seed_density!(
            d3, (_, _, _) -> -1.0)
        @test_throws r"^ArgumentError: coadjoint_seed_density!: modulation must be finite and non-negative" coadjoint_seed_density!(
            d2, (_, _) -> NaN)
        @test_throws r"^ArgumentError: coadjoint_seed_density!: modulation must be finite and non-negative" coadjoint_seed_density!(
            d3, (_, _, _) -> Inf)

        # Bool elements inside abstract-eltype arrays, Bool callable returns, and precision-overflowing tol
        for T in (Float64, Float32)
            b2_t = CoadjointFourierBasis2D(T(4), T(4), 4, 4; hbar = one(T))
            U2_t = zeros(Complex{T}, 4, 4, 1)
            U2_t[1, 1, 1] = one(Complex{T})
            d2_t = CoadjointOrbitDistribution2D(b2_t, U2_t, T[one(T)])
            U2_snap = copy(d2_t.U)
            Λ2_snap = copy(d2_t.Λ)

            b3_t = CoadjointFourierBasis3D(T(4), T(4), T(4), 4, 4, 2; hbar = one(T))
            U3_t = zeros(Complex{T}, 4, 4, 2, 1)
            U3_t[1, 1, 1, 1] = one(Complex{T})
            d3_t = CoadjointOrbitDistribution3D(b3_t, U3_t, T[one(T)])
            U3_snap = copy(d3_t.U)
            Λ3_snap = copy(d3_t.Λ)

            for g_bad2 in (Any[true for _ in 1:4, _ in 1:4],
                Real[true for _ in 1:4, _ in 1:4])
                @test_throws r"^ArgumentError: coadjoint_seed_density!: modulation entries must be real numbers, got Bool$" coadjoint_seed_density!(
                    d2_t, g_bad2)
                @test d2_t.U == U2_snap && d2_t.Λ == Λ2_snap
            end
            @test_throws r"^ArgumentError: coadjoint_seed_density!: modulation callable must return a real number, got Bool$" coadjoint_seed_density!(
                d2_t, (_, _) -> true)
            @test d2_t.U == U2_snap && d2_t.Λ == Λ2_snap

            for g_bad3 in (Any[true for _ in 1:4, _ in 1:4, _ in 1:2],
                Real[true for _ in 1:4, _ in 1:4, _ in 1:2])
                @test_throws r"^ArgumentError: coadjoint_seed_density!: modulation entries must be real numbers, got Bool$" coadjoint_seed_density!(
                    d3_t, g_bad3)
                @test d3_t.U == U3_snap && d3_t.Λ == Λ3_snap
            end
            @test_throws r"^ArgumentError: coadjoint_seed_density!: modulation callable must return a real number, got Bool$" coadjoint_seed_density!(
                d3_t, (_, _, _) -> true)
            @test d3_t.U == U3_snap && d3_t.Λ == Λ3_snap

            if T === Float32
                for bad_tol in (1.0e40, -1.0e-50)
                    @test_throws r"^ArgumentError: coadjoint_seed_density!: tol must be finite and non-negative in Float32" coadjoint_seed_density!(
                        d2_t, ones(T, 4, 4); tol = bad_tol)
                    @test d2_t.U == U2_snap && d2_t.Λ == Λ2_snap
                    @test_throws r"^ArgumentError: coadjoint_seed_density!: tol must be finite and non-negative in Float32" coadjoint_seed_density!(
                        d3_t, ones(T, 4, 4, 2); tol = bad_tol)
                    @test d3_t.U == U3_snap && d3_t.Λ == Λ3_snap
                end
                for g_neg2 in (fill(-1.0e-50, 4, 4), (_, _) -> -1.0e-50)
                    @test_throws r"^ArgumentError: coadjoint_seed_density!: modulation must be finite and non-negative" coadjoint_seed_density!(
                        d2_t, g_neg2)
                    @test d2_t.U == U2_snap && d2_t.Λ == Λ2_snap
                end
                for g_neg3 in (fill(-1.0e-50, 4, 4, 2), (_, _, _) -> -1.0e-50)
                    @test_throws r"^ArgumentError: coadjoint_seed_density!: modulation must be finite and non-negative" coadjoint_seed_density!(
                        d3_t, g_neg3)
                    @test d3_t.U == U3_snap && d3_t.Λ == Λ3_snap
                end
            end
        end
    end

    @testset "coadjoint_adiabatic_electrons! 2D and 3D (Float64 & Float32)" begin
        for T in (Float64, Float32)
            Lx, Ly, Lz = T(4) * T(π), T(4) * T(π), T(4) * T(π)
            ħ = T(1.0)
            b2 = CoadjointFourierBasis2D(Lx, Ly, 8, 8; hbar = ħ)
            b3 = CoadjointFourierBasis3D(Lx, Ly, Lz, 8, 8, 6; hbar = ħ)

            # Standard adiabatic closure in 2D
            ret2 = coadjoint_adiabatic_electrons!(b2; C_Te = T(2.5), zonal = :adiabatic)
            @test ret2 === b2
            @test b2.G_hat[1, 1] == zero(T)
            @test all(iszero, b2.G_hat[5, :])
            @test all(iszero, b2.G_hat[:, 5])
            @test b2.G_hat[2, 1] == T(2.5)
            @test b2.G_hat[1, 2] == T(2.5)
            @test b2.G_hat[2, 2] == T(2.5)

            # `zonal = :zero` in 2D zeros all ky = 0 modes (j == 1)
            coadjoint_adiabatic_electrons!(b2; C_Te = T(1.25), zonal = :zero, mx_max = 2)
            @test all(iszero, b2.G_hat[:, 1])
            @test b2.G_hat[2, 2] == T(1.25)
            @test b2.G_hat[3, 2] == T(1.25)
            @test b2.G_hat[8, 2] == T(1.25) # mx = -1 -> |mx| = 1 <= 2
            @test b2.G_hat[7, 2] == T(1.25) # mx = -2 -> |mx| = 2 <= 2
            @test b2.G_hat[4, 2] == zero(T) # mx = 3 > 2
            @test b2.G_hat[6, 2] == zero(T) # mx = -3 -> |mx| = 3 > 2

            # `zonal = :zero` in 3D zeros ky = kz = 0 (j == 1 && l == 1)
            ret3 = coadjoint_adiabatic_electrons!(
                b3; C_Te = T(0.75), zonal = :zero, mx_max = 1, my_max = 2, mz_max = 1)
            @test ret3 === b3
            @test all(iszero, b3.G_hat[:, 1, 1])
            @test all(iszero, b3.G_hat[5, :, :])
            @test all(iszero, b3.G_hat[:, 5, :])
            @test all(iszero, b3.G_hat[:, :, 4]) # Nyquist for Nz = 6
            @test b3.G_hat[1, 2, 1] == T(0.75)   # ky != 0, kz == 0
            @test b3.G_hat[1, 1, 2] == T(0.75)   # ky == 0, kz != 0
            @test b3.G_hat[2, 3, 6] == T(0.75)   # |mx|=1, |my|=2, |mz|=1
            @test b3.G_hat[3, 2, 2] == zero(T)   # |mx|=2 > 1
            @test b3.G_hat[2, 4, 2] == zero(T)   # |my|=3 > 2
            @test b3.G_hat[2, 2, 3] == zero(T)   # |mz|=2 > 1

            # Non-square 2D (Nx = 8, Ny = 6) and 3D (Nx = 8, Ny = 6, Nz = 4) asymmetric cutoffs,
            # integer C_Te conversion, and zonal = :zero vs :adiabatic
            b2_ns = CoadjointFourierBasis2D(T(4π), T(3π), 8, 6; hbar = ħ)
            coadjoint_adiabatic_electrons!(
                b2_ns; C_Te = 2, zonal = :zero, mx_max = 1, my_max = 2)
            @test eltype(b2_ns.G_hat) === T
            @test all(iszero, b2_ns.G_hat[:, 1])     # zonal ky = 0
            @test all(iszero, b2_ns.G_hat[5, :])     # x Nyquist (8÷2+1)
            @test all(iszero, b2_ns.G_hat[:, 4])     # y Nyquist (6÷2+1)
            @test b2_ns.G_hat[2, 3] === T(2)         # |mx|=1<=1, |my|=2<=2
            @test b2_ns.G_hat[3, 2] === zero(T)      # |mx|=2>1
            @test b2_ns.G_hat[1, 3] === T(2)         # mx=0, |my|=2<=2

            b3_ns = CoadjointFourierBasis3D(T(4π), T(3π), T(2.5π), 8, 6, 4; hbar = ħ)
            coadjoint_adiabatic_electrons!(
                b3_ns; C_Te = 3, zonal = :zero, mx_max = 2, my_max = 1, mz_max = 1)
            @test eltype(b3_ns.G_hat) === T
            @test all(iszero, b3_ns.G_hat[:, 1, 1])  # zonal ky = kz = 0
            @test all(iszero, b3_ns.G_hat[5, :, :])  # x Nyquist
            @test all(iszero, b3_ns.G_hat[:, 4, :])  # y Nyquist
            @test all(iszero, b3_ns.G_hat[:, :, 3])  # z Nyquist
            @test b3_ns.G_hat[3, 1, 2] === T(3)      # |mx|=2<=2, my=0, |mz|=1<=1 (non-zonal!)
            @test b3_ns.G_hat[3, 2, 1] === T(3)      # |mx|=2<=2, |my|=1<=1, mz=0 (non-zonal!)
            @test b3_ns.G_hat[2, 3, 2] === zero(T)   # |my|=2>1
            @test b3_ns.G_hat[4, 2, 2] === zero(T)   # |mx|=3>2

            # Zero allocation on basis update
            @test min_allocated(collect, b2.G_hat) > 0
            @test min_allocated(
                (x; alloc = false) -> alloc ? copy(x) : x, b2.G_hat; alloc = true) > 0
            if Base.JLOptions().check_bounds != 1
                @test _alloc_adiabatic_mul!(b2) == 0
                @test b2.G_hat[2, 2] == T(1.5) && all(iszero, b2.G_hat[:, 1]) &&
                      b2.G_hat[4, 2] == zero(T)
                @test _alloc_adiabatic_mul!(b3) == 0
                @test b3.G_hat[2, 2, 1] == T(1.5) && all(iszero, b3.G_hat[:, 1, 1]) &&
                      b3.G_hat[4, 2, 1] == zero(T)
                @test _alloc_adiabatic_mul_cutoffs!(b2) == 0
                @test b2.G_hat[2, 2] == T(1.5) && b2.G_hat[2, 3] == zero(T) &&
                      b2.G_hat[4, 2] == zero(T)
                @test _alloc_adiabatic_mul_cutoffs!(b3) == 0
                @test b3.G_hat[2, 2, 2] == T(1.5) && b3.G_hat[2, 3, 2] == zero(T) &&
                      b3.G_hat[2, 2, 3] == zero(T)
            end
        end
    end

    @testset "coadjoint_guiding_center_distribution stationarity and truncation" begin
        for T in (Float64, Float32)
            # N_Phi = 1 * 1 * 4π * 2π / (2π * ħ) = 4π / ħ -> ħ = π gives N_Phi = 4 | Nx=12, Ny=8
            Lx, Ly, Lz = T(4) * T(π), T(2) * T(π), T(8) * T(π)
            ħ = T(π)
            q = one(T)
            B0 = one(T)
            k0 = T(2) * T(π) / Lx

            b2 = CoadjointFourierBasis2D(Lx, Ly, 12, 8; hbar = ħ)
            coadjoint_adiabatic_electrons!(b2; C_Te = one(T), zonal = :zero)

            # Inhomogeneous T(Rx) and constant n(Rx) = 1
            T_prof = rx -> T(0.5) + T(0.15) * sin(k0 * rx)
            n_prof = _ -> one(T)
            make2 = () -> coadjoint_guiding_center_distribution(
                b2, n_prof, T_prof; q = q, B0 = B0, mass_fraction = T(0.999))
            d2 = make2()
            @test d2 isa CoadjointOrbitDistribution2D{T}
            @test d2.q == q
            @test d2.B0 == B0
            @test sum(d2.Λ) ≈ Lx * Ly rtol = (T === Float64 ? 1e-12 : 1e-5)

            # Inhomogeneous n(Rx), sampled at Rx = c Lx / 4 with k0 Rx = c π / 2 for c = 0:3, so
            # with normalize_density each column holds n(Rx) Lx Ly / 4 and the total mass is
            # (e + 1 + 1/e + 1) Lx Ly / 4. Rounding of the R weights in T bounds the sum by R eps(T).
            n_inh = rx -> exp(cos(k0 * rx))
            d2_inh = coadjoint_guiding_center_distribution(
                b2, n_inh, T_prof; q = q, B0 = B0, mass_fraction = T(0.999))
            mass_inh = (2 + 2 * cosh(1.0)) * Float64(Lx) * Float64(Ly) / 4
            @test sum(Float64, d2_inh.Λ) ≈ mass_inh rtol = length(d2_inh.Λ) * eps(T)

            # Stationary under adiabatic electrons with `zonal = :zero` in 2D, up to the splitting error
            _test_stationary(make2, T, 10)
            if T === Float64
                # With a potential of the density ripple in x the state is not stationary
                b2_std = CoadjointFourierBasis2D(Lx, Ly, 12, 8; hbar = ħ)
                coadjoint_adiabatic_electrons!(b2_std; C_Te = one(T), zonal = :adiabatic)
                make2_std = () -> coadjoint_guiding_center_distribution(
                    b2_std, n_prof, T_prof; q = q, B0 = B0, mass_fraction = T(0.999))
                dn_std, _ = _stationarity_drift(make2_std, T(0.1), 10)
                dn_std_half, _ = _stationarity_drift(make2_std, T(0.05), 20)
                @test !(3.5 < dn_std / dn_std_half < 4.5)
            end

            ws2 = CoadjointWorkspace(d2)
            m2 = CoadjointSplitting(order = 2)
            for _ in 1:10
                coadjoint_step!(d2, m2, ws2, T(0.1))
            end
            inv1 = coadjoint_invariants(d2)
            @test inv1.max_orthonormality_error < (T === Float64 ? 1e-12 : 5e-5)

            if Base.JLOptions().check_bounds != 1
                @test _alloc_adiabatic_step!(d2, m2, ws2, T(0.1)) == 0
            end

            # 3D with distinct T_perp(Rx) and T_par(Rx), plus normalize_density = false & zero mass
            b3 = CoadjointFourierBasis3D(Lx, Ly, Lz, 12, 8, 4; hbar = ħ)
            coadjoint_adiabatic_electrons!(b3; C_Te = one(T), zonal = :zero)
            T_par_prof = rx -> T(0.5) + T(0.1) * cos(k0 * rx)
            make3 = () -> coadjoint_guiding_center_distribution(
                b3, n_prof, T_prof; q = q, B0 = B0, T_par_rx = T_par_prof,
                mass_fraction = T(0.995), rmax = 64)
            d3 = make3()
            @test d3 isa CoadjointOrbitDistribution3D{T}
            @test size(d3.U, 4) <= 64
            @test sum(d3.Λ) ≈ Lx * Ly * Lz rtol = (T === Float64 ? 1e-12 : 1e-5)

            d3_inh = coadjoint_guiding_center_distribution(
                b3, n_inh, T_prof; q = q, B0 = B0, T_par_rx = T_par_prof,
                mass_fraction = T(0.995), rmax = 64)
            @test sum(Float64, d3_inh.Λ) ≈ mass_inh * Float64(Lz) rtol = length(d3_inh.Λ) *
                                                                         eps(T)

            _test_stationary(make3, T, 8)
            ws3 = CoadjointWorkspace(d3)

            if Base.JLOptions().check_bounds != 1
                @test _alloc_adiabatic_step!(d3, m2, ws3, T(0.1)) == 0
            end

            # Unnormalized truncation (normalize_density = false) in 2D and 3D
            d2_unnorm = coadjoint_guiding_center_distribution(
                b2, n_prof, T_prof; q = q, B0 = B0, mass_fraction = T(0.95),
                normalize_density = false)
            @test sum(d2_unnorm.Λ) > zero(T)
            @test sum(d2_unnorm.Λ) < Lx * Ly
            d3_unnorm = coadjoint_guiding_center_distribution(
                b3, n_prof, T_prof; q = q, B0 = B0, T_par_rx = T_par_prof,
                mass_fraction = T(0.95), rmax = 64, normalize_density = false)
            @test sum(d3_unnorm.Λ) > zero(T)
            @test sum(d3_unnorm.Λ) < Lx * Ly * Lz

            # Shifted domain and negative charge keep R_x strictly in [ax, ax + Lx) and stay stationary
            b2_shift = CoadjointFourierBasis2D(
                (-T(2) * T(π), T(2) * T(π)), (-T(π), T(π)), 12, 8; hbar = ħ)
            coadjoint_adiabatic_electrons!(b2_shift; C_Te = one(T), zonal = :zero)
            make_neg = () -> coadjoint_guiding_center_distribution(
                b2_shift, n_prof, T_prof; q = -one(T), B0 = B0, mass_fraction = T(0.999))
            _test_stationary(make_neg, T, 6)

            # Zero-mass edge case returns valid single-orbital zero-weight state
            d2_zero = coadjoint_guiding_center_distribution(
                b2, _ -> zero(T), T_prof; q = q, B0 = B0)
            @test length(d2_zero.Λ) == 1
            @test d2_zero.Λ[1] == zero(T)
            d3_zero = coadjoint_guiding_center_distribution(
                b3, _ -> zero(T), T_prof; q = q, B0 = B0)
            @test length(d3_zero.Λ) == 1
            @test d3_zero.Λ[1] == zero(T)
        end
    end

    @testset "coadjoint_seed_density! exact modulation and conservation" begin
        for T in (Float64, Float32)
            Lx, Ly, Lz = T(4) * T(π), T(2) * T(π), T(4) * T(π)
            ħ = T(π)
            q = one(T)
            B0 = one(T)

            # 2D callable and array modulation
            b2 = CoadjointFourierBasis2D(Lx, Ly, 8, 4; hbar = ħ)
            d2 = coadjoint_guiding_center_distribution(
                b2, _ -> one(T), _ -> one(T); q = q, B0 = B0, mass_fraction = T(0.99))
            n_before = _density_2d(d2)
            g2 = (x, y) -> one(T) + T(0.15) * cos(x) * sin(y)
            coadjoint_seed_density!(d2, g2)
            n_after = _density_2d(d2)
            g2_arr = T[g2(b2.x[i], b2.y[j]) for i in 1:8, j in 1:4]
            tol = T === Float64 ? 1e-12 : 5e-5
            @test maximum(abs.(n_after .- g2_arr .* n_before)) < tol
            U2 = reshape(d2.U, 32, :)
            @test norm(U2' * U2 - I) < tol
            @test all(>=(zero(T)), d2.Λ)

            # Truly rank-deficient array modulation (7 nonzero grid points, R = 8) with default tol = 0
            d2_sing = coadjoint_guiding_center_distribution(
                b2, _ -> one(T), _ -> one(T); q = q, B0 = B0, mass_fraction = T(0.99))
            n_sing_0 = _density_2d(d2_sing)
            g_mask = zeros(T, 8, 4)
            g_mask[1:7] .= one(T)
            coadjoint_seed_density!(d2_sing, g_mask)
            n_sing_1 = _density_2d(d2_sing)
            @test maximum(abs.(n_sing_1 .- g_mask .* n_sing_0)) < tol
            U2s = reshape(d2_sing.U, 32, :)
            @test norm(U2s' * U2s - I) < tol
            @test all(>=(zero(T)), d2_sing.Λ)
            @test minimum(d2_sing.Λ) <= (T === Float64 ? 1e-24 : 1e-10)

            # Explicit tol threshold zeroes sub-threshold weights while preserving U'U = I
            d2_tol = coadjoint_guiding_center_distribution(
                b2, _ -> one(T), _ -> one(T); q = q, B0 = B0, mass_fraction = T(0.99))
            coadjoint_seed_density!(d2_tol, g_mask; tol = 1e-6)
            @test eltype(d2_tol.Λ) === T
            @test eltype(d2_tol.U) === Complex{T}
            @test any(iszero, d2_tol.Λ)
            U2t = reshape(d2_tol.U, 32, :)
            @test norm(U2t' * U2t - I) < tol

            # Wide dynamic range in Λ keeps exact orthonormality without squaring condition number
            d2_wide = coadjoint_guiding_center_distribution(
                b2, _ -> one(T), _ -> one(T); q = q, B0 = B0, mass_fraction = T(0.99))
            d2_wide.Λ[1] = one(T)
            d2_wide.Λ[2:end] .= T === Float64 ? T(1e-15) : T(1e-7)
            n_wide_0 = _density_2d(d2_wide)
            coadjoint_seed_density!(d2_wide, g2)
            @test maximum(abs.(_density_2d(d2_wide) .- g2_arr .* n_wide_0)) < tol
            U2w = reshape(d2_wide.U, 32, :)
            @test norm(U2w' * U2w - I) < tol

            # Identically zero modulation preserves orthonormality and zeros all weights
            d2_z = coadjoint_guiding_center_distribution(
                b2, _ -> one(T), _ -> one(T); q = q, B0 = B0, mass_fraction = T(0.99))
            coadjoint_seed_density!(d2_z, zeros(T, 8, 4))
            U2z = reshape(d2_z.U, 32, :)
            @test norm(U2z' * U2z - I) < tol
            @test all(iszero, d2_z.Λ)

            # 3D array modulation and Hamiltonian energy conservation under adiabatic closure
            b3 = CoadjointFourierBasis3D(Lx, Ly, Lz, 8, 4, 4; hbar = ħ)
            coadjoint_adiabatic_electrons!(b3; C_Te = one(T), zonal = :adiabatic,
                mx_max = 2, my_max = 1, mz_max = 1)
            d3 = coadjoint_guiding_center_distribution(
                b3, _ -> one(T), _ -> one(T); q = q, B0 = B0, mass_fraction = T(0.99))
            n3_0 = _density_3d(d3)
            g3_arr = T[one(T) + T(0.1) * cos(b3.x[i]) * cos(b3.z[l])
                       for i in 1:8, j in 1:4, l in 1:4]
            coadjoint_seed_density!(d3, g3_arr)
            n3_1 = _density_3d(d3)
            @test maximum(abs.(n3_1 .- g3_arr .* n3_0)) < tol
            U3 = reshape(d3.U, 128, :)
            @test norm(U3' * U3 - I) < tol

            # The 3D callable path seeds as the array of its grid values does
            g3 = (x, y, z) -> one(T) + T(0.1) * cos(x) * cos(z) + T(0.05) * sin(y)
            d3_arr = coadjoint_guiding_center_distribution(
                b3, _ -> one(T), _ -> one(T); q = q, B0 = B0, mass_fraction = T(0.99))
            d3_fun = deepcopy(d3_arr)
            coadjoint_seed_density!(
                d3_arr, T[g3(b3.x[i], b3.y[j], b3.z[l]) for i in 1:8, j in 1:4, l in 1:4])
            coadjoint_seed_density!(d3_fun, g3)
            @test d3_fun.Λ ≈ d3_arr.Λ rtol = 8 * eps(T)
            @test d3_fun.U ≈ d3_arr.U rtol = 8 * eps(T)

            # Evolve perturbed 3D adiabatic state and verify Hamiltonian conservation
            ws3 = CoadjointWorkspace(d3)
            m2 = CoadjointSplitting(order = 2)
            inv0 = coadjoint_invariants(d3)
            @test inv0.energy_potential > zero(T)
            for _ in 1:20
                coadjoint_step!(d3, m2, ws3, T(0.05))
            end
            inv1 = coadjoint_invariants(d3)
            @test abs(inv1.mass - inv0.mass) / inv0.mass < (T === Float64 ? 1e-12 : 1e-5)
            @test abs(inv1.energy - inv0.energy) / inv0.energy <
                  (T === Float64 ? 1e-4 : 5e-4)
            @test inv1.max_orthonormality_error < (T === Float64 ? 1e-11 : 5e-5)
        end
    end
end

@testset "losses, $T" for T in (Float64, Float32)
    caller = "coadjoint_guiding_center_distribution"
    Lx, Ly, Lz, ħ = T(4π), T(2π), T(8π), T(π)
    b2 = CoadjointFourierBasis2D(Lx, Ly, 12, 8; hbar = ħ)
    b3 = CoadjointFourierBasis3D(Lx, Ly, Lz, 12, 8, 4; hbar = ħ)
    # The four columns R_x = c Lx / 4 have a density and a temperature of their own
    n(rx) = 1 + 0.4 * cos(rx / 2) + 0.2 * sin(rx / 2)
    Tp(rx) = 6 + 2 * sin(rx / 2) + 0.8 * cos(rx / 2)
    Tz(rx) = 1.8 + 0.4 * cos(rx / 2)
    columns = [c * Float64(Lx) / 4 for c in 0:3]
    f2(rx, vx, vy) = n(rx) / (2π * Tp(rx)) * exp(-(vx^2 + vy^2) / (2 * Tp(rx)))
    f3(rx, vx, vy, vz) = f2(rx, vx, vy) / sqrt(2π * Tz(rx)) * exp(-vz^2 / (2 * Tz(rx)))
    build2(; kw...) = coadjoint_guiding_center_distribution(b2, n, Tp; kw...)
    build3(; kw...) = coadjoint_guiding_center_distribution(b3, n, Tp; T_par_rx = Tz, kw...)
    for (build, f, vs) in ((build2, f2, (b2.vx, b2.vy)), (
        build3, f3, (b3.vx, b3.vy, b3.vz)))
        reference = reference_losses(f, (columns,), vs)
        @test reference.outside > 1e-6
        all_modes = build(; mass_fraction = 1, normalize_density = false)
        for (kw, bound) in (((; mass_fraction = 0.9), 0.1), ((; rmax = 8), 1.0))
            raw = build(; kw..., normalize_density = false)
            state, messages = with_warnings(() -> build(; kw...))
            rank = 1 - sum(Float64, raw.Λ) / sum(Float64, all_modes.Λ)
            @test 5e-3 < state.losses.rank <= bound
            @test holds_losses(state, rank, 0.0, reference.outside)
            @test raw.losses === state.losses
            @test startswith(only(messages), "$caller: ")
        end
        # The default mass fraction stays below the bound of the warning
        state, messages = with_warnings(build)
        @test 0 < state.losses.rank <= 5e-3
        @test length(messages) == (state.losses.outside > 1e-3)
    end
    none(rx) = 0.0
    for b in (b2, b3)
        state, messages = with_warnings(
            () -> coadjoint_guiding_center_distribution(b, none, Tp))
        @test state.losses === map(T, NO_LOSSES) && isempty(messages)
        # Weights that are not finite select no mode, which is no state without losses
        state, messages = with_warnings(
            () -> coadjoint_guiding_center_distribution(b, n, rx -> 1e-310))
        @test state.Λ == [zero(T)] && length(messages) == 1
        @test isnan(state.losses.rank)
    end
end
