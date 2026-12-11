using LinearAlgebra
using Test
using VlasovMethods

function _alloc_adiabatic_mul!(basis)
    coadjoint_adiabatic_electrons!(basis; C_Te = 1.5, modified = true, mx_max = 2)
    coadjoint_adiabatic_electrons!(basis; C_Te = 1.5, modified = true, mx_max = 2)
    return @allocated coadjoint_adiabatic_electrons!(
        basis; C_Te = 1.5, modified = true, mx_max = 2)
end

function _alloc_adiabatic_step!(d::D, m::M, ws::W, τ::T) where {D, M, W, T}
    coadjoint_step!(d, m, ws, τ)
    coadjoint_step!(d, m, ws, τ)
    return @allocated coadjoint_step!(d, m, ws, τ)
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

@testset "Coadjoint-Orbit Adiabatic & Guiding-Center" begin
    @testset "Exports and argument validation" begin
        for sym in (:coadjoint_adiabatic_electrons!,
            :coadjoint_guiding_center_distribution, :coadjoint_seed_density!)
            @test isdefined(VlasovMethods, sym)
            @test Base.ispublic(VlasovMethods, sym)
        end

        Lx, Ly, Lz = 4.0 * Float64(π), 4.0 * Float64(π), 4.0 * Float64(π)
        B0 = 1.0
        ħ = coadjoint_magnetic_hbar(Lx, Ly, B0, 4.0, 8; q = 1.0)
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
        @test_throws r"^ArgumentError: coadjoint_guiding_center_distribution: n_rx must return a real number" coadjoint_guiding_center_distribution(
            b2, _ -> true, T1; q = 1.0, B0 = B0)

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
        @test_throws r"^ArgumentError: coadjoint_seed_density!: modulation callable must return a real number" coadjoint_seed_density!(
            d2, (_, _) -> true)
        @test_throws r"^ArgumentError: coadjoint_seed_density!: modulation must be finite and non-negative" coadjoint_seed_density!(
            d3, (_, _, _) -> -1.0)
    end

    @testset "coadjoint_adiabatic_electrons! 2D and 3D (Float64 & Float32)" begin
        for T in (Float64, Float32)
            Lx, Ly, Lz = T(4) * T(π), T(4) * T(π), T(4) * T(π)
            ħ = T(1.0)
            b2 = CoadjointFourierBasis2D(Lx, Ly, 8, 8; hbar = ħ)
            b3 = CoadjointFourierBasis3D(Lx, Ly, Lz, 8, 8, 6; hbar = ħ)

            # Standard adiabatic closure in 2D
            ret2 = coadjoint_adiabatic_electrons!(b2; C_Te = T(2.5), modified = false)
            @test ret2 === b2
            @test b2.G_hat[1, 1] == zero(T)
            @test all(iszero, b2.G_hat[5, :])
            @test all(iszero, b2.G_hat[:, 5])
            @test b2.G_hat[2, 1] == T(2.5)
            @test b2.G_hat[1, 2] == T(2.5)
            @test b2.G_hat[2, 2] == T(2.5)

            # Modified adiabatic closure in 2D zeros all ky = 0 modes (j == 1)
            coadjoint_adiabatic_electrons!(b2; C_Te = T(1.25), modified = true, mx_max = 2)
            @test all(iszero, b2.G_hat[:, 1])
            @test b2.G_hat[2, 2] == T(1.25)
            @test b2.G_hat[3, 2] == T(1.25)
            @test b2.G_hat[8, 2] == T(1.25) # mx = -1 -> |mx| = 1 <= 2
            @test b2.G_hat[7, 2] == T(1.25) # mx = -2 -> |mx| = 2 <= 2
            @test b2.G_hat[4, 2] == zero(T) # mx = 3 > 2
            @test b2.G_hat[6, 2] == zero(T) # mx = -3 -> |mx| = 3 > 2

            # Modified adiabatic closure in 3D zeros ky = kz = 0 (j == 1 && l == 1)
            ret3 = coadjoint_adiabatic_electrons!(
                b3; C_Te = T(0.75), modified = true, mx_max = 1, my_max = 2, mz_max = 1)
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

            # Zero allocation on basis update
            if Base.JLOptions().check_bounds != 1
                @test _alloc_adiabatic_mul!(b2) == 0
                @test _alloc_adiabatic_mul!(b3) == 0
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
            coadjoint_adiabatic_electrons!(b2; C_Te = one(T), modified = true)

            # Inhomogeneous T(Rx) and constant n(Rx) = 1
            T_prof = rx -> T(0.5) + T(0.15) * sin(k0 * rx)
            n_prof = _ -> one(T)
            d2 = coadjoint_guiding_center_distribution(
                b2, n_prof, T_prof; q = q, B0 = B0, mass_fraction = T(0.999))
            @test d2 isa CoadjointOrbitDistribution2D{T}
            @test d2.q == q
            @test d2.B0 == B0
            @test sum(d2.Λ) ≈ Lx * Ly rtol = (T === Float64 ? 1e-12 : 1e-5)

            # Exact stationarity under modified adiabatic electrons in 2D
            n0 = _density_2d(d2)
            inv0 = coadjoint_invariants(d2)
            ws2 = CoadjointWorkspace(d2)
            m2 = CoadjointSplitting(order = 2)
            for _ in 1:10
                coadjoint_step!(d2, m2, ws2, T(0.1))
            end
            n1 = _density_2d(d2)
            inv1 = coadjoint_invariants(d2)
            tol_stat = T === Float64 ? 1e-8 : 5e-4
            @test maximum(abs.(n1 .- n0)) < tol_stat
            @test abs(inv1.energy - inv0.energy) /
                  max(abs(inv0.energy), one(T)) < tol_stat
            @test inv1.max_orthonormality_error < (T === Float64 ? 1e-12 : 5e-5)

            if Base.JLOptions().check_bounds != 1
                @test _alloc_adiabatic_step!(d2, m2, ws2, T(0.1)) == 0
            end

            # 3D with distinct T_perp(Rx) and T_par(Rx), plus normalize_density = false & zero mass
            b3 = CoadjointFourierBasis3D(Lx, Ly, Lz, 12, 8, 4; hbar = ħ)
            coadjoint_adiabatic_electrons!(b3; C_Te = one(T), modified = true)
            T_par_prof = rx -> T(0.5) + T(0.1) * cos(k0 * rx)
            d3 = coadjoint_guiding_center_distribution(
                b3, n_prof, T_prof; q = q, B0 = B0, T_par_rx = T_par_prof,
                mass_fraction = T(0.995), rmax = 64)
            @test d3 isa CoadjointOrbitDistribution3D{T}
            @test size(d3.U, 4) <= 64
            @test sum(d3.Λ) ≈ Lx * Ly * Lz rtol = (T === Float64 ? 1e-12 : 1e-5)

            n3_0 = _density_3d(d3)
            inv3_0 = coadjoint_invariants(d3)
            ws3 = CoadjointWorkspace(d3)
            for _ in 1:8
                coadjoint_step!(d3, m2, ws3, T(0.1))
            end
            n3_1 = _density_3d(d3)
            inv3_1 = coadjoint_invariants(d3)
            @test maximum(abs.(n3_1 .- n3_0)) < tol_stat
            @test abs(inv3_1.energy - inv3_0.energy) /
                  max(abs(inv3_0.energy), one(T)) < tol_stat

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
            coadjoint_adiabatic_electrons!(b2_shift; C_Te = one(T), modified = true)
            d2_neg = coadjoint_guiding_center_distribution(
                b2_shift, n_prof, T_prof; q = -one(T), B0 = B0, mass_fraction = T(0.999))
            n_neg_0 = _density_2d(d2_neg)
            ws_neg = CoadjointWorkspace(d2_neg)
            for _ in 1:6
                coadjoint_step!(d2_neg, m2, ws_neg, T(0.1))
            end
            @test maximum(abs.(_density_2d(d2_neg) .- n_neg_0)) < tol_stat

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
            coadjoint_seed_density!(d2_tol, g_mask; tol = T(1e-6))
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
            coadjoint_adiabatic_electrons!(b3; C_Te = one(T), modified = false,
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
