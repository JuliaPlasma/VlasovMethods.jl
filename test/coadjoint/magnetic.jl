using Test
using VlasovMethods

include("../helpers/allocations.jl")
include("../helpers/losses.jl")

function _rel_frob_mag(a, b)
    nb = sqrt(sum(abs2, b))
    d = sqrt(sum(abs2, a - b))
    return iszero(nb) ? d : d / nb
end

@testset "Coadjoint-Orbit External Magnetic Field" begin
    @testset "Exports and coadjoint_magnetic_hbar validation" begin
        for sym in (:coadjoint_magnetic_hbar, :coadjoint_landau_distribution,
            :coadjoint_landau_maxwell_state)
            @test isdefined(VlasovMethods, sym)
            @test Base.ispublic(VlasovMethods, sym)
        end

        @test_throws r"^ArgumentError: coadjoint_magnetic_hbar: all arguments must be numeric, not Bool$" coadjoint_magnetic_hbar(
            true, 4.0, 1.0, 4.0, 8)
        @test_throws r"^ArgumentError: coadjoint_magnetic_hbar: all arguments must be numeric, not Bool$" coadjoint_magnetic_hbar(
            4.0, 4.0, true, 4.0, 8)
        @test_throws r"^ArgumentError: coadjoint_magnetic_hbar: all arguments must be numeric, not Bool$" coadjoint_magnetic_hbar(
            4.0, 4.0, 1.0, 4.0, 8; q = true)
        @test_throws r"^ArgumentError: coadjoint_magnetic_hbar: Lx must be finite and positive" coadjoint_magnetic_hbar(
            -1.0, 4.0, 1.0, 4.0, 8)
        @test_throws r"^ArgumentError: coadjoint_magnetic_hbar: Ly must be finite and positive" coadjoint_magnetic_hbar(
            4.0, 0.0, 1.0, 4.0, 8)
        @test_throws r"^ArgumentError: coadjoint_magnetic_hbar: B0 must be finite" coadjoint_magnetic_hbar(
            4.0, 4.0, Inf, 4.0, 8)
        @test_throws r"^ArgumentError: coadjoint_magnetic_hbar: V_eff must be finite and positive" coadjoint_magnetic_hbar(
            4.0, 4.0, 1.0, -2.0, 8)
        @test_throws r"^ArgumentError: coadjoint_magnetic_hbar: rank must be ≥ 1" coadjoint_magnetic_hbar(
            4.0, 4.0, 1.0, 4.0, 0)
        @test_throws r"^ArgumentError: coadjoint_magnetic_hbar: q must be finite and nonzero" coadjoint_magnetic_hbar(
            4.0, 4.0, 1.0, 4.0, 8; q = 0.0)

        # B0 == 0 falls back to unquantised target
        @test coadjoint_magnetic_hbar(4.0, 6.0, 0.0, 4.0, 8) ≈ sqrt(24) * 4 / (π * sqrt(8))
        @test coadjoint_magnetic_hbar(4, 6, 0, 4, 8) isa Float64

        # The target is √(Lx Ly) V_eff / (π √rank), also for Lx ≠ Ly and a rank that is no
        # square. With B0 ≠ 0 the flux is the integer nearest to the flux of the target.
        for T in (Float64, Float32),
            (Lx, Ly, R) in ((4π, 4π, 64), (4π, 3π, 144), (2π, 9π, 100), (4.0, 6.0, 7))

            ħ_exact = sqrt(Lx * Ly) * 4 / (π * sqrt(R))
            ħ_0 = coadjoint_magnetic_hbar(T(Lx), T(Ly), zero(T), T(4), R)
            @test ħ_0 isa T
            @test ħ_0 ≈ ħ_exact rtol=8 * eps(T)
            # four times the rank halves the target; the formula of one dimension quarters it
            ħ_4 = coadjoint_magnetic_hbar(T(Lx), T(Ly), zero(T), T(4), 4R)
            @test ħ_4 ≈ ħ_0 / 2 rtol=8 * eps(T)
            ħ_B = coadjoint_magnetic_hbar(T(Lx), T(Ly), T(1.3), T(4), R)
            @test ħ_B isa T
            flux = T(1.3) * Lx * Ly / (2π * ħ_B)
            @test abs(flux - round(flux)) < 16 * eps(T) * flux
            @test abs(flux - T(1.3) * Lx * Ly / (2π * ħ_exact)) <= 0.5 + 16 * eps(T) * flux
        end

        # `rank` orbitals at that ħ hold a Maxwellian of temperature 1, whose mass outside
        # |vx|, |vy| ≤ 4 is 1.3e-4
        maxwellian(x, y, vx, vy) = exp(-(vx^2 + vy^2) / 2) / (2π)
        for N in (8, 16)
            basis = CoadjointFourierBasis2D(
                4π, 4π, N, N; hbar = coadjoint_magnetic_hbar(4π, 4π, 0.0, 4.0, 64))
            d = CoadjointOrbitDistribution2D(
                basis, maxwellian; rmax = 64, rescale_mass = false)
            @test sum(d.Λ) / (4π)^2 > 1 - 1e-3
        end

        # A target outside the range of T is refused
        for T in (Float64, Float32), s in (floatmin(T), floatmax(T))

            @test_throws r"^ArgumentError: coadjoint_magnetic_hbar: target hbar = .* is not finite and ≥ floatmin" coadjoint_magnetic_hbar(
                s, s, one(T), s, 1)
        end

        # `rank > floatmax(T)` still succeeds when `sqrt(rank)` and the target fit in T
        ħ16 = coadjoint_magnetic_hbar(
            Float16(10), Float16(10), Float16(0), Float16(4), 65536)
        @test ħ16 isa Float16
        @test ħ16 ≈ Float16(40 / (π * 256)) rtol=8 * eps(Float16)
        ħ32 = coadjoint_magnetic_hbar(1.0f0, 1.0f0, 0.0f0, 1.0f0, big(10)^40)
        @test ħ32 isa Float32
        @test ħ32 ≈ Float32(1 / (π * 1e20)) rtol=8 * eps(Float32)
        ħ32_B = coadjoint_magnetic_hbar(1.0f0, 1.0f0, 1.0f-19, 1.0f0, big(10)^40)
        @test ħ32_B isa Float32
        flux32 = (1.0f-19) / (Float32(2) * Float32(π) * ħ32_B)
        @test abs(flux32 - round(flux32)) < 16 * eps(Float32) * max(1.0f0, abs(flux32))
        ħ64 = coadjoint_magnetic_hbar(1.0, 1.0, 0.0, 1.0, big(10)^310)
        @test ħ64 isa Float64
        @test ħ64 ≈ 1 / (π * 1e155) rtol=8 * eps(Float64)
        @test_throws r"^ArgumentError: coadjoint_magnetic_hbar: target hbar = .* is not finite and ≥ floatmin" coadjoint_magnetic_hbar(
            1.0f0, 1.0f0, 0.0f0, 1.0f0, big(10)^80)

        # Quantised flux check in Float64 and Float32 with both signs of B0 and q,
        # and default q = -1 preserving Float32 precision
        for T in (Float64, Float32)
            Lx, Ly = T(4) * T(π), T(3) * T(π)
            ħ_def = coadjoint_magnetic_hbar(Lx, Ly, T(1.3), T(4.0), 144)
            @test ħ_def isa T
            @test ħ_def > zero(T)
            @test_throws r"^ArgumentError: coadjoint_magnetic_hbar: flux quantum number .* overflows Int" coadjoint_magnetic_hbar(
                one(T), one(T), T(2) * T(typemax(Int)), one(T), 1)
            for (B0, q) in ((T(1.3), -one(T)), (T(-2.1), T(1.5)))
                ħ = coadjoint_magnetic_hbar(Lx, Ly, B0, T(4.0), 144; q)
                @test ħ isa T
                @test ħ > zero(T)
                flux = (q * B0 * Lx * Ly) / (T(2) * T(π) * ħ)
                @test abs(flux - round(flux)) < 16 * eps(T) * max(one(T), abs(flux))
                @test abs(round(flux)) >= one(T)
            end
        end
    end

    @testset "Dirac flux quantisation and workspace B0 guards" begin
        Lx = 4.0 * Float64(π)
        Ly = 4.0 * Float64(π)
        Lz = 4.0 * Float64(π)
        B0 = 1.0
        ħ = coadjoint_magnetic_hbar(Lx, Ly, B0, 4.0, 64)
        b2 = CoadjointFourierBasis2D(Lx, Ly, 8, 8; hbar = ħ)
        b3 = CoadjointFourierBasis3D(Lx, Ly, Lz, 8, 8, 4; hbar = ħ)

        U2 = zeros(ComplexF64, 8, 8, 1)
        U2[1, 1, 1] = 1.0
        Λ1 = [1.0]
        Z2 = zeros(Float64, 8, 8)

        U3 = zeros(ComplexF64, 8, 8, 4, 1)
        U3[1, 1, 1, 1] = 1.0
        Z3 = zeros(Float64, 8, 8, 4)

        # Non-quantised B0 (half-integer flux shift) must throw ArgumentError
        B0_bad = B0 * (1.0 + 0.5 / round(abs(B0 * Lx * Ly / (2π * ħ))))
        @test_throws r"^ArgumentError: CoadjointOrbitDistribution2D: external magnetic field B0 = .* violates periodic Dirac flux" CoadjointOrbitDistribution2D(
            b2, U2, Λ1; B0 = B0_bad)
        @test_throws r"^ArgumentError: CoadjointOrbitDistribution2D: B0 must be a real number, got Bool" CoadjointOrbitDistribution2D(
            b2, U2, Λ1; B0 = true)
        @test_throws r"^ArgumentError: CoadjointOrbitDistribution2D: B0 must be finite" CoadjointOrbitDistribution2D(
            b2, U2, Λ1; B0 = Inf)
        @test_throws r"^ArgumentError: CoadjointMaxwellState2D: external magnetic field B0 = .* violates periodic Dirac flux" CoadjointMaxwellState2D(
            b2, U2, Λ1, Z2, Z2, Z2, Z2; B0 = B0_bad)
        @test_throws r"^ArgumentError: CoadjointOrbitDistribution3D: external magnetic field B0 = .* violates periodic Dirac flux" CoadjointOrbitDistribution3D(
            b3, U3, Λ1; B0 = B0_bad)
        @test_throws r"^ArgumentError: CoadjointMaxwellState3D: external magnetic field B0 = .* violates periodic Dirac flux" CoadjointMaxwellState3D(
            b3, U3, Λ1, Z3, Z3, Z3, Z3, Z3, Z3; B0 = B0_bad)

        # Workspace B0 mismatch guards
        d2_b = CoadjointOrbitDistribution2D(b2, U2, Λ1; B0 = B0)
        ws2_0 = CoadjointWorkspace(b2, 1; B0 = 0.0)
        @test_throws r"^ArgumentError: coadjoint_step!: workspace magnetic field B0" coadjoint_step!(
            d2_b, CoadjointSplitting(order = 2), ws2_0, 0.1)

        st2_b = CoadjointMaxwellState2D(b2, U2, Λ1, Z2, Z2, Z2, Z2; B0 = B0)
        st2_0 = CoadjointMaxwellState2D(b2, U2, Λ1, Z2, Z2, Z2, Z2; B0 = 0.0)
        ws2m_0 = CoadjointMaxwellWorkspace(st2_0)
        @test_throws r"^ArgumentError: coadjoint_maxwell_step!: workspace magnetic field B0" coadjoint_maxwell_step!(
            st2_b, CoadjointMaxwellSplitting(order = 2), ws2m_0, 0.1)

        d3_b = CoadjointOrbitDistribution3D(b3, U3, Λ1; B0 = B0)
        ws3_0 = CoadjointWorkspace(b3, 1; B0 = 0.0)
        @test_throws r"^ArgumentError: coadjoint_step!: workspace magnetic field B0" coadjoint_step!(
            d3_b, CoadjointSplitting(order = 2), ws3_0, 0.1)

        st3_b = CoadjointMaxwellState3D(b3, U3, Λ1, Z3, Z3, Z3, Z3, Z3, Z3; B0 = B0)
        ws3m_0 = CoadjointMaxwellWorkspace(b3, 1; B0 = 0.0)
        @test_throws r"^ArgumentError: coadjoint_maxwell_step!: workspace magnetic field B0" coadjoint_maxwell_step!(
            st3_b, CoadjointMaxwellSplitting(order = 2), ws3m_0, 0.1)
    end

    @testset "2D2V VP: stationary equilibrium, cyclotron gyration, Bernstein wave" begin
        Lx = 4.0 * Float64(π)
        Ly = 4.0 * Float64(π)
        Nx = 12
        Ny = 12
        B0 = 1.0
        ħ = coadjoint_magnetic_hbar(Lx, Ly, B0, 4.0, Nx^2)
        b2 = CoadjointFourierBasis2D(Lx, Ly, Nx, Ny; hbar = ħ)
        F_maxw(E) = exp(-E) / (2.0 * Float64(π))
        g_uni(x, y) = 1.0

        # Landau thermal equilibrium: invariants conserved to round-off and splitting error (K210)
        ħ_eq = coadjoint_magnetic_hbar(Lx, Ly, B0, 5.0, 256)
        b_eq = CoadjointFourierBasis2D(Lx, Ly, 16, 16; hbar = ħ_eq)
        d_eq = coadjoint_landau_distribution(b_eq, g_uni, F_maxw; B0 = B0)
        inv0 = coadjoint_invariants(d_eq)
        ws = CoadjointWorkspace(d_eq)
        for _ in 1:10
            coadjoint_step!(d_eq, CoadjointSplitting(order = 2), ws, 0.15)
        end
        inv1 = coadjoint_invariants(d_eq)
        @test abs(inv1.mass - inv0.mass) / inv0.mass < 1e-13
        @test abs(inv1.energy - inv0.energy) / inv0.energy < 1e-8
        @test abs(inv1.purity_casimir - inv0.purity_casimir) / inv0.purity_casimir < 1e-13
        @test inv1.max_orthonormality_error < 1e-12
        @test inv1.energy_potential < 1e-11

        # Exact time reversibility with large subcycled cyclotron step (|q B0 τ| > π/2)
        g_pert(x, y) = 1.0 + 0.08 * cos(0.5 * x)
        d_rev = coadjoint_landau_distribution(b2, g_pert, F_maxw; B0 = B0, rmax = 32)
        U_init = copy(d_rev.U)
        ws_rev = CoadjointWorkspace(d_rev)
        coadjoint_step!(d_rev, CoadjointSplitting(order = 4), ws_rev, 2.0)
        coadjoint_step!(d_rev, CoadjointSplitting(order = 4), ws_rev, -2.0)
        @test maximum(abs, d_rev.U .- U_init) < 1e-12

        # Cyclotron rotation of a drifted thermal state across two B0 values (q = -1)
        for B0_val in (0.8, 1.6)
            ħ_c = coadjoint_magnetic_hbar(Lx, Ly, B0_val, 5.5, 256)
            b_c = CoadjointFourierBasis2D(Lx, Ly, 16, 16; hbar = ħ_c)
            d_dr = coadjoint_landau_distribution(
                b_c, g_uni, E -> exp(-E / 0.5^2) / (2.0 * Float64(π) * 0.5^2);
                q = -1.0, B0 = B0_val, drift = (0.7, 0.25))
            i0 = coadjoint_invariants(d_dr)
            ws_c = CoadjointWorkspace(d_dr)
            T_rot = 1.0
            for _ in 1:10
                coadjoint_step!(d_dr, CoadjointSplitting(order = 2), ws_c, T_rot / 10)
            end
            i1 = coadjoint_invariants(d_dr)
            θ = B0_val * T_rot
            px_ex = i0.momentum_x * cos(θ) - i0.momentum_y * sin(θ)
            py_ex = i0.momentum_x * sin(θ) + i0.momentum_y * cos(θ)
            @test hypot(i1.momentum_x - px_ex, i1.momentum_y - py_ex) /
                  hypot(i0.momentum_x, i0.momentum_y) < 1e-4
            @test abs(i1.energy - i0.energy) / abs(i0.energy) < 1e-5
        end

        # 2D2V Electron Bernstein Wave: undamped cyclotron harmonics vs damped B0 == 0
        # (measured before the finite-lattice Poincaré recurrence time T_rec = 2π / (k hvx) ≈ 19)
        ħ_ebw = coadjoint_magnetic_hbar(Lx, Ly, 1.0, 4.0, 144)
        b_ebw = CoadjointFourierBasis2D(Lx, Ly, 12, 12; hbar = ħ_ebw)
        g_ebw(x, y) = 1.0 + 0.03 * cos(0.5 * x)
        d_mag = coadjoint_landau_distribution(b_ebw, g_ebw, F_maxw; B0 = 1.0)
        d_unm = coadjoint_landau_distribution(b_ebw, g_ebw, F_maxw; B0 = 0.0)
        ws_mag = CoadjointWorkspace(d_mag)
        ws_unm = CoadjointWorkspace(d_unm)
        dt = 0.2
        nsteps = 60
        ep_mag = Vector{Float64}(undef, nsteps + 1)
        ep_unm = Vector{Float64}(undef, nsteps + 1)
        ep_mag[1] = coadjoint_invariants(d_mag).energy_potential
        ep_unm[1] = coadjoint_invariants(d_unm).energy_potential
        for s in 1:nsteps
            coadjoint_step!(d_mag, CoadjointSplitting(order = 2), ws_mag, dt)
            coadjoint_step!(d_unm, CoadjointSplitting(order = 2), ws_unm, dt)
            ep_mag[s + 1] = coadjoint_invariants(d_mag).energy_potential
            ep_unm[s + 1] = coadjoint_invariants(d_unm).energy_potential
        end
        # B0 = 1 suppresses Landau damping dramatically compared to B0 = 0
        @test maximum(ep_mag[25:end]) / ep_mag[1] >
              4.0 * (maximum(ep_unm[25:end]) / ep_unm[1])
    end

    @testset "2D2V and 3D3V VM with B0: invariants, convergence, fields, overflow guards" begin
        Lx = 4.0 * Float64(π)
        Ly = 4.0 * Float64(π)
        Lz = 4.0 * Float64(π)
        B0 = 1.2
        ħ = coadjoint_magnetic_hbar(Lx, Ly, B0, 4.0, 64)
        b2 = CoadjointFourierBasis2D(Lx, Ly, 8, 8; hbar = ħ)
        b3 = CoadjointFourierBasis3D(Lx, Ly, Lz, 8, 8, 4; hbar = ħ)

        F_perp(E) = exp(-E) / (2.0 * Float64(π))
        F_vz(vz) = exp(-0.5 * vz^2) / sqrt(2.0 * Float64(π))
        g2(x, y) = 1.0 + 0.08 * cos(0.5 * x + 0.5 * y)
        g3(x, y, z) = 1.0 + 0.08 * cos(0.5 * x) * cos(0.5 * z)
        Ax2(x, y) = 0.04 * cos(0.5 * y)
        Ay2(x, y) = -0.03 * cos(0.5 * x)
        z2(x, y) = 0.0
        Ax3(x, y, z) = 0.03 * cos(0.5 * y)
        Ay3(x, y, z) = -0.02 * cos(0.5 * x)
        z3(x, y, z) = 0.0

        # 2D VM invariants, fields, and 2nd/4th-order convergence
        st2_ref = coadjoint_landau_maxwell_state(
            b2, g2, F_perp, Ax2, Ay2, z2, z2; B0 = B0, rmax = 12)
        f2 = coadjoint_maxwell_fields(st2_ref)
        @test isapprox(sum(f2.Bz) / length(f2.Bz), B0; atol = 1e-13)

        # Reference evolution at small step
        st2_fine = CoadjointMaxwellState2D(
            b2, st2_ref.U, st2_ref.Λ, st2_ref.Ax, st2_ref.Ay,
            st2_ref.Ex_perp, st2_ref.Ey_perp; q = st2_ref.q, B0 = st2_ref.B0)
        ws2 = CoadjointMaxwellWorkspace(st2_fine)
        T_conv = 0.4
        for _ in 1:32
            coadjoint_maxwell_step!(
                st2_fine, CoadjointMaxwellSplitting(order = 4), ws2, T_conv / 32)
        end
        for (ord, lo) in ((2, 1.85), (4, 3.7))
            errs = Float64[]
            for nst in (2, 4)
                st_c = CoadjointMaxwellState2D(
                    b2, st2_ref.U, st2_ref.Λ, st2_ref.Ax, st2_ref.Ay,
                    st2_ref.Ex_perp, st2_ref.Ey_perp; q = st2_ref.q, B0 = st2_ref.B0)
                for _ in 1:nst
                    coadjoint_maxwell_step!(
                        st_c, CoadjointMaxwellSplitting(order = ord), ws2, T_conv / nst)
                end
                push!(errs, maximum(abs, st_c.U .- st2_fine.U) +
                            maximum(abs, st_c.Ax .- st2_fine.Ax))
            end
            @test log2(errs[1] / errs[2]) > lo
        end

        # 2D VM O(1) cyclotron subcycle overflow guard (finite-angle Int subcycle overflow)
        Ex_ov = [0.02 * cos(0.5 * y) for x in b2.x, y in b2.y]
        Ey_ov = [0.015 * cos(0.5 * x) for x in b2.x, y in b2.y]
        st2_ov = CoadjointMaxwellState2D(
            b2, st2_ref.U, st2_ref.Λ, st2_ref.Ax, st2_ref.Ay,
            Ex_ov, Ey_ov; q = st2_ref.q, B0 = st2_ref.B0)
        @test_throws r"^coadjoint_maxwell_step!: 2D cyclotron subcycle phase overflowed" coadjoint_maxwell_step!(
            st2_ov, CoadjointMaxwellSplitting(order = 2), ws2, 1e25)

        # 2D VP O(1) cyclotron subcycle overflow guard (throws before first write)
        d2_ov = coadjoint_landau_distribution(b2, g2, F_perp; B0 = B0, rmax = 8)
        U2_snap = copy(d2_ov.U)
        ws2_ov = CoadjointWorkspace(d2_ov)
        @test_throws r"^coadjoint_step!: 2D Fourier magnetic cyclotron angle overflowed" coadjoint_step!(
            d2_ov, CoadjointSplitting(order = 2), ws2_ov, 1e25)
        @test d2_ov.U == U2_snap

        # 3D VP & 3D VM invariants, fields (Bz = Bz_self + B0, Weyl currents), subcycling
        d3 = coadjoint_landau_distribution(b3, g3, F_perp, F_vz; B0 = B0, rmax = 12)
        i3_0 = coadjoint_invariants(d3)
        ws3 = CoadjointWorkspace(d3)
        coadjoint_step!(d3, CoadjointSplitting(order = 2), ws3, 1.8)
        coadjoint_step!(d3, CoadjointSplitting(order = 2), ws3, -1.8)
        i3_1 = coadjoint_invariants(d3)
        @test abs(i3_1.energy - i3_0.energy) / abs(i3_0.energy) < 1e-12
        @test abs(i3_1.mass - i3_0.mass) / abs(i3_0.mass) < 1e-13

        st3 = coadjoint_landau_maxwell_state(
            b3, g3, F_perp, F_vz, Ax3, Ay3, z3, z3, z3, z3; B0 = B0, rmax = 12)
        i3m_0 = coadjoint_maxwell_invariants(st3)
        ws3m = CoadjointMaxwellWorkspace(st3)
        for _ in 1:4
            coadjoint_maxwell_step!(
                st3, CoadjointMaxwellSplitting(order = 2, diamagnetic = true), ws3m, 0.15)
        end
        i3m_1 = coadjoint_maxwell_invariants(st3)
        f3 = coadjoint_maxwell_fields(st3)
        @test isapprox(sum(f3.Bz) / length(f3.Bz), B0; atol = 1e-13)
        @test all(isfinite, f3.Jx) && all(isfinite, f3.Jy) && all(isfinite, f3.Jz)
        @test abs(i3m_1.mass - i3m_0.mass) / i3m_0.mass < 1e-13
        @test abs(i3m_1.purity_casimir - i3m_0.purity_casimir) / i3m_0.purity_casimir <
              1e-13
        @test i3m_1.div_A_error < 1e-13
        @test i3m_1.div_E_perp_error < 1e-13
        @test i3m_1.div_B_error < 1e-13
        @test i3m_1.max_orthonormality_error < 1e-13
    end

    @testset "Float32 precision and zero-allocation warm steps with B0 != 0" begin
        for T in (Float64, Float32)
            Lx = T(4) * T(π)
            Ly = T(4) * T(π)
            Lz = T(4) * T(π)
            B0 = T(1.0)
            ħ = coadjoint_magnetic_hbar(Lx, Ly, B0, T(4.0), 64)
            b2 = CoadjointFourierBasis2D(Lx, Ly, 8, 8; hbar = ħ)
            b3 = CoadjointFourierBasis3D(Lx, Ly, Lz, 8, 8, 4; hbar = ħ)
            g2(x, y) = one(T) + T(0.05) * cos(T(0.5) * x)
            g3(x, y, z) = one(T) + T(0.05) * cos(T(0.5) * x)
            Fp(E) = exp(-E) / (T(2) * T(π))
            Fz(vz) = exp(-T(0.5) * vz^2) / sqrt(T(2) * T(π))
            z2(x, y) = zero(T)
            z3(x, y, z) = zero(T)

            d2 = coadjoint_landau_distribution(b2, g2, Fp; B0 = B0, rmax = 8)
            st2 = coadjoint_landau_maxwell_state(
                b2, g2, Fp, z2, z2, z2, z2; B0 = B0, rmax = 8)
            d3 = coadjoint_landau_distribution(b3, g3, Fp, Fz; B0 = B0, rmax = 8)
            st3 = coadjoint_landau_maxwell_state(
                b3, g3, Fp, Fz, z3, z3, z3, z3, z3, z3; B0 = B0, rmax = 8)

            @test eltype(d2) === T && eltype(st2) === T && eltype(d3) === T &&
                  eltype(st3) === T
            # skipped where a run forces --check-bounds=yes
            if Base.JLOptions().check_bounds != 1
                @test min_allocated(coadjoint_step!,
                    d2, CoadjointSplitting(order = 2), CoadjointWorkspace(d2), T(0.1)) == 0
                @test min_allocated(coadjoint_maxwell_step!,
                    st2, CoadjointMaxwellSplitting(order = 2),
                    CoadjointMaxwellWorkspace(st2), T(0.1)) == 0
                @test min_allocated(coadjoint_step!,
                    d3, CoadjointSplitting(order = 2), CoadjointWorkspace(d3), T(0.1)) == 0
                @test min_allocated(coadjoint_maxwell_step!,
                    st3, CoadjointMaxwellSplitting(order = 2),
                    CoadjointMaxwellWorkspace(st3), T(0.1)) == 0
            end
        end
    end

    @testset "hbar floor, B0 rounding, and flux quantisation at large flux" begin
        for T in (Float64, Float32)
            # hbar = B0 / (2π) for unit lengths, V_eff = 1, and rank 1 (one flux quantum)
            @test_throws r"^ArgumentError: coadjoint_magnetic_hbar: resulting hbar = .* is not finite and ≥ floatmin" coadjoint_magnetic_hbar(
                one(T), one(T), floatmin(T), one(T), 1)
            ħ_min = coadjoint_magnetic_hbar(one(T), one(T), T(8) * floatmin(T), one(T), 1)
            @test ħ_min >= floatmin(T)
            @test CoadjointFourierBasis2D(one(T), one(T), 4, 4; hbar = ħ_min).hbar == ħ_min

            ħ = T(1 / (2π))
            b = CoadjointFourierBasis2D(one(T), one(T), 4, 4; hbar = ħ)
            U = zeros(Complex{T}, 4, 4, 1)
            U[1, 1, 1] = one(Complex{T})
            Λ = T[1]
            q = one(T)
            @test_throws r"^ArgumentError: CoadjointOrbitDistribution2D: B0 = .* is nonzero but rounds to zero in" CoadjointOrbitDistribution2D(
                b, U, Λ; q, B0 = big"1e-400")
            @test CoadjointOrbitDistribution2D(b, U, Λ; q, B0 = 0.0).B0 === zero(T)

            # flux = q B0 Lx Ly / (2π ħ) ≈ B0; a half-integer flux is refused at every size
            # that T can verify, and an integer flux is accepted there
            for B0 in (T(3), T(2048), T(2)^16)
                @test CoadjointOrbitDistribution2D(b, U, Λ; q, B0).B0 == B0
            end
            for B0 in (T(2.5), T(2048.5), T(2)^16 + T(0.5))
                @test_throws r"^ArgumentError: CoadjointOrbitDistribution2D: external magnetic field B0 = .* violates periodic Dirac flux" CoadjointOrbitDistribution2D(
                    b, U, Λ; q, B0)
            end
            # 16 eps(T) |flux| reaches a quarter flux quantum at |flux| = 2^17 in Float32 and at
            # 2^46 in Float64; the fluxes below lie a factor 8 and 16 above those bounds
            B0_big = T == Float32 ? T(2)^20 : T(2)^50
            @test_throws r"^ArgumentError: CoadjointOrbitDistribution2D: flux = .* is too large to verify periodic Dirac flux quantisation" CoadjointOrbitDistribution2D(
                b, U, Λ; q, B0 = B0_big)
            # coadjoint_magnetic_hbar refuses the flux count the constructors cannot verify
            # (2^19 and 2^49 here); at a flux count a factor 2 inside the bound (2^16 and 2^45)
            # it returns an hbar that the constructors accept
            @test_throws r"^ArgumentError: coadjoint_magnetic_hbar: flux quantum number .* is too large to verify" coadjoint_magnetic_hbar(
                one(T), one(T), B0_big, one(T), 1; q)
            B0_ok = T == Float32 ? T(2)^17 : T(2)^46
            ħ_ok = coadjoint_magnetic_hbar(one(T), one(T), B0_ok, one(T), 1; q)
            b_ok = CoadjointFourierBasis2D(one(T), one(T), 4, 4; hbar = ħ_ok)
            @test CoadjointOrbitDistribution2D(b_ok, U, Λ; q, B0 = B0_ok).B0 == B0_ok
        end
    end

    @testset "Brillouin wrap keeps velocities inside the zone" begin
        for T in (Float64, Float32)
            Vmax = T(0.7)
            wrap(v) = VlasovMethods._wrap_brillouin(v, Vmax)
            @test wrap(prevfloat(Vmax)) === prevfloat(Vmax)
            @test wrap(-Vmax) === -Vmax
            @test wrap(T(0.3)) === T(0.3)
            @test wrap(Vmax) == -Vmax
            @test isapprox(wrap(T(1.5) * Vmax), T(-0.5) * Vmax; rtol = 8 * eps(T))
            @test isapprox(wrap(T(-1.5) * Vmax), T(0.5) * Vmax; rtol = 8 * eps(T))
            # One step below -Vmax wraps to one step below Vmax, never onto the excluded Vmax
            V = T(0.75)
            @test VlasovMethods._wrap_brillouin(prevfloat(-V), V) === prevfloat(V)
            # The exact representative v - 2k Vmax in [-Vmax, Vmax), from a 256-bit mod, near the
            # zone edges and their odd multiples
            for Vm in (T(0.75), T(0.7), T(3.1e-3))
                vs = T(0.37) .* Vm .* T.(-9:9)
                for k in (1, 3, 5, 101), s in (-1, 1)

                    c = s * T(k) * Vm
                    append!(vs, (
                        prevfloat(c, 3), prevfloat(c), c, nextfloat(c), nextfloat(c, 3)))
                end
                for v in vs
                    ref = setprecision(BigFloat, 256) do
                        T(mod(big(v) + big(Vm), 2 * big(Vm)) - big(Vm))
                    end
                    w = VlasovMethods._wrap_brillouin(v, Vm)
                    @test w === ref
                    @test -Vm <= w < Vm
                end
            end
        end
    end

    @testset "3D Landau initializer: rtol after modulation, linear z-mode storage" begin
        for T in (Float64, Float32)
            # Product weights w_xy = 1 (four modes) times w_z = (1, 1/4); the mean of g over z
            # is 1, so the total mass of the modulated state is 4 * (1 + 1/4) = 5.
            b3 = CoadjointFourierBasis3D(
                one(T), one(T), one(T), 2, 2, 2; hbar = T(1 / (2π)))
            Fz(vz) = iszero(vz) ? one(T) : T(0.25)
            g(x, y, z) = one(T) + T(0.5) * cospi(T(2) * z)
            d_full = coadjoint_landau_distribution(
                b3, g, E -> one(T), Fz; q = one(T), B0 = one(T), rtol = T(1e-6))
            d_cut = coadjoint_landau_distribution(
                b3, g, E -> one(T), Fz; q = one(T), B0 = one(T), rtol = T(0.5))
            R = size(d_cut.U, 4)
            @test size(d_full.U, 4) == 8
            @test 1 <= R < 8
            @test isapprox(coadjoint_invariants(d_full).mass, T(5); rtol = 32 * eps(T))
            @test isapprox(coadjoint_invariants(d_cut).mass, T(5); rtol = 32 * eps(T))
            # the kept weights are the leading weights of the full modulated spectrum
            @test isapprox(d_cut.Λ, d_full.Λ[1:R] .* (T(5) / sum(d_full.Λ[1:R]));
                rtol = 32 * eps(T))

            # One active z mode m = 2: the orbital is the plane wave exp(i kz z) along z
            Nz = 8
            b8 = CoadjointFourierBasis3D(
                one(T), one(T), one(T), 2, 2, Nz; hbar = T(1 / (2π)))
            Fz2(vz) = vz == b8.vz[2] ? one(T) : zero(T)
            d8 = coadjoint_landau_distribution(
                b8, (x, y, z) -> one(T), E -> one(T), Fz2; rmax = 1)
            for l in 1:Nz
                @test isapprox(
                    d8.U[:, :, l, 1], d8.U[:, :, 1, 1] .* cispi(T(2 * (l - 1)) / Nz);
                    atol = 8 * eps(T))
            end
            # four Landau modes of weight (2π ħ)² = 1 times Lz hvz = 2 (π ħ / hz) / Nz = 1;
            # rescale_mass moves the mass of all four onto the one kept orbital
            @test isapprox(d8.Λ, T[4]; rtol = 8 * eps(T))

            # The z modes cost storage linear in Nz: an Nz × Nz phase table would add
            # 16 (2048² - 1024²) bytes ≥ 24 MiB between the two sizes
            if Base.JLOptions().check_bounds != 1  # skipped where a run forces --check-bounds=yes
                Fz0(vz) = iszero(vz) ? one(T) : zero(T)
                g1(x, y, z) = one(T)
                a = map((1024, 2048)) do n
                    bn = CoadjointFourierBasis3D(one(T), one(T), one(T), 2, 2, n;
                        hbar = T(1 / (2π)))
                    min_allocated(
                        coadjoint_landau_distribution, bn, g1, E -> one(T), Fz0; rmax = 1)
                end
                @test a[2] - a[1] < 2^21
            end
        end
    end

    @testset "Landau state with an initial potential, $T" for T in (Float64, Float32)
        L = T(4π)
        perp(E) = exp(-E) / T(2π)
        one2(x, y) = one(T)
        zero2(x, y) = zero(T)
        # Largest deviation of the weight of every `stride`-th orbital from (2πħ)² F_perp of the
        # kinetic energy that the invariants give for that orbital alone, relative to Λ[1]
        function weight_error(st, stride)
            maximum(1:stride:size(st, 3)) do c
                orbital = CoadjointMaxwellState2D(st.basis, st.U[:, :, c:c], T[1],
                    st.Ax, st.Ay, st.Ex_perp, st.Ey_perp; q = st.q, B0 = st.B0)
                i = coadjoint_maxwell_invariants(orbital)
                energy = (i.energy_kinetic_x + i.energy_kinetic_y) / i.mass
                abs(st.Λ[c] - (2 * T(π) * st.basis.hbar)^2 * perp(energy)) / st.Λ[1]
            end
        end
        energy_along_x(st) = (i = coadjoint_maxwell_invariants(st);
            i.energy_kinetic_x / i.mass)
        tol = 256 * eps(T)

        for (B0, ħ) in ((zero(T), one(T)), (one(T), T(4π / 12)))
            basis = CoadjointFourierBasis2D(L, L, 16, 16; hbar = ħ)
            state(Ax) = coadjoint_landau_maxwell_state(
                basis, one2, perp, Ax, zero2, zero2, zero2; B0, rtol = 0)
            st = state((x, y) -> cos(y / 2))
            @test weight_error(st, 8) < tol
            e0 = energy_along_x(state(zero2))
            @test abs(energy_along_x(st) - e0) < 0.02
            # Control: the orbitals of A = 0 with the same A, the profile of the canonical momentum
            d = coadjoint_landau_distribution(basis, one2, perp; B0, rtol = 0)
            control = CoadjointMaxwellState2D(
                basis, d.U, d.Λ, st.Ax, st.Ay, st.Ex_perp, st.Ey_perp; B0)
            @test energy_along_x(control) - e0 > 0.2
            @test weight_error(control, 8) > 0.02
        end

        # Unequal axes, a domain off the origin and q ≠ -1, with both components of A, and with
        # longitudinal parts that the projection removes or, without it, the gauge factors carry
        q = T(1.3)
        for B0 in (zero(T), T(0.8))
            ħ = coadjoint_magnetic_hbar(L, T(3π), T(0.8), T(4), 96; q)
            basis = CoadjointFourierBasis2D(
                (T(-1), T(-1) + L), (T(2), T(2) + T(3π)), 12, 8; hbar = ħ)
            ky = 2 * T(π) / T(3π)
            Ax(x, y) = T(0.7) * cos(x / 2) + T(0.5) * sin(ky * y) + T(0.3)
            Ay(x, y) = T(0.6) * cos(x / 2) + T(0.4) * cos(ky * y) - T(0.2)
            for project_coulomb in (true, false)
                st = coadjoint_landau_maxwell_state(
                    basis, one2, perp, Ax, Ay, zero2, zero2;
                    q, B0, rtol = 0, project_coulomb)
                @test weight_error(st, 1) < tol
            end
        end

        # A = 0 gives the factors of the distribution, bit for bit
        for B0 in (zero(T), one(T))
            basis = CoadjointFourierBasis2D(L, L, 12, 12; hbar = T(4π / 12))
            g(x, y) = 1 + T(0.2) * cos(x / 2)
            for (profile, rmax) in ((one2, 144), (one2, 48), (g, 48))
                d = coadjoint_landau_distribution(basis, profile, perp; B0, rmax)
                st = coadjoint_landau_maxwell_state(
                    basis, profile, perp, zero2, zero2, zero2, zero2; B0, rmax)
                @test st.U == d.U && st.Λ == d.Λ
            end
        end

        # A uniform potential on a node of the velocity lattice changes no energy, also with a
        # drift, which acts on the kinetic velocity
        basis = CoadjointFourierBasis2D(L, L, 16, 16; hbar = one(T))
        drifting(A) = coadjoint_maxwell_invariants(coadjoint_landau_maxwell_state(
            basis, one2, E -> exp(-2 * E), (x, y) -> T(A), zero2, zero2, zero2;
            drift = (T(0.5), zero(T))))
        i0, i1 = drifting(0), drifting(1)
        @test isapprox(i0.energy_kinetic_x / i0.mass, 0.25 + 0.125; rtol = 1e-2)
        @test isapprox(i1.energy_kinetic_x / i1.mass, i0.energy_kinetic_x / i0.mass; rtol = 1e-2)

        # Refusals, clipping and the zero state, with a uniform and with a non-uniform potential
        basis = CoadjointFourierBasis2D(L, L, 6, 4; hbar = one(T))
        for A in ((x, y) -> one(T), (x, y) -> cos(y / 2))
            build(g, F; a = one(T), q = -one(T), kw...) = coadjoint_landau_maxwell_state(
                basis, g, F, (x, y) -> a * A(x, y), zero2, zero2, zero2; q, kw...)
            @test_throws r"^ArgumentError: coadjoint_landau_maxwell_state: F_perp returned non-finite" build(
                one2, E -> T(NaN))
            @test_throws r"^ArgumentError: coadjoint_landau_maxwell_state: F_perp must return a real number" build(
                one2, E -> one(T) * im)
            @test_throws r"^ArgumentError: coadjoint_landau_maxwell_state: g_xy returned non-finite" build(
                (x, y) -> T(NaN), perp)
            @test_throws r"^ArgumentError: coadjoint_landau_maxwell_state: g_xy must return a real number" build(
                (x, y) -> one(T) * im, perp)
            # q A itself overflows, and q A is finite but its kinetic energy is not
            @test_throws r"^ArgumentError: coadjoint_landau_maxwell_state: kinetic energy .* overflowed in" build(
                one2, perp; q = sqrt(floatmax(T)), a = 4 * sqrt(floatmax(T)),
                project_coulomb = false)
            @test_throws r"^ArgumentError: coadjoint_landau_maxwell_state: kinetic energy .* overflowed in" build(
                one2, perp; q = T(4), a = sqrt(floatmax(T)), project_coulomb = false)
            @test_throws r"^ArgumentError: coadjoint_landau_maxwell_state: kinetic energy .* overflowed in" coadjoint_landau_maxwell_state(
                basis, one2, perp, zero2, (x, y) -> 4 * sqrt(floatmax(T)) * A(x, y),
                zero2, zero2; project_coulomb = false)
            clipped = build(one2, E -> E < 1 ? perp(E) : -one(T))
            reference = build(one2, E -> E < 1 ? perp(E) : zero(T))
            @test clipped.U == reference.U && clipped.Λ == reference.Λ
            @test sum(clipped.Λ) > 0
            for (g, F) in ((one2, E -> zero(T)), (zero2, perp))
                empty = build(g, F)
                @test size(empty) == (6, 4, 1) && empty.Λ == [zero(T)]
            end
        end
    end

    @testset "magnetic kinetic substep against the discrete Landau exponential (K210)" begin
        # On a 2×2 grid every Poisson mode is a Nyquist mode, so the step is kinetic only. The
        # ground state is an eigenvector of the discrete Hamiltonian, so the exact exponential
        # keeps its projector; the symmetric 3-shear map moves it by O(τ³).
        for T in (Float64, Float32)
            b = CoadjointFourierBasis2D(one(T), one(T), 2, 2; hbar = T(1 / (2π)))
            d0 = coadjoint_landau_distribution(
                b, (x, y) -> one(T), E -> exp(-E); q = one(T), B0 = one(T), rmax = 1)
            u0 = vec(d0.U[:, :, 1])
            errs = map((T(0.4), T(0.2))) do τ
                d = CoadjointOrbitDistribution2D(b, d0.U, d0.Λ; q = d0.q, B0 = d0.B0)
                coadjoint_step!(d, CoadjointSplitting(order = 2), CoadjointWorkspace(d), τ)
                u1 = vec(d.U[:, :, 1])
                sqrt(sum(abs2, u1 * u1' - u0 * u0'))
            end
            @test errs[1] < T(1e-2)
            @test errs[2] <= T(1.25) * errs[1] / 8 + 64 * eps(T)
        end
    end

    @testset "3D VM transverse currents use the wrapped kinetic velocity of the sweeps" begin
        # Orbital at x = 0, uniform in y and z, constant Ax and Ay. Vmax = π ħ / h = 1 on the
        # 2×2×2 unit grid, the velocity grids are (0, -1), and n = |U|² / dV = 2 at x = 0.
        # q = 1/2 and B0 = 2 give one flux quantum, q Ax = 0.35, q Ay = 1.5, q B0 = 1.
        for T in (Float64, Float32)
            b3 = CoadjointFourierBasis3D(
                one(T), one(T), one(T), 2, 2, 2; hbar = T(1 / (2π)))
            U = zeros(Complex{T}, 2, 2, 2, 1)
            U[1, :, :, 1] .= T(0.5)
            Z = zeros(T, 2, 2, 2)
            Ax = fill(T(0.7), 2, 2, 2)
            Ay = fill(T(3), 2, 2, 2)
            q = T(0.5)
            for (B0, Jx_n, Jy_n) in (
            # B0 = 2: Jx/n = q mean(wrap(vx - 0.35 + y)) at y = 0 and y = 1/2;
            # Jy/n = q wrap(0 - 1.5) = q * 0.5
                (T(2), (q * T(0.15), q * T(-0.35)), q * T(0.5)),
            # B0 = 0: Jx/n = q mean(vx) - q² Ax and Jy/n = q * 0 - q² Ay, unwrapped
                (zero(T), (T(-0.425), T(-0.425)), T(-0.75)))
                st = CoadjointMaxwellState3D(b3, U, T[1], Ax, Ay, Z, Z, Z, Z; q, B0)
                f = coadjoint_maxwell_fields(st)
                @test isapprox(f.n[1, :, :], fill(T(2), 2, 2); rtol = 8 * eps(T))
                for j in 1:2
                    @test isapprox(f.Jx[1, j, :], fill(2 * Jx_n[j], 2); atol = 32 * eps(T))
                end
                @test isapprox(f.Jy[1, :, :], fill(2 * Jy_n, 2, 2); atol = 32 * eps(T))
            end
        end
    end

    @testset "Landau gauge factor against a 256-bit phase at large flux" begin
        # The reference evaluates exp(-i q B0 (x - ax)(y - ay) / ħ) from the same stored T inputs
        # in 256-bit arithmetic. Evaluating the phase in Float64 before rem2pi keeps the error
        # within 4 * eps(Float32) in Float32 and 8 * eps(Float64) * max(1, |θ|) in Float64.
        for T in (Float64, Float32)
            b = CoadjointFourierBasis2D(
                (T(0.25), T(1.25)), (T(-0.5), T(0.5)), 32, 32; hbar = T(1 / (2π)))
            ax = first(b.x_domain)
            ay = first(b.y_domain)
            for (q, B0) in ((one(T), T(3)), (one(T), T(65536)), (T(-0.5), T(2048)))
                G = VlasovMethods._build_landau_gauge_xy(
                    T, b.x, b.y, ax, ay, q, B0, b.hbar)
                ok = setprecision(BigFloat, 256) do
                    all(Iterators.product(1:32, 1:32)) do (i, j)
                        θ = -(big(q) * big(B0) *
                              ((big(b.x[i]) - big(ax)) *
                               (big(b.y[j]) - big(ay)))) / big(b.hbar)
                        tol = T === Float32 ? 4 * eps(Float32) :
                              8 * eps(Float64) * max(1.0, abs(Float64(θ)))
                        Float64(abs(Complex{BigFloat}(G[i, j]) - cis(θ))) <= tol
                    end
                end
                @test ok
            end
        end
    end

    @testset "2D Landau vacuum when (2π ħ)² overflows and F_perp is nonpositive" begin
        for (T, L, ħ) in ((Float32, 1.0f20, 1.0f20), (Float64, 1.0e155, 1.0e155))
            @test isinf(((T(2) * T(π)) * ħ)^2)
            b2 = CoadjointFourierBasis2D((zero(T), L), (zero(T), L), 2, 2; hbar = ħ)
            u_vac = VlasovMethods._canonical_unit_orbital_nd(b2)
            for g in ((x, y) -> one(T), (x, y) -> iszero(x) ? one(T) : T(2)),
                Fp in (E -> zero(T), E -> -one(T))

                d = coadjoint_landau_distribution(b2, g, Fp)
                @test d.Λ == T[zero(T)]
                @test d.U == u_vac
            end
        end
    end

    @testset "3D VM currents with no active orbital where the Peierls phase overflows" begin
        # Solenoidal A = A0 (cos 2πx sin 2πy, -sin 2πx cos 2πy, 0) with q λ / ħ beyond floatmax(T)
        # and Λ = [0]: the currents are zero for B0 = 0 and for one flux quantum B0 = 2π ħ.
        for (T, ħ) in ((Float32, 1.0f-30), (Float64, 1.0e-300))
            A0 = T(1e10)
            @test !isfinite(A0 / ((T(2) * T(π)) * ħ))
            b3 = CoadjointFourierBasis3D(one(T), one(T), one(T), 4, 4, 2; hbar = ħ)
            U = zeros(Complex{T}, 4, 4, 2, 1)
            U[1, 1, 1, 1] = one(T)
            Ax = [A0 * cospi(T(2) * x) * sinpi(T(2) * y)
                  for x in b3.x, y in b3.y, z in b3.z]
            Ay = [-A0 * sinpi(T(2) * x) * cospi(T(2) * y)
                  for x in b3.x, y in b3.y, z in b3.z]
            Z = zeros(T, 4, 4, 2)
            for B0 in ((T(2) * T(π)) * ħ, zero(T))
                st = CoadjointMaxwellState3D(
                    b3, U, T[0], Ax, Ay, Z, Z, Z, Z; q = one(T), B0)
                f = coadjoint_maxwell_fields(st)
                @test all(iszero, f.Jx)
                @test all(iszero, f.Jy)
                @test all(iszero, f.Jz)
                @test all(isfinite, f.Bz)
            end
        end
    end

    @testset "B0 != 0 order-4 Yoshida composition with cyclotron subcycles" begin
        for T in (Float64, Float32)
            Lx = T(4) * T(π)
            Ly = T(4) * T(π)
            Lz = T(4) * T(π)
            B0 = T(1.0)
            ħ = coadjoint_magnetic_hbar(Lx, Ly, B0, T(4.0), 64)
            b2 = CoadjointFourierBasis2D(Lx, Ly, 8, 8; hbar = ħ)
            b3 = CoadjointFourierBasis3D(Lx, Ly, Lz, 8, 8, 4; hbar = ħ)
            g2(x, y) = one(T) + T(0.08) * cos(T(0.5) * x) + T(0.05) * sin(T(0.5) * y)
            g3(x, y, z) = one(T) + T(0.08) * cos(T(0.5) * x) + T(0.05) * sin(T(0.5) * z)
            Fp(E) = exp(-E) / (T(2) * T(π))
            Fz(vz) = exp(-T(0.5) * vz^2) / sqrt(T(2) * T(π))
            Ax2(x, y) = T(0.03) * sin(T(0.5) * y)
            Ay2(x, y) = T(0.02) * cos(T(0.5) * x)
            z2(x, y) = zero(T)
            Ax3(x, y, z) = T(0.03) * sin(T(0.5) * y)
            Ay3(x, y, z) = T(0.02) * cos(T(0.5) * x)
            Az3(x, y, z) = T(0.025) * cos(T(0.5) * x)
            z3(x, y, z) = zero(T)

            c = cbrt(T(2))
            w1 = inv(T(2) - c)
            w0 = -c * w1
            # |q B0| τ = 0.8 gives at least 2 cyclotron subcycles per substep.
            τ = T(0.8)

            st2_0 = coadjoint_landau_maxwell_state(
                b2, g2, Fp, Ax2, Ay2, z2, z2; B0, rmax = 4)
            st2_4 = CoadjointMaxwellState2D(b2, st2_0.U, st2_0.Λ, st2_0.Ax, st2_0.Ay,
                st2_0.Ex_perp, st2_0.Ey_perp; q = st2_0.q, B0 = st2_0.B0)
            st2_2 = CoadjointMaxwellState2D(b2, st2_0.U, st2_0.Λ, st2_0.Ax, st2_0.Ay,
                st2_0.Ex_perp, st2_0.Ey_perp; q = st2_0.q, B0 = st2_0.B0)
            ws2 = CoadjointMaxwellWorkspace(st2_4)
            coadjoint_maxwell_step!(st2_4, CoadjointMaxwellSplitting(4), ws2, τ)
            m2 = CoadjointMaxwellSplitting(2)
            coadjoint_maxwell_step!(st2_2, m2, ws2, w1 * τ)
            coadjoint_maxwell_step!(st2_2, m2, ws2, w0 * τ)
            coadjoint_maxwell_step!(st2_2, m2, ws2, w1 * τ)
            @test eltype(st2_4.U) === Complex{T} && eltype(st2_4.Ax) === T
            @test st2_4.U != st2_0.U
            for (a, b) in ((st2_4.U, st2_2.U), (st2_4.Ax, st2_2.Ax), (st2_4.Ay, st2_2.Ay),
                (st2_4.Ex_perp, st2_2.Ex_perp), (st2_4.Ey_perp, st2_2.Ey_perp))
                nb = sqrt(sum(abs2, b))
                @test (iszero(nb) ? sqrt(sum(abs2, a - b)) :
                       sqrt(sum(abs2, a - b)) / nb) <= 256 * eps(T)
            end

            st3_0 = coadjoint_landau_maxwell_state(
                b3, g3, Fp, Fz, Ax3, Ay3, Az3, z3, z3, z3; B0, rmax = 4)
            st3_4 = CoadjointMaxwellState3D(b3, st3_0.U, st3_0.Λ, st3_0.Ax, st3_0.Ay,
                st3_0.Az, st3_0.Ex_perp, st3_0.Ey_perp, st3_0.Ez_perp;
                q = st3_0.q, B0 = st3_0.B0)
            st3_2 = CoadjointMaxwellState3D(b3, st3_0.U, st3_0.Λ, st3_0.Ax, st3_0.Ay,
                st3_0.Az, st3_0.Ex_perp, st3_0.Ey_perp, st3_0.Ez_perp;
                q = st3_0.q, B0 = st3_0.B0)
            ws3 = CoadjointMaxwellWorkspace(st3_4)
            coadjoint_maxwell_step!(st3_4, CoadjointMaxwellSplitting(4), ws3, τ)
            coadjoint_maxwell_step!(st3_2, m2, ws3, w1 * τ)
            coadjoint_maxwell_step!(st3_2, m2, ws3, w0 * τ)
            coadjoint_maxwell_step!(st3_2, m2, ws3, w1 * τ)
            @test eltype(st3_4.U) === Complex{T} && eltype(st3_4.Ax) === T
            @test st3_4.U != st3_0.U
            for (a, b) in ((st3_4.U, st3_2.U), (st3_4.Ax, st3_2.Ax), (st3_4.Ay, st3_2.Ay),
                (st3_4.Az, st3_2.Az), (st3_4.Ex_perp, st3_2.Ex_perp),
                (st3_4.Ey_perp, st3_2.Ey_perp), (st3_4.Ez_perp, st3_2.Ez_perp))
                nb = sqrt(sum(abs2, b))
                @test (iszero(nb) ? sqrt(sum(abs2, a - b)) :
                       sqrt(sum(abs2, a - b)) / nb) <= 256 * eps(T)
            end
        end
    end

    @testset "2D and 3D VP B0 != 0 multi-subcycle (nsub >= 2) and order-4 composition" begin
        for T in (Float64, Float32)
            Lx = T(4) * T(π)
            Ly = T(4) * T(π)
            Lz = T(4) * T(π)
            B0 = T(1.0)
            ħ = coadjoint_magnetic_hbar(Lx, Ly, B0, T(4.0), 64)
            b2 = CoadjointFourierBasis2D(Lx, Ly, 8, 8; hbar = ħ)
            b3 = CoadjointFourierBasis3D(Lx, Ly, Lz, 8, 8, 4; hbar = ħ)
            g2(x, y) = one(T) + T(0.08) * cos(T(0.5) * x) + T(0.05) * sin(T(0.5) * y)
            g3(x, y, z) = one(T) + T(0.08) * cos(T(0.5) * x) + T(0.05) * sin(T(0.5) * z)
            Fp(E) = exp(-E) / (T(2) * T(π))
            Fz(vz) = exp(-T(0.5) * vz^2) / sqrt(T(2) * T(π))

            d2_0 = coadjoint_landau_distribution(b2, g2, Fp; B0, rmax = 4)
            d3_0 = coadjoint_landau_distribution(b3, g3, Fp, Fz; B0, rmax = 4)
            c = cbrt(T(2))
            w1 = inv(T(2) - c)
            w0 = -c * w1

            # τ_small = 0.2 gives nsub = 1 (|q B0 τ/2| = 0.1 <= π/3);
            # τ_multi = 2.5 gives nsub >= 2 in every substep (|q B0 τ/2| = 1.25 > π/3).
            for (τ, expect_multi) in ((T(0.2), false), (T(2.5), true))
                τ_kin = T(0.5) * τ
                qB0 = d2_0.q * B0
                nsub = max(1, Int(ceil(abs(qB0 * τ_kin) / (T(π) / T(3)))))
                @test expect_multi ? (nsub >= 2) : (nsub == 1)
                θ_sub = (qB0 * τ_kin) / T(nsub)
                τ_x = tan(T(0.5) * θ_sub) / qB0
                τ_y = sin(θ_sub) / qB0

                # 2D VP: compare _fourier_nd_kinetic_step! against unmerged reference loop.
                d2_m = CoadjointOrbitDistribution2D(
                    b2, copy(d2_0.U), copy(d2_0.Λ); q = d2_0.q, B0)
                d2_ref = CoadjointOrbitDistribution2D(
                    b2, copy(d2_0.U), copy(d2_0.Λ); q = d2_0.q, B0)
                ws2 = CoadjointWorkspace(d2_m)
                VlasovMethods._fourier_nd_kinetic_step!(d2_m.U, b2, ws2.data, τ_kin)
                for _ in 1:nsub
                    VlasovMethods._fourier_nd_magnetic_x_shear!(d2_ref.U, b2, ws2.data, τ_x)
                    VlasovMethods._fourier_nd_magnetic_y_shear!(d2_ref.U, b2, ws2.data, τ_y)
                    VlasovMethods._fourier_nd_magnetic_x_shear!(d2_ref.U, b2, ws2.data, τ_x)
                end
                @test eltype(d2_m.U) === Complex{T}
                @test d2_m.U != d2_0.U
                if nsub == 1
                    @test d2_m.U == d2_ref.U
                else
                    @test _rel_frob_mag(d2_m.U, d2_ref.U) <= 256 * eps(T)
                end

                # 2D VP order-2 reversibility.
                d2_rev = CoadjointOrbitDistribution2D(
                    b2, copy(d2_0.U), copy(d2_0.Λ); q = d2_0.q, B0)
                coadjoint_step!(d2_rev, CoadjointSplitting(2), ws2, τ)
                @test d2_rev.U != d2_0.U
                coadjoint_step!(d2_rev, CoadjointSplitting(2), ws2, -τ)
                @test _rel_frob_mag(d2_rev.U, d2_0.U) <= 256 * eps(T)

                # 3D VP: compare _fourier_nd_kinetic_step! against unmerged reference loop + z.
                d3_m = CoadjointOrbitDistribution3D(
                    b3, copy(d3_0.U), copy(d3_0.Λ); q = d3_0.q, B0)
                d3_ref = CoadjointOrbitDistribution3D(
                    b3, copy(d3_0.U), copy(d3_0.Λ); q = d3_0.q, B0)
                ws3 = CoadjointWorkspace(d3_m)
                VlasovMethods._fourier_nd_kinetic_step!(d3_m.U, b3, ws3.data, τ_kin)
                for _ in 1:nsub
                    VlasovMethods._fourier_nd_magnetic_x_shear!(d3_ref.U, b3, ws3.data, τ_x)
                    VlasovMethods._fourier_nd_magnetic_y_shear!(d3_ref.U, b3, ws3.data, τ_y)
                    VlasovMethods._fourier_nd_magnetic_x_shear!(d3_ref.U, b3, ws3.data, τ_x)
                end
                VlasovMethods._fill_kinetic_phases!(
                    ws3.data.ph[3], b3.Tz, b3.hbar, τ_kin)
                VlasovMethods.mul!(d3_ref.U, ws3.data.plan_fz_U, d3_ref.U)
                for a in 1:size(d3_ref.U, 4), l in 1:b3.Nz, j in 1:b3.Ny, i in 1:b3.Nx
                    d3_ref.U[i, j, l, a] *= ws3.data.ph[3][l]
                end
                VlasovMethods.mul!(d3_ref.U, ws3.data.plan_bz_U, d3_ref.U)
                @test eltype(d3_m.U) === Complex{T}
                @test d3_m.U != d3_0.U
                if nsub == 1
                    @test d3_m.U == d3_ref.U
                else
                    @test _rel_frob_mag(d3_m.U, d3_ref.U) <= 256 * eps(T)
                end

                # 3D VP order-2 reversibility.
                d3_rev = CoadjointOrbitDistribution3D(
                    b3, copy(d3_0.U), copy(d3_0.Λ); q = d3_0.q, B0)
                coadjoint_step!(d3_rev, CoadjointSplitting(2), ws3, τ)
                @test d3_rev.U != d3_0.U
                coadjoint_step!(d3_rev, CoadjointSplitting(2), ws3, -τ)
                @test _rel_frob_mag(d3_rev.U, d3_0.U) <= 256 * eps(T)
            end

            # 2D and 3D VP B0 != 0 order-4 composition (nsub >= 2):
            # outer Yoshida T_mag junctions stay unmerged, so order-4 matches 3 order-2 substeps
            # to round-off (fails by O(τ^3) if whole T_mag is merged across junctions).
            τ_o4 = T(2.5)
            d2_4 = CoadjointOrbitDistribution2D(
                b2, copy(d2_0.U), copy(d2_0.Λ); q = d2_0.q, B0)
            d2_2 = CoadjointOrbitDistribution2D(
                b2, copy(d2_0.U), copy(d2_0.Λ); q = d2_0.q, B0)
            ws2 = CoadjointWorkspace(d2_4)
            coadjoint_step!(d2_4, CoadjointSplitting(4), ws2, τ_o4)
            coadjoint_step!(d2_2, CoadjointSplitting(2), ws2, w1 * τ_o4)
            coadjoint_step!(d2_2, CoadjointSplitting(2), ws2, w0 * τ_o4)
            coadjoint_step!(d2_2, CoadjointSplitting(2), ws2, w1 * τ_o4)
            @test eltype(d2_4.U) === Complex{T}
            @test d2_4.U != d2_0.U
            @test _rel_frob_mag(d2_4.U, d2_2.U) <= 256 * eps(T)
            coadjoint_step!(d2_4, CoadjointSplitting(4), ws2, -τ_o4)
            @test _rel_frob_mag(d2_4.U, d2_0.U) <= 256 * eps(T)

            d3_4 = CoadjointOrbitDistribution3D(
                b3, copy(d3_0.U), copy(d3_0.Λ); q = d3_0.q, B0)
            d3_2 = CoadjointOrbitDistribution3D(
                b3, copy(d3_0.U), copy(d3_0.Λ); q = d3_0.q, B0)
            ws3 = CoadjointWorkspace(d3_4)
            coadjoint_step!(d3_4, CoadjointSplitting(4), ws3, τ_o4)
            coadjoint_step!(d3_2, CoadjointSplitting(2), ws3, w1 * τ_o4)
            coadjoint_step!(d3_2, CoadjointSplitting(2), ws3, w0 * τ_o4)
            coadjoint_step!(d3_2, CoadjointSplitting(2), ws3, w1 * τ_o4)
            @test eltype(d3_4.U) === Complex{T}
            @test d3_4.U != d3_0.U
            @test _rel_frob_mag(d3_4.U, d3_2.U) <= 256 * eps(T)
            coadjoint_step!(d3_4, CoadjointSplitting(4), ws3, -τ_o4)
            @test _rel_frob_mag(d3_4.U, d3_0.U) <= 256 * eps(T)

            # Zero-allocation warm steps at nsub >= 2 for order 2 and order 4.
            @test min_allocated(collect, d2_0.Λ) > 0
            # skipped where a run forces --check-bounds=yes
            if Base.JLOptions().check_bounds != 1
                for ord in (2, 4)
                    @test min_allocated(
                        coadjoint_step!, d2_4, CoadjointSplitting(ord), ws2, τ_o4) == 0
                    @test min_allocated(
                        coadjoint_step!, d3_4, CoadjointSplitting(ord), ws3, τ_o4) == 0
                end
            end
        end
    end

    @testset "2D and 3D VM B0 != 0 cyclotron subcycles (n_cyc == 1 and n_cyc >= 2), order 2 and 4" begin
        for T in (Float64, Float32)
            Lx = T(4) * T(π)
            Ly = T(4) * T(π)
            Lz = T(4) * T(π)
            B0 = T(1.0)
            ħ = coadjoint_magnetic_hbar(Lx, Ly, B0, T(4.0), 64)
            b2 = CoadjointFourierBasis2D(Lx, Ly, 8, 8; hbar = ħ)
            b3 = CoadjointFourierBasis3D(Lx, Ly, Lz, 8, 8, 4; hbar = ħ)
            g2(x, y) = one(T) + T(0.08) * cos(T(0.5) * x) + T(0.05) * sin(T(0.5) * y)
            g3(x, y, z) = one(T) + T(0.08) * cos(T(0.5) * x) + T(0.05) * sin(T(0.5) * z)
            Fp(E) = exp(-E) / (T(2) * T(π))
            Fz(vz) = exp(-T(0.5) * vz^2) / sqrt(T(2) * T(π))
            Ax2(x, y) = T(0.03) * sin(T(0.5) * y)
            Ay2(x, y) = T(0.02) * cos(T(0.5) * x)
            Ex2(x, y) = T(0.02) * cos(T(0.5) * y)
            Ey2(x, y) = T(0.015) * sin(T(0.5) * x)
            # Small constant vector-potential offsets keep every wrapped kinetic velocity
            # strictly bounded away from the ±Vmax Brillouin zone boundary at all substeps.
            Ax3(x, y, z) = T(-0.06) + T(0.03) * sin(T(0.5) * y)
            Ay3(x, y, z) = T(-0.06) + T(0.02) * cos(T(0.5) * x)
            Az3(x, y, z) = T(-0.06) + T(0.025) * cos(T(0.5) * x)
            Ex3(x, y, z) = T(0.02) * cos(T(0.5) * z)
            Ey3(x, y, z) = T(0.015) * sin(T(0.5) * x)
            Ez3(x, y, z) = T(0.018) * cos(T(0.5) * y)

            st2_0 = coadjoint_landau_maxwell_state(
                b2, g2, Fp, Ax2, Ay2, Ex2, Ey2; B0, rmax = 4)
            st3_0 = coadjoint_landau_maxwell_state(
                b3, g3, Fp, Fz, Ax3, Ay3, Az3, Ex3, Ey3, Ez3; B0, rmax = 4)
            c = cbrt(T(2))
            w1 = inv(T(2) - c)
            w0 = -c * w1

            copy_st2(s) = CoadjointMaxwellState2D(b2, copy(s.U), copy(s.Λ),
                copy(s.Ax), copy(s.Ay), copy(s.Ex_perp), copy(s.Ey_perp);
                q = s.q, B0 = s.B0)
            copy_st3(s) = CoadjointMaxwellState3D(b3, copy(s.U), copy(s.Λ),
                copy(s.Ax), copy(s.Ay), copy(s.Az),
                copy(s.Ex_perp), copy(s.Ey_perp), copy(s.Ez_perp);
                q = s.q, B0 = s.B0)

            # 2D VM: n_cyc = 1 (τ = 0.2) and n_cyc >= 2 (τ = 0.8), order 2 and order 4.
            for (τ2, expect_multi) in ((T(0.2), false), (T(0.8), true))
                n_cyc2 = max(1, Int(ceil(abs(st2_0.q * B0 * τ2) / T(0.5))))
                @test expect_multi ? (n_cyc2 >= 2) : (n_cyc2 == 1)

                # Direct comparison of merged substep against unmerged reference loop.
                for dia in (true, false)
                    st2_m = copy_st2(st2_0)
                    st2_ref = copy_st2(st2_0)
                    ws2_m = CoadjointMaxwellWorkspace(st2_m)
                    ws2_ref = CoadjointMaxwellWorkspace(st2_ref)
                    ωp2 = dia ? VlasovMethods._maxwell_nd_plasma_freq2(st2_ref) : zero(T)
                    coadjoint_maxwell_step!(
                        st2_m, CoadjointMaxwellSplitting(2; diamagnetic = dia), ws2_m, τ2)

                    # Unmerged reference: EM(τ/2) → phi(τ/2) → [x(δ/2) y(δ) x(δ/2)]^n_cyc → leray → phi(τ/2) → EM(τ/2)
                    half_τ = T(0.5) * τ2
                    δ = τ2 / T(n_cyc2)
                    half_δ = T(0.5) * δ
                    VlasovMethods._maxwell_step_EM!(
                        st2_ref, ws2_ref.data, half_τ, ωp2, dia)
                    VlasovMethods._maxwell_step_phi!(st2_ref, ws2_ref.data, half_τ, false)
                    VlasovMethods._maxwell_prepare_peierls!(st2_ref, ws2_ref.data, Val(1))
                    VlasovMethods._maxwell_prepare_peierls!(st2_ref, ws2_ref.data, Val(2))
                    fill!(VlasovMethods._axis_current(ws2_ref.data, Val(1)), zero(T))
                    fill!(VlasovMethods._axis_current(ws2_ref.data, Val(2)), zero(T))
                    for _ in 1:n_cyc2
                        VlasovMethods._maxwell_step_axis!(
                            st2_ref, ws2_ref.data, half_δ, ωp2, dia, Val(1))
                        VlasovMethods._maxwell_step_axis!(
                            st2_ref, ws2_ref.data, δ, ωp2, dia, Val(2))
                        VlasovMethods._maxwell_step_axis!(
                            st2_ref, ws2_ref.data, half_δ, ωp2, dia, Val(1))
                    end
                    VlasovMethods._maxwell_apply_leray!(st2_ref, ws2_ref.data)
                    VlasovMethods._maxwell_step_phi!(st2_ref, ws2_ref.data, half_τ, false)
                    VlasovMethods._maxwell_step_EM!(
                        st2_ref, ws2_ref.data, half_τ, ωp2, dia)

                    @test eltype(st2_m.U) === Complex{T}
                    @test eltype(st2_m.Ax) === T && eltype(st2_m.Ay) === T
                    @test eltype(st2_m.Ex_perp) === T && eltype(st2_m.Ey_perp) === T
                    @test st2_m.U != st2_0.U && st2_m.Ex_perp != st2_0.Ex_perp
                    for (a, b) in ((st2_m.U, st2_ref.U), (st2_m.Ax, st2_ref.Ax),
                        (st2_m.Ay, st2_ref.Ay), (st2_m.Ex_perp, st2_ref.Ex_perp),
                        (st2_m.Ey_perp, st2_ref.Ey_perp))
                        if n_cyc2 == 1
                            @test a == b
                        else
                            @test _rel_frob_mag(a, b) <= 256 * eps(T)
                        end
                    end

                    # Gauss divergence after step.
                    invs2 = coadjoint_maxwell_invariants(st2_m)
                    @test invs2.div_A_error < 128 * eps(T)
                    @test invs2.div_E_perp_error < 128 * eps(T)

                    # Order-2 reversibility (E_perp ~ 0.02 cancels O(1) substep current ΔQ).
                    coadjoint_maxwell_step!(
                        st2_m, CoadjointMaxwellSplitting(2; diamagnetic = dia), ws2_m, -τ2)
                    for (a, b) in ((st2_m.U, st2_0.U), (st2_m.Ax, st2_0.Ax),
                        (st2_m.Ay, st2_0.Ay), (st2_m.Ex_perp, st2_0.Ex_perp),
                        (st2_m.Ey_perp, st2_0.Ey_perp))
                        @test _rel_frob_mag(a, b) <= 2048 * eps(T)
                    end

                    # Order-4 composition vs 3 order-2 substeps + Gauss divergence + reversibility.
                    st2_4 = copy_st2(st2_0)
                    st2_2 = copy_st2(st2_0)
                    coadjoint_maxwell_step!(
                        st2_4, CoadjointMaxwellSplitting(4; diamagnetic = dia), ws2_m, τ2)
                    m2 = CoadjointMaxwellSplitting(2; diamagnetic = dia)
                    coadjoint_maxwell_step!(st2_2, m2, ws2_ref, w1 * τ2)
                    coadjoint_maxwell_step!(st2_2, m2, ws2_ref, w0 * τ2)
                    coadjoint_maxwell_step!(st2_2, m2, ws2_ref, w1 * τ2)
                    @test eltype(st2_4.U) === Complex{T}
                    @test eltype(st2_4.Ax) === T && eltype(st2_4.Ay) === T
                    @test eltype(st2_4.Ex_perp) === T && eltype(st2_4.Ey_perp) === T
                    for (a, b) in ((st2_4.U, st2_2.U), (st2_4.Ax, st2_2.Ax),
                        (st2_4.Ay, st2_2.Ay), (st2_4.Ex_perp, st2_2.Ex_perp),
                        (st2_4.Ey_perp, st2_2.Ey_perp))
                        @test _rel_frob_mag(a, b) <= 256 * eps(T)
                    end
                    invs2_4 = coadjoint_maxwell_invariants(st2_4)
                    @test invs2_4.div_A_error < 128 * eps(T)
                    @test invs2_4.div_E_perp_error < 128 * eps(T)
                    coadjoint_maxwell_step!(
                        st2_4, CoadjointMaxwellSplitting(4; diamagnetic = dia), ws2_m, -τ2)
                    for (a, b) in ((st2_4.U, st2_0.U), (st2_4.Ax, st2_0.Ax),
                        (st2_4.Ay, st2_0.Ay), (st2_4.Ex_perp, st2_0.Ex_perp),
                        (st2_4.Ey_perp, st2_0.Ey_perp))
                        @test _rel_frob_mag(a, b) <= 2048 * eps(T)
                    end
                end
            end

            # 3D VM: n_cyc = 1 (τ = 0.2) and n_cyc >= 2 (τ = 1.2, |q B0 τ/2| = 0.6 > 0.5),
            # order 2 and order 4.
            for (τ3, expect_multi) in ((T(0.2), false), (T(1.2), true))
                n_cyc3 = max(1, Int(ceil(abs(st3_0.q * B0 * (T(0.5) * τ3)) / T(0.5))))
                @test expect_multi ? (n_cyc3 >= 2) : (n_cyc3 == 1)

                for dia in (true, false)
                    st3_m = copy_st3(st3_0)
                    st3_ref = copy_st3(st3_0)
                    ws3_m = CoadjointMaxwellWorkspace(st3_m)
                    ws3_ref = CoadjointMaxwellWorkspace(st3_ref)
                    ωp2 = dia ? VlasovMethods._maxwell_nd_plasma_freq2(st3_ref) : zero(T)
                    coadjoint_maxwell_step!(
                        st3_m, CoadjointMaxwellSplitting(2; diamagnetic = dia), ws3_m, τ3)

                    # Unmerged reference: two 1:n_cyc loops around z(τ3).
                    half_τ = T(0.5) * τ3
                    δ = half_τ / T(n_cyc3)
                    half_δ = T(0.5) * δ
                    VlasovMethods._maxwell_step_EM!(
                        st3_ref, ws3_ref.data, half_τ, ωp2, dia)
                    VlasovMethods._maxwell_step_phi!(st3_ref, ws3_ref.data, half_τ, false)
                    VlasovMethods._maxwell_prepare_peierls!(st3_ref, ws3_ref.data, Val(1))
                    VlasovMethods._maxwell_prepare_peierls!(st3_ref, ws3_ref.data, Val(2))
                    VlasovMethods._maxwell_prepare_peierls!(st3_ref, ws3_ref.data, Val(3))
                    fill!(VlasovMethods._axis_current(ws3_ref.data, Val(1)), zero(T))
                    fill!(VlasovMethods._axis_current(ws3_ref.data, Val(2)), zero(T))
                    fill!(VlasovMethods._axis_current(ws3_ref.data, Val(3)), zero(T))
                    for _ in 1:n_cyc3
                        VlasovMethods._maxwell_step_axis!(
                            st3_ref, ws3_ref.data, half_δ, ωp2, dia, Val(1))
                        VlasovMethods._maxwell_step_axis!(
                            st3_ref, ws3_ref.data, δ, ωp2, dia, Val(2))
                        VlasovMethods._maxwell_step_axis!(
                            st3_ref, ws3_ref.data, half_δ, ωp2, dia, Val(1))
                    end
                    VlasovMethods._maxwell_step_axis!(
                        st3_ref, ws3_ref.data, τ3, ωp2, dia, Val(3))
                    for _ in 1:n_cyc3
                        VlasovMethods._maxwell_step_axis!(
                            st3_ref, ws3_ref.data, half_δ, ωp2, dia, Val(1))
                        VlasovMethods._maxwell_step_axis!(
                            st3_ref, ws3_ref.data, δ, ωp2, dia, Val(2))
                        VlasovMethods._maxwell_step_axis!(
                            st3_ref, ws3_ref.data, half_δ, ωp2, dia, Val(1))
                    end
                    VlasovMethods._maxwell_apply_leray!(st3_ref, ws3_ref.data)
                    VlasovMethods._maxwell_step_phi!(st3_ref, ws3_ref.data, half_τ, false)
                    VlasovMethods._maxwell_step_EM!(
                        st3_ref, ws3_ref.data, half_τ, ωp2, dia)

                    @test eltype(st3_m.U) === Complex{T}
                    @test eltype(st3_m.Ax) === T && eltype(st3_m.Ay) === T &&
                          eltype(st3_m.Az) === T
                    @test eltype(st3_m.Ex_perp) === T && eltype(st3_m.Ey_perp) === T &&
                          eltype(st3_m.Ez_perp) === T
                    @test st3_m.U != st3_0.U && st3_m.Ex_perp != st3_0.Ex_perp
                    for (a, b) in ((st3_m.U, st3_ref.U), (st3_m.Ax, st3_ref.Ax),
                        (st3_m.Ay, st3_ref.Ay), (st3_m.Az, st3_ref.Az),
                        (st3_m.Ex_perp, st3_ref.Ex_perp), (st3_m.Ey_perp, st3_ref.Ey_perp),
                        (st3_m.Ez_perp, st3_ref.Ez_perp))
                        if n_cyc3 == 1
                            @test a == b
                        else
                            @test _rel_frob_mag(a, b) <= 256 * eps(T)
                        end
                    end

                    # Gauss divergence after step.
                    invs3 = coadjoint_maxwell_invariants(st3_m)
                    @test invs3.div_A_error < 128 * eps(T)
                    @test invs3.div_E_perp_error < 128 * eps(T)

                    # Order-2 reversibility (E_perp ~ 0.02 cancels O(1) substep current ΔQ).
                    coadjoint_maxwell_step!(
                        st3_m, CoadjointMaxwellSplitting(2; diamagnetic = dia), ws3_m, -τ3)
                    for (a, b) in ((st3_m.U, st3_0.U), (st3_m.Ax, st3_0.Ax),
                        (st3_m.Ay, st3_0.Ay), (st3_m.Az, st3_0.Az),
                        (st3_m.Ex_perp, st3_0.Ex_perp), (st3_m.Ey_perp, st3_0.Ey_perp),
                        (st3_m.Ez_perp, st3_0.Ez_perp))
                        @test _rel_frob_mag(a, b) <= 2048 * eps(T)
                    end

                    # Order-4 composition vs 3 order-2 substeps + Gauss divergence + reversibility.
                    st3_4 = copy_st3(st3_0)
                    st3_2 = copy_st3(st3_0)
                    coadjoint_maxwell_step!(
                        st3_4, CoadjointMaxwellSplitting(4; diamagnetic = dia), ws3_m, τ3)
                    m2 = CoadjointMaxwellSplitting(2; diamagnetic = dia)
                    coadjoint_maxwell_step!(st3_2, m2, ws3_ref, w1 * τ3)
                    coadjoint_maxwell_step!(st3_2, m2, ws3_ref, w0 * τ3)
                    coadjoint_maxwell_step!(st3_2, m2, ws3_ref, w1 * τ3)
                    @test eltype(st3_4.U) === Complex{T}
                    @test eltype(st3_4.Ax) === T && eltype(st3_4.Ay) === T &&
                          eltype(st3_4.Az) === T
                    @test eltype(st3_4.Ex_perp) === T && eltype(st3_4.Ey_perp) === T &&
                          eltype(st3_4.Ez_perp) === T
                    for (a, b) in ((st3_4.U, st3_2.U), (st3_4.Ax, st3_2.Ax),
                        (st3_4.Ay, st3_2.Ay), (st3_4.Az, st3_2.Az),
                        (st3_4.Ex_perp, st3_2.Ex_perp), (st3_4.Ey_perp, st3_2.Ey_perp),
                        (st3_4.Ez_perp, st3_2.Ez_perp))
                        @test _rel_frob_mag(a, b) <= 256 * eps(T)
                    end
                    invs3_4 = coadjoint_maxwell_invariants(st3_4)
                    @test invs3_4.div_A_error < 128 * eps(T)
                    @test invs3_4.div_E_perp_error < 128 * eps(T)
                    coadjoint_maxwell_step!(
                        st3_4, CoadjointMaxwellSplitting(4; diamagnetic = dia), ws3_m, -τ3)
                    for (a, b) in ((st3_4.U, st3_0.U), (st3_4.Ax, st3_0.Ax),
                        (st3_4.Ay, st3_0.Ay), (st3_4.Az, st3_0.Az),
                        (st3_4.Ex_perp, st3_0.Ex_perp), (st3_4.Ey_perp, st3_0.Ey_perp),
                        (st3_4.Ez_perp, st3_0.Ez_perp))
                        @test _rel_frob_mag(a, b) <= 2048 * eps(T)
                    end
                    # 1-ULP stability guard: shifting Ax by -eps(T) before reversal must not
                    # cross the Brillouin zone boundary.
                    st3_p = copy_st3(st3_0)
                    coadjoint_maxwell_step!(
                        st3_p, CoadjointMaxwellSplitting(4; diamagnetic = dia), ws3_m, τ3)
                    st3_p.Ax .-= eps(T)
                    coadjoint_maxwell_step!(
                        st3_p, CoadjointMaxwellSplitting(4; diamagnetic = dia), ws3_m, -τ3)
                    for (a, b) in ((st3_p.U, st3_0.U), (st3_p.Ax, st3_0.Ax),
                        (st3_p.Ay, st3_0.Ay), (st3_p.Az, st3_0.Az),
                        (st3_p.Ex_perp, st3_0.Ex_perp), (st3_p.Ey_perp, st3_0.Ey_perp),
                        (st3_p.Ez_perp, st3_0.Ez_perp))
                        @test _rel_frob_mag(a, b) <= 2048 * eps(T)
                    end
                end
            end

            # Zero-allocation warm steps at n_cyc >= 2 for order 2 and order 4.
            @test min_allocated(collect, st2_0.Λ) > 0
            # skipped where a run forces --check-bounds=yes
            if Base.JLOptions().check_bounds != 1
                st2_a = copy_st2(st2_0)
                ws2_a = CoadjointMaxwellWorkspace(st2_a)
                st3_a = copy_st3(st3_0)
                ws3_a = CoadjointMaxwellWorkspace(st3_a)
                for dia in (true, false), ord in (2, 4)

                    @test min_allocated(coadjoint_maxwell_step!, st2_a,
                        CoadjointMaxwellSplitting(ord; diamagnetic = dia),
                        ws2_a, T(0.8)) == 0
                    @test min_allocated(coadjoint_maxwell_step!, st3_a,
                        CoadjointMaxwellSplitting(ord; diamagnetic = dia),
                        ws3_a, T(1.2)) == 0
                end
            end
        end
    end
end

@testset "losses, $T" for T in (Float64, Float32)
    maxwellian(v) = exp(-v^2 / 2) / sqrt(T(2π))
    F(E) = exp(-E) / T(2π)
    F_signed(E) = F(E) * (1 - E / 3)
    Fz(v) = maxwellian(v) * (1 - v^2 / 20)
    # The constructor clips each factor on its own
    clipped_product(a, b, c = 1) = min(a, b, c) < 0 ? -abs(a * b * c) : a * b * c
    energy(vx, vy, u) = ((vx - u[1])^2 + (vy - u[2])^2) / 2

    # Losses of `build(; kw...)` against the profile `f` at the canonical momenta
    function test_losses(build, f, xs, vs, caller; rmax)
        reference = reference_losses(f, xs, vs)
        all_modes = build(; rtol = 0, rescale_mass = false)
        raw = build(; rmax, rescale_mass = false)
        state, messages = with_warnings(() -> build(; rmax))
        rank = 1 - sum(Float64, raw.Λ) / sum(Float64, all_modes.Λ)
        @test rank > 5e-3
        @test holds_losses(state, rank, reference.clipped, reference.outside)
        @test raw.losses === state.losses
        @test startswith(only(messages), "$caller: ")
        return state
    end

    b2 = CoadjointFourierBasis2D(T(4π), T(3π), 8, 6; hbar = T(1.5))
    b3 = CoadjointFourierBasis3D(T(4π), T(3π), T(2.5π), 6, 4, 4; hbar = T(1.5))
    none(x...) = zero(T)
    u = (T(0.3), T(-0.2))
    q = T(1.3)
    # B0 = 1 for one flux quantum number of the domain
    B0 = 2 * T(π) * b2.hbar * 8 / (q * b2.Lx * b2.Ly)
    for B0 in (zero(T), B0),
        (signed, g_const) in ((false, true), (true, true), (true, false))

        Fp = signed ? F_signed : F
        g2 = g_const ? (x, y) -> T(0.7) : (x, y) -> T(0.5) + cos(x / 2)
        g3 = g_const ? (x, y, z) -> T(0.7) :
             (x, y, z) -> T(0.5) + cos(x / 2) * cos(T(0.8) * z)
        kw = (; q, B0, drift = u)
        profile2(i, j, vx, vy) = clipped_product(g2(b2.x[i], b2.y[j]), Fp(energy(vx, vy, u)))
        landau2(; more...) = coadjoint_landau_distribution(b2, g2, Fp; kw..., more...)
        test_losses(landau2, profile2, (1:8, 1:6), (b2.vx, b2.vy),
            "coadjoint_landau_distribution"; rmax = 9)
        profile3(i, j, l, vx, vy, vz) = clipped_product(
            g3(b3.x[i], b3.y[j], b3.z[l]), Fp(energy(vx, vy, u)), Fz(vz))
        xs3, vs3 = (1:6, 1:4, 1:4), (b3.vx, b3.vy, b3.vz)
        landau3(; more...) = coadjoint_landau_distribution(b3, g3, Fp, Fz; kw..., more...)
        test_losses(
            landau3, profile3, xs3, vs3, "coadjoint_landau_distribution"; rmax = 20)

        # With a vector potential the profiles take p - q A
        A2 = ((x, y) -> T(0.6) * cos(2 * y / 3), (x, y) -> T(-0.5) * sin(x / 2))
        maxwell2(; more...) = coadjoint_landau_maxwell_state(
            b2, g2, Fp, A2..., none, none; kw..., more...)
        st2 = with_warnings(maxwell2)[1]
        test_losses(maxwell2,
            (i, j, px, py) -> profile2(i, j, px - q * st2.Ax[i, j], py - q * st2.Ay[i, j]),
            (1:8, 1:6), (b2.vx, b2.vy), "coadjoint_landau_maxwell_state"; rmax = 9)
        A3 = ((x, y, z) -> T(0.6) * cos(2 * y / 3), (x, y, z) -> T(-0.5) * sin(x / 2),
            (x, y, z) -> T(0.4) * cos(x / 2 + 2 * y / 3))
        for A in ((none, none, none), A3)
            maxwell3(; more...) = coadjoint_landau_maxwell_state(
                b3, g3, Fp, Fz, A..., none, none, none; kw..., more...)
            st3 = with_warnings(maxwell3)[1]
            kinetic3(i, j, l, px, py, pz) = profile3(i, j, l, px - q * st3.Ax[i, j, l],
                py - q * st3.Ay[i, j, l], pz - q * st3.Az[i, j, l])
            test_losses(
                maxwell3, kinetic3, xs3, vs3, "coadjoint_landau_maxwell_state"; rmax = 20)
        end
    end

    @testset "the quantisation of the energy is no loss" begin
        ħ = T(4π / 9.5) # flux quantum number 19
        b = CoadjointFourierBasis2D(T(4π), T(4π), 12, 12; hbar = ħ)
        state, messages = with_warnings() do
            coadjoint_landau_distribution(b, (x, y) -> one(T), F; B0 = one(T), rtol = 0)
        end
        share = (ħ / 2) / sinh(ħ / 2)
        @test share < 0.94
        @test isapprox(sum(state.Λ) / T(4π)^2, share; atol = 5e-3)
        @test state.losses.rank <= 8 * eps(T) && iszero(state.losses.clipped)
        @test 1e-5 < state.losses.outside < 1e-3 && isempty(messages)
    end

    @testset "infinite at a lattice energy that is no eigenvalue" begin
        singular(E) = F(E) / sqrt(E)
        one2, one3 = (x, y) -> one(T), (x, y, z) -> one(T)
        kw = (; q, B0)
        for build in (() -> coadjoint_landau_distribution(b2, one2, singular; kw...),
            () -> coadjoint_landau_distribution(b3, one3, singular, maxwellian; kw...))
            state, messages = with_warnings(build)
            @test all(isfinite, state.U) && 0 < sum(state.Λ) < Inf
            @test isnan(state.losses.outside) && length(messages) == 1
        end
    end

    @testset "zero profiles" begin
        for build in (() -> coadjoint_landau_distribution(b2, none, F),
            () -> coadjoint_landau_distribution(b2, none, none),
            () -> coadjoint_landau_distribution(b3, none, F, Fz),
            () -> coadjoint_landau_distribution(b3, none, none, none),
            () -> coadjoint_landau_maxwell_state(
            b3, none, none, none, none, none, none, none, none, none))
            state, messages = with_warnings(build)
            @test state.Λ == [zero(T)] && isempty(messages)
            @test state.losses === map(T, NO_LOSSES)
        end
        negative(x...) = -one(T)
        for build in (() -> coadjoint_landau_distribution(b2, negative, F),
            () -> coadjoint_landau_distribution(b3, negative, F, Fz),
            () -> coadjoint_landau_maxwell_state(
            b3, negative, F, Fz, (x, y, z) -> sin(2 * y / 3), none, none, none, none, none))
            state, messages = with_warnings(build)
            @test state.Λ == [zero(T)] && length(messages) == 1
            @test state.losses.clipped === one(T)
        end
        # Infinite outside values behave identically with A == 0 and nonzero A
        A2_inf = ((x, y) -> T(0.2) * cos(2 * y / 3), (x, y) -> T(-0.2) * sin(x / 2))
        A3_inf = ((x, y, z) -> T(0.2) * cos(2 * y / 3), (x, y, z) -> T(-0.2) * sin(x / 2),
            none)
        E_edge = ((maximum(abs, b2.vx) + T(0.5))^2 + (maximum(abs, b2.vy) + T(0.5))^2) / 2
        F_neginf(E) = E > E_edge ? T(-Inf) : F(E)
        F_posinf(E) = E > E_edge ? T(Inf) : F(E)
        for build in (() -> coadjoint_landau_distribution(b2, none, F_neginf),
            () -> coadjoint_landau_maxwell_state(b2, none, F_neginf, A2_inf..., none, none),
            () -> coadjoint_landau_distribution(b3, none, F_neginf, Fz),
            () -> coadjoint_landau_maxwell_state(
            b3, none, F_neginf, Fz, A3_inf..., none, none, none))
            state, messages = with_warnings(build)
            @test state.losses === map(T, NO_LOSSES) && isempty(messages)
        end
        for build in (() -> coadjoint_landau_distribution(b2, negative, F_posinf),
            () -> coadjoint_landau_maxwell_state(
            b2, negative, F_posinf, A2_inf..., none, none),
            () -> coadjoint_landau_distribution(b3, negative, F_posinf, Fz),
            () -> coadjoint_landau_maxwell_state(
            b3, negative, F_posinf, Fz, A3_inf..., none, none, none))
            state, messages = with_warnings(build)
            @test isnan(state.losses.outside) && length(messages) == 1
        end
    end
end

@testset "B0 != 0 Maxwell step energy conservation (2D and 3D), $T" for T in (
    Float64, Float32)
    Lx, Ly, Lz = T(4π), T(3π), T(2.5π)
    q = T(-1.3)
    B0 = T(1.2)
    ħ = coadjoint_magnetic_hbar(Lx, Ly, B0, T(4.0), 48; q)
    b2 = CoadjointFourierBasis2D((zero(T), Lx), (zero(T), Ly), 8, 6; hbar = ħ)
    b3 = CoadjointFourierBasis3D(
        (zero(T), Lx), (zero(T), Ly), (zero(T), Lz), 8, 6, 4; hbar = ħ)
    Fp(E) = exp(-E) / T(2π)
    Fz(vz) = exp(-T(0.5) * vz^2) / sqrt(T(2π))
    kx0, ky0, kz0 = T(2π) / Lx, T(2π) / Ly, T(2π) / Lz
    g2(x, y) = one(T) + T(0.08) * cos(kx0 * x) + T(0.05) * sin(ky0 * y)
    g3(x, y, z) = one(T) + T(0.08) * cos(kx0 * x) * cos(kz0 * z) + T(0.05) * sin(ky0 * y)
    z2(x, y) = zero(T)
    z3(x, y, z) = zero(T)
    method = CoadjointMaxwellSplitting(2; diamagnetic = true)

    st2 = coadjoint_landau_maxwell_state(b2, g2, Fp, z2, z2, z2, z2; q, B0, rmax = 4)
    U2_0 = copy(st2.U)
    e2_0 = coadjoint_maxwell_invariants(st2).energy
    ws2 = CoadjointMaxwellWorkspace(st2)
    coadjoint_maxwell_step!(st2, method, ws2, T(0.2))
    e2_1 = coadjoint_maxwell_invariants(st2).energy
    @test e2_0 isa T && e2_1 isa T
    @test _rel_frob_mag(st2.U, U2_0) > T(1e-2)
    @test abs(e2_1 - e2_0) / abs(e2_0) < T(5e-3)

    st3 = coadjoint_landau_maxwell_state(
        b3, g3, Fp, Fz, z3, z3, z3, z3, z3, z3; q, B0, rmax = 4)
    U3_0 = copy(st3.U)
    e3_0 = coadjoint_maxwell_invariants(st3).energy
    ws3 = CoadjointMaxwellWorkspace(st3)
    coadjoint_maxwell_step!(st3, method, ws3, T(0.2))
    e3_1 = coadjoint_maxwell_invariants(st3).energy
    @test e3_0 isa T && e3_1 isa T
    @test _rel_frob_mag(st3.U, U3_0) > T(1e-2)
    @test abs(e3_1 - e3_0) / abs(e3_0) < T(5e-3)
end
