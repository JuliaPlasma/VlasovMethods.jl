using Test
using VlasovMethods

function _alloc_vp_mag(d::D, m::M, ws::W, τ::T) where {D, M, W, T}
    coadjoint_step!(d, m, ws, τ)
    coadjoint_step!(d, m, ws, τ)
    return @allocated coadjoint_step!(d, m, ws, τ)
end

function _alloc_vm_mag(st::S, m::M, ws::W, τ::T) where {S, M, W, T}
    coadjoint_maxwell_step!(st, m, ws, τ)
    coadjoint_maxwell_step!(st, m, ws, τ)
    return @allocated coadjoint_maxwell_step!(st, m, ws, τ)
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
        @test coadjoint_magnetic_hbar(4.0, 6.0, 0.0, 4.0, 8) ≈ coadjoint_hbar(4.0, 4.0, 8)

        # Quantised flux check in Float64 and Float32 with both signs of B0 and q,
        # and default q = -1 preserving Float32 precision
        for T in (Float64, Float32)
            Lx, Ly = T(4) * T(π), T(3) * T(π)
            ħ_def = coadjoint_magnetic_hbar(Lx, Ly, T(1.3), T(4.0), 12)
            @test ħ_def isa T
            @test ħ_def > zero(T)
            @test_throws r"^ArgumentError: coadjoint_magnetic_hbar: flux quantum number .* overflows Int" coadjoint_magnetic_hbar(
                one(T), one(T), T(2) * T(typemax(Int)), one(T), 1)
            for (B0, q) in ((T(1.3), -one(T)), (T(-2.1), T(1.5)))
                ħ = coadjoint_magnetic_hbar(Lx, Ly, B0, T(4.0), 12; q)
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
        ħ = coadjoint_magnetic_hbar(Lx, Ly, B0, 4.0, 8)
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
        ħ = coadjoint_magnetic_hbar(Lx, Ly, B0, 4.0, Nx)
        b2 = CoadjointFourierBasis2D(Lx, Ly, Nx, Ny; hbar = ħ)
        F_maxw(E) = exp(-E) / (2.0 * Float64(π))
        g_uni(x, y) = 1.0

        # Exact stationary Landau thermal equilibrium
        ħ_eq = coadjoint_magnetic_hbar(Lx, Ly, B0, 5.0, 16)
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
            ħ_c = coadjoint_magnetic_hbar(Lx, Ly, B0_val, 5.5, 16)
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
        ħ_ebw = coadjoint_magnetic_hbar(Lx, Ly, 1.0, 4.0, 12)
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

    @testset "2D2V and 3D3V VM with B0: invariants, convergence, fields, rollback" begin
        Lx = 4.0 * Float64(π)
        Ly = 4.0 * Float64(π)
        Lz = 4.0 * Float64(π)
        B0 = 1.2
        ħ = coadjoint_magnetic_hbar(Lx, Ly, B0, 4.0, 8)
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

        # 2D VM rollback on overflow (both infinite and finite-angle Int subcycle overflow)
        st2_ov = CoadjointMaxwellState2D(
            b2, st2_ref.U, st2_ref.Λ, st2_ref.Ax, st2_ref.Ay,
            st2_ref.Ex_perp, st2_ref.Ey_perp; q = st2_ref.q, B0 = st2_ref.B0)
        U_snap = copy(st2_ov.U)
        Ax_snap = copy(st2_ov.Ax)
        for τ_ov in (floatmax(Float64), 1e25)
            @test_throws r"^coadjoint_maxwell_step!: .*overflow" coadjoint_maxwell_step!(
                st2_ov, CoadjointMaxwellSplitting(order = 2), ws2, τ_ov)
            @test st2_ov.U == U_snap
            @test st2_ov.Ax == Ax_snap
        end

        # 2D VP rollback on finite-angle Int subcycle overflow
        d2_ov = coadjoint_landau_distribution(b2, g2, F_perp; B0 = B0, rmax = 8)
        U2_snap = copy(d2_ov.U)
        ws2_ov = CoadjointWorkspace(d2_ov)
        @test_throws r"^coadjoint_step!: .*overflow" coadjoint_step!(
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
            ħ = coadjoint_magnetic_hbar(Lx, Ly, B0, T(4.0), 8)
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
                @test _alloc_vp_mag(
                    d2, CoadjointSplitting(order = 2), CoadjointWorkspace(d2), T(0.1)) == 0
                @test _alloc_vm_mag(
                    st2, CoadjointMaxwellSplitting(order = 2),
                    CoadjointMaxwellWorkspace(st2), T(0.1)) == 0
                @test _alloc_vp_mag(
                    d3, CoadjointSplitting(order = 2), CoadjointWorkspace(d3), T(0.1)) == 0
                @test _alloc_vm_mag(
                    st3, CoadjointMaxwellSplitting(order = 2),
                    CoadjointMaxwellWorkspace(st3), T(0.1)) == 0
            end
        end
    end
end
