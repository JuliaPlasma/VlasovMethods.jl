using LinearAlgebra
using OffsetArrays
using Test
using VlasovMethods

include("../helpers/allocations.jl")
include("../helpers/losses.jl")

const COADJOINT_3D_EXPORTS = (
    :CoadjointFourierBasis3D,
    :CoadjointOrbitDistribution3D
)

function _separable_axis_fn(::Type{T}, L::T;
        alpha::T = zero(T), v_drift::T = zero(T), use_sin::Bool = false) where {
        T <: AbstractFloat}
    k0 = T(2) * T(π) / L
    inv_sqrt_2pi = inv(sqrt(T(2) * T(π)))
    return (coord, vel) -> begin
        cT = T(coord)
        dv = T(vel) - v_drift
        mod_spatial = use_sin ? (one(T) + alpha * sin(k0 * cT)) :
                      (one(T) + alpha * cos(k0 * cT))
        mod_spatial * exp(-T(0.5) * (dv * dv)) * inv_sqrt_2pi
    end
end

@testset "Exports and docstrings" begin
    exported = names(VlasovMethods)
    for sym in COADJOINT_3D_EXPORTS
        @test sym in exported
        @test Base.Docs.hasdoc(VlasovMethods, sym)
    end
    @test !(:AbstractCoadjointBasis3D in exported)
    @test Base.Docs.hasdoc(VlasovMethods, :AbstractCoadjointBasis3D)
end

@testset "CoadjointFourierBasis3D construction and operators, $T" for T in (Float64, Float32)
    ax, bx = T(-1.5), T(2.5)
    ay, by = T(0.5), T(3.5)
    az, bz = T(-0.25), T(4.75)
    Lx, Ly, Lz = bx - ax, by - ay, bz - az
    Nx, Ny, Nz = 8, 6, 4
    hbar = T(0.75)

    b = CoadjointFourierBasis3D((ax, bx), (ay, by), (az, bz), Nx, Ny, Nz; hbar)
    @test b isa CoadjointFourierBasis3D{T}
    @test b isa VlasovMethods.AbstractCoadjointBasis3D{T}
    @test isconcretetype(typeof(b))
    @test all(f -> isconcretetype(fieldtype(typeof(b), f)), fieldnames(typeof(b)))
    @test eltype(b) === T
    @test eltype(typeof(b)) === T
    @test size(b) == (Nx, Ny, Nz)
    @test size(b, 1) == Nx
    @test size(b, 2) == Ny
    @test size(b, 3) == Nz
    @test size(b, 4) == 1
    @test_throws BoundsError((Nx, Ny, Nz), 0) size(b, 0)
    @test length(b) == Nx * Ny * Nz
    @test b.x_domain == (ax, bx)
    @test b.y_domain == (ay, by)
    @test b.z_domain == (az, bz)
    @test b.Lx === Lx
    @test b.Ly === Ly
    @test b.Lz === Lz
    @test b.Nx === Nx
    @test b.Ny === Ny
    @test b.Nz === Nz
    @test b.hbar === hbar
    @test isapprox(b.hx, Lx / T(Nx); rtol = 8 * eps(T))
    @test isapprox(b.hy, Ly / T(Ny); rtol = 8 * eps(T))
    @test isapprox(b.hz, Lz / T(Nz); rtol = 8 * eps(T))
    @test isapprox(b.dV, b.hx * b.hy * b.hz; rtol = 8 * eps(T))
    @test isapprox(b.hvx, T(2) * T(π) * hbar / Lx; rtol = 8 * eps(T))
    @test isapprox(b.hvy, T(2) * T(π) * hbar / Ly; rtol = 8 * eps(T))
    @test isapprox(b.hvz, T(2) * T(π) * hbar / Lz; rtol = 8 * eps(T))
    @test b.x == T[ax + T(i - 1) * b.hx for i in 1:Nx]
    @test b.y == T[ay + T(j - 1) * b.hy for j in 1:Ny]
    @test b.z == T[az + T(l - 1) * b.hz for l in 1:Nz]

    # Convenience (Lx, Ly, Lz) constructor
    b_len = CoadjointFourierBasis3D(Lx, Ly, Lz, Nx, Ny, Nz; hbar)
    @test b_len isa CoadjointFourierBasis3D{T}
    @test b_len.x_domain == (zero(T), Lx)
    @test b_len.y_domain == (zero(T), Ly)
    @test b_len.z_domain == (zero(T), Lz)
    @test b_len.kx == b.kx
    @test b_len.ky == b.ky
    @test b_len.kz == b.kz
    @test b_len.dV === b.dV

    # Nyquist zeroing in kx_d1, ky_d1, kz_d1
    nx_nyq = Nx ÷ 2 + 1
    ny_nyq = Ny ÷ 2 + 1
    nz_nyq = Nz ÷ 2 + 1
    @test b.kx[1] === zero(T)
    @test b.ky[1] === zero(T)
    @test b.kz[1] === zero(T)
    @test isapprox(b.kx[nx_nyq], -T(π) * T(Nx) / Lx; rtol = 8 * eps(T))
    @test isapprox(b.ky[ny_nyq], -T(π) * T(Ny) / Ly; rtol = 8 * eps(T))
    @test isapprox(b.kz[nz_nyq], -T(π) * T(Nz) / Lz; rtol = 8 * eps(T))
    @test b.kx_d1[nx_nyq] === zero(T)
    @test b.ky_d1[ny_nyq] === zero(T)
    @test b.kz_d1[nz_nyq] === zero(T)
    for i in 1:Nx
        i == nx_nyq || @test b.kx_d1[i] === b.kx[i]
    end
    for j in 1:Ny
        j == ny_nyq || @test b.ky_d1[j] === b.ky[j]
    end
    for l in 1:Nz
        l == nz_nyq || @test b.kz_d1[l] === b.kz[l]
    end

    # Velocities, kinetic energies, k2, G_hat, k2_d1
    @test b.vx == b.hbar .* b.kx
    @test b.vy == b.hbar .* b.ky
    @test b.vz == b.hbar .* b.kz
    @test isapprox(b.Tx, T(0.5) .* (b.vx .^ 2); rtol = 8 * eps(T))
    @test isapprox(b.Ty, T(0.5) .* (b.vy .^ 2); rtol = 8 * eps(T))
    @test isapprox(b.Tz, T(0.5) .* (b.vz .^ 2); rtol = 8 * eps(T))
    @test size(b.k2) == (Nx, Ny, Nz)
    @test size(b.G_hat) == (Nx, Ny, Nz)
    @test size(b.k2_d1) == (Nx, Ny, Nz)
    @test b.k2[1, 1, 1] === zero(T)
    @test b.G_hat[1, 1, 1] === zero(T)
    @test b.k2_d1[1, 1, 1] === zero(T)
    @test b.k2_d1[nx_nyq, ny_nyq, nz_nyq] === zero(T)
    for l in 1:Nz, j in 1:Ny, i in 1:Nx
        k2_ijl = b.kx[i]^2 + b.ky[j]^2 + b.kz[l]^2
        k2d_ijl = b.kx_d1[i]^2 + b.ky_d1[j]^2 + b.kz_d1[l]^2
        @test isapprox(b.k2[i, j, l], k2_ijl; rtol = 8 * eps(T))
        @test isapprox(b.k2_d1[i, j, l], k2d_ijl; rtol = 8 * eps(T))
        # The mean and every mode with a Nyquist index have no potential
        if (i == 1 && j == 1 && l == 1) || i == nx_nyq || j == ny_nyq || l == nz_nyq
            @test b.G_hat[i, j, l] === zero(T)
        else
            @test isapprox(b.G_hat[i, j, l], inv(k2_ijl); rtol = 8 * eps(T))
        end
    end

    # Smallest valid grid 2 x 2 x 2
    b2 = CoadjointFourierBasis3D(T(2.0), T(3.0), T(5.0), 2, 2, 2; hbar)
    @test size(b2) == (2, 2, 2)
    @test size(b2, 1) == 2 && size(b2, 2) == 2 && size(b2, 3) == 2 && size(b2, 4) == 1
    @test length(b2) == 8
    @test b2.kx_d1 == zeros(T, 2)
    @test b2.ky_d1 == zeros(T, 2)
    @test b2.kz_d1 == zeros(T, 2)
    @test b2.k2_d1 == zeros(T, 2, 2, 2)

    # Large-scale domain and hbar where dV, hv, and spectral operators stay finite in T
    L_hv = T === Float32 ? T(1.0f11) : T(1.0e100)
    hbar_hv = T === Float32 ? T(1.0f20) : T(1.0e200)
    b_hv = CoadjointFourierBasis3D(
        (zero(T), L_hv), (zero(T), L_hv), (zero(T), L_hv), 4, 4, 4; hbar = hbar_hv)
    @test isfinite(b_hv.hvx) && isfinite(b_hv.hvy) && isfinite(b_hv.hvz) &&
          isfinite(b_hv.dV)
    hv_ref = T((2 * big(π)) * (big(hbar_hv) / big(L_hv)))
    @test isapprox(b_hv.hvx, hv_ref; rtol = 8 * eps(T))
    @test isapprox(b_hv.hvy, hv_ref; rtol = 8 * eps(T))
    @test isapprox(b_hv.hvz, hv_ref; rtol = 8 * eps(T))
end

@testset "CoadjointFourierBasis3D type promotion" begin
    # Integer inputs promote to Float64
    bi1 = CoadjointFourierBasis3D((0, 4), (0, 6), (0, 8), 4, 6, 4; hbar = 1)
    @test eltype(bi1) === Float64
    bi2 = CoadjointFourierBasis3D(4, 6, 8, 4, 6, 4; hbar = 1)
    @test eltype(bi2) === Float64
    # Mixed Float32 / Float64 promotes to Float64
    bm = CoadjointFourierBasis3D(
        (0.0f0, 4.0f0), (0.0f0, 6.0f0), (0.0, 8.0), 4, 6, 4; hbar = 1.0f0)
    @test eltype(bm) === Float64
    # Int32 sizes work
    b32 = CoadjointFourierBasis3D(
        4.0f0, 6.0f0, 8.0f0, Int32(4), Int32(6), Int32(4); hbar = 1.0f0)
    @test eltype(b32) === Float32
    @test b32.Nx === 4 && b32.Ny === 6 && b32.Nz === 4
end

@testset "CoadjointFourierBasis3D validation guards, $T" for T in (Float64, Float32)
    dom = (zero(T), T(4.0))
    hbar = one(T)

    # Unsupported precision
    @test_throws r"^ArgumentError: CoadjointFourierBasis3D" CoadjointFourierBasis3D(
        (Float16(0), Float16(4)), (Float16(0), Float16(4)), (Float16(0), Float16(4)),
        4, 4, 4; hbar = Float16(1))
    @test_throws r"^ArgumentError: CoadjointFourierBasis3D" CoadjointFourierBasis3D(
        Float16(4), Float16(4), Float16(4), 4, 4, 4; hbar = Float16(1))
    @test_throws r"^ArgumentError: CoadjointFourierBasis3D" CoadjointFourierBasis3D(
        (BigFloat(0), BigFloat(4)), (BigFloat(0), BigFloat(4)), (BigFloat(0), BigFloat(4)),
        4, 4, 4; hbar = BigFloat(1))
    @test_throws r"^TypeError: in CoadjointFourierBasis3D, in T" CoadjointFourierBasis3D{Float16}
    @test_throws r"^TypeError: in CoadjointFourierBasis3D, in T" CoadjointFourierBasis3D{BigFloat}

    # Odd, < 2, > typemax(Int), and Bool Nx / Ny / Nz
    for bad_n in (-2, 0, 1, 3, 5, true, false,
        UInt128(typemax(Int)) + UInt128(1), BigInt(typemax(Int)) + BigInt(2))
        @test_throws r"^ArgumentError: CoadjointFourierBasis3D" CoadjointFourierBasis3D(
            dom, dom, dom, bad_n, 4, 4; hbar)
        @test_throws r"^ArgumentError: CoadjointFourierBasis3D" CoadjointFourierBasis3D(
            dom, dom, dom, 4, bad_n, 4; hbar)
        @test_throws r"^ArgumentError: CoadjointFourierBasis3D" CoadjointFourierBasis3D(
            dom, dom, dom, 4, 4, bad_n; hbar)
    end

    # Bool domain endpoints and Bool Lx / Ly / Lz
    for bad_bdom in ((false, true), (zero(T), true), (false, T(4.0)))
        @test_throws r"^ArgumentError: CoadjointFourierBasis3D" CoadjointFourierBasis3D(
            bad_bdom, dom, dom, 4, 4, 4; hbar)
        @test_throws r"^ArgumentError: CoadjointFourierBasis3D" CoadjointFourierBasis3D(
            dom, bad_bdom, dom, 4, 4, 4; hbar)
        @test_throws r"^ArgumentError: CoadjointFourierBasis3D" CoadjointFourierBasis3D(
            dom, dom, bad_bdom, 4, 4, 4; hbar)
        @test_throws r"^ArgumentError: CoadjointFourierBasis3D" CoadjointFourierBasis3D{T}(
            bad_bdom, dom, dom, 4, 4, 4; hbar)
        @test_throws r"^ArgumentError: CoadjointFourierBasis3D" CoadjointFourierBasis3D{T}(
            dom, bad_bdom, dom, 4, 4, 4; hbar)
        @test_throws r"^ArgumentError: CoadjointFourierBasis3D" CoadjointFourierBasis3D{T}(
            dom, dom, bad_bdom, 4, 4, 4; hbar)
    end
    @test_throws r"^ArgumentError: CoadjointFourierBasis3D" CoadjointFourierBasis3D(
        true, T(4.0), T(4.0), 4, 4, 4; hbar)
    @test_throws r"^ArgumentError: CoadjointFourierBasis3D" CoadjointFourierBasis3D(
        T(4.0), true, T(4.0), 4, 4, 4; hbar)
    @test_throws r"^ArgumentError: CoadjointFourierBasis3D" CoadjointFourierBasis3D(
        T(4.0), T(4.0), true, 4, 4, 4; hbar)

    # Reversed, zero-width, and non-finite domains
    for bad_dom in (
        (T(2.0), T(2.0)), (T(3.0), T(1.0)), (T(NaN), T(1.0)), (T(0.0), T(Inf)),
        (-T(Inf), T(1.0)), (-floatmax(T), floatmax(T)))
        @test_throws r"^ArgumentError: CoadjointFourierBasis3D" CoadjointFourierBasis3D(
            bad_dom, dom, dom, 4, 4, 4; hbar)
        @test_throws r"^ArgumentError: CoadjointFourierBasis3D" CoadjointFourierBasis3D(
            dom, bad_dom, dom, 4, 4, 4; hbar)
        @test_throws r"^ArgumentError: CoadjointFourierBasis3D" CoadjointFourierBasis3D(
            dom, dom, bad_dom, 4, 4, 4; hbar)
    end

    # Int-overflowing grid sizes and huge non-overflowing counts rejected in O(1)
    for (nx_ov, ny_ov, nz_ov) in (
        (typemax(Int) - 1, 2, 2), (2^32, 2^32, 2), (2^32, 2, 2^32))
        @test_throws r"^ArgumentError: CoadjointFourierBasis3D: grid size .* overflows Int" CoadjointFourierBasis3D(
            dom, dom, dom, nx_ov, ny_ov, nz_ov; hbar)
    end
    @test_throws r"^ArgumentError: CoadjointFourierBasis3D: x grid nodes collapse" CoadjointFourierBasis3D(
        dom, dom, dom, 2^60, 2, 2; hbar)
    @test_throws r"^ArgumentError: CoadjointFourierBasis3D: y grid nodes collapse" CoadjointFourierBasis3D(
        dom, dom, dom, 2, 2^60, 2; hbar)
    @test_throws r"^ArgumentError: CoadjointFourierBasis3D: z grid nodes collapse" CoadjointFourierBasis3D(
        dom, dom, dom, 2, 2, 2^60; hbar)

    # Node collapse in T (including last node rounding onto right endpoint b)
    big_shift = T === Float32 ? T(1.0e7) : T(1.0e15)
    collapse_dom = (big_shift, big_shift + one(T))
    @test_throws r"^ArgumentError: CoadjointFourierBasis3D: x grid nodes collapse" CoadjointFourierBasis3D(
        collapse_dom, dom, dom, 1024, 4, 4; hbar)
    @test_throws r"^ArgumentError: CoadjointFourierBasis3D: y grid nodes collapse" CoadjointFourierBasis3D(
        dom, collapse_dom, dom, 4, 1024, 4; hbar)
    @test_throws r"^ArgumentError: CoadjointFourierBasis3D: z grid nodes collapse" CoadjointFourierBasis3D(
        dom, dom, collapse_dom, 4, 4, 1024; hbar)
    edge_dom = (prevfloat(one(T)), one(T))
    @test_throws r"^ArgumentError: CoadjointFourierBasis3D: x grid nodes collapse" CoadjointFourierBasis3D(
        edge_dom, dom, dom, 2, 4, 4; hbar)
    @test_throws r"^ArgumentError: CoadjointFourierBasis3D: y grid nodes collapse" CoadjointFourierBasis3D(
        dom, edge_dom, dom, 4, 2, 4; hbar)
    @test_throws r"^ArgumentError: CoadjointFourierBasis3D: z grid nodes collapse" CoadjointFourierBasis3D(
        dom, dom, edge_dom, 4, 4, 2; hbar)

    # Materially nonuniform grids
    nonunif_a = T === Float32 ? T(16777216.0f0) : ldexp(one(T), 53)
    nonunif_dom = (nonunif_a, nonunif_a + T(10.0))
    @test_throws r"^ArgumentError: CoadjointFourierBasis3D: x grid is materially nonuniform" CoadjointFourierBasis3D(
        nonunif_dom, dom, dom, 4, 4, 4; hbar)
    @test_throws r"^ArgumentError: CoadjointFourierBasis3D: y grid is materially nonuniform" CoadjointFourierBasis3D(
        dom, nonunif_dom, dom, 4, 4, 4; hbar)
    @test_throws r"^ArgumentError: CoadjointFourierBasis3D: z grid is materially nonuniform" CoadjointFourierBasis3D(
        dom, dom, nonunif_dom, 4, 4, 4; hbar)
    if T === Float32
        wrap_only_dom = (zero(T), T(4π))
        @test_throws r"^ArgumentError: CoadjointFourierBasis3D: z grid is materially nonuniform" CoadjointFourierBasis3D(
            dom, dom, wrap_only_dom, 2, 2, 4550; hbar)
    end

    # Invalid hbar (non-positive, non-finite, subnormal, Bool)
    for bad_h in (zero(T), -zero(T), -one(T), T(NaN), T(Inf), -T(Inf), true, false)
        @test_throws r"^ArgumentError: CoadjointFourierBasis3D: hbar" CoadjointFourierBasis3D(
            dom, dom, dom, 4, 4, 4; hbar = bad_h)
    end
    @test_throws r"^ArgumentError: CoadjointFourierBasis3D: hbar must be ≥ floatmin" CoadjointFourierBasis3D(
        one(T), one(T), one(T), 4, 4, 4; hbar = prevfloat(floatmin(T)))
    @test_throws r"^ArgumentError: CoadjointFourierBasis3D: hbar must be ≥ floatmin" CoadjointFourierBasis3D(
        dom, dom, dom, 4, 4, 4; hbar = nextfloat(zero(T)))

    # Extreme scales overflowing dV or spectral operators (k2, G_hat)
    tiny_L = T === Float32 ? T(1.0f-25) : T(1.0e-180)
    @test_throws r"^ArgumentError: CoadjointFourierBasis3D" CoadjointFourierBasis3D(
        tiny_L, T(4.0), T(4.0), 4, 4, 4; hbar = one(T))
    huge_L = T === Float32 ? T(1.0f25) : T(1.0e180)
    @test_throws r"^ArgumentError: CoadjointFourierBasis3D" CoadjointFourierBasis3D(
        huge_L, huge_L, huge_L, 4, 4, 4; hbar = one(T))
    dV_ov_L = T === Float32 ? T(1.0f14) : T(1.0e110)
    @test_throws r"^ArgumentError: CoadjointFourierBasis3D: cell volume dV" CoadjointFourierBasis3D(
        dV_ov_L, dV_ov_L, dV_ov_L, 4, 4, 4; hbar = T === Float32 ? T(1.0f14) : T(1.0e110))
end

@testset "CoadjointOrbitDistribution3D construction, analytic invariants, 3D3V Casimirs, and copying, $T" for T in (
    Float64, Float32)
    Lx = T(4π)
    Ly = T(3π)
    Lz = T(2.5π)
    Nx, Ny, Nz = 8, 6, 4
    hbar = T(1.2)
    basis = CoadjointFourierBasis3D(
        (zero(T), Lx), (zero(T), Ly), (zero(T), Lz), Nx, Ny, Nz; hbar)

    # Separable 3D3V drifted cosine/sine modulated Maxwellian with non-default q
    q_custom = -T(1.75)
    vx_d, vy_d, vz_d = T(0.4), -T(0.3), T(0.25)
    fx = _separable_axis_fn(T, Lx; alpha = T(0.25), v_drift = vx_d)
    fy = _separable_axis_fn(T, Ly; alpha = T(0.2), v_drift = vy_d, use_sin = true)
    fz = _separable_axis_fn(T, Lz; alpha = T(0.15), v_drift = vz_d)
    d = CoadjointOrbitDistribution3D(
        basis, fx, fy, fz; q = q_custom, rmax = 12, rtol = T(1e-10))

    @test d isa CoadjointOrbitDistribution3D{T}
    @test !(d isa VlasovMethods.DistributionFunction)
    @test eltype(d) === T
    @test eltype(typeof(d)) === T
    @test d.q === q_custom
    @test size(d) == (Nx, Ny, Nz, size(d.U, 4))
    @test size(d, 1) == Nx
    @test size(d, 2) == Ny
    @test size(d, 3) == Nz
    @test size(d, 4) == length(d.Λ)
    @test size(d, 5) == 1
    @test 1 <= size(d, 4) <= 12

    # Default q is -one(T)
    d_def = CoadjointOrbitDistribution3D(basis, fx, fy, fz; rmax = 12, rtol = T(1e-10))
    @test d_def.q === -one(T)

    # Exact invariants and element types
    invs = coadjoint_invariants(d)
    expected_keys = (
        :mass, :energy_kinetic, :energy_potential, :energy,
        :momentum_x, :momentum_y, :momentum_z,
        :purity_casimir, :cubic_casimir, :max_orthonormality_error)
    @test keys(invs) == expected_keys
    for val in values(invs)
        @test typeof(val) === T
        @test isfinite(val)
    end
    @test invs.energy === invs.energy_kinetic + invs.energy_potential
    @test invs.max_orthonormality_error < (T === Float64 ? 1e-12 : 5e-5)
    @test invs.energy_potential > zero(T)

    # Exact discrete mass matches product of 1D discrete quadratures
    mx_disc = basis.hx * basis.hvx *
              sum(max(fx(x, vx), zero(T)) for x in basis.x, vx in basis.vx)
    my_disc = basis.hy * basis.hvy *
              sum(max(fy(y, vy), zero(T)) for y in basis.y, vy in basis.vy)
    mz_disc = basis.hz * basis.hvz *
              sum(max(fz(z, vz), zero(T)) for z in basis.z, vz in basis.vz)
    @test isapprox(invs.mass, mx_disc * my_disc * mz_disc;
        rtol = (T === Float64 ? 1e-12 : 1e-4))

    # Potential energy scales as q^2
    invs_def = coadjoint_invariants(d_def)
    @test isapprox(invs.energy_potential / invs_def.energy_potential, q_custom^2;
        rtol = (T === Float64 ? 1e-12 : 1e-4))

    # Direct cubic & purity Casimir checks against explicit matrix trace
    U_mat = reshape(d.U, Nx * Ny * Nz, size(d, 4))
    G_ov = adjoint(U_mat) * U_mat
    A_op = G_ov * Diagonal(d.Λ)
    purity_ref = real(tr(A_op * A_op)) / (T(16) * T(π)^3 * hbar^3)
    cubic_ref = real(tr(A_op * A_op * A_op)) / (T(192) * T(π)^6 * hbar^6)
    @test isapprox(invs.purity_casimir, purity_ref; rtol = (T === Float64 ? 1e-12 : 1e-4))
    @test isapprox(invs.cubic_casimir, cubic_ref; rtol = (T === Float64 ? 1e-12 : 1e-4))

    # Non-orthonormal complex orbitals with distinct weights separate Tr(A^3) from Tr(A^2 * A^T)
    U_no = zeros(Complex{T}, Nx, Ny, Nz, 2)
    U_no[1, 1, 1, 1] = one(Complex{T})
    U_no[1, 1, 1, 2] = Complex{T}(T(0.3), T(0.4))
    U_no[2, 1, 1, 2] = Complex{T}(T(0.8), -T(0.2))
    Λ_no = T[T(2.0), T(0.5)]
    d_no = CoadjointOrbitDistribution3D(basis, U_no, Λ_no; q = q_custom)
    invs_no = coadjoint_invariants(d_no)
    U_no_mat = reshape(U_no, Nx * Ny * Nz, 2)
    G_no = adjoint(U_no_mat) * U_no_mat
    A_no = G_no * Diagonal(Λ_no)
    @test typeof(invs_no.purity_casimir) === T
    @test typeof(invs_no.cubic_casimir) === T
    @test isapprox(invs_no.purity_casimir,
        real(tr(A_no * A_no)) / (T(16) * T(π)^3 * hbar^3);
        rtol = (T === Float64 ? 1e-12 : 1e-5))
    @test isapprox(invs_no.cubic_casimir,
        real(tr(A_no * A_no * A_no)) / (T(192) * T(π)^6 * hbar^6);
        rtol = (T === Float64 ? 1e-12 : 1e-5))

    # Mean-subtracted potential energy avoids uniform-background cancellation on a tiny dipole
    b_bg = CoadjointFourierBasis3D(T(4), T(4), T(4), 8, 8, 4; hbar = one(T))
    δ_bg = T === Float64 ? ldexp(one(T), -42) : ldexp(one(T), -16)
    inv_s_bg = inv(T(16))
    U_bg = fill(Complex{T}(inv_s_bg), 8, 8, 4, 1)
    U_bg[1, 1, 1, 1] = Complex{T}((one(T) + δ_bg) * inv_s_bg)
    U_bg[2, 3, 2, 1] = Complex{T}((one(T) - δ_bg) * inv_s_bg)
    d_bg = CoadjointOrbitDistribution3D(b_bg, U_bg, T[T(64)]; q = -T(1.5))
    invs_bg = coadjoint_invariants(d_bg)
    Δ_bg = Float64(T(2) * δ_bg)
    ep_bg_ref = zero(Float64)
    for ml in 1:4, mj in 1:8, mi in 1:8
        θ_bg = 2π * ((mi - 1) / 8 + 2 * (mj - 1) / 8 + (ml - 1) / 4)
        ep_bg_ref += Float64(b_bg.G_hat[mi, mj, ml]) * 2.0 * Δ_bg^2 * (1.0 - cos(θ_bg))
    end
    ep_bg_ref *= 0.5 * (-1.5)^2 * Float64(b_bg.dV) / 256
    @test typeof(invs_bg.energy_potential) === T
    @test isapprox(invs_bg.energy_potential, T(ep_bg_ref);
        rtol = (T === Float64 ? 1e-12 : 1e-5))

    # Analytic 3D single-mode potential energy: E_pot = q^2 * A^2 * V / (4 * k^2)
    V_tot = Lx * Ly * Lz
    n0 = T(1.5)
    amp = T(0.35)
    kx1, ky1, kz1 = basis.kx[2], basis.ky[2], basis.kz[2]
    k2_mode = kx1^2 + ky1^2 + kz1^2
    mass_mode = n0 * V_tot
    U_mode = Array{Complex{T}, 4}(undef, Nx, Ny, Nz, 1)
    for l in 1:Nz, j in 1:Ny, i in 1:Nx
        n_ijl = n0 + amp * cos(kx1 * basis.x[i] + ky1 * basis.y[j] + kz1 * basis.z[l])
        U_mode[i, j, l, 1] = Complex{T}(sqrt(basis.dV * n_ijl / mass_mode), zero(T))
    end
    d_mode = CoadjointOrbitDistribution3D(basis, U_mode, T[mass_mode]; q = q_custom)
    invs_mode = coadjoint_invariants(d_mode)
    epot_exact = (q_custom^2 * amp^2 * V_tot) / (T(4) * k2_mode)
    @test isapprox(invs_mode.energy_potential, epot_exact;
        rtol = (T === Float64 ? 1e-12 : 1e-4))
    @test invs_mode.max_orthonormality_error < (T === Float64 ? 1e-12 : 5e-5)

    # Analytic 3D plane-wave kinetic energy and momenta (verifies Tz[l] contribution)
    # Pure z-mode plane wave (ix=1, iy=1, iz=2) has Tx=0, Ty=0, Tz>0
    inv_sqrt_N = inv(sqrt(T(Nx * Ny * Nz)))
    U_pz = Array{Complex{T}, 4}(undef, Nx, Ny, Nz, 1)
    for l in 1:Nz, j in 1:Ny, i in 1:Nx
        U_pz[i, j, l, 1] = inv_sqrt_N * cis(basis.kz[2] * basis.z[l])
    end
    lam_p = T(2.75)
    d_pz = CoadjointOrbitDistribution3D(basis, U_pz, T[lam_p]; q = q_custom)
    invs_pz = coadjoint_invariants(d_pz)
    @test isapprox(invs_pz.energy_kinetic, lam_p * basis.Tz[2];
        rtol = (T === Float64 ? 1e-12 : 1e-4))
    @test abs(invs_pz.momentum_x) < (T === Float64 ? 1e-12 : 1e-4)
    @test abs(invs_pz.momentum_y) < (T === Float64 ? 1e-12 : 1e-4)
    @test isapprox(invs_pz.momentum_z, lam_p * basis.vz[2];
        rtol = (T === Float64 ? 1e-12 : 1e-4))
    @test abs(invs_pz.energy_potential) < (T === Float64 ? 1e-12 : 1e-5)

    # Full 3D plane wave (ix=2, iy=3, iz=2) tests all three Tx, Ty, Tz and vx, vy, vz
    U_pw = Array{Complex{T}, 4}(undef, Nx, Ny, Nz, 1)
    for l in 1:Nz, j in 1:Ny, i in 1:Nx
        U_pw[i, j, l, 1] = inv_sqrt_N *
                           cis(basis.kx[2] * basis.x[i] + basis.ky[3] * basis.y[j] +
                               basis.kz[2] * basis.z[l])
    end
    d_pw = CoadjointOrbitDistribution3D(basis, U_pw, T[lam_p]; q = q_custom)
    invs_pw = coadjoint_invariants(d_pw)
    @test isapprox(invs_pw.energy_kinetic,
        lam_p * (basis.Tx[2] + basis.Ty[3] + basis.Tz[2]);
        rtol = (T === Float64 ? 1e-12 : 1e-4))
    @test isapprox(invs_pw.momentum_x, lam_p * basis.vx[2];
        rtol = (T === Float64 ? 1e-12 : 1e-4))
    @test isapprox(invs_pw.momentum_y, lam_p * basis.vy[3];
        rtol = (T === Float64 ? 1e-12 : 1e-4))
    @test isapprox(invs_pw.momentum_z, lam_p * basis.vz[2];
        rtol = (T === Float64 ? 1e-12 : 1e-4))

    # Continuum 3D3V Maxwellian purity and cubic Casimir normalisations
    # 8×8×8 separable grid with hbar = 1.8 gives v_max = 3.6, fast (~0.05 s) and < 5e-3 for C2
    L_c = T(4π)
    b_c = CoadjointFourierBasis3D(
        (zero(T), L_c), (zero(T), L_c), (zero(T), L_c), 8, 8, 8; hbar = T(1.8))
    alpha_c = T(0.2)
    fx_c = _separable_axis_fn(T, L_c; alpha = alpha_c)
    fy_c = _separable_axis_fn(T, L_c; alpha = zero(T))
    fz_c = _separable_axis_fn(T, L_c; alpha = zero(T))
    d_c = CoadjointOrbitDistribution3D(b_c, fx_c, fy_c, fz_c; rtol = T(1e-4))
    invs_c = coadjoint_invariants(d_c)
    exact_c2 = (L_c^3 * (one(T) + T(0.5) * alpha_c^2)) / (T(16) * T(π) * sqrt(T(π)))
    exact_c3 = (L_c^3 * (one(T) + T(1.5) * alpha_c^2)) / (T(72) * sqrt(T(3)) * T(π)^3)
    @test isapprox(invs_c.purity_casimir, exact_c2; rtol = (T === Float64 ? 5e-3 : 1e-2))
    @test isapprox(invs_c.cubic_casimir, exact_c3; rtol = (T === Float64 ? 2e-2 : 3e-2))
    @test invs_c.max_orthonormality_error < (T === Float64 ? 1e-12 : 5e-5)

    # rescale_mass = true vs false when truncated
    d_full = CoadjointOrbitDistribution3D(
        basis, fx, fy, fz; rtol = zero(T), rescale_mass = false)
    d_tr_rescaled = CoadjointOrbitDistribution3D(
        basis, fx, fy, fz; rmax = 3, rtol = zero(T), rescale_mass = true)
    d_tr_unscaled = CoadjointOrbitDistribution3D(
        basis, fx, fy, fz; rmax = 3, rtol = zero(T), rescale_mass = false)
    @test size(d_tr_rescaled, 4) == 3
    @test isapprox(sum(d_tr_rescaled.Λ), sum(d_full.Λ);
        rtol = (T === Float64 ? 1e-12 : 1e-4))
    @test sum(d_tr_unscaled.Λ) < sum(d_full.Λ)

    # rtol > 1 keeps rank 1
    d_rtol_hi = CoadjointOrbitDistribution3D(basis, fx, fy, fz; rtol = T(2.0))
    @test d_rtol_hi isa CoadjointOrbitDistribution3D{T}
    @test size(d_rtol_hi, 4) == 1
    @test d_rtol_hi.Λ[1] > zero(T)

    # Negative values in fx, fy, and fz are clipped to zero independently per axis
    fx_signed = (x, vx) -> fx(x, vx) - T(0.05)
    fx_clipped = (x, vx) -> max(fx_signed(x, vx), zero(T))
    d_signed_x = CoadjointOrbitDistribution3D(basis, fx_signed, fy, fz; rmax = 6)
    d_clipped_x = CoadjointOrbitDistribution3D(basis, fx_clipped, fy, fz; rmax = 6)
    @test all(>=(zero(T)), d_signed_x.Λ)
    @test isapprox(d_signed_x.Λ, d_clipped_x.Λ; rtol = (T === Float64 ? 1e-12 : 1e-4))

    fy_signed = (y, vy) -> fy(y, vy) - T(0.05)
    fy_clipped = (y, vy) -> max(fy_signed(y, vy), zero(T))
    d_signed_y = CoadjointOrbitDistribution3D(basis, fx, fy_signed, fz; rmax = 6)
    d_clipped_y = CoadjointOrbitDistribution3D(basis, fx, fy_clipped, fz; rmax = 6)
    @test all(>=(zero(T)), d_signed_y.Λ)
    @test isapprox(d_signed_y.Λ, d_clipped_y.Λ; rtol = (T === Float64 ? 1e-12 : 1e-4))

    fz_signed = (z, vz) -> fz(z, vz) - T(0.05)
    fz_clipped = (z, vz) -> max(fz_signed(z, vz), zero(T))
    d_signed_z = CoadjointOrbitDistribution3D(basis, fx, fy, fz_signed; rmax = 6)
    d_clipped_z = CoadjointOrbitDistribution3D(basis, fx, fy, fz_clipped; rmax = 6)
    @test all(>=(zero(T)), d_signed_z.Λ)
    @test isapprox(d_signed_z.Λ, d_clipped_z.Λ; rtol = (T === Float64 ? 1e-12 : 1e-4))

    # Post-construction mutation of direct inputs preserves stored arrays
    U_in = copy(d.U)
    Λ_in = copy(d.Λ)
    U_snap = copy(U_in)
    Λ_snap = copy(Λ_in)
    d_dir = CoadjointOrbitDistribution3D(basis, U_in, Λ_in; q = T(1.25))
    @test d_dir.q === T(1.25)
    @test d_dir.U !== U_in
    @test d_dir.Λ !== Λ_in
    U_in .= zero(Complex{T})
    Λ_in .= T(999.0)
    @test d_dir.U == U_snap
    @test d_dir.Λ == Λ_snap

    # Direct constructor neither checks nor normalises orthonormality
    U_dup = zeros(Complex{T}, Nx, Ny, Nz, 2)
    U_dup[1, 1, 1, 1] = one(Complex{T})
    U_dup[1, 1, 1, 2] = one(Complex{T})
    d_dup = CoadjointOrbitDistribution3D(basis, U_dup, T[one(T), one(T)])
    @test d_dup.U == U_dup
    @test coadjoint_invariants(d_dup).max_orthonormality_error === one(T)

    # Shifted grid preserves index-based DFT convention
    shift_x, shift_y, shift_z = T(100.0), T(-50.0), T(75.0)
    b_tr = CoadjointFourierBasis3D(
        (shift_x, shift_x + Lx), (shift_y, shift_y + Ly), (shift_z, shift_z + Lz),
        Nx, Ny, Nz; hbar)
    vz_nyq = b_tr.vz[Nz ÷ 2 + 1]
    d_nyq = CoadjointOrbitDistribution3D(b_tr,
        (x, vx) -> vx == zero(T) ? one(T) : zero(T),
        (y, vy) -> vy == zero(T) ? one(T) : zero(T),
        (z, vz) -> vz == vz_nyq ? one(T) : zero(T); rtol = T(1e-10))
    @test size(d_nyq, 4) == 1
    Uk_nyq = VlasovMethods.FFTW.fft(d_nyq.U, (1, 2, 3))
    @test abs(Uk_nyq[1, 1, 1, 1]) <= 8 * eps(T) * sqrt(T(Nx * Ny * Nz))
    @test isapprox(abs(Uk_nyq[1, 1, Nz ÷ 2 + 1, 1]), sqrt(T(Nx * Ny * Nz));
        rtol = 8 * eps(T))

    # Basis with finite Tx, Ty, Tz whose sum overflows T: coadjoint_invariants stays finite
    h_tt = T === Float32 ? T(1.2f19) : T(1.0e154)
    b_tt = CoadjointFourierBasis3D(
        (zero(T), T(4.0)), (zero(T), T(4.0)), (zero(T), T(4.0)), 2, 2, 2; hbar = h_tt)
    @test isinf(b_tt.Tx[2] + b_tt.Ty[2] + b_tt.Tz[2])
    U_tt = zeros(Complex{T}, 2, 2, 2, 1)
    U_tt[1, 1, 1, 1] = T(0.6)
    U_tt[2, 2, 2, 1] = T(0.8)
    d_tt0 = CoadjointOrbitDistribution3D(b_tt, U_tt, T[zero(T)])
    invs_tt0 = coadjoint_invariants(d_tt0)
    @test invs_tt0.energy_kinetic === zero(T)
    @test isfinite(invs_tt0.energy)
    Λ_tt = T[T(1e-10)]
    d_tt1 = CoadjointOrbitDistribution3D(b_tt, U_tt, Λ_tt)
    invs_tt1 = coadjoint_invariants(d_tt1)
    @test isfinite(invs_tt1.energy_kinetic)
    # 2×2×2 DFT of a real array is exact with ±1 signs: (1,1,1) -> 1.4, (2,2,2) -> -0.2, others -> ±1.4 or ±0.2
    Uk_tt = VlasovMethods.FFTW.fft(U_tt[:, :, :, 1])
    ek_ref_big = zero(BigFloat)
    for l in 1:2, j in 1:2, i in 1:2
        ek_ref_big += (big(Λ_tt[1]) / BigFloat(8)) *
                      abs2(Complex{BigFloat}(Uk_tt[i, j, l])) *
                      (big(b_tt.Tx[i]) + big(b_tt.Ty[j]) + big(b_tt.Tz[l]))
    end
    @test isapprox(invs_tt1.energy_kinetic, T(ek_ref_big);
        rtol = (T === Float64 ? 1e-12 : 1e-4))
end

@testset "CoadjointOrbitDistribution3D validation guards and zero distribution, $T" for T in (
    Float64, Float32)
    Lx, Ly, Lz = T(4.0), T(6.0), T(5.0)
    Nx, Ny, Nz = 4, 6, 4
    basis = CoadjointFourierBasis3D(Lx, Ly, Lz, Nx, Ny, Nz; hbar = one(T))
    U_ok = zeros(Complex{T}, Nx, Ny, Nz, 2)
    U_ok[1, 1, 1, 1] = one(Complex{T})
    U_ok[2, 1, 1, 2] = one(Complex{T})
    Λ_ok = T[one(T), T(0.5)]

    # Array shape mismatches -> DimensionMismatch
    @test_throws r"^DimensionMismatch: CoadjointOrbitDistribution3D: U has spatial size" CoadjointOrbitDistribution3D(
        basis, zeros(Complex{T}, Nx + 1, Ny, Nz, 2), Λ_ok)
    @test_throws r"^DimensionMismatch: CoadjointOrbitDistribution3D: U has spatial size" CoadjointOrbitDistribution3D(
        basis, zeros(Complex{T}, Nx, Ny + 1, Nz, 2), Λ_ok)
    @test_throws r"^DimensionMismatch: CoadjointOrbitDistribution3D: U has spatial size" CoadjointOrbitDistribution3D(
        basis, zeros(Complex{T}, Nx, Ny, Nz + 1, 2), Λ_ok)
    @test_throws r"^DimensionMismatch: CoadjointOrbitDistribution3D: Λ has length" CoadjointOrbitDistribution3D(
        basis, U_ok, T[one(T)])

    # Rank out of bounds -> ArgumentError
    @test_throws r"^ArgumentError: CoadjointOrbitDistribution3D" CoadjointOrbitDistribution3D(
        basis, zeros(Complex{T}, Nx, Ny, Nz, 0), T[])
    @test_throws r"^ArgumentError: CoadjointOrbitDistribution3D" CoadjointOrbitDistribution3D(
        basis, zeros(Complex{T}, Nx, Ny, Nz, Nx * Ny * Nz + 1), ones(T, Nx * Ny * Nz + 1))

    # Invalid q
    for bad_q in (zero(T), -zero(T), T(NaN), T(Inf), -T(Inf), true, false)
        @test_throws r"^ArgumentError: CoadjointOrbitDistribution3D" CoadjointOrbitDistribution3D(
            basis, U_ok, Λ_ok; q = bad_q)
    end

    # Negative, non-finite, or Bool arrays Λ and U (concrete and abstract eltypes)
    for bad_Λ in (T[-one(T), one(T)], T[T(NaN), one(T)], T[T(Inf), one(T)],
        T[-T(Inf), one(T)], Bool[true, false])
        @test_throws r"^ArgumentError: CoadjointOrbitDistribution3D" CoadjointOrbitDistribution3D(
            basis, U_ok, bad_Λ)
    end
    for bad_Λ_abs in (Real[true, one(T)], Real[one(T), false])
        @test_throws r"^ArgumentError: CoadjointOrbitDistribution3D: Λ entries must be real numbers, not Bool$" CoadjointOrbitDistribution3D(
            basis, U_ok, bad_Λ_abs)
    end
    @test_throws r"^ArgumentError: CoadjointOrbitDistribution3D: Λ entries must be real numbers, not Bool$" CoadjointOrbitDistribution3D(
        basis, zeros(Complex{T}, Nx, Ny, Nz, 1), Real[true])
    @test_throws r"^ArgumentError: CoadjointOrbitDistribution3D: U entries must be numeric, not Bool" CoadjointOrbitDistribution3D(
        basis, falses(Nx, Ny, Nz, 2), Λ_ok)
    @test_throws r"^ArgumentError: CoadjointOrbitDistribution3D: U entries must be numeric, not Bool" CoadjointOrbitDistribution3D(
        basis, fill(Complex(true, false), Nx, Ny, Nz, 2), Λ_ok)
    for bad_u_bool in (true, Complex(true, false))
        U_abs_bool = Array{Number}(U_ok)
        U_abs_bool[1, 1, 1, 1] = bad_u_bool
        @test_throws r"^ArgumentError: CoadjointOrbitDistribution3D: U entries must be numeric, not Bool$" CoadjointOrbitDistribution3D(
            basis, U_abs_bool, Λ_ok)
    end
    for bad_val in (Complex{T}(T(NaN), zero(T)), Complex{T}(T(Inf), zero(T)),
        Complex{T}(zero(T), -T(Inf)))
        U_bad = copy(U_ok)
        U_bad[1, 1, 1, 1] = bad_val
        @test_throws r"^ArgumentError: CoadjointOrbitDistribution3D" CoadjointOrbitDistribution3D(
            basis, U_bad, Λ_ok)
    end

    # 0-based OffsetArray rejected with ArgumentError
    U_off = OffsetArray(copy(U_ok), 0:(Nx - 1), 0:(Ny - 1), 0:(Nz - 1), 0:1)
    Λ_off = OffsetArray(copy(Λ_ok), 0:1)
    @test_throws r"^ArgumentError: offset arrays are not supported" CoadjointOrbitDistribution3D(
        basis, U_off, Λ_ok)
    @test_throws r"^ArgumentError: offset arrays are not supported" CoadjointOrbitDistribution3D(
        basis, U_ok, Λ_off)

    # Zero and everywhere-negative separable factors -> rank 1 with Λ == [0]
    ok_f(coord, vel) = one(T)
    zero_f(coord, vel) = zero(T)
    neg_f(coord, vel) = -one(T)
    for (fx_z, fy_z, fz_z) in (
        (zero_f, ok_f, ok_f), (ok_f, zero_f, ok_f), (ok_f, ok_f, zero_f),
        (neg_f, ok_f, ok_f), (ok_f, neg_f, ok_f), (ok_f, ok_f, neg_f))
        dz = CoadjointOrbitDistribution3D(basis, fx_z, fy_z, fz_z)
        @test size(dz) == (Nx, Ny, Nz, 1)
        @test dz.Λ == T[zero(T)]
        invs_z = coadjoint_invariants(dz)
        @test invs_z.mass === zero(T)
        @test invs_z.energy === zero(T)
        @test invs_z.purity_casimir === zero(T)
        @test invs_z.cubic_casimir === zero(T)
        @test invs_z.max_orthonormality_error === zero(T)
    end
    # Product underflow of three tiny positive factors -> rank 1 with Λ == [0]
    tiny_f = (coord, vel) -> (T === Float32 ? T(1.0f-16) : T(1.0e-115))
    dz_uf = CoadjointOrbitDistribution3D(basis, tiny_f, tiny_f, tiny_f)
    @test size(dz_uf) == (Nx, Ny, Nz, 1)
    @test dz_uf.Λ == T[zero(T)]

    # Separable constructor guards (non-finite / non-real return values, invalid kwargs)
    nan_f(coord, vel) = T(NaN)
    inf_f(coord, vel) = T(Inf)
    cbool_f(coord, vel) = Complex(true, false)
    creal_bool_f(coord, vel) = Complex{Real}(true, zero(T))
    complex_f(coord, vel) = Complex{T}(one(T), zero(T))
    for bad_f in (nan_f, inf_f)
        @test_throws r"^ArgumentError: CoadjointOrbitDistribution3D: fx returned non-finite" CoadjointOrbitDistribution3D(
            basis, bad_f, ok_f, ok_f)
        @test_throws r"^ArgumentError: CoadjointOrbitDistribution3D: fy returned non-finite" CoadjointOrbitDistribution3D(
            basis, ok_f, bad_f, ok_f)
        @test_throws r"^ArgumentError: CoadjointOrbitDistribution3D: fz returned non-finite" CoadjointOrbitDistribution3D(
            basis, ok_f, ok_f, bad_f)
    end
    for bad_f in (cbool_f, creal_bool_f, complex_f)
        @test_throws r"^ArgumentError: CoadjointOrbitDistribution3D: fx must return a real number" CoadjointOrbitDistribution3D(
            basis, bad_f, ok_f, ok_f)
        @test_throws r"^ArgumentError: CoadjointOrbitDistribution3D: fy must return a real number" CoadjointOrbitDistribution3D(
            basis, ok_f, bad_f, ok_f)
        @test_throws r"^ArgumentError: CoadjointOrbitDistribution3D: fz must return a real number" CoadjointOrbitDistribution3D(
            basis, ok_f, ok_f, bad_f)
    end
    for bad_rmax in (-1, 0, Nx * Ny * Nz + 1, true, false)
        @test_throws r"^ArgumentError: CoadjointOrbitDistribution3D" CoadjointOrbitDistribution3D(
            basis, ok_f, ok_f, ok_f; rmax = bad_rmax)
    end
    for bad_rtol in (-T(1e-6), T(NaN), T(Inf), -T(Inf), true, false)
        @test_throws r"^ArgumentError: CoadjointOrbitDistribution3D" CoadjointOrbitDistribution3D(
            basis, ok_f, ok_f, ok_f; rtol = bad_rtol)
    end
    @test_throws r"^ArgumentError: CoadjointOrbitDistribution3D" CoadjointOrbitDistribution3D(
        basis, ok_f, ok_f, ok_f; q = zero(T))

    # The array fields are const: rebinding throws, in-place writes work
    d_mut = CoadjointOrbitDistribution3D(basis, U_ok, Λ_ok)
    @test_throws r"^setfield!: const field \.U of type" (d_mut.U = copy(d_mut.U))
    @test_throws r"^setfield!: const field \.Λ of type" (d_mut.Λ = copy(d_mut.Λ))
    d_mut.U .= d_mut.U
    d_mut.Λ .= d_mut.Λ
    @test d_mut.U == U_ok && d_mut.Λ == Λ_ok

    # A resized d.Λ throws DimensionMismatch in coadjoint_invariants
    resize!(d_mut.Λ, 1)
    @test_throws r"^DimensionMismatch: coadjoint_invariants: d\.Λ has length" coadjoint_invariants(d_mut)
end

@testset "CoadjointWorkspace 3D and step-time validation guards, $T" for T in (Float64, Float32)
    other_T = T === Float64 ? Float32 : Float64
    Lx, Ly, Lz = T(4π), T(3π), T(2.5π)
    Nx, Ny, Nz = 6, 4, 4
    hbar = one(T)
    q = -T(1.5)
    basis = CoadjointFourierBasis3D(
        (zero(T), Lx), (zero(T), Ly), (zero(T), Lz), Nx, Ny, Nz; hbar)
    fx = _separable_axis_fn(T, Lx; alpha = T(0.2))
    fy = _separable_axis_fn(T, Ly; alpha = T(0.15))
    fz = _separable_axis_fn(T, Lz; alpha = T(0.1))
    d = CoadjointOrbitDistribution3D(basis, fx, fy, fz; q, rmax = 4)
    R = size(d, 4)

    ws = CoadjointWorkspace(d)
    @test ws isa CoadjointWorkspace{T, CoadjointFourierBasis3D{T}}
    @test isconcretetype(typeof(ws))
    @test all(f -> isconcretetype(fieldtype(typeof(ws), f)), fieldnames(typeof(ws)))
    @test all(f -> isconcretetype(fieldtype(typeof(ws.data), f)), fieldnames(typeof(ws.data)))
    @test ws.basis === basis
    @test ws.rank === R
    @test ws.data.q === q

    # Bounded basis parameter: 3-arg data constructor refuses non-2D/3D bases
    @test_throws r"^MethodError: no method matching (?:VlasovMethods\.)?CoadjointWorkspace\(" CoadjointWorkspace(
        [1.0, 2.0], 5, nothing)
    @test_throws r"^MethodError: no method matching (?:VlasovMethods\.)?CoadjointWorkspace\(" CoadjointWorkspace(
        CoadjointFourierBasis((zero(T), Lx), Nx; hbar), R, nothing)

    # Direct 3D workspace constructor guards
    for bad_r in (-1, 0, Nx * Ny * Nz + 1, true, false)
        @test_throws r"^ArgumentError: CoadjointWorkspace" CoadjointWorkspace(basis, bad_r)
    end
    for bad_q in (zero(T), T(NaN), T(Inf), true, false)
        @test_throws r"^ArgumentError: CoadjointWorkspace" CoadjointWorkspace(
            basis, 2; q = bad_q)
    end

    method = CoadjointSplitting(2)
    U_before = copy(d.U)

    # Cross-dimension and incompatible-data workspace rejection
    fb1 = CoadjointFourierBasis((zero(T), Lx), Nx; hbar)
    sb1 = CoadjointSplineBasis((zero(T), Lx), Nx, 3; hbar)
    fb2 = CoadjointFourierBasis2D((zero(T), Lx), (zero(T), Ly), Nx, Ny; hbar)
    ws_1d_f = CoadjointWorkspace(fb1, R)
    ws_2d = CoadjointWorkspace(fb2, R; q)
    for ws_bad in (ws_1d_f, ws_2d)
        @test_throws r"^ArgumentError: coadjoint_step!: workspace basis kind" coadjoint_step!(
            d, method, ws_bad, T(0.1))
        @test d.U == U_before
    end
    ws_nothing = CoadjointWorkspace(basis, R, nothing)
    @test_throws r"^ArgumentError: coadjoint_step!: workspace data type" coadjoint_step!(
        d, method, ws_nothing, T(0.1))
    @test d.U == U_before

    d1_f = CoadjointOrbitDistribution(
        fb1, (x, v) -> exp(-T(0.5) * T(v)^2) / sqrt(T(2π)); rmax = R)
    d1_s = CoadjointOrbitDistribution(
        sb1, (x, v) -> exp(-T(0.5) * T(v)^2) / sqrt(T(2π)); rmax = R)
    d2_f = CoadjointOrbitDistribution2D(fb2,
        (x, y, vx, vy) -> exp(-T(0.5) * (T(vx)^2 + T(vy)^2)) / (T(2) * T(π)); q, rmax = R)
    @test_throws r"^ArgumentError: coadjoint_step!: workspace basis kind" coadjoint_step!(
        d1_f, method, ws, T(0.1))
    @test_throws r"^ArgumentError: coadjoint_step!: workspace basis kind" coadjoint_step!(
        d1_s, method, ws, T(0.1))
    @test_throws r"^ArgumentError: coadjoint_step!: workspace basis kind" coadjoint_step!(
        d2_f, method, ws, T(0.1))

    # Wrong element type
    b_other_T = CoadjointFourierBasis3D(
        (zero(other_T), other_T(Lx)), (zero(other_T), other_T(Ly)),
        (zero(other_T), other_T(Lz)), Nx, Ny, Nz; hbar = other_T(hbar))
    ws_other_T = CoadjointWorkspace(b_other_T, R; q = other_T(q))
    @test_throws r"^ArgumentError: coadjoint_step!: workspace element type" coadjoint_step!(
        d, method, ws_other_T, T(0.1))
    @test d.U == U_before
    ws_cross_data = CoadjointWorkspace(basis, R, ws_other_T.data)
    @test_throws r"^ArgumentError: coadjoint_step!: workspace data type" coadjoint_step!(
        d, method, ws_cross_data, T(0.1))
    @test d.U == U_before

    # Wrong (Nx, Ny, Nz)
    for (nx2, ny2, nz2) in ((Nx + 2, Ny, Nz), (Nx, Ny + 2, Nz), (Nx, Ny, Nz + 2))
        ws_sz = CoadjointWorkspace(
            CoadjointFourierBasis3D(
                (zero(T), Lx), (zero(T), Ly), (zero(T), Lz), nx2, ny2, nz2; hbar),
            R; q)
        @test_throws r"^ArgumentError: coadjoint_step!: workspace grid size" coadjoint_step!(
            d, method, ws_sz, T(0.1))
        @test d.U == U_before
    end

    # Wrong x_domain, y_domain, z_domain
    ws_xdom = CoadjointWorkspace(
        CoadjointFourierBasis3D(
            (-Lx / T(2), Lx / T(2)), (zero(T), Ly), (zero(T), Lz), Nx, Ny, Nz; hbar),
        R; q)
    @test_throws r"^ArgumentError: coadjoint_step!: workspace x_domain" coadjoint_step!(
        d, method, ws_xdom, T(0.1))
    @test d.U == U_before

    ws_ydom = CoadjointWorkspace(
        CoadjointFourierBasis3D(
            (zero(T), Lx), (zero(T), T(2) * Ly), (zero(T), Lz), Nx, Ny, Nz; hbar),
        R; q)
    @test_throws r"^ArgumentError: coadjoint_step!: workspace y_domain" coadjoint_step!(
        d, method, ws_ydom, T(0.1))
    @test d.U == U_before

    ws_zdom = CoadjointWorkspace(
        CoadjointFourierBasis3D(
            (zero(T), Lx), (zero(T), Ly), (zero(T), T(2) * Lz), Nx, Ny, Nz; hbar),
        R; q)
    @test_throws r"^ArgumentError: coadjoint_step!: workspace z_domain" coadjoint_step!(
        d, method, ws_zdom, T(0.1))
    @test d.U == U_before

    # Wrong hbar, charge q, rank
    ws_h = CoadjointWorkspace(
        CoadjointFourierBasis3D(
            (zero(T), Lx), (zero(T), Ly), (zero(T), Lz), Nx, Ny, Nz; hbar = T(1.5) * hbar),
        R; q)
    @test_throws r"^ArgumentError: coadjoint_step!: workspace hbar" coadjoint_step!(
        d, method, ws_h, T(0.1))
    @test d.U == U_before

    ws_q = CoadjointWorkspace(basis, R; q = -q)
    @test_throws r"^ArgumentError: coadjoint_step!: workspace charge q" coadjoint_step!(
        d, method, ws_q, T(0.1))
    @test d.U == U_before

    ws_r = CoadjointWorkspace(basis, R == 1 ? 2 : R - 1; q)
    @test_throws r"^ArgumentError: coadjoint_step!: workspace rank" coadjoint_step!(
        d, method, ws_r, T(0.1))
    @test d.U == U_before

    # Non-finite or Bool τ, and invalid tol in Float32
    for bad_τ in (T(NaN), T(Inf), -T(Inf))
        @test_throws r"^ArgumentError: the step τ is not finite" coadjoint_step!(
            d, method, ws, bad_τ)
        @test d.U == U_before
    end
    for bad_b in (true, false)
        @test_throws r"^ArgumentError: coadjoint_step!: τ must be a real number, got Bool" coadjoint_step!(
            d, method, ws, bad_b)
        @test d.U == U_before
        @test_throws r"^ArgumentError: coadjoint_step!: τ must be a real number, got Bool" coadjoint_step!(
            d, method, bad_b)
        @test d.U == U_before
    end
    if T === Float32
        @test_throws r"^ArgumentError: the step τ is not finite" coadjoint_step!(
            d, method, ws, 1.0e40)
        @test d.U == U_before
        @test_throws r"^ArgumentError: coadjoint_step!: tol must convert to a finite non-negative" coadjoint_step!(
            d, CoadjointSplitting(2; tol = 1.0e40), ws, T(0.1))
        @test d.U == U_before
    end

    # Non-finite d.U, non-finite or negative d.Λ, resized d.Λ
    d_bad_U = CoadjointOrbitDistribution3D(basis, d.U, d.Λ; q)
    d_bad_U.U[1, 1, 1, 1] = Complex{T}(T(NaN), zero(T))
    @test_throws r"^ArgumentError: coadjoint_step!: d\.U" coadjoint_step!(
        d_bad_U, method, ws, T(0.1))

    d_bad_Λ = CoadjointOrbitDistribution3D(basis, d.U, d.Λ; q)
    d_bad_Λ.Λ[1] = T(Inf)
    @test_throws r"^ArgumentError: coadjoint_step!: d\.Λ contains non-finite" coadjoint_step!(
        d_bad_Λ, method, ws, T(0.1))
    d_bad_Λ.Λ[1] = -T(1e-3)
    @test_throws r"^ArgumentError: coadjoint_step!: d\.Λ entries must be non-negative" coadjoint_step!(
        d_bad_Λ, method, ws, T(0.1))

    d_bad_sh = CoadjointOrbitDistribution3D(basis, d.U, d.Λ; q)
    push!(d_bad_sh.Λ, zero(T))
    @test_throws r"^DimensionMismatch: CoadjointWorkspace: d\.Λ has length" CoadjointWorkspace(d_bad_sh)
    @test_throws r"^DimensionMismatch: coadjoint_step!: d\.Λ has length" coadjoint_step!(
        d_bad_sh, method, ws, T(0.1))

    # Zero step is a no-op returning d
    for zτ in (zero(T), -zero(T))
        ret = coadjoint_step!(d, method, ws, zτ)
        @test ret === d
        @test d.U == U_before
    end

    # 3-argument convenience form agrees with 4-argument form and moves state
    d3 = CoadjointOrbitDistribution3D(basis, d.U, d.Λ; q)
    d4 = CoadjointOrbitDistribution3D(basis, d.U, d.Λ; q)
    coadjoint_step!(d3, method, T(0.1))
    coadjoint_step!(d4, method, ws, T(0.1))
    @test norm(d3.U - U_before) > T(1e-3)
    @test isapprox(d3.U, d4.U; rtol = (T === Float64 ? 1e-12 : 1e-4))
end

@testset "3D3V coadjoint_step!: conservation, reversibility, plane-wave propagation, orders, and reductions, $T" for T in (
    Float64, Float32)
    Lx, Ly, Lz = T(4π), T(3π), T(2.5π)
    Nx, Ny, Nz = 6, 6, 6
    hbar = one(T)
    q = -T(1.5)
    basis = CoadjointFourierBasis3D(
        (zero(T), Lx), (zero(T), Ly), (zero(T), Lz), Nx, Ny, Nz; hbar)
    fx = _separable_axis_fn(T, Lx; alpha = T(0.25), v_drift = T(0.2))
    fy = _separable_axis_fn(T, Ly; alpha = T(0.2), v_drift = -T(0.15), use_sin = true)
    fz = _separable_axis_fn(T, Lz; alpha = T(0.22), v_drift = T(0.1))
    d0 = CoadjointOrbitDistribution3D(basis, fx, fy, fz; q, rmax = 6)
    @test d0 isa CoadjointOrbitDistribution3D{T}
    @test eltype(d0) === T
    invs0 = coadjoint_invariants(d0)
    @test typeof(invs0.mass) === T
    @test all(v -> typeof(v) === T, values(invs0))

    tol_cons = T === Float64 ? 1e-12 : 5e-4
    tol_rev = T === Float64 ? 1e-11 : 5e-4

    # Pure x-, y-, and z-mode plane-wave free propagation on non-square grid (Nx != Ny != Nz,
    # Lx != Ly != Lz): verifies each factored 1D kinetic phase phx, phy, phz in both precisions.
    b_ns = CoadjointFourierBasis3D(
        (zero(T), T(4π)), (zero(T), T(3π)), (zero(T), T(2.5π)), 8, 6, 4; hbar)
    @test b_ns.Nx != b_ns.Ny && b_ns.Ny != b_ns.Nz && b_ns.Nx != b_ns.Nz
    @test b_ns.Tx[2] != b_ns.Ty[2] && b_ns.Ty[2] != b_ns.Tz[2] && b_ns.Tx[2] != b_ns.Tz[2]
    inv_sqrt_N_ns = inv(sqrt(T(length(b_ns))))
    U_px = Array{Complex{T}, 4}(undef, b_ns.Nx, b_ns.Ny, b_ns.Nz, 1)
    U_py = Array{Complex{T}, 4}(undef, b_ns.Nx, b_ns.Ny, b_ns.Nz, 1)
    U_pz = Array{Complex{T}, 4}(undef, b_ns.Nx, b_ns.Ny, b_ns.Nz, 1)
    for l in 1:b_ns.Nz, j in 1:b_ns.Ny, i in 1:b_ns.Nx
        U_px[i, j, l, 1] = inv_sqrt_N_ns * cis(b_ns.kx[2] * b_ns.x[i])
        U_py[i, j, l, 1] = inv_sqrt_N_ns * cis(b_ns.ky[2] * b_ns.y[j])
        U_pz[i, j, l, 1] = inv_sqrt_N_ns * cis(b_ns.kz[2] * b_ns.z[l])
    end
    for ord in (2, 4),
        (U_pw, T_axis) in ((U_px, b_ns.Tx[2]), (U_py, b_ns.Ty[2]), (U_pz, b_ns.Tz[2]))

        d_pw = CoadjointOrbitDistribution3D(b_ns, U_pw, T[one(T)]; q)
        ws_pw = CoadjointWorkspace(d_pw)
        τ_pw = T(0.37)
        coadjoint_step!(d_pw, CoadjointSplitting(ord), ws_pw, τ_pw)
        @test eltype(d_pw.U) === Complex{T}
        expected_phase = cis(-τ_pw * T_axis / hbar)
        @test maximum(abs, d_pw.U .- (expected_phase .* U_pw)) <
              (T === Float64 ? 1e-13 : 5e-5)
    end

    for ord in (2, 4)
        method = CoadjointSplitting(ord)
        d = CoadjointOrbitDistribution3D(basis, d0.U, d0.Λ; q)
        ws = CoadjointWorkspace(d)
        dt = T(0.1)

        # Forward 1 step then backward 1 step
        coadjoint_step!(d, method, ws, dt)
        @test norm(d.U - d0.U) > T(1e-3)
        coadjoint_step!(d, method, ws, -dt)
        @test maximum(abs, d.U - d0.U) < tol_rev

        # 8 forward steps: exact Casimirs, mass, orthonormality, and a Gauss residual at
        # round-off (it is round-off for every state, so it does not test the step)
        d_run = CoadjointOrbitDistribution3D(basis, d0.U, d0.Λ; q)
        for _ in 1:8
            coadjoint_step!(d_run, method, ws, dt)
        end
        @test d_run isa CoadjointOrbitDistribution3D{T}
        @test eltype(d_run) === T
        invs_end = coadjoint_invariants(d_run)
        @test typeof(invs_end.mass) === T
        @test all(v -> typeof(v) === T, values(invs_end))
        @test isapprox(invs_end.mass, invs0.mass; rtol = tol_cons)
        @test isapprox(invs_end.purity_casimir, invs0.purity_casimir; rtol = tol_cons)
        @test isapprox(invs_end.cubic_casimir, invs0.cubic_casimir; rtol = tol_cons)
        @test invs_end.max_orthonormality_error < tol_cons
        @test abs(invs_end.energy - invs0.energy) / abs(invs0.energy) <
              (ord == 2 ? T(5e-2) : T(5e-3))

        # 8 backward steps recover d0.U
        for _ in 1:8
            coadjoint_step!(d_run, method, ws, -dt)
        end
        @test maximum(abs, d_run.U - d0.U) < tol_rev
    end

    # 3D momentum conservation on a velocity-resolved 12×12×12 grid (v_max = 4.5 ≈ 13 v_th)
    # where Maxwellian tails vanish below machine precision at the Brillouin zone boundary
    b_mom = CoadjointFourierBasis3D(
        (zero(T), T(4π)), (zero(T), T(4π)), (zero(T), T(4π)), 12, 12, 12; hbar = T(1.5))
    k_m = T(2) * T(π) / T(4π)
    vth_m = T(0.35)
    inv_norm_m = inv(sqrt(T(2) * T(π)) * vth_m)
    fx_m(x, vx) = (one(T) + T(0.1) * cos(k_m * T(x))) *
                  exp(-T(0.5) * ((T(vx) - T(0.15)) / vth_m)^2) * inv_norm_m
    fy_m(y, vy) = (one(T) + T(0.09) * sin(k_m * T(y))) *
                  exp(-T(0.5) * ((T(vy) + T(0.1)) / vth_m)^2) * inv_norm_m
    fz_m(z, vz) = (one(T) + T(0.08) * cos(k_m * T(z))) *
                  exp(-T(0.5) * ((T(vz) - T(0.12)) / vth_m)^2) * inv_norm_m
    d_mom0 = CoadjointOrbitDistribution3D(b_mom, fx_m, fy_m, fz_m; q = -one(T), rmax = 4)
    invs_mom0 = coadjoint_invariants(d_mom0)
    for ord in (2, 4)
        d_mom = CoadjointOrbitDistribution3D(b_mom, d_mom0.U, d_mom0.Λ; q = -one(T))
        ws_mom = CoadjointWorkspace(d_mom)
        for _ in 1:6
            coadjoint_step!(d_mom, CoadjointSplitting(ord), ws_mom, T(0.05))
        end
        @test norm(d_mom.U - d_mom0.U) > T(1e-3)
        invs_mom = coadjoint_invariants(d_mom)
        @test abs(invs_mom.momentum_x - invs_mom0.momentum_x) <= tol_cons * invs_mom0.mass
        @test abs(invs_mom.momentum_y - invs_mom0.momentum_y) <= tol_cons * invs_mom0.mass
        @test abs(invs_mom.momentum_z - invs_mom0.momentum_z) <= tol_cons * invs_mom0.mass
    end

    # Temporal convergence orders in both Float64 and Float32:
    # Strang p ∈ [1.9, 2.1], Yoshida p ∈ [3.8, 4.2]; exercises full 3D z-potential coupling
    T_end = T(0.3)
    d_ref = CoadjointOrbitDistribution3D(basis, d0.U, d0.Λ; q)
    ws_ref = CoadjointWorkspace(d_ref)
    m4_ord = CoadjointSplitting(4)
    n_ref = T === Float64 ? 64 : 32
    dt_ref = T_end / T(n_ref)
    for _ in 1:n_ref
        coadjoint_step!(d_ref, m4_ord, ws_ref, dt_ref)
    end

    function step_err(ord::Int, nsteps::Int)
        d_t = CoadjointOrbitDistribution3D(basis, d0.U, d0.Λ; q)
        ws_t = CoadjointWorkspace(d_t)
        m = CoadjointSplitting(ord)
        dt_t = T_end / T(nsteps)
        for _ in 1:nsteps
            coadjoint_step!(d_t, m, ws_t, dt_t)
        end
        return norm(d_t.U - d_ref.U) / norm(d_ref.U)
    end

    e2_a = step_err(2, 2)
    e2_b = step_err(2, 4)
    e2_c = step_err(2, 8)
    @test typeof(e2_a) === T
    @test 1.9 <= log2(e2_a / e2_b) <= 2.1
    @test 1.9 <= log2(e2_b / e2_c) <= 2.1

    n4_a, n4_b, n4_c = T === Float64 ? (2, 4, 8) : (1, 2, 4)
    e4_a = step_err(4, n4_a)
    e4_b = step_err(4, n4_b)
    e4_c = step_err(4, n4_c)
    @test typeof(e4_a) === T
    @test 3.8 <= log2(e4_a / e4_b) <= 4.2
    @test 3.8 <= log2(e4_b / e4_c) <= 4.2

    # 3D3V -> 1D1V uniform-(y, z) reduction matches CoadjointOrbitDistribution
    Lx_r, Ly_r, Lz_r = T(4π), T(2π), T(3π)
    Nx_r, Ny_r, Nz_r = 8, 4, 4
    hbar_r = one(T)
    b1 = CoadjointFourierBasis((zero(T), Lx_r), Nx_r; hbar = hbar_r)
    b3 = CoadjointFourierBasis3D(
        (zero(T), Lx_r), (zero(T), Ly_r), (zero(T), Lz_r), Nx_r, Ny_r, Nz_r; hbar = hbar_r)
    kx_r = T(2) * T(π) / Lx_r
    f1d(x, vx) = (one(T) + T(0.18) * cos(kx_r * T(x))) *
                 exp(-T(0.5) * T(vx)^2) / sqrt(T(2) * T(π))
    vy_norm = b3.hvy * sum(vy -> exp(-T(0.5) * vy^2), b3.vy)
    vz_norm = b3.hvz * sum(vz -> exp(-T(0.5) * vz^2), b3.vz)
    fy_unif(y, vy) = exp(-T(0.5) * T(vy)^2) / vy_norm
    fz_unif(z, vz) = exp(-T(0.5) * T(vz)^2) / vz_norm

    d1 = CoadjointOrbitDistribution(b1, f1d; rtol = T(1e-10))
    d3_1d = CoadjointOrbitDistribution3D(b3, f1d, fy_unif, fz_unif;
        q = -one(T), rtol = T(1e-10))
    ws1 = CoadjointWorkspace(d1)
    ws3_1d = CoadjointWorkspace(d3_1d)
    m4 = CoadjointSplitting(4)
    dt_r = T(0.05)
    tol_red_1d = T === Float64 ? 1e-5 : 5e-4
    for step in 0:6
        i1 = coadjoint_invariants(d1)
        i3 = coadjoint_invariants(d3_1d)
        @test isapprox(i3.energy_potential / (Ly_r * Lz_r), i1.energy_potential;
            rtol = tol_red_1d)
        @test isapprox(i3.mass / (Ly_r * Lz_r), i1.mass; rtol = tol_red_1d)
        if step < 6
            coadjoint_step!(d1, m4, ws1, dt_r)
            coadjoint_step!(d3_1d, m4, ws3_1d, dt_r)
        end
    end

    # 3D3V -> 2D2V uniform-z reduction matches CoadjointOrbitDistribution2D
    b2 = CoadjointFourierBasis2D(
        (zero(T), Lx_r), (zero(T), Ly_r), Nx_r, Ny_r; hbar = hbar_r)
    ky_r = T(2) * T(π) / Ly_r
    gx2(x) = one(T) + T(0.2) * cos(kx_r * T(x))
    gy2(y) = one(T) + T(0.15) * sin(ky_r * T(y))
    Fvx2(vx) = exp(-T(0.5) * T(vx)^2) / sqrt(T(2) * T(π))
    Fvy2(vy) = exp(-T(0.5) * T(vy)^2) / sqrt(T(2) * T(π))
    fx2(x, vx) = gx2(x) * Fvx2(vx)
    fy2(y, vy) = gy2(y) * Fvy2(vy)

    d2 = CoadjointOrbitDistribution2D(b2, gx2, gy2, Fvx2, Fvy2; q, rtol = T(1e-10))
    d3_2d = CoadjointOrbitDistribution3D(b3, fx2, fy2, fz_unif; q, rtol = T(1e-10))
    ws2 = CoadjointWorkspace(d2)
    ws3_2d = CoadjointWorkspace(d3_2d)
    tol_red_2d = T === Float64 ? 1e-11 : 5e-4
    for step in 0:6
        i2 = coadjoint_invariants(d2)
        i3 = coadjoint_invariants(d3_2d)
        @test isapprox(i3.energy_potential / Lz_r, i2.energy_potential; rtol = tol_red_2d)
        @test isapprox(i3.mass / Lz_r, i2.mass; rtol = tol_red_2d)
        if step < 6
            coadjoint_step!(d2, m4, ws2, dt_r)
            coadjoint_step!(d3_2d, m4, ws3_2d, dt_r)
        end
    end

    # Non-unit q = -2 vs q = -1 produces distinct nonlinear evolution
    d3_q1 = CoadjointOrbitDistribution3D(
        b3, fx2, fy2, fz_unif; q = -one(T), rtol = T(1e-10))
    d3_q2 = CoadjointOrbitDistribution3D(
        b3, fx2, fy2, fz_unif; q = -T(2.0), rtol = T(1e-10))
    ws_q1 = CoadjointWorkspace(d3_q1)
    ws_q2 = CoadjointWorkspace(d3_q2)
    for _ in 1:6
        coadjoint_step!(d3_q1, m4, ws_q1, T(0.1))
        coadjoint_step!(d3_q2, m4, ws_q2, T(0.1))
    end
    ep_q1 = coadjoint_invariants(d3_q1).energy_potential
    ep_q2 = coadjoint_invariants(d3_q2).energy_potential
    @test abs(ep_q2 / T(4.0) - ep_q1) / ep_q1 > T(0.05)
end

@testset "3D3V coadjoint_step!: 0 B warm allocation, $T" for T in (Float64, Float32)
    Lx, Ly, Lz = T(4π), T(3π), T(2.5π)
    Nx, Ny, Nz = 6, 4, 4
    basis = CoadjointFourierBasis3D(
        (zero(T), Lx), (zero(T), Ly), (zero(T), Lz), Nx, Ny, Nz; hbar = one(T))
    fx = _separable_axis_fn(T, Lx; alpha = T(0.2))
    fy = _separable_axis_fn(T, Ly; alpha = T(0.15))
    fz = _separable_axis_fn(T, Lz; alpha = T(0.1))
    d = CoadjointOrbitDistribution3D(basis, fx, fy, fz; rmax = 4)
    ws = CoadjointWorkspace(d)

    # Control verifies allocation helper sees allocations
    @test min_allocated(collect, d.Λ) > 0
    # skipped where a run forces --check-bounds=yes
    if Base.JLOptions().check_bounds != 1
        for ord in (2, 4)
            @test min_allocated(coadjoint_step!, d, CoadjointSplitting(ord), ws, T(0.05)) ==
                  0
        end
    end
    @test eltype(d) === T
    @test eltype(d.U) === Complex{T}
end

@testset "3D3V order-4 Yoshida composition, reversibility, and workspace reuse, $T" for T in (
    Float64, Float32)
    Lx, Ly, Lz = T(4π), T(3π), T(2.5π)
    basis = CoadjointFourierBasis3D(
        (zero(T), Lx), (zero(T), Ly), (zero(T), Lz), 6, 4, 4; hbar = one(T))
    fx = _separable_axis_fn(T, Lx; alpha = T(0.2))
    fy = _separable_axis_fn(T, Ly; alpha = T(0.15), use_sin = true)
    fz = _separable_axis_fn(T, Lz; alpha = T(0.12))
    d0 = CoadjointOrbitDistribution3D(basis, fx, fy, fz; q = T(-1.3), rmax = 4)
    τ = T(0.12)
    c = cbrt(T(2))
    w1 = inv(T(2) - c)
    w0 = -c * w1

    # One order-4 step vs three order-2 substeps (w1 τ, w0 τ, w1 τ).
    d4 = CoadjointOrbitDistribution3D(basis, copy(d0.U), copy(d0.Λ); q = d0.q)
    d2 = CoadjointOrbitDistribution3D(basis, copy(d0.U), copy(d0.Λ); q = d0.q)
    ws4 = CoadjointWorkspace(d4)
    ws2 = CoadjointWorkspace(d2)
    coadjoint_step!(d4, CoadjointSplitting(4), ws4, τ)
    coadjoint_step!(d2, CoadjointSplitting(2), ws2, w1 * τ)
    coadjoint_step!(d2, CoadjointSplitting(2), ws2, w0 * τ)
    coadjoint_step!(d2, CoadjointSplitting(2), ws2, w1 * τ)
    @test eltype(d4.U) === Complex{T}
    @test d4.U != d0.U
    @test norm(d4.U - d2.U) / norm(d2.U) <= 256 * eps(T)

    # Order-4 time-reversibility.
    coadjoint_step!(d4, CoadjointSplitting(4), ws4, -τ)
    @test eltype(d4.U) === Complex{T}
    @test norm(d4.U - d0.U) / norm(d0.U) <= 256 * eps(T)

    # Workspace reuse after mutating d.U between order-4 calls matches a fresh workspace bitwise.
    d_reused = CoadjointOrbitDistribution3D(basis, copy(d0.U), copy(d0.Λ); q = d0.q)
    ws_reused = CoadjointWorkspace(d_reused)
    coadjoint_step!(d_reused, CoadjointSplitting(4), ws_reused, τ)
    slice1 = copy(d_reused.U[1, :, :, :])
    d_reused.U[1, :, :, :] .= d_reused.U[3, :, :, :]
    d_reused.U[3, :, :, :] .= slice1
    d_fresh = CoadjointOrbitDistribution3D(
        basis, copy(d_reused.U), copy(d_reused.Λ); q = d_reused.q)
    ws_fresh = CoadjointWorkspace(d_fresh)
    coadjoint_step!(d_reused, CoadjointSplitting(4), ws_reused, τ)
    coadjoint_step!(d_fresh, CoadjointSplitting(4), ws_fresh, τ)
    @test eltype(d_reused.U) === Complex{T}
    @test d_reused.U == d_fresh.U
end

@testset "losses, $T" for T in (Float64, Float32)
    name = "CoadjointOrbitDistribution3D"
    b = CoadjointFourierBasis3D(T(4π), T(3π), T(2.5π), 6, 4, 4; hbar = T(1.5))
    maxwellian(v) = exp(-v^2 / 2) / sqrt(T(2π))
    fx(x, v) = (T(0.9) + cos(x / 2)) * maxwellian(v - T(0.4))
    fy(y, v) = (T(0.8) + sin(2 * y / 3)) * maxwellian(T(0.8) * v)
    fz(z, v) = (1 + T(0.3) * cos(T(0.8) * z)) * maxwellian(v) * (1 - v^2 / 20)
    axes = (reference_losses(fx, (b.x,), (b.vx,)), reference_losses(fy, (b.y,), (b.vy,)),
        reference_losses(fz, (b.z,), (b.vz,)))
    mass = prod(a.mass for a in axes) *
           (b.hx * b.hvx) * (b.hy * b.hvy) * (b.hz * b.hvz)

    raw = CoadjointOrbitDistribution3D(b, fx, fy, fz; rmax = 20, rescale_mass = false)
    state, messages = with_warnings(
        () -> CoadjointOrbitDistribution3D(b, fx, fy, fz; rmax = 20))
    rank = 1 - sum(Float64, raw.Λ) / mass
    @test min(rank, minimum(a.outside for a in axes)) > 5e-3
    @test holds_losses(state, rank, joint_loss((a.clipped for a in axes)...),
        joint_loss((a.outside for a in axes)...))
    @test raw.losses === state.losses
    @test startswith(only(messages), "$name: ")
    @test CoadjointOrbitDistribution3D(b, state.U, state.Λ).losses === map(T, NO_LOSSES)
    @test CoadjointOrbitDistribution3D(b, state.U, state.Λ; state.losses).losses ===
          state.losses
    @test CoadjointOrbitDistribution3D(b, state.U, state.Λ;
        losses = (; clipped = state.losses.clipped, rank = state.losses.rank,
            outside = state.losses.outside)).losses === state.losses
    @test_throws r"^ArgumentError: CoadjointOrbitDistribution3D: losses must have keys" CoadjointOrbitDistribution3D(
        b, state.U, state.Λ; losses = (; rank = 0.0))

    none(x, v) = zero(T)
    for args in ((none, none, none), (fx, fy, none))
        state, messages = with_warnings(() -> CoadjointOrbitDistribution3D(b, args...))
        @test state.losses === map(T, NO_LOSSES) && isempty(messages)
    end
    # A factor that is clipped as a whole, and factors whose product underflows
    state, _ = with_warnings(() -> CoadjointOrbitDistribution3D(b, fx, (y, v) -> -one(T), fz))
    @test state.Λ == [zero(T)] && state.losses.clipped === one(T)
    tiny = T === Float64 ? 1e-110 : 1.0f-16
    state, _ = with_warnings(() -> CoadjointOrbitDistribution3D(
        b, ntuple(_ -> (x, v) -> tiny * maxwellian(v), 3)...))
    @test state.Λ == [zero(T)] && state.losses.outside > 0.01
    wide = CoadjointFourierBasis3D(T(4π), T(4π), T(4π), 6, 6, 6; hbar = T(4))
    m(x, v) = maxwellian(v)
    state, messages = with_warnings(() -> CoadjointOrbitDistribution3D(wide, m, m, m))
    @test isempty(messages) && maximum(state.losses) < 1e-6
end
