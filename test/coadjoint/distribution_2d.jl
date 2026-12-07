using LinearAlgebra
using OffsetArrays
using Test
using VlasovMethods

const COADJOINT_2D_EXPORTS = (
    :CoadjointFourierBasis2D,
    :CoadjointOrbitDistribution2D
)

function _oblique_maxwellian_2d(::Type{T}, Lx::T, Ly::T;
        alpha::T = T(0.2), vx_drift::T = zero(T), vy_drift::T = zero(T)) where {T <:
                                                                                AbstractFloat}
    kx0 = T(2) * T(π) / Lx
    ky0 = T(2) * T(π) / Ly
    inv_2pi = inv(T(2) * T(π))
    return (x, y, vx, vy) -> begin
        xT = T(x)
        yT = T(y)
        dvx = T(vx) - vx_drift
        dvy = T(vy) - vy_drift
        (one(T) + alpha * cos(kx0 * xT + ky0 * yT)) *
        exp(-T(0.5) * (dvx * dvx + dvy * dvy)) * inv_2pi
    end
end

function _alloc_coadjoint_2d_step(d::D, method::M, ws::W, τ::T) where {D, M, W, T}
    coadjoint_step!(d, method, ws, τ)
    return @allocated coadjoint_step!(d, method, ws, τ)
end

function _alloc_control(a::A) where {A}
    collect(a)
    return @allocated collect(a)
end

function _dft2d_big(A::AbstractMatrix)
    Nx, Ny = size(A)
    out = zeros(Complex{BigFloat}, Nx, Ny)
    two_pi = 2 * big(π)
    for l in 0:(Ny - 1), k in 0:(Nx - 1)

        s = zero(Complex{BigFloat})
        for j in 0:(Ny - 1), i in 0:(Nx - 1)

            s += Complex{BigFloat}(A[i + 1, j + 1]) *
                 cis(-two_pi * (BigFloat(k * i) / Nx + BigFloat(l * j) / Ny))
        end
        out[k + 1, l + 1] = s
    end
    return out
end

function _idft2d_big(A::AbstractMatrix)
    Nx, Ny = size(A)
    inv_N = inv(BigFloat(Nx * Ny))
    out = zeros(Complex{BigFloat}, Nx, Ny)
    two_pi = 2 * big(π)
    for j in 0:(Ny - 1), i in 0:(Nx - 1)

        s = zero(Complex{BigFloat})
        for l in 0:(Ny - 1), k in 0:(Nx - 1)

            s += Complex{BigFloat}(A[k + 1, l + 1]) *
                 cis(two_pi * (BigFloat(k * i) / Nx + BigFloat(l * j) / Ny))
        end
        out[i + 1, j + 1] = s * inv_N
    end
    return out
end

@testset "Exports and docstrings" begin
    exported = names(VlasovMethods)
    for sym in COADJOINT_2D_EXPORTS
        @test sym in exported
        @test Base.Docs.hasdoc(VlasovMethods, sym)
    end
end

@testset "CoadjointFourierBasis2D construction, operators, and Leray projection, $T" for T in (
    Float64, Float32)
    ax, bx = T(-1.5), T(2.5)
    ay, by = T(0.5), T(3.5)
    Lx, Ly = bx - ax, by - ay
    Nx, Ny = 8, 6
    hbar = T(0.75)

    b = CoadjointFourierBasis2D((ax, bx), (ay, by), Nx, Ny; hbar)
    @test b isa CoadjointFourierBasis2D{T}
    @test isconcretetype(typeof(b))
    @test all(f -> isconcretetype(fieldtype(typeof(b), f)), fieldnames(typeof(b)))
    @test eltype(b) === T
    @test size(b) == (Nx, Ny)
    @test size(b, 1) == Nx
    @test size(b, 2) == Ny
    @test size(b, 3) == 1
    @test_throws BoundsError((Nx, Ny), 0) size(b, 0)
    @test length(b) == Nx * Ny
    @test b.x_domain == (ax, bx)
    @test b.y_domain == (ay, by)
    @test b.Lx === Lx
    @test b.Ly === Ly
    @test b.Nx === Nx
    @test b.Ny === Ny
    @test b.hbar === hbar
    @test isapprox(b.hx, Lx / T(Nx); rtol = 8 * eps(T))
    @test isapprox(b.hy, Ly / T(Ny); rtol = 8 * eps(T))
    @test isapprox(b.hvx, T(2) * T(π) * hbar / Lx; rtol = 8 * eps(T))
    @test isapprox(b.hvy, T(2) * T(π) * hbar / Ly; rtol = 8 * eps(T))
    @test b.x == T[ax + T(j - 1) * b.hx for j in 1:Nx]
    @test b.y == T[ay + T(j - 1) * b.hy for j in 1:Ny]

    # Convenience (Lx, Ly) constructor
    b_len = CoadjointFourierBasis2D(Lx, Ly, Nx, Ny; hbar)
    @test b_len isa CoadjointFourierBasis2D{T}
    @test b_len.x_domain == (zero(T), Lx)
    @test b_len.y_domain == (zero(T), Ly)
    @test b_len.kx == b.kx
    @test b_len.ky == b.ky

    # Nyquist zeroing in kx_d1 and ky_d1
    nx_nyq = Nx ÷ 2 + 1
    ny_nyq = Ny ÷ 2 + 1
    @test b.kx[1] === zero(T)
    @test b.ky[1] === zero(T)
    @test isapprox(b.kx[nx_nyq], -T(π) * T(Nx) / Lx; rtol = 8 * eps(T))
    @test isapprox(b.ky[ny_nyq], -T(π) * T(Ny) / Ly; rtol = 8 * eps(T))
    @test b.kx_d1[nx_nyq] === zero(T)
    @test b.ky_d1[ny_nyq] === zero(T)
    for i in 1:Nx
        i == nx_nyq || @test b.kx_d1[i] === b.kx[i]
    end
    for j in 1:Ny
        j == ny_nyq || @test b.ky_d1[j] === b.ky[j]
    end

    # Velocities, kinetic energies, k2, G_hat
    @test b.vx == b.hbar .* b.kx
    @test b.vy == b.hbar .* b.ky
    @test isapprox(b.Tx, T(0.5) .* (b.vx .^ 2); rtol = 8 * eps(T))
    @test isapprox(b.Ty, T(0.5) .* (b.vy .^ 2); rtol = 8 * eps(T))
    @test size(b.k2) == (Nx, Ny)
    @test size(b.G_hat) == (Nx, Ny)
    @test b.k2[1, 1] === zero(T)
    @test b.G_hat[1, 1] === zero(T)
    for j in 1:Ny, i in 1:Nx

        k2_ij = b.kx[i]^2 + b.ky[j]^2
        @test isapprox(b.k2[i, j], k2_ij; rtol = 8 * eps(T))
        if i == 1 && j == 1
            @test b.G_hat[i, j] === zero(T)
        else
            @test isapprox(b.G_hat[i, j], inv(k2_ij); rtol = 8 * eps(T))
        end
    end

    # Leray projection Pxx, Pxy, Pyy onto kx_d1 * vx + ky_d1 * vy == 0
    for j in 1:Ny, i in 1:Nx

        kxi = b.kx_d1[i]
        kyj = b.ky_d1[j]
        pxx = b.Pxx[i, j]
        pxy = b.Pxy[i, j]
        pyy = b.Pyy[i, j]
        if iszero(kxi) && iszero(kyj)
            @test pxx === one(T)
            @test pxy === zero(T)
            @test pyy === one(T)
        else
            knorm = hypot(kxi, kyj)
            # Orthogonal to (kx_d1, ky_d1)
            @test abs(pxx * kxi + pxy * kyj) <= 8 * eps(T) * knorm
            @test abs(pxy * kxi + pyy * kyj) <= 8 * eps(T) * knorm
            # Idempotent: P^2 == P
            @test isapprox(pxx * pxx + pxy * pxy, pxx; atol = 8 * eps(T))
            @test isapprox(pxx * pxy + pxy * pyy, pxy; atol = 8 * eps(T))
            @test isapprox(pxy * pxy + pyy * pyy, pyy; atol = 8 * eps(T))
            # Rank-1 orthogonal projector
            @test isapprox(pxx + pyy, one(T); atol = 8 * eps(T))
            @test abs(pxx * pyy - pxy * pxy) <= 8 * eps(T)
        end
    end

    # Smallest valid grid 2 x 2
    b2 = CoadjointFourierBasis2D(T(2.0), T(3.0), 2, 2; hbar)
    @test size(b2) == (2, 2)
    @test size(b2, 1) == 2 && size(b2, 2) == 2 && size(b2, 3) == 1
    @test length(b2) == 4
    @test b2.kx_d1 == zeros(T, 2)
    @test b2.ky_d1 == zeros(T, 2)
    @test b2.Pxx == ones(T, 2, 2)
    @test b2.Pxy == zeros(T, 2, 2)
    @test b2.Pyy == ones(T, 2, 2)

    # Extreme hbar where 2π * hbar overflows T while 2π * (hbar / L) is finite
    L_hv = T === Float32 ? T(5.0f19) : T(4.0e154)
    hbar_hv = T === Float32 ? T(1.0f38) : T(4.0e307)
    @test isinf((T(2) * T(π)) * hbar_hv)
    b_hv = CoadjointFourierBasis2D((zero(T), L_hv), (zero(T), L_hv), 4, 4; hbar = hbar_hv)
    @test isfinite(b_hv.hvx) && isfinite(b_hv.hvy)
    hv_ref = T((2 * big(π)) * (big(hbar_hv) / big(L_hv)))
    @test isapprox(b_hv.hvx, hv_ref; rtol = 8 * eps(T))
    @test isapprox(b_hv.hvy, hv_ref; rtol = 8 * eps(T))
end

@testset "CoadjointFourierBasis2D type promotion" begin
    # Integer inputs promote to Float64
    bi1 = CoadjointFourierBasis2D((0, 4), (0, 6), 4, 6; hbar = 1)
    @test eltype(bi1) === Float64
    bi2 = CoadjointFourierBasis2D(4, 6, 4, 6; hbar = 1)
    @test eltype(bi2) === Float64
    # Mixed Float32 / Float64 promotes to Float64
    bm = CoadjointFourierBasis2D((0.0f0, 4.0f0), (0.0, 6.0), 4, 6; hbar = 1.0f0)
    @test eltype(bm) === Float64
    # Int32 sizes work
    b32 = CoadjointFourierBasis2D(4.0f0, 6.0f0, Int32(4), Int32(6); hbar = 1.0f0)
    @test eltype(b32) === Float32
    @test b32.Nx === 4 && b32.Ny === 6
end

@testset "CoadjointFourierBasis2D validation guards, $T" for T in (Float64, Float32)
    dom = (zero(T), T(4.0))
    hbar = one(T)

    # Unsupported precision
    @test_throws r"^ArgumentError: CoadjointFourierBasis2D" CoadjointFourierBasis2D(
        (Float16(0), Float16(4)), (Float16(0), Float16(4)), 4, 4; hbar = Float16(1))
    @test_throws r"^ArgumentError: CoadjointFourierBasis2D" CoadjointFourierBasis2D(
        Float16(4), Float16(4), 4, 4; hbar = Float16(1))
    @test_throws r"^ArgumentError: CoadjointFourierBasis2D" CoadjointFourierBasis2D(
        (BigFloat(0), BigFloat(4)), (BigFloat(0), BigFloat(4)), 4, 4; hbar = BigFloat(1))
    @test_throws r"^TypeError: in CoadjointFourierBasis2D, in T" CoadjointFourierBasis2D{Float16}
    @test_throws r"^TypeError: in CoadjointFourierBasis2D, in T" CoadjointFourierBasis2D{BigFloat}

    # Odd, < 2, > typemax(Int), and Bool Nx / Ny
    for bad_n in (-2, 0, 1, 3, 5, true, false,
        UInt128(typemax(Int)) + UInt128(1), BigInt(typemax(Int)) + BigInt(2))
        @test_throws r"^ArgumentError: CoadjointFourierBasis2D" CoadjointFourierBasis2D(
            dom, dom, bad_n, 4; hbar)
        @test_throws r"^ArgumentError: CoadjointFourierBasis2D" CoadjointFourierBasis2D(
            dom, dom, 4, bad_n; hbar)
    end

    # Bool domain endpoints and Bool Lx / Ly
    for bad_bdom in ((false, true), (zero(T), true), (false, T(4.0)))
        @test_throws r"^ArgumentError: CoadjointFourierBasis2D" CoadjointFourierBasis2D(
            bad_bdom, dom, 4, 4; hbar)
        @test_throws r"^ArgumentError: CoadjointFourierBasis2D" CoadjointFourierBasis2D(
            dom, bad_bdom, 4, 4; hbar)
        @test_throws r"^ArgumentError: CoadjointFourierBasis2D" CoadjointFourierBasis2D{T}(
            bad_bdom, dom, 4, 4; hbar)
        @test_throws r"^ArgumentError: CoadjointFourierBasis2D" CoadjointFourierBasis2D{T}(
            dom, bad_bdom, 4, 4; hbar)
    end
    @test_throws r"^ArgumentError: CoadjointFourierBasis2D" CoadjointFourierBasis2D(
        true, T(4.0), 4, 4; hbar)
    @test_throws r"^ArgumentError: CoadjointFourierBasis2D" CoadjointFourierBasis2D(
        T(4.0), true, 4, 4; hbar)

    # Reversed, zero-width, and non-finite domains
    for bad_dom in (
        (T(2.0), T(2.0)), (T(3.0), T(1.0)), (T(NaN), T(1.0)), (T(0.0), T(Inf)),
        (-T(Inf), T(1.0)), (-floatmax(T), floatmax(T)))
        @test_throws r"^ArgumentError: CoadjointFourierBasis2D" CoadjointFourierBasis2D(
            bad_dom, dom, 4, 4; hbar)
        @test_throws r"^ArgumentError: CoadjointFourierBasis2D" CoadjointFourierBasis2D(
            dom, bad_dom, 4, 4; hbar)
    end

    # Node collapse in T
    big_shift = T === Float32 ? T(1.0e7) : T(1.0e15)
    collapse_dom = (big_shift, big_shift + one(T))
    @test_throws r"^ArgumentError: CoadjointFourierBasis2D" CoadjointFourierBasis2D(
        collapse_dom, dom, 1024, 4; hbar)
    @test_throws r"^ArgumentError: CoadjointFourierBasis2D" CoadjointFourierBasis2D(
        dom, collapse_dom, 4, 1024; hbar)
    # Last node rounds onto right endpoint b while all step increments remain strictly increasing
    edge_dom = (prevfloat(one(T)), one(T))
    @test_throws r"^ArgumentError: CoadjointFourierBasis2D: x grid nodes collapse" CoadjointFourierBasis2D(
        edge_dom, dom, 2, 4; hbar)
    @test_throws r"^ArgumentError: CoadjointFourierBasis2D: y grid nodes collapse" CoadjointFourierBasis2D(
        dom, edge_dom, 4, 2; hbar)

    # Materially nonuniform grids where nodes remain strictly increasing but offsets/spacings drift
    nonunif_a = T === Float32 ? T(16777216.0f0) : ldexp(one(T), 53)
    nonunif_dom = (nonunif_a, nonunif_a + T(10.0))
    @test_throws r"^ArgumentError: CoadjointFourierBasis2D: x grid is materially nonuniform" CoadjointFourierBasis2D(
        nonunif_dom, dom, 4, 4; hbar)
    @test_throws r"^ArgumentError: CoadjointFourierBasis2D: y grid is materially nonuniform" CoadjointFourierBasis2D(
        dom, nonunif_dom, 4, 4; hbar)
    # Interior spacing exceeds tolerance while every offset and the periodic wrap spacing stay within tolerance
    sp_only_a = T === Float32 ? T(4096.0f0) : ldexp(one(T), 27)
    sp_only_dom = (sp_only_a, sp_only_a + T(5.0))
    @test_throws r"^ArgumentError: CoadjointFourierBasis2D: x grid is materially nonuniform" CoadjointFourierBasis2D(
        sp_only_dom, dom, 6, 4; hbar)
    @test_throws r"^ArgumentError: CoadjointFourierBasis2D: y grid is materially nonuniform" CoadjointFourierBasis2D(
        dom, sp_only_dom, 4, 6; hbar)
    # Rounded offset exceeds tolerance while every interior and periodic-wrap spacing stays within tolerance
    off_only_dom, off_only_n = T === Float32 ? ((T(8185.0f0), T(8194.5f0)), 10) :
                               ((ldexp(one(T), 27) - T(3.0), ldexp(one(T), 27) + one(T)), 6)
    @test_throws r"^ArgumentError: CoadjointFourierBasis2D: x grid is materially nonuniform" CoadjointFourierBasis2D(
        off_only_dom, dom, off_only_n, 4; hbar)
    @test_throws r"^ArgumentError: CoadjointFourierBasis2D: y grid is materially nonuniform" CoadjointFourierBasis2D(
        dom, off_only_dom, 4, off_only_n; hbar)
    # Periodic-wrap spacing exceeds tolerance while every offset and interior spacing stays within tolerance
    if T === Float32
        wrap_only_dom = (zero(T), T(4π))
        @test_throws r"^ArgumentError: CoadjointFourierBasis2D: x grid is materially nonuniform" CoadjointFourierBasis2D(
            wrap_only_dom, dom, 4550, 2; hbar)
        @test_throws r"^ArgumentError: CoadjointFourierBasis2D: y grid is materially nonuniform" CoadjointFourierBasis2D(
            dom, wrap_only_dom, 2, 4550; hbar)
    end

    # Invalid hbar (non-positive, non-finite, subnormal, Bool)
    for bad_h in (zero(T), -zero(T), -one(T), T(NaN), T(Inf), -T(Inf), true, false)
        @test_throws r"^ArgumentError: CoadjointFourierBasis2D: hbar" CoadjointFourierBasis2D(
            dom, dom, 4, 4; hbar = bad_h)
    end
    # Subnormal hbar where hv = 2π * hbar / L is still normal -> specifically hits hbar >= floatmin guard
    @test_throws r"^ArgumentError: CoadjointFourierBasis2D: hbar must be ≥ floatmin" CoadjointFourierBasis2D(
        one(T), one(T), 4, 4; hbar = prevfloat(floatmin(T)))
    @test_throws r"^ArgumentError: CoadjointFourierBasis2D: hbar must be ≥ floatmin" CoadjointFourierBasis2D(
        dom, dom, 4, 4; hbar = nextfloat(zero(T)))

    # Extreme tiny L causing k^2 overflow and huge L causing k^2 underflow / G_hat overflow
    tiny_L = T === Float32 ? T(1.0f-25) : T(1.0e-180)
    @test_throws r"^ArgumentError: CoadjointFourierBasis2D" CoadjointFourierBasis2D(
        tiny_L, T(4.0), 4, 4; hbar = one(T))
    huge_L = T === Float32 ? T(1.0f25) : T(1.0e180)
    @test_throws r"^ArgumentError: CoadjointFourierBasis2D" CoadjointFourierBasis2D(
        huge_L, huge_L, 4, 4; hbar = one(T))
end

@testset "CoadjointOrbitDistribution2D construction, separable parity, invariants, and copying, $T" for T in (
    Float64, Float32)
    Lx = T(4π)
    Ly = T(3π)
    Nx, Ny = 8, 6
    hbar = T(1.2)
    basis = CoadjointFourierBasis2D((zero(T), Lx), (zero(T), Ly), Nx, Ny; hbar)

    # Oblique 2D cosine-modulated drifted Maxwellian with non-default q
    q_custom = -T(1.75)
    vx_d, vy_d = T(0.4), -T(0.3)
    f0 = _oblique_maxwellian_2d(
        T, Lx, Ly; alpha = T(0.25), vx_drift = vx_d, vy_drift = vy_d)
    d = CoadjointOrbitDistribution2D(basis, f0; q = q_custom, rmax = 12, rtol = T(1e-10))

    @test d isa CoadjointOrbitDistribution2D{T}
    @test eltype(d) === T
    @test d.q === q_custom
    @test size(d) == (Nx, Ny, size(d.U, 3))
    @test size(d, 1) == Nx
    @test size(d, 2) == Ny
    @test size(d, 3) == length(d.Λ)
    @test size(d, 4) == 1
    @test 1 <= size(d, 3) <= 12

    # Default q is -one(T)
    d_def = CoadjointOrbitDistribution2D(basis, f0; rmax = 12, rtol = T(1e-10))
    @test d_def.q === -one(T)

    # Exact invariants and element types
    invs = coadjoint_invariants(d)
    expected_keys = (
        :mass, :energy_kinetic, :energy_potential, :energy,
        :momentum_x, :momentum_y, :purity_casimir, :cubic_casimir,
        :gauss_error, :max_orthonormality_error)
    @test keys(invs) == expected_keys
    for val in values(invs)
        @test typeof(val) === T
        @test isfinite(val)
    end
    @test invs.energy === invs.energy_kinetic + invs.energy_potential
    @test invs.gauss_error < (T === Float64 ? 1e-13 : 1e-5)
    @test invs.max_orthonormality_error < (T === Float64 ? 1e-12 : 1e-5)
    @test invs.energy_potential > zero(T)
    # Exact discrete mass matches discrete quadrature; resolved grid matches continuum mass & momenta
    quad_vol = basis.hx * basis.hy * basis.hvx * basis.hvy
    disc_mass = zero(T)
    for vy in basis.vy, vx in basis.vx, y in basis.y, x in basis.x
        disc_mass += quad_vol * max(f0(x, y, vx, vy), zero(T))
    end
    @test isapprox(invs.mass, disc_mass; rtol = (T === Float64 ? 1e-12 : 1e-5))
    # On a spatially uniform drifted state, operator momentum matches discrete velocity quadrature exactly
    f_unif = _oblique_maxwellian_2d(
        T, Lx, Ly; alpha = zero(T), vx_drift = vx_d, vy_drift = vy_d)
    d_unif = CoadjointOrbitDistribution2D(basis, f_unif; rtol = zero(T), rescale_mass = false)
    invs_unif = coadjoint_invariants(d_unif)
    disc_px_u = zero(T)
    disc_py_u = zero(T)
    for vy in basis.vy, vx in basis.vx, y in basis.y, x in basis.x
        w = quad_vol * max(f_unif(x, y, vx, vy), zero(T))
        disc_px_u += w * vx
        disc_py_u += w * vy
    end
    @test isapprox(invs_unif.momentum_x, disc_px_u; rtol = (T === Float64 ? 1e-12 : 1e-5))
    @test isapprox(invs_unif.momentum_y, disc_py_u; rtol = (T === Float64 ? 1e-12 : 1e-5))
    # On a velocity-resolved grid (v_max >= 5), continuum mass and drifted momentum match closely
    b_res = CoadjointFourierBasis2D((zero(T), Lx), (zero(T), Ly), 10, 8; hbar = T(2.0))
    d_res = CoadjointOrbitDistribution2D(b_res, f0; q = q_custom, rtol = T(1e-10))
    invs_res = coadjoint_invariants(d_res)
    @test isapprox(invs_res.mass, Lx * Ly; rtol = 5e-3)
    @test isapprox(invs_res.momentum_x, invs_res.mass * vx_d; rtol = 5e-3)
    @test isapprox(invs_res.momentum_y, invs_res.mass * vy_d; rtol = 5e-3)

    # Potential energy scales as q^2
    invs_def = coadjoint_invariants(d_def)
    @test isapprox(invs.energy_potential / invs_def.energy_potential, q_custom^2;
        rtol = (T === Float64 ? 1e-12 : 1e-5))

    # Direct cubic Casimir check against explicit matrix trace
    U_mat = reshape(d.U, Nx * Ny, size(d, 3))
    G_ov = adjoint(U_mat) * U_mat
    A_op = G_ov * Diagonal(d.Λ)
    cubic_ref = real(tr(A_op * A_op * A_op)) / (T(48) * T(π)^4 * hbar^4)
    @test isapprox(invs.cubic_casimir, cubic_ref; rtol = (T === Float64 ? 1e-12 : 1e-5))

    # rescale_mass = true vs false when truncated
    d_full = CoadjointOrbitDistribution2D(basis, f0; rtol = zero(T), rescale_mass = false)
    d_tr_rescaled = CoadjointOrbitDistribution2D(
        basis, f0; rmax = 2, rtol = zero(T), rescale_mass = true)
    d_tr_unscaled = CoadjointOrbitDistribution2D(
        basis, f0; rmax = 2, rtol = zero(T), rescale_mass = false)
    @test isapprox(sum(d_tr_rescaled.Λ), sum(d_full.Λ); rtol = (T === Float64 ? 1e-13 :
                                                                1e-5))
    @test sum(d_tr_unscaled.Λ) < sum(d_full.Λ)

    # Negative values in f0 are clipped to zero
    f0_signed = (x, y, vx, vy) -> f0(x, y, vx, vy) - T(0.05)
    f0_clipped = (x, y, vx, vy) -> max(f0_signed(x, y, vx, vy), zero(T))
    d_signed = CoadjointOrbitDistribution2D(basis, f0_signed; rmax = 6)
    d_clipped = CoadjointOrbitDistribution2D(basis, f0_clipped; rmax = 6)
    @test all(>=(zero(T)), d_signed.Λ)
    @test isapprox(d_signed.Λ, d_clipped.Λ; rtol = (T === Float64 ? 1e-12 : 1e-5))

    # Separable constructor parity with general 2D constructor
    kx0 = T(2) * T(π) / Lx
    ky0 = T(2) * T(π) / Ly
    gx(x) = one(T) + T(0.25) * cos(kx0 * T(x))
    gy(y) = one(T) + T(0.2) * sin(ky0 * T(y))
    Fvx(vx) = exp(-T(0.5) * (T(vx) - T(0.3))^2) / sqrt(T(2) * T(π))
    Fvy(vy) = exp(-T(0.5) * (T(vy) + T(0.2))^2) / sqrt(T(2) * T(π))
    f_sep(x, y, vx, vy) = gx(x) * gy(y) * Fvx(vx) * Fvy(vy)

    d_gen = CoadjointOrbitDistribution2D(basis, f_sep; q = q_custom, rtol = T(1e-10))
    d_sep = CoadjointOrbitDistribution2D(
        basis, gx, gy, Fvx, Fvy; q = q_custom, rtol = T(1e-10))
    @test size(d_sep) == size(d_gen)
    @test isapprox(d_sep.Λ, d_gen.Λ; rtol = (T === Float64 ? 1e-11 : 1e-4))
    invs_gen = coadjoint_invariants(d_gen)
    invs_sep = coadjoint_invariants(d_sep)
    tol_sep = T === Float64 ? 1e-11 : 1e-4
    for k in (:mass, :energy_kinetic, :energy_potential, :energy,
        :momentum_x, :momentum_y, :purity_casimir, :cubic_casimir)
        @test isapprox(getfield(invs_sep, k), getfield(invs_gen, k);
            rtol = tol_sep, atol = tol_sep)
    end
    @test invs_sep.gauss_error < (T === Float64 ? 1e-13 : 1e-5)
    @test invs_sep.max_orthonormality_error < (T === Float64 ? 1e-12 : 1e-5)

    # Separable truncation keywords rx, ry and rescale_mass
    d_sep_r = CoadjointOrbitDistribution2D(
        basis, gx, gy, Fvx, Fvy; rx = 2, ry = 3, rtol = zero(T), rescale_mass = true)
    d_sep_r_un = CoadjointOrbitDistribution2D(
        basis, gx, gy, Fvx, Fvy; rx = 2, ry = 3, rtol = zero(T), rescale_mass = false)
    @test size(d_sep_r, 3) == 6
    @test isapprox(sum(d_sep_r.Λ), invs_gen.mass; rtol = (T === Float64 ? 1e-11 : 1e-5))
    @test sum(d_sep_r_un.Λ) < sum(d_sep_r.Λ)

    # Continuum 2D2V purity and cubic Casimir normalisations on 24 x 18, hbar = 1.5
    b_pur = CoadjointFourierBasis2D((zero(T), Lx), (zero(T), Ly), 24, 18; hbar = T(1.5))
    alpha_p = T(0.2)
    f_pur = _oblique_maxwellian_2d(T, Lx, Ly; alpha = alpha_p)
    d_pur = CoadjointOrbitDistribution2D(b_pur, f_pur; rtol = T(1e-10))
    invs_pur = coadjoint_invariants(d_pur)
    exact_purity = Lx * Ly * (one(T) + T(0.5) * alpha_p^2) / (T(8) * T(π))
    exact_cubic = Lx * Ly * (one(T) + T(1.5) * alpha_p^2) / (T(36) * T(π)^2)
    @test isapprox(invs_pur.purity_casimir, exact_purity; rtol = 0.01)
    @test isapprox(invs_pur.cubic_casimir, exact_cubic; rtol = 0.03)
    @test invs_pur.gauss_error < (T === Float64 ? 1e-13 : 1e-5)
    @test invs_pur.max_orthonormality_error < (T === Float64 ? 1e-12 : 1e-5)

    # Post-construction mutation of direct inputs preserves stored arrays
    U_in = copy(d.U)
    Λ_in = copy(d.Λ)
    U_snap = copy(U_in)
    Λ_snap = copy(Λ_in)
    d_dir = CoadjointOrbitDistribution2D(basis, U_in, Λ_in; q = T(1.25))
    @test d_dir.q === T(1.25)
    @test d_dir.U !== U_in
    @test d_dir.Λ !== Λ_in
    U_in .= zero(Complex{T})
    Λ_in .= T(999.0)
    @test d_dir.U == U_snap
    @test d_dir.Λ == Λ_snap

    # Direct constructor neither checks nor normalises orthonormality (stores columns unchanged)
    U_dup = zeros(Complex{T}, Nx, Ny, 2)
    U_dup[1, 1, 1] = one(Complex{T})
    U_dup[1, 1, 2] = one(Complex{T})
    d_dup = CoadjointOrbitDistribution2D(basis, U_dup, T[one(T), one(T)])
    @test d_dup.U == U_dup
    @test coadjoint_invariants(d_dup).max_orthonormality_error === one(T)

    # Ordinary translated grid remains valid and index-based factorisation phases match FFT convention
    shift_x = T(100.0)
    shift_y = T(-50.0)
    b_tr = CoadjointFourierBasis2D(
        (shift_x, shift_x + Lx), (shift_y, shift_y + Ly), Nx, Ny; hbar)
    vx_nyq = b_tr.vx[Nx ÷ 2 + 1]
    vy_zero = b_tr.vy[1]
    f_nyq = (x, y, vx, vy) -> (vx == vx_nyq && vy == vy_zero) ? one(T) : zero(T)
    d_nyq_gen = CoadjointOrbitDistribution2D(b_tr, f_nyq; rtol = T(1e-10))
    d_nyq_sep = CoadjointOrbitDistribution2D(b_tr, _ -> one(T), _ -> one(T),
        vx -> vx == vx_nyq ? one(T) : zero(T), vy -> vy == vy_zero ? one(T) : zero(T);
        rtol = T(1e-10))
    for d_nyq in (d_nyq_gen, d_nyq_sep)
        @test size(d_nyq, 3) == 1
        Uk_nyq = VlasovMethods.FFTW.fft(d_nyq.U, (1, 2))
        @test abs(Uk_nyq[1, 1, 1]) <= 8 * eps(T) * sqrt(T(Nx * Ny))
        @test isapprox(abs(Uk_nyq[Nx ÷ 2 + 1, 1, 1]), sqrt(T(Nx * Ny)); rtol = 8 * eps(T))
    end

    # Extreme-scale purity_casimir and cubic_casimir avoid premature Λ^2 / Λ^3 overflow
    b_sc = CoadjointFourierBasis2D(
        (zero(T), T(4.0)), (zero(T), T(4.0)), 4, 4; hbar = T === Float32 ? T(1.0f10) :
                                                           T(1.0e100))
    U_unit = zeros(Complex{T}, 4, 4, 1)
    U_unit[1, 1, 1] = one(Complex{T})
    Λ_big = T === Float32 ? T[1.0f20] : T[1.0e200]
    d_big = CoadjointOrbitDistribution2D(b_sc, U_unit, Λ_big)
    invs_big = coadjoint_invariants(d_big)
    Λ_b = big(Λ_big[1])
    h_b = big(b_sc.hbar)
    pur_ref = T(Λ_b^2 / (8 * big(π)^2 * h_b^2))
    cub_ref = T(Λ_b^3 / (48 * big(π)^4 * h_b^4))
    @test isfinite(invs_big.purity_casimir)
    @test isfinite(invs_big.cubic_casimir)
    @test isapprox(invs_big.purity_casimir, pur_ref; rtol = (T === Float64 ? 1e-13 : 1e-5))
    @test isapprox(invs_big.cubic_casimir, cub_ref; rtol = (T === Float64 ? 1e-13 : 1e-5))

    # Extreme domain where Lx * Ly overflows T while (mass / Lx) / Ly is finite and O(0.1)
    L_nb = T === Float32 ? T(3.0f19) : T(2.0e154)
    Λ_nb = T === Float32 ? T[T(1.0f38)] : T[T(1.0e308)]
    @test isinf(L_nb * L_nb)
    b_nb = CoadjointFourierBasis2D((zero(T), L_nb), (zero(T), L_nb), 4, 4; hbar = one(T))
    U_nb = zeros(Complex{T}, 4, 4, 1)
    U_nb[1, 1, 1] = T(0.6)
    U_nb[2, 2, 1] = T(0.8)
    d_nb = CoadjointOrbitDistribution2D(b_nb, U_nb, Λ_nb)
    invs_nb = coadjoint_invariants(d_nb)
    @test isfinite(invs_nb.gauss_error)
    @test invs_nb.gauss_error < (T === Float64 ? 1e-13 : 1e-5)

    # Basis with finite Tx, Ty whose sum Tx[3] + Ty[3] overflows T: coadjoint_invariants stays exact
    h_tt = T === Float32 ? T(6.0f18) : T(5.0e153)
    b_tt = CoadjointFourierBasis2D((zero(T), T(4.0)), (zero(T), T(4.0)), 4, 4; hbar = h_tt)
    @test isinf(b_tt.Tx[3] + b_tt.Ty[3])
    d_tt0 = CoadjointOrbitDistribution2D(b_tt, U_nb, T[zero(T)])
    invs_tt0 = coadjoint_invariants(d_tt0)
    @test invs_tt0.energy_kinetic === zero(T)
    @test isfinite(invs_tt0.energy)
    Λ_tt = T[T(1e-10)]
    d_tt1 = CoadjointOrbitDistribution2D(b_tt, U_nb, Λ_tt)
    invs_tt1 = coadjoint_invariants(d_tt1)
    @test isfinite(invs_tt1.energy_kinetic)
    Uk_tt = _dft2d_big(U_nb[:, :, 1])
    ek_ref_big = zero(BigFloat)
    for j in 1:4, i in 1:4

        ek_ref_big += (big(Λ_tt[1]) / BigFloat(16)) * abs2(Uk_tt[i, j]) *
                      (big(b_tt.Tx[i]) + big(b_tt.Ty[j]))
    end
    @test isapprox(invs_tt1.energy_kinetic, T(ek_ref_big);
        rtol = (T === Float64 ? 1e-13 : 1e-5))
end

@testset "CoadjointOrbitDistribution2D validation guards and zero distribution, $T" for T in (
    Float64, Float32)
    Lx, Ly = T(4.0), T(6.0)
    Nx, Ny = 4, 6
    basis = CoadjointFourierBasis2D(Lx, Ly, Nx, Ny; hbar = one(T))
    U_ok = zeros(Complex{T}, Nx, Ny, 2)
    U_ok[1, 1, 1] = one(Complex{T})
    U_ok[2, 1, 2] = one(Complex{T})
    Λ_ok = T[one(T), T(0.5)]

    # Array shape mismatches -> DimensionMismatch
    @test_throws r"^DimensionMismatch: CoadjointOrbitDistribution2D: U has spatial size" CoadjointOrbitDistribution2D(
        basis, zeros(Complex{T}, Nx + 1, Ny, 2), Λ_ok)
    @test_throws r"^DimensionMismatch: CoadjointOrbitDistribution2D: U has spatial size" CoadjointOrbitDistribution2D(
        basis, zeros(Complex{T}, Nx, Ny + 1, 2), Λ_ok)
    @test_throws r"^DimensionMismatch: CoadjointOrbitDistribution2D: Λ has length" CoadjointOrbitDistribution2D(
        basis, U_ok, T[one(T)])

    # Rank out of bounds -> ArgumentError
    @test_throws r"^ArgumentError: CoadjointOrbitDistribution2D" CoadjointOrbitDistribution2D(
        basis, zeros(Complex{T}, Nx, Ny, 0), T[])
    @test_throws r"^ArgumentError: CoadjointOrbitDistribution2D" CoadjointOrbitDistribution2D(
        basis, zeros(Complex{T}, Nx, Ny, Nx * Ny + 1), ones(T, Nx * Ny + 1))

    # Invalid q
    for bad_q in (zero(T), -zero(T), T(NaN), T(Inf), -T(Inf), true, false)
        @test_throws r"^ArgumentError: CoadjointOrbitDistribution2D" CoadjointOrbitDistribution2D(
            basis, U_ok, Λ_ok; q = bad_q)
    end

    # Negative or non-finite Λ, non-finite U, and Bool entries in U / Λ
    for bad_Λ in (T[-one(T), one(T)], T[T(NaN), one(T)], T[T(Inf), one(T)],
        T[-T(Inf), one(T)], Bool[true, false], Real[true, one(T)])
        @test_throws r"^ArgumentError: CoadjointOrbitDistribution2D" CoadjointOrbitDistribution2D(
            basis, U_ok, bad_Λ)
    end
    @test_throws r"^ArgumentError: CoadjointOrbitDistribution2D" CoadjointOrbitDistribution2D(
        basis, falses(Nx, Ny, 2), Λ_ok)
    @test_throws r"^ArgumentError: CoadjointOrbitDistribution2D" CoadjointOrbitDistribution2D(
        basis, fill(Complex(true, false), Nx, Ny, 2), Λ_ok)
    U_any_bool = Array{Number, 3}(copy(U_ok))
    U_any_bool[1, 1, 1] = true
    @test_throws r"^ArgumentError: CoadjointOrbitDistribution2D" CoadjointOrbitDistribution2D(
        basis, U_any_bool, Λ_ok)
    for bad_val in (Complex{T}(T(NaN), zero(T)), Complex{T}(T(Inf), zero(T)),
        Complex{T}(zero(T), -T(Inf)))
        U_bad = copy(U_ok)
        U_bad[1, 1, 1] = bad_val
        @test_throws r"^ArgumentError: CoadjointOrbitDistribution2D" CoadjointOrbitDistribution2D(
            basis, U_bad, Λ_ok)
    end

    # 0-based OffsetArray rejected with ArgumentError
    U_off = OffsetArray(copy(U_ok), 0:(Nx - 1), 0:(Ny - 1), 0:1)
    Λ_off = OffsetArray(copy(Λ_ok), 0:1)
    @test_throws r"^ArgumentError: offset arrays are not supported" CoadjointOrbitDistribution2D(
        basis, U_off, Λ_ok)
    @test_throws r"^ArgumentError: offset arrays are not supported" CoadjointOrbitDistribution2D(
        basis, U_ok, Λ_off)

    # Identically zero and everywhere-negative f0 -> rank 1 with Λ == [0] and unit orbital
    for f_zero in ((x, y, vx, vy) -> zero(T), (x, y, vx, vy) -> -one(T))
        dz = CoadjointOrbitDistribution2D(basis, f_zero)
        @test size(dz) == (Nx, Ny, 1)
        @test dz.Λ == T[zero(T)]
        invs_z = coadjoint_invariants(dz)
        @test invs_z.mass === zero(T)
        @test invs_z.energy === zero(T)
        @test invs_z.purity_casimir === zero(T)
        @test invs_z.cubic_casimir === zero(T)
        @test invs_z.gauss_error === zero(T)
        @test invs_z.max_orthonormality_error === zero(T)
    end

    # Separable zero factor and product underflow
    dz_sep = CoadjointOrbitDistribution2D(
        basis, _ -> zero(T), _ -> one(T), _ -> one(T), _ -> one(T))
    @test size(dz_sep) == (Nx, Ny, 1)
    @test dz_sep.Λ == T[zero(T)]
    tiny_g = T === Float32 ? T(1.0f-25) : T(1.0e-170)
    dz_sep_uf = CoadjointOrbitDistribution2D(
        basis, _ -> tiny_g, _ -> tiny_g, _ -> one(T), _ -> one(T); rx = 2, ry = 2)
    @test size(dz_sep_uf) == (Nx, Ny, 1)
    @test dz_sep_uf.Λ == T[zero(T)]

    # Non-finite or Bool f0 and invalid kwargs in general and separable constructors
    for bad_f in ((x, y, vx, vy) -> T(NaN), (x, y, vx, vy) -> T(Inf),
        (x, y, vx, vy) -> -T(Inf), (x, y, vx, vy) -> true)
        @test_throws r"^ArgumentError: CoadjointOrbitDistribution2D" CoadjointOrbitDistribution2D(
            basis, bad_f)
    end
    f_ok(x, y, vx, vy) = one(T)
    for bad_rmax in (-1, 0, Nx * Ny + 1, true, false)
        @test_throws r"^ArgumentError: CoadjointOrbitDistribution2D" CoadjointOrbitDistribution2D(
            basis, f_ok; rmax = bad_rmax)
    end
    for bad_rtol in (-T(1e-6), T(NaN), T(Inf), -T(Inf))
        @test_throws r"^ArgumentError: CoadjointOrbitDistribution2D" CoadjointOrbitDistribution2D(
            basis, f_ok; rtol = bad_rtol)
    end
    @test_throws r"^ArgumentError: CoadjointOrbitDistribution2D" CoadjointOrbitDistribution2D(
        basis, f_ok; q = zero(T))

    # Separable constructor guards
    ok1(z) = one(T)
    nan1(z) = T(NaN)
    bool1(z) = true
    for bad1 in (nan1, bool1)
        @test_throws r"^ArgumentError: CoadjointOrbitDistribution2D" CoadjointOrbitDistribution2D(
            basis, bad1, ok1, ok1, ok1)
        @test_throws r"^ArgumentError: CoadjointOrbitDistribution2D" CoadjointOrbitDistribution2D(
            basis, ok1, bad1, ok1, ok1)
        @test_throws r"^ArgumentError: CoadjointOrbitDistribution2D" CoadjointOrbitDistribution2D(
            basis, ok1, ok1, bad1, ok1)
        @test_throws r"^ArgumentError: CoadjointOrbitDistribution2D" CoadjointOrbitDistribution2D(
            basis, ok1, ok1, ok1, bad1)
    end
    for bad_rx in (0, -1, Nx + 1, true, false)
        @test_throws r"^ArgumentError: CoadjointOrbitDistribution2D" CoadjointOrbitDistribution2D(
            basis, ok1, ok1, ok1, ok1; rx = bad_rx)
    end
    for bad_ry in (0, -1, Ny + 1, true, false)
        @test_throws r"^ArgumentError: CoadjointOrbitDistribution2D" CoadjointOrbitDistribution2D(
            basis, ok1, ok1, ok1, ok1; ry = bad_ry)
    end
    @test_throws r"^ArgumentError: CoadjointOrbitDistribution2D" CoadjointOrbitDistribution2D(
        basis, ok1, ok1, ok1, ok1; rtol = -one(T))
    @test_throws r"^ArgumentError: CoadjointOrbitDistribution2D" CoadjointOrbitDistribution2D(
        basis, ok1, ok1, ok1, ok1; q = zero(T))

    # Rebound wrong-shape field throws DimensionMismatch in coadjoint_invariants
    d_mut = CoadjointOrbitDistribution2D(basis, U_ok, Λ_ok)
    d_mut.Λ = T[one(T)]
    @test_throws r"^DimensionMismatch: coadjoint_invariants: d\.Λ has length" coadjoint_invariants(d_mut)
end

@testset "CoadjointWorkspace and step-time validation guards, $T" for T in (Float64, Float32)
    other_T = T === Float64 ? Float32 : Float64
    Lx, Ly = T(4π), T(3π)
    Nx, Ny = 8, 6
    hbar = T(1.0)
    q = -T(1.5)
    basis = CoadjointFourierBasis2D((zero(T), Lx), (zero(T), Ly), Nx, Ny; hbar)
    f0 = _oblique_maxwellian_2d(T, Lx, Ly; alpha = T(0.2))
    d = CoadjointOrbitDistribution2D(basis, f0; q, rmax = 4)
    R = size(d, 3)

    ws = CoadjointWorkspace(d)
    @test ws isa CoadjointWorkspace{T, CoadjointFourierBasis2D{T}}
    @test isconcretetype(typeof(ws))
    @test all(f -> isconcretetype(fieldtype(typeof(ws), f)), fieldnames(typeof(ws)))
    @test all(f -> isconcretetype(fieldtype(typeof(ws.data), f)), fieldnames(typeof(ws.data)))
    @test ws.basis === basis
    @test ws.rank === R
    @test ws.data.q === q

    # Direct 2D workspace constructor guards
    for bad_r in (-1, 0, Nx * Ny + 1, true, false)
        @test_throws r"^ArgumentError: CoadjointWorkspace" CoadjointWorkspace(basis, bad_r)
    end
    for bad_q in (zero(T), T(NaN), T(Inf), true)
        @test_throws r"^ArgumentError: CoadjointWorkspace" CoadjointWorkspace(
            basis, 2; q = bad_q)
    end

    method = CoadjointSplitting(2)
    U_before = copy(d.U)

    # Cross-dimension workspace rejection (both directions)
    fb1 = CoadjointFourierBasis((zero(T), Lx), Nx; hbar)
    sb1 = CoadjointSplineBasis((zero(T), Lx), Nx, 3; hbar)
    ws_1d_f = CoadjointWorkspace(fb1, R)
    ws_1d_s = CoadjointWorkspace(sb1, R)
    @test_throws r"^ArgumentError: coadjoint_step!: workspace basis kind" coadjoint_step!(
        d, method, ws_1d_f, T(0.1))
    @test d.U == U_before
    @test_throws r"^ArgumentError: coadjoint_step!: workspace basis kind" coadjoint_step!(
        d, method, ws_1d_s, zero(T))
    @test d.U == U_before

    # Passing 2D workspace to 1D Fourier and Spline distributions throws ArgumentError
    d1_f = CoadjointOrbitDistribution(
        fb1, (x, v) -> exp(-T(0.5) * T(v)^2) / sqrt(T(2π)); rmax = R)
    d1_s = CoadjointOrbitDistribution(
        sb1, (x, v) -> exp(-T(0.5) * T(v)^2) / sqrt(T(2π)); rmax = R)
    @test_throws r"^ArgumentError: coadjoint_step!: workspace basis kind" coadjoint_step!(
        d1_f, method, ws, T(0.1))
    @test_throws r"^ArgumentError: coadjoint_step!: workspace basis kind" coadjoint_step!(
        d1_s, method, ws, T(0.1))

    # Wrong element type
    b_other_T = CoadjointFourierBasis2D(
        (zero(other_T), other_T(Lx)), (zero(other_T), other_T(Ly)),
        Nx, Ny; hbar = other_T(hbar))
    ws_other_T = CoadjointWorkspace(b_other_T, R; q = other_T(q))
    @test_throws r"^ArgumentError: coadjoint_step!: workspace element type" coadjoint_step!(
        d, method, ws_other_T, T(0.1))
    @test d.U == U_before

    # Wrong (Nx, Ny)
    for (nx2, ny2) in ((Nx + 2, Ny), (Nx, Ny + 2))
        ws_sz = CoadjointWorkspace(
            CoadjointFourierBasis2D((zero(T), Lx), (zero(T), Ly), nx2, ny2; hbar), R; q)
        @test_throws r"^ArgumentError: coadjoint_step!: workspace grid size" coadjoint_step!(
            d, method, ws_sz, T(0.1))
        @test d.U == U_before
    end

    # Wrong x_domain and y_domain
    ws_xdom = CoadjointWorkspace(
        CoadjointFourierBasis2D((-Lx / T(2), Lx / T(2)), (zero(T), Ly), Nx, Ny; hbar), R; q)
    @test_throws r"^ArgumentError: coadjoint_step!: workspace x_domain" coadjoint_step!(
        d, method, ws_xdom, T(0.1))
    @test d.U == U_before

    ws_ydom = CoadjointWorkspace(
        CoadjointFourierBasis2D((zero(T), Lx), (zero(T), T(2) * Ly), Nx, Ny; hbar), R; q)
    @test_throws r"^ArgumentError: coadjoint_step!: workspace y_domain" coadjoint_step!(
        d, method, ws_ydom, T(0.1))
    @test d.U == U_before

    # Wrong hbar
    ws_h = CoadjointWorkspace(
        CoadjointFourierBasis2D((zero(T), Lx), (zero(T), Ly), Nx, Ny; hbar = T(1.5) * hbar),
        R; q)
    @test_throws r"^ArgumentError: coadjoint_step!: workspace hbar" coadjoint_step!(
        d, method, ws_h, T(0.1))
    @test d.U == U_before

    # Wrong charge q
    ws_q = CoadjointWorkspace(basis, R; q = -q)
    @test_throws r"^ArgumentError: coadjoint_step!: workspace charge q" coadjoint_step!(
        d, method, ws_q, T(0.1))
    @test d.U == U_before

    # Wrong rank
    ws_r = CoadjointWorkspace(basis, R == 1 ? 2 : R - 1; q)
    @test_throws r"^ArgumentError: coadjoint_step!: workspace rank" coadjoint_step!(
        d, method, ws_r, T(0.1))
    @test d.U == U_before

    # Non-finite τ
    for bad_τ in (T(NaN), T(Inf), -T(Inf))
        @test_throws r"^ArgumentError: the step τ is not finite" coadjoint_step!(
            d, method, ws, bad_τ)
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

    # Non-finite d.U, non-finite d.Λ, negative d.Λ
    d_bad_U = CoadjointOrbitDistribution2D(basis, d.U, d.Λ; q)
    d_bad_U.U[1, 1, 1] = Complex{T}(T(NaN), zero(T))
    @test_throws r"^ArgumentError: coadjoint_step!: d\.U" coadjoint_step!(
        d_bad_U, method, ws, T(0.1))

    d_bad_Λ = CoadjointOrbitDistribution2D(basis, d.U, d.Λ; q)
    d_bad_Λ.Λ[1] = T(Inf)
    @test_throws r"^ArgumentError: coadjoint_step!: d\.Λ contains non-finite" coadjoint_step!(
        d_bad_Λ, method, ws, T(0.1))
    d_bad_Λ.Λ[1] = -T(1e-3)
    @test_throws r"^ArgumentError: coadjoint_step!: d\.Λ entries must be non-negative" coadjoint_step!(
        d_bad_Λ, method, ws, T(0.1))

    # Rebound wrong shape throws DimensionMismatch
    d_bad_sh = CoadjointOrbitDistribution2D(basis, d.U, d.Λ; q)
    d_bad_sh.U = zeros(Complex{T}, Nx + 1, Ny, R)
    @test_throws r"^DimensionMismatch: coadjoint_step!: d\.U has spatial size" coadjoint_step!(
        d_bad_sh, method, ws, T(0.1))

    # Zero step is a no-op returning d
    for zτ in (zero(T), -zero(T))
        ret = coadjoint_step!(d, method, ws, zτ)
        @test ret === d
        @test d.U == U_before
    end

    # 3-argument convenience form agrees with 4-argument form and moves state
    d3 = CoadjointOrbitDistribution2D(basis, d.U, d.Λ; q)
    d4 = CoadjointOrbitDistribution2D(basis, d.U, d.Λ; q)
    coadjoint_step!(d3, method, T(0.1))
    coadjoint_step!(d4, method, ws, T(0.1))
    @test norm(d3.U - U_before) > T(1e-3)
    @test isapprox(d3.U, d4.U; rtol = (T === Float64 ? 1e-13 : 1e-5))
end

@testset "2D2V coadjoint_step!: conservation, reversibility, temporal order, and 2D2V→1D1V reduction, $T" for T in (
    Float64, Float32)
    Lx, Ly = T(4π), T(3π)
    Nx, Ny = 8, 6
    hbar = T(1.0)
    q = -T(1.5)
    basis = CoadjointFourierBasis2D((zero(T), Lx), (zero(T), Ly), Nx, Ny; hbar)
    f0 = _oblique_maxwellian_2d(
        T, Lx, Ly; alpha = T(0.25), vx_drift = T(0.2), vy_drift = -T(0.15))
    d0 = CoadjointOrbitDistribution2D(basis, f0; q, rmax = 6)
    invs0 = coadjoint_invariants(d0)

    tol_cons = T === Float64 ? 1e-12 : 1e-4
    tol_rev = T === Float64 ? 1e-12 : 1e-5
    tol_gauss = T === Float64 ? 1e-13 : 1e-5

    for ord in (2, 4)
        method = CoadjointSplitting(ord)
        d = CoadjointOrbitDistribution2D(basis, d0.U, d0.Λ; q)
        ws = CoadjointWorkspace(d)
        dt = T(0.1)

        # Forward 1 step then backward 1 step
        coadjoint_step!(d, method, ws, dt)
        @test norm(d.U - d0.U) > T(1e-3)
        coadjoint_step!(d, method, ws, -dt)
        @test maximum(abs, d.U - d0.U) < tol_rev

        # 10 forward steps: exact Casimirs, mass, orthonormality, Gauss's law
        d_run = CoadjointOrbitDistribution2D(basis, d0.U, d0.Λ; q)
        for _ in 1:10
            coadjoint_step!(d_run, method, ws, dt)
        end
        invs_end = coadjoint_invariants(d_run)
        @test isapprox(invs_end.mass, invs0.mass; rtol = tol_cons)
        @test isapprox(invs_end.purity_casimir, invs0.purity_casimir; rtol = tol_cons)
        @test isapprox(invs_end.cubic_casimir, invs0.cubic_casimir; rtol = tol_cons)
        @test invs_end.max_orthonormality_error < tol_rev
        @test invs_end.gauss_error < tol_gauss
        @test abs(invs_end.energy - invs0.energy) / abs(invs0.energy) <
              (ord == 2 ? T(5e-2) : T(5e-3))

        # 10 backward steps recover d0.U
        for _ in 1:10
            coadjoint_step!(d_run, method, ws, -dt)
        end
        @test maximum(abs, d_run.U - d0.U) < 10 * tol_rev
    end

    # Momentum is conserved on a velocity-resolved grid (|v| up to 9 in x and 12 in y); on the
    # 8×6 grid above, the Maxwellian tail wraps across the Brillouin zone and momentum drifts
    b_mom = CoadjointFourierBasis2D((zero(T), Lx), (zero(T), Ly), 24, 24; hbar = T(1.5))
    d_mom0 = CoadjointOrbitDistribution2D(b_mom, f0; q, rmax = 6)
    invs_mom0 = coadjoint_invariants(d_mom0)
    for ord in (2, 4)
        d_mom = CoadjointOrbitDistribution2D(b_mom, d_mom0.U, d_mom0.Λ; q)
        ws_mom = CoadjointWorkspace(d_mom)
        for _ in 1:10
            coadjoint_step!(d_mom, CoadjointSplitting(ord), ws_mom, T(0.1))
        end
        @test norm(d_mom.U - d_mom0.U) > T(1e-3)
        invs_mom = coadjoint_invariants(d_mom)
        @test abs(invs_mom.momentum_x - invs_mom0.momentum_x) <= tol_cons * invs_mom0.mass
        @test abs(invs_mom.momentum_y - invs_mom0.momentum_y) <= tol_cons * invs_mom0.mass
    end

    # Temporal convergence orders in Float64: Strang 2.0 ± 0.15, Yoshida 4.0 ± 0.25
    if T === Float64
        T_end = 0.4
        # Fine Yoshida reference
        d_ref = CoadjointOrbitDistribution2D(basis, d0.U, d0.Λ; q)
        ws_ref = CoadjointWorkspace(d_ref)
        m4 = CoadjointSplitting(4)
        n_ref = 80
        dt_ref = T_end / n_ref
        for _ in 1:n_ref
            coadjoint_step!(d_ref, m4, ws_ref, dt_ref)
        end

        function step_err(ord::Int, nsteps::Int)
            d_t = CoadjointOrbitDistribution2D(basis, d0.U, d0.Λ; q)
            ws_t = CoadjointWorkspace(d_t)
            m = CoadjointSplitting(ord)
            dt_t = T_end / nsteps
            for _ in 1:nsteps
                coadjoint_step!(d_t, m, ws_t, dt_t)
            end
            return norm(d_t.U - d_ref.U) / norm(d_ref.U)
        end

        e2_a = step_err(2, 2)
        e2_b = step_err(2, 4)
        e2_c = step_err(2, 8)
        ord2_ab = log2(e2_a / e2_b)
        ord2_bc = log2(e2_b / e2_c)
        @test 1.85 <= ord2_ab <= 2.15
        @test 1.85 <= ord2_bc <= 2.15

        e4_a = step_err(4, 1)
        e4_b = step_err(4, 2)
        e4_c = step_err(4, 4)
        ord4_ab = log2(e4_a / e4_b)
        ord4_bc = log2(e4_b / e4_c)
        @test 3.75 <= ord4_ab <= 4.25
        @test 3.75 <= ord4_bc <= 4.25
    end

    # 2D2V -> 1D1V axis-aligned Landau reduction
    Lx_l = T(4π)
    Ly_l = T(2π)
    Nx_l, Ny_l = 12, 6
    hbar_l = one(T)
    b1 = CoadjointFourierBasis((zero(T), Lx_l), Nx_l; hbar = hbar_l)
    b2 = CoadjointFourierBasis2D(
        (zero(T), Lx_l), (zero(T), Ly_l), Nx_l, Ny_l; hbar = hbar_l)
    kx_l = T(2) * T(π) / Lx_l
    f1d(x, vx) = (one(T) + T(0.15) * cos(kx_l * T(x))) *
                 exp(-T(0.5) * T(vx)^2) / sqrt(T(2) * T(π))
    # Normalise discrete vy Maxwellian so ∑ hvy * Fvy == 1 to machine precision
    vy_norm = b2.hvy * sum(vy -> exp(-T(0.5) * vy^2), b2.vy)
    fvy_norm(vy) = exp(-T(0.5) * T(vy)^2) / vy_norm
    f2d_aligned(x, y, vx, vy) = f1d(x, vx) * fvy_norm(vy)

    d1 = CoadjointOrbitDistribution(b1, f1d; rtol = T(1e-10))
    d2 = CoadjointOrbitDistribution2D(b2, f2d_aligned; q = -one(T), rtol = T(1e-10))
    ws1 = CoadjointWorkspace(d1)
    ws2 = CoadjointWorkspace(d2)
    m4 = CoadjointSplitting(4)
    dt_l = T(0.05)

    # Float32 rounding over 72x72 vs 12x12 SVD + 10 Yoshida-4 steps accumulates ~1e-5 relative drift
    tol_red = T === Float64 ? 1e-5 : 1e-4
    for step in 0:10
        i1 = coadjoint_invariants(d1)
        i2 = coadjoint_invariants(d2)
        @test isapprox(i2.energy_potential / Ly_l, i1.energy_potential; rtol = tol_red)
        @test isapprox(i2.mass / Ly_l, i1.mass; rtol = tol_red)
        if step < 10
            coadjoint_step!(d1, m4, ws1, dt_l)
            coadjoint_step!(d2, m4, ws2, dt_l)
        end
    end

    # Non-unit q = -2 vs q = -1 produces distinct potential energy evolution (kills dropping q^2)
    d2_q1 = CoadjointOrbitDistribution2D(b2, f2d_aligned; q = -one(T), rtol = T(1e-10))
    d2_q2 = CoadjointOrbitDistribution2D(b2, f2d_aligned; q = -T(2.0), rtol = T(1e-10))
    ws_q1 = CoadjointWorkspace(d2_q1)
    ws_q2 = CoadjointWorkspace(d2_q2)
    for _ in 1:8
        coadjoint_step!(d2_q1, m4, ws_q1, T(0.1))
        coadjoint_step!(d2_q2, m4, ws_q2, T(0.1))
    end
    ep_q1 = coadjoint_invariants(d2_q1).energy_potential
    ep_q2 = coadjoint_invariants(d2_q2).energy_potential
    @test abs(ep_q2 / T(4.0) - ep_q1) / ep_q1 > T(0.05)

    # Oblique 45-degree 1D-in-2D Landau reduction: |k| = sqrt(2) * (2π / L) = 0.5
    L_ob = T(4π) * sqrt(T(2))
    hbar_ob = T(2.0)
    b_ob = CoadjointFourierBasis2D((zero(T), L_ob), (zero(T), L_ob), 12, 12; hbar = hbar_ob)
    b1_ob = CoadjointFourierBasis((zero(T), Lx_l), 12; hbar = hbar_ob)
    k_ob = T(2) * T(π) / L_ob
    f_ob(x, y, vx, vy) = (one(T) + T(0.15) * cos(k_ob * (T(x) + T(y)))) *
                         exp(-T(0.5) * (T(vx)^2 + T(vy)^2)) / (T(2) * T(π))
    d_ob = CoadjointOrbitDistribution2D(b_ob, f_ob; q = -one(T), rtol = T(1e-10))
    d1_ob = CoadjointOrbitDistribution(b1_ob, f1d; rtol = T(1e-10))
    ws_ob = CoadjointWorkspace(d_ob)
    ws1_ob = CoadjointWorkspace(d1_ob)
    for _ in 1:6
        coadjoint_step!(d_ob, m4, ws_ob, T(0.05))
        coadjoint_step!(d1_ob, m4, ws1_ob, T(0.05))
    end
    ep_ob_dens = coadjoint_invariants(d_ob).energy_potential / (L_ob * L_ob)
    ep_1d_dens = coadjoint_invariants(d1_ob).energy_potential / Lx_l
    @test isapprox(ep_ob_dens, ep_1d_dens; rtol = 5e-3)
end

@testset "2D2V coadjoint_step!: 0 B warm allocation, phase scaling, and overflow rollback, $T" for T in (
    Float64, Float32)
    Lx, Ly = T(4π), T(3π)
    Nx, Ny = 8, 6
    basis = CoadjointFourierBasis2D((zero(T), Lx), (zero(T), Ly), Nx, Ny; hbar = one(T))
    f0 = _oblique_maxwellian_2d(T, Lx, Ly; alpha = T(0.2))
    d = CoadjointOrbitDistribution2D(basis, f0; rmax = 4)
    ws = CoadjointWorkspace(d)

    # Control verifies allocation helper sees allocations
    @test _alloc_control(d.Λ) > 0
    # skipped where a run forces --check-bounds=yes
    if Base.JLOptions().check_bounds != 1
        for ord in (2, 4)
            @test _alloc_coadjoint_2d_step(d, CoadjointSplitting(ord), ws, T(0.05)) == 0
        end
    end

    # Scaled kinetic phase safety (overflow of τ_kin / hbar) in both Float64 and Float32
    hbar_ko = T === Float32 ? T(1.0f-21) : T(1.0e-160)
    L_ko = T === Float32 ? T(0.02f0) : T(1.0e-6)
    τ_ko = T === Float32 ? T(2.0f18) : T(2.0e149)
    b_ko = CoadjointFourierBasis2D((zero(T), L_ko), (zero(T), L_ko), 4, 4; hbar = hbar_ko)
    U_ko = zeros(Complex{T}, 4, 4, 1)
    U_ko[1, 1, 1] = Complex{T}(T(0.6), zero(T))
    U_ko[2, 3, 1] = Complex{T}(T(0.8), zero(T))
    d_ko = CoadjointOrbitDistribution2D(b_ko, U_ko, T[zero(T)])
    ws_ko = CoadjointWorkspace(d_ko)
    @test isinf((T(0.5) * τ_ko) / hbar_ko)
    coadjoint_step!(d_ko, CoadjointSplitting(2), ws_ko, τ_ko)
    @test all(isfinite, d_ko.U)
    @test norm(d_ko.U - U_ko) > T(0.1)
    Uk_ko_ref = _dft2d_big(U_ko[:, :, 1])
    for j in 1:4, i in 1:4

        θ = -(big(τ_ko) * (big(b_ko.Tx[i]) + big(b_ko.Ty[j]))) / big(hbar_ko)
        Uk_ko_ref[i, j] *= cis(θ)
    end
    U_ko_ref = Complex{T}.(_idft2d_big(Uk_ko_ref))
    @test norm(d_ko.U[:, :, 1] - U_ko_ref) / norm(U_ko_ref) < (T === Float64 ? 1e-11 : 1e-4)

    # Scaled kinetic phase safety (subnormal and zero underflow of τ_kin / hbar) in Float64 and Float32
    L_ku = T(2) * T(π) / T(3.9)
    hbar_ku = T === Float32 ? T(1.0f18) : T(1.0e152)
    τ_ku_sub = T === Float32 ? T(2.2f-27) : T(2.2e-171)
    τ_ku_zero = T === Float32 ? T(1.0f-27) : T(4.0e-172)
    b_ku = CoadjointFourierBasis2D((zero(T), L_ku), (zero(T), L_ku), 8, 8; hbar = hbar_ku)
    U_ku = zeros(Complex{T}, 8, 8, 1)
    U_ku[1, 1, 1] = Complex{T}(T(0.6), zero(T))
    U_ku[5, 5, 1] = Complex{T}(T(0.8), zero(T))
    s_ku_sub = (T(0.5) * τ_ku_sub) / hbar_ku
    s_ku_zero = (T(0.5) * τ_ku_zero) / hbar_ku
    @test zero(T) < abs(s_ku_sub) < floatmin(T)
    @test iszero(s_ku_zero)
    d_ku1 = CoadjointOrbitDistribution2D(b_ku, U_ku, T[zero(T)])
    ws_ku = CoadjointWorkspace(d_ku1)
    coadjoint_step!(d_ku1, CoadjointSplitting(2), ws_ku, τ_ku_sub)
    Uk_ku1_ref = _dft2d_big(U_ku[:, :, 1])
    for j in 1:8, i in 1:8

        θ = -(big(τ_ku_sub) * (big(b_ku.Tx[i]) + big(b_ku.Ty[j]))) / big(hbar_ku)
        Uk_ku1_ref[i, j] *= cis(θ)
    end
    im_ku1_ref = imag.(Complex{T}.(_idft2d_big(Uk_ku1_ref)))
    @test norm(imag.(d_ku1.U[:, :, 1]) - im_ku1_ref) / norm(im_ku1_ref) <= 8 * eps(T)
    d_ku2 = CoadjointOrbitDistribution2D(b_ku, U_ku, T[zero(T)])
    coadjoint_step!(d_ku2, CoadjointSplitting(2), ws_ku, τ_ku_zero)
    Uk_ku2_ref = _dft2d_big(U_ku[:, :, 1])
    for j in 1:8, i in 1:8

        θ = -(big(τ_ku_zero) * (big(b_ku.Tx[i]) + big(b_ku.Ty[j]))) / big(hbar_ku)
        Uk_ku2_ref[i, j] *= cis(θ)
    end
    im_ku2_ref = imag.(Complex{T}.(_idft2d_big(Uk_ku2_ref)))
    @test norm(imag.(d_ku2.U[:, :, 1])) > zero(T)
    @test norm(imag.(d_ku2.U[:, :, 1]) - im_ku2_ref) / norm(im_ku2_ref) <= 8 * eps(T)

    # Per-axis kinetic phase safety when Tx[3] + Ty[3] == Inf while Tx, Ty and scaled phases are finite
    h_tt = T === Float32 ? T(6.0f18) : T(5.0e153)
    b_tt = CoadjointFourierBasis2D((zero(T), T(4.0)), (zero(T), T(4.0)), 4, 4; hbar = h_tt)
    @test isinf(b_tt.Tx[3] + b_tt.Ty[3])
    d_tt = CoadjointOrbitDistribution2D(b_tt, U_ko, T[zero(T)])
    ws_tt = CoadjointWorkspace(d_tt)
    coadjoint_step!(d_tt, CoadjointSplitting(2), ws_tt, T(0.1))
    @test all(isfinite, d_tt.U)
    @test norm(d_tt.U - U_ko) > T(0.1)

    # Per-axis kinetic phase fallback when fast_scale is active and -(s * t) overflows while exact phase is finite
    hbar_kb = T === Float32 ? T(1.038f0) : T(1.119)
    L_kb = T === Float32 ? T(9.419396f-10) : T(6.445176923280785e-61)
    τ_kb = T === Float32 ? T(2.9470564f19) : T(6.761692474103496e186)
    s_kb = (T(0.5) * τ_kb) / hbar_kb
    @test isfinite(T(0.5) * τ_kb) && abs(T(0.5) * τ_kb) >= floatmin(T)
    @test isfinite(s_kb) && abs(s_kb) >= floatmin(T)
    for (axis_kb, Lx_kb, Ly_kb) in ((:y, one(T), L_kb), (:x, L_kb, one(T)))
        b_kb = CoadjointFourierBasis2D(
            (zero(T), Lx_kb), (zero(T), Ly_kb), 2, 2; hbar = hbar_kb)
        t_kb = axis_kb === :y ? b_kb.Ty[2] : b_kb.Tx[2]
        @test isinf(-(s_kb * t_kb))
        @test isfinite(VlasovMethods._exact_phase_2d(T(0.5), τ_kb, t_kb, hbar_kb))
        U_kb = zeros(Complex{T}, 2, 2, 1)
        if axis_kb === :y
            U_kb[:, 1, 1] .= Complex{T}(T(0.6) / sqrt(T(2)), zero(T))
            U_kb[:, 2, 1] .= Complex{T}(T(0.8) / sqrt(T(2)), zero(T))
        else
            U_kb[1, :, 1] .= Complex{T}(T(0.6) / sqrt(T(2)), zero(T))
            U_kb[2, :, 1] .= Complex{T}(T(0.8) / sqrt(T(2)), zero(T))
        end
        d_kb = CoadjointOrbitDistribution2D(b_kb, U_kb, T[zero(T)])
        ws_kb = CoadjointWorkspace(d_kb)
        coadjoint_step!(d_kb, CoadjointSplitting(2), ws_kb, τ_kb)
        @test eltype(d_kb.U) === Complex{T}
        @test all(isfinite, d_kb.U)
        @test isapprox(norm(d_kb.U), one(T); rtol = 8 * eps(T))
        @test norm(d_kb.U - U_kb) > T(0.1)
        coadjoint_step!(d_kb, CoadjointSplitting(2), ws_kb, -τ_kb)
        @test norm(d_kb.U - U_kb) <= 8 * eps(T)
    end

    # Scaled potential kick phase: subnormal τ_kick * q with normal (τ_kick * q) / hbar
    hbar_ps = T === Float32 ? T(2.0f-38) : T(3.0e-308)
    q_ps = T === Float32 ? T(1.0f-22) : T(1.0e-160)
    τ_ps = T === Float32 ? T(2.0f-23) : T(2.0e-160)
    Λ_ps = T === Float32 ? T[T(2.0f29)] : T[T(2.0e172)]
    b_ps = CoadjointFourierBasis2D(
        (zero(T), one(T)), (zero(T), one(T)), 4, 4; hbar = hbar_ps)
    @test zero(T) < abs(τ_ps * q_ps) < floatmin(T)
    @test abs((τ_ps * q_ps) / hbar_ps) >= floatmin(T)
    U_ps = zeros(Complex{T}, 4, 4, 1)
    U_ps[1, 1, 1] = Complex{T}(T(0.6), zero(T))
    U_ps[2, 2, 1] = Complex{T}(T(0.8), zero(T))
    d_ps = CoadjointOrbitDistribution2D(b_ps, U_ps, Λ_ps; q = q_ps)
    ws_ps = CoadjointWorkspace(d_ps)
    n_ps_big = [big(Λ_ps[1]) * abs2(big(U_ps[i, j, 1])) / (big(b_ps.hx) * big(b_ps.hy))
                for i in 1:4, j in 1:4]
    ϕ_ps_big = real.(_idft2d_big((big(q_ps) .* big.(b_ps.G_hat)) .* _dft2d_big(n_ps_big)))
    θ_ps_big = -(big(τ_ps) * big(q_ps) .* ϕ_ps_big) ./ big(hbar_ps)
    U_ps_ref = Complex{T}.(Complex{BigFloat}.(U_ps[:, :, 1]) .* cis.(θ_ps_big))
    coadjoint_step!(d_ps, CoadjointSplitting(2), ws_ps, τ_ps)
    @test norm(d_ps.U[:, :, 1] - U_ps_ref) / norm(U_ps_ref) <= 8 * eps(T)

    # Scaled potential kick phase: overflowing τ_kick * q with finite total phases and exact BigFloat reference
    L_po = T === Float32 ? ldexp(one(T), 58) : ldexp(one(T), 480)
    hbar_po = T === Float32 ? ldexp(one(T), 117) : ldexp(one(T), 982)
    q_po = T === Float32 ? ldexp(one(T), 9) : ldexp(one(T), 29)
    τ_po = T === Float32 ? ldexp(one(T), 119) : ldexp(one(T), 995)
    Λ_po = T === Float32 ? T[ldexp(one(T), -11)] : T[ldexp(one(T), -62)]
    b_po = CoadjointFourierBasis2D((zero(T), L_po), (zero(T), L_po), 4, 4; hbar = hbar_po)
    @test isinf(τ_po * q_po)
    U_po = zeros(Complex{T}, 4, 4, 1)
    amp_po = inv(sqrt(T(8)))
    U_po[1, :, 1] .= Complex{T}(amp_po, zero(T))
    U_po[3, :, 1] .= Complex{T}(-amp_po, zero(T))
    d_po = CoadjointOrbitDistribution2D(b_po, U_po, Λ_po; q = q_po)
    ws_po = CoadjointWorkspace(d_po)
    θx_po_T = [T(-(big(T(0.5)) * big(τ_po) * big(b_po.Tx[i])) / big(hbar_po)) for i in 1:4]
    θy_po_T = [T(-(big(T(0.5)) * big(τ_po) * big(b_po.Ty[j])) / big(hbar_po)) for j in 1:4]
    Uk_po1 = _dft2d_big(U_po[:, :, 1])
    for j in 1:4, i in 1:4

        Uk_po1[i, j] *= Complex{BigFloat}(cis(θx_po_T[i] + θy_po_T[j]))
    end
    U_po_mid = _idft2d_big(Uk_po1)
    n_po_big = [big(Λ_po[1]) * abs2(U_po_mid[i, j]) / (big(b_po.hx) * big(b_po.hy))
                for i in 1:4, j in 1:4]
    ϕ_po_big = real.(_idft2d_big((big(q_po) .* big.(b_po.G_hat)) .* _dft2d_big(n_po_big)))
    θ_po_big = -(big(τ_po) * big(q_po) .* ϕ_po_big) ./ big(hbar_po)
    Uk_po2 = _dft2d_big(U_po_mid .* cis.(θ_po_big))
    for j in 1:4, i in 1:4

        Uk_po2[i, j] *= Complex{BigFloat}(cis(θx_po_T[i] + θy_po_T[j]))
    end
    U_po_ref = Complex{T}.(_idft2d_big(Uk_po2))
    coadjoint_step!(d_po, CoadjointSplitting(2), ws_po, τ_po)
    @test all(isfinite, d_po.U)
    @test norm(d_po.U[:, :, 1] - U_po_ref) / norm(U_po_ref) <= 8 * eps(T)

    # Yoshida order-4 weight separation: w1 * τ overflows T while all kinetic/potential phases stay finite
    w1_y, w0_y = VlasovMethods._yoshida_weights(T)
    τ_yo_a = T === Float32 ? T(2.8f38) : T(1.5e308)
    hbar_yo_a = T === Float32 ? T(1.0f-10) : T(1.0e-100)
    @test isinf(w1_y * τ_yo_a) && isinf(w0_y * τ_yo_a)
    b_yo_a = CoadjointFourierBasis2D(
        (zero(T), T(2π)), (zero(T), T(2π)), 2, 2; hbar = hbar_yo_a)
    U_yo = zeros(Complex{T}, 2, 2, 1)
    U_yo[1, 1, 1] = Complex{T}(T(0.6), zero(T))
    U_yo[2, 2, 1] = Complex{T}(T(0.8), zero(T))
    d_yo_a = CoadjointOrbitDistribution2D(b_yo_a, U_yo, T[zero(T)])
    ws_yo_a = CoadjointWorkspace(d_yo_a)
    coadjoint_step!(d_yo_a, CoadjointSplitting(4), ws_yo_a, τ_yo_a)
    @test all(isfinite, d_yo_a.U)
    @test isapprox(norm(d_yo_a.U), one(T); rtol = 8 * eps(T))
    @test norm(d_yo_a.U - U_yo) > T(0.1)

    # Yoshida order-4 with w1 * τ == Inf and O(1) finite kinetic + potential phases vs BigFloat reference
    L_yo_b = T === Float32 ? T(1.5f19) : T(1.5e154)
    q_yo_b = T === Float32 ? T(1.0f-19) : T(1.0e-155)
    Λ_yo_b = T === Float32 ? T[T(10.0f0)] : T[T(1.0e2)]
    b_yo_b = CoadjointFourierBasis2D(
        (zero(T), L_yo_b), (zero(T), L_yo_b), 2, 2; hbar = one(T))
    d_yo_b = CoadjointOrbitDistribution2D(b_yo_b, U_yo, Λ_yo_b; q = q_yo_b)
    ws_yo_b = CoadjointWorkspace(d_yo_b)
    U_yo_ref = Complex{BigFloat}.(U_yo[:, :, 1])
    for w_sub in (w1_y, w0_y, w1_y)
        w_half_b = big(T(0.5) * w_sub)
        Uk_b = _dft2d_big(U_yo_ref)
        for j in 1:2, i in 1:2

            θ_k = -(w_half_b * big(τ_yo_a) * (big(b_yo_b.Tx[i]) + big(b_yo_b.Ty[j]))) /
                  big(b_yo_b.hbar)
            Uk_b[i, j] *= cis(θ_k)
        end
        U_yo_ref = _idft2d_big(Uk_b)
        n_b = [big(Λ_yo_b[1]) * abs2(U_yo_ref[i, j]) / (big(b_yo_b.hx) * big(b_yo_b.hy))
               for i in 1:2, j in 1:2]
        ϕ_b = real.(_idft2d_big((big(q_yo_b) .* big.(b_yo_b.G_hat)) .* _dft2d_big(n_b)))
        θ_p = -(big(w_sub) * big(τ_yo_a) * big(q_yo_b) .* ϕ_b) ./ big(b_yo_b.hbar)
        U_yo_ref = U_yo_ref .* cis.(θ_p)
        Uk_b = _dft2d_big(U_yo_ref)
        for j in 1:2, i in 1:2

            θ_k = -(w_half_b * big(τ_yo_a) * (big(b_yo_b.Tx[i]) + big(b_yo_b.Ty[j]))) /
                  big(b_yo_b.hbar)
            Uk_b[i, j] *= cis(θ_k)
        end
        U_yo_ref = _idft2d_big(Uk_b)
    end
    U_yo_ref_T = Complex{T}.(U_yo_ref)
    coadjoint_step!(d_yo_b, CoadjointSplitting(4), ws_yo_b, τ_yo_a)
    @test all(isfinite, d_yo_b.U)
    @test norm(d_yo_b.U[:, :, 1] - U_yo_ref_T) / norm(U_yo_ref_T) <= 64 * eps(T)

    # Scaled potential kick phase: overflowing s = (τ_kick * q) / hbar with finite τ_kick * q
    hbar_ps2 = T === Float32 ? T(1.0f-24) : T(1.0e-170)
    q_ps2 = T === Float32 ? T(1.0f-2) : T(1.0e-20)
    τ_ps2 = T === Float32 ? T(1.0f17) : T(1.0e160)
    Λ_ps2 = T === Float32 ? T[T(1.0f-36)] : T[T(1.0e-289)]
    b_ps2 = CoadjointFourierBasis2D(
        (zero(T), one(T)), (zero(T), one(T)), 4, 4; hbar = hbar_ps2)
    @test isfinite(τ_ps2 * q_ps2) && isinf((τ_ps2 * q_ps2) / hbar_ps2)
    d_ps2 = CoadjointOrbitDistribution2D(b_ps2, U_ps, Λ_ps2; q = q_ps2)
    ws_ps2 = CoadjointWorkspace(d_ps2)
    n_ps2_big = [big(Λ_ps2[1]) * abs2(big(U_ps[i, j, 1])) / (big(b_ps2.hx) * big(b_ps2.hy))
                 for i in 1:4, j in 1:4]
    ϕ_ps2_big = real.(_idft2d_big((big(q_ps2) .* big.(b_ps2.G_hat)) .*
                                  _dft2d_big(n_ps2_big)))
    θ_ps2_big = -(big(τ_ps2) * big(q_ps2) .* ϕ_ps2_big) ./ big(hbar_ps2)
    U_ps2_ref = Complex{T}.(Complex{BigFloat}.(U_ps[:, :, 1]) .* cis.(θ_ps2_big))
    coadjoint_step!(d_ps2, CoadjointSplitting(2), ws_ps2, τ_ps2)
    @test norm(d_ps2.U[:, :, 1] - U_ps2_ref) / norm(U_ps2_ref) <= 64 * eps(T)

    # Scaled potential kick phase: subnormal s = (τ_kick * q) / hbar with normal τ_kick * q
    U_pu = zeros(Complex{T}, 4, 4, 1)
    U_pu[1, 1, 1] = Complex{T}(T(0.6), zero(T))
    U_pu[3, 3, 1] = Complex{T}(T(0.8), zero(T))
    hbar_pu = T === Float32 ? T(1.0f16) : T(1.0e150)
    q_pu = T === Float32 ? T(1.0f6) : T(1.0e100)
    τ_pu = T === Float32 ? T(1.1f-35) : T(1.1e-273)
    Λ_pu = T === Float32 ? T[T(1.0f31)] : T[T(1.0e206)]
    b_pu = CoadjointFourierBasis2D(
        (zero(T), T(4.0)), (zero(T), T(4.0)), 4, 4; hbar = hbar_pu)
    @test abs(τ_pu * q_pu) >= floatmin(T) &&
          zero(T) < abs((τ_pu * q_pu) / hbar_pu) < floatmin(T)
    d_pu = CoadjointOrbitDistribution2D(b_pu, U_pu, Λ_pu; q = q_pu)
    ws_pu = CoadjointWorkspace(d_pu)
    n_pu_big = [big(Λ_pu[1]) * abs2(big(U_pu[i, j, 1])) / (big(b_pu.hx) * big(b_pu.hy))
                for i in 1:4, j in 1:4]
    ϕ_pu_big = real.(_idft2d_big((big(q_pu) .* big.(b_pu.G_hat)) .* _dft2d_big(n_pu_big)))
    θ_pu_big = -(big(τ_pu) * big(q_pu) .* ϕ_pu_big) ./ big(hbar_pu)
    U_pu_ref = Complex{T}.(Complex{BigFloat}.(U_pu[:, :, 1]) .* cis.(θ_pu_big))
    coadjoint_step!(d_pu, CoadjointSplitting(2), ws_pu, τ_pu)
    im_pu_ref = imag.(U_pu_ref)
    @test norm(imag.(d_pu.U[:, :, 1]) - im_pu_ref) / norm(im_pu_ref) <= 8 * eps(T)

    # Scaled potential kick phase: subnormal w * τ with normal (w * τ) * q and ((w * τ) * q) / hbar
    τ_pw = nextfloat(zero(T))
    q_pw = T === Float32 ? ldexp(one(T), 30) : ldexp(one(T), 100)
    hbar_pw = T === Float32 ? ldexp(one(T), -100) : ldexp(one(T), -900)
    Λ_pw = T === Float32 ? T[ldexp(one(T), -12)] : T[ldexp(one(T), -27)]
    b_pw = CoadjointFourierBasis2D(
        (zero(T), one(T)), (zero(T), one(T)), 4, 4; hbar = hbar_pw)
    @test abs(w1_y * τ_pw) < floatmin(T)
    @test abs((w1_y * τ_pw) * q_pw) >= floatmin(T)
    @test abs(((w1_y * τ_pw) * q_pw) / hbar_pw) >= floatmin(T)
    @test all(iszero, b_pw.Tx) && all(iszero, b_pw.Ty)
    d_pw = CoadjointOrbitDistribution2D(b_pw, U_ps, Λ_pw; q = q_pw)
    ws_pw = CoadjointWorkspace(d_pw)
    U_pw_ref = Complex{BigFloat}.(U_ps[:, :, 1])
    for w_sub in (w1_y, w0_y, w1_y)
        n_pw_b = [big(Λ_pw[1]) * abs2(U_pw_ref[i, j]) / (big(b_pw.hx) * big(b_pw.hy))
                  for i in 1:4, j in 1:4]
        ϕ_pw_b = real.(_idft2d_big((big(q_pw) .* big.(b_pw.G_hat)) .* _dft2d_big(n_pw_b)))
        θ_pw_b = -(big(w_sub) * big(τ_pw) * big(q_pw) .* ϕ_pw_b) ./ big(b_pw.hbar)
        U_pw_ref = U_pw_ref .* cis.(θ_pw_b)
    end
    U_pw_ref_T = Complex{T}.(U_pw_ref)
    coadjoint_step!(d_pw, CoadjointSplitting(4), ws_pw, τ_pw)
    @test eltype(d_pw.U) === Complex{T}
    @test norm(d_pw.U[:, :, 1] - U_pw_ref_T) / norm(U_pw_ref_T) <= 8 * eps(T)

    # Overflow in potential kick after first kinetic substep mutates d.U -> exact rollback
    b_ov = CoadjointFourierBasis2D((zero(T), Lx), (zero(T), Ly), 4, 4; hbar = one(T))
    # Pick non-uniform orbital so kinetic substep modifies U_ov and ϕ != 0
    U_ov = zeros(Complex{T}, 4, 4, 1)
    U_ov[1, 1, 1] = Complex{T}(T(0.6), zero(T))
    U_ov[2, 2, 1] = Complex{T}(T(0.8), zero(T))
    q_ov = T === Float32 ? T(1.0f15) : T(1.0e120)
    τ_ov = T === Float32 ? T(1.0f20) : T(1.0e200)
    d_ov = CoadjointOrbitDistribution2D(b_ov, U_ov, T[one(T)]; q = q_ov)
    ws_ov = CoadjointWorkspace(d_ov)
    U_saved = copy(d_ov.U)
    for ord in (2, 4)
        @test_throws r"^coadjoint_step!: 2D Fourier potential kick phase overflowed" coadjoint_step!(
            d_ov, CoadjointSplitting(ord), ws_ov, τ_ov)
        @test d_ov.U == U_saved
    end

    # Kinetic phase overflow also throws ErrorException and rolls back (half_τ * max(Tx+Ty) / hbar > floatmax(T))
    b_kov = CoadjointFourierBasis2D(
        (zero(T), T(2.0)), (zero(T), T(2.0)), 4, 4; hbar = one(T))
    τ_kin_ov = floatmax(T)
    d_kov = CoadjointOrbitDistribution2D(b_kov, U_ov, T[zero(T)]; q = -one(T))
    ws_kov = CoadjointWorkspace(d_kov)
    U_ksaved = copy(d_kov.U)
    @test_throws r"^coadjoint_step!: 2D Fourier kinetic phase overflowed" coadjoint_step!(
        d_kov, CoadjointSplitting(2), ws_kov, τ_kin_ov)
    @test d_kov.U == U_ksaved
end
