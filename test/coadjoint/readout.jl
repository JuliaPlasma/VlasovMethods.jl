using LinearAlgebra
using OffsetArrays
using Test
using VlasovMethods

const VM = VlasovMethods

_readout_tol(::Type{Float64}) = 1e-12
_readout_tol(::Type{Float32}) = 1e-5

# Four smooth periodic orbitals of θ ∈ [0, 2π), two per p2 slice, with low Fourier content.
const _READOUT_ORBITALS = (
    θ -> exp(0.5 * cos(θ - 1)) * cis(2θ),
    θ -> exp(0.4 * sin(θ + 0.5)) * cis(-θ),
    θ -> exp(0.3 * cos(2θ)) * cis(θ),
    θ -> exp(0.5 * sin(θ)) * cis(-2θ)
)
const _READOUT_Λ = (0.4, 0.15, 0.3, 0.15)
const _READOUT_SLICES = (1:2, 3:4)

# Offsets of the Fourier nodes from the left end of the domain, in Float64, exactly periodic.
function _readout_offsets(b::CoadjointFourierBasis)
    [Float64(j - 1) * Float64(b.L) / b.N for j in 1:(b.N)]
end

# Euclidean-orthonormal orbitals per slice on a Fourier basis, in Float64.
function _readout_fourier_orbitals(b::CoadjointFourierBasis)
    κ = 2π / Float64(b.L)
    ξ = _readout_offsets(b)
    U = zeros(ComplexF64, b.N, 4)
    for cols in _READOUT_SLICES
        blk = ComplexF64[f(κ * x) for x in ξ, f in _READOUT_ORBITALS[cols]]
        U[:, cols] = Matrix(qr(blk).Q)
    end
    return U
end

# M-orthonormal L² projections of the orbitals per slice on a spline basis, in Float64.
function _readout_spline_orbitals(b::CoadjointSplineBasis)
    κ = 2π / Float64(b.L)
    a = Float64(b.domain[1])
    M = Matrix{Float64}(b.M)
    B0 = Matrix{Float64}(b.B0)
    wq = Float64.(b.wq)
    xq = Float64.(b.xq)
    U = zeros(ComplexF64, b.N, 4)
    for cols in _READOUT_SLICES
        C = hcat([M \ (B0 * (wq .* ComplexF64[f(κ * (x - a)) for x in xq]))
                  for f in _READOUT_ORBITALS[cols]]...)
        U[:, cols] = C / cholesky(Hermitian(C' * M * C)).U
    end
    return U
end

_readout_orbitals(b::CoadjointFourierBasis) = _readout_fourier_orbitals(b)
_readout_orbitals(b::CoadjointSplineBasis) = _readout_spline_orbitals(b)

function _readout_state(b::VM.AbstractCoadjointBasis{T}, U; A1_bar = 0, q = -1,
        Λ = _READOUT_Λ) where {T}
    N = length(b)
    return CoadjointMaxwellState(b, Complex{T}.(U), collect(T, Λ), T[-0.5, 0.5],
        T[0.5, 0.5], collect(_READOUT_SLICES), zeros(T, N), zeros(T, N); q, A1_bar)
end

function _readout_bases(::Type{T}; N = 32, a = zero(T), hbar = T(0.25)) where {T}
    (
        CoadjointFourierBasis((a, a + T(2π)), N; hbar),
        CoadjointSplineBasis((a, a + T(2π)), N, 3; hbar)
    )
end

function _readout_x_off(b::VM.AbstractCoadjointBasis{T}) where {T}
    T[b.domain[1] + T(0.37) * j + T(0.013)
      for j in 0:16]
end
function _readout_x_on(b::VM.AbstractCoadjointBasis{T}) where {T}
    T[b.domain[1] + T(j - 1) * (T(0.5) * b.hx)
      for j in 1:3:(2 * length(b))]
end
_readout_v(::Type{T}) where {T} = collect(T, range(-3, 3; length = 31))

_relerr(A, B) = maximum(abs, A .- B) / maximum(abs, B)

@testset "Peierls integral of the trigonometric interpolant, $T" for T in (Float64, Float32)
    N = 16
    a′ = T(-1)
    b = CoadjointFourierBasis((a′, a′ + T(2π)), N; hbar = T(0.25))
    L = b.L
    ξ = T[a′ + T(j - 1) * b.hx for j in 1:N]
    @test ξ == b.x
    tol = 10 * eps(T)
    pairs = ((T(0.5), T(1.25)), (T(-2.75), T(3.5)), (T(4.0), T(-1.5)), (T(10.25), T(0.75)))

    P_const = VM._FourierPeierlsField(b, fill(T(1.7), N))
    for (x0, d) in pairs
        I = VM._peierls_integral(P_const, x0, d)
        @test I isa T
        @test abs(I - T(1.7) * d) <= tol * abs(T(1.7) * d)
    end

    for amp in (T(1), T(3e8), T(3e-8))
        P_cos = VM._FourierPeierlsField(b, amp .* cos.(b.x))
        for (x0, d) in pairs
            I = VM._peierls_integral(P_cos, x0, d)
            ref = amp * (sin(big(x0) + big(d)) - sin(big(x0)))
            @test I isa T
            @test abs(I - ref) <= tol * abs(ref)
        end
    end

    c = T(0.8)
    k_N = T(π) * N / L
    P_nyq = VM._FourierPeierlsField(b, T[c * (-1)^(j - 1) for j in 1:N])
    for (x0, d) in pairs
        I = VM._peierls_integral(P_nyq, x0, d)
        ref = c *
              (sin(k_N * (big(x0) + big(d) - big(a′))) - sin(k_N * (big(x0) - big(a′)))) /
              k_N
        @test I isa T
        @test abs(I - ref) <= 20 * eps(T) * c / k_N
    end

    @test_throws r"^DimensionMismatch: _FourierPeierlsField: A1 has length 18, expected 16" VM._FourierPeierlsField(
        b, zeros(T, N + 2))
    for A1 in ((floatmax(T) / 2) .* cos.(b.x), fill(T(NaN), N))
        @test_throws r"^ArgumentError: _FourierPeierlsField: the Fourier coefficients of A1 are not finite" VM._FourierPeierlsField(
            b, A1)
    end

    # On L = 128 the FFT of these fields is finite, but the division by k_N = π/32 (N = 4) or by
    # k_1 = π/64 (N = 8) overflows at the larger amplitude.
    b4 = CoadjointFourierBasis((zero(T), T(128)), 4; hbar = one(T))
    b8 = CoadjointFourierBasis((zero(T), T(128)), 8; hbar = one(T))
    alt = T[(-1)^(j - 1) for j in 1:4]
    cos1 = cos.(T(π) / 64 .* b8.x)
    for (bb, A1_big, A1_ok) in ((b4, (floatmax(T) / 8) .* alt, (floatmax(T) / 32) .* alt),
        (b8, (floatmax(T) / 9) .* cos1, (floatmax(T) / 36) .* cos1))
        @test_throws r"^ArgumentError: _FourierPeierlsField: the antiderivative coefficients of A1 are not finite" VM._FourierPeierlsField(
            bb, A1_big)
        P_ok = VM._FourierPeierlsField(bb, A1_ok)
        @test isfinite(P_ok.c_nyq) && all(isfinite, P_ok.c)
        @test VM._peierls_integral(P_ok, zero(T), zero(T)) === zero(T)
    end

    P_mix = VM._FourierPeierlsField(b, T(1.7) .+ cos.(b.x) .+
                                       T[c * (-1)^(j - 1) for j in 1:N])
    for x0 in (T(0.5), T(-2.75), T(4.0))
        @test VM._peierls_integral(P_mix, x0, zero(T)) === zero(T)
        @test abs(VM._peierls_integral(P_mix, x0, L) - T(1.7) * L) <= tol * T(1.7) * L
    end
end

# Charges of magnitude other than 1, on domains of length 2π and 3 with two values of ħ.
function _readout_gauge_cases(::Type{T}) where {T}
    ((T(-2), T(2π), T(0.25)), (T(0.5), T(3), T(0.1)))
end

@testset "Gauge invariance of the internal Peierls kernels, $T, q = $q, L = $L" for T in (
        Float64, Float32),
    (q, L, hbar) in _readout_gauge_cases(T)

    N = 128
    b = CoadjointFourierBasis((T(-0.5), T(-0.5) + L), N; hbar)
    κ = 2π / Float64(b.L)
    ξ = _readout_offsets(b)
    χ(x) = 0.7 * sin(κ * x) + 0.25 * cos(2κ * x)
    dχ(x) = κ * (0.7 * cos(κ * x) - 0.5 * sin(2κ * x))
    A = T[0.6 * cos(κ * x) for x in ξ]
    A′ = T[0.6 * cos(κ * x) + dχ(x) for x in ξ]
    U64 = _readout_fourier_orbitals(b)
    U = Complex{T}.(U64)
    U′ = Complex{T}.(cis.(Float64(q) / Float64(hbar) .* χ.(ξ)) .* U64)
    Λ = collect(T, _READOUT_Λ)
    v = _readout_v(T)
    tol = _readout_tol(T)

    for x in (_readout_x_on(b), _readout_x_off(b))
        W = VM._peierls_wigner(b, U, Λ, q, A, x, v)
        W′ = VM._peierls_wigner(b, U′, Λ, q, A′, x, v)
        @test W isa Matrix{T} && W′ isa Matrix{T}
        @test size(W) == (length(x), length(v))
        @test maximum(abs, W′ .- W) < tol

        H = VM._peierls_husimi(b, U, Λ, q, A, x, v, sqrt(hbar))
        H′ = VM._peierls_husimi(b, U′, Λ, q, A′, x, v, sqrt(hbar))
        @test H isa Matrix{T} && H′ isa Matrix{T}
        @test maximum(abs, H′ .- H) < tol

        # Negative control: without the Peierls phase the readouts are not gauge invariant.
        W0 = VM._peierls_wigner(b, U, Λ, zero(T), A, x, v)
        W0′ = VM._peierls_wigner(b, U′, Λ, zero(T), A′, x, v)
        @test _relerr(W0′, W0) > 0.5
        H0 = VM._peierls_husimi(b, U, Λ, zero(T), A, x, v, sqrt(hbar))
        H0′ = VM._peierls_husimi(b, U′, Λ, zero(T), A′, x, v, sqrt(hbar))
        @test _relerr(H0′, H0) > 0.5
    end
end

@testset "Large gauge transform of a CoadjointMaxwellState, $T, q = $q, L = $L" for T in (
        Float64, Float32),
    (q, L, hbar) in _readout_gauge_cases(T)

    b = CoadjointFourierBasis((T(-0.5), T(-0.5) + L), 64; hbar)
    A1 = T(0.3)
    n = 12
    U64 = _readout_fourier_orbitals(b)
    U′64 = cis.(2π * n .* (0:(b.N - 1)) ./ b.N) .* U64
    A1′ = A1 + T(2π) * b.hbar * n / (q * b.L)
    st = _readout_state(b, U64; A1_bar = A1, q)
    st′ = _readout_state(b, U′64; A1_bar = A1′, q)
    v = _readout_v(T)
    tol = _readout_tol(T)
    for x in (_readout_x_on(b), _readout_x_off(b))
        W = wigner_distribution(st, x, v)
        W′ = wigner_distribution(st′, x, v)
        @test W isa Matrix{T} && W′ isa Matrix{T}
        @test maximum(abs, W′ .- W) < tol
        H = husimi_distribution(st, x, v)
        H′ = husimi_distribution(st′, x, v)
        @test H isa Matrix{T} && H′ isa Matrix{T}
        @test maximum(abs, H′ .- H) < tol

        # The shift 2πħn/L in v1 exceeds the width of the state: the canonical readouts differ.
        Λ = collect(T, _READOUT_Λ)
        d = CoadjointOrbitDistribution(b, Complex{T}.(U64), Λ)
        d′ = CoadjointOrbitDistribution(b, Complex{T}.(U′64), Λ)
        @test _relerr(wigner_distribution(d′, x, v), wigner_distribution(d, x, v)) > 0.5
        @test _relerr(husimi_distribution(d′, x, v), husimi_distribution(d, x, v)) > 0.5
    end
end

@testset "Large gauge transform across the Nyquist mode, $T" for T in (Float64, Float32)
    # On N = 4 nodes with L = 4 and q = ħ = 1 the winding n multiplies node j by i^(n(j-1)) and
    # shifts A1_bar by πn/2. It moves the constant orbital to mode n mod 4: n = 1 and 3 keep it
    # off the Nyquist mode 2, which the interpolant splits into cos(πx); n = 2 lands on it.
    b = CoadjointFourierBasis((zero(T), T(4)), 4; hbar = one(T))
    function st_n(n)
        u = [cis(π * n * (j - 1) / 2) / 2 for j in 1:4]
        CoadjointMaxwellState(b, reshape(Complex{T}.(u), 4, 1), T[1], T[0], T[1], [1:1],
            zeros(T, 4), zeros(T, 4); q = one(T), A1_bar = T(π * n / 2))
    end
    v = _readout_v(T)
    tol = _readout_tol(T)
    for x in (T[0, 0.5, 1.5], T[0.3, 1.1])
        W0 = wigner_distribution(st_n(0), x, v)
        H0 = husimi_distribution(st_n(0), x, v)
        for n in (1, 3, 4)
            @test maximum(abs, wigner_distribution(st_n(n), x, v) .- W0) < tol
        end
        for n in (2, -2)
            @test _relerr(wigner_distribution(st_n(n), x, v), W0) > 0.25
        end
        # The Husimi readout reads the nodal values alone.
        for n in (1, 2, 3, -2)
            @test maximum(abs, husimi_distribution(st_n(n), x, v) .- H0) < tol
        end
    end
end

@testset "Zero field reproduces the electrostatic readouts, $T" for T in (Float64, Float32)
    for b in _readout_bases(T)
        U = _readout_orbitals(b)
        st = _readout_state(b, U)
        d = CoadjointOrbitDistribution(b, Complex{T}.(U), collect(T, _READOUT_Λ))
        v = _readout_v(T)
        for x in (_readout_x_on(b), _readout_x_off(b))
            W = wigner_distribution(st, x, v)
            @test W isa Matrix{T}
            @test maximum(abs, W .- wigner_distribution(d, x, v)) < 1e-13
            for sigma in (nothing, T(0.3))
                H = husimi_distribution(st, x, v; sigma)
                @test H isa Matrix{T}
                @test maximum(abs, H .- husimi_distribution(d, x, v; sigma)) < 1e-13
            end
        end
    end
end

# Riemann sums over x (nodes of a uniform periodic grid) and v of (1, v, v²/2) times F.
function _readout_moments(F::Matrix{T}, hx, v::Vector{T}) where {T}
    hv = v[2] - v[1]
    m0 = sum(F) * hx * hv
    m1 = sum(F .* v') * hx * hv
    m2 = sum(F .* (v' .^ 2 ./ 2)) * hx * hv
    return m0, m1, m2
end

@testset "Husimi non-negativity, mechanical velocity shift and zero-point energy, $T" for T in (
    Float64, Float32)
    q = -one(T)
    # On the Fourier basis the readout is periodic in v1 with period 2πħ/hx = 16, the span of
    # the v grid.
    for b in _readout_bases(T; N = 64)
        U = _readout_orbitals(b)
        L = b.L
        nx = 64
        x = T[b.domain[1] + T(j - 1) * L / nx for j in 1:nx]
        v = collect(T, range(-8, 8; length = 401))
        d = CoadjointOrbitDistribution(b, Complex{T}.(U), collect(T, _READOUT_Λ))
        inv = coadjoint_invariants(d)
        for A1 in (zero(T), T(0.3), T(-0.45))
            st = _readout_state(b, U; A1_bar = A1, q)
            for sigma in (nothing, T(0.4))
                σ = sigma === nothing ? sqrt(b.hbar) : sigma
                H = husimi_distribution(st, x, v; sigma)
                @test H isa Matrix{T}
                @test minimum(H) >= 0
                m0, m1, m2 = _readout_moments(H, L / nx, v)
                @test m0 isa T && m1 isa T && m2 isa T
                @test abs(m0 - inv.mass) < 1e-3
                @test abs(m1 - (inv.momentum - q * A1 * inv.mass)) < 1e-3
                ke = inv.energy_kinetic - q * A1 * inv.momentum + (q * A1)^2 * inv.mass / 2
                @test abs((m2 - ke) - b.hbar^2 / (4 * σ^2) * inv.mass) < 1e-3
            end

            # Negative control: a negative dominant weight makes the Husimi readout negative.
            st_neg = _readout_state(b, U; A1_bar = A1, q)
            st_neg.Λ[argmax(st_neg.Λ)] *= -1
            @test minimum(husimi_distribution(st_neg, x, v)) < 0
        end
    end
end

@testset "Mechanical velocity v1 = p1 - q A1_bar, $T, q = $q" for T in (Float64, Float32),
    q in (T(-2), T(0.5))

    for b in _readout_bases(T)
        U = _readout_orbitals(b)
        x = _readout_x_off(b)
        v = _readout_v(T)
        st0 = _readout_state(b, U; q)
        for A1 in (T(0.75), T(-1.25))
            st = _readout_state(b, U; A1_bar = A1, q)
            W = wigner_distribution(st, x, v)
            H = husimi_distribution(st, x, v)
            W_sh = wigner_distribution(st0, x, v .+ q * A1)
            H_sh = husimi_distribution(st0, x, v .+ q * A1)
            @test all(F -> F isa Matrix{T}, (W, H, W_sh, H_sh))
            @test maximum(abs, W .- W_sh) < 100 * eps(T) * maximum(abs, W_sh)
            @test maximum(abs, H .- H_sh) < 100 * eps(T) * maximum(abs, H_sh)
            @test _relerr(wigner_distribution(st0, x, v), W_sh) > 0.1
        end
    end
end

@testset "Husimi seam continuity at the left end of the domain, $T" for T in (Float64, Float32)
    ε = T == Float64 ? 1e-6 : 1e-3
    for b in _readout_bases(T)
        st = _readout_state(b, _readout_orbitals(b); A1_bar = T(0.3))
        v = _readout_v(T)
        a = b.domain[1]
        H_left = husimi_distribution(st, T[a - T(ε)], v)
        H_right = husimi_distribution(st, T[a + T(ε)], v)
        @test maximum(abs, H_left .- H_right) < 1e-2 * maximum(H_right)
        H_far = husimi_distribution(st, T[a - T(ε) + b.L], v)
        @test all(F -> F isa Matrix{T}, (H_left, H_right, H_far))
        @test maximum(abs, H_far .- H_left) < 1e-2 * maximum(H_right)
    end

    # The same state on the domain translated by L/2, whose seam lies at the far end of the
    # window: the readouts across the seam of the first domain agree with those of the second.
    tol = _readout_tol(T)
    for mk in (dom -> CoadjointFourierBasis(dom, 32; hbar = T(0.25)),
        dom -> CoadjointSplineBasis(dom, 32, 3; hbar = T(0.25)))
        b1 = mk((zero(T), T(2π)))
        b2 = mk((-T(π), T(π)))
        U1 = _readout_orbitals(b1)
        st1 = _readout_state(b1, U1; A1_bar = T(0.3))
        st2 = _readout_state(b2, circshift(U1, (length(b1) ÷ 2, 0)); A1_bar = T(0.3))
        x = collect(T, range(-0.4, 0.4; length = 9))
        v = _readout_v(T)
        H1 = husimi_distribution(st1, x, v)
        H2 = husimi_distribution(st2, x, v)
        W1 = wigner_distribution(st1, x, v)
        W2 = wigner_distribution(st2, x, v)
        @test all(F -> F isa Matrix{T}, (H1, H2, W1, W2))
        @test maximum(abs, H1 .- H2) <= tol * maximum(H1)
        @test maximum(abs, W1 .- W2) <= tol * maximum(abs, W1)
    end
end

@testset "Per-slice readouts sum to the full readout, $T" for T in (Float64, Float32)
    tol = _readout_tol(T)
    for b in _readout_bases(T)
        st = _readout_state(b, _readout_orbitals(b); A1_bar = T(0.3))
        Np2 = length(st.p2_nodes)
        @test Np2 == 2
        v = _readout_v(T)
        for x in (_readout_x_on(b), _readout_x_off(b))
            W = wigner_distribution(st, x, v)
            H = husimi_distribution(st, x, v; sigma = T(0.4))
            W_l = [wigner_distribution(st, l, x, v) for l in 1:Np2]
            H_l = [husimi_distribution(st, l, x, v; sigma = T(0.4)) for l in 1:Np2]
            @test W isa Matrix{T}
            @test H isa Matrix{T}
            @test all(w -> w isa Matrix{T}, W_l)
            @test all(h -> h isa Matrix{T}, H_l)
            @test _relerr(W_l[1], W_l[2]) > 0.1
            @test maximum(abs, sum(W_l) .- W) <= tol * maximum(abs, W)
            @test maximum(abs, sum(H_l) .- H) <= tol * maximum(abs, H)
            @test minimum(H_l[1]) >= 0
            # Slice l is the full readout of the one-slice state of its columns.
            for (l, cols) in enumerate(_READOUT_SLICES)
                st_l = CoadjointMaxwellState(b, st.U[:, cols], st.Λ[cols],
                    st.p2_nodes[l:l], st.p2_weights[l:l], [1:length(cols)],
                    zeros(T, length(b)), zeros(T, length(b)); q = st.q, A1_bar = st.A1_bar)
                W_ref = wigner_distribution(st_l, x, v)
                H_ref = husimi_distribution(st_l, x, v; sigma = T(0.4))
                @test maximum(abs, W_l[l] .- W_ref) <= tol * maximum(abs, W_ref)
                @test maximum(abs, H_l[l] .- H_ref) <= tol * maximum(abs, H_ref)
            end
        end
        for f in (wigner_distribution, husimi_distribution)
            for l in (0, Np2 + 1, -1)
                @test_throws Regex("^ArgumentError: $f: slice index l = $l is outside 1:$Np2") f(
                    st, l, T[0], T[0])
            end
            @test_throws Regex("^ArgumentError: $f: slice index l must not be a Bool") f(
                st, true, T[0], T[0])
        end
    end
end

_edge(f, phrase) = Regex("^ArgumentError: $f: " * phrase)

@testset "Edges of the Maxwell readouts, $T" for T in (Float64, Float32)
    for b in _readout_bases(T)
        U = _readout_orbitals(b)
        st = _readout_state(b, U; A1_bar = T(0.3))
        U0, Λ0, A10 = copy(st.U), copy(st.Λ), st.A1_bar
        x = T[0.1, 0.7]
        v = T[-0.5, 0.25, 1.0]
        for (f, args) in ((wigner_distribution, (st,)), (husimi_distribution, (st,)),
            (wigner_distribution, (st, 2)), (husimi_distribution, (st, 2)))
            @test f(args..., x, v) isa Matrix{T}
            @test size(f(args..., x, v)) == (2, 3)
            @test f(args..., [0, 1], [1, 2, 3]) isa Matrix{T}
            @test f(args..., Any[0.1, 0.7], Real[-0.5, 1 // 4, 1]) ≈ f(args..., x, v)
            @test f(args..., OffsetArray(x, 0:1), OffsetArray(v, -1:1)) ≈ f(args..., x, v)
            @test_throws _edge(f, "x is empty") f(args..., T[], v)
            @test_throws _edge(f, "v1 is empty") f(args..., x, T[])
            @test_throws _edge(f, "x must hold real, non-Bool entries") f(
                args..., [true, false], v)
            @test_throws _edge(f, "v1 must hold real, non-Bool entries") f(args..., x, [true])
            @test_throws _edge(f, "x must hold real, non-Bool entries") f(
                args..., Any[0.1, "a"], v)
            @test_throws _edge(f, "v1 must hold real, non-Bool entries") f(
                args..., x, Any[0.1, true])
            @test_throws _edge(f, "x contains non-finite entries") f(args..., T[0.1, NaN], v)
            @test_throws _edge(f, "v1 contains non-finite entries") f(args..., x, T[Inf])
            @test_throws _edge(f, "v1 contains non-finite entries") f(args..., x, [
                -Inf, 0.0])
            if T == Float32
                @test_throws _edge(f, "x contains entries that overflow") f(args..., [1e300], v)
                @test_throws _edge(f, "v1 contains entries that overflow") f(
                    args..., x, [-1e300])
            end
        end
        for hf in ((xx, vv; kw...) -> husimi_distribution(st, xx, vv; kw...),
            (xx, vv; kw...) -> husimi_distribution(st, 1, xx, vv; kw...))
            for sigma in (zero(T), -one(T), T(NaN), T(Inf), -T(Inf))
                @test_throws _edge(husimi_distribution, "sigma must be finite and positive") hf(
                    x, v; sigma)
            end
            @test_throws _edge(husimi_distribution, "sigma must not be a Bool") hf(
                x, v; sigma = true)
            T == Float32 &&
                @test_throws _edge(husimi_distribution, "sigma must be finite and positive") hf(
                    x, v; sigma = 1e300)
            @test hf(x, v; sigma = 1) isa Matrix{T}
        end
        @test st.U == U0 && st.Λ == Λ0 && st.A1_bar == A10

        st_bad = _readout_state(b, U; A1_bar = T(0.3))
        st_bad.A2 = zeros(T, length(b) + 1)
        for f in (wigner_distribution, husimi_distribution)
            @test_throws Regex("^DimensionMismatch: $f: st.A2 has length") f(st_bad, x, v)
            @test_throws Regex("^DimensionMismatch: $f: st.A2 has length") f(st_bad, 1, x, v)
        end

        st_big = _readout_state(b, U; A1_bar = floatmax(T) / 2)
        for f in (wigner_distribution, husimi_distribution),
            args in ((st_big,), (st_big, 1))

            @test_throws _edge(f, "q \\* A1_bar \\* L / hbar is not finite") f(args..., x, v)
        end

        # At q = -0.1, q * A1_bar * L / hbar is finite, but A1_bar * L overflows.
        st_wide = _readout_state(b, U; A1_bar = floatmax(T) / 4, q = -T(0.1))
        @test isfinite(st_wide.q * st_wide.A1_bar * b.L / b.hbar)
        for f in (wigner_distribution, husimi_distribution),
            args in ((st_wide,), (st_wide, 1))

            @test_throws _edge(f, "A1_bar \\* L is not finite") f(args..., x, v)
        end
    end
end
