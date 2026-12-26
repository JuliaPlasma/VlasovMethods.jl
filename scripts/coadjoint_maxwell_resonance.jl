# The step limit of the 1D2V `CoadjointMaxwellSplitting(2; diamagnetic = true)` from the resonance
# of the transverse waves with the plasma substep (K322 of KNOWN_ISSUES.md).
#
#   julia --startup-file=no --project=scripts scripts/coadjoint_maxwell_resonance.jl
#
# The step is R(θ/2) P R(θ/2). On `CoadjointFourierBasis`, Φ_EM rotates each transverse mode k
# exactly by θ_k = ω_k Δt with ω_k = √(k² + ωp²) (on `CoadjointSplineBasis`, Φ_EM uses the discrete
# spline eigenvalue ω_em = √(K_eig / M_eig) in place of |k|), and P is the implicit plasma substep,
# which rotates the density response of an occupied orbital mode m by the Cayley phase
# φ_k = 2 atan(x_{m+k}) - 2 atan(x_m) < π. The slices with p₂ ≠ 0 couple the two through the current
# q Σ p₂ δn. Where θ_k + φ_k ≈ 2π, two eigenvalues of the linearised step collide on the unit circle
# and one leaves it: the wave grows although the uniform plasma is stable. The parts:
#
#  1. The energy of the fixture of test/coadjoint/maxwell_integrator.jl at ωp Δt = 5.16 and 2.58.
#  2. The spectral radius of the closed-form linear map of mode k about a uniform plasma at rest,
#     against a finite-difference Jacobian of `coadjoint_maxwell_step!`, and the unstable bands.
#  3. The growth per step of a 1e-8 seed on the uniform plasma, in the package's step, with the
#     controls: Φ_EM with the angle 2 atan(θ/2) < π at the large step, Φ_EM with the angle 2θ
#     at the small step, and p₂ = 0 on every slice. P is the same in each control.
#  4. The same angle control on the fixture itself.

using LinearAlgebra
using Logging
using Printf
using VlasovMethods

BLAS.set_num_threads(1)
disable_logging(Logging.Warn)   # the states here drop a share of f0 on purpose

const L = 4π
const HBAR = coadjoint_hbar(L, 4.0, 4)
const Q = -1.3
const LARGE = 5.15541510197     # ωp Δt at Δt = 10 L / 32
const SMALL = LARGE / 2
const METHOD = CoadjointMaxwellSplitting(2; max_iterations = 60)

fourier(N) = CoadjointFourierBasis((0.0, L), N; hbar = HBAR)
spline(N) = CoadjointSplineBasis((0.0, L), N, 3; hbar = HBAR)
plasma_frequency(st) = sqrt(st.q^2 * sum(st.Λ) / st.basis.L)
energy(st) = coadjoint_maxwell_invariants(st).energy
maxwellian(v1, v2) = exp(-0.5 * ((v1 / 0.9)^2 + (v2 / 1.1)^2)) / (2π * 0.9 * 1.1)

# `_make_perturbed_state` of the test file
function fixture(basis)
    f0(x, v1, v2) = (1 + 0.2 * cos(x / 2) + 0.1 * sin(x)) *
                    maxwellian(v1 - 0.3 + Q * 0.18, v2 + 0.2)
    return CoadjointMaxwellState(basis, f0, (-3.2, 3.6), 4,
        x -> 0.22 * sin(x / 2) + 0.08 * cos(x), x -> -0.15 * cos(x / 2) + 0.07 * sin(x);
        q = Q, A1_bar = 0.18, E1_bar = -0.14, rmax = 4)
end

# A uniform plasma at rest, a fixed point of the step up to orbital phases, with a seed in A2
function uniform_plasma(basis; seed = 0.0)
    return CoadjointMaxwellState(basis, (x, v1, v2) -> maxwellian(v1, v2), (-3.4, 3.4), 4,
        x -> seed * sum(cos(k * x / 2 + k^2) for k in 1:8), x -> 0.0; q = Q, rmax = 3)
end

# ---- the closed-form linear map of the transverse mode k about the uniform plasma ----

cayley_argument(θ) = abs(θ) <= π / 2 ? tan(θ / 2) : copysign(1 + abs(θ) - π / 2, θ)

# Unknowns: A2 and E2 of mode k and, for each occupied orbital mode m of each slice, the
# perturbations of the coefficients m + k and conj(m - k), in the frame of the phase of mode m.
function wave_map(st::CoadjointMaxwellState{<:Any, <:CoadjointFourierBasis}, k, Δt)
    b = st.basis
    N = b.N
    ω = hypot(b.k[k + 1], plasma_frequency(st))
    x = [cayley_argument(Δt * v^2 / (2 * b.hbar)) for v in b.v]
    a = Δt / (2 * b.hbar)
    dft = [cis(-2π * (j - 1) * m / N) / sqrt(N) for m in 0:(N - 1), j in 1:N]
    weight = abs2.(dft * st.U)
    occupied = [(st.p2_nodes[l], m, w) for (l, r) in enumerate(st.slice_ranges)
                for m in 1:N for w in (dot(weight[m, r], st.Λ[r]),) if w > 1e-14]
    n = 2 + 2 * length(occupied)
    P = Matrix{ComplexF64}(I, n, n)
    κ = zeros(ComplexF64, n)
    for (i, (p2, m, w)) in enumerate(occupied)
        c = cis(-2 * atan(x[m]))
        xp, xm = x[mod1(m + k, N)], x[mod1(m - k, N)]
        g = -st.q * p2
        P[2i + 1, 2i + 1] = (1 - im * xp) / ((1 + im * xp) * c)
        P[2i + 1, 1] = -im * a * g * (1 + c) / ((1 + im * xp) * c)
        P[2i + 2, 2i + 2] = (1 + im * xm) / ((1 - im * xm) * conj(c))
        P[2i + 2, 1] = im * a * g * (1 + conj(c)) / ((1 - im * xm) * conj(c))
        κ[2i + 1] = κ[2i + 2] = st.q * p2 * w / b.L
    end
    P[2, :] .= vec(-Δt / 2 .* (transpose(κ) * (P + I)))
    P[2, 2] += 1
    s, c = sincos(ω * Δt / 2)
    R = Matrix{ComplexF64}(I, n, n)
    R[1:2, 1:2] .= [c -s/ω; ω*s c]
    return R * P * R
end

spectral_radius(M) = maximum(abs, eigvals(M))

# ---- the finite-difference Jacobian of the package's step in the frame of the orbital phases ----

pack(st) = vcat(vec(real.(st.U)), vec(imag.(st.U)), st.A1_bar, st.E1_bar, st.A2, st.E2)

function unpack!(st, v)
    n, N = length(st.U), length(st.A2)
    st.U .= reshape(complex.(v[1:n], v[(n + 1):(2n)]), size(st.U))
    st.A1_bar, st.E1_bar = v[2n + 1], v[2n + 2]
    st.A2 .= v[(2n + 3):(2n + 2 + N)]
    st.E2 .= v[(2n + 3 + N):end]
    return st
end

function step_jacobian(st0, Δt; h = 1e-5)
    ws = CoadjointMaxwellWorkspace(st0)
    ref = coadjoint_maxwell_step!(deepcopy(st0), METHOD, ws, Δt)
    phase = [cis(-angle(dot(st0.U[:, c], ref.U[:, c]))) for c in axes(st0.U, 2)]
    v0 = pack(st0)
    function image(v)
        st = coadjoint_maxwell_step!(unpack!(deepcopy(st0), v), METHOD, ws, Δt)
        st.U .*= transpose(phase)
        return pack(st)
    end
    norm(image(v0) - v0) < 1e-10 || error("the uniform plasma is not a fixed point")
    return stack(eachindex(v0)) do j
        e = [i == j ? h : 0.0 for i in eachindex(v0)]
        (image(v0 + e) - image(v0 - e)) / 2h
    end
end

# ---- Φ_EM with the angle g(θ) for θ, around the package's own plasma substep ----

function rotate_fields!(st::CoadjointMaxwellState{<:Any, <:CoadjointFourierBasis}, Δt, g)
    ωp = plasma_frequency(st)
    N = length(st.A2)
    dft = [cis(-2π * (j - 1) * m / N) for m in 0:(N - 1), j in 1:N]
    function rotate(a, e, ω)
        s, c = sincos(g(ω * Δt) / 2)
        return c * a - s / ω * e, c * e + ω * s * a
    end
    st.A1_bar, st.E1_bar = rotate(st.A1_bar, st.E1_bar, ωp)
    pairs = rotate.(dft * st.A2, dft * st.E2, hypot.(st.basis.k, ωp))
    st.A2 .= real.(dft' * first.(pairs)) ./ N
    st.E2 .= real.(dft' * last.(pairs)) ./ N
    return st
end

function modified_step!(st, ws, Δt, g)
    rotate_fields!(st, Δt, g)
    VlasovMethods._maxwell_implicit_plasma_step!(
        st, ws.data, Δt, plasma_frequency(st)^2, 64 * eps(), 60)
    return rotate_fields!(st, Δt, g)
end

below_π(θ) = 2 * atan(θ / 2)
doubled(θ) = 2 * θ

# Growth per step of the non-uniform transverse fields over the second half of the run, which
# ends after 200 steps or where the content leaves the linear range
function growth(st0, ωpΔt, step!)
    st = deepcopy(st0)
    ws = CoadjointMaxwellWorkspace(st)
    Δt = ωpΔt / plasma_frequency(st)
    spread(v) = norm(v .- sum(v) / length(v))
    content = [hypot(spread(st.A2), spread(st.E2))]
    while length(content) <= 200 && content[end] < 1e-3
        step!(st, ws, Δt)
        push!(content, hypot(spread(st.A2), spread(st.E2)))
    end
    n = length(content) - 1
    h = n ÷ 2
    return (content[end] / content[h + 1])^(1 / (n - h))
end

package_step!(st, ws, Δt) = coadjoint_maxwell_step!(st, METHOD, ws, Δt)

function energy_ratios(st0, ωpΔt, step!, steps)
    st = deepcopy(st0)
    ws = CoadjointMaxwellWorkspace(st)
    Δt = ωpΔt / plasma_frequency(st)
    H0 = energy(st)
    ratios = [energy(step!(st, ws, Δt)) / H0 for _ in 1:maximum(steps)]
    return join((@sprintf("%.4g", ratios[n]) for n in steps), "  ")
end

function main()
    println("1. Fixture: H/H0 after 1, 5, 10 and 15 steps")
    for (name, basis) in (("spline 32", spline(32)), ("Fourier 64", fourier(64))),
        x in (LARGE, SMALL)

        @printf("   %-11s ωpΔt = %.3f   %s\n", name, x,
            energy_ratios(fixture(basis), x, package_step!, (1, 5, 10, 15)))
    end

    println("2. Uniform plasma at rest: spectral radius of the step")
    st = uniform_plasma(fourier(16))
    ωp = plasma_frequency(st)
    for x in (2.0, 2.3, SMALL, 3.0, 3.5, 4.5, LARGE, 6.5)
        r = [spectral_radius(wave_map(st, k, x / ωp)) for k in 1:8]
        @printf("   ωpΔt = %.3f   closed form %.6f (k = %d)   Jacobian %.6f\n",
            x, maximum(r), argmax(r), spectral_radius(step_jacobian(st, x / ωp)))
    end
    st = uniform_plasma(fourier(64))
    ωp = plasma_frequency(st)
    k_modes = 1:(st.basis.N ÷ 2 - 1)
    θ_over_π = 0.01:0.0005:2.0
    le_pi = θ_over_π .<= 1.0
    println("   Fourier 64, modes k = $(first(k_modes)):$(last(k_modes)), grid θ_k/π = 0.01:0.0005:2.0:")
    println("   first sampled crossing of radius > 1.001, its θ_k/π, peak radius of the band,")
    println("   and the step where θ_k + φ_k = 2π for m = 0")
    max_le_pi = 0.0
    below_threshold = Int[]
    for k in k_modes
        ω = hypot(st.basis.k[k + 1], ωp)
        r = [spectral_radius(wave_map(st, k, s * π / ω)) for s in θ_over_π]
        max_le_pi = max(max_le_pi, maximum(r[le_pi]))
        i = findfirst(>(1.001), r)
        if i === nothing
            push!(below_threshold, k)
            continue
        end
        j = something(findnext(<=(1.001), r, i), length(r) + 1) - 1
        φ(Δt) = 2 * atan(cayley_argument(Δt * st.basis.v[k + 1]^2 / (2 * HBAR)))
        idx_res = findfirst(s -> s * π + φ(s * π / ω) >= 2π, θ_over_π)
        res = idx_res === nothing ? NaN : θ_over_π[idx_res] * π * ωp / ω
        @printf("   k = %2d   ωpΔt = %.3f   θ_k/π = %.3f   radius %.4f   resonance %.3f\n",
            k, θ_over_π[i] * π * ωp / ω, θ_over_π[i], maximum(r[i:j]), res)
    end
    @printf("   modes staying <= 1.001 over θ_k <= 2π: %s\n",
        isempty(below_threshold) ? "none" : join(below_threshold, ", "))
    @printf("   max(radius - 1) for θ_k <= π over k = %d:%d: %.3e\n",
        first(k_modes), last(k_modes), max_le_pi - 1)

    println("3. Growth per step of a 1e-8 seed on the uniform plasma at rest")
    seeded = uniform_plasma(fourier(32); seed = 1e-8)
    cold = deepcopy(seeded)
    cold.p2_nodes .= 0
    cold.p2_col .= 0
    angle_step(g) = (st, ws, Δt) -> modified_step!(st, ws, Δt, g)
    for (name, st, x, step!) in (
        ("package", seeded, LARGE, package_step!),
        ("angle 2 atan(θ/2)", seeded, LARGE, angle_step(below_π)),
        ("p₂ = 0", cold, LARGE, package_step!),
        ("package", seeded, SMALL, package_step!),
        ("angle 2θ", seeded, SMALL, angle_step(doubled)))
        @printf("   Fourier %-18s ωpΔt = %.3f   %.3f\n", name, x, growth(st, x, step!))
    end
    order4!(st, ws, Δt) = coadjoint_maxwell_step!(
        st, CoadjointMaxwellSplitting(4; max_iterations = 60), ws, Δt)
    for (name, basis) in (("Fourier", fourier(32)), ("spline", spline(32))),
        (order, step!) in ((2, package_step!), (4, order4!))

        st = uniform_plasma(basis; seed = 1e-8)
        print("   $name, order $order, ωpΔt: growth  ")
        for x in (order == 2 ? (1.5:0.25:3.25) : (0.75:0.25:2.5))
            @printf("%.2f: %.3f  ", x, growth(st, x, step!))
        end
        println()
    end

    println("4. Fixture on 32 Fourier modes: H/H0 after 1, 5, 10 and 15 steps")
    st = fixture(fourier(32))
    for (name, x, step!) in (("package", LARGE, package_step!),
        ("angle 2 atan(θ/2)", LARGE, angle_step(below_π)),
        ("package", SMALL, package_step!), ("angle 2θ", SMALL, angle_step(doubled)))
        @printf("   %-18s ωpΔt = %.3f   %s\n", name, x,
            energy_ratios(st, x, step!, (1, 5, 10, 15)))
    end
    return nothing
end

main()
