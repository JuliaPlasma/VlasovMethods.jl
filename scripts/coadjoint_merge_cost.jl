# Measure warm-step allocations and median timings of the coadjoint-orbit Vlasov–Poisson and
# Vlasov–Maxwell integrators across the 29 fixtures (11 bitwise controls and 18 merged paths) in
# Float32 and Float64, and optionally write the post-step states, byte counts and median times
# (seconds) to a serialized `.jls` file.
#
#   julia --startup-file=no --project=scripts scripts/coadjoint_merge_cost.jl [out.jls]
#
# Uses public VlasovMethods constructors only so the same script runs unchanged on any revision.
# Each fixture warms once to compile, measures the minimum bytes over 5 warm steps behind a
# concrete function barrier, runs `GC.gc()`, and records the median of 20 warm steps (resetting
# the state outside the timing).
#
# The B0 fixtures pass the rank of the 2D2V state to `coadjoint_magnetic_hbar`. A revision that
# reads this argument as the number of modes per axis builds them at another ħ, so their states
# do not compare with those of this revision.

using LinearAlgebra: BLAS, qr
using Serialization: serialize
using Statistics: median
using VlasovMethods

BLAS.set_num_threads(1)

function _parse_output_path(args::Vector{String})
    isempty(args) && return nothing
    length(args) == 1 ||
        throw(ArgumentError("expected at most one output path, got $(length(args)) arguments"))
    path = args[1]
    startswith(path, "-") && throw(ArgumentError("unknown flag $path"))
    return path
end

function _measure_step(step_fn::F, reset_fn::R) where {F, R}
    reset_fn()
    step_fn()
    bytes = typemax(Int)
    for _ in 1:5
        reset_fn()
        bytes = min(bytes, @allocated step_fn())
    end
    GC.gc()
    times = Vector{Float64}(undef, 20)
    for k in 1:20
        reset_fn()
        times[k] = @elapsed step_fn()
    end
    return bytes, median(times)
end

function _f0_1d(::Type{T}, L::T) where {T <: AbstractFloat}
    k0 = T(2) * T(π) / L
    inv_norm = inv(sqrt(T(2) * T(π)))
    return (x, v) -> begin
        xT = T(x)
        dv = T(v) - T(0.35)
        (one(T) + T(0.25) * cos(k0 * xT) + T(0.12) * sin(T(2) * k0 * xT)) *
        exp(-T(0.5) * dv^2) * inv_norm
    end
end

function _build_1d_fourier(::Type{T}) where {T <: AbstractFloat}
    L = T(4π)
    N = 32
    r = 4
    hbar = coadjoint_hbar(L, T(4.0), r)
    basis = CoadjointFourierBasis((zero(T), L), N; hbar)
    return CoadjointOrbitDistribution(basis, _f0_1d(T, L); rmax = r)
end

function _build_1d_spline(::Type{T}) where {T <: AbstractFloat}
    L = T(4π)
    N = 32
    r = 4
    hbar = coadjoint_hbar(L, T(4.0), r)
    basis = CoadjointSplineBasis((zero(T), L), N, 3; hbar)
    return CoadjointOrbitDistribution(basis, _f0_1d(T, L); rmax = r)
end

function _build_1d_sine(::Type{T}) where {T <: AbstractFloat}
    K = 32
    basis = CoadjointSineBasis((zero(T), one(T)), K; hbar = T(0.1))
    C = zeros(ComplexF64, K, 2)
    C[1:4, 1] = [1.0, 0.5im, 0.3, -0.2im]
    C[1:4, 2] = [0.2, -0.4, 0.8im, 0.3]
    C = Matrix(qr(C).Q)[:, 1:2]
    S = [sqrt(2 / (K + 1)) * sinpi(m * j / (K + 1)) for j in 1:K, m in 1:K]
    U = Matrix{Complex{T}}(S * C)
    return CoadjointOrbitDistribution(basis, U, T[T(0.6), T(0.4)])
end

function _build_2d_vp(::Type{T}) where {T <: Union{Float32, Float64}}
    Lx, Ly = T(4π), T(3π)
    basis = CoadjointFourierBasis2D((zero(T), Lx), (zero(T), Ly), 8, 6; hbar = one(T))
    kx0, ky0 = T(2π) / Lx, T(2π) / Ly
    sx, sy = T(0.6), T(0.8)
    inv_norm = inv(T(2π) * sx * sy)
    f0 = (x, y, vx, vy) -> (one(T) + T(0.18) * cos(kx0 * T(x) + ky0 * T(y))) *
                           exp(-T(0.5) * ((T(vx) / sx)^2 + (T(vy) / sy)^2)) * inv_norm
    return CoadjointOrbitDistribution2D(basis, f0; q = T(-1.3), rmax = 4)
end

function _build_2d_vp_B0(::Type{T}) where {T <: Union{Float32, Float64}}
    Lx, Ly = T(4π), T(4π)
    B0 = T(1.0)
    ħ = coadjoint_magnetic_hbar(Lx, Ly, B0, T(4.0), 64)
    basis = CoadjointFourierBasis2D(Lx, Ly, 8, 8; hbar = ħ)
    g2(x, y) = one(T) + T(0.08) * cos(T(0.5) * T(x)) + T(0.05) * sin(T(0.5) * T(y))
    Fp(E) = exp(-T(E)) / (T(2) * T(π))
    return coadjoint_landau_distribution(basis, g2, Fp; B0, rmax = 4)
end

function _build_3d_vp(::Type{T}) where {T <: Union{Float32, Float64}}
    Lx, Ly, Lz = T(4π), T(3π), T(2.5π)
    basis = CoadjointFourierBasis3D(
        (zero(T), Lx), (zero(T), Ly), (zero(T), Lz), 6, 4, 4; hbar = one(T))
    kx0, ky0, kz0 = T(2π) / Lx, T(2π) / Ly, T(2π) / Lz
    inv_s2p = inv(sqrt(T(2π)))
    fx = (x, vx) -> (one(T) + T(0.18) * cos(kx0 * T(x))) *
                    exp(-T(0.5) * (T(vx) - T(0.15))^2) * inv_s2p
    fy = (y, vy) -> (one(T) + T(0.14) * sin(ky0 * T(y))) *
                    exp(-T(0.5) * (T(vy) + T(0.12))^2) * inv_s2p
    fz = (z, vz) -> (one(T) + T(0.16) * cos(kz0 * T(z))) *
                    exp(-T(0.5) * (T(vz) - T(0.10))^2) * inv_s2p
    return CoadjointOrbitDistribution3D(basis, fx, fy, fz; q = T(-1.3), rmax = 4)
end

function _build_3d_vp_B0(::Type{T}) where {T <: Union{Float32, Float64}}
    Lx, Ly, Lz = T(4π), T(4π), T(4π)
    B0 = T(1.0)
    ħ = coadjoint_magnetic_hbar(Lx, Ly, B0, T(4.0), 64)
    basis = CoadjointFourierBasis3D(Lx, Ly, Lz, 8, 8, 4; hbar = ħ)
    g3(x, y, z) = one(T) + T(0.08) * cos(T(0.5) * T(x)) + T(0.05) * sin(T(0.5) * T(z))
    Fp(E) = exp(-T(E)) / (T(2) * T(π))
    Fz(vz) = exp(-T(0.5) * T(vz)^2) / sqrt(T(2) * T(π))
    return coadjoint_landau_distribution(basis, g3, Fp, Fz; B0, rmax = 4)
end

function _build_1d_vm(basis)
    T = eltype(basis)
    L = basis.L
    k0 = T(2) * T(π) / L
    σ1, σ2 = T(0.9), T(1.1)
    inv_norm = inv(T(2) * T(π) * σ1 * σ2)
    f0 = (x, v1, v2) -> begin
        xT = T(x)
        d1 = (T(v1) - T(0.3)) / σ1
        d2 = (T(v2) + T(0.2)) / σ2
        (one(T) + T(0.2) * cos(k0 * xT) + T(0.1) * sin(T(2) * k0 * xT)) *
        exp(-T(0.5) * (d1^2 + d2^2)) * inv_norm
    end
    A2_init = x -> T(0.22) * sin(k0 * T(x)) + T(0.08) * cos(T(2) * k0 * T(x))
    E2_init = x -> T(-0.15) * cos(k0 * T(x)) + T(0.07) * sin(T(2) * k0 * T(x))
    return CoadjointMaxwellState(basis, f0, (T(-3.2), T(3.6)), 4, A2_init, E2_init;
        q = T(-1.3), A1_bar = T(0.18), E1_bar = T(-0.14), rmax = 4)
end

function _build_1d_vm_fourier(::Type{T}) where {T <: AbstractFloat}
    L = T(4π)
    hbar = coadjoint_hbar(L, T(4.0), 4)
    return _build_1d_vm(CoadjointFourierBasis((zero(T), L), 32; hbar))
end

function _build_1d_vm_spline(::Type{T}) where {T <: AbstractFloat}
    L = T(4π)
    hbar = coadjoint_hbar(L, T(4.0), 4)
    return _build_1d_vm(CoadjointSplineBasis((zero(T), L), 32, 3; hbar))
end

function _build_2d_vm(::Type{T}) where {T <: Union{Float32, Float64}}
    Lx, Ly = T(4π), T(3π)
    basis = CoadjointFourierBasis2D((zero(T), Lx), (zero(T), Ly), 8, 6; hbar = one(T))
    kx0, ky0 = T(2π) / Lx, T(2π) / Ly
    sx, sy = T(0.6), T(0.8)
    inv_norm = inv(T(2π) * sx * sy)
    f0 = (x, y, vx, vy) -> (one(T) + T(0.15) * cos(kx0 * T(x) + ky0 * T(y))) *
                           exp(-T(0.5) * ((T(vx) / sx)^2 + (T(vy) / sy)^2)) * inv_norm
    Ax_fn = (x, y) -> -T(0.08) * ky0 * sin(kx0 * T(x) + ky0 * T(y)) +
                      T(0.04) * cos(ky0 * T(y))
    Ay_fn = (x, y) -> T(0.08) * kx0 * sin(kx0 * T(x) + ky0 * T(y)) -
                      T(0.06) * kx0 * cos(kx0 * T(x))
    Ex_fn = (x, y) -> T(0.05) * sin(ky0 * T(y)) +
                      T(0.03) * ky0 * cos(kx0 * T(x) - ky0 * T(y))
    Ey_fn = (x, y) -> -T(0.04) * cos(kx0 * T(x)) +
                      T(0.03) * kx0 * cos(kx0 * T(x) - ky0 * T(y))
    return CoadjointMaxwellState2D(basis, f0, Ax_fn, Ay_fn, Ex_fn, Ey_fn;
        q = T(-1.3), rmax = 4, project_coulomb = true)
end

function _build_2d_vm_B0(::Type{T}) where {T <: Union{Float32, Float64}}
    Lx, Ly = T(4π), T(4π)
    B0 = T(1.0)
    ħ = coadjoint_magnetic_hbar(Lx, Ly, B0, T(4.0), 64)
    basis = CoadjointFourierBasis2D(Lx, Ly, 8, 8; hbar = ħ)
    g2(x, y) = one(T) + T(0.08) * cos(T(0.5) * T(x)) + T(0.05) * sin(T(0.5) * T(y))
    Fp(E) = exp(-T(E)) / (T(2) * T(π))
    Ax(x, y) = T(0.03) * sin(T(0.5) * T(y))
    Ay(x, y) = T(0.02) * cos(T(0.5) * T(x))
    Ex(x, y) = T(0.02) * cos(T(0.5) * T(y))
    Ey(x, y) = T(0.015) * sin(T(0.5) * T(x))
    return coadjoint_landau_maxwell_state(basis, g2, Fp, Ax, Ay, Ex, Ey; B0, rmax = 4)
end

function _build_3d_vm(::Type{T}) where {T <: Union{Float32, Float64}}
    Lx, Ly, Lz = T(4π), T(3π), T(2.5π)
    basis = CoadjointFourierBasis3D(
        (zero(T), Lx), (zero(T), Ly), (zero(T), Lz), 6, 4, 4; hbar = one(T))
    kx0, ky0, kz0 = T(2π) / Lx, T(2π) / Ly, T(2π) / Lz
    inv_s2p = inv(sqrt(T(2π)))
    fx = (x, vx) -> (one(T) + T(0.18) * cos(kx0 * T(x))) *
                    exp(-T(0.5) * (T(vx) - T(0.15))^2) * inv_s2p
    fy = (y, vy) -> (one(T) + T(0.14) * sin(ky0 * T(y))) *
                    exp(-T(0.5) * (T(vy) + T(0.12))^2) * inv_s2p
    fz = (z, vz) -> (one(T) + T(0.16) * cos(kz0 * T(z))) *
                    exp(-T(0.5) * (T(vz) - T(0.10))^2) * inv_s2p
    Ax_fn = (x, y, z) -> T(0.14) * sin(ky0 * T(y)) * cos(kz0 * T(z)) +
                         T(0.05) * cos(kz0 * T(z))
    Ay_fn = (x, y, z) -> T(0.12) * cos(kx0 * T(x)) * sin(kz0 * T(z)) -
                         T(0.04) * sin(kx0 * T(x))
    Az_fn = (x, y, z) -> T(0.11) * sin(kx0 * T(x) + ky0 * T(y)) +
                         T(0.06) * cos(ky0 * T(y))
    Ex_fn = (x, y, z) -> T(0.08) * cos(kz0 * T(z)) + T(0.04) * sin(ky0 * T(y))
    Ey_fn = (x, y, z) -> T(0.07) * sin(kx0 * T(x)) - T(0.05) * cos(kz0 * T(z))
    Ez_fn = (x, y, z) -> T(0.06) * cos(ky0 * T(y)) + T(0.03) * sin(kx0 * T(x))
    return CoadjointMaxwellState3D(
        basis, fx, fy, fz, Ax_fn, Ay_fn, Az_fn, Ex_fn, Ey_fn, Ez_fn;
        q = T(-1.3), rmax = 4, project_coulomb = true)
end

function _build_3d_vm_B0(::Type{T}) where {T <: Union{Float32, Float64}}
    Lx, Ly, Lz = T(4π), T(4π), T(4π)
    B0 = T(1.0)
    ħ = coadjoint_magnetic_hbar(Lx, Ly, B0, T(4.0), 64)
    basis = CoadjointFourierBasis3D(Lx, Ly, Lz, 8, 8, 4; hbar = ħ)
    g3(x, y, z) = one(T) + T(0.08) * cos(T(0.5) * T(x)) + T(0.05) * sin(T(0.5) * T(z))
    Fp(E) = exp(-T(E)) / (T(2) * T(π))
    Fz(vz) = exp(-T(0.5) * T(vz)^2) / sqrt(T(2) * T(π))
    Ax(x, y, z) = T(-0.06) + T(0.03) * sin(T(0.5) * T(y))
    Ay(x, y, z) = T(-0.06) + T(0.02) * cos(T(0.5) * T(x))
    Az(x, y, z) = T(-0.06) + T(0.025) * cos(T(0.5) * T(x))
    Ex(x, y, z) = T(0.02) * cos(T(0.5) * T(z))
    Ey(x, y, z) = T(0.015) * sin(T(0.5) * T(x))
    Ez(x, y, z) = T(0.018) * cos(T(0.5) * T(y))
    return coadjoint_landau_maxwell_state(
        basis, g3, Fp, Fz, Ax, Ay, Az, Ex, Ey, Ez; B0, rmax = 4)
end

function _run_vp_fixture(d, method::CoadjointSplitting, τ)
    ws = CoadjointWorkspace(d)
    U0 = copy(d.U)
    reset_fn = () -> copyto!(d.U, U0)
    step_fn = () -> coadjoint_step!(d, method, ws, τ)
    bytes, med_s = _measure_step(step_fn, reset_fn)
    reset_fn()
    step_fn()
    return Any[copy(d.U)], bytes, med_s
end

function _run_vm1d_fixture(st::CoadjointMaxwellState{T},
        method::CoadjointMaxwellSplitting, τ::T) where {T}
    ws = CoadjointMaxwellWorkspace(st; implicit = method.diamagnetic)
    U0 = copy(st.U)
    A1_0 = st.A1_bar
    E1_0 = st.E1_bar
    A2_0 = copy(st.A2)
    E2_0 = copy(st.E2)
    reset_fn = () -> begin
        copyto!(st.U, U0)
        st.A1_bar = A1_0
        st.E1_bar = E1_0
        copyto!(st.A2, A2_0)
        copyto!(st.E2, E2_0)
        return nothing
    end
    step_fn = () -> coadjoint_maxwell_step!(st, method, ws, τ)
    bytes, med_s = _measure_step(step_fn, reset_fn)
    reset_fn()
    step_fn()
    return Any[copy(st.U), copy(st.A2), copy(st.E2), T[st.A1_bar], T[st.E1_bar]],
    bytes, med_s
end

function _run_vm2d_fixture(st::CoadjointMaxwellState2D{T},
        method::CoadjointMaxwellSplitting, τ::T) where {T}
    ws = CoadjointMaxwellWorkspace(st)
    U0 = copy(st.U)
    Ax0, Ay0 = copy(st.Ax), copy(st.Ay)
    Ex0, Ey0 = copy(st.Ex_perp), copy(st.Ey_perp)
    reset_fn = () -> begin
        copyto!(st.U, U0)
        copyto!(st.Ax, Ax0)
        copyto!(st.Ay, Ay0)
        copyto!(st.Ex_perp, Ex0)
        copyto!(st.Ey_perp, Ey0)
        return nothing
    end
    step_fn = () -> coadjoint_maxwell_step!(st, method, ws, τ)
    bytes, med_s = _measure_step(step_fn, reset_fn)
    reset_fn()
    step_fn()
    return Any[copy(st.U), copy(st.Ax), copy(st.Ay), copy(st.Ex_perp), copy(st.Ey_perp)],
    bytes, med_s
end

function _run_vm3d_fixture(st::CoadjointMaxwellState3D{T},
        method::CoadjointMaxwellSplitting, τ::T) where {T}
    ws = CoadjointMaxwellWorkspace(st)
    U0 = copy(st.U)
    Ax0, Ay0, Az0 = copy(st.Ax), copy(st.Ay), copy(st.Az)
    Ex0, Ey0, Ez0 = copy(st.Ex_perp), copy(st.Ey_perp), copy(st.Ez_perp)
    reset_fn = () -> begin
        copyto!(st.U, U0)
        copyto!(st.Ax, Ax0)
        copyto!(st.Ay, Ay0)
        copyto!(st.Az, Az0)
        copyto!(st.Ex_perp, Ex0)
        copyto!(st.Ey_perp, Ey0)
        copyto!(st.Ez_perp, Ez0)
        return nothing
    end
    step_fn = () -> coadjoint_maxwell_step!(st, method, ws, τ)
    bytes, med_s = _measure_step(step_fn, reset_fn)
    reset_fn()
    step_fn()
    return Any[copy(st.U), copy(st.Ax), copy(st.Ay), copy(st.Az),
        copy(st.Ex_perp), copy(st.Ey_perp), copy(st.Ez_perp)], bytes, med_s
end

function main(args::Vector{String})
    out_path = _parse_output_path(args)
    states = Dict{String, Any}()
    bytes = Dict{String, Int}()
    median_s = Dict{String, Float64}()

    for (T, suffix) in ((Float32, "_F32"), (Float64, "_F64"))
        d_f = _build_1d_fourier(T)
        d_s = _build_1d_sine(T)
        d_sp = _build_1d_spline(T)
        d_2d = _build_2d_vp(T)
        d_2d_B0 = _build_2d_vp_B0(T)
        d_3d = _build_3d_vp(T)
        d_3d_B0 = _build_3d_vp_B0(T)
        st_1d_f = _build_1d_vm_fourier(T)
        st_1d_sp = _build_1d_vm_spline(T)
        st_2d = _build_2d_vm(T)
        st_2d_B0 = _build_2d_vm_B0(T)
        st_3d = _build_3d_vm(T)
        st_3d_B0 = _build_3d_vm_B0(T)

        fixtures = (
            ("bitwise/1d_fourier_o2",
                () -> _run_vp_fixture(d_f, CoadjointSplitting(2), T(0.15))),
            ("bitwise/1d_sine_o2",
                () -> _run_vp_fixture(d_s, CoadjointSplitting(2), T(0.1))),
            ("bitwise/1d_spline_o2",
                () -> _run_vp_fixture(d_sp, CoadjointSplitting(2), T(0.15))),
            ("bitwise/1d_spline_o4",
                () -> _run_vp_fixture(d_sp, CoadjointSplitting(4), T(0.15))),
            ("bitwise/2d_vp_o2",
                () -> _run_vp_fixture(d_2d, CoadjointSplitting(2), T(0.12))),
            ("bitwise/3d_vp_o2",
                () -> _run_vp_fixture(d_3d, CoadjointSplitting(2), T(0.12))),
            ("bitwise/1d_vm_fourier_o2_explicit",
                () -> _run_vm1d_fixture(
                    st_1d_f, CoadjointMaxwellSplitting(2; diamagnetic = false), T(0.12))),
            ("bitwise/1d_vm_fourier_o2_implicit",
                () -> _run_vm1d_fixture(
                    st_1d_f, CoadjointMaxwellSplitting(2; diamagnetic = true), T(0.12))),
            ("bitwise/1d_vm_spline_o2_explicit",
                () -> _run_vm1d_fixture(
                    st_1d_sp, CoadjointMaxwellSplitting(2; diamagnetic = false), T(0.12))),
            ("bitwise/2d_vm_o2",
                () -> _run_vm2d_fixture(
                    st_2d, CoadjointMaxwellSplitting(2; diamagnetic = true), T(0.08))),
            ("bitwise/3d_vm_o2",
                () -> _run_vm3d_fixture(
                    st_3d, CoadjointMaxwellSplitting(2; diamagnetic = true), T(0.08))),
            ("bound/1d_fourier_o4",
                () -> _run_vp_fixture(d_f, CoadjointSplitting(4), T(0.15))),
            ("bound/1d_sine_o4",
                () -> _run_vp_fixture(d_s, CoadjointSplitting(4), T(0.1))),
            ("bound/2d_vp_o4",
                () -> _run_vp_fixture(d_2d, CoadjointSplitting(4), T(0.12))),
            # |q B0 τ/2| = 1.25 > π/3 -> nsub >= 2 in every substep (order 2 and order 4).
            ("bound/2d_vp_o2_B0",
                () -> _run_vp_fixture(d_2d_B0, CoadjointSplitting(2), T(2.5))),
            ("bound/2d_vp_o4_B0",
                () -> _run_vp_fixture(d_2d_B0, CoadjointSplitting(4), T(2.5))),
            ("bound/3d_vp_o4",
                () -> _run_vp_fixture(d_3d, CoadjointSplitting(4), T(0.12))),
            ("bound/3d_vp_o2_B0",
                () -> _run_vp_fixture(d_3d_B0, CoadjointSplitting(2), T(2.5))),
            ("bound/3d_vp_o4_B0",
                () -> _run_vp_fixture(d_3d_B0, CoadjointSplitting(4), T(2.5))),
            ("bound/1d_vm_fourier_o4_explicit",
                () -> _run_vm1d_fixture(
                    st_1d_f, CoadjointMaxwellSplitting(4; diamagnetic = false), T(0.12))),
            ("bound/1d_vm_fourier_o4_implicit",
                () -> _run_vm1d_fixture(
                    st_1d_f, CoadjointMaxwellSplitting(4; diamagnetic = true), T(0.12))),
            ("bound/1d_vm_spline_o4_explicit",
                () -> _run_vm1d_fixture(
                    st_1d_sp, CoadjointMaxwellSplitting(4; diamagnetic = false), T(0.12))),
            ("bound/1d_vm_spline_o4_implicit",
                () -> _run_vm1d_fixture(
                    st_1d_sp, CoadjointMaxwellSplitting(4; diamagnetic = true), T(0.12))),
            ("bound/2d_vm_o4",
                () -> _run_vm2d_fixture(
                    st_2d, CoadjointMaxwellSplitting(4; diamagnetic = true), T(0.08))),
            # |q B0 τ| = 0.8 > 0.5 -> n_cyc >= 2 in every 2D VM substep.
            ("bound/2d_vm_o2_B0",
                () -> _run_vm2d_fixture(
                    st_2d_B0, CoadjointMaxwellSplitting(2; diamagnetic = true), T(0.8))),
            ("bound/2d_vm_o4_B0",
                () -> _run_vm2d_fixture(
                    st_2d_B0, CoadjointMaxwellSplitting(4; diamagnetic = true), T(0.8))),
            ("bound/3d_vm_o4",
                () -> _run_vm3d_fixture(
                    st_3d, CoadjointMaxwellSplitting(4; diamagnetic = true), T(0.08))),
            # |q B0 τ/2| = 0.6 > 0.5 -> n_cyc >= 2 in every 3D VM substep.
            ("bound/3d_vm_o2_B0",
                () -> _run_vm3d_fixture(
                    st_3d_B0, CoadjointMaxwellSplitting(2; diamagnetic = true), T(1.2))),
            ("bound/3d_vm_o4_B0",
                () -> _run_vm3d_fixture(
                    st_3d_B0, CoadjointMaxwellSplitting(4; diamagnetic = true), T(1.2)))
        )

        for (name, runner) in fixtures
            key = name * suffix
            st_vec, b, med = runner()
            states[key] = st_vec
            bytes[key] = b
            median_s[key] = med
            println(rpad(key, 42), lpad(b, 8), " bytes  ",
                lpad(round(1e3 * med; digits = 4), 10), " ms")
        end
    end

    if out_path !== nothing
        mkpath(dirname(abspath(out_path)))
        serialize(out_path, Dict{String, Any}(
            "states" => states, "bytes" => bytes, "median_s" => median_s))
    end

    root = pkgdir(VlasovMethods)
    commit = ispath(joinpath(root, ".git")) ?
             readchomp(`git -C $root describe --always --dirty --abbrev=8`) :
             "of no git checkout, at $root"
    println("VlasovMethods ", commit, ", VERSION = ", VERSION, ", check_bounds = ",
        Base.JLOptions().check_bounds, ", BLAS threads = ", BLAS.get_num_threads(),
        ", load average = ", round.(Sys.loadavg(); digits = 1))
    return nothing
end

if abspath(PROGRAM_FILE) == @__FILE__
    main(ARGS)
end
