# Shared dimension-generic helpers, Val-axis traits, workspaces, Peierls decomposition, Leray
# projection, step kernels, and kinetic energy for 2D2V and 3D3V periodic Fourier coadjoint-orbit
# Vlasov–Maxwell states.

# Peierls gauge phase q Λ / ħ of the gauge function Λ.
@inline function _peierls_gauge_phase(
        q::T, Λ_val::T, hbar::T) where {T <: Union{Float32, Float64}}
    return (q * Λ_val) / hbar
end

# Time-integrated current im * (q / k) * Δn of one nonzero Fourier mode.
@inline function _current_mode(
        q::T, k::T, dn::Complex{T}) where {T <: Union{Float32, Float64}}
    qk = q / k
    return Complex{T}(-qk * imag(dn), qk * real(dn))
end

# Axis index maps and traits shared by 2D (D = 2) and 3D (D = 3) Maxwell kernels. Along the axis
# runs index `m`, across it `t::CartesianIndex{D - 1}` in grid order; `_along` maps `(m, t)` to
# `CartesianIndex{D}`, and `_across` maps `CartesianIndex{D}` back to `t`.
@inline _along(::Val{1}, m::Int, t::CartesianIndex{1}) = CartesianIndex(m, t[1])
@inline _along(::Val{2}, m::Int, t::CartesianIndex{1}) = CartesianIndex(t[1], m)
@inline _along(::Val{1}, m::Int, t::CartesianIndex{2}) = CartesianIndex(m, t[1], t[2])
@inline _along(::Val{2}, m::Int, t::CartesianIndex{2}) = CartesianIndex(t[1], m, t[2])
@inline _along(::Val{3}, m::Int, t::CartesianIndex{2}) = CartesianIndex(t[1], t[2], m)

@inline _axis_index(::Val{1}, i::Int, j::Int, l::Int) = i
@inline _axis_index(::Val{2}, i::Int, j::Int, l::Int) = j
@inline _axis_index(::Val{3}, i::Int, j::Int, l::Int) = l

@inline _across(::Val{1}, I::CartesianIndex{2}) = CartesianIndex(I[2])
@inline _across(::Val{2}, I::CartesianIndex{2}) = CartesianIndex(I[1])
@inline _across(::Val{1}, I::CartesianIndex{3}) = CartesianIndex(I[2], I[3])
@inline _across(::Val{2}, I::CartesianIndex{3}) = CartesianIndex(I[1], I[3])
@inline _across(::Val{3}, I::CartesianIndex{3}) = CartesianIndex(I[1], I[2])
@inline _across(::Val{1}, i::Int, j::Int, l::Int) = (j, l)
@inline _across(::Val{2}, i::Int, j::Int, l::Int) = (i, l)
@inline _across(::Val{3}, i::Int, j::Int, l::Int) = (i, j)

@inline _axis_lengths(b::CoadjointFourierBasis2D, ::Val{1}) = (b.Nx, b.Ny)
@inline _axis_lengths(b::CoadjointFourierBasis2D, ::Val{2}) = (b.Ny, b.Nx)
@inline _axis_lengths(b::CoadjointFourierBasis3D, ::Val{1}) = (b.Nx, b.Ny, b.Nz)
@inline _axis_lengths(b::CoadjointFourierBasis3D, ::Val{2}) = (b.Ny, b.Nx, b.Nz)
@inline _axis_lengths(b::CoadjointFourierBasis3D, ::Val{3}) = (b.Nz, b.Nx, b.Ny)

@inline _axis_k_d1(b::CoadjointFourierBasis2D, ::Val{1}) = b.kx_d1
@inline _axis_k_d1(b::CoadjointFourierBasis2D, ::Val{2}) = b.ky_d1
@inline _axis_k_d1(b::CoadjointFourierBasis3D, ::Val{1}) = b.kx_d1
@inline _axis_k_d1(b::CoadjointFourierBasis3D, ::Val{2}) = b.ky_d1
@inline _axis_k_d1(b::CoadjointFourierBasis3D, ::Val{3}) = b.kz_d1

@inline _axis_v(b::CoadjointFourierBasis2D, ::Val{1}) = b.vx
@inline _axis_v(b::CoadjointFourierBasis2D, ::Val{2}) = b.vy
@inline _axis_v(b::CoadjointFourierBasis3D, ::Val{1}) = b.vx
@inline _axis_v(b::CoadjointFourierBasis3D, ::Val{2}) = b.vy
@inline _axis_v(b::CoadjointFourierBasis3D, ::Val{3}) = b.vz

# Area (2D) or volume (3D) of a strip/slab across the axis, turning the k = 0 flux into the
# k = 0 current density.
@inline _axis_strip(b::CoadjointFourierBasis2D, ::Val{1}) = b.Lx * b.hy
@inline _axis_strip(b::CoadjointFourierBasis2D, ::Val{2}) = b.hx * b.Ly
@inline _axis_strip(b::CoadjointFourierBasis3D, ::Val{1}) = (b.Lx * b.hy) * b.hz
@inline _axis_strip(b::CoadjointFourierBasis3D, ::Val{2}) = (b.hx * b.Ly) * b.hz
@inline _axis_strip(b::CoadjointFourierBasis3D, ::Val{3}) = (b.hx * b.hy) * b.Lz

@inline _axis_field(st::CoadjointMaxwellState2D, ::Val{1}) = st.Ax
@inline _axis_field(st::CoadjointMaxwellState2D, ::Val{2}) = st.Ay
@inline _axis_field(st::CoadjointMaxwellState3D, ::Val{1}) = st.Ax
@inline _axis_field(st::CoadjointMaxwellState3D, ::Val{2}) = st.Ay
@inline _axis_field(st::CoadjointMaxwellState3D, ::Val{3}) = st.Az

@inline _axis_E_field(st::CoadjointMaxwellState2D, ::Val{1}) = st.Ex_perp
@inline _axis_E_field(st::CoadjointMaxwellState2D, ::Val{2}) = st.Ey_perp
@inline _axis_E_field(st::CoadjointMaxwellState3D, ::Val{1}) = st.Ex_perp
@inline _axis_E_field(st::CoadjointMaxwellState3D, ::Val{2}) = st.Ey_perp
@inline _axis_E_field(st::CoadjointMaxwellState3D, ::Val{3}) = st.Ez_perp

@inline _axis_name(::Val{1}) = "x"
@inline _axis_name(::Val{2}) = "y"
@inline _axis_name(::Val{3}) = "z"

# With B0 ≠ 0, the Landau-gauge shift of the kinetic velocity along x or y at the first index
# `t1` across the axis (y for x, x for y), added to q A_bar, and the Brillouin bound π ħ / h of
# the axis that the shifted velocity is wrapped into; z carries no shift.
@inline function _landau_shift(
        b::Union{CoadjointFourierBasis2D, CoadjointFourierBasis3D}, qB0, ::Val{1}, t1::Int)
    return -(qB0 * (b.y[t1] - first(b.y_domain)))
end

@inline function _landau_shift(
        b::Union{CoadjointFourierBasis2D, CoadjointFourierBasis3D}, qB0, ::Val{2}, t1::Int)
    return qB0 * (b.x[t1] - first(b.x_domain))
end

@inline _landau_shift(::CoadjointFourierBasis3D, qB0, ::Val{3}, ::Int) = zero(qB0)

@inline function _axis_vmax(b::CoadjointFourierBasis2D{T}, ::Val{d}) where {T, d}
    return (T(π) * b.hbar) / (d == 1 ? b.hx : b.hy)
end

@inline function _axis_vmax(b::CoadjointFourierBasis3D{T}, ::Val{d}) where {T, d}
    return (T(π) * b.hbar) / (d == 1 ? b.hx : d == 2 ? b.hy : b.hz)
end

function _check_maxwell_nd_dims(
        basis::Union{CoadjointFourierBasis2D, CoadjointFourierBasis3D},
        U::AbstractArray{<:Any, N}, Λ::AbstractVector,
        fields::NTuple{M, AbstractArray}, field_names::NTuple{M, String},
        context::AbstractString) where {N, M}
    dims = size(basis)
    spatial = ntuple(d -> size(U, d), _nd_dim_val(basis))
    spatial == dims || throw(DimensionMismatch(
        "$context: U has spatial size $spatial, expected $dims"))
    R = size(U, N)
    length(Λ) == R || throw(DimensionMismatch(
        "$context: Λ has length $(length(Λ)), expected $R"))
    for (fld, name) in zip(fields, field_names)
        size(fld) == dims || throw(DimensionMismatch(
            "$context: $name has size $(size(fld)), expected $dims"))
    end
    N_tot = length(basis)
    1 <= R <= N_tot || throw(ArgumentError(
        "$context: rank R = $R must lie in 1:$N_tot"))
    return nothing
end

@inline _typed_array(::Type{T}, ::Val{D}, x::AbstractArray) where {T, D} = Array{T, D}(x)

function _validate_maxwell_nd_state(
        basis::Union{CoadjointFourierBasis2D{T}, CoadjointFourierBasis3D{T}},
        @nospecialize(U::AbstractArray{<:Number, N}),
        @nospecialize(Λ::AbstractVector{<:Real}),
        fields::NTuple{M, AbstractArray},
        field_names::NTuple{M, String},
        @nospecialize(q::Real),
        context::AbstractString) where {N, M, T <: Union{Float32, Float64}}
    D_val = _nd_dim_val(basis)
    Base.require_one_based_indexing(U, Λ, fields...)
    _check_maxwell_nd_dims(basis, U, Λ, fields, field_names, context)
    q_T = _validate_charge(T, q, context)
    !(eltype(U) === Bool || eltype(U) === Complex{Bool}) || throw(ArgumentError(
        "$context: U entries must be numeric, not Bool"))
    eltype(Λ) !== Bool || throw(ArgumentError(
        "$context: Λ entries must be real numbers, not Bool"))
    for (fld, name) in zip(fields, field_names)
        eltype(fld) !== Bool || throw(ArgumentError(
            "$context: $name entries must be real numbers, not Bool"))
    end
    U_T = Array{Complex{T}, N}(U)
    Λ_T = Vector{T}(Λ)
    fields_T = ntuple(k -> _typed_array(T, D_val, fields[k]), Val(M))
    all(isfinite, U_T) || throw(ArgumentError(
        "$context: U contains non-finite entries in Complex{$T}"))
    all(isfinite, Λ_T) || throw(ArgumentError(
        "$context: Λ contains non-finite entries in $T"))
    all(>=(zero(T)), Λ_T) || throw(ArgumentError(
        "$context: Λ entries must be non-negative in $T"))
    for (fld, name) in zip(fields_T, field_names)
        all(isfinite, fld) || throw(ArgumentError(
            "$context: $name contains non-finite entries in $T"))
    end
    return q_T, U_T, Λ_T, fields_T
end

function _check_maxwell_nd_shape(
        st::Union{CoadjointMaxwellState2D, CoadjointMaxwellState3D},
        context::AbstractString)
    R = size(st.U, ndims(st.U))
    length(st.Λ) == R || throw(DimensionMismatch(
        "$context: st.Λ has length $(length(st.Λ)), expected $R"))
    return nothing
end

function _init_maxwell_nd_field(
        basis::Union{CoadjointFourierBasis2D{T}, CoadjointFourierBasis3D{T}},
        @nospecialize(vals::AbstractArray), name::AbstractString;
        caller::AbstractString = basis isa CoadjointFourierBasis2D ?
                                 "CoadjointMaxwellState2D" : "CoadjointMaxwellState3D") where {
        T <: Union{Float32, Float64}}
    D = _nd_dim(basis)
    dims = size(basis)
    kind = D == 2 ? "2D matrix" : "3D array"
    ndims(vals) == D || throw(DimensionMismatch(
        "$caller: $name must be a $kind of size $dims, " *
        "got $(ndims(vals))D array of size $(size(vals))"))
    eltype(vals) <: Real || throw(ArgumentError(
        "$caller: $name must have real entries, got $(typeof(vals))"))
    Base.require_one_based_indexing(vals)
    size(vals) == dims || throw(DimensionMismatch(
        "$caller: $name has size $(size(vals)), expected $dims"))
    (eltype(vals) !== Bool &&
     (isconcretetype(eltype(vals)) || !any(x -> x isa Bool, vals))) ||
        throw(ArgumentError(
            "$caller: $name entries must be real numbers, not Bool"))
    out = _typed_array(T, _nd_dim_val(basis), vals)
    all(isfinite, out) || throw(ArgumentError(
        "$caller: $name contains non-finite entries in $T"))
    return out
end

function _init_maxwell_nd_field(
        basis::Union{CoadjointFourierBasis2D{T}, CoadjointFourierBasis3D{T}},
        @nospecialize(g), name::AbstractString;
        caller::AbstractString = basis isa CoadjointFourierBasis2D ?
                                 "CoadjointMaxwellState2D" : "CoadjointMaxwellState3D",
        require_real::Bool = basis isa CoadjointFourierBasis3D) where {
        T <: Union{Float32, Float64}}
    D = _nd_dim(basis)
    dims = size(basis)
    pt1 = _grid_point(basis, oneunit(CartesianIndex{D}))
    if !applicable(g, pt1...)
        expected = D == 2 ? "AbstractMatrix{<:Real} or callable g(x, y)" :
                   "AbstractArray{<:Real, 3} or callable g(x, y, z)"
        throw(ArgumentError(
            "$caller: $name must be an $expected, got $(typeof(g))"))
    end
    out = Array{T}(undef, dims)
    for I in CartesianIndices(dims)
        pt = _grid_point(basis, I)
        raw = g(pt...)
        if raw isa Bool || (require_real && !(raw isa Real))
            throw(ArgumentError(
                "$caller: $name returned non-real value $raw at $pt"))
        end
        v = convert(T, raw)
        isfinite(v) || throw(ArgumentError(
            "$caller: $name returned non-finite value $raw at $pt"))
        out[I] = v
    end
    return out
end

# Peierls gauge decomposition of A along the axis, A = A_bar + ∂ λ: writes the mean `A_bar` of A
# along the axis and λ, from the Nyquist-zeroed first-derivative wavenumbers `k_d1`, into the real
# part of `λ`. `A_c`, `hat_a` and `hat_b` are scratch, and may be `λ` itself when `plan_f` and
# `plan_b` are in-place 1D FFTs along the axis.
function _peierls_lambda!(A_bar::Array{T, Dm1}, λ::Array{Complex{T}, D},
        A_c::Array{Complex{T}, D}, hat_a::Array{Complex{T}, D},
        hat_b::Array{Complex{T}, D}, plan_f, plan_b, k_d1::Vector{T},
        A::Array{T, D}, axis::Val) where {D, Dm1, T <: Union{Float32, Float64}}
    N_along = length(k_d1)
    invN = inv(T(N_along))
    @inbounds for I in CartesianIndices(A)
        A_c[I] = Complex{T}(A[I])
    end
    mul!(hat_a, plan_f, A_c)
    @inbounds for t in CartesianIndices(A_bar)
        I1 = _along(axis, 1, t)
        A_bar[t] = real(hat_a[I1]) * invN
        hat_b[I1] = zero(Complex{T})
        for m in 2:N_along
            I = _along(axis, m, t)
            k = k_d1[m]
            if iszero(k)
                hat_b[I] = zero(Complex{T})
            else
                val = hat_a[I]
                # val / (im * k) = (imag(val) - im * real(val)) / k
                hat_b[I] = Complex{T}(imag(val) / k, -real(val) / k)
            end
        end
    end
    mul!(λ, plan_b, hat_b)
    return nothing
end

# Mean `A_bar` of A along the axis and the Peierls gauge factor cis(q λ / ħ) of the remainder in
# `G_phase`, with in-place 1D FFT plans `plan_f` and `plan_b` along the axis on `G_phase`.
function _peierls_decompose!(G_phase::Array{Complex{T}, D}, A_bar::Array{T, Dm1},
        plan_f, plan_b,
        basis::Union{CoadjointFourierBasis2D{T}, CoadjointFourierBasis3D{T}},
        q::T, A::Array{T, D}, axis::Val) where {D, Dm1, T <: Union{Float32, Float64}}
    _peierls_lambda!(A_bar, G_phase, G_phase, G_phase, G_phase, plan_f, plan_b,
        _axis_k_d1(basis, axis), A, axis)
    hbar = basis.hbar
    @inbounds for I in CartesianIndices(G_phase)
        G_phase[I] = cis(_peierls_gauge_phase(q, real(G_phase[I]), hbar))
    end
    return nothing
end

# Allocating Peierls decomposition of A along `axis`, returning `(A_bar, G_phase)`.
function _peierls_decompose(
        basis::Union{CoadjointFourierBasis2D{T}, CoadjointFourierBasis3D{T}},
        q::T, A::Array{T, D}, axis::Val{d}) where {D, d, T <: Union{Float32, Float64}}
    A_bar = Array{T}(undef, Base.tail(_axis_lengths(basis, axis)))
    G = Array{Complex{T}, D}(undef, size(A))
    _peierls_decompose!(G, A_bar, plan_fft!(G, d), plan_ifft!(G, d), basis, q, A, axis)
    return A_bar, G
end

function _maxwell_nd_density_poisson!(n::Array{T, D}, ϕ_buf::Array{Complex{T}, D},
        ϕ_hat::Array{Complex{T}, D}, plan_f, plan_b,
        st::Union{CoadjointMaxwellState2D{T}, CoadjointMaxwellState3D{T}}) where {
        D, T <: Union{Float32, Float64}}
    basis = st.basis
    U = st.U
    Λ = st.Λ
    q = st.q
    R = size(U, ndims(U))
    inv_dV = inv(_cell_volume(basis))

    @inbounds for I in CartesianIndices(n)
        s = zero(T)
        for a in 1:R
            s += Λ[a] * abs2(U[I, a])
        end
        nI = s * inv_dV
        n[I] = nI
        ϕ_buf[I] = Complex{T}(nI)
    end
    mul!(ϕ_buf, plan_f, ϕ_buf)
    G_hat = basis.G_hat
    @inbounds for I in CartesianIndices(n)
        ph = (q * G_hat[I]) * ϕ_buf[I]
        ϕ_hat[I] = ph
        ϕ_buf[I] = ph
    end
    mul!(ϕ_buf, plan_b, ϕ_buf)
    return nothing
end

# Spectral divergence max |∇ ⋅ v| from pre-transformed Fourier fields `vh` using Nyquist-zeroed
# `k_d1`, reusing `div_buf` and inverse FFT plan `plan_b`.
function _div_nd_hat_max!(div_buf::Array{Complex{T}, D},
        vh::NTuple{D, Array{Complex{T}, D}}, plan_b,
        basis::Union{CoadjointFourierBasis2D{T}, CoadjointFourierBasis3D{T}}) where {
        D, T <: Union{Float32, Float64}}
    if basis isa CoadjointFourierBasis2D{T}
        vhx, vhy = vh
        kx_d1, ky_d1 = basis.kx_d1, basis.ky_d1
        @inbounds for j in 1:(basis.Ny)
            kyj = ky_d1[j]
            for i in 1:(basis.Nx)
                s = kx_d1[i] * vhx[i, j] + kyj * vhy[i, j]
                div_buf[i, j] = Complex{T}(-imag(s), real(s))
            end
        end
    else
        vhx, vhy, vhz = vh
        kx_d1, ky_d1, kz_d1 = basis.kx_d1, basis.ky_d1, basis.kz_d1
        @inbounds for l in 1:(basis.Nz)
            kzl = kz_d1[l]
            for j in 1:(basis.Ny)
                kyj = ky_d1[j]
                for i in 1:(basis.Nx)
                    s = kx_d1[i] * vhx[i, j, l] + kyj * vhy[i, j, l] + kzl * vhz[i, j, l]
                    div_buf[i, j, l] = Complex{T}(-imag(s), real(s))
                end
            end
        end
    end
    mul!(div_buf, plan_b, div_buf)
    dmax = zero(T)
    @inbounds for val in div_buf
        dmax = max(dmax, abs(real(val)))
    end
    return dmax
end

# Exact Peierls gauge-covariant kinetic energy along `axis`, (1/2) Σ_a Λ_a Σ (p - q A_bar)^2
# |FFT(conj(G) U_a)|^2 / N, with the Peierls gauge factor stored in `G` and scratch `W`. With
# B0 ≠ 0, along x and y the velocity carries the Landau shift and is wrapped into the Brillouin
# zone, as in the magnetic substeps, and along x the orbital also takes the Landau-x gauge factor
# `G_xy`.
function _peierls_kinetic_energy!(G::Array{Complex{T}, D}, W::Array{Complex{T}, D},
        st::Union{CoadjointMaxwellState2D{T}, CoadjointMaxwellState3D{T}},
        G_xy::Matrix{Complex{T}}, axis::Val{d}) where {
        D, d, T <: Union{Float32, Float64}}
    basis = st.basis
    U = st.U
    Λ = st.Λ
    q = st.q
    has_B0 = !iszero(st.B0) && d != 3
    qB0 = q * st.B0
    Vmax = _axis_vmax(basis, axis)
    lengths = _axis_lengths(basis, axis)
    N_along = lengths[1]
    plan_f = plan_fft!(G, d)
    plan_b = plan_ifft!(G, d)
    A_bar = Array{T}(undef, Base.tail(lengths))
    _peierls_decompose!(G, A_bar, plan_f, plan_b, basis, q, _axis_field(st, axis), axis)
    invN = inv(T(N_along))
    v_grid = _axis_v(basis, axis)
    energy = zero(T)
    for a in axes(U, D + 1)
        la = Λ[a]
        iszero(la) && continue
        @inbounds for I in CartesianIndices(G)
            g = has_B0 && d == 1 ? conj(G[I]) * G_xy[I[1], I[2]] : conj(G[I])
            W[I] = g * U[I, a]
        end
        mul!(W, plan_f, W)
        w = (T(0.5) * la) * invN
        @inbounds for I in CartesianIndices(G)
            t = _across(axis, I)
            qAb = q * A_bar[t]
            has_B0 && (qAb += _landau_shift(basis, qB0, axis, t[1]))
            v_raw = v_grid[I[d]] - qAb
            v = has_B0 ? _wrap_brillouin(v_raw, Vmax) : v_raw
            energy += w * (v * v) * abs2(W[I])
        end
    end
    return energy
end

# On-the-fly Leray projection `I - u uᵀ` with `u = k_d1 / ‖k_d1‖` and per-axis Nyquist removal.
# The Nyquist-zeroed first derivative cannot see the Nyquist mode of a component along its own
# axis, so the Peierls substeps would not couple it to the orbitals.
@inline function _leray_k_tuple(
        b::CoadjointFourierBasis2D{T}, I::CartesianIndex{2}) where {T}
    return (b.kx_d1[I[1]], b.ky_d1[I[2]])
end

@inline function _leray_k_tuple(
        b::CoadjointFourierBasis3D{T}, I::CartesianIndex{3}) where {T}
    return (b.kx_d1[I[1]], b.ky_d1[I[2]], b.kz_d1[I[3]])
end

@inline function _leray_kn(
        ::CoadjointFourierBasis2D{T}, ::CartesianIndex{2}, k::NTuple{2, T}) where {T}
    kd2 = k[1] * k[1] + k[2] * k[2]
    return kd2 >= floatmin(T) ? sqrt(kd2) : hypot(k[1], k[2])
end

@inline function _leray_kn(
        b::CoadjointFourierBasis3D{T}, I::CartesianIndex{3}, ::NTuple{3, T}) where {T}
    kd2 = b.k2_d1[I]
    return kd2 > zero(T) ? sqrt(kd2) : zero(T)
end

function _leray_project_hat!(hat::NTuple{D, Array{Complex{T}, D}},
        basis::Union{CoadjointFourierBasis2D{T}, CoadjointFourierBasis3D{T}}) where {
        D, T <: Union{Float32, Float64}}
    nyq = map(n -> n ÷ 2 + 1, size(basis))
    @inbounds for I in CartesianIndices(size(basis))
        k = _leray_k_tuple(basis, I)
        kn = _leray_kn(basis, I, k)
        h0 = ntuple(d -> hat[d][I], Val(D))
        h = if kn > zero(T)
            u = map(kd -> kd / kn, k)
            dot_u = D == 2 ? (u[1] * h0[1] + u[2] * h0[2]) :
                    ((u[1] * h0[1] + u[2] * h0[2]) + u[3] * h0[3])
            map((hd, ud) -> hd - ud * dot_u, h0, u)
        else
            h0
        end
        for d in 1:D
            hat[d][I] = I[d] == nyq[d] ? zero(Complex{T}) : h[d]
        end
    end
    return nothing
end

function _leray_project_nd!(v::NTuple{D, Array{T, D}},
        vh::NTuple{D, Array{Complex{T}, D}}, plan_f, plan_b,
        basis::Union{CoadjointFourierBasis2D{T}, CoadjointFourierBasis3D{T}}) where {
        D, T <: Union{Float32, Float64}}
    for d in 1:D
        vd, vhd = v[d], vh[d]
        @inbounds for I in CartesianIndices(vd)
            vhd[I] = Complex{T}(vd[I])
        end
        mul!(vhd, plan_f, vhd)
    end
    _leray_project_hat!(vh, basis)
    for d in 1:D
        vd, vhd = v[d], vh[d]
        mul!(vhd, plan_b, vhd)
        @inbounds for I in CartesianIndices(vd)
            vd[I] = real(vhd[I])
        end
    end
    return nothing
end

function _leray_project_nd_pair!(
        basis::Union{CoadjointFourierBasis2D{T}, CoadjointFourierBasis3D{T}},
        A::NTuple{D, Array{T, D}}, E::NTuple{D, Array{T, D}}) where {
        D, T <: Union{Float32, Float64}}
    dims = size(basis)
    vh = ntuple(_ -> Array{Complex{T}, D}(undef, dims), Val(D))
    plan_f = plan_fft!(vh[1])
    plan_b = plan_ifft!(vh[1])
    _leray_project_nd!(A, vh, plan_f, plan_b, basis)
    _leray_project_nd!(E, vh, plan_f, plan_b, basis)
    return nothing
end

struct _MaxwellFourierNDWorkspaceData{
    D, N, Dm1, T <: Union{Float32, Float64},
    PFND, PBND, PFAX, PBAX, PFU, PBU
}
    B0::T
    G_xy::Matrix{Complex{T}}
    U_tmp::Array{Complex{T}, N}
    n0::Array{T, D}
    ϕ::Array{T, D}
    A_bar::NTuple{D, Array{T, Dm1}}
    J0::NTuple{D, Array{T, Dm1}}
    G_phase::Array{Complex{T}, D}
    G_axis::NTuple{D, Array{Complex{T}, D}}
    ΔQ::NTuple{D, Array{T, D}}
    buf::NTuple{D, Array{Complex{T}, D}}
    hat::NTuple{D, Array{Complex{T}, D}}
    plan_f_nd::PFND
    plan_b_nd::PBND
    plan_f_axis::PFAX
    plan_b_axis::PBAX
    plan_f_U::PFU
    plan_b_U::PBU

    # Inner constructor binds `Dm1` explicitly via `::Val{Dm1}` so the default outer constructor
    # with `A_bar::NTuple{D, Array{T, Dm1}}` (where `Dm1` is unbound for `D == 0`) is not emitted.
    function _MaxwellFourierNDWorkspaceData(
            ::Val{Dm1}, B0::T, G_xy::Matrix{Complex{T}}, U_tmp::Array{Complex{T}, N},
            n0::Array{T, D}, ϕ::Array{T, D},
            A_bar::NTuple{D, Array{T, Dm1}}, J0::NTuple{D, Array{T, Dm1}},
            G_phase::Array{Complex{T}, D}, G_axis::NTuple{D, Array{Complex{T}, D}},
            ΔQ::NTuple{D, Array{T, D}}, buf::NTuple{D, Array{Complex{T}, D}},
            hat::NTuple{D, Array{Complex{T}, D}},
            plan_f_nd::PFND, plan_b_nd::PBND, plan_f_axis::PFAX, plan_b_axis::PBAX,
            plan_f_U::PFU, plan_b_U::PBU) where {
            D, N, Dm1, T <: Union{Float32, Float64},
            PFND, PBND, PFAX, PBAX, PFU, PBU}
        return new{D, N, Dm1, T, PFND, PBND, PFAX, PBAX, PFU, PBU}(
            B0, G_xy, U_tmp, n0, ϕ, A_bar, J0, G_phase, G_axis, ΔQ, buf, hat,
            plan_f_nd, plan_b_nd, plan_f_axis, plan_b_axis, plan_f_U, plan_b_U)
    end
end

@inline _axis_bar(data::_MaxwellFourierNDWorkspaceData, ::Val{d}) where {d} = (
    data.A_bar[d], data.J0[d])
@inline _axis_peierls_phase(data::_MaxwellFourierNDWorkspaceData, ::Val{d}) where {d} = data.G_axis[d]
@inline _axis_current(data::_MaxwellFourierNDWorkspaceData, ::Val{d}) where {d} = data.ΔQ[d]
@inline _axis_plans(data::_MaxwellFourierNDWorkspaceData, ::Val{d}) where {d} = (
    data.plan_f_axis[d], data.plan_b_axis[d], data.plan_f_U[d], data.plan_b_U[d])

function _build_maxwell_nd_workspace_data(
        basis::Union{CoadjointFourierBasis2D{T}, CoadjointFourierBasis3D{T}},
        R::Int, q::T, B0::T) where {T <: Union{Float32, Float64}}
    D_val = _nd_dim_val(basis)
    dims = size(basis)
    G_xy = _build_landau_gauge_xy(
        T, basis.x, basis.y, first(basis.x_domain), first(basis.y_domain),
        q, B0, basis.hbar)
    U_tmp = zeros(Complex{T}, dims..., R)
    n0 = Array{T}(undef, dims)
    ϕ = zeros(T, dims)
    A_bar = ntuple(d -> zeros(T, Base.tail(_axis_lengths(basis, Val(d)))), D_val)
    J0 = ntuple(d -> Array{T}(undef, Base.tail(_axis_lengths(basis, Val(d)))), D_val)
    G_phase = zeros(Complex{T}, dims)
    G_axis = ntuple(_ -> zeros(Complex{T}, dims), D_val)
    ΔQ = ntuple(_ -> zeros(T, dims), D_val)
    buf = ntuple(_ -> zeros(Complex{T}, dims), D_val)
    hat = ntuple(_ -> zeros(Complex{T}, dims), D_val)

    plan_f_nd = plan_fft(buf[1])
    plan_b_nd = plan_ifft(hat[1])
    plan_f_axis = ntuple(d -> plan_fft(buf[1], d), D_val)
    plan_b_axis = ntuple(d -> plan_ifft(hat[1], d), D_val)
    plan_f_U = ntuple(d -> plan_fft!(U_tmp, d), D_val)
    plan_b_U = ntuple(d -> plan_ifft!(U_tmp, d), D_val)

    Dm1_val = basis isa CoadjointFourierBasis2D{T} ? Val(1) : Val(2)
    return _MaxwellFourierNDWorkspaceData(
        Dm1_val, B0, G_xy, U_tmp, n0, ϕ, A_bar, J0, G_phase, G_axis, ΔQ, buf, hat,
        plan_f_nd, plan_b_nd, plan_f_axis, plan_b_axis, plan_f_U, plan_b_U)
end

function CoadjointMaxwellWorkspace(
        basis::Union{CoadjointFourierBasis2D{T}, CoadjointFourierBasis3D{T}},
        rank::Integer; q::Real = -one(T),
        B0::Real = zero(T)) where {T <: Union{Float32, Float64}}
    N_tot = length(basis)
    !(rank isa Bool) && 1 <= rank <= N_tot || throw(ArgumentError(
        "CoadjointMaxwellWorkspace: rank must lie in 1:$N_tot, got $rank"))
    r = Int(rank)
    q_T = _validate_charge(T, q, "CoadjointMaxwellWorkspace")
    B0_T = _validate_magnetic_field_2d(
        T, basis.Lx, basis.Ly, basis.hbar, q_T, B0, "CoadjointMaxwellWorkspace")
    data = _build_maxwell_nd_workspace_data(basis, r, q_T, B0_T)
    return CoadjointMaxwellWorkspace(basis, q_T, r, data)
end

function CoadjointMaxwellWorkspace(
        st::Union{CoadjointMaxwellState2D{T},
        CoadjointMaxwellState3D{T}}) where {
        T <: Union{Float32, Float64}}
    _check_maxwell_nd_shape(st, "CoadjointMaxwellWorkspace")
    return CoadjointMaxwellWorkspace(st.basis, size(st.U, ndims(st.U)); q = st.q, B0 = st.B0)
end

_workspace_data_type_label(data) = string(nameof(typeof(data)))
function _workspace_data_type_label(
        ::_MaxwellFourierNDWorkspaceData{D, N, Dm1, T}) where {D, N, Dm1, T}
    return "_MaxwellFourierNDWorkspaceData{$D, $T}"
end

function _check_maxwell_workspace_nd(
        st::Union{CoadjointMaxwellState2D{TS}, CoadjointMaxwellState3D{TS}},
        ws::CoadjointMaxwellWorkspace{TW},
        context::AbstractString = "coadjoint_maxwell_step!") where {TS, TW}
    _check_maxwell_nd_shape(st, context)
    if st.basis isa CoadjointFourierBasis2D
        ws.basis isa CoadjointFourierBasis2D || throw(ArgumentError(
            "$context: workspace basis kind ($(nameof(typeof(ws.basis)))) does not match " *
            "state basis kind (CoadjointFourierBasis2D)"))
        TS === TW || throw(ArgumentError(
            "$context: workspace element type $TW does not match state element type $TS"))
        ws.data isa _MaxwellFourierNDWorkspaceData{2, 3, 1, TS} || throw(ArgumentError(
            "$context: workspace data type ($(_workspace_data_type_label(ws.data))) is " *
            "incompatible with CoadjointFourierBasis2D{$TS}"))
    else
        ws.basis isa CoadjointFourierBasis3D || throw(ArgumentError(
            "$context: workspace basis kind ($(nameof(typeof(ws.basis)))) does not match " *
            "state basis kind (CoadjointFourierBasis3D)"))
        TS === TW || throw(ArgumentError(
            "$context: workspace element type $TW does not match state element type $TS"))
        ws.data isa _MaxwellFourierNDWorkspaceData{3, 4, 2, TS} || throw(ArgumentError(
            "$context: workspace data type ($(_workspace_data_type_label(ws.data))) is " *
            "incompatible with CoadjointFourierBasis3D{$TS}"))
    end
    size(ws.basis) == size(st.basis) || throw(ArgumentError(
        "$context: workspace grid size $(size(ws.basis)) does not match " *
        "state grid size $(size(st.basis))"))
    ws.basis.x_domain == st.basis.x_domain || throw(ArgumentError(
        "$context: workspace x_domain $(ws.basis.x_domain) does not match " *
        "state x_domain $(st.basis.x_domain)"))
    ws.basis.y_domain == st.basis.y_domain || throw(ArgumentError(
        "$context: workspace y_domain $(ws.basis.y_domain) does not match " *
        "state y_domain $(st.basis.y_domain)"))
    if st.basis isa CoadjointFourierBasis3D
        ws.basis.z_domain == st.basis.z_domain || throw(ArgumentError(
            "$context: workspace z_domain $(ws.basis.z_domain) does not match " *
            "state z_domain $(st.basis.z_domain)"))
    end
    ws.basis.hbar == st.basis.hbar || throw(ArgumentError(
        "$context: workspace hbar $(ws.basis.hbar) does not match " *
        "state hbar $(st.basis.hbar)"))
    ws.q == st.q || throw(ArgumentError(
        "$context: workspace charge q = $(ws.q) does not match state charge q = $(st.q)"))
    ws.data.B0 == st.B0 || throw(ArgumentError(
        "$context: workspace magnetic field B0 = $(ws.data.B0) does not match " *
        "state magnetic field B0 = $(st.B0)"))
    R = size(st.U, ndims(st.U))
    ws.n_cols == R || throw(ArgumentError(
        "$context: workspace rank $(ws.n_cols) does not match state rank $R"))
    return nothing
end

function _check_maxwell_nd_state_finite(
        st::Union{CoadjointMaxwellState2D{T}, CoadjointMaxwellState3D{T}},
        context::AbstractString) where {T}
    all(isfinite, st.U) || throw(ArgumentError(
        "$context: st.U contains non-finite entries"))
    all(isfinite, st.Λ) || throw(ArgumentError(
        "$context: st.Λ contains non-finite entries"))
    all(>=(zero(T)), st.Λ) || throw(ArgumentError(
        "$context: st.Λ entries must be non-negative"))
    all(isfinite, st.Ax) || throw(ArgumentError(
        "$context: st.Ax contains non-finite entries"))
    all(isfinite, st.Ay) || throw(ArgumentError(
        "$context: st.Ay contains non-finite entries"))
    if st isa CoadjointMaxwellState3D{T}
        all(isfinite, st.Az) || throw(ArgumentError(
            "$context: st.Az contains non-finite entries"))
    end
    all(isfinite, st.Ex_perp) || throw(ArgumentError(
        "$context: st.Ex_perp contains non-finite entries"))
    all(isfinite, st.Ey_perp) || throw(ArgumentError(
        "$context: st.Ey_perp contains non-finite entries"))
    if st isa CoadjointMaxwellState3D{T}
        all(isfinite, st.Ez_perp) || throw(ArgumentError(
            "$context: st.Ez_perp contains non-finite entries"))
    end
    return nothing
end

function _maxwell_nd_plasma_freq2(
        st::Union{CoadjointMaxwellState2D{T},
        CoadjointMaxwellState3D{T}}) where {
        T <: Union{Float32, Float64}}
    mass_Λ = zero(T)
    @inbounds for lc in st.Λ
        mass_Λ += lc
    end
    iszero(mass_Λ) && return zero(T)
    basis = st.basis
    D = _nd_dim(basis)
    vol = basis isa CoadjointFourierBasis2D{T} ?
          basis.Lx * basis.Ly :
          (basis.Lx * basis.Ly) * basis.Lz
    ωp2 = ((st.q * st.q) * mass_Λ) / vol
    isfinite(ωp2) || _throw_maxwell_overflow("$(D)D plasma frequency squared", T)
    return ωp2
end

function _maxwell_rotate_pair!(A_arr::Array{T, D}, E_arr::Array{T, D},
        basis::Union{CoadjointFourierBasis2D{T}, CoadjointFourierBasis3D{T}},
        data::_MaxwellFourierNDWorkspaceData{D, N, Dm1, T},
        τ_sub::T, ωp2_use::T, ωp_use::T) where {D, N, Dm1, T <: Union{Float32, Float64}}
    buf1, buf2 = data.buf[1], data.buf[2]
    hat1, hat2 = data.hat[1], data.hat[2]
    @inbounds for I in CartesianIndices(A_arr)
        buf1[I] = Complex{T}(A_arr[I])
        buf2[I] = Complex{T}(E_arr[I])
    end
    mul!(hat1, data.plan_f_nd, buf1)
    mul!(hat2, data.plan_f_nd, buf2)

    k2 = basis.k2
    @inbounds for I in CartesianIndices(A_arr)
        k2_I = k2[I]
        ω2 = k2_I + ωp2_use
        a0 = hat1[I]
        e0 = hat2[I]
        if iszero(ω2)
            hat1[I] = a0 - τ_sub * e0
        else
            ω = isfinite(ω2) ? sqrt(ω2) : hypot(sqrt(k2_I), ωp_use)
            θ = ω * τ_sub
            s, c = sincos(θ)
            hat1[I] = c * a0 - (s / ω) * e0
            hat2[I] = (ω * s) * a0 + c * e0
        end
    end

    mul!(buf1, data.plan_b_nd, hat1)
    mul!(buf2, data.plan_b_nd, hat2)
    @inbounds for I in CartesianIndices(A_arr)
        A_arr[I] = real(buf1[I])
        E_arr[I] = real(buf2[I])
    end
    return nothing
end

# Exact 2D/3D electromagnetic + diamagnetic plasma rotation Φ_EM(τ) using full basis.k2.
function _maxwell_step_EM!(
        st::Union{CoadjointMaxwellState2D{T}, CoadjointMaxwellState3D{T}},
        data::_MaxwellFourierNDWorkspaceData{D, N, Dm1, T},
        τ_sub::T, ωp2::T, diamagnetic::Bool) where {D, N, Dm1, T <: Union{Float32, Float64}}
    basis = st.basis
    ωp2_use = diamagnetic ? ωp2 : zero(T)
    ωp_use = sqrt(ωp2_use)
    _maxwell_rotate_pair!(
        _axis_field(st, Val(1)), _axis_E_field(st, Val(1)),
        basis, data, τ_sub, ωp2_use, ωp_use)
    _maxwell_rotate_pair!(
        _axis_field(st, Val(2)), _axis_E_field(st, Val(2)),
        basis, data, τ_sub, ωp2_use, ωp_use)
    if D == 3
        _maxwell_rotate_pair!(
            _axis_field(st, Val(3)), _axis_E_field(st, Val(3)),
            basis, data, τ_sub, ωp2_use, ωp_use)
    end
    return nothing
end

# Exact 2D/3D electrostatic potential kick Φ_phi(τ). When `reuse_potential` is true, reuses
# `data.ϕ` from the preceding phase kick without recomputing the density or solving Poisson.
function _maxwell_step_phi!(
        st::Union{CoadjointMaxwellState2D{T}, CoadjointMaxwellState3D{T}},
        data::_MaxwellFourierNDWorkspaceData{D, N, Dm1, T},
        τ_sub::T, reuse_potential::Bool = false) where {
        D, N, Dm1, T <: Union{Float32, Float64}}
    basis = st.basis
    U = st.U
    Λ = st.Λ
    q = st.q
    hbar = basis.hbar
    R = size(U, N)
    ϕ = data.ϕ
    G_phase = data.G_phase

    if !reuse_potential
        inv_dV = inv(_cell_volume(basis))
        buf1 = data.buf[1]
        hat1 = data.hat[1]
        hat2 = data.hat[2]
        @inbounds for I in CartesianIndices(ϕ)
            s = zero(T)
            for a in 1:R
                s += Λ[a] * abs2(U[I, a])
            end
            buf1[I] = Complex{T}(s * inv_dV)
        end
        mul!(hat1, data.plan_f_nd, buf1)
        G_hat = basis.G_hat
        @inbounds for I in CartesianIndices(ϕ)
            hat2[I] = (q * G_hat[I]) * hat1[I]
        end
        mul!(buf1, data.plan_b_nd, hat2)
        @inbounds for I in CartesianIndices(ϕ)
            ϕ[I] = real(buf1[I])
        end
    end

    @inbounds for I in CartesianIndices(ϕ)
        θ = -(τ_sub * (q * ϕ[I])) / hbar
        G_phase[I] = cis(θ)
    end
    @inbounds for a in 1:R, I in CartesianIndices(ϕ)

        U[I, a] *= G_phase[I]
    end
    return nothing
end

# Peierls gauge decomposition along one axis for the substep: A = A_bar + ∂ λ, storing A_bar
# and cis(q λ / ħ) in that axis's workspace buffer. k_d1 = 0 drops the Nyquist mode of A along
# the axis, which the Leray projection removes.
function _maxwell_prepare_peierls!(
        st::Union{CoadjointMaxwellState2D{T}, CoadjointMaxwellState3D{T}},
        data::_MaxwellFourierNDWorkspaceData{D, N, Dm1, T},
        axis::Val) where {D, N, Dm1, T <: Union{Float32, Float64}}
    basis = st.basis
    q = st.q
    hbar = basis.hbar
    A = _axis_field(st, axis)
    A_bar, _ = _axis_bar(data, axis)
    G_axis = _axis_peierls_phase(data, axis)
    buf1, buf2 = data.buf[1], data.buf[2]
    hat1, hat2 = data.hat[1], data.hat[2]
    plan_f, plan_b, _, _ = _axis_plans(data, axis)
    k_d1 = _axis_k_d1(basis, axis)

    _peierls_lambda!(A_bar, buf2, buf1, hat1, hat2, plan_f, plan_b, k_d1, A, axis)
    @inbounds for I in CartesianIndices(G_axis)
        θ_g = _peierls_gauge_phase(q, real(buf2[I]), hbar)
        G_axis[I] = cis(θ_g)
    end
    return nothing
end

# Apply the on-the-fly Leray projection `I - u uᵀ` (with per-axis Nyquist removal) to the summed
# substep currents in `data.ΔQ` and subtract the projected vector from `st`'s transverse electric
# field components.
function _maxwell_apply_leray!(
        st::Union{CoadjointMaxwellState2D{T}, CoadjointMaxwellState3D{T}},
        data::_MaxwellFourierNDWorkspaceData{D, N, Dm1, T}) where {
        D, N, Dm1, T <: Union{Float32, Float64}}
    buf = data.buf
    hat = data.hat
    ΔQ = data.ΔQ
    for d in 1:D
        ΔQd, bufd, hatd = ΔQ[d], buf[d], hat[d]
        @inbounds for I in CartesianIndices(ΔQd)
            bufd[I] = Complex{T}(ΔQd[I])
        end
        mul!(hatd, data.plan_f_nd, bufd)
    end
    _leray_project_hat!(hat, st.basis)
    for d in 1:D
        mul!(buf[d], data.plan_b_nd, hat[d])
    end
    E_perp = ntuple(d -> _axis_E_field(st, Val(d)), Val(D))
    for d in 1:D
        Ed, bufd = E_perp[d], buf[d]
        @inbounds for I in CartesianIndices(Ed)
            Ed[I] -= real(bufd[I])
        end
    end
    return nothing
end

# Exact 1D Peierls gauge-covariant kinetic flow along `axis`, accumulating its continuity current
# into `data.ΔQ[d]`. Reads the Peierls decomposition prepared by `_maxwell_prepare_peierls!`.
function _maxwell_step_axis!(
        st::Union{CoadjointMaxwellState2D{T}, CoadjointMaxwellState3D{T}},
        data::_MaxwellFourierNDWorkspaceData{D, N, Dm1, T},
        τ_sub::T, ωp2::T, diamagnetic::Bool,
        axis::Val) where {D, N, Dm1, T <: Union{Float32, Float64}}
    basis = st.basis
    U = st.U
    Λ = st.Λ
    A = _axis_field(st, axis)
    q = st.q
    hbar = basis.hbar
    R = size(U, N)
    N_along = _axis_lengths(basis, axis)[1]
    inv_dV = inv(_cell_volume(basis))
    name = _axis_name(axis)

    U_tmp = data.U_tmp
    n0 = data.n0
    A_bar, J0 = _axis_bar(data, axis)
    G_phase = _axis_peierls_phase(data, axis)
    ΔQ = _axis_current(data, axis)
    buf1, buf2 = data.buf[1], data.buf[2]
    hat1, hat2 = data.hat[1], data.hat[2]
    plan_f, plan_b, plan_f_U, plan_b_U = _axis_plans(data, axis)
    k_d1 = _axis_k_d1(basis, axis)

    # 1. Pre-step density n0 and gauge-transformed orbitals U_tmp = conj(G) * U
    #    (with Landau-x gauge factor G_xy along x when B0 != 0)
    has_B0 = !iszero(data.B0) && axis !== Val(3)
    G_xy = data.G_xy
    if has_B0 && axis === Val(1)
        @inbounds for I in CartesianIndices(n0)
            g_conj = conj(G_phase[I]) * G_xy[I[1], I[2]]
            s = zero(T)
            for a in 1:R
                u = U[I, a]
                s += Λ[a] * abs2(u)
                U_tmp[I, a] = g_conj * u
            end
            n0[I] = s * inv_dV
        end
    else
        @inbounds for I in CartesianIndices(n0)
            g_conj = conj(G_phase[I])
            s = zero(T)
            for a in 1:R
                u = U[I, a]
                s += Λ[a] * abs2(u)
                U_tmp[I, a] = g_conj * u
            end
            n0[I] = s * inv_dV
        end
    end

    # 2. 1D FFT along the axis, exact k = 0 current J0 across it, and kinetic phase advance
    #    (with B0 != 0, the Landau shift is added and the velocity wrapped into the Brillouin zone)
    mul!(U_tmp, plan_f_U, U_tmp)
    v_grid = _axis_v(basis, axis)
    fac_J0 = q / _axis_strip(basis, axis)
    qB0 = q * data.B0
    Vmax_axis = _axis_vmax(basis, axis)
    @inbounds for t in CartesianIndices(A_bar)
        qAb = has_B0 ? q * A_bar[t] + _landau_shift(basis, qB0, axis, t[1]) :
              q * A_bar[t]
        s_t = zero(T)
        for m in 1:N_along
            I = _along(axis, m, t)
            v_raw = v_grid[m] - qAb
            v1 = has_B0 ? _wrap_brillouin(v_raw, Vmax_axis) : v_raw
            iszero(v1) && continue
            θ = -(τ_sub * ((v1 * T(0.5)) * v1)) / hbar
            p = cis(θ)
            s_I = zero(T)
            for a in 1:R
                u = U_tmp[I, a]
                s_I += Λ[a] * abs2(u)
                U_tmp[I, a] = u * p
            end
            s_t += v1 * s_I
        end
        J0[t] = fac_J0 * s_t
    end

    # 3. Inverse 1D FFT along the axis, post-step density n1, and restore gauge U = G * U_tmp
    #    (times conj(G_xy) along x when B0 != 0)
    mul!(U_tmp, plan_b_U, U_tmp)
    if has_B0 && axis === Val(1)
        @inbounds for I in CartesianIndices(n0)
            g_I = G_phase[I] * conj(G_xy[I[1], I[2]])
            s = zero(T)
            for a in 1:R
                u = U_tmp[I, a]
                s += Λ[a] * abs2(u)
                U[I, a] = g_I * u
            end
            n1_I = s * inv_dV
            buf1[I] = Complex{T}(n1_I - n0[I])
        end
    else
        @inbounds for I in CartesianIndices(n0)
            g_I = G_phase[I]
            s = zero(T)
            for a in 1:R
                u = U_tmp[I, a]
                s += Λ[a] * abs2(u)
                U[I, a] = g_I * u
            end
            n1_I = s * inv_dV
            buf1[I] = Complex{T}(n1_I - n0[I])
        end
    end

    # 4. Exact closed-form time-integrated current ΔQ from ∂ ΔQ + q(n1 - n0) = 0 along the axis
    mul!(hat1, plan_f, buf1)
    @inbounds for t in CartesianIndices(A_bar)
        dc_val = τ_sub * J0[t]
        I1 = _along(axis, 1, t)
        hat2[I1] = Complex{T}(dc_val)
        for m in 2:N_along
            I = _along(axis, m, t)
            k = k_d1[m]
            if iszero(k)
                hat2[I] = zero(Complex{T})
            else
                hat2[I] = _current_mode(q, k, hat1[I])
            end
        end
    end
    mul!(buf2, plan_b, hat2)

    τ_ωp2 = diamagnetic ? τ_sub * ωp2 : zero(T)
    isfinite(τ_ωp2) || _throw_maxwell_overflow("$(D)D Fourier diamagnetic $name", T)
    @inbounds for I in CartesianIndices(ΔQ)
        dq = real(buf2[I])
        if diamagnetic
            dq += τ_ωp2 * A[I]
        end
        ΔQ[I] += dq
    end
    return nothing
end

# 2D Peierls–Coulomb kinetic sweeps Φ_x(τ/2) ∘ Φ_y(τ) ∘ Φ_x(τ/2) with summed Leray projection.
# With B0 ≠ 0, runs n = max(1, ⌈2 |q B0 τ|⌉) cyclotron subcycles with interior adjacent
# Φ_x(δ/2) ∘ Φ_x(δ/2) merged into Φ_x(δ), where δ = τ / n.
function _maxwell_kinetic_sweeps!(st::CoadjointMaxwellState2D{T},
        data::_MaxwellFourierNDWorkspaceData{2, 3, 1, T},
        τ_sub::T, ωp2::T, diamagnetic::Bool) where {T <: Union{Float32, Float64}}
    half_τ = T(0.5) * τ_sub
    _maxwell_prepare_peierls!(st, data, Val(1))
    _maxwell_prepare_peierls!(st, data, Val(2))
    fill!(data.ΔQ[1], zero(T))
    fill!(data.ΔQ[2], zero(T))
    if iszero(data.B0)
        _maxwell_step_axis!(st, data, half_τ, ωp2, diamagnetic, Val(1))
        _maxwell_step_axis!(st, data, τ_sub, ωp2, diamagnetic, Val(2))
        _maxwell_step_axis!(st, data, half_τ, ωp2, diamagnetic, Val(1))
    else
        θ_cyc = abs((st.q * data.B0) * τ_sub)
        isfinite(θ_cyc) || _throw_maxwell_overflow("2D cyclotron subcycle phase", T)
        n_cyc_f = ceil(θ_cyc / T(0.5))
        (isfinite(n_cyc_f) && n_cyc_f < T(typemax(Int))) ||
            _throw_maxwell_overflow("2D cyclotron subcycle phase", T)
        n_cyc = max(1, Int(n_cyc_f))
        δ = τ_sub / T(n_cyc)
        half_δ = T(0.5) * δ
        _maxwell_step_axis!(st, data, half_δ, ωp2, diamagnetic, Val(1))
        _maxwell_step_axis!(st, data, δ, ωp2, diamagnetic, Val(2))
        for _ in 2:n_cyc
            _maxwell_step_axis!(st, data, δ, ωp2, diamagnetic, Val(1))
            _maxwell_step_axis!(st, data, δ, ωp2, diamagnetic, Val(2))
        end
        _maxwell_step_axis!(st, data, half_δ, ωp2, diamagnetic, Val(1))
    end
    _maxwell_apply_leray!(st, data)
    return nothing
end

# 3D Peierls–Coulomb kinetic sweeps Φ_x(τ/2) ∘ Φ_y(τ/2) ∘ Φ_z(τ) ∘ Φ_y(τ/2) ∘ Φ_x(τ/2) with
# summed Leray projection. With B0 ≠ 0, each x-y half around Φ_z(τ) runs n = max(1, ⌈|q B0 τ|⌉)
# cyclotron subcycles with interior adjacent Φ_x(δ/2) ∘ Φ_x(δ/2) merged into Φ_x(δ), where
# δ = τ / (2n).
function _maxwell_kinetic_sweeps!(st::CoadjointMaxwellState3D{T},
        data::_MaxwellFourierNDWorkspaceData{3, 4, 2, T},
        τ_sub::T, ωp2::T, diamagnetic::Bool) where {T <: Union{Float32, Float64}}
    half_τ = T(0.5) * τ_sub
    _maxwell_prepare_peierls!(st, data, Val(1))
    _maxwell_prepare_peierls!(st, data, Val(2))
    _maxwell_prepare_peierls!(st, data, Val(3))
    fill!(data.ΔQ[1], zero(T))
    fill!(data.ΔQ[2], zero(T))
    fill!(data.ΔQ[3], zero(T))
    if iszero(data.B0)
        _maxwell_step_axis!(st, data, half_τ, ωp2, diamagnetic, Val(1))
        _maxwell_step_axis!(st, data, half_τ, ωp2, diamagnetic, Val(2))
        _maxwell_step_axis!(st, data, τ_sub, ωp2, diamagnetic, Val(3))
        _maxwell_step_axis!(st, data, half_τ, ωp2, diamagnetic, Val(2))
        _maxwell_step_axis!(st, data, half_τ, ωp2, diamagnetic, Val(1))
    else
        θ_cyc = abs((st.q * data.B0) * half_τ)
        isfinite(θ_cyc) || _throw_maxwell_overflow("3D cyclotron subcycle phase", T)
        n_cyc_f = ceil(θ_cyc / T(0.5))
        (isfinite(n_cyc_f) && n_cyc_f < T(typemax(Int))) ||
            _throw_maxwell_overflow("3D cyclotron subcycle phase", T)
        n_cyc = max(1, Int(n_cyc_f))
        δ = half_τ / T(n_cyc)
        half_δ = T(0.5) * δ
        _maxwell_step_axis!(st, data, half_δ, ωp2, diamagnetic, Val(1))
        _maxwell_step_axis!(st, data, δ, ωp2, diamagnetic, Val(2))
        for _ in 2:n_cyc
            _maxwell_step_axis!(st, data, δ, ωp2, diamagnetic, Val(1))
            _maxwell_step_axis!(st, data, δ, ωp2, diamagnetic, Val(2))
        end
        _maxwell_step_axis!(st, data, half_δ, ωp2, diamagnetic, Val(1))
        _maxwell_step_axis!(st, data, τ_sub, ωp2, diamagnetic, Val(3))
        _maxwell_step_axis!(st, data, half_δ, ωp2, diamagnetic, Val(1))
        _maxwell_step_axis!(st, data, δ, ωp2, diamagnetic, Val(2))
        for _ in 2:n_cyc
            _maxwell_step_axis!(st, data, δ, ωp2, diamagnetic, Val(1))
            _maxwell_step_axis!(st, data, δ, ωp2, diamagnetic, Val(2))
        end
        _maxwell_step_axis!(st, data, half_δ, ωp2, diamagnetic, Val(1))
    end
    _maxwell_apply_leray!(st, data)
    return nothing
end

# Symmetric Peierls–Coulomb Strang substep:
# Φ_EM(τ/2) ∘ Φ_phi(τ/2) ∘ kinetic_sweeps(τ) ∘ Φ_phi(τ/2) ∘ Φ_EM(τ/2).
function _maxwell_strang_substep!(
        st::Union{CoadjointMaxwellState2D{T}, CoadjointMaxwellState3D{T}},
        data::_MaxwellFourierNDWorkspaceData{D, N, Dm1, T},
        τ_sub::T, ωp2::T, diamagnetic::Bool,
        reuse_potential::Bool = false) where {D, N, Dm1, T <: Union{Float32, Float64}}
    isfinite(τ_sub) || _throw_maxwell_overflow("$(D)D substep", T)
    half_τ = T(0.5) * τ_sub
    _maxwell_step_EM!(st, data, half_τ, ωp2, diamagnetic)
    _maxwell_step_phi!(st, data, half_τ, reuse_potential)
    _maxwell_kinetic_sweeps!(st, data, τ_sub, ωp2, diamagnetic)
    _maxwell_step_phi!(st, data, half_τ, false)
    _maxwell_step_EM!(st, data, half_τ, ωp2, diamagnetic)
    return nothing
end

function _coadjoint_maxwell_step_nd_impl!(
        st::Union{CoadjointMaxwellState2D{T}, CoadjointMaxwellState3D{T}},
        method::CoadjointMaxwellSplitting,
        ws::CoadjointMaxwellWorkspace{T},
        τ_T::T) where {T <: Union{Float32, Float64}}
    data = ws.data
    dia = method.diamagnetic
    ωp2 = dia ? _maxwell_nd_plasma_freq2(st) : zero(T)
    D = _nd_dim(st.basis)
    if method.order == 2
        _maxwell_strang_substep!(st, data, τ_T, ωp2, dia, false)
    else
        # Φ_phi and Φ_EM act on disjoint arrays (U vs A, E_perp) and commute identically,
        # so each Yoshida junction collapses to one Φ_phi and one Φ_EM of (w1 + w0) τ / 2.
        w1, w0 = _yoshida_weights(T)
        τ1 = w1 * τ_T
        τ0 = w0 * τ_T
        (isfinite(τ1) && isfinite(τ0)) || _throw_maxwell_overflow("$(D)D substep", T)
        half_τ1 = T(0.5) * τ1
        τ_mid = T(0.5) * ((w1 + w0) * τ_T)
        _maxwell_step_EM!(st, data, half_τ1, ωp2, dia)
        _maxwell_step_phi!(st, data, half_τ1, false)
        _maxwell_kinetic_sweeps!(st, data, τ1, ωp2, dia)
        _maxwell_step_phi!(st, data, τ_mid, false)
        _maxwell_step_EM!(st, data, τ_mid, ωp2, dia)
        _maxwell_kinetic_sweeps!(st, data, τ0, ωp2, dia)
        _maxwell_step_phi!(st, data, τ_mid, false)
        _maxwell_step_EM!(st, data, τ_mid, ωp2, dia)
        _maxwell_kinetic_sweeps!(st, data, τ1, ωp2, dia)
        _maxwell_step_phi!(st, data, half_τ1, false)
        _maxwell_step_EM!(st, data, half_τ1, ωp2, dia)
    end
    return st
end

function _coadjoint_maxwell_step_nd!(
        st::Union{CoadjointMaxwellState2D{T}, CoadjointMaxwellState3D{T}},
        method::CoadjointMaxwellSplitting, ws::CoadjointMaxwellWorkspace,
        τ::Real) where {T <: Union{Float32, Float64}}
    _check_maxwell_workspace_nd(st, ws, "coadjoint_maxwell_step!")
    !(τ isa Bool) || throw(ArgumentError(
        "coadjoint_maxwell_step!: step τ must be a real number, got Bool $τ"))
    τ_T = _finite_step(τ, T)
    _resolve_coadjoint_tol(method.tol, T, "coadjoint_maxwell_step!")
    _check_maxwell_nd_state_finite(st, "coadjoint_maxwell_step!")
    iszero(τ_T) && return st
    return _coadjoint_maxwell_step_nd_impl!(st, method, ws, τ_T)
end
