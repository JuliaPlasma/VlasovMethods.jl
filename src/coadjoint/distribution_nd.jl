# Shared dimension-generic helpers, validators, invariants, workspaces, and split-step kernels
# for the 2D2V and 3D3V periodic Fourier coadjoint-orbit Vlasov–Poisson representations.

@inline _nd_dim(::CoadjointFourierBasis2D) = 2
@inline _nd_dim(::CoadjointFourierBasis3D) = 3
@inline _nd_dim(::CoadjointOrbitDistribution2D) = 2
@inline _nd_dim(::CoadjointOrbitDistribution3D) = 3

@inline _nd_dim_val(::CoadjointFourierBasis2D) = Val(2)
@inline _nd_dim_val(::CoadjointFourierBasis3D) = Val(3)

@inline _cell_volume(basis::CoadjointFourierBasis2D) = basis.hx * basis.hy
@inline _cell_volume(basis::CoadjointFourierBasis3D) = basis.dV

@inline function _mean_density(mass::T, basis::CoadjointFourierBasis2D{T}) where {T}
    return (mass / basis.Lx) / basis.Ly
end

@inline function _mean_density(mass::T, basis::CoadjointFourierBasis3D{T}) where {T}
    return ((mass / basis.Lx) / basis.Ly) / basis.Lz
end

function _validate_basis_nd_hbar(::Type{T}, hbar::Real,
        caller::AbstractString) where {T <: Union{Float32, Float64}}
    !(hbar isa Bool) || throw(ArgumentError(
        "$caller: hbar must be a real number, got Bool $hbar"))
    hbar_T = convert(T, hbar)
    isfinite(hbar_T) && hbar_T > zero(T) || throw(ArgumentError(
        "$caller: hbar must be finite and positive in $T, got $hbar (converted to $hbar_T)"))
    hbar_T >= floatmin(T) || throw(ArgumentError(
        "$caller: hbar must be ≥ floatmin($T) = $(floatmin(T)), got subnormal $hbar_T"))
    return hbar_T
end

function _validate_rtol_nd(::Type{T}, rtol::Real,
        caller::AbstractString) where {T <: Union{Float32, Float64}}
    !(rtol isa Bool) || throw(ArgumentError(
        "$caller: rtol must be a real number, got Bool $rtol"))
    rtol_T = convert(T, rtol)
    isfinite(rtol_T) && rtol_T >= zero(T) || throw(ArgumentError(
        "$caller: rtol must be finite and ≥ 0 in $T, got $rtol"))
    return rtol_T
end

function _validate_charge(
        ::Type{T}, q::Real, caller::AbstractString) where {T <: Union{Float32, Float64}}
    !(q isa Bool) || throw(ArgumentError(
        "$caller: q must be a real number, got Bool $q"))
    q_T = convert(T, q)
    isfinite(q_T) && !iszero(q_T) || throw(ArgumentError(
        "$caller: q must be finite and nonzero in $T, got $q (converted to $q_T)"))
    return q_T
end

function _validate_orbit_factors_nd(
        basis::Union{CoadjointFourierBasis2D{T}, CoadjointFourierBasis3D{T}},
        U::AbstractArray{<:Number, N}, Λ::AbstractVector{<:Real}, q::Real,
        caller::AbstractString) where {T <: Union{Float32, Float64}, N}
    D = _nd_dim(basis)
    N == D + 1 || throw(DimensionMismatch(
        "$caller: U has $N dimensions, expected $(D + 1)"))
    Base.require_one_based_indexing(U, Λ)
    expected = size(basis)
    spatial = ntuple(d -> size(U, d), _nd_dim_val(basis))
    spatial == expected || throw(DimensionMismatch(
        "$caller: U has spatial size $spatial, expected $expected"))
    R = size(U, N)
    length(Λ) == R || throw(DimensionMismatch(
        "$caller: Λ has length $(length(Λ)), expected $R"))
    N_tot = length(basis)
    1 <= R <= N_tot || throw(ArgumentError(
        "$caller: rank R = $R must lie in 1:$N_tot"))
    q_T = _validate_charge(T, q, caller)
    !(eltype(U) === Bool || eltype(U) === Complex{Bool}) ||
        throw(ArgumentError(
            "$caller: U entries must be numeric, not Bool"))
    eltype(Λ) !== Bool ||
        throw(ArgumentError(
            "$caller: Λ entries must be real numbers, not Bool"))
    U_T = Array{Complex{T}, N}(U)
    Λ_T = Vector{T}(Λ)
    all(isfinite, U_T) || throw(ArgumentError(
        "$caller: U contains non-finite entries in Complex{$T}"))
    all(isfinite, Λ_T) || throw(ArgumentError(
        "$caller: Λ contains non-finite entries in $T"))
    all(>=(zero(T)), Λ_T) || throw(ArgumentError(
        "$caller: Λ entries must be non-negative in $T"))
    return q_T, U_T, Λ_T
end

function _canonical_unit_orbital_nd(
        basis::Union{CoadjointFourierBasis2D{T},
        CoadjointFourierBasis3D{T}}) where {
        T <: Union{Float32, Float64}}
    U = zeros(Complex{T}, size(basis)..., 1)
    U[1] = one(Complex{T})
    return U
end

function _check_distribution_nd_shape(
        d::Union{CoadjointOrbitDistribution2D, CoadjointOrbitDistribution3D},
        context::AbstractString)
    R = size(d.U, ndims(d.U))
    length(d.Λ) == R || throw(DimensionMismatch(
        "$context: d.Λ has length $(length(d.Λ)), expected $R"))
    return nothing
end

# D-dimensional purity Casimir Tr((G_ov Λ)^2) / (2^(D+1) π^D ħ^D) and cubic Casimir
# Re(Tr((G_ov Λ)^3)) / (3 * 2^(2D) π^(2D) ħ^(2D)) for Hermitian G_ov (D ∈ {2, 3}):
# D = 2 -> (8π²ħ², 48π⁴ħ⁴); D = 3 -> (16π³ħ³, 192π⁶ħ⁶).
function _casimirs_nd(::Val{D}, G_ov::Matrix{Complex{T}}, Λ::Vector{T},
        hbar::T) where {D, T <: Union{Float32, Float64}}
    R = length(Λ)

    # t2 = Tr((G_ov * Diagonal(Λ))^2)
    t2 = zero(T)
    @inbounds for b in 1:R
        lb = Λ[b]
        iszero(lb) && continue
        for a in 1:R
            la = Λ[a]
            iszero(la) && continue
            t2 += (la * lb) * abs2(G_ov[a, b])
        end
    end

    # t3 = Re(Tr((G_ov * Diagonal(Λ))^3))
    A = Matrix{Complex{T}}(undef, R, R)
    @inbounds for b in 1:R
        lb = Λ[b]
        for a in 1:R
            A[a, b] = G_ov[a, b] * lb
        end
    end
    A2 = A * A
    t3 = zero(T)
    @inbounds for b in 1:R
        for a in 1:R
            t3 += real(A2[a, b] * A[b, a])
        end
    end

    if D == 2
        pi2 = T(π)^2
        h2 = hbar * hbar
        purity = t2 / ((T(8) * pi2) * h2)
        cubic = t3 / ((T(48) * (pi2 * pi2)) * (h2 * h2))
        return purity, cubic
    elseif D == 3
        pi_T = T(π)
        pi3 = (pi_T * pi_T) * pi_T
        h3 = (hbar * hbar) * hbar
        purity = t2 / ((T(16) * pi3) * h3)
        cubic = t3 / ((T(192) * (pi3 * pi3)) * (h3 * h3))
        return purity, cubic
    else
        throw(ArgumentError("_casimirs_nd: expected Val(2) or Val(3), got Val($D)"))
    end
end

# Shared density, mass, and mean-subtracted Poisson potential energy for 2D and 3D distributions.
function _invariants_nd_density_potential(
        basis::Union{CoadjointFourierBasis2D{T}, CoadjointFourierBasis3D{T}},
        U::Array{Complex{T}, N}, Λ::Vector{T},
        q::T) where {T <: Union{Float32, Float64}, N}
    dims = size(basis)
    N_tot = length(basis)
    R = size(U, N)
    dV = _cell_volume(basis)
    inv_dV = inv(dV)

    n = Array{T}(undef, dims)
    n_c = Array{Complex{T}}(undef, dims)
    @inbounds for idx in 1:N_tot
        s = zero(T)
        for a in 1:R
            s += Λ[a] * abs2(U[idx + (a - 1) * N_tot])
        end
        n_idx = s * inv_dV
        n[idx] = n_idx
        n_c[idx] = Complex{T}(n_idx)
    end

    n_hat = fft!(n_c)
    ϕ_hat = Array{Complex{T}}(undef, dims)
    G_hat = basis.G_hat
    @inbounds for idx in 1:N_tot
        ϕ_hat[idx] = (q * G_hat[idx]) * n_hat[idx]
    end
    ϕ_c = ifft!(ϕ_hat)

    mass = dV * sum(n)
    n_bar = _mean_density(mass, basis)
    s_ep = zero(T)
    @inbounds for idx in 1:N_tot
        s_ep += (n[idx] - n_bar) * real(ϕ_c[idx])
    end
    energy_potential = (T(0.5) * q) * dV * s_ep
    return mass, energy_potential
end

# Shared kinetic energy and momentum invariants for 2D (returns 3-tuple) and 3D (returns 4-tuple).
function _invariants_nd_kinetic(
        basis::Union{CoadjointFourierBasis2D{T}, CoadjointFourierBasis3D{T}},
        U::Array{Complex{T}, N}, Λ::Vector{T}, q::T,
        B0::T) where {T <: Union{Float32, Float64}, N}
    Nx, Ny = basis.Nx, basis.Ny
    R = size(U, N)
    vx, vy = basis.vx, basis.vy
    energy_kinetic = zero(T)
    momentum_x = zero(T)
    momentum_y = zero(T)
    momentum_z = zero(T)

    if iszero(B0)
        if basis isa CoadjointFourierBasis2D{T}
            Uk = fft(U, (1, 2))
            inv_N = inv(T(Nx) * T(Ny))
            Tx, Ty = basis.Tx, basis.Ty
            @inbounds for a in 1:R
                la = Λ[a] * inv_N
                iszero(la) && continue
                for j in 1:Ny
                    tyj = Ty[j]
                    vyj = vy[j]
                    for i in 1:Nx
                        w = la * abs2(Uk[i, j, a])
                        energy_kinetic += w * Tx[i] + w * tyj
                        momentum_x += w * vx[i]
                        momentum_y += w * vyj
                    end
                end
            end
        else
            Nz = basis.Nz
            Uk = fft(U, (1, 2, 3))
            inv_N = inv((T(Nx) * T(Ny)) * T(Nz))
            Tx, Ty, Tz = basis.Tx, basis.Ty, basis.Tz
            vz = basis.vz
            @inbounds for a in 1:R
                la = Λ[a] * inv_N
                iszero(la) && continue
                for l in 1:Nz
                    tzl = Tz[l]
                    vzl = vz[l]
                    for j in 1:Ny
                        tyj = Ty[j]
                        vyj = vy[j]
                        for i in 1:Nx
                            w = la * abs2(Uk[i, j, l, a])
                            energy_kinetic += (w * Tx[i] + w * tyj) + w * tzl
                            momentum_x += w * vx[i]
                            momentum_y += w * vyj
                            momentum_z += w * vzl
                        end
                    end
                end
            end
        end
    else
        ax = first(basis.x_domain)
        ay = first(basis.y_domain)
        qB0 = q * B0
        Vmax_x = (T(π) * basis.hbar) / basis.hx
        Vmax_y = (T(π) * basis.hbar) / basis.hy
        G_xy = _build_landau_gauge_xy(T, basis.x, basis.y, ax, ay, q, B0, basis.hbar)
        dims = size(basis)
        u_buf = Array{Complex{T}}(undef, dims)
        plan_fx = plan_fft!(u_buf, 1)
        plan_fy = plan_fft!(u_buf, 2)
        plan_fz = basis isa CoadjointFourierBasis3D{T} ? plan_fft!(u_buf, 3) : nothing
        invNx = inv(T(Nx))
        invNy = inv(T(Ny))
        Nz = basis isa CoadjointFourierBasis3D{T} ? basis.Nz : 1
        N_xy = Nx * Ny
        N_tot = N_xy * Nz

        for a in 1:R
            la = Λ[a]
            iszero(la) && continue
            a_off = (a - 1) * N_tot

            # x kinetic (Landau-x)
            @inbounds for l in 1:Nz
                l_off = (l - 1) * N_xy
                for j in 1:Ny
                    j_off = (j - 1) * Nx
                    for i in 1:Nx
                        idx = l_off + j_off + i
                        u_buf[idx] = G_xy[i, j] * U[a_off + idx]
                    end
                end
            end
            mul!(u_buf, plan_fx, u_buf)
            wx = la * invNx
            @inbounds for l in 1:Nz
                l_off = (l - 1) * N_xy
                for j in 1:Ny
                    qB0_dy = qB0 * (basis.y[j] - ay)
                    j_off = l_off + (j - 1) * Nx
                    for i in 1:Nx
                        v1 = _wrap_brillouin(vx[i] + qB0_dy, Vmax_x)
                        w = wx * abs2(u_buf[j_off + i])
                        energy_kinetic += T(0.5) * w * (v1 * v1)
                        momentum_x += w * v1
                    end
                end
            end

            # y kinetic (Landau-y)
            @inbounds for idx in 1:N_tot
                u_buf[idx] = U[a_off + idx]
            end
            mul!(u_buf, plan_fy, u_buf)
            wy = la * invNy
            @inbounds for l in 1:Nz
                l_off = (l - 1) * N_xy
                for j in 1:Ny
                    vyj = vy[j]
                    j_off = l_off + (j - 1) * Nx
                    for i in 1:Nx
                        v2 = _wrap_brillouin(vyj - qB0 * (basis.x[i] - ax), Vmax_y)
                        w = wy * abs2(u_buf[j_off + i])
                        energy_kinetic += T(0.5) * w * (v2 * v2)
                        momentum_y += w * v2
                    end
                end
            end

            # z kinetic (periodic, 3D only)
            if basis isa CoadjointFourierBasis3D{T}
                invNz = inv(T(Nz))
                Tz = basis.Tz
                vz = basis.vz
                @inbounds for idx in 1:N_tot
                    u_buf[idx] = U[a_off + idx]
                end
                mul!(u_buf, plan_fz, u_buf)
                wz = la * invNz
                @inbounds for l in 1:Nz
                    tzl = Tz[l]
                    vzl = vz[l]
                    l_off = (l - 1) * N_xy
                    for ij in 1:N_xy
                        w = wz * abs2(u_buf[l_off + ij])
                        energy_kinetic += w * tzl
                        momentum_z += w * vzl
                    end
                end
            end
        end
    end

    if basis isa CoadjointFourierBasis2D{T}
        return energy_kinetic, momentum_x, momentum_y
    else
        return energy_kinetic, momentum_x, momentum_y, momentum_z
    end
end

function _invariants_nd_orbit(
        basis::Union{CoadjointFourierBasis2D{T}, CoadjointFourierBasis3D{T}},
        U::Array{Complex{T}, N}, Λ::Vector{T}) where {T <: Union{Float32, Float64}, N}
    U_mat = reshape(U, length(basis), size(U, N))
    G_ov = Matrix{Complex{T}}(adjoint(U_mat) * U_mat)
    purity_casimir, cubic_casimir = _casimirs_nd(_nd_dim_val(basis), G_ov, Λ, basis.hbar)
    max_orthonormality_error = _max_gram_error(G_ov)
    return purity_casimir, cubic_casimir, max_orthonormality_error
end

struct _FourierNDWorkspaceData{
    D, T <: Union{Float32, Float64}, PFU, PBU, PFND, PBND,
    PFXU, PBXU, PFYU, PBYU, PFZU, PBZU
}
    q::T
    B0::T
    G_xy::Matrix{Complex{T}}
    ϕ::Array{T, D}
    n_c::Array{Complex{T}, D}
    n_hat::Array{Complex{T}, D}
    ϕ_hat::Array{Complex{T}, D}
    ϕ_c::Array{Complex{T}, D}
    ph::NTuple{D, Vector{Complex{T}}}
    plan_fft_U::PFU
    plan_ifft_U::PBU
    plan_fft_nd::PFND
    plan_ifft_nd::PBND
    plan_fx_U::PFXU
    plan_bx_U::PBXU
    plan_fy_U::PFYU
    plan_by_U::PBYU
    plan_fz_U::PFZU
    plan_bz_U::PBZU
end

function _build_workspace_data_nd(
        basis::Union{CoadjointFourierBasis2D{T}, CoadjointFourierBasis3D{T}},
        R::Int, q::T, B0::T) where {T <: Union{Float32, Float64}}
    dims = size(basis)
    G_xy = _build_landau_gauge_xy(
        T, basis.x, basis.y, first(basis.x_domain), first(basis.y_domain),
        q, B0, basis.hbar)
    ϕ = Array{T}(undef, dims)
    n_c = zeros(Complex{T}, dims)
    n_hat = zeros(Complex{T}, dims)
    ϕ_hat = zeros(Complex{T}, dims)
    ϕ_c = zeros(Complex{T}, dims)
    U_plan = zeros(Complex{T}, dims..., R)
    plan_fft_nd = plan_fft(n_c)
    plan_ifft_nd = plan_ifft(ϕ_hat)
    plan_fx_U = plan_fft!(U_plan, 1)
    plan_bx_U = plan_ifft!(U_plan, 1)
    plan_fy_U = plan_fft!(U_plan, 2)
    plan_by_U = plan_ifft!(U_plan, 2)
    if basis isa CoadjointFourierBasis2D{T}
        ph = (Vector{Complex{T}}(undef, basis.Nx), Vector{Complex{T}}(undef, basis.Ny))
        plan_fft_U = plan_fft!(U_plan, (1, 2))
        plan_ifft_U = plan_ifft!(U_plan, (1, 2))
        plan_fz_U = nothing
        plan_bz_U = nothing
    else
        ph = (Vector{Complex{T}}(undef, basis.Nx), Vector{Complex{T}}(undef, basis.Ny),
            Vector{Complex{T}}(undef, basis.Nz))
        plan_fft_U = plan_fft!(U_plan, (1, 2, 3))
        plan_ifft_U = plan_ifft!(U_plan, (1, 2, 3))
        plan_fz_U = plan_fft!(U_plan, 3)
        plan_bz_U = plan_ifft!(U_plan, 3)
    end
    return _FourierNDWorkspaceData(
        q, B0, G_xy, ϕ, n_c, n_hat, ϕ_hat, ϕ_c, ph,
        plan_fft_U, plan_ifft_U, plan_fft_nd, plan_ifft_nd,
        plan_fx_U, plan_bx_U, plan_fy_U, plan_by_U, plan_fz_U, plan_bz_U)
end

function CoadjointWorkspace(
        basis::Union{CoadjointFourierBasis2D{T}, CoadjointFourierBasis3D{T}},
        rank::Integer; q::Real = -one(T),
        B0::Real = zero(T)) where {T <: Union{Float32, Float64}}
    !(rank isa Bool) || throw(ArgumentError(
        "CoadjointWorkspace: rank must be an integer in 1:$(length(basis)), got Bool $rank"))
    r = _validate_workspace_rank(length(basis), rank)
    q_T = _validate_charge(T, q, "CoadjointWorkspace")
    B0_T = _validate_magnetic_field_2d(
        T, basis.Lx, basis.Ly, basis.hbar, q_T, B0, "CoadjointWorkspace")
    data = _build_workspace_data_nd(basis, r, q_T, B0_T)
    return CoadjointWorkspace(basis, r, data)
end

function CoadjointWorkspace(
        d::Union{CoadjointOrbitDistribution2D{T},
        CoadjointOrbitDistribution3D{T}}) where {
        T <: Union{Float32, Float64}}
    _check_distribution_nd_shape(d, "CoadjointWorkspace")
    return CoadjointWorkspace(d.basis, size(d.U, ndims(d.U)); q = d.q, B0 = d.B0)
end

function _check_coadjoint_workspace_nd(
        d::Union{CoadjointOrbitDistribution2D{TD}, CoadjointOrbitDistribution3D{TD}},
        ws::CoadjointWorkspace{TW},
        context::AbstractString = "coadjoint_step!") where {TD, TW}
    _check_distribution_nd_shape(d, context)
    if d.basis isa CoadjointFourierBasis2D
        ws.basis isa CoadjointFourierBasis2D || throw(ArgumentError(
            "$context: workspace basis kind ($(nameof(typeof(ws.basis)))) does not match " *
            "distribution basis kind (CoadjointFourierBasis2D)"))
        ws.data isa _FourierNDWorkspaceData{2} || throw(ArgumentError(
            "$context: workspace data type ($(typeof(ws.data))) is incompatible with " *
            "CoadjointFourierBasis2D"))
    else
        ws.basis isa CoadjointFourierBasis3D || throw(ArgumentError(
            "$context: workspace basis kind ($(nameof(typeof(ws.basis)))) does not match " *
            "distribution basis kind (CoadjointFourierBasis3D)"))
        ws.data isa _FourierNDWorkspaceData{3} || throw(ArgumentError(
            "$context: workspace data type ($(typeof(ws.data))) is incompatible with " *
            "CoadjointFourierBasis3D"))
    end
    TD === TW || throw(ArgumentError(
        "$context: workspace element type $TW does not match distribution element type $TD"))
    size(ws.basis) == size(d.basis) || throw(ArgumentError(
        "$context: workspace grid size $(size(ws.basis)) does not match " *
        "distribution grid size $(size(d.basis))"))
    ws.basis.x_domain == d.basis.x_domain || throw(ArgumentError(
        "$context: workspace x_domain $(ws.basis.x_domain) does not match " *
        "distribution x_domain $(d.basis.x_domain)"))
    ws.basis.y_domain == d.basis.y_domain || throw(ArgumentError(
        "$context: workspace y_domain $(ws.basis.y_domain) does not match " *
        "distribution y_domain $(d.basis.y_domain)"))
    if d.basis isa CoadjointFourierBasis3D
        ws.basis.z_domain == d.basis.z_domain || throw(ArgumentError(
            "$context: workspace z_domain $(ws.basis.z_domain) does not match " *
            "distribution z_domain $(d.basis.z_domain)"))
    end
    ws.basis.hbar == d.basis.hbar || throw(ArgumentError(
        "$context: workspace hbar $(ws.basis.hbar) does not match " *
        "distribution hbar $(d.basis.hbar)"))
    ws.data.q == d.q || throw(ArgumentError(
        "$context: workspace charge q $(ws.data.q) does not match " *
        "distribution charge q $(d.q)"))
    ws.data.B0 == d.B0 || throw(ArgumentError(
        "$context: workspace magnetic field B0 $(ws.data.B0) does not match " *
        "distribution magnetic field B0 $(d.B0)"))
    R = size(d.U, ndims(d.U))
    ws.rank == R || throw(ArgumentError(
        "$context: workspace rank $(ws.rank) does not match distribution rank $R"))
    return nothing
end

function _fourier_nd_density_potential!(data::_FourierNDWorkspaceData{D, T},
        basis::Union{CoadjointFourierBasis2D{T}, CoadjointFourierBasis3D{T}},
        U::Array{Complex{T}, N}, Λ::Vector{T}) where {D, N, T <: Union{Float32, Float64}}
    N_tot = length(basis)
    R = size(U, N)
    ϕ = data.ϕ
    n_c = data.n_c
    n_hat = data.n_hat
    ϕ_hat = data.ϕ_hat
    ϕ_c = data.ϕ_c
    q = data.q
    inv_dV = inv(_cell_volume(basis))

    @inbounds for idx in 1:N_tot
        s = zero(T)
        for a in 1:R
            s += Λ[a] * abs2(U[idx + (a - 1) * N_tot])
        end
        n_c[idx] = Complex{T}(s * inv_dV)
    end
    mul!(n_hat, data.plan_fft_nd, n_c)
    G_hat = basis.G_hat
    @inbounds for idx in 1:N_tot
        ϕ_hat[idx] = (q * G_hat[idx]) * n_hat[idx]
    end
    mul!(ϕ_c, data.plan_ifft_nd, ϕ_hat)
    @inbounds for idx in 1:N_tot
        ϕ[idx] = real(ϕ_c[idx])
    end
    return ϕ
end

@inline function _fill_kinetic_phases!(ph::Vector{Complex{T}}, T_axis::Vector{T},
        hbar::T, τ_kin::T) where {T <: Union{Float32, Float64}}
    @inbounds for i in eachindex(ph, T_axis)
        ti = T_axis[i]
        if iszero(ti)
            ph[i] = one(Complex{T})
        else
            ph[i] = cis(-(τ_kin * ti) / hbar)
        end
    end
    return nothing
end

function _fourier_nd_magnetic_x_shear!(U::Array{Complex{T}, N},
        basis::Union{CoadjointFourierBasis2D{T}, CoadjointFourierBasis3D{T}},
        data::_FourierNDWorkspaceData{D, T},
        τ_x::T) where {D, N, T <: Union{Float32, Float64}}
    Nx, Ny = basis.Nx, basis.Ny
    N_xy = Nx * Ny
    N_planes = div(length(U), N_xy)
    hbar = basis.hbar
    qB0 = data.q * data.B0
    ay = first(basis.y_domain)
    Vmax_x = (T(π) * hbar) / basis.hx
    vx = basis.vx
    y = basis.y
    G_xy = data.G_xy

    @inbounds for m in 1:N_planes
        off = (m - 1) * N_xy
        for j in 1:Ny
            j_off = off + (j - 1) * Nx
            for i in 1:Nx
                U[j_off + i] *= G_xy[i, j]
            end
        end
    end
    mul!(U, data.plan_fx_U, U)
    @inbounds for j in 1:Ny
        qB0_dy = qB0 * (y[j] - ay)
        j_off = (j - 1) * Nx
        for i in 1:Nx
            v = _wrap_brillouin(vx[i] + qB0_dy, Vmax_x)
            iszero(v) && continue
            θ = -(τ_x * ((v * T(0.5)) * v)) / hbar
            p = cis(θ)
            ij = j_off + i
            for m in 1:N_planes
                U[(m - 1) * N_xy + ij] *= p
            end
        end
    end
    mul!(U, data.plan_bx_U, U)
    @inbounds for m in 1:N_planes
        off = (m - 1) * N_xy
        for j in 1:Ny
            j_off = off + (j - 1) * Nx
            for i in 1:Nx
                U[j_off + i] *= conj(G_xy[i, j])
            end
        end
    end
    return nothing
end

function _fourier_nd_magnetic_y_shear!(U::Array{Complex{T}, N},
        basis::Union{CoadjointFourierBasis2D{T}, CoadjointFourierBasis3D{T}},
        data::_FourierNDWorkspaceData{D, T},
        τ_y::T) where {D, N, T <: Union{Float32, Float64}}
    Nx, Ny = basis.Nx, basis.Ny
    N_xy = Nx * Ny
    N_planes = div(length(U), N_xy)
    hbar = basis.hbar
    qB0 = data.q * data.B0
    ax = first(basis.x_domain)
    Vmax_y = (T(π) * hbar) / basis.hy
    vy = basis.vy
    x = basis.x

    mul!(U, data.plan_fy_U, U)
    @inbounds for j in 1:Ny
        vyj = vy[j]
        j_off = (j - 1) * Nx
        for i in 1:Nx
            v = _wrap_brillouin(vyj - qB0 * (x[i] - ax), Vmax_y)
            iszero(v) && continue
            θ = -(τ_y * ((v * T(0.5)) * v)) / hbar
            p = cis(θ)
            ij = j_off + i
            for m in 1:N_planes
                U[(m - 1) * N_xy + ij] *= p
            end
        end
    end
    mul!(U, data.plan_by_U, U)
    return nothing
end

function _fourier_nd_kinetic_step!(U::Array{Complex{T}, N},
        basis::Union{CoadjointFourierBasis2D{T}, CoadjointFourierBasis3D{T}},
        data::_FourierNDWorkspaceData{D, T},
        τ_kin::T) where {D, N, T <: Union{Float32, Float64}}
    hbar = basis.hbar
    if iszero(data.B0)
        if basis isa CoadjointFourierBasis2D{T}
            Nx, Ny, R = size(U)
            phx, phy = data.ph
            _fill_kinetic_phases!(phx, basis.Tx, hbar, τ_kin)
            _fill_kinetic_phases!(phy, basis.Ty, hbar, τ_kin)

            mul!(U, data.plan_fft_U, U)
            @inbounds for a in 1:R
                for j in 1:Ny
                    pyj = phy[j]
                    for i in 1:Nx
                        U[i, j, a] *= phx[i] * pyj
                    end
                end
            end
            mul!(U, data.plan_ifft_U, U)
        else
            Nx, Ny, Nz, R = size(U)
            phx, phy, phz = data.ph
            _fill_kinetic_phases!(phx, basis.Tx, hbar, τ_kin)
            _fill_kinetic_phases!(phy, basis.Ty, hbar, τ_kin)
            _fill_kinetic_phases!(phz, basis.Tz, hbar, τ_kin)

            mul!(U, data.plan_fft_U, U)
            @inbounds for a in 1:R
                for l in 1:Nz
                    pzl = phz[l]
                    for j in 1:Ny
                        pyz = phy[j] * pzl
                        for i in 1:Nx
                            U[i, j, l, a] *= phx[i] * pyz
                        end
                    end
                end
            end
            mul!(U, data.plan_ifft_U, U)
        end
        return nothing
    end

    # Symmetric 3-shear Landau propagator Φ_x(τ_x) ∘ Φ_y(τ_y) ∘ Φ_x(τ_x) in (x, y), the mp(2)
    # factorisation of the continuum cyclotron rotation with subcycling so |θ_sub| ≤ π/3 keeps
    # tan(θ_sub/2) bounded and well-conditioned; in 3D, H_z commutes with H_{xy}^{mag} and is
    # composed via an exact 1D Fourier kinetic step in z. On the finite grid the wrapped
    # velocities do not commute to a constant, so the (x, y) factorisation approximates
    # exp(-iτ H_{xy}^mag / ħ) with local error O(τ³).
    qB0 = data.q * data.B0
    θ_tot = qB0 * τ_kin
    isfinite(θ_tot) || throw(ErrorException(
        "coadjoint_step!: $(D)D Fourier magnetic cyclotron angle overflowed in $T"))
    nsub_f = ceil(abs(θ_tot) / (T(π) / T(3)))
    (isfinite(nsub_f) && nsub_f < T(typemax(Int))) || throw(ErrorException(
        "coadjoint_step!: $(D)D Fourier magnetic cyclotron angle overflowed in $T"))
    nsub = max(1, Int(nsub_f))
    θ_sub = θ_tot / T(nsub)
    τ_x = tan(T(0.5) * θ_sub) / qB0
    τ_y = sin(θ_sub) / qB0
    (isfinite(τ_x) && isfinite(τ_y)) || throw(ErrorException(
        "coadjoint_step!: $(D)D Fourier magnetic cyclotron angle overflowed in $T"))
    _fourier_nd_magnetic_x_shear!(U, basis, data, τ_x)
    _fourier_nd_magnetic_y_shear!(U, basis, data, τ_y)
    if nsub > 1
        two_τ_x = T(2) * τ_x
        for _ in 2:nsub
            _fourier_nd_magnetic_x_shear!(U, basis, data, two_τ_x)
            _fourier_nd_magnetic_y_shear!(U, basis, data, τ_y)
        end
    end
    _fourier_nd_magnetic_x_shear!(U, basis, data, τ_x)

    if basis isa CoadjointFourierBasis3D{T}
        Nx, Ny, Nz, R = size(U)
        phz = data.ph[3]
        _fill_kinetic_phases!(phz, basis.Tz, hbar, τ_kin)
        mul!(U, data.plan_fz_U, U)
        @inbounds for a in 1:R, l in 1:Nz

            pzl = phz[l]
            for j in 1:Ny, i in 1:Nx

                U[i, j, l, a] *= pzl
            end
        end
        mul!(U, data.plan_bz_U, U)
    end
    return nothing
end

function _fourier_nd_potential_kick!(U::Array{Complex{T}, N}, Λ::Vector{T},
        basis::Union{CoadjointFourierBasis2D{T}, CoadjointFourierBasis3D{T}},
        data::_FourierNDWorkspaceData{D, T},
        τ_kick::T) where {D, N, T <: Union{Float32, Float64}}
    N_tot = length(basis)
    R = size(U, N)
    hbar = basis.hbar
    q = data.q
    ϕ = _fourier_nd_density_potential!(data, basis, U, Λ)

    @inbounds for idx in 1:N_tot
        ϕ_idx = ϕ[idx]
        iszero(ϕ_idx) && continue
        θ = -(τ_kick * (q * ϕ_idx)) / hbar
        p = cis(θ)
        for a in 1:R
            U[idx + (a - 1) * N_tot] *= p
        end
    end
    return nothing
end

# Symmetric Strang substep T(τ_sub / 2) ∘ V(τ_sub) ∘ T(τ_sub / 2).
function _fourier_nd_strang_substep!(U::Array{Complex{T}, N}, Λ::Vector{T},
        basis::Union{CoadjointFourierBasis2D{T}, CoadjointFourierBasis3D{T}},
        data::_FourierNDWorkspaceData{D, T},
        τ_sub::T) where {D, N, T <: Union{Float32, Float64}}
    half_τ = T(0.5) * τ_sub
    _fourier_nd_kinetic_step!(U, basis, data, half_τ)
    _fourier_nd_potential_kick!(U, Λ, basis, data, τ_sub)
    _fourier_nd_kinetic_step!(U, basis, data, half_τ)
    return nothing
end

function _coadjoint_step_nd_impl!(
        d::Union{CoadjointOrbitDistribution2D{T}, CoadjointOrbitDistribution3D{T}},
        method::CoadjointSplitting,
        workspace::CoadjointWorkspace{T},
        τ_T::T) where {T <: Union{Float32, Float64}}
    U = d.U
    Λ = d.Λ
    basis = d.basis
    data = workspace.data
    if method.order == 2
        _fourier_nd_strang_substep!(U, Λ, basis, data, τ_T)
    elseif iszero(data.B0)
        w1, w0 = _yoshida_weights(T)
        τ1 = w1 * τ_T
        τ0 = w0 * τ_T
        half_τ1 = T(0.5) * τ1
        τ_mid = T(0.5) * ((w1 + w0) * τ_T)
        _fourier_nd_kinetic_step!(U, basis, data, half_τ1)
        _fourier_nd_potential_kick!(U, Λ, basis, data, τ1)
        _fourier_nd_kinetic_step!(U, basis, data, τ_mid)
        _fourier_nd_potential_kick!(U, Λ, basis, data, τ0)
        _fourier_nd_kinetic_step!(U, basis, data, τ_mid)
        _fourier_nd_potential_kick!(U, Λ, basis, data, τ1)
        _fourier_nd_kinetic_step!(U, basis, data, half_τ1)
    else
        w1, w0 = _yoshida_weights(T)
        _fourier_nd_strang_substep!(U, Λ, basis, data, w1 * τ_T)
        _fourier_nd_strang_substep!(U, Λ, basis, data, w0 * τ_T)
        _fourier_nd_strang_substep!(U, Λ, basis, data, w1 * τ_T)
    end
    return d
end

function coadjoint_step!(
        d::Union{CoadjointOrbitDistribution2D{T}, CoadjointOrbitDistribution3D{T}},
        method::CoadjointSplitting, workspace::CoadjointWorkspace,
        τ::Real) where {T <: Union{Float32, Float64}}
    _check_coadjoint_workspace_nd(d, workspace, "coadjoint_step!")
    !(τ isa Bool) || throw(ArgumentError(
        "coadjoint_step!: τ must be a real number, got Bool $τ"))
    τ_T = _finite_step(τ, T)
    _resolve_coadjoint_tol(method.tol, T)
    all(isfinite, d.U) || throw(ArgumentError(
        "coadjoint_step!: d.U contains non-finite entries"))
    all(isfinite, d.Λ) || throw(ArgumentError(
        "coadjoint_step!: d.Λ contains non-finite entries"))
    all(>=(zero(T)), d.Λ) || throw(ArgumentError(
        "coadjoint_step!: d.Λ entries must be non-negative"))
    iszero(τ_T) && return d
    return _coadjoint_step_nd_impl!(d, method, workspace, τ_T)
end

function coadjoint_step!(
        d::Union{CoadjointOrbitDistribution2D, CoadjointOrbitDistribution3D},
        method::CoadjointSplitting, τ::Real)
    return coadjoint_step!(d, method, CoadjointWorkspace(d), τ)
end
