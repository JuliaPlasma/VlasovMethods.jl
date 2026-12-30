# Shared dimension-generic helpers, validators, and Casimirs for the 2D2V and 3D3V periodic
# Fourier coadjoint-orbit Vlasov–Poisson representations.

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
