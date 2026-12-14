# The reference code path of three kernels of the low-rank steps, which the steps must match to a
# few ulp: `_parity_basis` on a spline space factorises the half mass matrix Eᵀ Mv E on every
# call, `_rk4!` allocates its stages, its stage inputs and its result, and the residual of
# `_midpoint_gmres` forms its midpoint by broadcast. `with_reference_path(f)` adds each kernel as
# a more specific method of the package's function, runs `f` in the latest world, and deletes the
# methods again, so a step that runs inside `f` takes the reference kernels and every other line
# of the package's step. `REFERENCE_CALLS` counts the calls of each kernel, so that a test can
# show that the step reached them.

using LinearAlgebra: UpperTriangular, norm, qr
using VlasovMethods: VlasovMethods

const REFERENCE_CALLS = Dict(:parity_basis => 0, :rk4 => 0, :midpoint_gmres => 0)

# The step and the reference compile apart, so FMA contraction and the order of a sum may differ
# between them by a few ulp. `agree` compares two tuples of factors entry by entry: an array to
# `8 * eps(T)` in norm, an integer exactly.
agree(a::Tuple, b::Tuple) = length(a) == length(b) && all(map(agree, a, b))
agree(a::Integer, b::Integer) = a == b
function agree(a::AbstractArray{T}, b::AbstractArray{T}) where {T <: AbstractFloat}
    return size(a) == size(b) && isapprox(a, b; rtol = 8 * eps(T))
end

# one step of the classical RK4 tableau, b = (1, 2, 2, 1)/6, with a new array for each stage,
# each stage input and the result
function reference_rk4(rhs!, y, t, τ)
    k1 = rhs!(similar(y), y, t)
    k2 = rhs!(similar(y), y .+ (τ / 2) .* k1, t + τ / 2)
    k3 = rhs!(similar(y), y .+ (τ / 2) .* k2, t + τ / 2)
    k4 = rhs!(similar(y), y .+ τ .* k3, t + τ)
    return y .+ (τ / 6) .* (k1 .+ 2 .* k2 .+ 2 .* k3 .+ k4)
end

# the parity basis with the half map and the Cholesky factor of Eᵀ Mv E built in the call
function reference_parity_basis(space, Vfix::AbstractMatrix{T}, A::AbstractMatrix{T},
        parity) where {T}
    nv = size(space)[2]
    E = VlasovMethods._half_map(T, nv, parity)
    nh = size(E, 2)
    m = size(Vfix, 2)
    B = hcat(Vfix[1:nh, :], (A[1:nh, :] .+ parity .* A[nv:-1:(nv + 1 - nh), :]) ./ 2)
    n = min(nh, size(B, 2))
    U = VlasovMethods._upper_cholesky(E' * (space.Mv * E))
    Q = UpperTriangular(U) \ Matrix(qr(U * B).Q)[:, 1:n]
    Q[:, 1:m] .= Vfix[1:nh, :]
    return E * Q
end

# the Newton–GMRES midpoint solve with the midpoint formed by broadcast in every residual
function reference_midpoint_gmres(R, R_lin, y₀, τ, name; tol, max_iterations)
    GS = VlasovMethods.GeometricSolvers
    all(isfinite, y₀) || return copy(y₀)
    T = eltype(y₀)
    τ_T = T(τ)
    tol_T = T(tol)
    r₀ = R(y₀)
    pred = y₀ .+ τ_T .* r₀
    all(isfinite, pred) || return pred
    scale = max(norm(y₀), norm(τ_T .* r₀))
    f_abstol = tol_T * scale + VlasovMethods._parity_roundoff_floor(T, y₀)
    isfinite(scale) && isfinite(f_abstol) || error("non-finite residual scale")
    sz = size(y₀)
    x₀ = vec(y₀)
    function residual!(r, x, p)
        ym = reshape(x, sz)
        r .= x .- x₀ .- τ_T .* vec(R(y₀ ./ 2 .+ ym ./ 2))
        return r
    end
    function jvp!(Jv, x, w, p)
        W = reshape(w, sz)
        Jv .= w .- (τ_T / 2) .* vec(R_lin(W))
        return Jv
    end
    solver = GS.Newton(;
        linsolve = GS.GMRES(; maxiter = 100, restart = 30, forcing = GS.FixedForcing(1e-3)),
        jacobian = GS.JVPFunction(jvp!))
    options = GS.Options(T;
        f_abstol, f_reltol = 0, x_reltol = 0, rate_test = false, max_iterations)
    x, status = GS.solve(GS.NonlinearProblem(residual!), copy(x₀), solver; options)
    status.code === GS.SUCCESS ||
        error("the reference midpoint solve returned $(status.code)")
    return reshape(x, sz)
end

# the methods of the three kernels, those of the keyword call of `_midpoint_gmres` included
function kernel_methods()
    kw = Tuple{NamedTuple, typeof(VlasovMethods._midpoint_gmres), Vararg{Any}}
    return Set([collect(methods(VlasovMethods._rk4!));
                collect(methods(VlasovMethods._parity_basis));
                collect(methods(VlasovMethods._midpoint_gmres));
                collect(methods(Core.kwcall, kw))])
end

function with_reference_path(f)
    before = kernel_methods()
    try
        @eval function VlasovMethods._rk4!(rhs!, y₁::Matrix{T}, y::Matrix{T}, t::T, τ::T,
                stages) where {T}
            REFERENCE_CALLS[:rk4] += 1
            # a new array, as the reference allocates it, and not `y₁`: a step that hands
            # `_rk4!` an array that another live result or a later substep reads differs from it
            return reference_rk4(rhs!, y, t, τ)
        end
        @eval function VlasovMethods._parity_basis(
                space::VlasovMethods.SplineFactorSpace{T}, Vfix::Matrix{T}, A::Matrix{T},
                parity::Int) where {T}
            REFERENCE_CALLS[:parity_basis] += 1
            return reference_parity_basis(space, Vfix, A, parity)
        end
        @eval function VlasovMethods._midpoint_gmres(R, R_lin, y₀::Matrix{T}, τ::T,
                name::String; tol, max_iterations) where {T}
            REFERENCE_CALLS[:midpoint_gmres] += 1
            return reference_midpoint_gmres(R, R_lin, y₀, τ, name; tol, max_iterations)
        end
        return Base.invokelatest(f)
    finally
        foreach(Base.delete_method, setdiff(Base.invokelatest(kernel_methods), before))
    end
end
