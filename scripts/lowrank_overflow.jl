# Probe: four inputs of the low-rank factor spaces whose entries are finite but whose products,
# norms or singular values overflow in T, in Float64 and Float32 (case 4 in Float32 only):
#   1. the bases `_basis_x` and `_basis_v` of a matrix A with entries up to floatmax(T) / 2,
#      and of B with every entry ±floatmax(T) / 2, on the grid and on the spline space;
#   2. `LowRankDistribution(space::SplineFactorSpace, F, 1)` for F constant at floatmax(T),
#      floatmax(T) / 16 and floatmax(T) / 32;
#   3. `LowRankDistribution(dist::GridDistribution, r)` at full rank for a finite F whose norm
#      overflows;
#   4. `LowRankDistribution(space::SplineFactorSpace, F, 1; fixed = e₁)` for an F whose fixed
#      mode column is 2^-80 and whose other entries reach 2^127.
# The spline space has 16 periodic cubic x-splines of [0, 4π) and 97 clamped cubic v-cells of
# [−25, 25]; the grid has 24 × 40 nodes of [0, 4π) × [−10, 10]. The reference values of cases 3
# and 4 are computed in BigFloat from the inputs, the singular values of case 2 in Float64 from
# the matrix of ones. Seeded draws are standard normal in Float64, rounded to T.
# Run, from the repository root:
#   julia --startup-file=no --project=. scripts/lowrank_overflow.jl
using LinearAlgebra, Printf, Random
using VlasovMethods
using VlasovMethods: _basis_x, _basis_v

function spline_space(T)
    SplineFactorSpace(PeriodicBSplineBasis(UniformMesh(16, zero(T) .. T(4π)), 3),
        BSplineBasis(UniformMesh(97, T(-25) .. T(25)), 3, Free()))
end

grid_dist(T, f) = GridDistribution(f, (zero(T), T(4π)), (T(-10), T(10)))

big_mat(A) = BigFloat.(A)

# 1: a two-column A with entries of magnitude up to floatmax(T) / 2, and B of the signs of A
# times floatmax(T) / 2, on each axis of each space
function case_basis(T)
    for (name, space) in (("grid", GridFactorSpace(grid_dist(T, zeros(T, 24, 40)))),
        ("spline", spline_space(T)))
        nx, nv = size(space)
        for (axis, basis, n) in (("x", _basis_x, nx), ("v", _basis_v, nv))
            A = T.(randn(Xoshiro(1), n, 2))
            A .*= (floatmax(T) / 2) / maximum(abs, A)
            B = sign.(A) .* (floatmax(T) / 2)
            for (label, M) in (("A", A), ("B = sign.(A) max|A|", B))
                Q = basis(space, M)
                W = weighted(space, axis, M)
                @printf("case 1  %-7s %-6s axis %s, %-19s: max|M| = %.6g, the matrix W that the QR takes is finite: %-5s, its column norms are finite: %-5s, NaN entries of the basis: %3d of %3d\n",
                    T, name, axis, label, maximum(abs, M), all(isfinite, W),
                    all(isfinite, norm.(eachcol(W))), count(isnan, Q), length(Q))
            end
        end
    end
end

# the matrix whose QR the basis takes: √h M on the grid, U M on the spline space
weighted(space::GridFactorSpace, axis, M) = sqrt(step(axis == "x" ? space.x : space.v)) .* M
weighted(space::SplineFactorSpace, axis, M) = (axis == "x" ? space.Ux : space.Uv) * M

# 2: F constant at c on the spline space, for three c near floatmax(T)
function case_spline_s(T)
    space = spline_space(T)
    nx, nv = size(space)
    # F / c is the matrix of ones, so its largest L² singular value is c σ₁ with σ₁ that of ones
    σ₁ = opnorm(Float64.(space.Ux) * ones(nx, nv) * Float64.(space.Uv)')
    for c in (floatmax(T), floatmax(T) / 16, floatmax(T) / 32)
        F = fill(c, nx, nv)
        d = LowRankDistribution(space, F, 1)
        # the matrix whose QR `orthonormalize_x` takes where the L² norm of F is finite
        W = space.Ux * (F * (space.Mv * d.V))
        @printf("case 2  %-7s: F = %.6g everywhere, largest L² singular value / floatmax = %.4g, S = %s, all(isfinite, X) = %s, all(isfinite, V) = %s, all(isfinite, Ux F Mv V) = %s\n",
            T, c, c / floatmax(T) * σ₁, d.S, all(isfinite, d.X),
            all(isfinite, d.V),
            all(isfinite, W))
    end
end

# 3: the full-rank grid factorisation of a finite F whose norm overflows, against F / k for the
# power of two k = 2^exponent(floatmax(T)), whose norm is finite
function case_grid_threshold(T)
    nx, nv = 24, 40
    F = T.((randn(Xoshiro(3), nx, nv) ./ 3) .* (floatmax(T) / 2))
    k = ldexp(one(T), exponent(floatmax(T)))
    unit = big(eps(T)) * maximum(abs, big_mat(F))
    miss(d, s) = Float64(maximum(abs, big_mat(d.X) * big_mat(d.S) * big_mat(d.V)' .* s -
                                      big_mat(F)) / unit)
    d = LowRankDistribution(grid_dist(T, F), nx)
    d₀ = LowRankDistribution(grid_dist(T, F ./ k), nx)
    @printf("case 3  %-7s: all(isfinite, F) = %s, norm(F) = %s, max|X S Vᵀ − F| = %.3g eps(T) max|F|, of F / k scaled by k: %.3g eps(T) max|F|\n",
        T, all(isfinite, F), norm(F), miss(d, 1), miss(d₀, big(k)))
end

# 4: a fixed mode e₁ whose column of F is far below the entries that make the norm overflow
function case_fixed_mode(T)
    space = spline_space(T)
    nx, nv = size(space)
    F = zeros(T, nx, nv)
    F[:, 1] .= ldexp(one(T), -80)
    for (i, js) in zip((1, 5, 9, 13), (5:24, 29:48, 53:72, 77:96))
        F[i, js] .= ldexp(one(T), 127)
    end
    e₁ = zeros(T, nv, 1)
    e₁[1] = one(T)
    d = LowRankDistribution(space, F, 1; fixed = e₁)
    # the fixed-mode projection F Mv V of F and of the factorisation X S Vᵀ, with V = e₁ / ‖e₁‖
    V = big_mat(d.V)
    Mv = big_mat(space.Mv)
    P = big_mat(F) * (Mv * V)
    Pd = big_mat(d.X) * big_mat(d.S) * (V' * Mv * V)
    @printf("case 4  %-7s: all(isfinite, F) = %s, isfinite(L² norm of F) = %s, ‖F Mv V‖ = %.4g, ‖X S Vᵀ Mv V‖ = %.4g, relative error = %.4g, S = %s\n",
        T, all(isfinite, F), isfinite(norm((space.Ux * F) * space.Uv')), Float64(norm(P)),
        Float64(norm(Pd)), Float64(norm(Pd - P) / norm(P)), d.S)
end

for T in (Float64, Float32)
    case_basis(T)
end
for T in (Float64, Float32)
    case_spline_s(T)
end
for T in (Float64, Float32)
    case_grid_threshold(T)
end
case_fixed_mode(Float32)
