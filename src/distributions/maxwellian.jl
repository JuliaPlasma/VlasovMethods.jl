@doc raw"""
    MaxwellianDistribution(v)

The normalised Maxwellian of unit temperature and zero mean in `d = length(v)` velocity
dimensions,

```math
f_M(v) = (2\pi)^{-d/2} \, \exp\!\left(-\tfrac{1}{2} |v|^2\right) ,
\qquad \int_{\mathbb{R}^d} f_M \, dv = 1 .
```

!!! note "Dimension-dependent normalisation"
    The prefactor ``(2\pi)^{-d/2}`` adapts to `d = length(v)` so that ``\int_{\mathbb{R}^d}
    f_M \, dv = 1`` in every velocity dimension: ``(2\pi)^{-1/2}`` for ``d = 1`` and
    ``(2\pi)^{-1}`` for ``d = 2``.
"""
function MaxwellianDistribution(v)
    d = length(v)
    return (2π)^(-d / 2) * exp(-dot(v, v) / 2)
end
