"""
    fσ(x, shape_fun)

Evaluate the shape function `shape_fun` at the normalised separation `x = (x - xₖ) ./ σ`.
"""
fσ(x, shape_fun) = shape_fun(x)

const _TENT_C = sqrt(1.5)^3
const _STEP_C = 1 / sqrt(8)
const _GAUSS_C = 1.301^3

"""
    tent_fun(x)

Tent-like shape function of Jarrin et al. (2006). The support is `[-1,1]×[-1,1]×[-1,1]`
and each 1D factor `f(ξ) = √(3/2) (1 - |ξ|)` satisfies the normalisation
``\\int_{-1}^{1} f^2(ξ)\\, dξ = 1``.
"""
@inline function tent_fun(x)
    x1, x2, x3 = abs(x[1]), abs(x[2]), abs(x[3])
    (x1 <= 1 && x2 <= 1 && x3 <= 1) || return 0.0
    return _TENT_C * (1 - x1) * (1 - x2) * (1 - x3)
end

"""
    step_fun(x)

Step (top-hat) shape function. The support is `[-1,1]×[-1,1]×[-1,1]` and it satisfies
``\\int f^2\\, dV = 1`` over the support.
"""
@inline function step_fun(x)
    (abs(x[1]) <= 1 && abs(x[2]) <= 1 && abs(x[3]) <= 1) || return 0.0
    return _STEP_C
end

"""
    trunc_gauss_fun(x)

Truncated Gaussian shape function. The support is `[-1,1]×[-1,1]×[-1,1]` and each 1D factor
`f(ξ) = C exp(-9 ξ² / 2)` satisfies ``\\int_{-1}^{1} f^2(ξ)\\, dξ = 1``.
"""
@inline function trunc_gauss_fun(x)
    (abs(x[1]) <= 1 && abs(x[2]) <= 1 && abs(x[3]) <= 1) || return 0.0
    return _GAUSS_C * exp(-4.5 * (x[1]^2 + x[2]^2 + x[3]^2))
end

"""
    DFSEM_fun(r)

Radial shape function of the DFSEM (Poletto et al. 2013):
`q(r) = r sin²(π r)` for `0 ≤ r ≤ 1`, zero otherwise, where `r = |x - xₖ| / σ`.
Inside the eddy the velocity is proportional to `q(r) / r³ (r⃗ × α)`, which is finite for `r → 0`.
"""
@inline function DFSEM_fun(r::Real)
    abs(r) <= 1 || return 0.0
    return sin(pi * r)^2 * r
end
