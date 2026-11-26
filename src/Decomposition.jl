"""
    cholesky_decomposition(R::AbstractMatrix) -> SMatrix{3,3,Float64}

Lower-triangular Cholesky factor `A` of the 3×3 Reynolds stress tensor, `R = A Aᵀ`
(Jarrin et al. 2006, eq. 9). The fluctuation `u'ᵢ = Aᵢⱼ ũⱼ` of an uncorrelated unit-variance
signal `ũ` then has the prescribed second-order statistics. Returns a static matrix.
"""
function cholesky_decomposition(R::AbstractMatrix)
    size(R) == (3, 3) || throw(ArgumentError("The Reynolds stress tensor has to be a 3x3 matrix"))
    return _cholesky3(SMatrix{3,3,Float64}(R))
end

@inline function _cholesky3(R::SMatrix{3,3,Float64})
    iszero(R) && return zero(SMatrix{3,3,Float64})
    d1 = R[1, 1]
    d1 > 0 || throw(ArgumentError("Reynolds stress tensor is not positive definite (R₁₁ = $d1)"))
    a11 = sqrt(d1)
    a21 = R[2, 1] / a11
    d2 = R[2, 2] - a21^2
    d2 > 0 || throw(ArgumentError("Reynolds stress tensor is not positive definite (R₂₂ - a₂₁² = $d2)"))
    a22 = sqrt(d2)
    a31 = R[3, 1] / a11
    a32 = (R[3, 2] - a21 * a31) / a22
    d3 = R[3, 3] - a31^2 - a32^2
    d3 > 0 || throw(ArgumentError("Reynolds stress tensor is not positive definite (R₃₃ - a₃₁² - a₃₂² = $d3)"))
    a33 = sqrt(d3)
    return @SMatrix [a11 0.0 0.0; a21 a22 0.0; a31 a32 a33]
end
