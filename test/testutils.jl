# Shared helpers and reference data for the test suite

const R_ISO = 0.01 * Matrix(1.0I, 3, 3)

# anisotropic Reynolds stress tensor with non-zero shear components (realisable by the DFSEM:
# every eigenvalue is smaller than the turbulent kinetic energy k = tr(R)/2)
const R_AN = [2.45e-1 -7.03e-2 2.68e-3;
              -7.03e-2 2.3e-1 -4.46e-5;
              2.68e-3 -4.46e-5 4.39e-1]

"""
    mc_cov(method, R, M; Vb, point)

Covariance of the fluctuation at `point` over `M` independent eddy realisations in the box `Vb`.
`method` is `:SEM` or `:DFSEM`, `R` a Reynolds stress matrix or interpolator.
"""
function mc_cov(method::Symbol, R, M::Int; Vb, point)
    U = zeros(M, 3)
    for m in 1:M
        Ed = initialize_eddies(Vb)
        U[m, :] = method === :SEM ? compute_uSEM(point, Ed, Vb, R) : compute_uDFSEM(point, Ed, Vb, R)
    end
    return cov(U)
end

"""
    normalized_divergence(f, p; dl = 1e-5)

`|∇⋅u| / |∇u|` of the velocity field `f` at `p` from central differences, `NaN` if the field is
locally zero.
"""
function normalized_divergence(f, p::SVector{3,Float64}; dl = 1e-5)
    ex, ey, ez = SVector(dl, 0.0, 0.0), SVector(0.0, dl, 0.0), SVector(0.0, 0.0, dl)
    dudx = (f(p + ex)[1] - f(p - ex)[1]) / (2dl)
    dvdy = (f(p + ey)[2] - f(p - ey)[2]) / (2dl)
    dwdz = (f(p + ez)[3] - f(p - ez)[3]) / (2dl)
    g = norm(SVector(dudx, dvdy, dwdz))
    return g == 0 ? NaN : abs(dudx + dvdy + dwdz) / g
end

alloc_uSEM(p, Ed, Vb, Re) = @allocated compute_uSEM(p, Ed, Vb, Re)
alloc_uDFSEM(p, Ed, Vb, Re) = @allocated compute_uDFSEM(p, Ed, Vb, Re)

# random point inside the domain [a, b]² of the inlet plane x = 0
rand_point(rng, a, b) = SVector(0.0, a + (b - a) * rand(rng), a + (b - a) * rand(rng))
