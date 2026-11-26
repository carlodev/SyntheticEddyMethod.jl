# Anisotropic Reynolds stress tensor with the SEM and the divergence-free SEM (DFSEM).
# Run with:  julia --project examples/anisotropic_dfsem.jl
using SyntheticEddyMethod
using Random, Statistics, LinearAlgebra, StaticArrays

σ = 0.1
y = collect(0.0:0.1:2.0)
z = collect(0.0:0.1:2.0)
U₀ = 1.0

# Reynolds stress tensor with shear components (e.g. taken from a boundary layer)
Re = [2.45e-1 -7.03e-2 2.68e-3;
      -7.03e-2 2.3e-1 -4.46e-5;
      2.68e-3 -4.46e-5 4.39e-1]

# The DFSEM works in the principal axes of Re: every eigenvalue λᵢ must be smaller than the
# turbulent kinetic energy k = tr(Re)/2, otherwise the corresponding component is clipped.
V, s = compute_RL(Re)
println("eigenvalues = ", round.(eigvals(Symmetric(Re)); digits = 4), "   k = ", round(compute_kp(Re); digits = 4),
        "   DFSEM scales √(2(k-λ)) = ", round.(s; digits = 4))

Vb = VirtualBox(y, z, σ; rng = Xoshiro(1))
point = SVector(0.0, 1.0, 1.0)

# --- 1. second-order statistics: covariance over independent eddy realisations at one point
function covariance(method, M)
    U = zeros(M, 3)
    for m in 1:M
        Eddies = initialize_eddies(Vb)
        U[m, :] = method === :SEM ? compute_uSEM(point, Eddies, Vb, Re) : compute_uDFSEM(point, Eddies, Vb, Re)
    end
    return cov(U)
end
M = 20_000
println("\nprescribed Reynolds stress:")
display(Re)
for method in (:SEM, :DFSEM)
    C = covariance(method, M)
    println("\n$method: covariance over $M realisations, relative error ", round(norm(C - Re) / norm(Re); digits = 3))
    display(round.(C; sigdigits = 3))
end

# --- 2. divergence of the two formulations (central differences at random points)
function normalized_divergence(f, p; dl = 1e-5)
    ex, ey, ez = SVector(dl, 0.0, 0.0), SVector(0.0, dl, 0.0), SVector(0.0, 0.0, dl)
    dudx = (f(p + ex)[1] - f(p - ex)[1]) / 2dl
    dvdy = (f(p + ey)[2] - f(p - ey)[2]) / 2dl
    dwdz = (f(p + ez)[3] - f(p - ez)[3]) / 2dl
    return abs(dudx + dvdy + dwdz) / norm(SVector(dudx, dvdy, dwdz))
end
Vbd = VirtualBox(y, z, σ; rng = Xoshiro(2))
Vbd.N *= 4                            # denser population so that every point is covered
Eddies = initialize_eddies(Vbd)
rng = Xoshiro(3)
println("\n|∇⋅u| / |∇u| at 5 random points")


for _ in 1:5
    p = SVector(0.0, 2rand(rng), 2rand(rng))
    d_sem = normalized_divergence(q -> compute_uSEM(q, Eddies, Vbd, Re), p)
    d_df = normalized_divergence(q -> compute_uDFSEM(q, Eddies, Vbd, Re), p)
    println("  SEM: ", round(d_sem; sigdigits = 2), "    DFSEM: ", round(d_df; sigdigits = 2))
end


# --- 3. a divergence-free time series with the anisotropic tensor
dt = 0.01
Nt = 5000
Eddies = initialize_eddies(Vb)
U = zeros(Nt, 3)
for i in 1:Nt
    U[i, :] = compute_fluct(point, (i - 1) * dt, Eddies, U₀, Vb, Re; DFSEM = true)
end
println("\nDFSEM time series: variances = ", round.(vec(var(U; dims = 1)); digits = 3),
        "  (target diag(Re) = ", round.(diag(Re); digits = 3), ")")
println("                   <u'v'>    = ", round(cov(U[:, 1], U[:, 2]); digits = 3), "  (target ", Re[1, 2], ")")
