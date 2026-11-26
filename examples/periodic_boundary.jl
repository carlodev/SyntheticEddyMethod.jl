# Periodic boundary conditions.
#
# A periodic direction is declared when the VirtualBox is built. In that direction the box spans
# exactly one period (no σ padding) and every eddy acts on the domain through its nearest periodic
# image (minimum-image convention), so the generated field satisfies u(z) == u(z + Lz) exactly.
# This is what a spanwise-periodic LES needs at its inlet.
#
# Run with:  julia --project examples/periodic_boundary.jl
using SyntheticEddyMethod
using Random, LinearAlgebra, StaticArrays

σ = 0.1
y = collect(0.0:0.1:2.0)
z = collect(0.0:0.1:2.0)          # z will be the periodic direction, period Lz = 2
Lz = z[end] - z[1]
U₀ = 1.0
TI = 0.1
dt = 0.01

# ---------------------------------------------------------------- periodic in z (default direction)
Vb = VirtualBox(y, z, σ; periodic = true, rng = Xoshiro(1))
println(Vb)                       # periodic = (false, false, true); Z_start = 0, Z_end = 2: no padding in z
Re, Eddies = initialize_eddies(U₀, TI, Vb)

plane = create_vector_points(0.0, y, z)                                 # z varies fastest
U = reshape(compute_fluct(plane, dt, Eddies, U₀, Vb, Re), length(z), length(y))
println("max |u(z = 0) - u(z = Lz)| over the plane = ", maximum(norm.(U[1, :] .- U[end, :])))

p = SVector(0.0, 1.3, 0.45)
u1 = compute_fluct(p, dt, Eddies, U₀, Vb, Re)
u2 = compute_fluct(p + SVector(0.0, 0.0, 3Lz), dt, Eddies, U₀, Vb, Re)  # three periods away
println("u(p) - u(p + 3 Lz ẑ) = ", u1 - u2)

# ---------------------------------------------------------------- periodic in y and z, divergence-free
Vb2 = VirtualBox(y, z, σ; periodic = (:y, :z), rng = Xoshiro(2))
Re2, Eddies2 = initialize_eddies(U₀, TI, Vb2)
U2 = reshape(compute_fluct(plane, dt, Eddies2, U₀, Vb2, Re2; DFSEM = true), length(z), length(y))
println("DFSEM, y and z periodic: max |u(y = 0) - u(y = Ly)| = ", maximum(norm.(U2[:, 1] .- U2[:, end])),
        ", max |u(z = 0) - u(z = Lz)| = ", maximum(norm.(U2[1, :] .- U2[end, :])))

# ---------------------------------------------------------------- periodic in x: frozen periodic field
# With x periodic the eddies wrap around instead of being regenerated, so the field is periodic in
# space (period Lx) and in time (period Lx / U₀): useful to build a periodic initial condition.
x = collect(0.0:0.1:1.0)
Lx = x[end] - x[1]
Vb3 = VirtualBox(x, y, z, σ; periodic = :x, rng = Xoshiro(3))
Re3, Eddies3 = initialize_eddies(U₀, TI, Vb3)
p = SVector(0.3, 1.0, 1.0)
u0 = compute_fluct(p, 0.0, Eddies3, U₀, Vb3, Re3)
ux = compute_fluct(p + SVector(Lx, 0.0, 0.0), 0.0, Eddies3, U₀, Vb3, Re3)
uT = compute_fluct(p, Lx / U₀, Eddies3, U₀, Vb3, Re3)                   # one period later in time
println("periodic x: |u(x) - u(x + Lx)| = ", norm(u0 - ux), ",  |u(t = 0) - u(t = Lx/U₀)| = ", norm(u0 - uT))

# ---------------------------------------------------------------- the period must hold one eddy diameter
try
    VirtualBox(y, z, 0.5; periodic = true)
catch e
    println("expected error: ", e.msg)
end
