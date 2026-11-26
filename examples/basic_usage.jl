# Basic usage: velocity signal in one point, its spectrum and the field on the whole inlet plane.
# Run with:  julia --project examples/basic_usage.jl
using SyntheticEddyMethod
using Random, Statistics, LinearAlgebra

σ = 0.1                      # eddy length scale (a common choice is one or two mesh cells)
y = collect(0.0:0.1:5.0)     # extent of the inlet plane
z = collect(0.0:0.1:5.0)
U₀ = 1.0                     # convective (mean) velocity along x
TI = 0.05                    # turbulence intensity
dt = 0.01

# The random number generator is optional; a seeded one makes the run reproducible.
Vboxinfo = VirtualBox(y, z, σ; rng = Xoshiro(1))
Re_stress, Eddies = initialize_eddies(U₀, TI, Vboxinfo)
println(Vboxinfo)

# --- time series in one point
point = [0.0, 2.5, 2.5]
Nt = 5000
U = zeros(Nt, 3)
for i in 1:Nt
    U[i, :] = compute_fluct(point, (i - 1) * dt, Eddies, U₀, Vboxinfo, Re_stress)
end
println("mean velocity     = ", round.(vec(mean(U; dims = 1)); digits = 4))
println("std of the signal = ", round.(vec(std(U; dims = 1)); digits = 4), "   (target U₀ TI = $(U₀ * TI))")

# --- spectrum of the fluctuating kinetic energy
Ek = compute_Ek([U[i, :] for i in 1:Nt], U₀)
psd, freqs = fft_from_signal(Ek, dt)
println("spectrum: ", length(freqs), " frequencies between ", freqs[1], " and ", freqs[end])

# --- whole inlet plane at one instant (thread-parallel when Julia is started with -t)
plane = create_vector_points(0.0, y, z)
u_plane = compute_fluct(plane, Nt * dt, Eddies, U₀, Vboxinfo, Re_stress)
println("plane: ", length(u_plane), " points, max |u'| = ",
        round(maximum(norm(u - [U₀, 0.0, 0.0]) for u in u_plane); digits = 4))

# --- the same with the divergence-free formulation
u_plane_df = compute_fluct(plane, Nt * dt, Eddies, U₀, Vboxinfo, Re_stress; DFSEM = true)
println("DFSEM plane: max |u'| = ",
        round(maximum(norm(u - [U₀, 0.0, 0.0]) for u in u_plane_df); digits = 4))
