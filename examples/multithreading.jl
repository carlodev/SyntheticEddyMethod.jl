# Thread-parallel evaluation of many points.
#
# The loop over the evaluation points of `compute_fluct` uses `Threads.@threads`. Start Julia with
# several threads to use them, no code change is needed:
#     julia -t auto --project examples/multithreading.jl
# and compare with
#     julia -t 1 --project examples/multithreading.jl
using SyntheticEddyMethod
using Random

println("Julia threads: ", Threads.nthreads())

σ = 0.05
y = collect(0.0:0.05:5.0)
z = collect(0.0:0.05:5.0)
U₀ = 1.0
TI = 0.05
Vb = VirtualBox(y, z, σ; rng = Xoshiro(1))
Re, Eddies = initialize_eddies(U₀, TI, Vb)
plane = create_vector_points(0.0, y, z)
println(length(plane), " points, ", length(Eddies), " eddies")

for DFSEM in (false, true)
    compute_fluct(plane, 0.0, Eddies, U₀, Vb, Re; DFSEM)                      # compilation
    t = minimum(@elapsed(compute_fluct(plane, 0.0, Eddies, U₀, Vb, Re; DFSEM)) for _ in 1:5)
    println(DFSEM ? "DFSEM" : "SEM  ", ": ", round(1000t; digits = 1), " ms per time step")
end
