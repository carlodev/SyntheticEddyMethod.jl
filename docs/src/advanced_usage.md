# Advanced usage
In this page are provided some examples on how the user can customize the eddy generation.
Complete runnable scripts are available in the `examples` folder of the repository.

Defining the Virtual Box in `y` and `z` directions.
```julia
using SyntheticEddyMethod

σ = 0.1
b = 2.0
a = 0.0

y = collect(a:0.1:b)
z = collect(a:0.1:b)
```

It is possible also to specify the `x` direction dimensions, a different shape function and
different `σ` in the three directions (anisotropic eddies, SEM only: the DFSEM needs spherical
eddies). The shape functions are coded in the `Shapefunctions.jl` file; any function of the
normalised separation `(x - xₖ) ./ σ` returning a `Float64` can be used.

```julia
x = collect(-1:0.1:1)
σx = 0.1
σy = 0.05
σz = 0.07
σ = [σx, σy, σz]
Vboxinfo = VirtualBox(x, y, z, σ; shape_fun = step_fun)
N = Vboxinfo.N
Eddies = initialize_eddies(Vboxinfo)
```

### Reproducible results
The eddies are created and regenerated with the random number generator stored in the
`VirtualBox` (`Random.default_rng()` by default). Passing a seeded generator makes the whole
simulation reproducible:
```julia
using Random
Vboxinfo = VirtualBox(y, z, 0.1; rng = Xoshiro(1234))
```

### Define custom Reynolds Stress Tensor

The user can also use a custom Reynolds stress just by writing a symmetric positive-definite
`3x3` matrix. Off-diagonal components (shear stresses) are reproduced both by the SEM and by the
DFSEM.
```julia
Re = [1.87e-5 -8.6e-8 -8.2e-7; -8.6e-8 5.27e-8 6.8e-8; -8.2e-7 6.8e-8 2.64e-6]
```

### Import the Reynolds Stress Tensor from file
Or use a database where the Reynolds Stress is defined pointwise, as a function of `y`, `z` or
both. The file is an `.xlsx` sheet with the columns `UU, VV, WW, UV, UW, VW` and the coordinate
columns (`Y`, `Z`):
```julia
reynolds_stress_file = joinpath(@__DIR__, "..", "..", "test", "Data", "Re_ch.xlsx")
Re_from_file = get_reynolds_stress_from_file(reynolds_stress_file; dims = (:Z, :Y))
```

A curious user notices that in this last case the Reynolds Stress is not a matrix, but it is an
interpolator object ([`Reynolds_stress_interpolator`](@ref)): the tensor is interpolated linearly
at the `(y, z)` location of every point where the fluctuations are computed (outside the tabulated
range the value on the boundary is used). It can be used with the SEM and with the DFSEM.

```julia
y = collect(0.2:0.1:1.8)
z = collect(0.2:0.1:6.0)
Vboxinfo = VirtualBox(y, z, 0.1)
Eddies = initialize_eddies(Vboxinfo)
t = 0.01
U₀ = 1.0
point = [0.0, 1.0, 2.5]
compute_fluct(point, t, Eddies, U₀, Vboxinfo, Re_from_file)
compute_fluct(point, t, Eddies, U₀, Vboxinfo, Re_from_file; DFSEM = true)
Reynolds_stress_point(point, Re_from_file)   # the interpolated tensor in that point
```

### Convecting the eddies explicitly
`compute_fluct` convects the eddies when it is called with a time ahead of `Vboxinfo.T`. The
population can also be advanced by hand, e.g. to look at the eddy positions:
```julia
convect_eddies!(Eddies, 0.01, U₀, Vboxinfo)   # move every eddy by U₀ dt along x
Eddies[1].xᵢ                                  # position of the first eddy
```
An eddy leaving the box through the downstream face re-enters through the upstream face with new
random `y`, `z` and intensity, which keeps the eddy density uniform along `x`.

# Analyze the signal
A simple case is used.
```julia
using SyntheticEddyMethod
using Statistics

σ = 0.1 # eddy dimensions, the same in all the directions
b = 5.0
a = 0.0

# Defining the Virtual Box domain
y = collect(a:0.1:b)
z = collect(a:0.1:b)

Vboxinfo = VirtualBox(y, z, σ)
N = Vboxinfo.N
dt = 0.01

U₀ = 1.0  # convective velocity
TI = 0.01 # turbulence intensity

Re_stress, Eddies = initialize_eddies(U₀, TI, Vboxinfo)

# Computing the velocity in the middle of the VirtualBox domain
point = [0.0, b / 2, b / 2]

# Defining how many time intervals
Nt = 1000
U = zeros(Nt, 3)

time_vec = collect(0:dt:dt * (Nt - 1))
for i in 1:Nt
    U[i, :] = compute_fluct(point, time_vec[i], Eddies, U₀, Vboxinfo, Re_stress)
end

# The standard deviation should approach U₀ TI
# This is what is done during testing
Ustd_1 = Statistics.std(U[:, 1])
Ustd_2 = Statistics.std(U[:, 2])
Ustd_3 = Statistics.std(U[:, 3])
mean([Ustd_1, Ustd_2, Ustd_3])
```
## Spectral Analysis
```julia
using SyntheticEddyMethod
using DataFrames, XLSX, Plots
# Turbulence intensity to test
TI_vec = 0.01:0.01:0.05

k = 0.1:1000
E = (k) .^ (-5 / 3) * 0.01 # multiplied by 100 for shifting the curve in the top part

N_restart = 20
Nt = 2000
dt = 0.001
time_vec = collect(0:dt:dt * (Nt - 1))

for TI in TI_vec

    PSD = 0.0
    freqs = 0.0

    for i in 1:N_restart
        Vboxinfo = VirtualBox(y, z, σ)
        Re_stress, Eddies = initialize_eddies(U₀, TI, Vboxinfo)
        q = [compute_fluct(point, time_vec[j], Eddies, U₀, Vboxinfo, Re_stress) for j in 1:Nt]
        println(i)

        Ek = compute_Ek(q, U₀)
        PSD_tmp, freqs = fft_from_signal(Ek, dt)
        PSD = PSD .+ PSD_tmp ./ N_restart
    end

    PSD_data = DataFrame([PSD, freqs], [:PSD, :freqs])
    XLSX.writetable("test/psd_results_$TI.xlsx", "$TI" => PSD_data)
end

# Random Signal
N_rand = 1000
PSD_rand_tot = 0.0
freqs_rand = 0.0
for i in 1:N_rand
    rand_signal = randn(3000) .* (TI)
    PSD_rand, freqs_rand = fft_from_signal(3 / 2 .* rand_signal .^ 2, dt)
    PSD_rand_tot = PSD_rand_tot .+ 1 / N_rand .* PSD_rand
end

PSD_data = DataFrame[]

for i in eachindex(TI_vec)
    TI = TI_vec[i]
    filename = "test/psd_results_$TI.xlsx"
    df_tmp = DataFrame(XLSX.readtable(filename, "$TI"))
    push!(PSD_data, df_tmp)
end

Plots.plot(xaxis = :log, yaxis = :log, xlim = [0.5, 1e3], ylims = [1e-10, 1], xlabel = "k", ylabel = "E(k)", legend = :bottomleft, xticks = [1, 10, 100, 1000])
for i in eachindex(TI_vec)
    TI = TI_vec[i]
    Plots.plot!(PSD_data[i].freqs, PSD_data[i].PSD, label = "SEM - TI = $TI")
end

plot!(freqs_rand, PSD_rand_tot, label = "RAND")
plot!(k, E, linestyle = :dash, label = "E(k)∝k^-5/3")
```
