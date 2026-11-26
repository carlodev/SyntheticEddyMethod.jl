# Exploring the package

### Visualize the centre of the eddies
Notice that the default value of the number of eddies is overwritten to reduce the total number in order to make the visualization clearer

```julia
using SyntheticEddyMethod
using Plots
σ = 0.1
b = 5.0
a = 0.0
x = collect(-0.1:0.1:0.1)
y = collect(a:0.1:b)
z = collect(a:0.1:b)

Vboxinfo = VirtualBox(x, y, z, σ)
Vboxinfo.N = 100
dt = 0.01

U₀ = 1.0 # convective velocity
TI = 0.2 # turbulence intensity
Re, Eddies = initialize_eddies(U₀, TI, Vboxinfo)

xe = [E.xᵢ[1] for E in Eddies]
ye = [E.xᵢ[2] for E in Eddies]
ze = [E.xᵢ[3] for E in Eddies]
Plots.scatter(xe, ye, ze; legend = false, ms = 2, color = :black, xlabel = "x", ylabel = "y", zlabel = "z")
```

### Visualize isosurface velocity

```julia
using PlotlyJS

dt = 0.01
X, Y, Z = mgrid(x, y, z)
vector_points = create_vector_points(x, y, z)
Vboxinfo = VirtualBox(x, y, z, σ)
Re, Eddies = initialize_eddies(U₀, TI, Vboxinfo)

# fluctuations (without the convective velocity) in every point, one row per point
value = compute_uSEM(vector_points, Eddies, Vboxinfo, Re)
A = stack(value; dims = 1)

iso_surfaces = isosurface(
    x = X[:],
    y = Y[:],
    z = Z[:],
    value = A[:, 1],
    isomin = 0.1,
    isomax = 1,
    surface_count = 3,
    opacity = 0.5,
    caps = attr(x_show = false, y_show = false)
)

layout = Layout(yaxis = attr(scaleanchor = "x", scaleratio = 1), zaxis = attr(scaleanchor = "x", scaleratio = 1))
io = PlotlyJS.plot(iso_surfaces, Layout(yaxis = attr(scaleanchor = "x", scaleratio = 1)))
```

### Visualize the Divergence Free Plane
```julia
using SyntheticEddyMethod
using Statistics
using LinearAlgebra
using StaticArrays
using Plots
σ = 0.05
b = 1.0
a = 0.0
y = collect(a:0.1:b)
z = collect(a:0.1:b)

Vboxinfo = VirtualBox(y, z, σ)

dt = 0.01
U₀ = 1.0 # convective velocity
TI = 0.1 # turbulence intensity
Re, Eddies = initialize_eddies(U₀, TI, Vboxinfo)

# points (0, yp, zp) of the plane and the 6 points around each of them used for the
# central differences (x ± dl, y ± dl, z ± dl)
plane = create_vector_points(0.0, y, z)
dl = 1e-5
ex, ey, ez = SVector(dl, 0.0, 0.0), SVector(0.0, dl, 0.0), SVector(0.0, 0.0, dl)
D = SVector{3,Float64}[]
for p in plane
    append!(D, (p + ex, p - ex, p + ey, p - ey, p + ez, p - ez))
end

r = compute_fluct(D, dt, Eddies, U₀, Vboxinfo, Re; DFSEM = true)

gD = Float64[]
for i in 1:6:length(D)
    dudx = (r[i][1] - r[i + 1][1]) / 2dl
    dvdy = (r[i + 2][2] - r[i + 3][2]) / 2dl
    dwdz = (r[i + 4][3] - r[i + 5][3]) / 2dl
    div_norm = (dudx + dvdy + dwdz) / norm([dudx, dvdy, dwdz])
    push!(gD, isnan(div_norm) ? 1e-7 : div_norm)   # NaN where no eddy covers the point
end

gD_mat = reshape(gD, (length(z), length(y)))

using LaTeXStrings
tv = -7:-1
tl = [L"10^{%$i}" for i in tv]

p1 = contourf(y, z, log10.(abs.(gD_mat)), fill = true, color = :turbo, aspect_ratio = :equal, levels = 8)
plot!(xlabel = "y", ylabel = "z")
```
