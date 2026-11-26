# Package usage

## Using the SEM
At first, the user defines the extent of the inlet plane where the fluctuations are needed and the
dimension of the eddies (`σ`). A common choice is `σ = 2Δz` or `σ = Δz`, where `Δz` is the mesh
resolution in the `z` direction.

```julia
using SyntheticEddyMethod
σ = 0.1
b = 5.0
a = 0.0
y = collect(a:0.1:b)
z = collect(a:0.1:b)
```
Notice: only the extrema of `y` and `z` are used to create the `VirtualBox`.

Then you create the [`VirtualBox`](@ref) structure that has embedded all the information about the
virtual box where the eddies are generated: it extends `σ` beyond the domain in every direction,
so that the points of the domain are fully surrounded by eddies. The number of eddies is
automatically computed in order to guarantee an homogeneous fill, `N = V_b / (2 σx σy σz)`, which
for the inlet plane is one eddy per `σ²`. You can manually override the value (`Vboxinfo.N`).

```julia
Vboxinfo = VirtualBox(y, z, σ)
N = Vboxinfo.N # you can override it
```

The keyword arguments of `VirtualBox` select the shape function (`shape_fun`), the periodic
directions (`periodic`, see [Periodic boundary conditions](@ref)) and the random number generator
(`rng`); a seeded generator makes the run reproducible:

```julia
using Random
Vboxinfo = VirtualBox(y, z, σ; rng = Xoshiro(1234))
```

Then, the eddies are initialised in the virtual box with random position and intensity. The
Reynolds stress tensor can be specified by the user (as a `3x3` matrix) or automatically computed
just providing the turbulence intensity and the convective velocity.

```julia
Eddies = initialize_eddies(Vboxinfo)

U₀ = 1.0  # convective velocity, x-axis
TI = 0.01 # turbulence intensity
Re_stress, Eddies = initialize_eddies(U₀, TI, Vboxinfo)
```

To evaluate the velocity in many points at once you create a vector of points (any vector of
3-element vectors); [`create_vector_points`](@ref) builds the Cartesian product of coordinates.
```julia
x = 0.0
vector_points = create_vector_points(x, y, z)
```

[`compute_fluct`](@ref) returns the velocity `[U₀ + u', v', w']` in every point at time `t`:
```julia
t = 0.001
u = compute_fluct(vector_points, t, Eddies, U₀, Vboxinfo, Re_stress)
```
The result is a `Vector{SVector{3,Float64}}` (a static 3-vector per point; it behaves like a
normal vector, `u[i][1]` is the `x` component in the `i`-th point). The fluctuations are
"corrected" internally with the Cholesky factor of the Reynolds stress tensor, so that their
second-order statistics match `Re_stress`.

The second argument is the physical time. When `t` is ahead of the current time of the eddy
population (`Vboxinfo.T`) the eddies are first convected by `U₀ (t - Vboxinfo.T)`; calling the
function again with the same `t` returns the same field. A typical time loop is therefore

```julia
dt = 0.001
for i in 1:1000
    t = i * dt
    u = compute_fluct(vector_points, t, Eddies, U₀, Vboxinfo, Re_stress)
    # impose u at the inlet of the solver
end
```

You can also evaluate the velocity in just one point (useful for monitoring how the velocity
varies in time and creating the spectra); the result is then a single `SVector{3,Float64}`.
```julia
single_point = [0.0, 1.0, 2.5]
u_point = compute_fluct(single_point, t, Eddies, U₀, Vboxinfo, Re_stress)
```

Compute the kinetic energy of the fluctuations (the convective velocity is subtracted):
```julia
Ek = compute_Ek(u, U₀)
```

### Multithreading
The loop over the evaluation points is parallelised with `Threads.@threads`. Start Julia with
several threads (`julia -t auto` or `julia -t 8`) to use them, no change in the code is needed.
The evaluation in a single point and the convection of the eddies are serial.

## Using the DFSEM
Following an analogous procedure it is possible to use the divergence-free synthetic eddy method,
selected with the keyword `DFSEM = true`. It creates fluctuations that are divergence-free, useful
for incompressible flows. The virtual box is created in the same way; internally the shape function
is [`DFSEM_fun`](@ref), which has been specifically designed for the DFSEM (the `shape_fun` of the
box is not used). The DFSEM is formulated for spherical eddies, so `σ` must be the same in the
three directions.

```julia
using SyntheticEddyMethod
using LinearAlgebra
using StaticArrays
σ = 0.1
b = 5.0
a = 0.0
y = collect(a:0.1:b)
z = collect(a:0.1:b)

Vboxinfo = VirtualBox(y, z, σ)
t = 0.001
U₀ = 1.0
TI = 0.01 # turbulence intensity

Re_stress, Eddies = initialize_eddies(U₀, TI, Vboxinfo)
```
Now, we are going to evaluate the fluctuation in 6 points useful for approximating the divergence
with central differences: ``[x ± dl, y, z], [x, y ± dl, z], [x, y, z ± dl]``

```julia
p = SVector(0.0, b / 2, b / 2)
dl = 1e-5
ex, ey, ez = SVector(dl, 0.0, 0.0), SVector(0.0, dl, 0.0), SVector(0.0, 0.0, dl)
points = [p + ex, p - ex, p + ey, p - ey, p + ez, p - ez]
u = compute_fluct(points, t, Eddies, U₀, Vboxinfo, Re_stress; DFSEM = true)
```

In order to verify that the divergence-free condition is respected, the divergence is normalised
with the module of the gradient to obtain a non-dimensional quantity:
``\dfrac{\nabla\cdot \vec{u}}{|\nabla \vec{u}|}``
```julia
dudx = (u[1][1] - u[2][1]) / 2dl
dvdy = (u[3][2] - u[4][2]) / 2dl
dwdz = (u[5][3] - u[6][3]) / 2dl
grad_norm = norm([dudx, dvdy, dwdz])
div_val = dudx + dvdy + dwdz

div_val / grad_norm   # of the order of 1e-8
```
Note: if ``|\nabla \vec{u}|`` is too small (no eddy covers the point), it leads to `NaN` values.

The DFSEM reproduces the prescribed Reynolds stress tensor, also with off-diagonal components,
provided every eigenvalue of the tensor is smaller than the turbulent kinetic energy
`k = tr(Re_stress)/2` (Poletto et al. 2013). If it is not the case the offending component is
clipped and a warning is printed once.
