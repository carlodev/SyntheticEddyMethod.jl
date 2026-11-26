# Periodic boundary conditions

Many LES set-ups are periodic in the spanwise direction (channels, boundary layers, blade
cascades, ...). The inlet fluctuations must then be periodic too, otherwise the solver sees a
jump between the two sides of the periodic boundary. Periodicity is a property of the
[`VirtualBox`](@ref); nothing else changes in the workflow.

## Usage

```julia
using SyntheticEddyMethod
σ = 0.1
y = collect(0.0:0.1:2.0)
z = collect(0.0:0.1:2.0)          # period in z: Lz = z[end] - z[1] = 2

Vboxinfo = VirtualBox(y, z, σ; periodic = true)          # periodic in z (the default direction)
Vboxinfo = VirtualBox(y, z, σ; periodic = :y)            # periodic in y
Vboxinfo = VirtualBox(y, z, σ; periodic = (:y, :z))      # periodic in y and z
x = collect(0.0:0.1:1.0)
Vboxinfo = VirtualBox(x, y, z, σ; periodic = :x)         # periodic in the streamwise direction
```

The accepted values of `periodic` are listed in [`periodic_directions`](@ref). The period in a
direction is the extent of the coordinates given to `VirtualBox` in that direction, and it must be
at least `2σ` (one eddy diameter), otherwise an `ArgumentError` is thrown.

```julia
U₀ = 1.0
TI = 0.1
Re_stress, Eddies = initialize_eddies(U₀, TI, Vboxinfo)
plane = create_vector_points(0.0, y, z)
u = compute_fluct(plane, 0.01, Eddies, U₀, Vboxinfo, Re_stress)             # SEM
u = compute_fluct(plane, 0.01, Eddies, U₀, Vboxinfo, Re_stress; DFSEM = true) # divergence-free
```

With `periodic = true` the velocity satisfies `u(x, y, z + Lz) == u(x, y, z)` to machine
precision, for the SEM and the DFSEM alike. A complete script is in
`examples/periodic_boundary.jl`.

## How it is implemented

The SEM builds the fluctuation as a sum over eddies of a compact kernel of the separation
``x - x^k`` between the evaluation point and the eddy centre. Two ingredients make this sum
periodic.

**1. Box extent.** In a non-periodic direction the virtual box is extended by `σ` on both sides of
the domain (as in Jarrin et al. 2006), so that points close to the boundary are surrounded by
eddies. In a periodic direction the box spans exactly one period, ``[z_1, z_1 + L_z)``, without
padding: an eddy placed beyond the boundary would be the copy of an eddy already inside. The
eddies are still distributed uniformly and the number of eddies is
``N = V_b / (2 σ_x σ_y σ_z)`` with the volume of this box.

**2. Minimum-image convention.** In a periodic direction the separation is replaced by the
separation from the closest periodic image of the eddy,

```math
r_z = (z - z^k) - L_z \operatorname{round}\!\left(\frac{z - z^k}{L_z}\right) \in [-L_z/2, L_z/2).
```

This is equivalent to summing over the infinite periodic array of copies of every eddy, because
a kernel of half-width `σ ≤ L_z / 2` can only be reached by one image at a time (this is why the
period must be at least `2σ`). The eddies are therefore not duplicated and the cost is the same as
in the non-periodic case.

Consequences:

- `u(z + Lz) = u(z)` exactly (up to round-off): the minimum-image separation is invariant when the
  point is shifted by a period.
- The prescribed Reynolds stresses are recovered up to and on the periodic boundary: a point on
  the boundary sees the eddies on both sides through their images, there is no "dead zone".
- The DFSEM field stays divergence-free: every image contribution is the curl of a vector
  potential.
- With `periodic = :x` the eddies wrap around the box when convected, instead of being regenerated
  with new random `y`, `z` and intensity. Under the frozen-turbulence hypothesis the field is then
  periodic both in space (period `Lx`) and in time (period `Lx / U₀`), which is convenient to build
  a periodic initial condition.

The convection in `x` for a non-periodic box also uses a wrap-around: an eddy leaving through
`x = X_end` re-enters through `x = X_start` keeping its overshoot, with new random `y`, `z` and
intensity, which keeps the streamwise density of eddies uniform.
