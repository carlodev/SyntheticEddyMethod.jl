
# Synthetic Eddy Method 
<img src="https://github.com/carlodev/SyntheticEddyMethod.jl/blob/master/paper/images/logo/logo.png" width="100" title="SEM logo">

**Documentation**

[![](https://img.shields.io/badge/docs-stable-blue.svg)](https://carlodev.github.io/SyntheticEddyMethod.jl/)
[![](https://img.shields.io/badge/docs-dev-blue.svg)](https://carlodev.github.io/SyntheticEddyMethod.jl/)
[![Build Status](https://github.com/carlodev/SyntheticEddyMethod.jl/actions/workflows/CI.yml/badge.svg?branch=master)](https://github.com/carlodev/SyntheticEddyMethod.jl/actions/workflows/CI.yml?query=branch%3Amaster) 
[![Coverage](https://codecov.io/gh/carlodev/SyntheticEddyMethod.jl/branch/master/graph/badge.svg)](https://codecov.io/gh/carlodev/SyntheticEddyMethod.jl)

**Citation**

[![DOI](https://joss.theoj.org/papers/10.21105/joss.05565/status.svg)](https://doi.org/10.21105/joss.05565)



## Introduction

The Synthetic Eddy Method (SEM) is a numerical simulation technique used to model turbulent fluid flow in engineering and scientific applications. It involves synthesizing small-scale turbulent structures, or eddies, within a computational domain to represent the effects of larger-scale turbulent flows. This is accomplished by applying perturbations to the flow field, which induce a cascade of energy from larger to smaller eddies until the energy is dissipated through viscous effects. The result is a simulation that captures the important features of turbulent flows while remaining computationally efficient. SEM has been successfully applied to a range of problems, including airfoil and wing design, turbulent combustion, and oceanography. Its ability to accurately capture the physics of turbulent flows makes it a valuable tool for researchers and engineers seeking to improve the efficiency and performance of fluid systems.

The method has been originally developed by Jarrin (10.1016/j.ijheatfluidflow.2006.02.006).

The Divergence-Free Synthetic Eddy Method (DFSEM) is an evolution of the Synthetic Eddy Method (SEM) used for simulating turbulent flows in fluid dynamics. While the SEM uses stochastic generation of eddies to represent the small scales of turbulence, the DFSEM adds the constraint of ensuring that the synthetic eddies produce a divergence-free flow field. In incompressible flows, as the case of turbulent flows, this constraint ensures that the overall flow remains physically consistent and leads to better accuracy and stability in the simulations.

The method has been originally developed by Poletto at al. (10.1007/s10494-013-9488-2).

## Installation
The package is registered, so you can install it as:
```julia
using Pkg
Pkg.add("SyntheticEddyMethod")
```


You can use the most recent release installing it as:
```julia
using Pkg
Pkg.add(url="https://github.com/carlodev/SyntheticEddyMethod.jl")
```

## How to use
At first, the user defines the extent of the inlet plane where the fluctuations are needed as well as the dimension of the eddies (`σ`). A common choice is `σ = 2Δz` or `σ = Δz`, where `Δz` is the mesh resolution in the `z` direction.

```julia
using SyntheticEddyMethod

σ = 0.1
b = 5.0
a = 0.0

y = collect(a:0.1:b)
z = collect(a:0.1:b)
```

Then you create the `VirtualBox` structure that has embedded all the information about the virtual box where the eddies are generated (the box extends `σ` beyond the domain in every direction).
The number of eddies is automatically computed in order to guarantee an homogeneous fill. You can manually override the value (`Vboxinfo.N`). A seeded random number generator (`rng` keyword) makes the run reproducible.

```julia
Vboxinfo = VirtualBox(y, z, σ)
N = Vboxinfo.N # you can override it
```

Then, the eddies are initialized in the virtual box with random position and intensity, together with the Reynolds stress tensor. Here homogeneous and isotropic turbulence is considered and the terms are internally computed from the turbulence intensity (`TI`); any symmetric positive-definite `3x3` matrix, or a tensor interpolated from a file, can be used instead.

```julia
U₀ = 1.0  # convective velocity
TI = 0.01 # turbulence intensity

Re_stress, Eddies = initialize_eddies(U₀, TI, Vboxinfo)
```

The velocity is evaluated at a physical time `t` in a vector of points (here every point of the inlet plane) or in a single point (useful for monitoring how the velocity varies in time and creating the spectra). When `t` is ahead of the current time of the eddies they are first convected by `U₀ (t - Vboxinfo.T)`.

```julia
vector_points = create_vector_points(0.0, y, z)
eval_point = [0.0, 1.0, 2.5]

t = 0.001
u = compute_fluct(vector_points, t, Eddies, U₀, Vboxinfo, Re_stress)  # Vector{SVector{3,Float64}}
u = compute_fluct(eval_point, t, Eddies, U₀, Vboxinfo, Re_stress)     # SVector{3,Float64}
```
The result is the velocity `[U₀ + u', v', w']`. The fluctuations are 'corrected' internally with the Cholesky factor of the Reynolds stress tensor so that their second-order statistics match `Re_stress`. The divergence-free formulation is selected with the keyword `DFSEM = true`.

### Periodic boundary conditions
For a domain that is periodic in some direction (typically the spanwise direction `z`), declare it in the `VirtualBox`: the box then spans exactly one period in that direction and every eddy acts through its nearest periodic image, so that the generated field is exactly periodic, `u(z + Lz) == u(z)`.

```julia
Vboxinfo = VirtualBox(y, z, σ; periodic = true)        # periodic in z (default direction)
Vboxinfo = VirtualBox(y, z, σ; periodic = (:y, :z))    # periodic in y and z
```
See the *Periodic boundary conditions* page of the documentation and `examples/periodic_boundary.jl`.

### Performance and multithreading
The evaluation kernels are allocation-free and only visit the eddies whose support contains the point; the loop over many points is parallelised with `Threads.@threads`, so start Julia with `julia -t auto` to use all the cores (no code change needed). Reference timings on a 16-thread laptop, Julia 1.12, box `5 x 5`, `σ = 0.1` (2704 eddies):

| Case | v0.4.4 | v0.5.0, 1 thread | v0.5.0, 16 threads |
|:--|--:|--:|--:|
| 1 point, 500 time steps, SEM | 269 ms | 19 ms | 17 ms |
| 1 point, 500 time steps, DFSEM | 320 ms | 22 ms | 19 ms |
| plane of 2601 points, 1 time step, SEM | 1046 ms (3.3 GB allocated) | 19 ms (0.1 MB) | 2.1 ms |
| plane of 2601 points, 1 time step, DFSEM | 1358 ms (4.2 GB allocated) | 24 ms (0.1 MB) | 3.0 ms |
| plane of 1003 points, interpolated Reynolds stress | 195 ms | 2.8 ms | 0.6 ms |

## Examples
Runnable scripts are in the `examples` folder: basic usage, periodic boundary conditions, anisotropic Reynolds stress with the DFSEM and multithreading.

This is an example of the spectra created using SyntheticEddyMethod with a tent function for different turbulence intensity. The spectra refers to the fluctuation in time in one specific point
<img src="https://github.com/carlodev/SyntheticEddyMethod.jl/blob/master/paper/images/docs/Spectra.png" width="450" title="Spectra">


It is reported the normalized divergence in a plane using the DFSEM.
<img src="https://github.com/carlodev/SyntheticEddyMethod.jl/blob/master/paper/images/docs/Div_free_plane.png" width="450" title="Divergence Free">

## Package Features
- Create velocity fluctuations for inlet boundary conditions
- Create fluctuations that respect the divergence-free condition (DFSEM)
- Create coherent eddies in a 3D domain
- Periodic boundary conditions in any direction
- It can simulate anisotropic effects by allowing the eddies to have different dimensions along different directions (SEM)
- Define a custom Reynolds Stress Tensor, with shear components, reproduced by both the SEM and the DFSEM
- Import a custom Reynolds Stress Tensor from file
- Thread-parallel evaluation, reproducible runs

See `CHANGELOG.md` for the changes between versions.

## Acknowledgement
- Nomenclature: 10.1016/j.ijheatfluidflow.2006.02.006
- Shape function definition and Reynolds stress tensor sheet https://github.com/blackcata/SEM.git and the related paper 10.1016/j.ijheatmasstransfer.2019.02.061
- For detailed description of the procedure https://nheri-simcenter.github.io/WE-UQ-Documentation/common/technical_manual/desktop/WEUQ/TinF.html 
- DFSEM: 10.1007/s10494-013-9488-2

## Contributing
It is a collaborative project open to contributions. You can:
- Open a new issue
- Contact the project administator
- Open a PR with the contribution
