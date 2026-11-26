"""
    SyntheticEddyMethod

Synthetic Eddy Method (SEM, Jarrin et al. 2006) and Divergence-Free Synthetic Eddy Method
(DFSEM, Poletto et al. 2013) for the generation of turbulent inlet conditions.

The typical workflow is:

1. build a [`VirtualBox`](@ref) describing where the eddies live (optionally periodic);
2. create the eddies with [`initialize_eddies`](@ref);
3. evaluate the velocity at one or many points with [`compute_fluct`](@ref).
"""
module SyntheticEddyMethod

using LinearAlgebra
using Random
using StaticArrays
using FFTW
using Interpolations
using XLSX
using Tables

export tent_fun, step_fun, trunc_gauss_fun, DFSEM_fun, fσ
include("Shapefunctions.jl")

export cholesky_decomposition
include("Decomposition.jl")

export Reynolds_stress_interpolator, Reynolds_stress_tensor, get_reynolds_stress_from_file,
       Reynolds_stress_point, Reynolds_stress_points
include("ReynoldsStress.jl")

export AbstractEddy, SemEddy, VirtualBox, periodic_directions,
       initialize_eddies, convect_eddy, convect_eddies!
include("Eddies.jl")

export compute_fluct, compute_uSEM, compute_uDFSEM,
       compute_rk, compute_RL, compute_α, compute_kp
include("Fluctuations.jl")

export create_vector_points, compute_Ek, fft_from_signal
include("Utilities.jl")

include("CustomPrint.jl")

end
