using SyntheticEddyMethod
using Test
using Random
using LinearAlgebra
using Statistics
using StaticArrays

include("testutils.jl")

@testset "SyntheticEddyMethod" begin
    include("test_shapefunctions.jl")
    include("test_virtualbox.jl")
    include("test_eddies.jl")
    include("test_reynoldsstress.jl")
    include("test_fluctuations.jl")
    include("test_periodic.jl")
    include("test_utilities.jl")
end
