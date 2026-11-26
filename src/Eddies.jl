"""
    AbstractEddy

Abstract type defining an Eddy object.
"""
abstract type AbstractEddy end

"""
    SemEddy(eddy_num, σ, xᵢ, ϵᵢ)

Immutable description of one synthetic eddy.
- `eddy_num::Int`: identification number
- `σ::SVector{3,Float64}`: eddy length scale in `x, y, z`
- `xᵢ::SVector{3,Float64}`: position of the eddy centre
- `ϵᵢ::SVector{3,Float64}`: eddy intensity (`+1` or `-1`) in `x, y, z`

Eddies are stored contiguously in a `Vector{SemEddy}`; convection replaces the entries
(see [`convect_eddies!`](@ref)) instead of mutating them.
"""
struct SemEddy <: AbstractEddy
    eddy_num::Int
    σ::SVector{3,Float64}
    xᵢ::SVector{3,Float64}
    ϵᵢ::SVector{3,Float64}
end

const _DIRECTION_NAMES = (:x, :y, :z)

"""
    periodic_directions(periodic) -> NTuple{3,Bool}

Normalise the `periodic` keyword of [`VirtualBox`](@ref) to a flag per direction `(x, y, z)`:
- `false`, `nothing` or `()`: no periodic direction (default of `VirtualBox`)
- `true`: periodic in `z`, the default periodic direction
- `:x`, `:y`, `:z`, or a tuple/vector of them: periodic in the listed directions
- a 3-tuple of `Bool`: used as is

# Examples
```julia-repl
julia> periodic_directions(true)
(false, false, true)

julia> periodic_directions((:y, :z))
(false, true, true)
```
"""
periodic_directions(p::Bool) = p ? (false, false, true) : (false, false, false)
periodic_directions(::Nothing) = (false, false, false)
periodic_directions(p::NTuple{3,Bool}) = p
periodic_directions(p::Symbol) = periodic_directions((p,))
function periodic_directions(p)
    flags = (false, false, false)
    for s in p
        i = findfirst(==(Symbol(lowercase(string(s)))), _DIRECTION_NAMES)
        i === nothing && throw(ArgumentError("periodic direction must be :x, :y or :z, got $(repr(s))"))
        flags = Base.setindex(flags, true, i)
    end
    return flags
end

"""
    VirtualBox(Y, Z, σ; shape_fun = tent_fun, periodic = false, rng = Random.default_rng())
    VirtualBox(X, Y, Z, σ; kwargs...)

Virtual volume where the eddies are generated and convected along `x`.

- `X`, `Y`, `Z`: coordinates of the domain; only their extrema are used. When `X` is omitted the
  box spans `[-σx, σx]`, i.e. the inlet plane `x = 0` with one eddy length on each side.
- `σ`: eddy length scale, a number or a 3-vector `[σx, σy, σz]` for anisotropic eddies.
- `shape_fun`: shape function used by the SEM ([`tent_fun`](@ref), [`step_fun`](@ref),
  [`trunc_gauss_fun`](@ref) or a user function of the normalised separation). The DFSEM always
  uses [`DFSEM_fun`](@ref).
- `periodic`: periodic directions, see [`periodic_directions`](@ref). `periodic = true` means
  periodic in `z`.
- `rng`: random number generator used to create and regenerate the eddies; pass e.g.
  `Random.Xoshiro(1234)` for reproducible results.

In a non-periodic direction the box is extended by `σ` on both sides of the domain so that every
point of the domain is fully surrounded by eddies. In a periodic direction the box spans exactly
one period `[first, last)`: eddies are not duplicated, every eddy acts on the domain through its
nearest periodic image (minimum-image convention), which makes the generated velocity field exactly
periodic with that period. The period must be at least `2σ` in that direction.

The number of eddies `N` is chosen to fill the box, `N = V_b / (2 σx σy σz)`; for the default
`X` this is the classical `N = (area of the inlet plane) / (σy σz)`. `N` can be overridden by
setting `Vboxinfo.N` before calling [`initialize_eddies`](@ref).

Fields: `σ, N, T` (current time of the eddy population), `shape_fun, V_b` (box volume),
`X_start, X_end, Y_start, Y_end, Z_start, Z_end, periodic, rng`.
"""
mutable struct VirtualBox{F,R<:AbstractRNG}
    σ::SVector{3,Float64}
    N::Int
    T::Float64
    shape_fun::F
    V_b::Float64
    X_start::Float64
    X_end::Float64
    Y_start::Float64
    Y_end::Float64
    Z_start::Float64
    Z_end::Float64
    periodic::NTuple{3,Bool}
    rng::R
end

function VirtualBox(Y::AbstractVector, Z::AbstractVector, σ; kwargs...)
    return VirtualBox([0.0], Y, Z, σ; kwargs...)
end

function VirtualBox(X::AbstractVector, Y::AbstractVector, Z::AbstractVector, σ::Real; kwargs...)
    return VirtualBox(X, Y, Z, SVector(σ, σ, σ); kwargs...)
end

function VirtualBox(X::AbstractVector, Y::AbstractVector, Z::AbstractVector, σ::AbstractVector;
                    shape_fun = tent_fun, periodic = false, rng::AbstractRNG = Random.default_rng())
    length(σ) == 3 || throw(ArgumentError("σ must be a number or a 3-element vector, got $σ"))
    all(>(0), σ) || throw(ArgumentError("σ must be positive, got $σ"))
    σs = SVector{3,Float64}(σ)
    per = periodic_directions(periodic)

    lo = SVector{3,Float64}(minimum(X), minimum(Y), minimum(Z))
    hi = SVector{3,Float64}(maximum(X), maximum(Y), maximum(Z))
    # non-periodic directions are padded by σ, periodic ones span exactly one period
    start = SVector{3,Float64}(ntuple(i -> per[i] ? lo[i] : lo[i] - σs[i], Val(3)))
    stop = SVector{3,Float64}(ntuple(i -> per[i] ? hi[i] : hi[i] + σs[i], Val(3)))
    L = stop - start
    for i in 1:3
        if per[i] && L[i] < 2σs[i]
            throw(ArgumentError("periodic direction $(_DIRECTION_NAMES[i]): the period $(L[i]) " *
                                "must be at least 2σ = $(2σs[i])"))
        end
    end

    N = round(Int, prod(L) / (2 * prod(σs)))
    V_b = prod(L)
    return VirtualBox(σs, N, 0.0, shape_fun, V_b,
                      start[1], stop[1], start[2], stop[2], start[3], stop[3], per, rng)
end

box_start(Vb::VirtualBox) = SVector(Vb.X_start, Vb.Y_start, Vb.Z_start)
box_lengths(Vb::VirtualBox) = SVector(Vb.X_end - Vb.X_start, Vb.Y_end - Vb.Y_start, Vb.Z_end - Vb.Z_start)
isotropic_sigma(Vb::VirtualBox) = Vb.σ[1] == Vb.σ[2] == Vb.σ[3]

# uniform random position inside the box
function new_rand_position(Vb::VirtualBox)
    return box_start(Vb) + box_lengths(Vb) .* SVector(rand(Vb.rng), rand(Vb.rng), rand(Vb.rng))
end

# random intensity: independent ±1 in each direction
function rand_intensity(rng::AbstractRNG)
    return SVector{3,Float64}(rand(rng, (-1.0, 1.0)), rand(rng, (-1.0, 1.0)), rand(rng, (-1.0, 1.0)))
end

"""
    initialize_eddies(Vboxinfo::VirtualBox) -> Vector{SemEddy}

Create `Vboxinfo.N` eddies with random position inside the virtual box and random intensity.
"""
function initialize_eddies(Vb::VirtualBox)
    return [SemEddy(i, Vb.σ, new_rand_position(Vb), rand_intensity(Vb.rng)) for i in 1:Vb.N]
end

"""
    initialize_eddies(U₀, TI, Vboxinfo::VirtualBox; turbulence_type = :hom_is) -> (Re_stress, Eddies)

Create the eddies and the Reynolds stress tensor of homogeneous isotropic turbulence with
convective velocity `U₀` and turbulence intensity `TI`: `Re_stress = (U₀ TI)² I`.
"""
function initialize_eddies(U₀::Real, TI::Real, Vb::VirtualBox; turbulence_type = :hom_is)
    turbulence_type == :hom_is || error("Turbulence type supported: :hom_is (homogeneous isotropic)")
    u_p = (U₀ * TI)^2
    Re_stress = Matrix(u_p * I, 3, 3)
    return Re_stress, initialize_eddies(Vb)
end

"""
    convect_eddy(dt, Eddy::SemEddy, U₀, Vboxinfo::VirtualBox) -> SemEddy

Convect one eddy by `dt * U₀` in the `x` direction (frozen turbulence hypothesis).
An eddy leaving the box through `x = X_end` re-enters through `x = X_start` keeping the exact
overshoot, so that the streamwise eddy density stays uniform. If `x` is not a periodic
direction the re-entering eddy gets new random `y`, `z` and intensity; if it is periodic the same
eddy simply wraps around.
"""
function convect_eddy(dt::Real, E::SemEddy, U₀::Real, Vb::VirtualBox)
    x = E.xᵢ[1] + dt * U₀
    if Vb.X_start <= x < Vb.X_end
        return SemEddy(E.eddy_num, E.σ, SVector(x, E.xᵢ[2], E.xᵢ[3]), E.ϵᵢ)
    end
    xw = Vb.X_start + mod(x - Vb.X_start, Vb.X_end - Vb.X_start)
    if Vb.periodic[1]
        return SemEddy(E.eddy_num, E.σ, SVector(xw, E.xᵢ[2], E.xᵢ[3]), E.ϵᵢ)
    end
    p = new_rand_position(Vb)
    return SemEddy(E.eddy_num, E.σ, SVector(xw, p[2], p[3]), rand_intensity(Vb.rng))
end

"""
    convect_eddies!(Eddies, dt, U₀, Vboxinfo::VirtualBox)

Convect all the eddies in place by `dt * U₀` in the `x` direction, see [`convect_eddy`](@ref).
"""
function convect_eddies!(Eddies::AbstractVector{SemEddy}, dt::Real, U₀::Real, Vb::VirtualBox)
    for i in eachindex(Eddies)
        Eddies[i] = convect_eddy(dt, Eddies[i], U₀, Vb)
    end
    return Eddies
end

# advance the eddy population to time T (no-op if T is not ahead of the box time)
function convect_to!(Eddies::AbstractVector{SemEddy}, T::Real, U₀::Real, Vb::VirtualBox)
    if T > Vb.T
        convect_eddies!(Eddies, T - Vb.T, U₀, Vb)
        Vb.T = T
    end
    return Eddies
end
