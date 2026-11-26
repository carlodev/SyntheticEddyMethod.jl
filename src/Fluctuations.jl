# Separation vector between the evaluation point and the eddy centre.
# In periodic directions the minimum-image convention selects the closest periodic image.
@inline function eddy_separation(x::SVector{3,Float64}, xk::SVector{3,Float64},
                                 per::NTuple{3,Bool}, L::SVector{3,Float64})
    d = x - xk
    return SVector{3,Float64}(ntuple(i -> per[i] ? d[i] - L[i] * round(d[i] / L[i]) : d[i], Val(3)))
end

"""
    compute_rk(x, xₖ)

Separation vector `x - xₖ` between a point and the centre of an eddy (no periodic images).
"""
compute_rk(x::AbstractVector, xk::AbstractVector) = SVector{3,Float64}(x) - SVector{3,Float64}(xk)

@inline _inside_support(r::SVector{3,Float64}) = abs(r[1]) <= 1 && abs(r[2]) <= 1 && abs(r[3]) <= 1

### SEM

"""
    compute_uSEM(point, Eddies, Vboxinfo, Re) -> SVector{3,Float64}
    compute_uSEM(points, Eddies, Vboxinfo, Re) -> Vector{SVector{3,Float64}}

Velocity fluctuation of the SEM (Jarrin et al. 2006) at `point` for the current eddy positions:

``u'_i(x) = \\frac{1}{\\sqrt{N}} \\sum_{k=1}^{N} a_{ij}\\, ϵ^k_j\\,
\\sqrt{\\frac{V_b}{σ^k_x σ^k_y σ^k_z}}\\; f\\!\\left(\\frac{x - x^k}{σ^k}\\right)``

where `f` is `Vboxinfo.shape_fun`, `a_ij` the Cholesky factor of the Reynolds stress `Re` at the
point and `ϵ^k` the eddy intensities. Eddies whose support does not contain the point are skipped.
"""
function compute_uSEM(point::AbstractVector{<:Real}, Eddies::AbstractVector{SemEddy},
                      Vb::VirtualBox, Re)
    A = Reynolds_stress_points(point, Re)
    return sem_kernel(SVector{3,Float64}(point), Eddies, Vb, A)
end

function sem_kernel(x::SVector{3,Float64}, Eddies::AbstractVector{SemEddy}, Vb::VirtualBox,
                    A::SMatrix{3,3,Float64})
    per = Vb.periodic
    L = box_lengths(Vb)
    f = Vb.shape_fun
    acc = zero(SVector{3,Float64})
    @inbounds for E in Eddies
        r = eddy_separation(x, E.xᵢ, per, L) ./ E.σ
        _inside_support(r) || continue
        acc += (f(r) / sqrt(E.σ[1] * E.σ[2] * E.σ[3])) * E.ϵᵢ
    end
    return sqrt(Vb.V_b / length(Eddies)) * (A * acc)
end

### DFSEM

"""
    compute_kp(Re::AbstractMatrix)
    compute_kp(eigvals::AbstractVector)

Turbulent kinetic energy `k = ½ tr(Re)` (half the sum of the eigenvalues).
"""
compute_kp(Re::AbstractMatrix) = 0.5 * tr(Re)
compute_kp(eig_val::AbstractVector) = 0.5 * sum(eig_val)

"""
    compute_RL(Re) -> (eigvecs, scales)

Principal-axes decomposition of the Reynolds stress tensor used by the DFSEM:
`eigvecs` has the eigenvectors of `Re` as columns and `scales[i] = sqrt(2 (k - λᵢ))`, where `k` is
the turbulent kinetic energy and `λᵢ` the eigenvalues (Poletto et al. 2013).
If `λᵢ > k` the stress cannot be reproduced by the DFSEM; the scale is clipped to zero and a
warning is issued once.
"""
function compute_RL(Re::AbstractMatrix)
    R = Symmetric(SMatrix{3,3,Float64}(Re))
    eig = eigen(R)
    λ = eig.values
    k = compute_kp(λ)
    s = SVector{3,Float64}(ntuple(i -> _dfsem_scale(k, λ[i]), Val(3)))
    return SMatrix{3,3,Float64}(eig.vectors), s
end

@inline function _dfsem_scale(k::Real, λ::Real)
    d = k - λ
    if d < 0
        @warn "DFSEM cannot reproduce the exact Reynolds stress: the eigenvalue $λ exceeds the " *
              "turbulent kinetic energy $k, its contribution is clipped to zero" maxlog = 1
        return 0.0
    end
    return sqrt(2d)
end

"""
    compute_α(RL, ϵ) -> SVector{3,Float64}

Intensity vector `α` of one DFSEM eddy in the global frame: the random signs `ϵ` are applied to
the principal-axes scales and the result is rotated back with the eigenvectors,
`α = V (ϵ .* s)` where `(V, s) = compute_RL(Re)`.
"""
compute_α(RL::Tuple, ϵ::AbstractVector) = RL[1] * (SVector{3,Float64}(ϵ) .* RL[2])

"""
    compute_uDFSEM(point, Eddies, Vboxinfo, Re) -> SVector{3,Float64}
    compute_uDFSEM(points, Eddies, Vboxinfo, Re) -> Vector{SVector{3,Float64}}

Velocity fluctuation of the DFSEM (Poletto et al. 2013) at `point` for the current eddy positions:

``u'_i(x) = \\sqrt{\\frac{V_b}{π N}} \\sum_{k=1}^{N} \\frac{1}{\\sqrt{σ_k^3}}\\,
\\frac{q(|r^k|)}{|r^k|^3}\\, (r^k × α^k)_i, \\qquad r^k = \\frac{x - x^k}{σ_k}``

with `q` the [`DFSEM_fun`](@ref) shape function and `α^k` the eddy intensity obtained from the
principal axes of the Reynolds stress tensor at the point (see [`compute_RL`](@ref) and
[`compute_α`](@ref)). Each eddy contribution is the curl of a vector potential, so the field is
divergence-free. The normalisation `√(V_b/(π σ³))` makes the generated second-order statistics
equal to `Re` for `q(r) = r sin²(π r)`.

The DFSEM is formulated for spherical eddies: `Vboxinfo.σ` must be isotropic.
"""
function compute_uDFSEM(point::AbstractVector{<:Real}, Eddies::AbstractVector{SemEddy},
                        Vb::VirtualBox, Re)
    check_dfsem_box(Vb)
    RL = compute_RL(Reynolds_stress_point(point, Re))
    return dfsem_kernel(SVector{3,Float64}(point), Eddies, Vb, RL)
end

function check_dfsem_box(Vb::VirtualBox)
    isotropic_sigma(Vb) || throw(ArgumentError("The DFSEM requires spherical eddies: σ must be " *
                                               "the same in x, y and z, got $(Vb.σ)"))
    return nothing
end

function dfsem_kernel(x::SVector{3,Float64}, Eddies::AbstractVector{SemEddy}, Vb::VirtualBox,
                      RL::Tuple{SMatrix{3,3,Float64},SVector{3,Float64}})
    per = Vb.periodic
    L = box_lengths(Vb)
    V, s = RL
    acc = zero(SVector{3,Float64})
    @inbounds for E in Eddies
        σ = E.σ[1]
        r = eddy_separation(x, E.xᵢ, per, L) / σ
        _inside_support(r) || continue
        rn2 = dot(r, r)
        (0 < rn2 <= 1) || continue
        rn = sqrt(rn2)
        α = V * (E.ϵᵢ .* s)
        acc += (DFSEM_fun(rn) / (rn2 * rn * sqrt(σ^3))) * cross(r, α)
    end
    return sqrt(Vb.V_b / (pi * length(Eddies))) * acc
end

### Evaluation at many points (thread-parallel)

function compute_uSEM(points::AbstractVector{<:AbstractVector{<:Real}},
                      Eddies::AbstractVector{SemEddy}, Vb::VirtualBox, Re)
    out = Vector{SVector{3,Float64}}(undef, length(points))
    Threads.@threads for i in eachindex(points, out)
        p = points[i]
        out[i] = sem_kernel(SVector{3,Float64}(p), Eddies, Vb, Reynolds_stress_points(p, Re))
    end
    return out
end

function compute_uDFSEM(points::AbstractVector{<:AbstractVector{<:Real}},
                        Eddies::AbstractVector{SemEddy}, Vb::VirtualBox, Re)
    check_dfsem_box(Vb)
    out = Vector{SVector{3,Float64}}(undef, length(points))
    Threads.@threads for i in eachindex(points, out)
        p = points[i]
        out[i] = dfsem_kernel(SVector{3,Float64}(p), Eddies, Vb, compute_RL(Reynolds_stress_point(p, Re)))
    end
    return out
end

"""
    compute_fluct(point, T, Eddies, U₀, Vboxinfo, Re; DFSEM = false) -> SVector{3,Float64}
    compute_fluct(points, T, Eddies, U₀, Vboxinfo, Re; DFSEM = false) -> Vector{SVector{3,Float64}}

Velocity `U₀ ê_x + u'` at time `T` in one point `[x, y, z]` or in a vector of points.

If `T` is ahead of the current time of the eddy population (`Vboxinfo.T`) the eddies are first
convected by `U₀ (T - Vboxinfo.T)` (see [`convect_eddies!`](@ref)); calling the function again with
the same `T` therefore returns the field at the same instant. `Re` is a constant 3×3 Reynolds stress
tensor or a [`Reynolds_stress_interpolator`](@ref). With `DFSEM = true` the divergence-free
formulation ([`compute_uDFSEM`](@ref)) is used instead of the SEM ([`compute_uSEM`](@ref)).

The evaluation over many points is parallelised with `Threads.@threads`: start Julia with
`julia -t auto` (or `-t N`) to use several threads.
"""
function compute_fluct(point::AbstractVector{<:Real}, T::Real, Eddies::AbstractVector{SemEddy},
                       U₀::Real, Vb::VirtualBox, Re; DFSEM = false)
    convect_to!(Eddies, T, U₀, Vb)
    u = DFSEM ? compute_uDFSEM(point, Eddies, Vb, Re) : compute_uSEM(point, Eddies, Vb, Re)
    return u + SVector(Float64(U₀), 0.0, 0.0)
end

function compute_fluct(points::AbstractVector{<:AbstractVector{<:Real}}, T::Real,
                       Eddies::AbstractVector{SemEddy}, U₀::Real, Vb::VirtualBox, Re; DFSEM = false)
    convect_to!(Eddies, T, U₀, Vb)
    u = DFSEM ? compute_uDFSEM(points, Eddies, Vb, Re) : compute_uSEM(points, Eddies, Vb, Re)
    Umean = SVector(Float64(U₀), 0.0, 0.0)
    for i in eachindex(u)
        u[i] += Umean
    end
    return u
end
