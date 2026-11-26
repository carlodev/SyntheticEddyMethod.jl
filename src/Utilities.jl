# Spectral tools and small helpers

"""
    fft_from_signal(q, dt) -> (PSD, freqs)

Power spectral density of the signal `q` sampled with time step `dt`.
Only the positive frequencies are returned.

# Examples
```julia-repl
julia> psd, freq = fft_from_signal(rand(1000), 0.1);

julia> length(psd) == length(freq) == 499
true
```
"""
function fft_from_signal(q::AbstractVector{<:Real}, dt::Real)
    nt = length(q)
    fhat = fft(q)
    PSD = real(fftshift(fhat .* conj(fhat) ./ nt))
    freqs = fftshift(fftfreq(nt, 1 / dt))
    idx = findall(>(0), freqs)
    return PSD[idx], freqs[idx]
end

"""
    create_vector_points(x, y, z) -> Vector{SVector{3,Float64}}

Cartesian product of the coordinates `x`, `y`, `z` (each a number or an iterable) as a vector of
points, ordered with `z` varying fastest.

# Examples
```julia-repl
julia> create_vector_points(1.0, [2.0, 3.0], [1.5, 3.5])
4-element Vector{SVector{3, Float64}}:
 [1.0, 2.0, 1.5]
 [1.0, 2.0, 3.5]
 [1.0, 3.0, 1.5]
 [1.0, 3.0, 3.5]
```
"""
function create_vector_points(x, y, z)
    return [SVector{3,Float64}(xi, yj, zk) for xi in x for yj in y for zk in z]
end

"""
    compute_Ek(U, U₀)

Instantaneous kinetic energy of the fluctuation, `½ |u'|²`, where the convective velocity `U₀`
is subtracted from the `x` component. `U` is one velocity vector or a vector of velocity vectors.

# Examples
```julia-repl
julia> compute_Ek([1.2, 0.1, 0.3], 1.0)
0.06999999999999999
```
"""
function compute_Ek(U::AbstractVector{<:Real}, U₀::Real)
    return 0.5 * ((U[1] - U₀)^2 + U[2]^2 + U[3]^2)
end

compute_Ek(U::AbstractVector{<:AbstractVector}, U₀::Real) = map(u -> compute_Ek(u, U₀), U)
