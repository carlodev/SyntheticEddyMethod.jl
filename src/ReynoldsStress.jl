"""
    Reynolds_stress_tensor(ny, nz)

Container for the six independent components of the Reynolds stress tensor sampled on a
`(y, z)` grid. Every field (`UU, VV, WW, UV, UW, VW`) is a `Matrix{Float64}` indexed as `[iy, iz]`.
"""
struct Reynolds_stress_tensor
    UU::Matrix{Float64}
    VV::Matrix{Float64}
    WW::Matrix{Float64}
    UV::Matrix{Float64}
    UW::Matrix{Float64}
    VW::Matrix{Float64}
end

Reynolds_stress_tensor(a::Int, b::Int) = Reynolds_stress_tensor(ntuple(_ -> zeros(a, b), 6)...)

const _RE_COMPONENTS = (:UU, :VV, :WW, :UV, :UW, :VW)

"""
    Reynolds_stress_interpolator

Piecewise-linear interpolator of the Reynolds stress tensor as a function of `y`, `z` or both
(`dims` is `(:Y,)`, `(:Z,)` or `(:Z, :Y)`). It is built by [`get_reynolds_stress_from_file`](@ref)
and evaluated with [`Reynolds_stress_point`](@ref). Outside the tabulated range the value at the
closest boundary is used.
"""
struct Reynolds_stress_interpolator{I,N}
    UU::I
    VV::I
    WW::I
    UV::I
    UW::I
    VW::I
    dims::NTuple{N,Symbol}
end

_normalize_dims(d::Symbol) = _normalize_dims((d,))
function _normalize_dims(d)
    dims = Tuple(Symbol(uppercase(string(s))) for s in d)
    all(s -> s in (:Y, :Z), dims) || throw(ArgumentError("dims must contain only :Y and :Z, got $dims"))
    (1 <= length(dims) <= 2 && allunique(dims)) ||
        throw(ArgumentError("dims must be (:Y,), (:Z,) or (:Z, :Y), got $dims"))
    return dims
end

_itp(yy, zz, M, ::Val{2}, dims) = linear_interpolation((yy, zz), M; extrapolation_bc = Flat())
function _itp(yy, zz, M, ::Val{1}, dims)
    return dims[1] == :Y ? linear_interpolation(yy, M[:, 1]; extrapolation_bc = Flat()) :
                           linear_interpolation(zz, M[1, :]; extrapolation_bc = Flat())
end

function Reynolds_stress_interpolator(yy::AbstractVector, zz::AbstractVector,
                                      S::Reynolds_stress_tensor, dims)
    dims = _normalize_dims(dims)
    yy = collect(Float64, yy)
    zz = collect(Float64, zz)
    issorted(yy) && issorted(zz) || throw(ArgumentError("coordinates must be sorted in increasing order"))
    build(M) = _itp(yy, zz, M, Val(length(dims)), dims)
    return Reynolds_stress_interpolator(build(S.UU), build(S.VV), build(S.WW),
                                        build(S.UV), build(S.UW), build(S.VW), dims)
end

"""
    get_reynolds_stress_from_file(file; dims = (:Z, :Y), sheet = "Sheet1")

Read a point-wise Reynolds stress distribution from an `.xlsx` sheet and return a
[`Reynolds_stress_interpolator`](@ref). The sheet must contain the columns
`UU, VV, WW, UV, UW, VW` and the coordinate columns named in `dims` (`:Y`, `:Z` or both).
Example layout:

| Z | Y | UU | VV | WW | UV | UW | VW |
"""
function get_reynolds_stress_from_file(file::AbstractString; dims = (:Z, :Y), sheet = "Sheet1")
    dims = _normalize_dims(dims)
    tbl = Tables.columntable(XLSX.readtable(file, sheet))
    for c in (dims..., _RE_COMPONENTS...)
        haskey(tbl, c) || error("In Reynolds Stress File, column $c not found")
    end
    col(c) = Float64.(tbl[c])

    yy = :Y in dims ? sort!(unique(col(:Y))) : [0.0]
    zz = :Z in dims ? sort!(unique(col(:Z))) : [0.0]
    n = length(tbl[first(dims)])
    iy = :Y in dims ? searchsortedfirst.(Ref(yy), col(:Y)) : ones(Int, n)
    iz = :Z in dims ? searchsortedfirst.(Ref(zz), col(:Z)) : ones(Int, n)

    S = Reynolds_stress_tensor(length(yy), length(zz))
    for c in _RE_COMPONENTS
        vals = col(c)
        M = getfield(S, c)
        for i in 1:n
            M[iy[i], iz[i]] = vals[i]
        end
    end
    return Reynolds_stress_interpolator(yy, zz, S, dims)
end

"""
    Reynolds_stress_point(point, Re) -> SMatrix{3,3,Float64}

Reynolds stress tensor at `point = [x, y, z]`. `Re` is either a constant 3×3 matrix or a
[`Reynolds_stress_interpolator`](@ref), in which case the tensor is interpolated at `(y, z)`.
"""
Reynolds_stress_point(point::AbstractVector, Re::AbstractMatrix) = SMatrix{3,3,Float64}(Re)

function Reynolds_stress_point(point::AbstractVector, Re::Reynolds_stress_interpolator{I,1}) where {I}
    q = Re.dims[1] == :Y ? point[2] : point[3]
    return _symmetric3(Re.UU(q), Re.VV(q), Re.WW(q), Re.UV(q), Re.UW(q), Re.VW(q))
end

function Reynolds_stress_point(point::AbstractVector, Re::Reynolds_stress_interpolator{I,2}) where {I}
    y, z = point[2], point[3]
    return _symmetric3(Re.UU(y, z), Re.VV(y, z), Re.WW(y, z), Re.UV(y, z), Re.UW(y, z), Re.VW(y, z))
end

@inline _symmetric3(uu, vv, ww, uv, uw, vw) = @SMatrix [uu uv uw; uv vv vw; uw vw ww]

"""
    Reynolds_stress_points(point, Re) -> SMatrix{3,3,Float64}

Cholesky factor (see [`cholesky_decomposition`](@ref)) of the Reynolds stress tensor at `point`.
"""
Reynolds_stress_points(point::AbstractVector, Re) = _cholesky3(Reynolds_stress_point(point, Re))
