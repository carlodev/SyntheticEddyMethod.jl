# Changelog

## v0.5.0

### Physics fixes
- **DFSEM with anisotropic stresses.** The random signs `ϵ` are now applied to the principal-axis
  scales *before* rotating back to the global frame, `α = V (ϵ .* √(2(k - λ)))`, as in Poletto
  et al. (2013). They used to be applied after the rotation, so a Reynolds stress tensor with
  off-diagonal components was not reproduced: the shear stresses averaged to zero and the normal
  stresses were wrong (up to a factor 7 in the test case).
- **DFSEM normalisation.** The prefactor is now `√(V_b / (π σ³ N))`. The old
  `√(15 V_b / (16 π σ³ N))` under-predicted every variance by 15/16.
- **Eddy re-injection.** An eddy leaving the box through `x = X_end` re-enters through
  `x = X_start` keeping its overshoot (Jarrin et al. 2006). It used to be regenerated at a random
  `x`, which gives a triangular eddy density along `x` (zero at the upstream face, double at the
  downstream face) instead of a uniform one; the statistics were correct only on the plane `x = 0`.
- **DFSEM with anisotropic eddies** (`σ` different in `x`, `y`, `z`) was not divergence-free
  (normalised divergence of order 0.5). The DFSEM is formulated for spherical eddies and now
  requires an isotropic `σ` (an `ArgumentError` is thrown otherwise).
- An eigenvalue larger than the turbulent kinetic energy (not realisable by the DFSEM) is clipped
  to zero with a warning, instead of being silently replaced by `k/2`.

### New features
- **Periodic boundary conditions**: `VirtualBox(...; periodic = true)` (periodic in `z`),
  `periodic = :y`, `periodic = (:y, :z)`, `periodic = :x`. The field is exactly periodic thanks to
  the minimum-image convention, see the *Periodic boundary conditions* page of the documentation.
- **Reproducible runs**: `VirtualBox(...; rng = Xoshiro(1234))`.
- **Thread-parallel** evaluation of many points (`julia -t auto`), no code change needed.
- The DFSEM accepts a `Reynolds_stress_interpolator` (space-varying tensor).
- `convect_eddies!` advances the whole eddy population; `periodic_directions` parses the
  `periodic` keyword.
- `get_reynolds_stress_from_file` accepts a `sheet` keyword, sorts the coordinates and clamps to
  the boundary values outside the tabulated range.

### Performance
Eddies are immutable `isbits` structs with `StaticArrays` fields, the kernels are allocation-free
and skip the eddies whose support does not contain the point, the Cholesky/eigen decomposition is
done once per point. Single-thread speed-ups of 10–70× with about 30 000× fewer allocations,
and a further ~10× on a 16-thread machine for planes of points (numbers in the README).

### Breaking changes
- `compute_fluct`, `compute_uSEM`, `compute_uDFSEM` return an `SVector{3,Float64}` for one point
  and a `Vector{SVector{3,Float64}}` for many points; `compute_uSEM` / `compute_uDFSEM` no longer
  return the tuple `(u, Eddies)`.
- `SemEddy` is immutable; `convect_eddy` returns a new eddy instead of mutating its argument.
- `VirtualBox` is parametric (`VirtualBox{F,R}`); its `shape_fun` is no longer replaced by
  `DFSEM_fun` when `DFSEM = true`.
- `create_vector_points` returns a `Vector{SVector{3,Float64}}`.
- `cholesky_decomposition`, `Reynolds_stress_point`, `Reynolds_stress_points` return static
  matrices; `Reynolds_stress_interpolator` is parametric.
- `compute_RL` returns `(eigvecs, scales)` and `compute_α` takes that tuple.
- Dependencies: `DataFrames`, `FileIO` removed; `StaticArrays`, `Tables` added. Julia ≥ 1.11.
- Test data moved from `test/TestDrivers/Data` to `test/Data`.
