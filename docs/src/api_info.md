# Index

## Module
```@docs
SyntheticEddyMethod
```

## Shape Functions
```@docs
tent_fun
step_fun
trunc_gauss_fun
DFSEM_fun
fσ
```

## Decomposition
```@docs
cholesky_decomposition
```

## Reynolds Stress
```@docs
Reynolds_stress_tensor
Reynolds_stress_interpolator
get_reynolds_stress_from_file
Reynolds_stress_point
Reynolds_stress_points
```

## Eddies
```@docs
AbstractEddy
SemEddy
VirtualBox
periodic_directions
initialize_eddies
convect_eddy
convect_eddies!
```

## Fluctuations
```@docs
compute_fluct
compute_uSEM
compute_uDFSEM
compute_RL
compute_α
compute_kp
compute_rk
```

## Utilities
```@docs
create_vector_points
compute_Ek
fft_from_signal
```
