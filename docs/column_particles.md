# Supplied aerosol and cloud optical properties

`ColumnParticleOptics` describes one prescribed population on the same
vertical atmosphere and spectral grid as the gases. An internal CPU RT
adapter now combines these properties with molecular scattering and gas
absorption. The complete public homogeneous-disk driver, physical particle
data providers and physical examples remain separate release requirements.

## 1. Supply final optical properties

```julia
population = ColumnParticleOptics(
    name = "population_1",
    atmosphere = column,
    wavenumber_cm1 = wavenumbers,
    extinction_optical_depth = extinction,
    single_scattering_albedo = albedo,
    greek_coefs = coefficients,
    phase_treatment = phase_preprocessing_description,
    provenance = particle_data_source_description,
)
```

Extinction optical depth and single-scattering albedo are dimensionless
matrices of shape `(nWavenumbers,nLayers)`. Optical depth is nonnegative,
single-scattering albedo lies in `[0,1]`, and all entries must be finite.
Each of the six native `GreekCoefs` arrays has shape
`(nCoefficients,nWavenumbers,nLayers)`. The coefficient index starts with
expansion order zero. Use the vSmartMOM phase-matrix and Stokes conventions.

The name, phase-treatment description and data provenance must be nonempty.
Supply the actual effective extinction, albedo and phase coefficients that
belong together. If preprocessing such as delta truncation was applied,
describe it and supply the mutually consistent processed quantities. No
second truncation, Mie calculation, size or loading choice, condensation,
spectral interpolation or vertical remapping is performed by this object.

At positive scattering depth the order-zero beta coefficient must equal one
within `32eps` of the **source coefficient type**. For Float64 that allowance
is about `7.11e-15`, and for Float32 about `3.81e-6`. The values are not
renormalized. This is a numerical phase-normalization check, not a physical
Mueller-matrix validation or a convergence tolerance. At exact zero
scattering the phase may be stored as zero placeholders.

The full atmosphere and optical arrays are copied. Treat stored containers
as read-only. Mixing rechecks dimensions, values and the exact T/p,
composition and spectral coordinates. Populations must have distinct names
so accidental duplicate entries do not silently double their optical depth.

## 2. Separate scattering and absorption

For population `j`, spectral point `k` and layer `l`, the supplied extinction
depth and single-scattering albedo define

```math
\tau_{j,\mathrm{sca},k,l}
 =\tau_{j,\mathrm{ext},k,l}\omega_{j,k,l},\qquad
\tau_{j,\mathrm{abs},k,l}
 =\tau_{j,\mathrm{ext},k,l}(1-\omega_{j,k,l}).
```

The combined gas and particle properties are

```math
\tau_{\mathrm{sca},k,l}
 =\tau_{\mathrm R,k,l}+\sum_j\tau_{j,\mathrm{sca},k,l},\qquad
\tau_{\mathrm{abs},k,l}
 =\tau_{\mathrm{gas},\mathrm{abs},k,l}
   +\sum_j\tau_{j,\mathrm{abs},k,l},
```

```math
\tau_{\mathrm{ext},k,l}
 =\tau_{\mathrm{sca},k,l}+\tau_{\mathrm{abs},k,l},\qquad
\omega_{k,l}=\frac{\tau_{\mathrm{sca},k,l}}
                  {\tau_{\mathrm{ext},k,l}}.
```

At exact zero total extinction, the combined albedo is zero. Gas absorption
is added only once. The native template must have no preconfigured particle
populations and zero gas absorption. It is a numerical/geometry template,
not a second physical atmosphere.

## 3. Mix phase matrices by scattering depth

For positive total scattering depth,

```math
\mathbf P_{k,l}
 =\frac{\tau_{\mathrm R,k,l}}{\tau_{\mathrm{sca},k,l}}
   \mathbf P_{\mathrm R,k,l}
 +\sum_j\frac{\tau_{j,\mathrm{sca},k,l}}{\tau_{\mathrm{sca},k,l}}
   \mathbf P_{j,k,l}.
```

Each Greek coefficient is combined with these same weights. Shorter
expansions are zero-padded, not extrapolated. There is no wavelength or
layer average. A purely absorbing population contributes absorption but
does not contribute a scattering phase matrix. At exactly zero total
scattering, the mixed phase coefficients are zero placeholders.

Positive weights or products that underflow, and overflowing totals, cause
errors rather than silent removal. The native solver has a separate layer
activation condition `maximum(tau_ext*omega)>2eps(FT)`. The adapter rejects
a wholly weaker positive layer rather than letting native RT treat it as
non-scattering. A weak molecular component is retained when particles make
that same layer numerically active. This numerical limitation is distinct
from the exact-zero masks used in preprocessing.

## 4. Retain the supplied angular expansion

The adapter requires enough weighted streams and Fourier terms to retain
every exactly nonzero supplied coefficient. No epsilon removes a small
coefficient. `max_m` is a term count including order zero. An explicit
override changes only the copied template. An insufficient count produces
an error instead of silent truncation.

If the highest active coefficient has order `L`, this conservative guard
requires at least `L+1` Fourier terms and `L <= 2N-1` for `N` weighted
streams. It also requires at least three streams for the Rayleigh expansion.
Passing these structural checks does not show angular convergence. Compare
higher stream and Horak orders for the actual phase matrices and phases.

## 5. What the current tests establish

Synthetic tests compare the internal adapter with the existing native
aerosol channel using identical supplied optical properties. They include
Float64 and Float32, one/two layers, molecular scattering present/absent,
multiple populations, particle absorption, exact-zero spectral scattering
and an explicitly retained higher phase coefficient. A Beer-Lambert surface
control checks the non-scattering spectral point independently.

These tests establish assembly and solver parity. They do not select a
physical aerosol, cloud species, refractive-index data, size distribution,
loading or vertical placement. They do not establish optical-data coverage,
redistribution rights, physical-spectrum accuracy, global incident
polarization, GPU support or a complete public release.

## API

```@docs
ColumnParticleOptics
```
