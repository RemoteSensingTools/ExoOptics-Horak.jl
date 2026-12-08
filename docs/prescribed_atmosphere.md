# Supplied vertical atmosphere

`PrescribedAtmosphere` stores one gas column supplied by the user. It does not
solve chemical equilibrium or determine a temperature profile. The restricted
reflected-light driver is still being prepared. Constructing this input is
not yet an end-to-end physical-spectrum calculation.

## Units and vertical arrangement

| Input | Meaning | Units and dimensions |
| --- | --- | --- |
| `temperature_K` | One temperature at each layer center | K, length `n` |
| `pressure_hPa` | Layer interfaces from the top to the bottom of the atmosphere | hPa, length `n+1` |
| `vmr` | Complete background plus trace-gas composition | Dimensionless mole fractions, one value per layer or a constant per species |

Pressures must strictly increase downwards. The top pressure may be zero.
Temperatures must be finite and positive. Neither sorting nor clipping is
performed. A profile in Pa or bar must be converted explicitly to hPa before
construction. Numerical arrays do not carry an automatic unit conversion.

For layer `l`, the supplied fractions must satisfy

```math
0 \le f_{j,l} \le 1, \qquad \sum_j f_{j,l}=1.
```

The closure test uses the existing `GasMixture` round-off tolerance,
`16 * number_of_species * eps(T)`, where `T` is the promoted floating-point
type. This tolerance is not permission to omit a physical constituent. There
is no inferred remainder gas and the fractions are not renormalized.

## Constructing and checking a column

The following values illustrate the input format only. They are not a
validated planetary atmosphere or a spectroscopic benchmark.

```julia
using ExoOptics

column = PrescribedAtmosphere(
    temperature_K = [100.0, 200.0],
    pressure_hPa = [0.0, 0.1, 1.0],
    vmr = Dict(
        :H2 => [0.89, 0.79],
        :He => [0.10, 0.20],
        :H2O => 0.01,
    ),
)

nlayers(column)           # 2
mean_molar_mass(column)   # One composition-derived value per layer, in u
validate_atmosphere(column)
```

Species aliases and molecular masses follow `GasMixture`. The mean molecular
mass is derived independently in every layer,

```math
\bar m_l = \sum_j f_{j,l}m_j.
```

The constructor copies its input arrays. Stored arrays and dictionaries are
still mutable Julia objects and should be treated as read-only. Reconstruct
the column after an intended composition change. `validate_atmosphere` checks
the current data and its cached molecular masses before a computation. The
mass accessor returns a copy rather than exposing the cached vector.

The separately tested [column-absorption preprocessing](column_absorption.md)
converts this profile to molecular columns and assembles explicitly supplied
cross sections. It does not by itself construct the reflected-light driver.

## What is not established by construction

- A recognized chemical formula does not prove that absorption or Rayleigh
  data exist for that species, temperature, pressure or wavelength.
- Gas abundances do not specify particle optical constants, particle sizes,
  loading or vertical distributions. Prescribed aerosols and clouds remain
  separate inputs to the forthcoming driver.
- The column does not define gravity, spectral sampling, incident radiation,
  a surface or observation geometry.
- The existing general `run_forward` method is not automatically converted
  to use this column. It is not the restricted release driver.
- Input checks do not establish numerical convergence or the physical
  adequacy of a chosen line list or broadening prescription.

## Tabulated opacity preflight

For a `CrossSectionGrid`, `validate_opacity_grid` rejects malformed axes,
inconsistent array shapes, negative or nonfinite cross sections and missing
or mismatched units metadata. Required metadata values are
`units_sigma="cm^2/molecule"` and `units_nu="cm^-1"`. Its temperature and
pressure axes follow the grid contract of K and bar.

```julia
validate_opacity_coverage(grid,
    temperature_K = layer_temperatures,
    pressure_bar = layer_pressures_bar,
    wavenumber_cm1 = requested_wavenumbers,
)
```

This requires equal-length nonempty temperature and pressure vectors and
strictly increasing wavenumbers. All requests must lie within the stored
closed table ranges. A singleton axis accepts only its stored value. There
is no extra numerical tolerance outside a bound. In particular, a decimal
endpoint stored in Float32 must be compared with its actual stored value,
not an assumed higher-precision endpoint.

The preflight neither chooses layer-center pressures nor broadener weights.
It performs no sorting, extrapolation, clamping, resampling or opacity
evaluation. The older interpolation methods retain their previous behavior
when called directly. Coverage preflight must be wired into the future
restricted driver before it can be considered an enforced release safeguard.
Missing absorbers, missing broadening partners and physical line-list
validity remain additional checks, not consequences of passing this test.

## API

```@docs
PrescribedAtmosphere
validate_atmosphere
validate_opacity_grid
validate_opacity_coverage
```
