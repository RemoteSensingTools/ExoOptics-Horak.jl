# From a supplied column to absorption optical depth

This preprocessing step assembles absorption for one fixed atmospheric
column. It does not yet run a reflected-light spectrum. Molecular scattering,
particle properties, surface reflection and the restricted disk driver remain
separate parts of release preparation.

## 1. Supply the gas state

Use a validated `PrescribedAtmosphere` with one temperature and complete gas
composition per layer, and pressures at its interfaces. See
[Supplied vertical atmosphere](prescribed_atmosphere.md).

All temperatures, pressure interfaces and fractions are supplied, not inferred.
They are shared by every eventual disk node. This step performs no chemical
equilibrium calculation or adjustment for condensation.

## 2. Supply gravity explicitly

The pressure-to-column conversion uses one constant positive gravity `g` in
m/s squared across all layers. It retains the existing hydrostatic gas-column
approximation. At layer `l`, with pressures converted to Pa,

```math
N_l = \frac{p_{l+1}-p_l}{g\,\bar m_l m_u},
\qquad
\bar m_l = \sum_j f_{j,l}m_j.
```

Here `m_j` and `mbar_l` are in atomic mass units and the retained conversion
constant is `m_u = 1.66053907e-27 kg`. The immediate result is molecules per
square metre. Multiplication by `1e-4` gives molecules per square centimetre.
The molecular column for species `j` is `f_jl * N_l`.

```julia
columns = hydrostatic_columns(column, gravity_ms2 = g)
```

The return values contain total and per-species molecular columns in
`total_cm2` and `species_cm2`. Returned temperature and pressure query vectors
are in K and bar. Pressure queries use the arithmetic midpoint of each layer,
matching the existing absorption interface.

Gravity is not determined by this function. It may be supplied directly or
obtained explicitly from `surface_gravity(planet)` when mass and radius are
known. No altitude-dependent gravity, particle mass budget or vertically
resolved variation within an individual layer is computed. The caller must
check whether its selected layers resolve the physical atmosphere adequately.

## 3. Supply cross sections evaluated for this state

For every gas in the column, provide a matrix `sigma_j[k,l]` in cm squared
per molecule, with spectral index `k` and layer index `l`. These values must
have already been evaluated for the supplied temperature, pressure,
composition and wavenumbers. Trace and background gases use the same rule.

```julia
absorption = ColumnAbsorption(
    atmosphere = column,
    wavenumber_cm1 = wavenumbers,
    cross_sections_cm2 = species_cross_sections,
    provenance = species_source_descriptions,
)
```

Both dictionaries must account for exactly the complete species list. A gas
assumed not to absorb in the chosen window needs an explicit zero matrix and
a source/method description stating that choice. A missing species is an
error, not an instruction to fill its cross sections with zeros.

The constructor checks dimensions, finite nonnegative cross sections,
positive increasing wavenumbers and nonempty descriptions. It copies the
profile, spectral coordinates, matrices and descriptions. Treat the stored
containers as read-only. These checks establish the data arrangement, not
the accuracy of the supplied cross sections.

In particular, a source description is a user declaration. It is not an
automatic verification of line-list completeness, broadener composition,
temperature/pressure validity, spectral resolution or redistribution rights.
The physical-data adapters and examples still need those checks. This object
does not silently select the older linear blend of broadener-specific cross
sections or reinterpret an empty broadener map as transparent gas.

### Check a table request before evaluation

For a `CrossSectionGrid`, a data adapter can first call

```julia
validate_opacity_request(grid,
    absorber = species,
    perturber_vmrs = layer_broadener_fractions,
    temperature_K = temperatures,
    pressure_bar = pressures,
    wavenumber_cm1 = wavenumbers,
)
```

Supply one complete broadener-fraction dictionary per layer. Every strictly
positive partner needs its exact table label, with no small-fraction cutoff.
An explicitly zero fraction does not require a table. Fractions must sum to
one within the existing `16*nPartners*eps(FT)` input round-off rule. They are
not changed or normalized. The requested molecule must match the table's
`metadata.molecule`, and `metadata.line_list` and `metadata.source` must be
nonempty data descriptions. Temperature, pressure and spectral requests
must lie inside the stored table ranges without endpoint clamping.

Labels are case-sensitive after trimming surrounding whitespace. The check
does not map an absorber name to `:self` or replace individual N2/O2 partners
with `:air`. Such mappings and the conversion from atmospheric fractions to
the table's broadener convention must be explicit in a physical data adapter.

This call returns the unchanged grid. It neither computes absorption nor
approves a linear blend of pure-broadener cross sections. Complete matching
labels and source descriptions do not verify the accuracy, completeness or
redistribution rights of a dataset. The final supplied-array constructor
above does not have a table to inspect, so its nonempty provenance strings
alone must not be described as passing this table-request check. Automatic
physical-data adapters and their enforcement remain separate release work.

## 4. Match the state and spectral coordinates

Before assembly, the supplied column must match the cross-section profile in
temperature, pressure interfaces and every abundance. Requested wavenumbers
must also match. Comparisons use the stored numerical values with no extra
tolerance or implicit conversion between spectral grids.

The purpose is to reject stale cross sections after changing the atmosphere.
There is no automatic remapping, interpolation, sorting or clipping in this
assembly. Build new cross sections for an intentionally changed state.

## 5. Form absorption optical depth

```julia
tau_abs = absorption_optical_depth(column, absorption,
    gravity_ms2 = g,
    wavenumber_cm1 = wavenumbers,
)
```

For each spectral point and layer, the calculation is

```math
\tau_{\mathrm{abs},k,l}
= \sum_j \sigma_{j,k,l}\,N_{j,l}
= N_l\sum_j f_{j,l}\sigma_{j,k,l}.
```

Cross sections in cm squared per molecule multiply molecular columns per
cm squared, giving a dimensionless optical depth. Invalid or unrepresentable
contributions cause errors. No numerical cutoff removes small contributions.

The returned array is new storage. It is not automatically added to native
vSmartMOM absorption or inserted into its model. The future physical driver
must use one consistent absorption source without double counting. Existing
`run_forward` and `fill_tau_abs!` behavior is unchanged.

This is a forward calculation with fixed input data. It introduces no
retrieval prior, noise model, covariance approximation or inference cutoff.
Synthetic tests check the algebra and rejection rules. They do not validate
a physical gas spectrum or the unfinished release driver.

## API

```@docs
hydrostatic_columns
ColumnAbsorption
absorption_optical_depth
validate_opacity_request
```
