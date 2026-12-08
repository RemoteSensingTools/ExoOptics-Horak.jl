# From a supplied column to molecular scattering

This step prepares molecular Rayleigh optical properties for the same fixed
gas column used by absorption. It does not yet run a reflected-light spectrum.
The physical data providers, particle properties and complete RT driver
remain separate release requirements.

## 1. Use the authoritative gas column

Supply a validated `PrescribedAtmosphere`, one explicit constant gravity in
m/s squared and a strictly increasing wavenumber grid in cm^-1. Temperatures,
pressures and the complete composition are fixed inputs, not retrieved or
inferred from a default air or hydrogen mixture.

The molecular columns are exactly those of
[Column absorption](column_absorption.md):

```math
N_l=\frac{\Delta p_l}{g\,\bar m_l m_u},
\qquad N_{j,l}=f_{j,l}N_l.
```

The implementation converts the result to molecules per cm squared. It
retains the same layer-dependent molecular masses, hydrostatic approximation
and constant-gravity assumption as the absorption assembly.

## 2. Supply molecular cross sections and depolarization

```julia
rayleigh = ColumnRayleigh(
    atmosphere = column,
    wavenumber_cm1 = wavenumbers,
    cross_sections_cm2 = species_rayleigh_cross_sections,
    depolarization = species_depolarizations,
    provenance = species_source_descriptions,
)
```

For every atmospheric gas, the first two species maps contain matrices with
shape `(nWavenumbers,nLayers)`. Cross sections have units cm squared per
molecule. Depolarization is dimensionless and follows vSmartMOM's
`get_greek_rayleigh` convention. The provenance map needs a nonempty
source/method description for every gas.

The constructor accepts finite nonnegative cross sections and finite
depolarization values in `[0,1)`. The latter avoids the singular endpoint
in the native coefficient function. Passing this numerical check is not a
validation of a molecular model. All matrix sizes must match the supplied
state and grid. Duplicate aliases, missing gases and extra gases are errors.

A gas intentionally assigned no Rayleigh scattering in a selected window
still needs an explicit zero matrix and a description of that choice. This
is not permission to neglect an unsupported species. No transparent-gas
fallback or default depolarization is filled in.

The source descriptions are declarations, not proof of physical validity.
Actual data must state their dispersion/King-factor or polarizability
method, reference-density and depolarization conventions, supported spectral
range and any approximation. This object does not select a molecular law,
extrapolate one into the NIR, or supply missing H2 or atomic-H data.

Inputs are copied, including the entire supplied atmosphere. Treat the
stored containers as read-only. Assembly revalidates them and rejects a
changed T/p, composition or requested spectral coordinate.

## 3. Form species-resolved scattering optical depths

```julia
properties = rayleigh_layer_properties(column, rayleigh,
    gravity_ms2 = g,
    wavenumber_cm1 = wavenumbers,
)
```

For spectral point `k`, layer `l` and gas `j`,

```math
\tau_{j,k,l}=N_{j,l}\sigma_{j,k,l},
\qquad
\tau_{\mathrm R,k,l}=\sum_j\tau_{j,k,l}.
```

The arrays `species_optical_depth[j]` and `optical_depth` have shape
`(nWavenumbers,nLayers)`. Their values are dimensionless. Any unrepresentable
positive contribution or overflowing total is an error, not an instruction
to drop that gas.

## 4. Mix the phase matrices, not depolarization values

Let `P_jkl` be the normalized Rayleigh phase matrix for the supplied
depolarization of one gas at one spectral point and layer. When the total
scattering optical depth is positive, its mixture is

```math
w_{j,k,l}=\frac{\tau_{j,k,l}}{\tau_{\mathrm R,k,l}},
\qquad
\mathbf P_{k,l}=\sum_jw_{j,k,l}\mathbf P_{j,k,l}.
```

vSmartMOM expresses these matrices using six sets of expansion coefficients
named `alpha`, `beta`, `gamma`, `delta`, `epsilon` and `zeta` in mathematics,
and `α`, `β`, `γ`, `δ`, `ϵ`, `ζ` in the implementation. Because the matrix
depends linearly on these coefficients, the same weighted sum applies to
each coefficient. The component coefficients come directly from native
`get_greek_rayleigh`, not a second implementation in ExoOptics.

The resulting `greek_coefs` contains six arrays, each shaped
`(3,nWavenumbers,nLayers)`. The first index corresponds to expansion orders
0, 1 and 2. At active points `beta[1,k,l]` is one up to arithmetic round-off,
preserving the native phase normalization. Independent tests also compare
the mixed native Fourier operators to the weighted component operators.

Do not average the depolarization values first. The native coefficients
are nonlinear functions of depolarization. Likewise, VMR weights alone
would ignore the different molecular scattering cross sections. Nothing is
averaged over wavelength or over atmospheric layers here.

## 5. Handle exact zero scattering explicitly

`active[k,l]` is true exactly where `optical_depth[k,l] > 0`. No numerical
epsilon defines an inactive cell. At an exact zero the normalized molecular
phase matrix has no defined value. Its stored coefficients are zero
placeholders with `active=false`, not an assumed physical phase matrix.

Any later RT bridge must respect that mask. It must not normalize those
coefficients, replace them with air, or count them as an additional source.
Positive mixture weights that underflow are rejected rather than silently
truncated. Returned arrays do not alias the stored input data.

## 6. Preserve the resolved properties in the RT bridge

The native phase routines accept coefficient vectors `(3,)` and spectral
coefficient arrays `(3,nWavenumbers)`. They can therefore evaluate one of
these resolved layers without a wavelength average. However, the current
native model-building loop reuses its molecular coefficients across layers.
Assigning this three-dimensional result directly to that single-per-band
slot is not a validated way to model a vertically varying gas mixture.

An internal CPU adapter now supplies these layer-resolved diffuse and
direct-stellar-source blocks to native RT. It also accepts
[supplied particle optics](column_particles.md) from the same column without
double counting absorption or scattering. The complete owning disk driver
and physical data qualification are still pending. No existing native
factory, historical driver or archived result is altered by this path.

This component assembles the supplied native Rayleigh representation only.
It does not add explicit rotational/vibrational Raman redistribution or
decide when its omission would be acceptable for a physical example. It
also does not infer particles, thermal emission, incident polarization,
chemistry, a retrieval prior, noise or uncertainty. Synthetic algebra and
operator-equivalence tests do not establish physical gas-spectrum accuracy.

## API

```@docs
ColumnRayleigh
rayleigh_layer_properties
```
