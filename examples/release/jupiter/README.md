# Cool Jupiter CPU Tutorial

This example reflects unpolarized light from a 40-layer H2/He/CH4/NH3
atmosphere at 90 degrees and 1.597817 micrometers. It returns four Stokes
reflectances and DoLP for the clear and prescribed ammonia-cloud cases. It
is not a band average, a Jupiter retrieval, or a convergence test across a
spectrum. No network calls happen during a simulation.

## Run

Install the package with the pinned setup in the root README. Add the
tutorial dependency and provide `h5dump` from the HDF5 command-line tools:

```sh
julia --startup-file=no --project=/external/exo-env -e 'using Pkg; Pkg.add("Distributions"; preserve=Pkg.PRESERVE_ALL)'
```

The input list in `jupiter_inputs.toml` identifies the external files and
their SHA-256 hashes. Review the source terms before obtaining them. The
two ExoMolOP archives together are roughly 700 MiB. Existing local copies
may be used if the bytes match.

```sh
julia --startup-file=no examples/release/jupiter/fetch_inputs.jl \
  --accept-source-terms /external/jupiter-inputs
julia --startup-file=no --project=/external/exo-env \
  examples/release/jupiter/run_jupiter.jl /external/jupiter-inputs /external/jupiter-result.toml
```

## What The Example Computes

- Pressure interfaces span 0.001 to 10 bar on a logarithmic grid. T is
  linear in log pressure between the listed anchors. Gravity is 25 m/s^2.
  He and CH4 volume fractions are 0.136 and 0.002. NH3 is
  0.0003 times min(1, (p/bar)^3), and H2 supplies the balance.
- ExoMolOP MM and CoYuTe pretabulations are interpolated in T and log P at
  the native wavenumber. This does not recalculate line-by-line broadening
  for the chosen fractions. Trace Rayleigh and minor isotopologues are
  omitted. H2/He Rayleigh uses Dalgarno-Williams and Rohrmann dispersion
  respectively, with depolarization ratios 0.0221 and 0.
- Borysow H2-H2 and H2-He CIA is integrated in each isothermal hydrostatic
  layer using the corresponding density product. The H2-He table's
  hydrogen spin-mixture provenance has not been established.
- The Lambertian albedo is 0.2. The cloud uses cubic-ammonia ice n,k from
  Martonchik et al. (1984) as tabulated by Optool. Spherical Mie particles
  have median radius 0.30 micrometers, log-radius width 0.30, radius
  integration bounds 0.05 and 1.5 micrometers, and 128 radius quadrature
  points. The median log-height corresponds to 0.7 bar with height zero
  at the 10 bar lower boundary. Its log-height width is 0.15. The cloud
  extinction optical depth is 1 at 1.65 micrometers.
- The clear solve has eight weighted streams per hemisphere and three
  Fourier terms. The fast cloudy solve retains nine terms by cutting
  after the last coefficient with `abs(beta) >= 0.001` and uses five
  streams. This was compared with the raw Mie calculation at this
  wavelength and is not automatically used elsewhere. The phase matrix,
  optical depth and albedo are not delta-rescaled. Both use Horak order 6.

See the [citation guide](../../../CITING.md) and cite the actual inputs
as well as the methods.
