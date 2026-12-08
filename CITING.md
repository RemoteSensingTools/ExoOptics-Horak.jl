# Publications And Software Citation

Prepared for the restricted homogeneous-sphere Horak forward-model release.
This guide is part of a release candidate's documentation, not a statement
that the public package has already been created or validated.

## Core References

For published results using this framework, please cite the vSmartMOM model
and Julia software papers, together with the three ExoOptics background papers:

1. Sanghavi, S., Davis, A. B., and Eldering, A. (2014).
   *vSmartMOM: A vector matrix operator method-based radiative transfer model
   linearized with respect to aerosol properties.* Journal of Quantitative
   Spectroscopy and Radiative Transfer, 133, 412-433.
   <https://doi.org/10.1016/j.jqsrt.2013.09.004>
2. Jeyaram, R., Sanghavi, S., and Frankenberg, C. (2022).
   *vSmartMOM.jl: An open-source Julia package for atmospheric radiative
   transfer and remote sensing tools.* Journal of Open Source Software,
   7(80), 4575. <https://doi.org/10.21105/joss.04575>
3. Sanghavi, S., and Shporer, A. (2018).
   *Photopolarimetric Characteristics of Brown Dwarfs. I. Uniform Cloud Decks.*
   The Astrophysical Journal, 866, 28.
   <https://doi.org/10.3847/1538-4357/aadf94>
4. Sanghavi, S., and West, R. (2019).
   *Spectropolarimetric Characteristics of Brown Dwarfs. II. Uniform Clouds.*
   The Astrophysical Journal, 877, 134.
   <https://doi.org/10.3847/1538-4357/ab1b4e>
5. Sanghavi, S., West, R., and Jiang, J. (2021).
   *Cloudy Atmospheres on Directly Imaged Exoplanets: The Need for Accurate
   Particulate Representation in Photopolarimetric Simulations.*
   The Astrophysical Journal, 907, 30.
   <https://doi.org/10.3847/1538-4357/abcd99>

The three ApJ papers describe the development of the disk-integrated
spectropolarimetric framework. Citing them does not imply that this restricted
release includes all their thermal-emission, oblate-body or surface options,
or that it reproduces every published result without further testing.

## Horak Integration

The public disk integration uses Horak's sphere-crescent quadrature rather
than the earlier tensor quadrature. Please also cite:

- Horak, H. G. (1950). *Diffuse Reflection by Planetary Atmospheres.*
  The Astrophysical Journal, 112, 445-463.
  <https://doi.org/10.1086/145359>

## References Specific To The Calculation

When using the corresponding scattering components, also cite:

- Sanghavi, S. (2014). *Revisiting the Fourier expansion of Mie scattering
  matrices in generalized spherical functions.* Journal of Quantitative
  Spectroscopy and Radiative Transfer, 136, 16-27.
  <https://doi.org/10.1016/j.jqsrt.2013.12.015>
- Sanghavi, S., and Stephens, G. (2015). *Adaptation of the delta-m and
  delta-fit truncation methods to vector radiative transfer: Effect of
  truncation on radiative transfer accuracy.* Journal of Quantitative
  Spectroscopy and Radiative Transfer, 159, 53-68.
  <https://doi.org/10.1016/j.jqsrt.2015.03.007>

Cite the actual spectroscopy, refractive-index and particle optical-property
data used in the run. Do not assume one HITRAN or ExoMol edition applies to
all installations. The example and saved run metadata must identify the data
source, version and validity range.

## Reproducible Software Identification

In addition to the papers, report the actual ExoOptics release identifier and
source commit, the vSmartMOM version/commit, and the optical-data versions.
Do not invent a release DOI or cite this working branch as a public release.
The release manifest and a future tagged archive must supply those details.

BibTeX entries for the references above are in `REFERENCES.bib`. Citation
requests do not replace or add conditions to the distributed software license.

## Verification Sources

The model/software and ApJ reference records were checked on 2026-12-07
against the maintained vSmartMOM reference page and the JOSS paper:

- <https://remotesensingtools.github.io/vSmartMOM.jl/stable/pages/vSmartMOM/References>
- <https://joss.theoj.org/papers/10.21105/joss.04575>

The vSmartMOM model's journal year is 2014, even though its DOI contains 2013.
