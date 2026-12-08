# Community Reflected-Light Examples

Pre-release review draft. The numerical examples below are runnable. The
physical molecular/cloud examples in `catalog.toml` are explicitly pending
validated inputs and scientific approval. This is not a finished public API
or permission to distribute the development repository.

## Scope And Ariel Connection

These examples calculate reflected light from homogeneous spherical planets
with Lambertian surfaces. They can support phase-curve interpretation and
complementary polarimetry. They do not calculate transit transmission,
planetary thermal emission, eclipse ingress/egress or an instrument response.
A phase-angle sequence is not a timed orbital light curve.

[ESA's Ariel overview](https://www.esa.int/Science_Exploration/Space_Science/Ariel_factsheet)
describes transit and eclipse spectroscopy. Our three J/H/K central
wavelengths lie within its wider wavelength coverage, but are not Ariel
channels or band-integrated measurements. Reflected light alone must not be
identified with the total observed signal where thermal emission matters.
[NASA's US CAPS description](https://science.nasa.gov/astrophysics/programs/physics-of-the-cosmos/community/roses-25-d-11-us-contributions-to-ariel-preparatory-science/)
emphasizes preparatory observations and target/stellar characterization.
These modeling examples alone do not establish compliance with that call.

## 1. Lambert Sphere

`run_controls.jl` first evaluates Horak quadrature and saves the analytic
reference for a grey Lambertian albedo of 0.2:

```math
I(\alpha)=\frac{2\rho}{3}\,
\frac{\sin\alpha+(\pi-\alpha)\cos\alpha}{\pi},\qquad Q=U=0.
```

The normalization is I=Ag*Phi. A white Lambert sphere approaches I(0)=2/3.
Finite-order quadrature results are not replaced by this exact reference.

## 2. Ideal Rayleigh Phase Curves

The same command runs the existing owning-column numerical control. Fixed
inputs are wavelengths 1.25, 1.65 and 2.2 micrometres, phases 0, 30, 60, 90,
120 and 150 degrees, Horak order 6, Lambertian albedo 0.2 and explicitly
unpolarized illumination. The conservative zero-depolarization Rayleigh
column is prescribed by tau(lambda)=0.1*(1.25 micrometres/lambda)^4.

Its one-layer T=250 K, pressure interfaces [0.01,1000] hPa, gravity 10 m/s^2
and N2 composition label are bookkeeping for synthetic cross sections that
encode that optical depth. This is not molecular nitrogen spectroscopy, a
TEA-derived atmosphere or a realistic gas/cloud benchmark. Absorption and
particles are absent. No quantity is retrieved and no measurement noise is
added. Signed Q/U retain the SWJ21 rotation-axis-meridian frame, not a newly
chosen sky or scattering-plane frame.

Use the separately installed, reviewed candidate environment. From the
selected source root, with a new destination outside the source tree:

```sh
julia --startup-file=no --project=/path/to/environment examples/release/community/run_controls.jl --output-dir /external/new_controls
python3 examples/release/community/plot_controls.py --input-dir /external/new_controls --output /external/new_controls/phase_curves.png
```

The Julia command writes two TOML records, numeric CSV tables and an explicit
completion record. A STARTED record without COMPLETED means the run did not
finish. Existing output is not overwritten. The optional plotting command
requires matplotlib and generates PNG only. It reads saved values and runs
no RT. The exact source/dependency identities are retained in the outputs.

## 3. Reflectance To Planet/Star Contrast

Supply Rp/a explicitly, with radius and separation in the same units:

```sh
julia --startup-file=no --project=/path/to/environment examples/release/community/convert_contrast.jl --input /external/new_controls/rayleigh.toml --rp-over-a 0.001 --output /external/new_controls/contrast.toml
```

Here 0.001 is an algebraic demonstration, not an adopted physical target.
The conversion is C_X=(Rp/a)^2 X for X=I,Q,U. The one supplied ratio applies
to all rows. Eccentric-orbit calculations need the correct per-epoch
separations instead. This utility does not infer radius, separation or orbit,
rotate the Stokes frame, add a stellar spectrum or simulate photon noise.

The saved planet-only DOLP is sqrt(Q^2+U^2)/I. It is not the polarization of
an unresolved star-plus-planet system, whose stellar light dilutes the signal.
The output is a reflected planet/star contrast, not the total system flux.

## Next Physical Examples

The molecular example requires a validated complete T/p/abundance column,
an explicit layer mapping, supported absorption/scattering data and an
approved broadening treatment. The cloud example additionally requires
specified particle optical data, sizes, loading and layer placement. No
missing gas is replaced with zero opacity and no default cloud is invented.
TEA automation and automatic condensation placement are outside this first
release. The release-root CITING.md and REFERENCES.bib contain the required
framework references and bibliography. Cite the actual optical datasets too
when physical data are used.
