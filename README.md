# ExoOptics Horak Alpha

An early, restricted ExoOptics alpha for reflected-light calculations on
homogeneous spherical planets with Lambertian surfaces. The Julia package
name remains `ExoOptics`. Local polarized RT is provided by
[vSmartMOM.jl](https://github.com/RemoteSensingTools/vSmartMOM.jl).

The runnable examples are numerical controls, not validated molecular/cloud
atmosphere models or an instrument simulator. Physical input validation and
supplied layer-optics primitives are included. Their availability does not
establish spectroscopy coverage for an arbitrary planet. The owning disk
driver is still an experimental internal interface, not a stable public API.

## Scope

- Spherical Horak integration, default order 6 with 36 nodes and explicit overrides.
- One vertically varying atmospheric column shared by the whole disk.
- A uniform Lambertian surface and reflected stellar light only.
- Explicit Stokes normalization, reference frames and incident-source inputs.
- CPU numerical controls at three J/H/K diagnostic wavelengths.

This alpha has no planetary thermal-emission or transit calculation, oblate
body integration, horizontal scene variation, automatic chemistry or
automatic cloud placement. It does not promise GPU support. It contains
no physical opacity library or recovered atmospheric dataset.

## Install In An Isolated Environment

Clone this repository and use Julia 1.10.10, 1.11.1 or 1.12.5. The setup
command intentionally requires one explicit, initially empty depot and a new
external environment. Choose storage paths with existing parent directories
outside the checkout. It will not overwrite an existing environment.

```sh
git clone https://github.com/RemoteSensingTools/ExoOptics-Horak.jl.git
cd ExoOptics-Horak.jl
export JULIA_DEPOT_PATH=/absolute/path/to/new-depot
export JULIA_LOAD_PATH='@:@stdlib'
export JULIA_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export CUDA_VISIBLE_DEVICES=''
export JULIA_PKG_PRECOMPILE_AUTO=0
julia --startup-file=no --project=. ci/pinned_environment.jl /absolute/path/to/new-environment
```

The setup pins public vSmartMOM 2.2.0 to commit
`6af6e0c2953e90d86007ee0233d45663fc78d9d9`, with source tree
`03ec82b8beb8a346de1437db5a4dfef000d73ddb`, and verifies the installed files.
Other package versions are resolved under the compatibility bounds and saved
in the external environment's Manifest.toml. They are not asserted to be
identical across Julia versions or future installations. The native package
also has GPU package/artifact dependencies even for this CPU-only alpha.

Use the new environment, not a pre-existing research environment. The setup
receipt records installation checks, not scientific validation. No local-path
Manifest is shipped. This source subset shares its package UUID with other
ExoOptics variants, so keep them in separate environments.

## Test

Run tests from `test/`:

```sh
cd test
julia --startup-file=no --project=/absolute/path/to/new-environment runtests.jl
cd ..
```

The CPU workflow uses read-only permissions and pinned action commits. See
the repository's Actions results for actual hosted test status. Compatibility
bounds alone do not prove that every permitted runtime has passed.

## Run The Examples

```sh
julia --startup-file=no --project=/absolute/path/to/new-environment examples/release/community/run_controls.jl --output-dir /external/new-controls
python3 examples/release/community/plot_controls.py --input-dir /external/new-controls --output /external/new-controls/phase_curves.png
julia --startup-file=no --project=/absolute/path/to/new-environment examples/release/community/convert_contrast.jl --input /external/new-controls/rayleigh.toml --rp-over-a 0.001 --output /external/new-controls/contrast.toml
```

The optional plot uses matplotlib. Julia outputs include TOML provenance and
numeric CSV tables. The contrast example requires an explicit Rp/a, with Rp
and the true star-planet separation in the same units. Its value 0.001 above
is an algebraic demonstration, not an adopted physical target.

See [the example guide](examples/release/community/README.md) for the fixed
physical/numerical inputs and data-gated molecular/cloud examples. The ideal
Rayleigh cross sections are synthetic encodings of prescribed optical depth,
not molecular nitrogen spectroscopy. Stokes Q/U are signed in the documented
SWJ21 output frame, not automatically a sky or scattering-plane frame.
Planet-only DOLP is not the polarization of an unresolved star-plus-planet
system. Finite Horak order introduces quadrature error, not a fitted
white-disk calibration.

## Documentation And Citations

Input, opacity and frame guides are under `docs/`. Start with
[the column contract](docs/prescribed_atmosphere.md) and
[the internal disk interface](docs/homogeneous_horak.md).
Use [CITING.md](CITING.md) and [REFERENCES.bib](REFERENCES.bib) for the
vSmartMOM, Horak and published framework references. Cite the actual optical
datasets when adding physical data. Scientific citations do not replace
software licenses or grant data-redistribution rights.

## Development And License

This is a controlled source export, not a copy of the full development
repository or its history. `SOURCE_MANIFEST.toml` identifies the reviewed
payload by file hashes. Please use issues and reviewed pull requests for
changes. Support is best effort, with no implied commitment to project-specific
model development, training or analysis.

The existing MIT license is retained in [LICENSE](LICENSE). vSmartMOM and
other dependencies retain their own licenses. No permission to redistribute
third-party optical data is inferred from this repository's software license.
