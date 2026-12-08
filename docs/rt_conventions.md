# RT Angle And Fourier Conventions

ExoOptics passes local geometry to vSmartMOM without changing the incoming-ray
convention. These definitions apply to the reflected-light path. Angles in
the geometry API are radians. Local RT `sza`, `vza` and `vaz` are degrees.

## Solar Nadir And Viewing Zenith

Let `n` be the outward surface normal, `s` the unit direction toward the
star and `v` the unit direction toward the observer. The incident photon
propagation direction is `k_in = -s`.

```math
\mu_0=\hat{\boldsymbol n}\cdot\hat{\boldsymbol s}
     =(-\hat{\boldsymbol n})\cdot\hat{\boldsymbol k}_{\rm in},
\qquad \mu=\hat{\boldsymbol n}\cdot\hat{\boldsymbol v}.
```

Thus `mu0` is the cosine of the incoming ray's angle to the inward normal,
or solar nadir. It is numerically identical to the cosine of the direction
toward the star relative to the outward zenith. The legacy function name
`cos_solar_zenith` is retained. Use `sza=acosd(mu0)`, not its supplement.
Illuminated, visible nodes have `mu0>0` and `mu>0`.

## Local Relative Azimuth

The horizontal projections of the incident propagation direction and viewing
direction define the RT azimuth. With azimuths positive about the outward
normal, its signed form is `delta_phi=phi_incoming-phi_view`:

```math
\cos\Delta\phi=
\frac{-\cos\alpha+\mu_0\mu}{\sqrt{1-\mu_0^2}\sqrt{1-\mu^2}},
\qquad
\sin\Delta\phi=
\frac{\hat{\boldsymbol n}\cdot
 (\hat{\boldsymbol s}\mathbin{\times}\hat{\boldsymbol v})}
 {\sqrt{1-\mu_0^2}\sqrt{1-\mu^2}}.
```

All vectors are expressed in the same body frame. `relative_azimuth` uses
`atan(sin_delta,cos_delta)`, not unsigned `acos`. The RT input is
`vaz=mod(rad2deg(delta_phi),360)`.

| Geometry in the local principal plane | RT relative azimuth |
| --- | --- |
| Star and viewer on the same side of the zenith | 180 degrees |
| Star and viewer on opposite sides of the zenith | 0 degrees |
| Full phase, equal solar/viewing angles, off the vertical ray | 180 degrees |

Being in the principal plane does not specify the scattering angle by
itself. In particular, relative azimuth zero is not generally exact forward
scattering. The scattering angle `Theta` satisfies

```math
\cos\Theta=-\mu_0\mu+
\sqrt{1-\mu_0^2}\sqrt{1-\mu^2}\cos\Delta\phi=-\cos\alpha.
```

Full phase therefore means backscattering, `Theta=pi`. At full phase,
`mu0=mu` and the azimuth formula gives `cos(delta_phi)=-1`. There is no
separate phase-dependent azimuth override. If a ray is exactly vertical,
its horizontal projection vanishes and azimuth is undefined. A canonical
zero is used for that degenerate coordinate, without discarding the node.
The dot/triple-product pair is normalized together to avoid inconsistent
cosine and sine values from round-off.

The azimuth defines the local RT problem. Rotation of the resulting Stokes
vector into the common disk reference frame is a separate operation.
No Stokes sign, disk normalization or incident-projection factor is changed
by these definitions.

## Fourier-Term Counts

`max_m` is the allowed **number of Fourier terms**, including order zero:

| `max_m` | Allowed orders |
| ---: | --- |
| 1 | 0 |
| 2 | 0, 1 |
| 3 | 0, 1, 2 |

The cap on the highest order is `max_m-1`. Rayleigh scattering requires at
least `max_m=3`. The actual number evaluated can be smaller than the cap
when the active physics has less azimuthal structure. For example,
Rayleigh plus a Lambertian surface uses three terms even if `max_m=10`.
Zenith streams and disk quadrature points are separate resolution controls.

Internal vSmartMOM `m_max_bands` stores the highest order, while
`n_fourier_moments_bands` stores the actual count. A valid Rayleigh control
has these values `[2]` and `[3]`, respectively. The separate legacy YAML
spelling `m_max` is an order-valued input, not an alias for `max_m`. The
ExoOptics examples use the unambiguous count spelling `max_m`.

```yaml
radiative_transfer:
  nstreams: 8
  max_m: 3
```

## Reproducibility

Reproducing a calculation requires its recorded source version, angle
convention and Fourier settings. Updating these helpers does not modify
stored results. Current reflected-light calculations use the same body frame
for both signed azimuth components and the full-phase limit stated above.
