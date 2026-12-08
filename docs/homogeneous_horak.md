# Internal Homogeneous Horak Calculation

This building block connects one validated supplied atmospheric column to
the native CPU RT calculation over a sphere. It is not yet the public release
entry point. Physical opacity/particle examples, source-frame qualification,
portable installation and numerical accuracy checks remain separate gates.

## Fixed Physical Inputs

Every disk point uses the same vertical T/p and complete gas composition,
gas absorption, molecular scattering, prescribed particle layers and
Lambertian surface. Wavelength-dependent surface albedo is allowed. There
is no callback that can substitute another atmosphere at a disk point.
The driver snapshots the supplied model once, then shares that snapshot
read-only between local viewing/illumination geometries.

Only reflected stellar light is computed. Planetary thermal emission,
Raman redistribution, heterogeneous disks and oblate bodies are not options
of this internal driver. It uses one native spectral band, which can contain
many wavelengths. The selected RT model remains CPU-only until a separately
validated backend is available.

## Angles And Frames

`theta_incl` and `phi_pl` are radians. In the star-aligned body coordinates,
the direction toward the star is `(-1,0,0)` and the direction toward the
observer is

```math
\boldsymbol v=(\sin\theta\cos\phi,\sin\theta\sin\phi,\cos\theta),\qquad
\cos\alpha=-\sin\theta\cos\phi.
```

This is a coordinate choice for a homogeneous sphere. It does not require a
physically tidally locked planet. The phase must satisfy `0 <= alpha < pi`.
Exactly new phase is rejected rather than assigned a zero-width quadrature.
Each node has positive viewing and incident cosines. If numerical precision
places one on the horizon, the calculation fails rather than dropping it.
The native local sza/vza/vaz angles are passed in degrees. Solar sza and the
signed incoming-ray relative azimuth follow [the RT conventions](rt_conventions.md).

The outgoing Stokes spectra are rotated from the local viewing meridian
(normal, observer) into the existing SWJ21 global meridian (rotation axis,
observer). This is not a scattering-plane output convention. A pole-on view
has no unique projected rotation axis and retains the existing coordinate
limit. An exactly degenerate local meridian retains the existing identity
choice. The rotation formulas are unchanged by this driver.

## Explicit Incident Stokes Values

`local_incident_stokes` is required. Its shape is
`(nStokes,nSpec,n*n)` in the order returned by `horak_nodes`, and its element
type must match the RT model. Each node's vector is in the native incident
local RT frame. The intensity must be positive and identical across nodes
at each wavelength. The polarization amplitude may not exceed intensity.
These checks do not establish that arbitrary supplied local Q/U/V arrays
represent a single globally polarized star. That global-to-local source
transport is not supplied or implicitly chosen here.

For the explicitly unpolarized numerical controls, one can supply:

```julia
RT = ExoOptics.vSmartMOM.CoreRT
FM = ExoOptics.ForwardModel
FT = RT.float_type(model)
n = 6
beam = zeros(FT, RT.polarization_type(model).n,
             length(model.wavenumber_cm1), n*n)
beam[1, :, :] .= one(FT)
result = FM._homogeneous_horak_reflectance(model;
    theta_incl=pi/2, phi_pl=pi/2, local_incident_stokes=beam, n=n)
```

The unit intensity is a normalization of this example, not a physical
stellar-flux assumption or an adopted unpolarized-only public restriction.
I, IQU and IQUV models are supported by the outgoing rotation. IQ-only
models cannot represent a general rotated linear-polarization frame and
are rejected.

## The Disk Sum And Normalization

If the incident spectral intensity is `E`, native RT returns a local
outgoing Stokes radiance proportional to `E`. The disk calculation is

```math
\boldsymbol I_\lambda(\alpha)
=\sum_k W_k\,\mathbf L_k
  \frac{\boldsymbol S^\uparrow_{k,\lambda}}{E_\lambda}.
```

The raw Horak weights `W` contain the area Jacobian and viewing projection.
The native local RT already contains the incident projection. Neither
projection is multiplied a second time. Internally the supplied incident
vector is divided by its intensity before solving, using the source's
linearity. A nonzero polarized component lost to underflow causes an error,
not a silent change to the source.

For unpolarized illumination, the intensity normalization is `I=Ag*Phi`:

```math
F_{p,\lambda}^{\rm obs}
=F_{\star,\lambda}^{\rm obs}\left(\frac{R_p}{a}\right)^2 I_\lambda(\alpha).
```

A white atmosphere-free Lambert sphere has `I(0)=2/3` as the disk quadrature
converges. Finite order introduces quadrature error. There is no fitted
white-disk normalization constant in this sum.

The default Horak order is 6, or 36 nodes. Explicit orders remain available
and are not a guarantee of accuracy. Geometry and disk accumulation retain
the existing Float64 Horak precision even if the local RT calculation is
Float32. The returned metadata identifies both precisions, the phase,
order, node count, normalization, incident frame and outgoing frame.
