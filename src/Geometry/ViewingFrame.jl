#=
============================================================================
ViewingFrame — local view + illumination geometry per disk pixel
============================================================================

Provides

  * `viewing_direction(θ_incl, convention)` — observer-direction unit
    vector in the global rotation-axis-aligned frame (SS18 Eq. 6 / SWJ21
    Eq. C2). Differs by an overall sign on the in-plane component
    depending on which sign convention the user has chosen — see
    [`StokesConvention`](@ref) in `StokesRotation.jl`.
  * `cos_view_angle(lat, lon, η, θ_incl)` — local view zenith
    cosine `cos θ_v,ij` per SS18 Eq. 8 / SWJ21 Eq. C7 (the two are
    identical up to a LAT↔LON swap that is itself just a labelling
    difference — the formula here is the SS18 one).
  * `cos_solar_zenith(lat, lon, η, φ_pl)` — local solar zenith cosine for
    the directly-imaged exoplanet (SWJ21 §2 stellar-illumination path,
    Eq. C6). Returns `cos θ_s,ij`; the "lit AND visible" criterion is
    `cos_solar_zenith ≥ 0 && cos_view_angle ≥ 0`.
  * `cos_relative_azimuth(lat, lon, η, θ_incl, φ_pl)` — `cos Δφ` between
    local-frame projected `v̂` and `ŝ` per SWJ21 Eq. C8.

The viewing-axis convention used internally is `(+x̂_g, +ŷ_g, +ẑ_g)` with
`ẑ_g = ω̂_rot` (rotation axis). Both SS18 and SWJ21 conventions place the
observer in the global `xz` plane (zero global azimuth); they disagree
only on the sign of the `x̂_g` component of `v̂`.

This module deliberately does NOT export the Stokes-rotation angles —
those live in [`StokesRotation.jl`](StokesRotation.jl) which depends on
the same `StokesConvention` enum.
============================================================================
=#

# StokesRotation.jl must be included first to define StokesConvention.

"""
    viewing_direction(θ_incl::Real, convention::StokesConvention)
        -> NTuple{3, Real}

Observer-direction unit vector `v̂_g` in the global frame
`(x̂_g, ŷ_g, ẑ_g = ω̂_rot)`, parameterised by the inclination angle
`θ_incl` (radians) of the rotation axis relative to the line of sight.

Two sign conventions:

  * `SS18_BD` — Sanghavi & Shporer (2018), Eq. 6:
    `v̂_g = (−sin θ_incl, 0, cos θ_incl)`. Observer sits at `+x̂_g`;
    the visible-hemisphere `LON = 0` is on the `+x̂_g` half-plane. The
    minus sign on `x̂_g` arises because `v̂_g` is conventionally
    "from-source-to-observer" pointing toward `+x̂_g` and the in-plane
    projection of the rotation axis tilt comes out negative when
    expanded in the global basis.

  * `SWJ21_EXO` — Sanghavi, West & Jiang (2021), Eq. C2:
    `v̂_g = (+sin θ_incl, 0, cos θ_incl)`. Observer at `−x̂_g`;
    visible hemisphere at `LON = π`. Used together with the
    SWJ21 surface-normal sign in Eq. C5 (opposite of SS18 Eq. 7).

For `θ_incl = 0` (pole-on view) both conventions give `(0, 0, 1)`; they
diverge only as soon as the rotation axis tilts away from the line of
sight. Mismatches between the convention chosen here and the convention
used for the [Stokes rotation](@ref `StokesRotation.jl`) will silently
flip the sign of the disk-integrated `Q`, `U` outputs — pin the choice
once at model construction time and propagate it through both modules.
"""
@inline function viewing_direction(θ_incl::Real, convention::StokesConvention)
    s, c = sincos(θ_incl)
    sgn = convention === SS18_BD ? -one(s) : one(s)
    return (sgn * s, zero(s), c)
end

"""
    cos_view_angle(lat::Real, lon::Real, η::Real, θ_incl::Real) -> Real

Local view zenith cosine `cos θ_v,ij` at parametric latitude `lat`,
longitude `lon` (both radians) on a unit oblate spheroid with polar
flattening `η ∈ [0, 1)`, viewed from inclination `θ_incl` (radians).

# Applicability — SS18 (BD thermal) AND SWJ21 (exoplanet reflected)

This formula is **convention-independent**. The same expression
`(+f cLAT sIncl cLON + sLAT cIncl) / D` arises from `n̂ · v̂` in
EITHER convention, because both n̂ and v̂ have their in-plane sign
flipped between SS18 and SWJ21 — the two flips cancel in the dot
product. So no `convention` argument is needed here. Compare:

  * SS18 Eq. 8: same formula, derived with SS18-inward n̂ and SS18
    v̂_g = (−sin θ_incl, 0, cos θ_incl).
  * SWJ21 Eq. C7: same formula, derived with SWJ21-outward n̂ and
    SWJ21 v̂_g = (+sin θ_incl, 0, cos θ_incl).


```
                (1−η) cos LAT sin θ_incl cos LON + sin LAT cos θ_incl
cos θ_v,ij = ───────────────────────────────────────────────────────
                            √(sin² LAT + (1−η)² cos² LAT)
```

This is SS18 Eq. 8 / SWJ21 Eq. C7 (the SWJ21 form swaps the (LAT, LON)
*labels* relative to SS18 but the math is the same up to that
relabelling; we use the SS18 ordering — `LAT = parametric latitude`,
`LON = azimuth around rotation axis`).

`cos θ_v ≥ 0` corresponds to surface points on the visible hemisphere;
`cos θ_v < 0` is the unobserved far side (radiance there is set to zero
in the disk-integration step).

# Sphere limit

For `η = 0` reduces to `cos LAT sin θ_incl cos LON + sin LAT cos θ_incl`,
which is the standard spherical-geometry dot product `n̂ · v̂` with
`n̂ = (cos LAT cos LON, cos LAT sin LON, sin LAT)` and
`v̂ = (sin θ_incl, 0, cos θ_incl)` (the *positive*-sign convention; the
SS18 surface-normal has the negative-sign mirror of this, and the
SS18 viewing direction has the negative `x̂` sign as well — the two
negatives cancel and Eq. 8 comes out with positive cross-term).
"""
@inline function cos_view_angle(lat::Real, lon::Real, η::Real, θ_incl::Real,
                                 φ_pl::Real = zero(typeof(float(θ_incl))))
    # Tidally-locked / fixed-observer convention: body coords have
    # substellar at LON = π (always). The body rotates in inertial space
    # with orbital phase φ_pl, so n̂ expressed in the global frame picks
    # up a (LON − φ_pl) offset. The fixed inertial observer v̂_global =
    # (sin θ_incl, 0, cos θ_incl) then has dot product
    #   cos θ_v = v̂ · n̂_g = (f cLAT sIncl cos(LON − φ_pl) + sLAT cIncl) / D
    # SS18 thermal callers (no source, no φ_pl) get the legacy
    # cos LON form via the default `φ_pl = 0`.
    sLAT, cLAT = sincos(lat)
    cLON_pl = cos(lon - φ_pl)
    sIncl, cIncl = sincos(θ_incl)
    f = one(η) - η
    D = sqrt(sLAT * sLAT + f * f * cLAT * cLAT)
    return (f * cLAT * sIncl * cLON_pl + sLAT * cIncl) / D
end

"""
    cos_solar_zenith(lat::Real, lon::Real, η::Real, φ_pl::Real) -> Real

# Applicability — SWJ21 (exoplanet reflectance) ONLY

This function presupposes a directed incident solar/stellar
beam — there is no such direction in the SS18 BD thermal-emission
case, so the function MUST NOT be called from an SS18 disk-integration
pipeline. (No `convention` argument exists; the formula is meaningful
only in SWJ21 context.)

---

Local solar zenith cosine `cos θ_s,ij` for the directly-imaged exoplanet
stellar-illumination case in the tidally locked body frame:

```
               −(1−η) cos LON cos LAT
cos θ_s,ij = ─────────────────────────────────
                √(sin² LAT + (1−η)² cos² LAT)
```

The legacy function name refers to the direction toward the star. For the
incoming propagation direction, the same positive cosine is measured from
the inward normal (solar nadir), not from the outward zenith. Do not negate
this cosine or replace the angle passed as vSmartMOM `sza` by its supplement.

The substellar longitude is fixed at `LON = π`.  The `φ_pl` argument is
kept for call-site compatibility, but the orbital phase enters the
observer direction through [`cos_view_angle`](@ref), not the solar
zenith angle.  At edge-on viewing, the physical phase angle is
`α = π - φ_pl`, so `φ_pl = π` is full phase and `φ_pl = 0` is new phase.

The illumination criterion is `cos θ_s,ij ≥ 0` (the surface point is on
the lit hemisphere); combined with `cos_view_angle ≥ 0` it picks out the
"crescent" of pixels that contribute to the disk integral.

The star lies at fixed body longitude π. Orbital phase changes the observer
direction, not the direction toward the star in these body coordinates.
"""
@inline function cos_solar_zenith(lat::Real, lon::Real, η::Real,
                                   _φ_pl::Real = zero(typeof(float(η))))
    # Tidally-locked convention: substellar is FIXED at body-LON = π
    # for all orbital phases φ_pl. The body's frame is invariant under
    # tidal lock, so cos θ_s is purely a function of (LAT, LON, η):
    #   cos θ_s = −f cLAT cos LON / D     (no φ_pl)
    # The `φ_pl` argument is kept in the signature for back-compat
    # with old call sites; it is intentionally unused — substellar
    # never moves in body coords. (Pre-2026-05-22 builds used
    # `cos(LON − φ_pl)` here under the now-superseded "body-rotating"
    # interpretation; the rotation moved to `cos_view_angle` and
    # `stokes_rotation_angles` instead — where it belongs.)
    sLAT, cLAT = sincos(lat)
    cLON = cos(lon)
    f = one(η) - η
    D = sqrt(sLAT * sLAT + f * f * cLAT * cLAT)
    return -f * cLON * cLAT / D
end

"""
    cos_relative_azimuth(lat, lon, η, θ_incl, φ_pl) -> Real

# Applicability — SWJ21 (exoplanet reflectance) ONLY

Uses the local horizontal projection of the incoming stellar propagation
direction, not the direction pointing back toward the star. No SS18
thermal analogue exists.

---

Cosine of the RT relative azimuth `Δφ_ij`:

```
              sin θ_incl cos φ_pl + cos θ_s,ij cos θ_v,ij
cos Δφ_ij = ────────────────────────────────────────────
                      sin θ_s,ij sin θ_v,ij
```
Here `μ0 = n̂⋅ŝ` is positive for illumination, with outward normal `n̂`
and direction `ŝ` toward the star. The incoming ray is `k̂ = −ŝ`.
Consequently `cos Δφ = k̂_⊥⋅v̂_⊥/(|k̂_⊥||v̂_⊥|)`. Full-phase alignment
has `Δφ = π`, not zero, away from the degenerate vertical ray.
Star and viewer on opposite sides of the local zenith in the principal
plane have `Δφ = 0`. This does not by itself imply exact forward scattering.

# Edge cases

If a horizontal projection vanishes exactly, azimuth is undefined and a
canonical zero is returned. This is not an unphysical pixel to discard.
Full/new-phase limits follow the same projected-vector rule. See `relative_azimuth` for
the signed convention.
"""
@inline function cos_relative_azimuth(lat::Real, lon::Real, η::Real,
                                       θ_incl::Real, φ_pl::Real)
    return first(_rt_relative_azimuth_components(lat, lon, η, θ_incl, φ_pl))
end

"""
    sin_relative_azimuth(lat, lon, η, θ_incl, φ_pl) -> Real

# Applicability — SWJ21 (exoplanet reflectance) ONLY

Companion to [`cos_relative_azimuth`](@ref) — both require a directed
source and have no SS18 BD analogue.

---

Signed sine of the relative azimuth `Δφ_ij`. Combined with
[`cos_relative_azimuth`](@ref) gives signed `Δφ ∈ [-π, π]` via
`atan(sin_Δφ, cos_Δφ)`, suitable for `vaz` input to vSmartMOM.

The outward-normal convention is
`sin Δφ = n̂ · (ŝ × v̂) / (sin θ_s · sin θ_v)`.
All three vectors must be expressed in the same body frame. This retains
the established edge-on sign used by the vSmartMOM coupling.
"""
@inline function sin_relative_azimuth(lat::Real, lon::Real, η::Real,
                                       θ_incl::Real, φ_pl::Real)
    return last(_rt_relative_azimuth_components(lat, lon, η, θ_incl, φ_pl))
end

@inline function _rt_relative_azimuth_components(lat::Real, lon::Real, η::Real,
                                                θ_incl::Real, φ_pl::Real)
    sIncl, cIncl = sincos(θ_incl)
    sφ, cφ = sincos(φ_pl)
    sLAT, cLAT = sincos(lat)
    sLON, cLON = sincos(lon)
    f = one(η) - η
    D = sqrt(sLAT * sLAT + f * f * cLAT * cLAT)
    nx, ny, nz = f * cLAT * cLON / D, f * cLAT * sLON / D, sLAT / D
    vx, vy, vz = sIncl * cφ, sIncl * sφ, cIncl
    μ = nx * vx + ny * vy + nz * vz
    if abs(nx) ≥ one(nx) || abs(μ) ≥ one(μ)
        return (one(μ), zero(μ))
    end
    # Dot and triple products share the body frame and the same denominator.
    cnum = vx - nx * μ
    snum = ny * vz - nz * vy
    scale = hypot(cnum, snum)
    iszero(scale) && return (one(scale), zero(scale))
    return (cnum / scale, snum / scale)
end

"""
    relative_azimuth(lat, lon, η, θ_incl, φ_pl) -> Real

# Applicability — SWJ21 (exoplanet reflectance) ONLY

Same as [`cos_relative_azimuth`](@ref) / [`sin_relative_azimuth`](@ref):
no SS18 analogue (no directed source).

---

Signed relative azimuth `Δφ ∈ [-π, π]` between the locally-projected
viewing and stellar directions. Convenience wrapper that combines
[`cos_relative_azimuth`](@ref) and [`sin_relative_azimuth`](@ref) via
`atan(sin_Δφ, cos_Δφ)`. Use this — not `acos(cos_Δφ)` — whenever you
need to feed `vaz` into a vector-RT solver whose Stokes `U` flips
sign across the meridian (which is essentially all of them).
"""
@inline function relative_azimuth(lat::Real, lon::Real, η::Real,
                                   θ_incl::Real, φ_pl::Real)
    c, s = _rt_relative_azimuth_components(lat, lon, η, θ_incl, φ_pl)
    return atan(s, c)
end
