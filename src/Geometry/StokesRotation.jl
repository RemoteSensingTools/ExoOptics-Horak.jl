#=
============================================================================
StokesRotation — local-↔-global Stokes-frame rotation per disk pixel
============================================================================

The Hovenier rotation maps the local viewing meridian (surface normal,
observer) to the global meridian (rotation axis, observer). Both implemented
conventions compute single-angle cos(beta), sin(beta), then return the
double-angle parameters required by the Stokes rotation. Do not apply the
double-angle identities a second time to this function's result.

SWJ21_EXO uses the star-aligned body longitude lon-phi_pl in the viewing
geometry. SS18_BD retains its legacy pole-on reference. The convention and
coordinate frame must agree with ViewingFrame.jl. The numerical formulas
below, rather than a presumed uniform Q/U sign change, define this mapping.

References: Hovenier (1969), Sanghavi & Shporer (2018), and Sanghavi,
West & Jiang (2021), Appendix C. The returned matrix acts on outgoing
Stokes values. It does not specify incident stellar-polarization transport.
============================================================================
=#

"""
    StokesConvention

Select the implemented SS18_BD or SWJ21_EXO coordinate/rotation convention.
The reflected-light spherical driver uses SWJ21_EXO. This enum does not
select a radiation source, body shape or thermal-emission calculation.
"""
@enum StokesConvention SS18_BD SWJ21_EXO

"""
    stokes_rotation_angles(lat::Real, lon::Real, η::Real, θ_incl::Real,
                            convention::StokesConvention, phi_pl=0)

Return `(cos 2β_g, sin 2β_g)` — the Hovenier double-angle rotation
parameters at parametric (`lat`, `lon`) on a unit oblate spheroid with
polar flattening `η`, viewed from inclination `θ_incl`.

All input angles are radians. Set f=1-eta and ell=lon-phi_pl for SWJ21_EXO,
or ell=lon for SS18_BD. Except for the retained SS18 pole-on branch,

    cos(beta) = (sin(theta_incl) sin(lat)
                 - f cos(lat) cos(ell) cos(theta_incl)) / Dprime
    sin(beta) = f cos(lat) sin(ell) / Dprime
    Dprime^2 = f^2 cos(lat)^2 (1-sin(theta_incl)^2 cos(ell)^2)
               + sin(lat)^2 sin(theta_incl)^2
               - f/2 sin(2lat) sin(2theta_incl) cos(ell)

The result is `(2cos(beta)^2-1, 2sin(beta)cos(beta))`, not the single-angle
pair. Dprime is the rotation denominator, not the surface-normal magnitude.
An exactly degenerate local meridian returns the existing identity choice.
At a pole-on view the projected rotation axis itself is undefined, so the
chosen coordinate limit is a reference-frame convention, not extra physics.
"""
function stokes_rotation_angles(lat::Real, lon::Real, η::Real, θ_incl::Real,
                                 convention::StokesConvention,
                                 φ_pl::Real = zero(typeof(float(θ_incl))))
    sLAT, cLAT = sincos(lat)
    sIncl, cIncl = sincos(θ_incl)
    f = one(η) - η

    # The viewing meridian uses body longitude relative to the observer.
    lon_eff = convention === SWJ21_EXO ? lon - φ_pl : lon
    sLON, cLON = sincos(lon_eff)

    # Squared rotation denominator, distinct from the normal magnitude.
    Dp² = f * f * cLAT * cLAT * (one(η) - sIncl * sIncl * cLON * cLON) +
          sLAT * sLAT * sIncl * sIncl -
          (f / 2) * sin(2 * lat) * sin(2 * θ_incl) * cLON
    Dp = sqrt(Dp²)

    if convention === SWJ21_EXO
        if Dp² == zero(Dp²)
            return (one(cLAT), zero(cLAT))
        end
        cβ = (sIncl * sLAT - f * cLAT * cLON * cIncl) / Dp
        sβ = (f * cLAT * sLON) / Dp
        return (2 * cβ * cβ - one(cβ), 2 * sβ * cβ)
    end

    # Retain the existing SS18 pole-on reference-direction limit.
    if abs(sIncl) < 100 * eps(typeof(sIncl))
        if Dp² == zero(Dp²)
            return (one(cLAT), zero(cLAT))
        end
        cβ_pole = (cIncl * f * cLAT * cLON) / Dp
        sβ_pole = -(f * cLAT * sLON) / Dp
        return (2 * cβ_pole * cβ_pole - one(cβ_pole),
                2 * sβ_pole * cβ_pole)
    end

    cβ = (sIncl * sLAT - f * cLAT * cLON * cIncl) / Dp
    sβ = (f * cLAT * sLON) / Dp
    return (2 * cβ * cβ - one(cβ), 2 * sβ * cβ)
end

"""
    hovenier_rotation(cos_2β::Real, sin_2β::Real; n_stokes::Integer = 4)
        -> Matrix

Build the Hovenier (1969) Stokes-rotation matrix `L(β)` from its
double-angle parameters, sized to `n_stokes`:

  * `n_stokes = 1` (Stokes_I)     → `[1.0;;]` (1×1; trivial)
  * `n_stokes = 3` (Stokes_IQU)   → 3×3 with the `(Q, U)` 2×2 sub-block
  * `n_stokes = 4` (Stokes_IQUV)  → SS18 Eq. 11:

        ⎡ 1     0          0          0 ⎤
        ⎢ 0   cos 2β    sin 2β       0 ⎥
        ⎢ 0  −sin 2β    cos 2β       0 ⎥
        ⎣ 0     0          0          1 ⎦

`I` and `V` are unaffected by the rotation (the rotation is purely in
the linear-polarisation `(Q, U)` plane). `L(0) = I_{n_stokes}` and
`L(β + π) = L(β)` (the double-angle functions are π-periodic in `β`).

The matrix builder allocates. A disk loop can instead apply the same
two-by-two `(Q,U)` block directly to each outgoing spectrum.
"""
function hovenier_rotation(cos_2β::Real, sin_2β::Real; n_stokes::Integer = 4)
    n_stokes ∈ (1, 3, 4) ||
        throw(ArgumentError("n_stokes must be 1, 3, or 4 (got $n_stokes)"))
    T = promote_type(typeof(cos_2β), typeof(sin_2β), Float64)
    L = Matrix{T}(undef, n_stokes, n_stokes)
    fill!(L, zero(T))
    @inbounds begin
        L[1, 1] = one(T)
        if n_stokes >= 3
            L[2, 2] =  T(cos_2β)
            L[2, 3] =  T(sin_2β)
            L[3, 2] = -T(sin_2β)
            L[3, 3] =  T(cos_2β)
        end
        if n_stokes == 4
            L[4, 4] = one(T)
        end
    end
    return L
end
