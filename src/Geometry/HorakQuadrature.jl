#=
============================================================================
HorakQuadrature — sphere-only crescent cubature after Horak (1950)
============================================================================

Horak rewrites the disk flux integral over the lit-and-visible crescent
of a SPHERE into fixed integration limits.  This implementation is
sphere-only: on an oblate body the surface normal, radius vector,
latitude parameter, and area Jacobian no longer coincide and require a
separate derivation.  For phase angle alpha (star-planet-observer angle),

    mu  = sin(eta) cos(zeta)
    mu0 = sin(eta) cos(zeta - alpha)

where mu is the local viewing cosine and mu0 is the local solar cosine.
The disk-flux integral contains the observer projection mu explicitly:

    integral I(mu0, mu, dphi) * mu * dA.

The Horak change of variables is

    psi = cos(eta)
    v   = sin(zeta)
    v   = ((1 + cos(alpha)) / 2) * xi + ((1 - cos(alpha)) / 2)

which gives

    integral = ((1 + cos(alpha)) / 2)
               * int_-1^1 sqrt(1 - psi^2) dpsi
               * int_-1^1 dxi I(mu0, mu, dphi).

The sqrt-weighted psi integral is evaluated with a Chebyshev-U rule;
the xi integral is evaluated with Gauss-Legendre.  These final Horak
weights already include the area Jacobian and observer projection.
They are NOT chart-space surface-area weights and must not be fed into
`pixel_iterator(::AbstractDiskQuadrature)` without changing that API's
meaning.
============================================================================
=#

"""
    HorakCrescentQuadrature(alpha, n = 6; normalized = true)

Sphere-only lit-crescent cubature from Horak (1950), Section IV.
`alpha` is the physical phase angle in radians (`0` at full phase,
`pi` at new phase) and `n` gives an `n x n` product rule. The default
`n = 6` uses 36 disk points at every phase. Horak's original 16-point
rule remains available by explicitly requesting `n = 4`. Larger values
are useful for convergence checks; the default is not an accuracy guarantee.

When `normalized = true`, node weights include the same sphere-limit
normalization used by `disk_integrate`, namely `1 / (2pi)`.  Set it to
`false` to reproduce Horak's unnormalized `j(alpha) / F` values.
"""
struct HorakCrescentQuadrature
    alpha::Float64
    n::Int
    psi_nodes::Vector{Float64}
    psi_weights::Vector{Float64}
    xi_nodes::Vector{Float64}
    xi_weights::Vector{Float64}
    normalized::Bool
end

function HorakCrescentQuadrature(alpha::Real, n::Integer = 6;
                                  normalized::Bool = true)
    n >= 1 || throw(ArgumentError("Horak order n must be >= 1, got $n"))
    alpha_f = Float64(alpha)
    if !(0.0 <= alpha_f < Float64(pi))
        throw(ArgumentError(
            "Horak alpha must satisfy 0 <= alpha < pi for a non-empty crescent, got $alpha"))
    end
    psi, wpsi = _chebyshev_u_rule(Int(n))
    xi, wxi = gausslegendre(Int(n))
    return HorakCrescentQuadrature(alpha_f, Int(n), psi, wpsi, xi, wxi,
                                   normalized)
end

"""
    HorakCrescentNode

One Horak cubature node mapped to the ExoOptics sphere geometry.
`weight` is the final disk-integration weight for a local reflected
intensity.  `mu` and `mu0` are supplied separately so callers can set
vSmartMOM's local `vza`/`sza` and can explicitly decide whether the
incident projection is already present in the local RT output.

The fields `x_H`, `y_H`, `z_H` are the node normal in Horak's temporary
phase frame.  The fields `nx`, `ny`, `nz` are the same unit normal after
rotation into the ExoOptics planet/body frame.  For a sphere, this normal
also defines `(lat, lon)`.  Do not reuse that last step for oblate bodies
without re-deriving the surface-coordinate and area-weight mapping.
"""
struct HorakCrescentNode
    k::Int
    lat::Float64
    lon::Float64
    weight::Float64
    mu::Float64
    mu0::Float64
    psi::Float64
    xi::Float64
    zeta::Float64
    alpha::Float64
    x_H::Float64
    y_H::Float64
    z_H::Float64
    nx::Float64
    ny::Float64
    nz::Float64
end

function _chebyshev_u_rule(n::Int)
    nodes = Vector{Float64}(undef, n)
    weights = Vector{Float64}(undef, n)
    denom = n + 1
    @inbounds for i in 1:n
        theta = i * pi / denom
        nodes[i] = cos(theta)
        weights[i] = (pi / denom) * sin(theta)^2
    end
    return nodes, weights
end

"""
    horak_nodes(q::HorakCrescentQuadrature;
                theta_incl = pi / 2, phi_pl = pi - q.alpha)

Return the Horak cubature nodes mapped onto the ExoOptics body-coordinate
convention for a sphere at arbitrary observer inclination:

    s_body = ( 1, 0, 0)                       # incoming ray, star -> planet
    k_body = (-1, 0, 0)                       # planet -> star
    v_body = (sin(theta_incl) cos(phi_pl),
              sin(theta_incl) sin(phi_pl),
              cos(theta_incl))               # planet -> observer

The quadrature's `q.alpha` must match the physical phase angle

    cos(alpha) = k_body ⋅ v_body
               = -sin(theta_incl) cos(phi_pl).

The legacy edge-on mapping is recovered by the default
`theta_incl = pi / 2`, `phi_pl = pi - q.alpha`:

    lat = asin(psi)
    lon = phi_pl + zeta

This mapping is intentionally sphere-only.  Oblate bodies require a
separate derivation of the surface-coordinate conversion and Jacobian in
Horak's intensity-equator coordinates.
"""
function horak_nodes(q::HorakCrescentQuadrature;
                     theta_incl::Real = pi / 2,
                     phi_pl::Real = pi - q.alpha)
    basis = _horak_body_basis(q.alpha, theta_incl, phi_pl)
    ca = cos(q.alpha)
    sa = sin(q.alpha)
    v_scale = (1 + ca) / 2
    v_shift = (1 - ca) / 2
    weight_scale = q.normalized ? v_scale / (2pi) : v_scale
    nodes = HorakCrescentNode[]
    sizehint!(nodes, q.n * q.n)
    k = 0
    @inbounds for i in eachindex(q.psi_nodes)
        psi = q.psi_nodes[i]
        sin_eta = sqrt(max(0.0, 1 - psi * psi))
        for j in eachindex(q.xi_nodes)
            xi = q.xi_nodes[j]
            v = v_scale * xi + v_shift
            v = clamp(v, -1.0, 1.0)
            cos_zeta = sqrt(max(0.0, 1 - v * v))
            zeta = asin(v)
            x_H = sin_eta * cos_zeta
            y_H = sin_eta * v
            z_H = psi
            nx = x_H * basis.e1[1] + y_H * basis.e2[1] + z_H * basis.e3[1]
            ny = x_H * basis.e1[2] + y_H * basis.e2[2] + z_H * basis.e3[2]
            nz = x_H * basis.e1[3] + y_H * basis.e2[3] + z_H * basis.e3[3]
            lat = asin(clamp(nz, -1.0, 1.0))
            lon = atan(ny, nx)
            mu = x_H
            mu0 = x_H * ca + y_H * sa
            # Roundoff at the crescent boundary can make tiny negative
            # values; Horak nodes should lie strictly inside for alpha < pi.
            mu = max(mu, 0.0)
            mu0 = max(mu0, 0.0)
            k += 1
            push!(nodes, HorakCrescentNode(
                k, lat, lon,
                weight_scale * q.psi_weights[i] * q.xi_weights[j],
                mu, mu0, psi, xi, zeta, q.alpha,
                x_H, y_H, z_H, nx, ny, nz))
        end
    end
    return nodes
end

"""
    horak_nodes_sphere_general(theta_incl, phi_pl, n = 6; normalized = true)

Construct Horak's sphere-only crescent quadrature for the physical phase
angle implied by `theta_incl` and `phi_pl`, then return the nodes mapped
to ExoOptics body-frame `(lat, lon)`.

This is the preferred entry point for arbitrary-inclination reflected-light
disk integration on spherical planets.  It deliberately rejects oblate use
by construction; there is no `eta` argument because the oblate Jacobian has
not been derived.
"""
function horak_nodes_sphere_general(theta_incl::Real, phi_pl::Real,
                                    n::Integer = 6;
                                    normalized::Bool = true)
    alpha = _horak_phase_angle(theta_incl, phi_pl)
    q = HorakCrescentQuadrature(alpha, n; normalized = normalized)
    return horak_nodes(q; theta_incl = theta_incl, phi_pl = phi_pl)
end

function _horak_phase_angle(theta_incl::Real, phi_pl::Real)
    sθ = sin(Float64(theta_incl))
    cφ = cos(Float64(phi_pl))
    return acos(clamp(-sθ * cφ, -1.0, 1.0))
end

function _horak_body_basis(alpha::Real, theta_incl::Real, phi_pl::Real)
    α = Float64(alpha)
    θ = Float64(theta_incl)
    φ = Float64(phi_pl)
    expected = _horak_phase_angle(θ, φ)
    if abs(expected - α) > 1000 * eps(Float64) * max(1.0, abs(α))
        throw(ArgumentError(
            "Horak quadrature alpha=$(α) does not match theta_incl=$(θ), " *
            "phi_pl=$(φ); expected physical alpha=$(expected)"))
    end

    sθ, cθ = sincos(θ)
    sφ, cφ = sincos(φ)
    cosα = cos(α)
    sinα = sqrt(max(0.0, 1 - cosα * cosα))
    e1 = (sθ * cφ, sθ * sφ, cθ)

    if sinα > 100 * eps(Float64)
        e2 = ((-1.0 - cosα * e1[1]) / sinα,
              (      - cosα * e1[2]) / sinα,
              (      - cosα * e1[3]) / sinα)
        e3 = _cross3(e1, e2)
        return (e1 = e1, e2 = e2, e3 = e3)
    end

    # Full phase has no unique phase-plane normal.  Pin +z_H to the
    # projected body north axis, with +y_body as a fallback for pole-on
    # full phase.  New phase has zero lit-visible area and is rejected by
    # HorakCrescentQuadrature before this point for exact alpha=pi.
    cosα >= 0 ||
        throw(ArgumentError(
            "Horak phase plane is degenerate near alpha=pi; got alpha=$(α)"))
    e3 = _projected_unit((0.0, 0.0, 1.0), e1)
    if e3 === nothing
        e3 = _projected_unit((0.0, 1.0, 0.0), e1)
    end
    e3 === nothing &&
        throw(ArgumentError("Could not construct a full-phase Horak basis"))
    e2 = _cross3(e3, e1)
    return (e1 = e1, e2 = e2, e3 = e3)
end

@inline _dot3(a, b) = a[1] * b[1] + a[2] * b[2] + a[3] * b[3]

@inline function _cross3(a, b)
    return (a[2] * b[3] - a[3] * b[2],
            a[3] * b[1] - a[1] * b[3],
            a[1] * b[2] - a[2] * b[1])
end

function _projected_unit(candidate, axis)
    d = _dot3(candidate, axis)
    p = (candidate[1] - d * axis[1],
         candidate[2] - d * axis[2],
         candidate[3] - d * axis[3])
    n = sqrt(_dot3(p, p))
    n > 100 * eps(Float64) || return nothing
    return (p[1] / n, p[2] / n, p[3] / n)
end

"""
    horak_lambert_phase(alpha, n = 6; normalized = false)

Numerically integrate Lambert's reflected-intensity law `I = mu0` with
Horak's `n x n` cubature.  With `normalized = false`, this reproduces
Horak's Table 3 scale.  With `normalized = true`, it matches
ExoOptics' sphere-limit disk-integrated flux normalization.
"""
function horak_lambert_phase(alpha::Real, n::Integer = 6;
                              normalized::Bool = false)
    q = HorakCrescentQuadrature(alpha, n; normalized = normalized)
    return sum(node.weight * node.mu0 for node in horak_nodes(q))
end

"""
    horak_lambert_phase_exact(alpha; normalized = false)

Analytic Lambert-sphere flux phase integral:

    (2/3) * (sin(alpha) + (pi - alpha) * cos(alpha)).

The normalized form divides by `2pi` to match `disk_integrate`.
"""
function horak_lambert_phase_exact(alpha::Real; normalized::Bool = false)
    a = Float64(alpha)
    val = (2 / 3) * (sin(a) + (pi - a) * cos(a))
    return normalized ? val / (2pi) : val
end
