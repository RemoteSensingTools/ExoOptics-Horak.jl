function _horak_incident_snapshot(model, local_incident_stokes, count)
    RT = vSmartMOM.CoreRT
    FT = RT.float_type(model)
    ns = RT.polarization_type(model).n
    ns in (1,3,4) || throw(ArgumentError(
        "disk-frame rotation requires Stokes I, IQU or IQUV, not an IQ-only model"))
    local_incident_stokes isa AbstractArray{FT,3} || throw(ArgumentError(
        "supply a three-dimensional local incident Stokes array in the model float type"))
    size(local_incident_stokes) == (ns,length(model.wavenumber_cm1),count) ||
        throw(ArgumentError("incident Stokes dimensions must be (nStokes,nSpec,nHorakNodes)"))
    beams = Array(local_incident_stokes)
    all(isfinite,beams) || throw(ArgumentError("incident Stokes values must be finite"))
    for k in axes(beams,3), j in axes(beams,2)
        intensity = beams[1,j,k]
        intensity > 0 || throw(ArgumentError(
            "incident intensity must be positive to define reflectance"))
        intensity == beams[1,j,1] || throw(ArgumentError(
            "incident spectral intensity must be the same at every disk node"))
        polarized = foldl(hypot,@view(beams[2:end,j,k]);init=zero(FT))
        polarized <= intensity || throw(ArgumentError(
            "incident polarization amplitude cannot exceed intensity"))
    end
    # RT is linear in the incident Stokes irradiance. Normalize before solving
    # so a large/small dimensional stellar flux does not overflow/underflow RT.
    for k in axes(beams,3), j in axes(beams,2)
        intensity = beams[1,j,k]
        for s in axes(beams,1)
            original = beams[s,j,k]
            normalized = original/intensity
            original == 0 || normalized != 0 || throw(ArgumentError(
                "a nonzero normalized incident Stokes component underflows"))
            beams[s,j,k] = normalized
        end
        foldl(hypot,@view(beams[2:end,j,k]);init=zero(FT)) <= one(FT) ||
            throw(ArgumentError("normalized incident polarization is not physical in the model precision"))
    end
    return beams
end

"""
    _homogeneous_horak_reflectance(model; theta_incl, phi_pl,
                                   local_incident_stokes, n=6)

Internal CPU calculation for reflected light from one homogeneous sphere.
The validated supplied-column model owns all gas/particle optical properties
and its Lambertian surface. A single deep snapshot of that model is shared
read-only by all local geometry views. There is no per-node atmosphere or
optics callback, thermal source, Raman redistribution or oblate geometry.

`theta_incl` and `phi_pl` are radians. The phase satisfies
`cos(alpha) = -sin(theta_incl)*cos(phi_pl)`, with `0 <= alpha < pi`.
The star-aligned body frame is a coordinate choice for a homogeneous sphere,
not a physical tidal-locking assumption.

The REQUIRED `local_incident_stokes` array has dimensions
`(nStokes,nSpec,n*n)` in `horak_nodes` order, the model float type and the
native incident local RT frame. It must represent a positive, spatially
uniform spectral intensity. Polarized components are explicitly supplied
in each node's local frame. No global stellar-polarization transport or
unpolarized-only public restriction is inferred by this internal interface.

Return a named tuple containing `reflectance`, with rows I, Q, U (and V
if present), and explicit geometry/frame/precision metadata. The sum is

    reflectance = sum_k W_k L_k S_up_k / E_incident

using RAW Horak weights. These already contain the viewing projection.
The native local RT already contains the incident projection, so no extra
mu0 is applied. Source normalization uses RT linearity, not an assumed
physical stellar irradiance. For an unpolarized source the intensity is
`Ag*Phi`, and a white atmosphere-free Lambert sphere has I(0)=2/3 in the
converged quadrature limit. No numerical white-disk calibration is applied.

Outgoing Stokes values use the existing SWJ21 rotation-axis meridian and
its existing degenerate/pole-on reference choices, not a new scattering-plane
output convention. Horak geometry and accumulation retain Float64 precision
even when local RT uses Float32. This does not improve local RT accuracy.

This is not a qualified public release entry point. Global incident-frame
handling, physical spectroscopy/particles, installation and accuracy gates
remain separate. It does not alter archived research drivers or results.
"""
function _homogeneous_horak_reflectance(model::_ResolvedColumnModel;
        theta_incl, phi_pl, local_incident_stokes, n=6)
    n isa Integer && !(n isa Bool) && 1 <= n <= isqrt(typemax(Int)) ||
        throw(ArgumentError("Horak order must be a positive integer with representable n*n"))
    for (name,value) in (("theta_incl",theta_incl),("phi_pl",phi_pl))
        value isa Real && !(value isa Bool) && isfinite(value) ||
            throw(ArgumentError("$name must be a finite real angle in radians"))
    end
    0 <= theta_incl <= pi || throw(ArgumentError("theta_incl must lie in [0,pi] radians"))
    theta,phi = Float64(theta_incl),Float64(phi_pl)
    isfinite(theta) && isfinite(phi) || throw(ArgumentError(
        "angles must remain finite in Horak geometry precision"))
    alpha = acos(clamp(-sin(theta)*cos(phi),-1.,1.))
    quadrature = HorakCrescentQuadrature(alpha,Int(n);normalized=false)
    nodes = horak_nodes(quadrature;theta_incl=theta,phi_pl=phi)
    beams = _horak_incident_snapshot(model,local_incident_stokes,length(nodes))
    owned = deepcopy(model)
    RT = vSmartMOM.CoreRT
    FT = RT.float_type(owned)
    ns = RT.polarization_type(owned).n
    IT = promote_type(FT,typeof(first(nodes).weight))
    reflected = zeros(IT,ns,length(owned.wavenumber_cm1))
    for node in nodes
        node.mu > 0 && node.mu0 > 0 || throw(ArgumentError(
            "Horak node lies on/beyond the horizon, no node is silently dropped"))
        angles = (sza=acosd(node.mu0),vza=[acosd(node.mu)],
            vaz=[rad2deg(relative_azimuth(node.lat,node.lon,0.,theta,phi))])
        source = RT.SolarBeam(F₀=copy(@view beams[:,:,node.k]))
        local_model = _resolved_column_geometry(owned;angles...,sources=source)
        outgoing = RT.rt_run_toa(local_model)
        size(outgoing) == (1,ns,length(owned.wavenumber_cm1)) && all(isfinite,outgoing) ||
            error("native TOA result has inconsistent shape or nonfinite values")
        c2,s2 = stokes_rotation_angles(node.lat,node.lon,0.,theta,SWJ21_EXO,phi)
        isfinite(c2) && isfinite(s2) || error("nonfinite outgoing Stokes rotation")
        for j in axes(reflected,2)
            reflected[1,j] += node.weight*outgoing[1,1,j]
            if ns >= 3
                q,u = outgoing[1,2,j],outgoing[1,3,j]
                reflected[2,j] += node.weight*(c2*q+s2*u)
                reflected[3,j] += node.weight*(-s2*q+c2*u)
            end
            if ns == 4
                reflected[4,j] += node.weight*outgoing[1,4,j]
            end
        end
    end
    all(isfinite,reflected) || error("nonfinite integrated reflectance")
    return (reflectance=reflected,wavenumber_cm1=copy(owned.wavenumber_cm1),
        alpha=alpha,theta_incl=theta,phi_pl=phi,horak_order=Int(n),
        node_count=length(nodes),rt_float_type=FT,integration_float_type=IT,
        normalization=:AgPhi,output_stokes_frame=:SWJ21_rotation_axis_meridian,
        incident_stokes_frame=:native_local_per_node)
end
