"""
    reflected_stokes(column, absorption, rayleigh; phase_deg, gravity_ms2,
                     surface_albedo, particles=(), horak_order=6, nstreams=nothing)

Compute CPU Float64 reflected Stokes (I, Q, U, V) on a homogeneous Lambertian
sphere with one unpolarized incident beam. Phase is in [0,180) degrees, along
the documented edge-on phase convention. The output (4, nWavenumbers) uses
the rotation-axis meridian frame and geometric reflectance I = A_g * Phi.

Supply validated layer cross sections and, optionally, final particle optical
properties on this exact atmosphere and grid. This call does not calculate
gas absorption, select opacity data, add emission, truncate phase functions,
or infer cloud properties. The default stream count is the greater of eight
and the count needed to represent every supplied phase coefficient. It is not
a convergence claim. Supply a higher count or Horak order for a convergence check.
"""
function reflected_stokes(column::PrescribedAtmosphere, absorption::ColumnAbsorption,
        rayleigh::ColumnRayleigh; phase_deg, gravity_ms2, surface_albedo,
        particles=(), horak_order=6, nstreams=nothing)
    for (name,x) in (("phase_deg",phase_deg),("surface_albedo",surface_albedo),
                     ("gravity_ms2",gravity_ms2))
        x isa Real && !(x isa Bool) && isfinite(x) ||
            throw(ArgumentError("$name must be a finite real value"))
    end
    0 <= Float64(phase_deg) < 180 || throw(ArgumentError("phase_deg must be in [0,180)"))
    0 <= surface_albedo <= 1 || throw(ArgumentError("surface_albedo must be in [0,1]"))
    0 < Float64(gravity_ms2) < Inf || throw(ArgumentError("gravity_ms2 must be positive and finite"))
    horak_order isa Integer && !(horak_order isa Bool) && 1<=horak_order<=isqrt(typemax(Int)) ||
        throw(ArgumentError("horak_order must be a positive integer with representable square"))
    particles isa Union{Tuple,AbstractVector} && all(p->p isa ColumnParticleOptics,particles) ||
        throw(ArgumentError("particles must be a tuple or vector of ColumnParticleOptics"))
    all(v->eltype(v)===Float64,(column.temperature_K,absorption.wavenumber_cm1,rayleigh.wavenumber_cm1)) ||
        throw(ArgumentError("use Float64 layer inputs in this CPU interface"))
    nu = absorption.wavenumber_cm1
    nu==rayleigh.wavenumber_cm1 || throw(ArgumentError("absorption and Rayleigh grids must match exactly"))
    terms = 3
    for p in particles
        terms = max(terms,size(p.greek_coefs.β,1))
    end
    streams = isnothing(nstreams) ? max(8,cld(terms,2)) : nstreams
    streams isa Integer && !(streams isa Bool) && 3<=streams<=typemax(Int)÷2 ||
        throw(ArgumentError("nstreams must be an integer of at least three per hemisphere"))
    2streams>=terms || throw(ArgumentError("provided particle phase coefficients need at least $(cld(terms,2)) streams"))
    RT = vSmartMOM.CoreRT
    p = RT.parameters_from_yaml(joinpath(@__DIR__,"reflected_cpu.yaml"))
    p.T,p.p,p.q = copy(column.temperature_K),copy(column.pressure_hPa),zeros(nlayers(column))
    p.spec_bands,p.nstreams,p.max_m = [copy(nu)],Int(streams),terms
    p.l_trunc = p.stream_l_cap = 2Int(streams)-1
    p.brdf = [RT.LambertianSurfaceScalar(Float64(surface_albedo))]
    template = RT.model_from_parameters(p;external_solar=true)
    template.quad_points.Nstreams==streams || error("native solver did not retain requested weighted streams")
    model = _resolved_column_model(template,column,absorption,rayleigh;
        gravity_ms2=Float64(gravity_ms2),wavenumber_cm1=nu,particles,max_m=terms)
    beam=zeros(4,length(nu),Int(horak_order)^2)
    beam[1,:,:].=1
    result = _homogeneous_horak_reflectance(model;theta_incl=pi/2,
        phi_pl=pi-deg2rad(Float64(phase_deg)),local_incident_stokes=beam,n=horak_order)
    return (;result...,nstreams=Int(streams),fourier_terms=terms,incident_polarization=:unpolarized)
end
