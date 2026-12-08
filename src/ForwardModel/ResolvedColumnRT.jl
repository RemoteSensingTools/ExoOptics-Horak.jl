# Internal prototype. The complete restricted disk driver and physical data
# must be validated before this becomes part of the release interface.
struct _ResolvedColumnModel{ARCH,FT<:AbstractFloat,M,P,R,C} <:
       vSmartMOM.CoreRT.AbstractRTModel{ARCH,FT}
    template::M
    column::P
    wavenumber_cm1::Vector{FT}
    absorption::Vector{Matrix{FT}}
    molecular_absorption::Vector{Matrix{FT}}
    rayleigh::R
    scattering::C
    particles::Vector{ColumnParticleOptics}
end

struct _ResolvedColumnCache{FT,G}
    absorption::Vector{Vector{FT}}
    scattering::Vector{Vector{FT}}
    molecular_scattering::Vector{Vector{FT}}
    coefficients::Vector{G}
end

function Base.getproperty(model::_ResolvedColumnModel, name::Symbol)
    if name in (:architecture,:solver,:numerics,:quad_points,:sources)
        return getproperty(getfield(model,:template),name)
    elseif name in (:geometry,:obs_geom)
        return getfield(model,:template).geometry
    elseif name === :profile
        p = getfield(model,:column)
        return (T=p.temperature_K,p_half=p.pressure_hPa,
                p_full=p.pressure_hPa[1:end-1]./2 .+ p.pressure_hPa[2:end]./2,
                vmr=p.vmr,mean_molar_mass_amu=p.mean_molar_mass_amu)
    elseif name === :atmosphere
        return (profile=model.profile,spec_bands=[getfield(model,:wavenumber_cm1)])
    elseif name === :τ_abs
        return getfield(model,:absorption)
    elseif name === :τ_rayl
        return [getfield(model,:rayleigh).optical_depth]
    end
    return getfield(model,name)
end

vSmartMOM.CoreRT.n_aerosols(model::_ResolvedColumnModel) = length(model.particles)
vSmartMOM.CoreRT.m_max_bands(model::_ResolvedColumnModel) = model.solver.m_max_bands
vSmartMOM.CoreRT.n_fourier_moments_bands(model::_ResolvedColumnModel) =
    model.solver.n_fourier_moments_bands
vSmartMOM.CoreRT.get_surface(model::_ResolvedColumnModel, band) =
    vSmartMOM.CoreRT.get_surface(model.template,band)
vSmartMOM.CoreRT.get_surfaces(model::_ResolvedColumnModel) =
    vSmartMOM.CoreRT.get_surfaces(model.template)
vSmartMOM.CoreRT.get_spec_bands(model::_ResolvedColumnModel) = [model.wavenumber_cm1]

# Public RT releases use these accessors before constructing layer optics.
# Older local dependency snapshots do not define them.
if isdefined(vSmartMOM.CoreRT,:common_band_surface)
    function vSmartMOM.CoreRT.common_band_surface(model::_ResolvedColumnModel, bands)
        bands == [1] || throw(ArgumentError("resolved-column prototype supports one band only"))
        return vSmartMOM.CoreRT.get_surface(model,1)
    end
end

if isdefined(vSmartMOM.CoreRT,:_band_wavenumbers)
    function vSmartMOM.CoreRT._band_wavenumbers(model::_ResolvedColumnModel, bands)
        bands == [1] || throw(ArgumentError("resolved-column prototype supports one band only"))
        return copy(model.wavenumber_cm1)
    end
end

function _check_column_beam(source, model)
    source isa vSmartMOM.CoreRT.SolarBeam || throw(ArgumentError(
        "resolved-column prototype accepts one SolarBeam only, not thermal or additional sources"))
    source.sza === nothing || source.sza == model.obs_geom.sza ||
        throw(ArgumentError("SolarBeam.sza must match model geometry, not silently override it"))
    if source.F₀ !== nothing
        size(source.F₀) == (vSmartMOM.CoreRT.polarization_type(model).n,
                            length(vSmartMOM.CoreRT.get_spec_bands(model)[1])) ||
            throw(ArgumentError("SolarBeam Stokes/spectral dimensions do not match the model"))
        all(x -> x isa Real && !(x isa Bool) && isfinite(x),source.F₀) ||
            throw(ArgumentError("SolarBeam entries must be finite real Stokes irradiances"))
        for k in axes(source.F₀,2)
            intensity = source.F₀[1,k]
            polarized = foldl(hypot,source.F₀[2:end,k];init=zero(intensity))
            intensity >= 0 && polarized <= intensity || throw(ArgumentError(
                "SolarBeam intensity must be nonnegative and at least its polarization amplitude"))
        end
    end
    return source
end

function _check_column_template(template, column, wavenumbers, required_terms)
    RT = vSmartMOM.CoreRT
    RT.architecture(template) isa vSmartMOM.Architectures.CPU ||
        throw(ArgumentError("resolved-column prototype is CPU-only until separate backend validation"))
    length(RT.get_spec_bands(template)) == 1 && RT.get_spec_bands(template)[1] == wavenumbers ||
        throw(ArgumentError("resolved-column prototype requires one exactly matching spectral band"))
    template.profile.T == column.temperature_K && template.profile.p_half == column.pressure_hPa ||
        throw(ArgumentError("numerical template must have the supplied T/p layers without reduction or remapping"))
    RT.n_aerosols(template) == 0 || throw(ArgumentError(
        "template particles cannot be discarded or double counted, provide them through ColumnParticleOptics only"))
    all(iszero,template.τ_abs[1]) || throw(ArgumentError(
        "template absorption must be zero, supply absorption through ColumnAbsorption only"))
    template.quad_points.external_solar && isempty(template.obs_geom.sensor_levels) ||
        throw(ArgumentError("resolved-column prototype requires external-solar, TOA-only geometry"))
    g = template.obs_geom
    isfinite(g.sza) && 0 <= g.sza < 90 &&
        !isempty(g.vza) && length(g.vza) == length(g.vaz) &&
        all(x -> isfinite(x) && 0 <= x < 90,g.vza) && all(isfinite,g.vaz) ||
        throw(ArgumentError("solar/viewing directions must be finite and strictly above the horizon"))
    length(template.solver.m_max_bands) == 1 &&
        length(template.solver.n_fourier_moments_bands) == 1 &&
        template.solver.m_max_bands[1] >= 0 &&
        template.solver.n_fourier_moments_bands == template.solver.m_max_bands .+ 1 ||
        throw(ArgumentError("native Fourier orders and counts are inconsistent"))
    template.solver.n_fourier_moments_bands[1] >= required_terms ||
        throw(ArgumentError("supplied phase coefficients require at least $required_terms Fourier terms, select max_m explicitly"))
    template.quad_points.Nstreams >= min(3,required_terms) &&
        required_terms <= 2template.quad_points.Nstreams ||
        throw(ArgumentError("weighted-stream resolution cannot retain all supplied phase coefficients, increase nstreams or supply explicitly preprocessed optics"))
    surface = RT.get_surface(template,1)
    values = if surface isa RT.LambertianSurfaceScalar
        (surface.albedo,)
    elseif surface isa RT.LambertianSurfaceSpectrum
        length(surface.albedo) == length(wavenumbers) ||
            throw(ArgumentError("Lambertian spectral albedo must match the spectral grid"))
        surface.albedo
    else
        throw(ArgumentError("resolved-column prototype accepts scalar or sampled-spectrum Lambertian surfaces only"))
    end
    all(x -> x isa Real && !(x isa Bool) && isfinite(x) && 0 <= x <= 1,values) ||
        throw(ArgumentError("Lambertian albedos must be finite values in [0,1]"))
    _check_column_beam(template.sources,template)
    return nothing
end

function _check_resolved_arrays(column, absorption::Matrix{FT}, rayleigh) where FT
    shape = (size(absorption,1),nlayers(column))
    size(absorption) == shape && size(rayleigh.optical_depth) == shape &&
        size(rayleigh.active) == shape || throw(ArgumentError("resolved optical-depth dimensions are inconsistent"))
    all(x->isfinite(x) && x>=0,absorption) &&
        all(x->isfinite(x) && x>=0,rayleigh.optical_depth) ||
        throw(ArgumentError("resolved optical depths must stay finite and nonnegative"))
    rayleigh.active == (rayleigh.optical_depth .> 0) ||
        throw(ArgumentError("resolved scattering active mask is inconsistent"))
    for field in (:α,:β,:γ,:δ,:ϵ,:ζ)
        values = getproperty(rayleigh.greek_coefs,field)
        count = size(rayleigh.greek_coefs.β,1)
        count >= 1 && size(values) == (count,shape...) && all(isfinite,values) ||
            throw(ArgumentError("resolved scattering coefficient dimensions/values are inconsistent"))
    end
    for l in 1:shape[2]
        max_effective_scattering = zero(FT)
        for k in 1:shape[1]
            scattering = rayleigh.optical_depth[k,l]
            extinction = scattering + absorption[k,l]
            isfinite(extinction) || throw(ArgumentError("total extinction overflows in layer $l"))
            omega = extinction > 0 ? scattering/extinction : zero(FT)
            effective_scattering = extinction*omega
            scattering == 0 || (omega > 0 && effective_scattering > 0) ||
                throw(ArgumentError("positive scattering is lost in the native albedo representation in layer $l"))
            max_effective_scattering = max(max_effective_scattering,effective_scattering)
        end
        if any(>(0),@view(rayleigh.optical_depth[:,l])) && max_effective_scattering <= 2eps(FT)
            throw(ArgumentError("native RT would suppress positive scattering in layer $l at its 2eps($FT) interface threshold, use an explicitly validated resolution/precision"))
        end
    end
    return nothing
end

"""
    _resolved_column_model(template, column, absorption, rayleigh;
                           gravity_ms2, wavenumber_cm1, particles=(), max_m=nothing)

Internal CPU, one-band adapter for supplied absorption and layer/spectral
Rayleigh properties. The native model is a numerical/geometry template only.
Its original Rayleigh optical depths and phase matrices are not used. Existing
absorption and template particles are rejected, not silently discarded.
The native template and authoritative supplied column are copied.

Optional `ColumnParticleOptics` are final supplied extinction/albedo/phase
sets on the same column/grid. Particle absorption is added to gas absorption,
and particle scattering is mixed with molecular scattering. There is no extra
truncation. All nonzero coefficients must fit the explicit stream/Fourier
resolution. `max_m` is an optional explicit Fourier-term count overriding
the copied template only. It must retain every active supplied term.

The adapter dispatches into the unchanged native TOA adding/doubling solver.
It supplies each layer's spectral diffuse and direct-source phase blocks.
Native stream, Fourier and elemental-layer numerical settings are retained.
Only a SolarBeam is permitted, so no planetary thermal source is introduced.
Incident Stokes values use the native local RT reference frame. This does not
establish a global polarized-star frame for the future disk driver.

This is not the complete public release interface. It still needs physical
particle providers/examples, Raman redistribution, GPU qualification and
physical spectroscopy validation.
Treat the resulting internal model and its containers as read-only.
"""
function _resolved_column_model(template::vSmartMOM.CoreRT.RTModel,
                                 column::PrescribedAtmosphere,
                                 absorption::ColumnAbsorption,
                                 rayleigh::ColumnRayleigh;
                                 gravity_ms2, wavenumber_cm1, particles=(), max_m=nothing)
    tau_abs = absorption_optical_depth(column,absorption;gravity_ms2,wavenumber_cm1)
    resolved = rayleigh_layer_properties(column,rayleigh;gravity_ms2,wavenumber_cm1)
    FT = vSmartMOM.CoreRT.float_type(template)
    eltype(tau_abs) === FT && eltype(resolved.optical_depth) === FT || throw(ArgumentError(
        "prepare supplied optical properties in the template float type, no implicit precision reduction"))
    total_absorption,scattering,checked_particles =
        _mix_column_particles(column,wavenumber_cm1,tau_abs,resolved,particles)
    eltype(total_absorption) === FT && eltype(scattering.optical_depth) === FT ||
        throw(ArgumentError("particle/gas mixture precision differs from the template, no implicit reduction is allowed"))
    _check_resolved_arrays(column,total_absorption,scattering)
    snapshot = PrescribedAtmosphere(temperature_K=column.temperature_K,
        pressure_hPa=column.pressure_hPa,vmr=column.vmr)
    owned = deepcopy(template)
    if max_m !== nothing
        max_m isa Integer && !(max_m isa Bool) && max_m >= 1 ||
            throw(ArgumentError("max_m must be a positive integer Fourier-term count"))
        length(owned.solver.m_max_bands) == 1 && length(owned.solver.n_fourier_moments_bands) == 1 ||
            throw(ArgumentError("explicit max_m requires one-band Fourier metadata"))
        owned.solver.m_max_bands[1] = Int(max_m)-1
        owned.solver.n_fourier_moments_bands[1] = Int(max_m)
    end
    required_terms = _required_column_terms(scattering.greek_coefs,scattering.active)
    _check_column_template(owned,column,wavenumber_cm1,required_terms)
    fill!(owned.τ_rayl[1],zero(FT))
    ARCH = typeof(vSmartMOM.CoreRT.architecture(owned))
    return _ResolvedColumnModel{ARCH,FT,typeof(owned),typeof(snapshot),typeof(resolved),typeof(scattering)}(
        owned,snapshot,FT.(wavenumber_cm1),[total_absorption],[tau_abs],resolved,scattering,checked_particles)
end

"""
    _resolved_column_geometry(model; sza, vza, vaz, sources=model.sources)

Internal geometry-only view of one already validated column. Angles are in
degrees, with `vza`/`vaz` equal-length vectors. Rebuild only the local native
geometry and quadrature. Preserve the weighted stream nodes and weights,
Fourier settings, numerical controls, supplied atmosphere, optical depths,
particle mixture and Lambertian surface. Added zero-weight viewing nodes
may change the operator size without changing its weighted resolution.

The physical column and numerical/surface containers are shared read-only,
not copied or recalculated for every angle. Geometry and the local source
are copied. Do not mutate the shared containers through either model.
The native local Stokes frame applies to any supplied `SolarBeam`. No
global stellar-polarization transport or Stokes-frame rotation is inferred.
An explicit beam `sza` must match the new geometry, not be silently changed.
This is a building block for the owning disk driver, not that public API.
"""
function _resolved_column_geometry(model::_ResolvedColumnModel;
                                     sza, vza, vaz, sources=model.sources)
    RT = vSmartMOM.CoreRT
    vza isa AbstractVector && vaz isa AbstractVector &&
        !isempty(vza) && length(vza) == length(vaz) ||
        throw(ArgumentError("vza and vaz must be nonempty equal-length angle vectors"))
    for (name,values) in (("sza",(sza,)),("vza",vza),("vaz",vaz))
        all(x -> x isa Real && !(x isa Bool) && isfinite(x),values) ||
            throw(ArgumentError("$name must contain finite real degree angles, not booleans"))
    end
    0 <= sza < 90 && all(x -> 0 <= x < 90,vza) ||
        throw(ArgumentError("solar/view zenith angles must be in [0,90) degrees"))
    validate_atmosphere(model.column)
    _check_resolved_arrays(model.column,model.absorption[1],model.scattering)
    terms = _required_column_terms(model.scattering.greek_coefs,model.scattering.active)
    _check_column_template(model.template,model.column,model.wavenumber_cm1,terms)
    FT = RT.float_type(model)
    geometry = deepcopy(model.geometry)
    geometry.sza = FT(sza)
    geometry.vza = FT.(collect(vza))
    geometry.vaz = FT.(collect(vaz))
    isfinite(geometry.sza) && 0 <= geometry.sza < 90 &&
        all(x -> isfinite(x) && 0 <= x < 90,geometry.vza) &&
        all(isfinite,geometry.vaz) || throw(ArgumentError(
            "degree angles must remain finite and above the horizon in the model precision"))
    # Native construction adds zero-weight output directions, not new streams.
    quadrature = RT.rt_set_streams(model.solver.quadrature_type,
        model.solver.l_trunc,geometry,RT.polarization_type(model),Array;
        external_solar=true)
    old = model.quad_points
    old_active = findall(!iszero,old.wt_μ)
    new_active = findall(!iszero,quadrature.wt_μ)
    quadrature.Nstreams == old.Nstreams &&
        quadrature.qp_μ[new_active] == old.qp_μ[old_active] &&
        quadrature.wt_μ[new_active] == old.wt_μ[old_active] ||
        throw(ArgumentError("geometry remake must not change the weighted stream rule"))
    base = model.template
    template = RT.RTModel(base.architecture,base.solver,base.numerics,
        geometry,quadrature,base.atmosphere,base.optics,base.surfaces,deepcopy(sources))
    _check_column_template(template,model.column,model.wavenumber_cm1,terms)
    return typeof(model)(template,model.column,model.wavenumber_cm1,
        model.absorption,model.molecular_absorption,model.rayleigh,
        model.scattering,model.particles)
end

function vSmartMOM.CoreRT.build_m_invariant_cache(rs::vSmartMOM.InelasticScattering.noRS,
                                                  bands, model::_ResolvedColumnModel)
    bands == [1] || throw(ArgumentError("resolved-column prototype supports one band only"))
    fields = (:α,:β,:γ,:δ,:ϵ,:ζ)
    coefficients = [vSmartMOM.Scattering.GreekCoefs(
        (copy(getproperty(model.scattering.greek_coefs,f)[:,:,l]) for f in fields)...)
        for l in 1:nlayers(model.column)]
    return _ResolvedColumnCache(
        [copy(model.absorption[1][:,l]) for l in 1:nlayers(model.column)],
        [copy(model.scattering.optical_depth[:,l]) for l in 1:nlayers(model.column)],
        [copy(model.rayleigh.optical_depth[:,l]) for l in 1:nlayers(model.column)],
        coefficients)
end

function vSmartMOM.CoreRT.constructCoreOpticalProperties(
        rs::vSmartMOM.InelasticScattering.noRS, bands, m,
        model::_ResolvedColumnModel, cache::_ResolvedColumnCache)
    bands == [1] || throw(ArgumentError("resolved-column prototype supports one band only"))
    RT = vSmartMOM.CoreRT
    S = vSmartMOM.Scattering
    pol = RT.polarization_type(model)
    q = model.quad_points
    layers = RT.CoreScatteringOpticalProperties[]
    fractions = Vector{eltype(model.wavenumber_cm1)}[]
    for l in 1:nlayers(model.column)
        zp,zm = S.compute_Z_moments(pol,collect(q.qp_μ),cache.coefficients[l],m;arr_type=Array)
        z0p,z0m = S.compute_Z_source_moments(pol,collect(q.qp_μ),q.μ₀,
            cache.coefficients[l],m;arr_type=Array)
        scattering = RT.CoreScatteringOpticalProperties(cache.scattering[l],
            one(eltype(model.wavenumber_cm1)),zp,zm,z0p,z0m)
        combined = scattering + RT.CoreAbsorptionOpticalProperties(cache.absorption[l])
        push!(layers,combined)
        fraction = similar(cache.scattering[l])
        for k in eachindex(fraction)
            fraction[k] = combined.τ[k] > 0 ? cache.molecular_scattering[l][k]/combined.τ[k] : 0
        end
        push!(fractions,fraction)
    end
    return layers,[[f] for f in fractions]
end

function vSmartMOM.CoreRT.rt_run_toa(model::_ResolvedColumnModel;
                                      i_band::Integer=1, sources=nothing)
    i_band == 1 || throw(ArgumentError("resolved-column prototype supports one band only"))
    validate_atmosphere(model.column)
    _check_resolved_arrays(model.column,model.absorption[1],model.scattering)
    required_terms = _required_column_terms(model.scattering.greek_coefs,model.scattering.active)
    _check_column_template(model.template,model.column,model.wavenumber_cm1,required_terms)
    source = _check_column_beam(sources === nothing ? model.sources : sources,model)
    return vSmartMOM.CoreRT._rt_run_column(
        vSmartMOM.InelasticScattering.noRS{vSmartMOM.CoreRT.float_type(model)}(),
        model,[1];sources=source,toa_only=true)
end

function vSmartMOM.CoreRT.rt_run_toa(rs::vSmartMOM.InelasticScattering.RRS,
                                      model::_ResolvedColumnModel;kwargs...)
    throw(ArgumentError("Raman redistribution is not implemented by the resolved-column prototype"))
end
