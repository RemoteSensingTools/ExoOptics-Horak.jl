"""Explicit prescribed-cloud inputs for the experimental homogeneous driver.

This example module requires Distributions in its own external environment.
It neither selects laboratory data nor infers condensation equilibrium.
"""
module CloudExamples

using ExoOptics, Distributions, TOML, SHA

const SC = ExoOptics.vSmartMOM.Scattering
const FIELDS = (:α,:β,:γ,:δ,:ϵ,:ζ)

function positive(value,label;zero_allowed=false)
    value isa Real && !(value isa Bool) && isfinite(value) &&
        (zero_allowed ? value>=0 : value>0) ||
        throw(ArgumentError("$label must be a finite $(zero_allowed ? "nonnegative" : "positive") real number"))
    return float(value)
end

function nonempty(value,label)
    value isa AbstractString && !isempty(strip(value)) ||
        throw(ArgumentError("$label must be a nonempty string"))
    return String(strip(value))
end

struct OpticalConstants{T<:AbstractFloat}
    material::String
    phase::String
    temperature_K::Union{Nothing,T}
    wavelength_um::Vector{T}
    n::Vector{T}
    k::Vector{T}
    source_url::String
    citation::String
    source_revision::String
    scalar_index_treatment::String
    interpolation::Symbol
end

function OpticalConstants(;material,phase,temperature_K,wavelength_um,n,k,
        source_url,citation,source_revision,scalar_index_treatment,interpolation)
    values = map(nonempty,(material,phase,source_url,citation,source_revision,scalar_index_treatment),
        ("material","phase","source_url","citation","source_revision","scalar_index_treatment"))
    temperature = isnothing(temperature_K) ? nothing : positive(temperature_K,"optical-data temperature_K")
    interpolation in (:tabulated_nodes,:linear_wavelength_n_k) || throw(ArgumentError(
        "explicitly choose tabulated_nodes or linear_wavelength_n_k interpolation"))
    all(v->v isa AbstractVector,(wavelength_um,n,k)) || throw(ArgumentError("optical data must be vectors"))
    length(wavelength_um)==length(n)==length(k)>=2 || throw(ArgumentError("supply at least two complete n,k rows"))
    foreach(x->positive(x,"wavelength_um"),wavelength_um)
    foreach(x->positive(x,"real refractive index"),n)
    foreach(x->positive(x,"absorption index k";zero_allowed=true),k)
    all(diff(wavelength_um).>0) || throw(ArgumentError("optical wavelengths must strictly increase, without duplicates"))
    FT = foldl(promote_type,(typeof(float(v)) for a in (wavelength_um,n,k) for v in a))
    isnothing(temperature) || (FT = promote_type(FT,typeof(temperature)))
    return OpticalConstants(values[1],values[2],isnothing(temperature) ? nothing : FT(temperature),
        FT.(wavelength_um),FT.(n),FT.(k),
        values[3],values[4],values[5],values[6],interpolation)
end

function load_optical_constants(path;expected_material)
    raw = TOML.parsefile(path)
    raw["material"]==expected_material || throw(ArgumentError("optical-data material does not match the requested cloud"))
    raw["wavelength_unit"]=="um" && raw["absorption_index_convention"]=="k_nonnegative" ||
        throw(ArgumentError("optical data must declare um wavelengths and nonnegative k"))
    temperature = get(raw,"temperature_K",nothing)
    if !haskey(raw,"temperature_K")
        get(raw,"temperature_status","")=="not_reported_as_single_value" ||
            throw(ArgumentError("supply the optical-data temperature or explicitly declare it not reported as a single value"))
    elseif haskey(raw,"temperature_status")
        throw(ArgumentError("do not combine a numeric optical-data temperature with temperature_status"))
    end
    arguments = (;(Symbol(key)=>raw[key] for key in ("material","phase","wavelength_um",
        "n","k","source_url","citation","source_revision","scalar_index_treatment"))...,
        temperature_K=temperature,interpolation=Symbol(raw["interpolation"]))
    return OpticalConstants(;arguments...)
end

function refractive_index(data::OpticalConstants,wavelength_um)
    wavelength = positive(wavelength_um,"requested wavelength_um")
    grid = data.wavelength_um
    first(grid)<=wavelength<=last(grid) || throw(ArgumentError("optical data do not cover $wavelength um, no extrapolation is allowed"))
    j = searchsortedfirst(grid,wavelength)
    grid[j]==wavelength && return complex(data.n[j],data.k[j])
    data.interpolation===:linear_wavelength_n_k || throw(ArgumentError("this optical table permits tabulated wavelengths only"))
    f = (wavelength-grid[j-1])/(grid[j]-grid[j-1])
    return complex((1-f)*data.n[j-1]+f*data.n[j],(1-f)*data.k[j-1]+f*data.k[j])
end

"""Piecewise-isothermal hydrostatic interface heights in m, with z=0 at BOA.

Constant gravity and per-layer molecular masses are explicit. A zero-pressure
top would have infinite height and is rejected, not replaced with a cutoff.
"""
function hydrostatic_heights(column::PrescribedAtmosphere;gravity_ms2)
    validate_atmosphere(column)
    gravity = positive(gravity_ms2,"gravity_ms2")
    first(column.pressure_hPa)>0 || throw(ArgumentError("height mapping requires strictly positive top pressure"))
    FT = promote_type(eltype(column.temperature_K),typeof(gravity))
    heights = zeros(FT,nlayers(column)+1)
    for l in nlayers(column):-1:1
        scale = FT(1.380649e-23)*column.temperature_K[l]/
            (FT(1.66053907e-27)*column.mean_molar_mass_amu[l]*gravity)
        thickness = scale*(log(column.pressure_hPa[l+1])-log(column.pressure_hPa[l]))
        heights[l] = heights[l+1]+thickness
        isfinite(heights[l]) && heights[l]>heights[l+1] ||
            throw(ArgumentError("layer height is not representable at $FT"))
    end
    return heights
end

"""Integrate a lognormal in altitude, not in pressure or layer index.

The center is explicitly a median or a mode. Optical thickness is defined
within the modeled column. The retained probability reports the top-cut tail.
"""
function vertical_profile(;pressure_hPa,z_interfaces_m,cloud_pressure_hPa,sigma_ln_z,
        center_kind,optical_depth_domain)
    optical_depth_domain===:modeled_column || throw(ArgumentError("explicitly define optical thickness over modeled_column"))
    center_kind in (:median,:mode) || throw(ArgumentError("center_kind must be median or mode"))
    p,z = pressure_hPa,z_interfaces_m
    p isa AbstractVector && z isa AbstractVector && length(p)==length(z)>=2 ||
        throw(ArgumentError("pressure and height must have matching interface vectors"))
    foreach(x->positive(x,"pressure_hPa"),p)
    foreach(x->positive(x,"height above BOA";zero_allowed=true),z)
    all(diff(p).>0) && all(diff(z).<0) && last(z)==0 ||
        throw(ArgumentError("pressure must increase, height must decrease, and BOA height must be zero"))
    pc = positive(cloud_pressure_hPa,"cloud_pressure_hPa")
    first(p)<pc<last(p) || throw(ArgumentError("cloud pressure must be strictly inside the modeled column"))
    sigma = positive(sigma_ln_z,"sigma_ln_z")
    j = searchsortedlast(p,pc)
    f = (log(pc)-log(p[j]))/(log(p[j+1])-log(p[j]))
    center_height = (1-f)*z[j]+f*z[j+1]
    median_height = center_kind===:median ? center_height : center_height*exp(sigma^2)
    positive(median_height,"cloud median height")
    distribution = LogNormal(log(median_height),sigma)
    fractions = [z[l+1]>=median_height ? ccdf(distribution,z[l+1])-ccdf(distribution,z[l]) :
        cdf(distribution,z[l])-cdf(distribution,z[l+1]) for l in 1:length(p)-1]
    all(x->isfinite(x) && x>0,fractions) || throw(ArgumentError(
        "positive cloud layer probability is unresolved in floating point, change the grid/width explicitly"))
    retained = sum(fractions)
    isfinite(retained) && retained>0 || throw(ArgumentError("cloud profile has no representable probability in the column"))
    return (;fractions=fractions./retained,retained_probability=retained,
        center_height_m=center_height,median_height_m=median_height,center_kind,
        sigma_ln_z=sigma,optical_depth_domain)
end

"""Raw spherical-particle Mie optics with explicit finite radius bounds.

Returns one ColumnParticleOptics population and diagnostics. Size and material
are fixed across height. No phase truncation, normalization repair, crystal
axis averaging, condensation, or missing-opacity substitution is performed.
"""
function cloud_optics(data::OpticalConstants,column::PrescribedAtmosphere;
        wavenumber_cm1,gravity_ms2,tau_ext_ref,reference_wavelength_um,
        median_radius_um,sigma_ln_r,radius_min_um,radius_max_um,nquad_radius,
        cloud_pressure_hPa,sigma_ln_z,center_kind,optical_depth_domain,
        particle_shape,maximum_size_tail_probability,wavelength_um=nothing)
    data = OpticalConstants(;(field=>getfield(data,field) for field in fieldnames(typeof(data)))...)
    particle_shape===:homogeneous_sphere || throw(ArgumentError("only explicit homogeneous_sphere Mie particles are implemented"))
    tau = positive(tau_ext_ref,"tau_ext_ref";zero_allowed=true)
    reference = positive(reference_wavelength_um,"reference_wavelength_um")
    radius = positive(median_radius_um,"median_radius_um")
    sigma = positive(sigma_ln_r,"sigma_ln_r")
    rmin,rmax = positive(radius_min_um,"radius_min_um"),positive(radius_max_um,"radius_max_um")
    rmin<rmax || throw(ArgumentError("radius bounds must strictly increase"))
    nquad_radius isa Integer && !(nquad_radius isa Bool) && nquad_radius>=2 ||
        throw(ArgumentError("nquad_radius must be an integer >=2"))
    tail_limit = positive(maximum_size_tail_probability,"maximum_size_tail_probability";zero_allowed=true)
    tail_limit<1 || throw(ArgumentError("maximum_size_tail_probability must be smaller than one"))
    wave = collect(wavenumber_cm1)
    isempty(wave) && throw(ArgumentError("wavenumber_cm1 must not be empty"))
    foreach(x->positive(x,"wavenumber_cm1"),wave)
    all(diff(wave).>0) || throw(ArgumentError("wavenumbers must strictly increase"))
    distribution = LogNormal(log(radius),sigma)
    lower_tail,upper_tail = cdf(distribution,rmin),ccdf(distribution,rmax)
    lower_tail+upper_tail<=tail_limit || throw(ArgumentError("radius bounds omit more probability than explicitly permitted"))
    heights = hydrostatic_heights(column;gravity_ms2)
    profile = vertical_profile(;pressure_hPa=column.pressure_hPa,z_interfaces_m=heights,
        cloud_pressure_hPa,sigma_ln_z,center_kind,optical_depth_domain)
    # Preserve explicitly requested table nodes instead of rounding through two reciprocals.
    wavelengths = isnothing(wavelength_um) ? 1e4./wave : collect(wavelength_um)
    foreach(x->positive(x,"wavelength_um"),wavelengths)
    isnothing(wavelength_um) || 1e4./wavelengths == wave ||
        throw(ArgumentError("explicit wavelengths do not match the wavenumber grid"))
    # Validate coverage before doing any Mie work, including the COT reference.
    foreach(x->refractive_index(data,x),vcat(wavelengths,[reference]))
    spectra = Dict{eltype(wavelengths),Any}()
    for wavelength in unique(vcat(wavelengths,[reference]))
        index = refractive_index(data,wavelength)
        aerosol = SC.Aerosol(distribution,real(index),imag(index))
        model = SC.make_mie_model(SC.NAI2(),aerosol,wavelength,SC.Stokes_IQUV(),
            SC.NoTruncation(),rmax,nquad_radius;r_min=rmin)
        optics = SC.compute_aerosol_optical_properties(model)
        isfinite(optics.k) && optics.k>0 && isfinite(optics.ω̃) && 0<=optics.ω̃<=1 ||
            throw(ArgumentError("Mie cross section/albedo is not finite and physical at $wavelength um"))
        spectra[wavelength] = optics
    end
    ncoeff = maximum(length(spectra[w].greek_coefs.β) for w in wavelengths)
    FT = promote_type(eltype(column.temperature_K),typeof(tau),eltype(wave))
    extinction,omega = zeros(FT,length(wave),nlayers(column)),zeros(FT,length(wave),nlayers(column))
    greek = SC.GreekCoefs(ntuple(_->zeros(FT,ncoeff,length(wave),nlayers(column)),6)...)
    reference_extinction = spectra[reference].k
    for k in eachindex(wave), l in 1:nlayers(column)
        optics = spectra[wavelengths[k]]
        extinction[k,l] = tau*profile.fractions[l]*(optics.k/reference_extinction)
        tau>0 && extinction[k,l]==0 && throw(ArgumentError("positive cloud optical thickness underflowed"))
        omega[k,l] = optics.ω̃
        for field in FIELDS
            coefficients = getproperty(optics.greek_coefs,field)
            getproperty(greek,field)[1:length(coefficients),k,l] .= coefficients
        end
    end
    temperature = isnothing(data.temperature_K) ? "temperature not reported as a single value" : "$(data.temperature_K) K"
    provenance = "$(data.material), $(data.phase), $temperature, $(data.citation), "*
        "$(data.source_url), revision $(data.source_revision), $(data.scalar_index_treatment), "*
        "interpolation=$(data.interpolation), homogeneous spherical Mie particles"
    population = ColumnParticleOptics(name=data.material,atmosphere=column,wavenumber_cm1=wave,
        extinction_optical_depth=extinction,single_scattering_albedo=omega,greek_coefs=greek,
        phase_treatment="raw native NAI2 Mie coefficients, no delta truncation or coefficient cutoff",
        provenance=provenance)
    return (;population,profile,z_interfaces_m=heights,wavelength_um=wavelengths,
        extinction_cross_section_um2=[spectra[w].k for w in wavelengths],
        reference_extinction_cross_section_um2=reference_extinction,
        radius_lower_tail_probability=lower_tail,radius_upper_tail_probability=upper_tail,
        required_fourier_terms=ncoeff,minimum_weighted_streams=max(3,cld(ncoeff,2)))
end

include("CloudRT.jl")

end
