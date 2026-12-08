"""
    ColumnParticleOptics(; name, atmosphere, wavenumber_cm1,
        extinction_optical_depth, single_scattering_albedo, greek_coefs,
        phase_treatment, provenance)

Final supplied RT optical properties for one prescribed aerosol/cloud
population on exactly one `PrescribedAtmosphere`. Extinction optical depth
and single-scattering albedo have shape `(nWavenumbers,nLayers)`. Each of
the six native Greek coefficient arrays has shape `(nCoefficients,
nWavenumbers,nLayers)` in the vSmartMOM phase convention.

All quantities are dimensionless. The values must already be a consistent
extinction/albedo/phase set. Declare the actual preprocessing in the required
`phase_treatment` string, including explicitly when no truncation was used.
No Mie calculation, additional delta truncation, size/loading choice,
condensation, spectral interpolation or layer remapping is performed here.

At positive scattering depth, beta[1] must be one within 32eps of the source
coefficient float type. Data are never renormalized. Exact-zero scattering allows zero
phase placeholders. Valid dimensions/normalization do not prove a physically
valid phase matrix, optical-data coverage or redistribution rights.

The complete column and arrays are copied. Treat stored containers as
read-only. Physical data providers and examples remain separate requirements.
"""
struct ColumnParticleOptics{T<:AbstractFloat,P<:PrescribedAtmosphere,G}
    name::String
    atmosphere::P
    wavenumber_cm1::Vector{T}
    extinction_optical_depth::Matrix{T}
    single_scattering_albedo::Matrix{T}
    greek_coefs::G
    phase_treatment::String
    provenance::String

    function ColumnParticleOptics(; name, atmosphere::PrescribedAtmosphere,
            wavenumber_cm1, extinction_optical_depth, single_scattering_albedo,
            greek_coefs, phase_treatment, provenance)
        for (label,value) in (("name",name),("phase_treatment",phase_treatment),("provenance",provenance))
            value isa AbstractString && !isempty(strip(value)) ||
                throw(ArgumentError("particle $label must be a nonempty string"))
        end
        validate_atmosphere(atmosphere)
        _validate_column_wavenumbers(wavenumber_cm1)
        shape = (length(wavenumber_cm1),nlayers(atmosphere))
        FT = eltype(atmosphere.temperature_K)
        for value in wavenumber_cm1
            FT = promote_type(FT,typeof(float(value)))
        end
        for (label,values) in (("extinction_optical_depth",extinction_optical_depth),
                               ("single_scattering_albedo",single_scattering_albedo))
            values isa AbstractMatrix && size(values) == shape ||
                throw(ArgumentError("particle $label must be a matrix of shape $shape"))
            for value in values
                value isa Real && !(value isa Bool) && isfinite(value) && value >= 0 ||
                    throw(ArgumentError("particle $label must contain finite nonnegative real values"))
                label == "single_scattering_albedo" && value > 1 &&
                    throw(ArgumentError("particle single-scattering albedo must lie in [0,1]"))
                FT = promote_type(FT,typeof(float(value)))
            end
        end
        greek_coefs isa vSmartMOM.Scattering.GreekCoefs ||
            throw(ArgumentError("particle greek_coefs must use the native GreekCoefs representation"))
        fields = (:α,:β,:γ,:δ,:ϵ,:ζ)
        beta = greek_coefs.β
        ndims(beta) == 3 && size(beta,1) >= 1 && size(beta)[2:3] == shape ||
            throw(ArgumentError("particle coefficients must have shape (nCoefficients,nWavenumbers,nLayers)"))
        for field in fields
            values = getproperty(greek_coefs,field)
            size(values) == size(beta) ||
                throw(ArgumentError("all six particle coefficient arrays must share one shape"))
            for value in values
                value isa Real && !(value isa Bool) && isfinite(value) ||
                    throw(ArgumentError("particle coefficients must be finite real values"))
                FT = promote_type(FT,typeof(float(value)))
            end
        end
        tau = FT.(extinction_optical_depth)
        omega = FT.(single_scattering_albedo)
        coefficients = vSmartMOM.Scattering.GreekCoefs(
            (copy(getproperty(greek_coefs,f)) for f in fields)...)
        normalization_tolerance = 32eps(float(one(eltype(beta))))
        for l in 1:shape[2], k in 1:shape[1]
            scattering = tau[k,l]*omega[k,l]
            absorbed = tau[k,l]*(1-omega[k,l])
            (tau[k,l] == 0 || omega[k,l] == 0 || scattering > 0) &&
                (tau[k,l] == 0 || omega[k,l] == 1 || absorbed > 0) ||
                throw(ArgumentError("positive particle scattering/absorption is not representable at $FT"))
            if scattering > 0
                abs(coefficients.β[1,k,l]-1) <= normalization_tolerance ||
                    throw(ArgumentError("active particle phase beta[1] must equal one within source-precision 32eps, without renormalization"))
            end
        end
        snapshot = PrescribedAtmosphere(temperature_K=atmosphere.temperature_K,
            pressure_hPa=atmosphere.pressure_hPa,vmr=atmosphere.vmr)
        return new{FT,typeof(snapshot),typeof(coefficients)}(strip(String(name)),snapshot,FT.(wavenumber_cm1),
            tau,omega,coefficients,String(phase_treatment),String(provenance))
    end
end

function _checked_column_particle(column, wavenumbers, data::ColumnParticleOptics)
    checked = ColumnParticleOptics(name=data.name,atmosphere=data.atmosphere,
        wavenumber_cm1=data.wavenumber_cm1,extinction_optical_depth=data.extinction_optical_depth,
        single_scattering_albedo=data.single_scattering_albedo,greek_coefs=data.greek_coefs,
        phase_treatment=data.phase_treatment,provenance=data.provenance)
    p = checked.atmosphere
    column.temperature_K == p.temperature_K && column.pressure_hPa == p.pressure_hPa && column.vmr == p.vmr ||
        throw(ArgumentError("particle $(checked.name) was supplied for a different atmospheric column"))
    wavenumbers == checked.wavenumber_cm1 ||
        throw(ArgumentError("particle $(checked.name) has different spectral coordinates"))
    return checked
end

function _required_column_terms(greek, active)
    needed = 1
    for field in (:α,:β,:γ,:δ,:ϵ,:ζ)
        values = getproperty(greek,field)
        for l in axes(active,2), k in axes(active,1), c in axes(values,1)
            active[k,l] && values[c,k,l] != 0 && (needed=max(needed,c))
        end
    end
    return needed
end

function _mix_column_particles(column, wavenumbers, gas_absorption, rayleigh, particles)
    validate_atmosphere(column)
    _validate_column_wavenumbers(wavenumbers)
    particles isa Union{Tuple,AbstractVector} || throw(ArgumentError("particles must be an explicit tuple or vector"))
    all(p->p isa ColumnParticleOptics,particles) ||
        throw(ArgumentError("each particle component must be ColumnParticleOptics"))
    checked = ColumnParticleOptics[_checked_column_particle(column,wavenumbers,p) for p in particles]
    length(unique(p.name for p in checked)) == length(checked) ||
        throw(ArgumentError("particle population names must be unique to avoid double counting"))
    sort!(checked;by=p->p.name)
    if isempty(checked)
        scattering = (optical_depth=rayleigh.optical_depth,greek_coefs=rayleigh.greek_coefs,
            active=rayleigh.active,wavenumber_cm1=rayleigh.wavenumber_cm1)
        return gas_absorption,scattering,checked
    end
    FT = promote_type(eltype(gas_absorption),eltype(rayleigh.optical_depth),
        (eltype(p.wavenumber_cm1) for p in checked)...)
    absorption = FT.(gas_absorption)
    scattering = FT.(rayleigh.optical_depth)
    shape = size(scattering)
    particle_scattering = Matrix{FT}[]
    count = max(size(rayleigh.greek_coefs.β,1),maximum(size(p.greek_coefs.β,1) for p in checked))
    fields = (:α,:β,:γ,:δ,:ϵ,:ζ)
    for p in checked
        tau = FT.(p.extinction_optical_depth)
        omega = FT.(p.single_scattering_albedo)
        scat = tau.*omega
        absorb = tau.*(1 .- omega)
        for index in eachindex(tau)
            (tau[index] == 0 || omega[index] == 0 || scat[index] > 0) &&
                (tau[index] == 0 || omega[index] == 1 || absorb[index] > 0) ||
                throw(ArgumentError("particle contribution is not representable at mixture precision $FT"))
        end
        scattering .+= scat
        absorption .+= absorb
        all(isfinite,scattering) && all(isfinite,absorption) ||
            throw(ArgumentError("combined particle/gas optical depths overflow at $FT"))
        push!(particle_scattering,scat)
    end
    greek = vSmartMOM.Scattering.GreekCoefs(ntuple(_->zeros(FT,count,shape...),6)...)
    active = scattering .> 0
    components = Tuple{AbstractMatrix,vSmartMOM.Scattering.GreekCoefs}[
        (rayleigh.optical_depth,rayleigh.greek_coefs)]
    append!(components,[(particle_scattering[i],p.greek_coefs) for (i,p) in enumerate(checked)])
    for (depth,coefs) in components
        for l in 1:shape[2], k in 1:shape[1]
            depth[k,l] == 0 && continue
            weight = FT(depth[k,l])/scattering[k,l]
            isfinite(weight) && weight > 0 || throw(ArgumentError(
                "positive component scattering weight is not representable at $FT"))
            for field in fields
                source = getproperty(coefs,field)
                target = getproperty(greek,field)
                for c in axes(source,1)
                    value = weight*source[c,k,l]
                    isfinite(value) && (source[c,k,l] == 0 || value != 0) ||
                        throw(ArgumentError("nonzero weighted phase coefficient is not representable at $FT"))
                    target[c,k,l] += value
                end
            end
        end
    end
    all(f->all(isfinite,getproperty(greek,f)),fields) ||
        throw(ArgumentError("mixed particle/gas phase coefficients are not finite"))
    return absorption,(optical_depth=scattering,greek_coefs=greek,active=active,
        wavenumber_cm1=FT.(wavenumbers)),checked
end
