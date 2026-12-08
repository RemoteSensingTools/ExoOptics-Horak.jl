"""
    ColumnRayleigh(; atmosphere, wavenumber_cm1, cross_sections_cm2,
                    depolarization, provenance)

Supplied molecular Rayleigh data for exactly one `PrescribedAtmosphere`.
Every atmospheric species needs a `(nWavenumbers,nLayers)` cross-section
matrix in cm^2/molecule, a matching dimensionless depolarization matrix,
and a nonempty source/method description. Explicit zero cross sections
are allowed. Missing species are not treated as non-scattering gases.

Depolarization uses the convention of vSmartMOM's `get_greek_rayleigh`.
Values must lie in `[0,1)`, the nonsingular nonnegative input domain used
here. This numerical condition is not proof of a physically valid gas model.
No refractive-index law, King factor, reference density, extrapolation,
air substitution or frequency redistribution is chosen by this container.

Wavenumbers are positive and strictly increasing in cm^-1. Data and the
complete atmospheric state are copied. Stored containers should be treated
as read-only. Assembly rechecks them before using the data. This is input
preprocessing, not the unfinished physical reflected-light driver.
"""
struct ColumnRayleigh{T<:AbstractFloat,P<:PrescribedAtmosphere}
    atmosphere::P
    wavenumber_cm1::Vector{T}
    cross_sections_cm2::Dict{Symbol,Matrix{T}}
    depolarization::Dict{Symbol,Matrix{T}}
    provenance::Dict{Symbol,String}

    function ColumnRayleigh(; atmosphere::PrescribedAtmosphere, wavenumber_cm1,
                              cross_sections_cm2, depolarization, provenance)
        validate_atmosphere(atmosphere)
        _validate_column_wavenumbers(wavenumber_cm1)
        maps = (cross_sections_cm2, depolarization, provenance)
        all(m -> m isa AbstractDict,maps) || throw(ArgumentError(
            "Rayleigh cross sections, depolarization and provenance must be species maps"))
        sections = _canonical_column_map(cross_sections_cm2,"cross_sections_cm2")
        depol = _canonical_column_map(depolarization,"depolarization")
        sources = _canonical_column_map(provenance,"provenance")
        species = Set(keys(atmosphere.vmr))
        all(m -> Set(keys(m)) == species,(sections,depol,sources)) ||
            throw(ArgumentError("all Rayleigh data maps must account for exactly every atmospheric species"))
        shape = (length(wavenumber_cm1),nlayers(atmosphere))
        FT = eltype(atmosphere.temperature_K)
        for value in wavenumber_cm1
            FT = promote_type(FT,typeof(float(value)))
        end
        for s in species
            for (name,values) in (("cross sections",sections[s]),("depolarization",depol[s]))
                values isa AbstractMatrix && size(values) == shape ||
                    throw(ArgumentError("Rayleigh $name for $s must be a matrix of shape $shape"))
                for value in values
                    value isa Real && !(value isa Bool) && isfinite(value) && value >= 0 ||
                        throw(ArgumentError("Rayleigh $name for $s must be finite nonnegative real values"))
                    name == "depolarization" && value >= 1 && throw(ArgumentError(
                        "Rayleigh depolarization for $s must be less than one"))
                    FT = promote_type(FT,typeof(float(value)))
                end
            end
            sources[s] isa AbstractString && !isempty(strip(sources[s])) ||
                throw(ArgumentError("Rayleigh provenance for $s must be a nonempty source/method description"))
        end
        snapshot = PrescribedAtmosphere(temperature_K=atmosphere.temperature_K,
            pressure_hPa=atmosphere.pressure_hPa,vmr=atmosphere.vmr)
        return new{FT,typeof(snapshot)}(snapshot,FT.(wavenumber_cm1),
            Dict(s=>FT.(values) for (s,values) in sections),
            Dict(s=>FT.(values) for (s,values) in depol),
            Dict(s=>String(value) for (s,value) in sources))
    end
end

"""
    rayleigh_layer_properties(column, data::ColumnRayleigh;
                              gravity_ms2, wavenumber_cm1)

Assemble molecular scattering optical depth and native Rayleigh expansion
coefficients at every supplied wavelength/layer, without collapsing their
dependence into one band-average or atmosphere-average phase matrix.

Returns `optical_depth` and `species_optical_depth` with dimensionless
`(nWavenumbers,nLayers)` arrays, and `greek_coefs` with each native coefficient
field shaped `(3,nWavenumbers,nLayers)`. Individual coefficients are mixed
with scattering-optical-depth fractions, not VMR fractions or averaged
depolarization. The native `get_greek_rayleigh` determines each component.

`active` is true exactly where total optical depth is positive. At an exact
zero, phase coefficients are undefined and stored as zero placeholders with
`active=false`, not an inferred Rayleigh phase matrix. No epsilon removes a
small contribution. The spectral coordinates are returned in `wavenumber_cm1`.

The column, gravity and data are fixed inputs. No RT model is constructed or
mutated. In particular, these spectrally/layer-resolved coefficients must not
be assigned to a native single-phase-per-band slot. The full physical data
adapters and matching RT bridge still require separate validation.
"""
function rayleigh_layer_properties(column::PrescribedAtmosphere,
                                    data::ColumnRayleigh;
                                    gravity_ms2, wavenumber_cm1)
    validate_atmosphere(column)
    checked = ColumnRayleigh(atmosphere=data.atmosphere,
        wavenumber_cm1=data.wavenumber_cm1,cross_sections_cm2=data.cross_sections_cm2,
        depolarization=data.depolarization,provenance=data.provenance)
    reference = checked.atmosphere
    column.temperature_K == reference.temperature_K &&
        column.pressure_hPa == reference.pressure_hPa && column.vmr == reference.vmr ||
        throw(ArgumentError("Rayleigh data were supplied for a different T/p/composition column"))
    _validate_column_wavenumbers(wavenumber_cm1)
    wavenumber_cm1 == checked.wavenumber_cm1 || throw(ArgumentError(
        "requested wavenumbers differ from the supplied Rayleigh coordinates"))
    columns = hydrostatic_columns(column;gravity_ms2)
    FT = promote_type(eltype(checked.wavenumber_cm1),eltype(columns.total_cm2))
    shape = (length(wavenumber_cm1),nlayers(column))
    tau = zeros(FT,shape)
    species_tau = Dict{Symbol,Matrix{FT}}()
    species_order = sort!(collect(keys(column.vmr)))
    for s in species_order
        values = zeros(FT,shape)
        sigma = checked.cross_sections_cm2[s]
        for layer in 1:shape[2], k in 1:shape[1]
            value = FT(sigma[k,layer])*FT(columns.species_cm2[s][layer])
            isfinite(value) && (sigma[k,layer] == 0 || column.vmr[s][layer] == 0 || value > 0) ||
                throw(ArgumentError("Rayleigh optical depth for $s in layer $layer is not representable at $FT"))
            values[k,layer] = value
            tau[k,layer] += value
            isfinite(tau[k,layer]) || throw(ArgumentError(
                "total Rayleigh optical depth overflows at spectral index $k, layer $layer"))
        end
        species_tau[s] = values
    end
    greek = vSmartMOM.Scattering.GreekCoefs(ntuple(_->zeros(FT,3,shape...),6)...)
    fields = (:α,:β,:γ,:δ,:ϵ,:ζ)
    cache = Dict{FT,vSmartMOM.Scattering.GreekCoefs{FT}}()
    active = tau .> zero(FT)
    for layer in 1:shape[2], k in 1:shape[1]
        active[k,layer] || continue
        for s in species_order
            component_tau = species_tau[s][k,layer]
            iszero(component_tau) && continue
            weight = component_tau/tau[k,layer]
            isfinite(weight) && weight > 0 || throw(ArgumentError(
                "Rayleigh mixture weight for $s at spectral index $k, layer $layer is not representable at $FT"))
            rho = FT(checked.depolarization[s][k,layer])
            component = get!(cache,rho) do
                vSmartMOM.Scattering.get_greek_rayleigh(rho)
            end
            for field in fields
                target = getproperty(greek,field)
                source = getproperty(component,field)
                for coefficient in 1:3
                    target[coefficient,k,layer] += weight*source[coefficient]
                end
            end
        end
    end
    all(field -> all(isfinite,getproperty(greek,field)),fields) ||
        throw(ArgumentError("mixed Rayleigh coefficients are not finite at $FT"))
    return (optical_depth=tau,species_optical_depth=species_tau,
            greek_coefs=greek,active=active,wavenumber_cm1=copy(checked.wavenumber_cm1))
end
