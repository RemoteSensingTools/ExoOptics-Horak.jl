"""
    ColumnAbsorption(; atmosphere, wavenumber_cm1, cross_sections_cm2, provenance)

Per-species absorption cross sections evaluated for exactly one supplied
`PrescribedAtmosphere`. Each matrix has shape `(nWavenumbers,nLayers)` and
units cm^2/molecule. Wavenumbers are positive, finite and strictly increasing
in cm^-1. Include every atmospheric species explicitly, even when a species
has a declared zero absorption contribution in the selected window.

`provenance` gives a nonempty source/method description for each species.
These descriptions are user declarations, not automatically verified physical
validity. The constructor verifies dimensions, complete species accounting,
finite nonnegative values and the input profile. It copies all inputs.

Cross sections must already include the selected composition/broadening
physics at the supplied T/p and spectral points. This type does not choose
line lists, blend broadener-specific cross sections, interpolate spectra,
or prove line-list completeness, spectral resolution or data rights.

Treat stored containers as read-only. A calculation rechecks them and matches
the profile and spectral coordinates before forming optical depths. This
preprocessing object is not a reflected-light driver or a physical benchmark.
"""
struct ColumnAbsorption{T<:AbstractFloat,P<:PrescribedAtmosphere}
    atmosphere::P
    wavenumber_cm1::Vector{T}
    cross_sections_cm2::Dict{Symbol,Matrix{T}}
    provenance::Dict{Symbol,String}

    function ColumnAbsorption(; atmosphere::PrescribedAtmosphere,
                                wavenumber_cm1, cross_sections_cm2, provenance)
        validate_atmosphere(atmosphere)
        _validate_column_wavenumbers(wavenumber_cm1)
        cross_sections_cm2 isa AbstractDict || throw(ArgumentError(
            "cross_sections_cm2 must map every atmospheric species to a matrix"))
        provenance isa AbstractDict || throw(ArgumentError(
            "provenance must map every atmospheric species to a source/method description"))
        sections = _canonical_column_map(cross_sections_cm2, "cross_sections_cm2")
        sources = _canonical_column_map(provenance, "provenance")
        Set(keys(sections)) == Set(keys(atmosphere.vmr)) || throw(ArgumentError(
            "cross_sections_cm2 must account for exactly all atmospheric species, including explicit zeros"))
        Set(keys(sources)) == Set(keys(sections)) || throw(ArgumentError(
            "provenance must account for exactly all cross-section species"))
        shape = (length(wavenumber_cm1), nlayers(atmosphere))
        FT = eltype(atmosphere.temperature_K)
        for value in wavenumber_cm1
            FT = promote_type(FT, typeof(float(value)))
        end
        for (s, values) in sections
            values isa AbstractMatrix && size(values) == shape ||
                throw(ArgumentError("cross sections for $s must be a matrix of shape $shape"))
            for value in values
                value isa Real && !(value isa Bool) && isfinite(value) && value >= 0 ||
                    throw(ArgumentError("cross sections for $s must be finite nonnegative real values"))
                FT = promote_type(FT, typeof(float(value)))
            end
            sources[s] isa AbstractString && !isempty(strip(sources[s])) ||
                throw(ArgumentError("provenance for $s must be a nonempty source/method description"))
        end
        copied = Dict{Symbol,Matrix{FT}}(s => FT.(values) for (s,values) in sections)
        snapshot = PrescribedAtmosphere(temperature_K=atmosphere.temperature_K,
            pressure_hPa=atmosphere.pressure_hPa, vmr=atmosphere.vmr)
        return new{FT,typeof(snapshot)}(snapshot, FT.(wavenumber_cm1), copied,
            Dict(s=>String(value) for (s,value) in sources))
    end
end

function _canonical_column_map(mapping::AbstractDict, name)
    canonical = Dict{Symbol,Any}()
    for (key,value) in mapping
        key isa Union{Symbol,AbstractString} || throw(ArgumentError(
            "$name species names must be strings or symbols"))
        s = _canonical_species(key)
        haskey(canonical,s) && throw(ArgumentError("duplicate species $s in $name"))
        canonical[s] = value
    end
    return canonical
end

function _validate_column_wavenumbers(wavenumbers)
    wavenumbers isa AbstractVector && !isempty(wavenumbers) ||
        throw(ArgumentError("wavenumber_cm1 must be a nonempty one-dimensional vector"))
    all(x -> x isa Real && !(x isa Bool) && isfinite(x) && x > 0, wavenumbers) ||
        throw(ArgumentError("wavenumber_cm1 values must be finite positive real numbers"))
    all(wavenumbers[2:end] .> wavenumbers[1:end-1]) ||
        throw(ArgumentError("wavenumber_cm1 must be strictly increasing"))
    return nothing
end

"""
    absorption_optical_depth(column, absorption::ColumnAbsorption;
                             gravity_ms2, wavenumber_cm1)

Assemble one `(nWavenumbers,nLayers)` absorption optical-depth matrix using
`tau = sum_species(cross_section_cm2 * species_column_cm2)`. The supplied
profile and requested spectral grid must equal the cross-section coordinates.
No profile remapping, gas substitution, implicit transparent gas or silent
spectral resampling is performed. All atmospheric species are explicit.

Calls `hydrostatic_columns` with the user's constant gravity, including its
layer-dependent composition-derived molecular masses. The result is new
storage and is not injected into a native RT model or added to an existing
opacity source. Physical cross-section/broadening validity remains a separate
data-validation requirement. Historical `fill_tau_abs!` behavior is unchanged.
"""
function absorption_optical_depth(column::PrescribedAtmosphere,
                                  absorption::ColumnAbsorption;
                                  gravity_ms2, wavenumber_cm1)
    validate_atmosphere(column)
    reference = absorption.atmosphere
    validate_atmosphere(reference)
    column.temperature_K == reference.temperature_K &&
        column.pressure_hPa == reference.pressure_hPa && column.vmr == reference.vmr ||
        throw(ArgumentError("cross sections were supplied for a different T/p/composition column"))
    _validate_column_wavenumbers(absorption.wavenumber_cm1)
    _validate_column_wavenumbers(wavenumber_cm1)
    wavenumber_cm1 == absorption.wavenumber_cm1 || throw(ArgumentError(
        "requested wavenumbers differ from the supplied cross-section coordinates"))
    Set(keys(absorption.cross_sections_cm2)) == Set(keys(column.vmr)) &&
        Set(keys(absorption.provenance)) == Set(keys(column.vmr)) || throw(ArgumentError(
            "cross-section/provenance species no longer match the complete atmosphere"))
    columns = hydrostatic_columns(column; gravity_ms2)
    shape = (length(wavenumber_cm1), nlayers(column))
    FT = promote_type(eltype(absorption.wavenumber_cm1), eltype(columns.total_cm2))
    tau = zeros(FT,shape)
    for s in sort!(collect(keys(column.vmr)))
        sigma = absorption.cross_sections_cm2[s]
        size(sigma) == shape && all(x -> isfinite(x) && x >= 0, sigma) ||
            throw(ArgumentError("cross sections for $s are invalid or no longer match the column dimensions"))
        !isempty(strip(absorption.provenance[s])) ||
            throw(ArgumentError("source/method description for $s is missing"))
        for layer in 1:shape[2], k in 1:shape[1]
            contribution = FT(sigma[k,layer]) * FT(columns.species_cm2[s][layer])
            isfinite(contribution) && (sigma[k,layer] == 0 ||
                column.vmr[s][layer] == 0 || contribution > 0) || throw(ArgumentError(
                    "absorption optical depth for $s in layer $layer is not representable at $FT"))
            tau[k,layer] += contribution
            isfinite(tau[k,layer]) || throw(ArgumentError(
                "total absorption optical depth overflows at spectral index $k, layer $layer"))
        end
    end
    return tau
end
