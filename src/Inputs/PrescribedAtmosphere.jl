"""
    PrescribedAtmosphere(; temperature_K, pressure_hPa, vmr)

One user-supplied vertical gas column. Temperatures are layer-center values
in kelvin. Pressure interfaces are in hPa and strictly increase from TOA to
BOA. There must be one more pressure interface than temperature. A zero top
interface is allowed. Gas abundances are dimensionless mole/volume fractions.

`vmr` maps species names to either a scalar constant or a vector with one
value per layer. Include the complete background plus trace composition.
Each layer must close to one within the existing `GasMixture` round-off
tolerance. No remainder gas, renormalization, profile sorting, interpolation,
chemical equilibrium or pressure/temperature clipping is performed.

Species aliases and molecular masses follow `GasMixture`. Per-layer mean
molecular masses are derived from those supplied fractions, not from a
single bulk average. Inputs are copied. Treat stored arrays as read-only
and call `validate_atmosphere` at a computation boundary to detect mutation.

This type validates gas-profile data only. It neither builds RT optical
properties nor proves opacity/scattering support for a species. Particle
layers, planetary gravity and spectroscopy are separate inputs to the
forthcoming restricted reflected-light driver. Existing `run_forward`
methods are not changed or implicitly converted by this constructor.
"""
struct PrescribedAtmosphere{T<:AbstractFloat}
    temperature_K::Vector{T}
    pressure_hPa::Vector{T}
    vmr::Dict{Symbol, Vector{T}}
    mean_molar_mass_amu::Vector{T}

    function PrescribedAtmosphere(; temperature_K, pressure_hPa, vmr)
        temperature_K isa AbstractVector ||
            throw(ArgumentError("temperature_K must be a one-dimensional layer vector"))
        pressure_hPa isa AbstractVector ||
            throw(ArgumentError("pressure_hPa must be a one-dimensional interface vector"))
        isempty(temperature_K) && throw(ArgumentError("temperature_K cannot be empty"))
        n = length(temperature_K)
        length(pressure_hPa) == n+1 || throw(ArgumentError(
            "pressure_hPa must contain nLayers+1 interfaces"))
        vmr isa AbstractDict && !isempty(vmr) ||
            throw(ArgumentError("vmr must be a nonempty complete-composition map"))

        for (name, values) in (("temperature_K",temperature_K), ("pressure_hPa",pressure_hPa))
            for value in values
                value isa Real && !(value isa Bool) && isfinite(value) ||
                    throw(ArgumentError("$name entries must be finite real numbers, not booleans"))
            end
        end
        all(>(0), temperature_K) || throw(ArgumentError("temperature_K must be strictly positive"))
        all(>=(0), pressure_hPa) || throw(ArgumentError("pressure_hPa must be nonnegative"))
        all(pressure_hPa[2:end] .> pressure_hPa[1:end-1]) || throw(ArgumentError(
            "pressure_hPa must strictly increase from TOA to BOA"))

        FT = typeof(float(first(temperature_K)))
        for value in pressure_hPa
            FT = promote_type(FT, typeof(float(value)))
        end
        for value in temperature_K
            FT = promote_type(FT, typeof(float(value)))
        end
        profiles = Dict{Symbol, Any}()
        for (key, values) in vmr
            key isa Union{Symbol, AbstractString} ||
                throw(ArgumentError("vmr species names must be strings or symbols"))
            species = _canonical_species(key)
            haskey(profiles, species) && throw(ArgumentError(
                "duplicate gas species $species, possibly supplied through an alias"))
            values isa Union{Real, AbstractVector} || throw(ArgumentError(
                "vmr[$species] must be a scalar or one-dimensional layer vector"))
            raw = values isa Real ? fill(values, n) : values
            length(raw) == n || throw(ArgumentError(
                "vmr[$species] must have $n layer values"))
            for value in raw
                value isa Real && !(value isa Bool) && isfinite(value) || throw(ArgumentError(
                    "vmr[$species] entries must be finite real fractions, not booleans"))
                0 <= value <= 1 || throw(ArgumentError("vmr[$species] entries must lie in [0,1]"))
                FT = promote_type(FT, typeof(float(value)))
            end
            profiles[species] = raw
        end
        FT <: AbstractFloat || throw(ArgumentError("profile numbers must have a floating-point representation"))
        abundances = Dict{Symbol, Vector{FT}}(s => FT.(values) for (s,values) in profiles)
        masses = Vector{FT}(undef,n)
        species_order = sort!(collect(keys(abundances)))
        for layer in 1:n
            mixture = try
                GasMixture(Dict(s => values[layer] for (s,values) in abundances))
            catch err
                err isa ArgumentError || rethrow()
                throw(ArgumentError("invalid gas composition in layer $layer: $(sprint(showerror,err))"))
            end
            # Stable summation makes the mutation check independent of Dict insertion order.
            masses[layer] = zero(FT)
            for species in species_order
                masses[layer] += mixture[species] * molecular_mass(mixture, species)
            end
        end
        return new{FT}(FT.(temperature_K), FT.(pressure_hPa), abundances, masses)
    end
end

"""Number of supplied atmospheric layers."""
nlayers(p::PrescribedAtmosphere) = length(p.temperature_K)

"""Return a copy of the per-layer mean molecular masses in u."""
mean_molar_mass(p::PrescribedAtmosphere) = copy(p.mean_molar_mass_amu)

"""
    validate_atmosphere(p::PrescribedAtmosphere) -> p

Recheck profile validity and cached composition-derived masses, including
mutations of the stored arrays. An inconsistency is an error, not a request
to sort, normalize or silently repair the atmosphere. This does not validate
spectroscopic coverage or construct RT optical depths.
"""
function validate_atmosphere(p::PrescribedAtmosphere)
    checked = PrescribedAtmosphere(temperature_K=p.temperature_K,
        pressure_hPa=p.pressure_hPa, vmr=p.vmr)
    checked.mean_molar_mass_amu == p.mean_molar_mass_amu || throw(ArgumentError(
        "stored molecular masses no longer match the composition, reconstruct the atmosphere"))
    return p
end
