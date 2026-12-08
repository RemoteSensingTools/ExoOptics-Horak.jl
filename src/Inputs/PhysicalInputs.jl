#=
============================================================================
PhysicalInputs — bulk-planet and bulk-gas input contracts
============================================================================

These types hold the two physical quantities needed by the hydrostatic
column-density conversion in the production forward model:

  * surface gravity, derived from a planet's mass and radius; and
  * mean molecular mass, derived from an explicitly closed gas mixture.

Both remain optional on `ExoParams` so geometry-only workflows do not need
to invent atmospheric physics. `validate_production` is the boundary that
requires them for a physical forward calculation.
============================================================================
=#

"""IAU 2015 nominal terrestrial mass parameter, `GM`, in m³ s⁻²."""
const IAU_NOMINAL_TERRESTRIAL_GM = 3.986004e14

"""IAU 2015 nominal terrestrial equatorial radius in metres."""
const IAU_NOMINAL_TERRESTRIAL_RADIUS = 6.3781e6

"""
    PlanetBulkProperties(mass_earth, radius_earth)
    PlanetBulkProperties(; mass_earth, radius_earth)

Bulk planetary properties constructed from mass and radius in nominal Earth
units. Surface gravity is derived as

```math
g = \\frac{(M/M_\\oplus)\\,(GM)_\\oplus^N}
         {[(R/R_\\oplus)\\,R_\\oplus^N]^2}.
```

Using the IAU nominal terrestrial mass parameter and radius avoids folding a
separately rounded value of `G` or an uncertain SI Earth mass into the
conversion. All inputs must be finite and strictly positive.

Fields are stored in both user-facing Earth units (`mass_earth`,
`radius_earth`) and solver-facing SI (`gm_m3_s2`, `radius_m`, `g_ms2`).
"""
struct PlanetBulkProperties{T<:AbstractFloat}
    mass_earth :: T
    radius_earth :: T
    gm_m3_s2 :: T
    radius_m :: T
    g_ms2 :: T
end

function PlanetBulkProperties(mass_earth::Real, radius_earth::Real)
    T = promote_type(typeof(float(mass_earth)), typeof(float(radius_earth)))
    M = T(mass_earth)
    R = T(radius_earth)
    isfinite(M) && M > zero(T) ||
        throw(ArgumentError("mass_earth must be finite and positive (got $mass_earth)"))
    isfinite(R) && R > zero(T) ||
        throw(ArgumentError("radius_earth must be finite and positive (got $radius_earth)"))

    gm = M * T(IAU_NOMINAL_TERRESTRIAL_GM)
    radius_m = R * T(IAU_NOMINAL_TERRESTRIAL_RADIUS)
    return PlanetBulkProperties{T}(M, R, gm, radius_m, gm / radius_m^2)
end

PlanetBulkProperties(; mass_earth::Real, radius_earth::Real) =
    PlanetBulkProperties(mass_earth, radius_earth)

PlanetBulkProperties{T}(p::PlanetBulkProperties) where {T<:AbstractFloat} =
    PlanetBulkProperties{T}(T(p.mass_earth), T(p.radius_earth),
                            T(p.gm_m3_s2), T(p.radius_m), T(p.g_ms2))

"""
    surface_gravity(planet::PlanetBulkProperties)

Surface gravity in m s⁻², derived from the planet's mass and radius.
"""
@inline surface_gravity(p::PlanetBulkProperties) = p.g_ms2

function Base.show(io::IO, p::PlanetBulkProperties{T}) where {T}
    print(io, "PlanetBulkProperties{$T}(mass_earth=", p.mass_earth,
          ", radius_earth=", p.radius_earth,
          ", g_ms2=", p.g_ms2, ")")
end

# Standard atomic weights (u, numerically equal to g mol⁻¹ for molar mass)
# for the atmospheric elements supported by ExoOptics's current chemistry and
# opacity examples. Values follow conventional abridged standard weights;
# molecular-mass precision is comfortably finer than atmospheric-composition
# uncertainties.
const _ATOMIC_MASS_U = Dict{String, Float64}(
    "H"  => 1.00794,
    "He" => 4.002602,
    "C"  => 12.0107,
    "N"  => 14.0067,
    "O"  => 15.9994,
    "F"  => 18.998403163,
    "Ne" => 20.1797,
    "Na" => 22.98976928,
    "Mg" => 24.305,
    "Al" => 26.9815385,
    "Si" => 28.0855,
    "P"  => 30.973761998,
    "S"  => 32.065,
    "Cl" => 35.453,
    "Ar" => 39.948,
    "K"  => 39.0983,
    "Ca" => 40.078,
    "Ti" => 47.867,
    "V"  => 50.9415,
    "Fe" => 55.845,
)

const _SPECIAL_MOLECULAR_MASS_U = Dict{Symbol, Float64}(
    :Air => 28.96546,
)

# Keys are lower-case with whitespace, `_`, and `-` removed. Formula aliases
# are included deliberately: map/YAML input commonly arrives lower-cased.
const _SPECIES_ALIASES = Dict{String, Symbol}(
    "h2" => :H2,
    "hydrogen" => :H2,
    "molecularhydrogen" => :H2,
    "he" => :He,
    "helium" => :He,
    "n2" => :N2,
    "nitrogen" => :N2,
    "molecularnitrogen" => :N2,
    "o2" => :O2,
    "oxygen" => :O2,
    "molecularoxygen" => :O2,
    "h2o" => :H2O,
    "water" => :H2O,
    "watervapor" => :H2O,
    "watervapour" => :H2O,
    "co2" => :CO2,
    "carbondioxide" => :CO2,
    "co" => :CO,
    "carbonmonoxide" => :CO,
    "ch4" => :CH4,
    "methane" => :CH4,
    "nh3" => :NH3,
    "ammonia" => :NH3,
    "o3" => :O3,
    "ozone" => :O3,
    "so2" => :SO2,
    "sulfurdioxide" => :SO2,
    "sulphurdioxide" => :SO2,
    "hcn" => :HCN,
    "hydrogencyanide" => :HCN,
    "ar" => :Ar,
    "argon" => :Ar,
    "ne" => :Ne,
    "neon" => :Ne,
    "na" => :Na,
    "sodium" => :Na,
    "k" => :K,
    "potassium" => :K,
    "tio" => :TiO,
    "titaniumoxide" => :TiO,
    "vo" => :VO,
    "vanadiumoxide" => :VO,
    "air" => :Air,
    "dryair" => :Air,
)

const _SUBSCRIPT_DIGITS = Dict(
    '₀' => '0', '₁' => '1', '₂' => '2', '₃' => '3', '₄' => '4',
    '₅' => '5', '₆' => '6', '₇' => '7', '₈' => '8', '₉' => '9',
)

function _ascii_subscripts(s::AbstractString)
    io = IOBuffer()
    for c in s
        print(io, get(_SUBSCRIPT_DIGITS, c, c))
    end
    return String(take!(io))
end

function _canonical_species(species::Union{Symbol, AbstractString})
    raw = strip(_ascii_subscripts(String(species)))
    isempty(raw) && throw(ArgumentError("gas species name cannot be empty"))
    alias_key = lowercase(replace(raw, r"[\s_-]+" => ""))
    return get(_SPECIES_ALIASES, alias_key, Symbol(raw))
end

"""
    molecular_mass(species) -> Float64

Molecular mass in unified atomic mass units (u), numerically equal to the
molar mass in g mol⁻¹. `species` may be a chemical-formula `Symbol`/string or
a common gas alias such as `"hydrogen"`, `"water_vapor"`, or `"dry air"`.

Formula parsing supports ordinary neutral formulae composed from the elements
listed by ExoOptics (for example `H2`, `CO2`, `NH3`, `TiO`). Parentheses,
charges, and isotope labels are intentionally rejected rather than guessed.
"""
function molecular_mass(species::Union{Symbol, AbstractString})
    canonical = _canonical_species(species)
    haskey(_SPECIAL_MOLECULAR_MASS_U, canonical) &&
        return _SPECIAL_MOLECULAR_MASS_U[canonical]

    formula = String(canonical)
    token_re = r"([A-Z][a-z]?)(\d*)"
    cursor = 1
    mass = 0.0
    found = false
    for m in eachmatch(token_re, formula)
        m.offset == cursor ||
            throw(ArgumentError("unsupported molecular formula '$formula'"))
        element = m.captures[1]
        haskey(_ATOMIC_MASS_U, element) ||
            throw(ArgumentError(
                "unknown element '$element' in molecular formula '$formula'"))
        count_text = m.captures[2]
        count = isempty(count_text) ? 1 : parse(Int, count_text)
        count ≥ 1 ||
            throw(ArgumentError("atom counts must be positive in '$formula'"))
        mass += _ATOMIC_MASS_U[element] * count
        cursor = m.offset + ncodeunits(m.match)
        found = true
    end
    found && cursor == ncodeunits(formula) + 1 ||
        throw(ArgumentError("unsupported molecular formula '$formula'"))
    return mass
end

"""
    GasMixture(composition)
    parse_gas_mixture(composition)

Closed bulk-gas mixture expressed as volume/mole fractions. `composition` may
be a map or a compact string. Supported string forms may be mixed:

```julia
GasMixture("0.85*H2 + 0.15*He")
GasMixture("H2=8.5e-1, helium:1.5E-1")
GasMixture(Dict(:N2 => 0.78, :O2 => 0.21, :Ar => 0.01))
```

The `*` between a coefficient and species is optional. Scientific notation,
including a `+` exponent sign, is accepted without confusing that sign for a
mixture separator. Common names are canonicalised to formula symbols.

Fractions must be finite, non-negative, and sum to one within a few units of
floating-point roundoff. The constructor never silently renormalises an open
or overfull mixture. `mean_molar_mass(mix)` is in u (equivalently g mol⁻¹).
"""
struct GasMixture{T<:AbstractFloat}
    vmr :: Dict{Symbol, T}
    molecular_masses_amu :: Dict{Symbol, T}
    mean_molar_mass_amu :: T
end

function _validated_gas_mixture(composition::AbstractDict)
    isempty(composition) &&
        throw(ArgumentError("gas mixture must contain at least one species"))

    value_types = Type[]
    for value in values(composition)
        value isa Real && !(value isa Bool) ||
            throw(ArgumentError(
                "gas-mixture fractions must be real numbers (got $(repr(value)))"))
        push!(value_types, typeof(float(value)))
    end
    T = promote_type(value_types...)
    T <: AbstractFloat || (T = Float64)

    vmr = Dict{Symbol, T}()
    for (raw_species, raw_fraction) in composition
        raw_species isa Union{Symbol, AbstractString} ||
            throw(ArgumentError(
                "gas-mixture species keys must be strings or symbols " *
                "(got $(repr(raw_species)))"))
        species = _canonical_species(raw_species)
        haskey(vmr, species) &&
            throw(ArgumentError(
                "gas species '$species' appears more than once (possibly via an alias)"))
        fraction = T(raw_fraction)
        isfinite(fraction) && fraction ≥ zero(T) ||
            throw(ArgumentError(
                "fraction for $species must be finite and non-negative (got $raw_fraction)"))
        fraction ≤ one(T) ||
            throw(ArgumentError(
                "fraction for $species must not exceed one (got $raw_fraction)"))
        vmr[species] = fraction
    end

    total = sum(values(vmr); init = zero(T))
    tolerance = T(16 * max(length(vmr), 1)) * eps(T)
    abs(total - one(T)) ≤ tolerance ||
        throw(ArgumentError(
            "gas-mixture fractions must sum to 1 (got $total); values are not normalised automatically"))

    masses = Dict{Symbol, T}()
    mbar = zero(T)
    for (species, fraction) in vmr
        mass = T(molecular_mass(species))
        masses[species] = mass
        mbar += fraction * mass
    end
    return GasMixture{T}(vmr, masses, mbar)
end

GasMixture(composition::AbstractDict) = _validated_gas_mixture(composition)

const _MIX_NUMBER_PATTERN =
    raw"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?"
const _MIX_SPECIES_PATTERN = raw"[A-Za-z][A-Za-z0-9_-]*"
const _MIX_TERM_RE = Regex(
    "(?:($_MIX_SPECIES_PATTERN)\\s*(?:=|:)\\s*($_MIX_NUMBER_PATTERN))" *
    "|(?:($_MIX_NUMBER_PATTERN)\\s*\\*?\\s*($_MIX_SPECIES_PATTERN))")

function GasMixture(description::AbstractString)
    text = strip(_ascii_subscripts(description))
    isempty(text) && throw(ArgumentError("gas-mixture string cannot be empty"))

    composition = Dict{Symbol, Float64}()
    cursor = 1
    found = false
    for m in eachmatch(_MIX_TERM_RE, text)
        gap = cursor < m.offset ? strip(SubString(text, cursor, m.offset - 1)) : ""
        isempty(gap) || gap in (",", ";", "+") ||
            throw(ArgumentError(
                "could not parse gas-mixture text near $(repr(gap)) in $(repr(description))"))

        species_text = m.captures[1] === nothing ? m.captures[4] : m.captures[1]
        fraction_text = m.captures[2] === nothing ? m.captures[3] : m.captures[2]
        species = _canonical_species(species_text)
        haskey(composition, species) &&
            throw(ArgumentError(
                "gas species '$species' appears more than once (possibly via an alias)"))
        composition[species] = parse(Float64, fraction_text)
        cursor = m.offset + ncodeunits(m.match)
        found = true
    end

    trailing = cursor ≤ ncodeunits(text) ? strip(SubString(text, cursor)) : ""
    found || throw(ArgumentError("could not parse gas-mixture string $(repr(description))"))
    isempty(trailing) ||
        throw(ArgumentError(
            "could not parse trailing gas-mixture text $(repr(trailing)) in $(repr(description))"))
    return _validated_gas_mixture(composition)
end

parse_gas_mixture(composition::Union{AbstractString, AbstractDict}) =
    GasMixture(composition)

GasMixture{T}(m::GasMixture) where {T<:AbstractFloat} =
    GasMixture{T}(Dict{Symbol, T}(k => T(v) for (k, v) in m.vmr),
                  Dict{Symbol, T}(k => T(v) for (k, v) in m.molecular_masses_amu),
                  T(m.mean_molar_mass_amu))

"""
    mean_molar_mass(mixture::GasMixture)

VMR-weighted mean molecular mass in u (numerically g mol⁻¹).
"""
@inline mean_molar_mass(m::GasMixture) = m.mean_molar_mass_amu

"""
    molecular_mass(mixture::GasMixture, species)

Return the cached molecular mass for a constituent of `mixture`.
"""
function molecular_mass(m::GasMixture, species::Union{Symbol, AbstractString})
    canonical = _canonical_species(species)
    haskey(m.molecular_masses_amu, canonical) ||
        throw(KeyError(canonical))
    return m.molecular_masses_amu[canonical]
end

Base.length(m::GasMixture) = length(m.vmr)
Base.getindex(m::GasMixture, species::Union{Symbol, AbstractString}) =
    m.vmr[_canonical_species(species)]

function Base.show(io::IO, m::GasMixture{T}) where {T}
    ordered = sort!(collect(m.vmr); by = pair -> String(first(pair)))
    body = join(("$(species)=$(fraction)" for (species, fraction) in ordered), ", ")
    print(io, "GasMixture{$T}(", body,
          "; mean_molar_mass_amu=", m.mean_molar_mass_amu, ")")
end
