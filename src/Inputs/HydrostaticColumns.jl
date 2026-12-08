"""
    hydrostatic_columns(column::PrescribedAtmosphere; gravity_ms2)

Convert the supplied pressure-layer thicknesses to molecular columns. Gravity
is an explicit, finite positive constant in m/s^2 across this column. The
layer composition and mean molecular mass come from `column`, not a dry-air
or H2/He default. The existing pressure-column approximation is

    N_l = delta_p_l / (gravity_ms2 * mean_mass_l * atomic_mass_kg).

Returns `total_cm2` (molecules/cm^2), `species_cm2` (the same units, keyed by
species), `temperature_K`, and arithmetic layer-midpoint `pressure_bar`.
Profile pressures remain in hPa. The existing conversion value
`atomic_mass_kg = 1.66053907e-27` is retained. No altitude-dependent gravity,
equilibrium chemistry, opacity or scattering data are inferred here.

Inputs are revalidated and returned arrays do not alias the input column.
The pressure-midpoint rule matches the existing absorption interface. It is
not an optical-depth integration or a guarantee that a thick layer resolves
the vertical atmosphere adequately.
"""
function hydrostatic_columns(column::PrescribedAtmosphere; gravity_ms2)
    validate_atmosphere(column)
    gravity_ms2 isa Real && !(gravity_ms2 isa Bool) &&
        isfinite(gravity_ms2) && gravity_ms2 > 0 || throw(ArgumentError(
            "gravity_ms2 must be a finite positive real constant, not a boolean"))
    FT = promote_type(eltype(column.temperature_K), typeof(float(gravity_ms2)))
    g = FT(gravity_ms2)
    atomic_mass_kg = FT(1.66053907e-27)
    n = nlayers(column)
    total = Vector{FT}(undef,n)
    pressure = Vector{FT}(undef,n)
    species = Dict(s => Vector{FT}(undef,n) for s in keys(column.vmr))
    for layer in 1:n
        top = FT(column.pressure_hPa[layer])
        bottom = FT(column.pressure_hPa[layer+1])
        mass = FT(column.mean_molar_mass_amu[layer]) * atomic_mass_kg
        # hPa -> Pa, then molecules/m^2 -> molecules/cm^2.
        total[layer] = ((bottom-top) * FT(100)) / (g * mass) * FT(1e-4)
        pressure[layer] = (top/FT(2) + bottom/FT(2)) / FT(1000)
        isfinite(total[layer]) && total[layer] > 0 &&
            isfinite(pressure[layer]) && pressure[layer] > 0 || throw(ArgumentError(
                "layer $layer cannot be represented as a finite positive column at $FT"))
        for (s, fraction) in column.vmr
            value = FT(fraction[layer]) * total[layer]
            isfinite(value) && (fraction[layer] == 0 || value > 0) ||
                throw(ArgumentError("molecular column for $s in layer $layer is not representable at $FT"))
            species[s][layer] = value
        end
    end
    return (total_cm2=total, species_cm2=species,
            temperature_K=FT.(column.temperature_K), pressure_bar=pressure)
end
