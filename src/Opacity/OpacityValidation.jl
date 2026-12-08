"""
    validate_opacity_grid(grid::CrossSectionGrid) -> grid

Strict preflight for a tabulated absorption grid. All axes must be nonempty,
finite, positive and strictly increasing. Cross sections must be finite,
nonnegative and match the axes. Metadata must explicitly state
`units_sigma="cm^2/molecule"` and `units_nu="cm^-1"`. The existing grid
contract uses kelvin and bar for its temperature and pressure axes.

This does not repair, reorder, clip or convert a table. It does not validate
line-list completeness, broadening physics, spectral resolution or data rights.
Call once before a computation, not at every disk node. Existing interpolation
functions retain their historical behavior unless the caller invokes preflight.
"""
function validate_opacity_grid(grid::CrossSectionGrid)
    get(grid.metadata, :units_sigma, nothing) == "cm^2/molecule" ||
        throw(ArgumentError("opacity metadata must declare units_sigma=cm^2/molecule"))
    get(grid.metadata, :units_nu, nothing) == "cm^-1" ||
        throw(ArgumentError("opacity metadata must declare units_nu=cm^-1"))
    for (name, axis) in (("T_grid [K]", grid.T_grid),
                         ("P_grid [bar]", grid.P_grid),
                         ("wavenumber grid [cm^-1]", grid.ν_grid))
        isempty(axis) && throw(ArgumentError("$name must not be empty"))
        all(x -> isfinite(x) && x > 0, axis) ||
            throw(ArgumentError("$name must contain finite positive values"))
        all(axis[2:end] .> axis[1:end-1]) ||
            throw(ArgumentError("$name must be strictly increasing"))
    end
    isempty(grid.sigma) && throw(ArgumentError("opacity grid has no perturber data"))
    shape = (length(grid.ν_grid), length(grid.P_grid), length(grid.T_grid))
    for (species, cube) in grid.sigma
        size(cube) == shape || throw(ArgumentError(
            "opacity cube $species has shape $(size(cube)), expected $shape"))
        all(x -> isfinite(x) && x >= 0, cube) || throw(ArgumentError(
            "opacity cube $species must contain finite nonnegative cross sections"))
    end
    return grid
end

"""
    validate_opacity_coverage(grid::CrossSectionGrid;
        temperature_K, pressure_bar, wavenumber_cm1) -> grid

Validate the grid and a supplied list of layer queries before interpolation.
Temperature and pressure must be equal-length, nonempty layer vectors.
Wavenumbers must be a nonempty, strictly increasing vector. Every requested
value must be finite, positive and inside the table's stored closed interval.
Bounds comparisons use the stored values with no epsilon extension. A
singleton table axis therefore accepts only that stored value.

No extrapolation, endpoint clamping or silent sorting is permitted by this
preflight. It does not infer layer midpoint pressures or select broadener
weights. It is separate from the legacy interpolation methods, which are not
changed here. Passing coverage checks does not establish that a table has the
correct composition, broadening, line list or resolution for a physical scene.
"""
function validate_opacity_coverage(grid::CrossSectionGrid;
                                   temperature_K, pressure_bar, wavenumber_cm1)
    validate_opacity_grid(grid)
    for (name, query) in (("temperature_K", temperature_K),
                          ("pressure_bar", pressure_bar),
                          ("wavenumber_cm1", wavenumber_cm1))
        query isa AbstractVector && !isempty(query) ||
            throw(ArgumentError("$name must be a nonempty one-dimensional vector"))
        all(x -> x isa Real && !(x isa Bool) && isfinite(x) && x > 0, query) ||
            throw(ArgumentError("$name must contain finite positive real numbers, not booleans"))
    end
    length(temperature_K) == length(pressure_bar) || throw(ArgumentError(
        "temperature_K and pressure_bar must contain the same number of layer queries"))
    all(wavenumber_cm1[2:end] .> wavenumber_cm1[1:end-1]) || throw(ArgumentError(
        "wavenumber_cm1 must be strictly increasing"))
    for (name, query, axis) in (("temperature_K", temperature_K, grid.T_grid),
                               ("pressure_bar", pressure_bar, grid.P_grid),
                               ("wavenumber_cm1", wavenumber_cm1, grid.ν_grid))
        for (i, value) in enumerate(query)
            first(axis) <= value <= last(axis) || throw(ArgumentError(
                "$name[$i]=$value is outside the stored opacity range " *
                "[$(first(axis)), $(last(axis))], clamping is not permitted by preflight"))
        end
    end
    return grid
end

function _opacity_request_label(value, name)
    value isa Union{Symbol,AbstractString} && !isempty(strip(String(value))) ||
        throw(ArgumentError("$name must be a nonempty string or symbol"))
    return Symbol(strip(String(value)))
end

"""
    validate_opacity_request(grid::CrossSectionGrid; absorber, perturber_vmrs,
        temperature_K, pressure_bar, wavenumber_cm1) -> grid

Strict table-request preflight, including `validate_opacity_coverage`.
`metadata.molecule` must match `absorber`. `metadata.line_list` and
`metadata.source` must be nonempty strings identifying the supplied data.
Labels are case-sensitive, with surrounding whitespace removed. No chemical
aliases, isotope substitutions or automatic absorber-to-`:self` mapping apply.

`perturber_vmrs` is a vector with one complete broadener-fraction dictionary
per layer query. Each fraction must be finite and in [0,1]. Each dictionary
must close to one within the existing gas-input round-off rule
`16*nPartners*eps(FT)`, using the promoted floating type of its fractions.
Values are neither normalized nor changed. Every strictly positive fraction,
however small, requires the exact partner label in `grid.sigma`. An explicitly
zero partner does not require a table. Empty maps are errors, not transparent gas.

This checks a declared broadener request, not its derivation from an atmospheric
profile or the physical accuracy of broadening data. In particular, it does
not group N2/O2 into `:air`, infer a background gas, certify a line list,
interpolate or linearly mix pure-broadener cross sections. Availability of all
requested partner tables is necessary, not sufficient, for a valid mixture.
The physical data adapter must still validate its composition/broadening method.
Historical interpolation and opacity backends are unchanged. Call preflight
once before evaluation, not at every disk node.
"""
function validate_opacity_request(grid::CrossSectionGrid; absorber, perturber_vmrs,
                                  temperature_K, pressure_bar, wavenumber_cm1)
    validate_opacity_coverage(grid; temperature_K, pressure_bar, wavenumber_cm1)
    requested = _opacity_request_label(absorber,"absorber")
    stored = _opacity_request_label(get(grid.metadata,:molecule,nothing),"metadata.molecule")
    requested == stored || throw(ArgumentError(
        "requested absorber $requested does not match table molecule $stored"))
    for name in (:line_list,:source)
        value = get(grid.metadata,name,nothing)
        value isa AbstractString && !isempty(strip(value)) || throw(ArgumentError(
            "metadata.$name must be a nonempty data-identity string"))
    end
    perturber_vmrs isa AbstractVector && length(perturber_vmrs) == length(temperature_K) ||
        throw(ArgumentError("perturber_vmrs must contain one broadener map per layer query"))
    for (layer,composition) in enumerate(perturber_vmrs)
        composition isa AbstractDict && !isempty(composition) || throw(ArgumentError(
            "broadener map in layer $layer must be a nonempty complete composition"))
        fractions = Dict{Symbol,Real}()
        FT = Union{}
        for (label,value) in composition
            partner = _opacity_request_label(label,"broadener in layer $layer")
            haskey(fractions,partner) && throw(ArgumentError(
                "duplicate broadener $partner in layer $layer"))
            value isa Real && !(value isa Bool) && isfinite(value) && 0 <= value <= 1 ||
                throw(ArgumentError("fraction for $partner in layer $layer must be finite and in [0,1]"))
            fractions[partner] = value
            FT = promote_type(FT,typeof(float(value)))
            value == 0 || haskey(grid.sigma,partner) || throw(ArgumentError(
                "missing $partner broadening data for absorber $requested in layer $layer, no positive partner is dropped"))
        end
        FT <: AbstractFloat || throw(ArgumentError(
            "broadener fractions in layer $layer need a floating-point representation"))
        total = zero(FT)
        for partner in sort!(collect(keys(fractions)))
            value = FT(fractions[partner])
            isfinite(value) && (fractions[partner] == 0 || value > 0) ||
                throw(ArgumentError("fraction for $partner in layer $layer is not representable at $FT"))
            total += value
        end
        tolerance = FT(16length(fractions))*eps(FT)
        abs(total-one(FT)) <= tolerance || throw(ArgumentError(
            "broadener fractions in layer $layer must sum to 1 (got $total), no automatic normalization"))
    end
    return grid
end
