#=
============================================================================
CrossSectionGrid — per-molecule (T, P, ν) σ grid + multi-perturber mixing
============================================================================

The canonical in-memory representation of a molecule's absorption cross-
section as a function of (T, P, ν), keyed by **perturber**. Each
`perturber` slot stores a `(nν, nP, nT)` σ-cube in Float32. The grid may
retain the source spectral sampling. The legacy `sigma_mix` operation
linearly combines these complete cross sections with supplied weights.
That operation is not, in general, the same as evaluating line profiles
with composition-weighted broadening parameters. Its physical adequacy
must be established for a chosen dataset and atmosphere before use.

# Storage layout

```
struct CrossSectionGrid
    metadata :: NamedTuple              # molecule, isotopologue, line_list, units
    T_grid   :: Vector{Float32}         # K, length nT
    P_grid   :: Vector{Float32}         # bar, length nP (must be > 0 — log-interp uses log10)
    ν_grid   :: Vector{Float64}         # cm⁻¹ (Float64 — high-resolution requires precision)
    sigma    :: Dict{Symbol, Array{Float32, 3}}  # perturber → σ(ν, P, T) cube
end
```

Perturber slots use symbols such as `:H2`, `:He`,
`:self`, `:air` (HITRAN-style), `:N2`, `:O2`, `:CO2`, `:H2O`.

# Interpolation strategy

Per-perturber `σ_p(T_layer, P_layer, ν)`:

1. Locate (`iT_left`, `iT_right`, `wT`) by linear-in-T search/blend.
2. `sigma_at_logP` locates the pressure bracket and weight in log10(P).
   The distinct legacy `sigma_at` function uses linear P instead.
3. Bilinear-blend the four corner ν-vectors into the interpolated σ_p(ν).

If the requested (T_layer, P_layer) falls outside the cube's grid, the
nearest in-grid value is used. That numerical clamping does not establish
physical validity outside the table. Use the separate coverage preflight
when requests must be rejected instead.

# Multi-perturber linear mixing

```
σ_mix(ν, T, P, vmrs::Dict{Symbol, Real}) = Σ_p vmrs[p] · σ_p(ν, T, P)
```

No general accuracy guarantee follows from this linear blend. Perturbers not present in `vmrs`
contribute zero. Perturbers in `vmrs` but missing from the grid raise
an error (catch fail-fast: silent zeros would mask wrong-line-list use).

An empty weight map returns zeros. This legacy routine does not enforce a
closed physical broadener composition. Neither behavior is approval for
silently omitting absorption in a restricted physical calculation.
============================================================================
=#

"""
    CrossSectionGrid(; metadata, T_grid, P_grid, ν_grid, sigma)

Per-molecule (T, P, ν) absorption cross-section grid with per-perturber
σ-cubes. Cross sections and T/p coordinates are stored in Float32, while
wavenumbers are stored in Float64. These storage choices do not establish
adequate spectral resolution or physical validity for a particular scene.

# Fields
- `metadata :: NamedTuple` — `(molecule, isotopologue, line_list,
  units_sigma, units_nu, source)` — pinned at construction; used by
  `ExoMolBackend` and the HDF5 reader/writer.
- `T_grid :: Vector{Float32}` — temperatures (K), strictly increasing.
- `P_grid :: Vector{Float32}` — pressures (bar), strictly increasing,
  `> 0` (log-interpolation requires it).
- `ν_grid :: Vector{Float64}` — wavenumbers (cm⁻¹). Native ExoMol grid,
  not downsampled — `length(ν_grid)` can be 10K–10M.
- `sigma :: Dict{Symbol, Array{Float32, 3}}` — σ(ν, P, T) per perturber.
  All entries must have shape `(length(ν_grid), length(P_grid),
  length(T_grid))`. Keys are perturber symbols (`:H2`, `:He`, `:self`, …).

# Validation
The inner constructor checks:
  * T_grid / P_grid strictly increasing
  * All P_grid > 0
  * All σ-cubes have the right shape
  * No NaN / Inf in σ
  * At least one perturber slot

Mismatches raise `ArgumentError` at construction time.
The constructor is not the strict release preflight. Use
`validate_opacity_grid` and `validate_opacity_coverage` for the additional
axis, units, nonnegativity and query-coverage checks.
"""
struct CrossSectionGrid
    metadata :: NamedTuple
    T_grid   :: Vector{Float32}
    P_grid   :: Vector{Float32}
    ν_grid   :: Vector{Float64}
    sigma    :: Dict{Symbol, Array{Float32, 3}}

    function CrossSectionGrid(; metadata::NamedTuple,
                                T_grid::AbstractVector{<:Real},
                                P_grid::AbstractVector{<:Real},
                                ν_grid::AbstractVector{<:Real},
                                sigma::AbstractDict)
        # ----- Grid sanity ---------------------------------------------
        length(T_grid) ≥ 1 || throw(ArgumentError("T_grid must be non-empty"))
        length(P_grid) ≥ 1 || throw(ArgumentError("P_grid must be non-empty"))
        length(ν_grid) ≥ 1 || throw(ArgumentError("ν_grid must be non-empty"))
        all(T_grid[2:end] .> T_grid[1:end-1]) ||
            throw(ArgumentError("T_grid must be strictly increasing"))
        all(P_grid[2:end] .> P_grid[1:end-1]) ||
            throw(ArgumentError("P_grid must be strictly increasing"))
        all(P_grid .> 0) ||
            throw(ArgumentError("P_grid entries must all be > 0 (log-interp uses log10)"))
        # ν grid need not be uniform (native ExoMol grid can have variable spacing).

        # ----- σ-cube shape + cleanliness ------------------------------
        isempty(sigma) &&
            throw(ArgumentError("sigma must have at least one perturber slot"))
        expected_shape = (length(ν_grid), length(P_grid), length(T_grid))
        sigma_typed = Dict{Symbol, Array{Float32, 3}}()
        for (k, v) in sigma
            ksym = Symbol(k)
            size(v) == expected_shape ||
                throw(ArgumentError(
                    "sigma[$ksym] has shape $(size(v)), expected $expected_shape"))
            v_f32 = convert(Array{Float32, 3}, v)
            any(!isfinite, v_f32) &&
                throw(ArgumentError("sigma[$ksym] contains NaN or Inf"))
            sigma_typed[ksym] = v_f32
        end

        return new(metadata,
                   convert(Vector{Float32}, T_grid),
                   convert(Vector{Float32}, P_grid),
                   convert(Vector{Float64}, ν_grid),
                   sigma_typed)
    end
end

# ============================================================================
# Accessors
# ============================================================================

"""
    perturbers(g::CrossSectionGrid) -> Vector{Symbol}

The list of perturbers this grid has σ-data for (sorted alphabetically
for stable iteration).
"""
perturbers(g::CrossSectionGrid) = sort(collect(keys(g.sigma)))

"""
    nT(g), nP(g), nν(g) -> Int

Convenience for cube-axis lengths.
"""
nT(g::CrossSectionGrid) = length(g.T_grid)
nP(g::CrossSectionGrid) = length(g.P_grid)
nν(g::CrossSectionGrid) = length(g.ν_grid)

Base.show(io::IO, g::CrossSectionGrid) =
    print(io, "CrossSectionGrid(",
              get(g.metadata, :molecule, "?"), "/",
              get(g.metadata, :isotopologue, "?"), "/",
              get(g.metadata, :line_list, "?"),
              ", nT=", nT(g), ", nP=", nP(g), ", nν=", nν(g),
              ", perturbers=", perturbers(g), ")")

# ============================================================================
# Interpolation
# ============================================================================

"""
    interp_weights(grid::AbstractVector, x) -> (i_lo::Int, i_hi::Int, w::Float64)

Linear-interpolation helper: locate the bracket `[grid[i_lo], grid[i_hi]]`
containing `x` and return the bracket indices + the fractional weight
`w ∈ [0, 1]` such that the interpolated value is

```
y = (1 − w) · y[i_lo] + w · y[i_hi]
```

# Out-of-range behaviour
`x < grid[1]` → `(1, 1, 0.0)` (clamp to leftmost).
`x > grid[end]` → `(n, n, 0.0)` (clamp to rightmost).

This helper clamps rather than extrapolates. The caller must separately
decide whether an out-of-range request is permissible. Strict preflight
rejects it instead of interpreting an endpoint value as valid outside coverage.
"""
function interp_weights(grid::AbstractVector, x::Real)
    n = length(grid)
    if x ≤ grid[1]
        return (1, 1, 0.0)
    elseif x ≥ grid[n]
        return (n, n, 0.0)
    end
    # Binary search for the bracket
    i_lo = searchsortedlast(grid, x)
    i_hi = i_lo + 1
    w = (x - grid[i_lo]) / (grid[i_hi] - grid[i_lo])
    return (Int(i_lo), Int(i_hi), Float64(w))
end

"""
    sigma_at(grid::CrossSectionGrid, perturber::Symbol,
              T::Real, P::Real) -> Vector{Float32}

Return σ_perturber(ν) at the given `(T, P)` by **bilinear** interpolation
in `(T, P)`:

  * T is interpolated linearly
  * P is interpolated linearly after the legacy `10^log10(P)` round trip

Use the separate `sigma_at_logP` function for interpolation in `(T, log10(P))`.
Both functions retain out-of-range clamping unless the caller preflights coverage.

Returns the full ν-vector (length `nν(grid)`); the caller is responsible
for further interpolation onto a user-requested ν sub-grid if needed.

Throws `ArgumentError` if `perturber` is not in the grid's sigma dict.
"""
function sigma_at(grid::CrossSectionGrid, perturber::Symbol,
                   T::Real, P::Real)
    haskey(grid.sigma, perturber) ||
        throw(ArgumentError(
            "Perturber $perturber not in grid (have: $(perturbers(grid)))"))
    cube = grid.sigma[perturber]                # (nν, nP, nT)
    iT_lo, iT_hi, wT = interp_weights(grid.T_grid, T)
    iP_lo, iP_hi, wP = interp_weights(grid.P_grid, log10(P) |> x -> 10^x)
    # Bilinear: 4 corner slices, blend along T then along P.
    # For numerical stability we work in Float64 during the blend then
    # cast back to Float32 on output.
    out = similar(cube, Float32, nν(grid))
    @inbounds for k in 1:nν(grid)
        σ_TloPlo = Float64(cube[k, iP_lo, iT_lo])
        σ_TloPhi = Float64(cube[k, iP_hi, iT_lo])
        σ_ThiPlo = Float64(cube[k, iP_lo, iT_hi])
        σ_ThiPhi = Float64(cube[k, iP_hi, iT_hi])
        # This legacy method blends in P, not log10(P).
        σ_Tlo = (1 - wP) * σ_TloPlo + wP * σ_TloPhi
        σ_Thi = (1 - wP) * σ_ThiPlo + wP * σ_ThiPhi
        # Then blend in T.
        out[k] = Float32((1 - wT) * σ_Tlo + wT * σ_Thi)
    end
    return out
end

# Separate helper for the log-pressure interpolation method below.
"""
    interp_weights_logP(P_grid::AbstractVector, P::Real) -> (i_lo, i_hi, w)

Same as `interp_weights` but with both grid and query in `log10` space.
Used by `sigma_at_logP` for the pressure axis.
"""
function interp_weights_logP(P_grid::AbstractVector, P::Real)
    return interp_weights(log10.(P_grid), log10(P))
end

"""
    sigma_at_logP(grid, perturber, T, P)

Return the native spectral cross-section vector by bilinear interpolation in
T and log10(P), with out-of-range clamping. This is the method used by
`sigma_mix`. Preflight coverage separately when clamping must be rejected.
"""
function sigma_at_logP(grid::CrossSectionGrid, perturber::Symbol,
                       T::Real, P::Real)
    haskey(grid.sigma, perturber) ||
        throw(ArgumentError(
            "Perturber $perturber not in grid (have: $(perturbers(grid)))"))
    cube = grid.sigma[perturber]
    iT_lo, iT_hi, wT = interp_weights(grid.T_grid, T)
    iP_lo, iP_hi, wP = interp_weights_logP(grid.P_grid, P)
    out = similar(cube, Float32, nν(grid))
    @inbounds for k in 1:nν(grid)
        σ_TloPlo = Float64(cube[k, iP_lo, iT_lo])
        σ_TloPhi = Float64(cube[k, iP_hi, iT_lo])
        σ_ThiPlo = Float64(cube[k, iP_lo, iT_hi])
        σ_ThiPhi = Float64(cube[k, iP_hi, iT_hi])
        σ_Tlo = (1 - wP) * σ_TloPlo + wP * σ_TloPhi
        σ_Thi = (1 - wP) * σ_ThiPlo + wP * σ_ThiPhi
        out[k] = Float32((1 - wT) * σ_Tlo + wT * σ_Thi)
    end
    return out
end

# ============================================================================
# Multi-perturber linear mixing
# ============================================================================

"""
    sigma_mix(grid::CrossSectionGrid, T::Real, P::Real,
               vmrs::AbstractDict{Symbol, <:Real}) -> Vector{Float32}

Multi-perturber σ at the given `(T, P)` for an atmosphere with the
volume mixing ratios `vmrs`:

```
σ_mix(ν) = Σ_p vmrs[p] · σ_p(T, P, ν)
```

This is a linear blend of complete tabulated cross sections, not a line-profile
calculation with mixture-weighted widths. Used by the legacy `ExoMolBackend`.
The weights and their closure are not validated here. An empty map returns zeros.

# Missing-perturber policy
Perturbers in `vmrs` that are NOT present in the grid raise an
`ArgumentError` (fail-fast — silently using zero would mask a wrong-
line-list configuration). Perturbers in the grid that are NOT in
`vmrs` are skipped (correct semantics: zero VMR → no contribution).
"""
function sigma_mix(grid::CrossSectionGrid, T::Real, P::Real,
                    vmrs::AbstractDict{Symbol, <:Real})
    # Verify every requested perturber is in the grid (fail-fast).
    for p in keys(vmrs)
        haskey(grid.sigma, p) ||
            throw(ArgumentError(
                "Perturber $p requested in vmrs but not in grid " *
                "(grid has: $(perturbers(grid))). " *
                "Use a different opacity table or remove from VMRs."))
    end

    out = zeros(Float32, nν(grid))
    for (p, vmr) in vmrs
        # Skip zero-VMR perturbers (cheap branch; common in pure-H₂/He BDs)
        vmr == 0 && continue
        σ_p = sigma_at_logP(grid, p, T, P)
        @inbounds @simd for k in eachindex(out)
            out[k] += Float32(vmr) * σ_p[k]
        end
    end
    return out
end
