"""Standalone ideal control for the experimental owning-column interface.

No molecular spectroscopy, physical atmosphere or cloud example is claimed.
The supplied cross sections encode the already approved optical-depth control.
"""
module HomogeneousHorakControl

using ExoOptics
using Dates, Pkg, SHA, TOML, UUIDs

const RT = ExoOptics.vSmartMOM.CoreRT
const FM = ExoOptics.ForwardModel
const PHASES = (0,30,60,90,120,150)
const ORDER = 6

function control_model()
    fixture = joinpath(@__DIR__,"inputs","ideal_rayleigh.yaml")
    params = ExoOptics.vSmartMOM.parameters_from_yaml(fixture)
    temperatures,pressures = [250.0],[0.01,1000.0]
    wavenumbers = sort!(1e4./[1.25,1.65,2.2])
    params.T,params.p,params.q = temperatures,pressures,zeros(1)
    params.spec_bands = [wavenumbers]
    column = PrescribedAtmosphere(temperature_K=temperatures,
        pressure_hPa=pressures,vmr=Dict(:N2=>1.0))
    columns = hydrostatic_columns(column;gravity_ms2=10.0)
    wavelength_um = 1e4./wavenumbers
    tau = 0.1.*(1.25./wavelength_um).^4
    sigma = reshape(tau./only(columns.species_cm2[:N2]),:,1)
    provenance = Dict(:N2=>"synthetic encoding of prescribed optical depth, not molecular N2 spectroscopy")
    scattering = ColumnRayleigh(atmosphere=column,wavenumber_cm1=wavenumbers,
        cross_sections_cm2=Dict(:N2=>sigma),depolarization=Dict(:N2=>zeros(3,1)),
        provenance=provenance)
    absorption = ColumnAbsorption(atmosphere=column,wavenumber_cm1=wavenumbers,
        cross_sections_cm2=Dict(:N2=>zeros(3,1)),provenance=provenance)
    template = ExoOptics.vSmartMOM.model_from_parameters(params;external_solar=true)
    model = FM._resolved_column_model(template,column,absorption,scattering;
        gravity_ms2=10.0,wavenumber_cm1=wavenumbers)
    return (;model,wavelength_um,tau,fixture)
end

function calculate_control()
    control = control_model()
    model = control.model
    beam = zeros(3,length(control.wavelength_um),ORDER*ORDER)
    beam[1,:,:] .= 1.0
    rows = Dict{String,Any}[]
    for phase in PHASES
        result = FM._homogeneous_horak_reflectance(model;theta_incl=pi/2,
            phi_pl=pi-deg2rad(phase),local_incident_stokes=beam,n=ORDER)
        result.normalization===:AgPhi &&
            result.output_stokes_frame===:SWJ21_rotation_axis_meridian || error("Unexpected output convention")
        for j in eachindex(control.wavelength_um)
            push!(rows,Dict("phase_deg"=>phase,"wavelength_um"=>control.wavelength_um[j],
                "wavenumber_cm1"=>result.wavenumber_cm1[j],"tau_rayleigh"=>control.tau[j],
                "I"=>result.reflectance[1,j],"Q"=>result.reflectance[2,j],"U"=>result.reflectance[3,j]))
        end
    end
    native = Pkg.dependencies()[UUID("7ba11eeb-0a61-4a04-a413-bf612cc2007e")]
    return Dict("kind"=>"IDEAL_CONTROL_NOT_PHYSICAL_ATMOSPHERE",
        "completed_utc"=>string(now(UTC)),"julia_version"=>string(VERSION),
        "native_version"=>string(native.version),
        "native_git_revision"=>something(native.git_revision,"not recorded"),
        "native_tree"=>isnothing(native.tree_hash) ? "not recorded" : string(native.tree_hash),
        "example_source_sha256"=>bytes2hex(open(sha256,@__FILE__)),
        "fixture_sha256"=>bytes2hex(open(sha256,control.fixture)),
        "normalization"=>"I=AgPhi","outgoing_frame"=>"SWJ21 rotation-axis meridian",
        "incoming_source"=>"explicit unit unpolarized numerical control, not a public API restriction",
        "geometry"=>"homogeneous sphere, theta_incl=pi/2, phi_pl=pi-alpha",
        "horak_order"=>ORDER,"nodes_per_phase"=>ORDER*ORDER,
        "rt_float_type"=>"Float64","integration_float_type"=>"Float64",
        "fourier_terms"=>RT.n_fourier_moments_bands(model),"nstreams"=>model.quad_points.Nstreams,
        "surface_albedo"=>0.2,"temperature_K"=>[250.0],"pressure_hPa"=>[0.01,1000.0],
        "gravity_ms2"=>10.0,"composition_label"=>"N2 bookkeeping label, not molecular data",
        "profile_is_numerical_bookkeeping"=>true,"depolarization"=>0.0,
        "absorption_optical_depth"=>0.0,"particles_present"=>false,
        "thermal_or_Raman_contribution"=>false,"physical_spectroscopy_qualified"=>false,
        "rows"=>rows)
end

function output_path(args)
    length(args)==2 && args[1]=="--output" || throw(ArgumentError(
        "Usage: run_homogeneous_control.jl --output NEW_EXTERNAL_TOML_FILE"))
    path = abspath(expanduser(args[2]))
    (ispath(path) || islink(path)) && throw(ArgumentError("Preserve previous control output"))
    endswith(lowercase(path),".toml") || throw(ArgumentError("Use an explicit .toml output filename"))
    parent = realpath(dirname(path))
    package_root = realpath(joinpath(dirname(pathof(ExoOptics)),".."))
    (parent==package_root || startswith(parent,package_root*"/")) && throw(ArgumentError(
        "Generated output must remain outside the package source tree"))
    return path
end

function main(args)
    path = output_path(args)
    record = calculate_control()
    open(io->TOML.print(io,record;sorted=true),path,"w")
    println("Saved ",length(record["rows"])," ideal-control rows to ",path)
    return 0
end

if abspath(PROGRAM_FILE)==@__FILE__
    exit(main(ARGS))
end

end
