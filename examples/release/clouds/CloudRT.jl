using Dates, Pkg, UUIDs

const CLOUD_PARAMETERS = (:tau_ext_ref,:reference_wavelength_um,:median_radius_um,:sigma_ln_r,
    :radius_min_um,:radius_max_um,:nquad_radius,:maximum_size_tail_probability,
    :cloud_pressure_hPa,:sigma_ln_z,:center_kind,:optical_depth_domain,:particle_shape)
const CLOUD_SYMBOLS = (:center_kind,:optical_depth_domain,:particle_shape)
const MATERIALS = ("forsterite","enstatite","water","methane","ammonia")

function positive_integer(value,label)
    value isa Integer && !(value isa Bool) && value>0 || throw(ArgumentError("$label must be a positive integer"))
    return value
end

function build_model(config,data::OpticalConstants)
    case = get(config,"material_case",nothing)
    isnothing(case) || case["composition"] == data.material ||
        throw(ArgumentError("material-case configuration and optical table do not match"))
    atm = config["atmosphere"]
    column = PrescribedAtmosphere(temperature_K=atm["temperature_K"],pressure_hPa=atm["pressure_hPa"],vmr=atm["vmr"])
    Set(keys(column.vmr))==Set([:N2]) && all(==(1),column.vmr[:N2]) || throw(ArgumentError(
        "this specific control uses an N2 bookkeeping column, not general molecular spectroscopy"))
    wavelengths = config["sampling"]["wavelength_um"]
    !isempty(wavelengths) || throw(ArgumentError("supply wavelengths"))
    foreach(x->positive(x,"wavelength_um"),wavelengths)
    length(unique(wavelengths))==length(wavelengths) || throw(ArgumentError("duplicate sampling wavelengths"))
    ordered_wavelengths = sort(wavelengths;rev=true)
    wavenumbers = 1e4./ordered_wavelengths
    phases = config["sampling"]["phase_deg"]
    !isempty(phases) && all(x->x isa Real && !(x isa Bool) && isfinite(x) && 0<=x<180,phases) ||
        throw(ArgumentError("phase angles must lie in 0<=alpha<180 degrees"))
    length(unique(phases))==length(phases) || throw(ArgumentError("duplicate phases"))
    raw_cloud = config["cloud"]
    Set(keys(raw_cloud))==Set(String.(CLOUD_PARAMETERS)) || throw(ArgumentError("cloud configuration has missing or unrecognized parameters"))
    arguments = (;(key=>(key in CLOUD_SYMBOLS ? Symbol(raw_cloud[String(key)]) : raw_cloud[String(key)]) for key in CLOUD_PARAMETERS)...)
    cloud = cloud_optics(data,column;wavenumber_cm1=wavenumbers,wavelength_um=ordered_wavelengths,
        gravity_ms2=atm["gravity_ms2"],arguments...)
    numerics = config["numerics"]
    factor = positive_integer(numerics["stream_factor"],"stream_factor")
    stream_limit = positive_integer(numerics["maximum_weighted_streams"],"maximum_weighted_streams")
    factor<=div(stream_limit,cloud.minimum_weighted_streams) &&
        cloud.required_fourier_terms<=positive_integer(numerics["maximum_fourier_terms"],"maximum_fourier_terms") ||
        throw(ArgumentError("raw Mie expansion exceeds the declared RT resource limits, no phase coefficients were discarded"))
    streams = cloud.minimum_weighted_streams*factor
    order = positive_integer(numerics["horak_order"],"horak_order")
    order<=isqrt(positive_integer(numerics["maximum_horak_nodes"],"maximum_horak_nodes")) ||
        throw(ArgumentError("requested Horak order exceeds the declared disk-node resource limit"))
    surface = positive(config["surface"]["lambertian_albedo"],"lambertian_albedo";zero_allowed=true)
    surface<=1 || throw(ArgumentError("Lambertian albedo must not exceed one"))
    background = config["background"]
    background["kind"]=="prescribed_ideal_rayleigh" || throw(ArgumentError("only the explicit ideal-Rayleigh background control is implemented"))
    tau_ref = positive(background["tau_ref"],"background tau_ref";zero_allowed=true)
    reference = positive(background["reference_wavelength_um"],"background reference wavelength")
    columns = hydrostatic_columns(column;gravity_ms2=atm["gravity_ms2"])
    tau = tau_ref.*(reference./cloud.wavelength_um).^4
    sigma = repeat(reshape(tau./sum(columns.total_cm2),:,1),1,nlayers(column))
    provenance = Dict(:N2=>"prescribed ideal Rayleigh optical-depth control, no molecular spectroscopy or gas absorption")
    rayleigh = ColumnRayleigh(;atmosphere=column,wavenumber_cm1=wavenumbers,
        cross_sections_cm2=Dict(:N2=>sigma),depolarization=Dict(:N2=>zeros(size(sigma))),provenance)
    absorption = ColumnAbsorption(;atmosphere=column,wavenumber_cm1=wavenumbers,
        cross_sections_cm2=Dict(:N2=>zeros(size(sigma))),provenance)
    params = ExoOptics.vSmartMOM.parameters_from_yaml(joinpath(@__DIR__,"inputs","cloud_numerics.yaml"))
    params.T,params.p,params.q = column.temperature_K,column.pressure_hPa,zeros(nlayers(column))
    params.spec_bands = [wavenumbers]
    params.nstreams = streams
    params.max_m = cloud.required_fourier_terms
    params.brdf = [ExoOptics.vSmartMOM.CoreRT.LambertianSurfaceScalar(surface)]
    template = ExoOptics.vSmartMOM.model_from_parameters(params;external_solar=true)
    model = ExoOptics.ForwardModel._resolved_column_model(template,column,absorption,rayleigh;
        gravity_ms2=atm["gravity_ms2"],wavenumber_cm1=wavenumbers,particles=[cloud.population],
        max_m=cloud.required_fourier_terms)
    return (;model,cloud,phases,order,streams)
end

function calculate_cloud(config,data::OpticalConstants)
    prepared = build_model(config,data)
    (;model,cloud,phases,order,streams) = prepared
    beam = zeros(4,length(cloud.wavelength_um),order^2)
    beam[1,:,:] .= 1.0
    rows = Dict{String,Any}[]
    for phase in phases
        result = ExoOptics.ForwardModel._homogeneous_horak_reflectance(model;theta_incl=pi/2,
            phi_pl=pi-deg2rad(phase),local_incident_stokes=beam,n=order)
        result.normalization===:AgPhi && result.output_stokes_frame===:SWJ21_rotation_axis_meridian ||
            error("unexpected reflected-Stokes convention")
        for k in eachindex(cloud.wavelength_um)
            I,Q,U,V = result.reflectance[:,k]
            I>0 || throw(ArgumentError("DOLP is undefined at nonpositive intensity"))
            push!(rows,Dict("phase_deg"=>phase,"wavelength_um"=>cloud.wavelength_um[k],
                "I"=>I,"Q"=>Q,"U"=>U,"V"=>V,"planet_only_DOLP"=>hypot(Q,U)/I))
        end
    end
    layer_rows = [Dict("layer"=>l,"pressure_top_hPa"=>model.column.pressure_hPa[l],
        "pressure_bottom_hPa"=>model.column.pressure_hPa[l+1],"z_top_m"=>cloud.z_interfaces_m[l],
        "z_bottom_m"=>cloud.z_interfaces_m[l+1],"cloud_fraction"=>cloud.profile.fractions[l]) for l in 1:nlayers(model.column)]
    optics_rows = [Dict("wavelength_um"=>cloud.wavelength_um[k],
        "real_refractive_index"=>real(refractive_index(data,cloud.wavelength_um[k])),
        "absorption_index_k"=>imag(refractive_index(data,cloud.wavelength_um[k])),
        "extinction_cross_section_um2"=>cloud.extinction_cross_section_um2[k],
        "cloud_optical_thickness"=>sum(cloud.population.extinction_optical_depth[k,:]),
        "single_scattering_albedo"=>cloud.population.single_scattering_albedo[k,1]) for k in eachindex(cloud.wavelength_um)]
    native = Pkg.dependencies()[UUID("7ba11eeb-0a61-4a04-a413-bf612cc2007e")]
    record = Dict("kind"=>"PRESCRIBED_PARTICLE_CONTROL_NOT_EQUILIBRIUM_ATMOSPHERE",
        "completed_utc"=>string(now(UTC)),"julia_version"=>string(VERSION),
        "native_revision"=>something(native.git_revision,"not recorded"),
        "native_version"=>string(native.version),
        "native_tree"=>isnothing(native.tree_hash) ? "not recorded" : string(native.tree_hash),
        "material"=>data.material,"material_phase"=>data.phase,
        "optical_data_source"=>data.source_url,"optical_data_citation"=>data.citation,
        "optical_data_revision"=>data.source_revision,"scalar_index_treatment"=>data.scalar_index_treatment,
        "optical_interpolation"=>String(data.interpolation),"input_config"=>deepcopy(config),
        "normalization"=>"I=AgPhi","outgoing_frame"=>"SWJ21 rotation-axis meridian",
        "incident_source"=>"explicit unit unpolarized beam, a control input not a public-source default",
        "stokes_components"=>["I","Q","U","V"],"horak_order"=>order,"nstreams"=>streams,
        "fourier_term_count"=>cloud.required_fourier_terms,"phase_truncation"=>"none",
        "embedding_medium_refractive_index"=>1.0,
        "vertical_retained_probability"=>cloud.profile.retained_probability,
        "cloud_center_height_m"=>cloud.profile.center_height_m,"cloud_median_height_m"=>cloud.profile.median_height_m,
        "radius_lower_tail_probability"=>cloud.radius_lower_tail_probability,
        "radius_upper_tail_probability"=>cloud.radius_upper_tail_probability,
        "no_condensation_or_rainout_prediction"=>true,"molecular_absorption_present"=>false,
        "physical_spectral_or_numerical_convergence_qualified"=>false,
        "rows"=>rows,"layer_rows"=>layer_rows,"optics_rows"=>optics_rows)
    if isnothing(data.temperature_K)
        record["optical_data_temperature_status"] = "not_reported_as_single_value"
    else
        record["optical_data_temperature_K"] = data.temperature_K
    end
    return record
end

function csv_output(path,rows,fields)
    (ispath(path) || islink(path)) && throw(ArgumentError("preserve existing cloud CSV output"))
    open(path,"w") do io
        println(io,join(fields,','))
        for row in rows
            println(io,join((row[field] for field in fields),','))
        end
    end
end

function run_cloud(args)
    keys = ("--config","--material","--optical-data","--output-dir")
    length(args)==8 && Set(args[1:2:end])==Set(keys) || throw(ArgumentError(
        "Usage: run_cloud.jl --config INPUT.toml --material NAME --optical-data TABLE.toml --output-dir NEW_EXTERNAL_DIRECTORY"))
    options = Dict(args[i]=>args[i+1] for i in 1:2:7)
    material = options["--material"]
    material in MATERIALS || throw(ArgumentError("choose forsterite, enstatite, water, methane or ammonia"))
    config = TOML.parsefile(options["--config"])
    data = load_optical_constants(options["--optical-data"];expected_material=material)
    output = abspath(expanduser(options["--output-dir"]))
    (ispath(output) || islink(output)) && throw(ArgumentError("preserve existing cloud output"))
    parent = realpath(dirname(output))
    for source in (realpath(joinpath(dirname(pathof(ExoOptics)),"..")),realpath(joinpath(@__DIR__,"..","..","..")))
        (parent==source || startswith(parent,source*"/")) && throw(ArgumentError("save generated data outside source checkouts"))
    end
    mkdir(output;mode=0o700)
    started = Dict("started_utc"=>string(now(UTC)),
        "input_sha256"=>bytes2hex(open(sha256,options["--config"])),
        "optical_data_sha256"=>bytes2hex(open(sha256,options["--optical-data"])),
        "producer_sha256"=>Dict(name=>bytes2hex(open(sha256,joinpath(@__DIR__,name))) for name in
            ("CloudExamples.jl","CloudRT.jl","inputs/cloud_numerics.yaml")))
    open(io->TOML.print(io,started;sorted=true),joinpath(output,"STARTED.toml"),"w")
    record = calculate_cloud(config,data)
    open(io->TOML.print(io,record;sorted=true),joinpath(output,"cloud.toml"),"w")
    csv_output(joinpath(output,"reflectance.csv"),record["rows"],("phase_deg","wavelength_um","I","Q","U","V","planet_only_DOLP"))
    csv_output(joinpath(output,"vertical_profile.csv"),record["layer_rows"],("layer","pressure_top_hPa","pressure_bottom_hPa","z_top_m","z_bottom_m","cloud_fraction"))
    csv_output(joinpath(output,"particle_optics.csv"),record["optics_rows"],("wavelength_um","real_refractive_index","absorption_index_k","extinction_cross_section_um2","cloud_optical_thickness","single_scattering_albedo"))
    open(io->TOML.print(io,Dict("completed_utc"=>string(now(UTC)),"rows"=>length(record["rows"]));sorted=true),joinpath(output,"COMPLETED.toml"),"w")
    println("Saved prescribed-cloud control to ",output)
    return 0
end
