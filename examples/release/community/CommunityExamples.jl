module CommunityExamples

using ExoOptics, TOML, SHA, Dates
include(joinpath(@__DIR__,"..","run_homogeneous_control.jl"))

const PHASES = HomogeneousHorakControl.PHASES
const WAVELENGTHS = (1.25,1.65,2.2)
const ORDER = 6

function external_new_path(path;directory=false)
    output = abspath(expanduser(path))
    (ispath(output) || islink(output)) && throw(ArgumentError("Preserve existing output"))
    parent = realpath(dirname(output))
    for root in (realpath(joinpath(dirname(pathof(ExoOptics)),"..")),
                 realpath(joinpath(@__DIR__,"..","..","..")))
        relative = relpath(parent,root)
        !isabspath(relative) && first(splitpath(relative))!=".." &&
            throw(ArgumentError("Generated output must be outside the source tree"))
    end
    directory || endswith(lowercase(output),".toml") ||
        throw(ArgumentError("Use an explicit .toml output filename"))
    return joinpath(parent,basename(output))
end

function lambert_control()
    rows = Dict{String,Any}[]
    for phase in PHASES
        alpha = deg2rad(phase)
        intensity = 0.2horak_lambert_phase(alpha,ORDER;normalized=false)/pi
        exact = 0.2horak_lambert_phase_exact(alpha;normalized=false)/pi
        for wavelength in WAVELENGTHS
            push!(rows,Dict("phase_deg"=>phase,"wavelength_um"=>wavelength,
                "I"=>intensity,"Q"=>0.0,"U"=>0.0,"analytic_I"=>exact))
        end
    end
    return Dict("kind"=>"LAMBERT_SPHERE_QUADRATURE_CONTROL",
        "normalization"=>"I=AgPhi","horak_order"=>ORDER,"surface_albedo"=>0.2,
        "atmosphere_present"=>false,"incoming_source"=>"explicit unpolarized numerical control",
        "white_full_phase_analytic_limit"=>2/3,"measurement_noise_added"=>false,
        "rows"=>rows)
end

function contrast(record;radius_over_separation)
    radius_over_separation isa Real && !(radius_over_separation isa Bool) &&
        isfinite(radius_over_separation) && radius_over_separation>0 ||
        throw(ArgumentError("Supply a positive finite dimensionless Rp/a"))
    get(record,"normalization",nothing)=="I=AgPhi" || throw(ArgumentError("Expected I=AgPhi input"))
    scale = radius_over_separation^2
    isfinite(scale) && scale>0 || throw(ArgumentError("Squared Rp/a is not representable"))
    inputs = get(record,"rows",nothing)
    inputs isa AbstractVector && !isempty(inputs) || throw(ArgumentError("Input has no rows"))
    frame = get(record,"outgoing_frame",nothing)
    rows = Dict{String,Any}[]
    for row in inputs
        values = [row[key] for key in ("I","Q","U")]
        all(x->x isa Real && !(x isa Bool) && isfinite(x),values) && values[1]>0 ||
            throw(ArgumentError("Reflectance rows need finite signed I/Q/U and positive I"))
        for (key,valid) in (("phase_deg",x->0<=x<=180),("wavelength_um",x->x>0))
            value = row[key]
            value isa Real && !(value isa Bool) && isfinite(value) && valid(value) ||
                throw(ArgumentError("Invalid reflectance coordinate $key"))
        end
        if values[2]!=0 || values[3]!=0
            frame isa AbstractString && !isempty(strip(frame)) ||
                throw(ArgumentError("Nonzero Q/U requires the input's outgoing_frame"))
        end
        transformed = scale.*values
        all(isfinite,transformed) && all((values.==0).|(transformed.!=0)) ||
            throw(ArgumentError("Contrast conversion overflows or loses a nonzero component"))
        push!(rows,Dict("phase_deg"=>row["phase_deg"],"wavelength_um"=>row["wavelength_um"],
            "contrast_I"=>transformed[1],"contrast_Q"=>transformed[2],"contrast_U"=>transformed[3],
            "planet_only_DOLP"=>hypot(values[2],values[3])/values[1]))
    end
    return Dict("kind"=>"REFLECTED_PLANET_STAR_CONTRAST_CONVERSION",
        "radius_over_separation"=>radius_over_separation,"scale"=>scale,
        "equation"=>"planet/star Stokes contrast = (Rp/a)^2 times Stokes reflectance",
        "separation"=>"Explicit common Rp/a for all rows, not an inferred orbit",
        "frame"=>isnothing(frame) ? "Q=U=0, frame independent" : frame,
        "not_total_unresolved_system_polarization"=>true,
        "thermal_or_instrument_model_added"=>false,"rows"=>rows)
end

function write_numeric_csv(path,rows,columns)
    (ispath(path) || islink(path)) && throw(ArgumentError("Preserve existing table"))
    all(name->occursin(r"^[A-Za-z_]+$",name),columns) || error("Unexpected fixed numeric column name")
    open(path,"w") do io
        println(io,join(columns,","))
        for row in rows
            values = [row[name] for name in columns]
            all(x->x isa Real && !(x isa Bool) && isfinite(x),values) ||
                throw(ArgumentError("CSV fields must be finite numbers"))
            println(io,join(string.(values),","))
        end
    end
end

function run_controls(args)
    length(args)==2 && args[1]=="--output-dir" || throw(ArgumentError(
        "Usage: run_controls.jl --output-dir NEW_EXTERNAL_DIRECTORY"))
    output = external_new_path(args[2];directory=true)
    mkdir(output;mode=0o700)
    open(io->TOML.print(io,Dict("status"=>"STARTED_NOT_COMPLETE");sorted=true),
        joinpath(output,"STARTED.toml"),"w")
    lambert = lambert_control()
    open(io->TOML.print(io,lambert;sorted=true),joinpath(output,"lambert.toml"),"w")
    rayleigh = HomogeneousHorakControl.calculate_control()
    open(io->TOML.print(io,rayleigh;sorted=true),joinpath(output,"rayleigh.toml"),"w")
    for (name,record) in (("lambert",lambert),("rayleigh",rayleigh))
        write_numeric_csv(joinpath(output,name*".csv"),record["rows"],
            ("phase_deg","wavelength_um","I","Q","U"))
    end
    sources = Dict(path=>bytes2hex(open(sha256,joinpath(@__DIR__,path))) for path in
        ("CommunityExamples.jl","run_controls.jl","../run_homogeneous_control.jl"))
    open(joinpath(output,"COMPLETED.toml"),"w") do io
        TOML.print(io,Dict("kind"=>"COMMUNITY_NUMERICAL_CONTROLS_NOT_PHYSICAL_SPECTROSCOPY",
            "completed_utc"=>string(now(UTC)),"julia_version"=>string(VERSION),
            "horak_order"=>ORDER,"rows_per_case"=>18,"source_sha256"=>sources,
            "physical_molecular_or_cloud_case_qualified"=>false,
            "mission_instrument_simulated"=>false);sorted=true)
    end
    println("Saved Lambert and ideal-Rayleigh controls to ",output)
    return 0
end

function convert_contrast(args)
    length(args)==6 && args[1]=="--input" && args[3]=="--rp-over-a" && args[5]=="--output" ||
        throw(ArgumentError("Usage: convert_contrast.jl --input REFLECTANCE.toml --rp-over-a VALUE --output NEW_EXTERNAL.toml"))
    output = external_new_path(args[6])
    source = realpath(args[2])
    result = contrast(TOML.parsefile(source);radius_over_separation=parse(Float64,args[4]))
    result["input_sha256"] = bytes2hex(open(sha256,source))
    open(io->TOML.print(io,result;sorted=true),external_new_path(output),"w")
    println("Saved ",length(result["rows"])," contrast rows to ",output)
    return 0
end

end
