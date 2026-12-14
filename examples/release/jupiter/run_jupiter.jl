using ExoOptics, SHA, TOML, Logging
include("../clouds/CloudExamples.jl")

const SC = ExoOptics.vSmartMOM.Scattering
const FIELDS = (:α,:β,:γ,:δ,:ϵ,:ζ)
const KB = 1.380649e-23
const AMU = 1.66053907e-27
const LOSCHMIDT = (101325/(KB*273.15))*1e-6

function verify_data(root, records)
    return Dict(key=>begin
        file=joinpath(root,input["file"])
        isfile(file) || error("Missing input $(input["file"]); source: $(input["url"])")
        bytes2hex(open(sha256,file))==input["sha256"] ||
            error("Input checksum mismatch for $(input["file"]); no data substitution")
        file
    end for (key,input) in records)
end

function linear(x,y,v)
    first(x)<=v<=last(x) || error("Interpolation outside verified data coverage")
    j=clamp(searchsortedlast(x,v),1,length(x)-1)
    f=(v-x[j])/(x[j+1]-x[j])
    return (1-f)*y[j]+f*y[j+1]
end

function h5vector(path,dataset,start,count)
    mktempdir() do tmp
        bin=joinpath(tmp,"slice.bin")
        cmd=Cmd(["h5dump","-y","-b","LE","-o",bin,"-d",dataset,
                 "-s",join(start,","),"-c",join(count,","),path])
        run(pipeline(cmd;stdout=devnull))
        data=read(bin)
        length(data)==8*prod(count) || error("Unexpected byte count from $dataset")
        return collect(reinterpret(Float64,data))
    end
end

function gas_packet(path,nu,temperature,pressure_bar)
    axis=h5vector(path,"/bin_edges",(45550,),(11705,))
    k=findfirst(==(nu),axis)
    isnothing(k) && error("The exact native opacity node is missing")
    p=h5vector(path,"/p",(6,),(13,))
    t=h5vector(path,"/t",(0,),(3,))
    x=reshape(h5vector(path,"/xsecarr",(6,0,45550+k-1),(13,3,1)),3,13)
    all(>(0),diff(p)) && all(>(0),diff(t)) && all(v->isfinite(v)&&v>0,x) ||
        error("Invalid opacity slice")
    return [linear(log.(p),[linear(t,view(x,:,j),T) for j in eachindex(p)],log(P))
        for (T,P) in zip(temperature,pressure_bar)]
end

function cia_table(path,species)
    rows=split.(filter(s->!isempty(s)&&!startswith(s,"#"),strip.(readlines(path))))
    species_row=findfirst(==(["@SPECIES"]),rows)
    temp_row=findfirst(==(["@TEMPERATURES"]),rows)
    data_row=findfirst(==(["@DATA"]),rows)
    rows[species_row+1]==collect(species) || error("CIA data use different species")
    t=parse.(Float64,rows[temp_row+1])
    z=reduce(hcat,[parse.(Float64,row) for row in rows[data_row+1:end]])
    nu=z[1,:]
    all(>(0),diff(t)) && all(>(0),diff(nu)) && all(isfinite,z) &&
        all(>=(0),z[2:end,:]) || error("Invalid CIA table")
    return t,nu,z[2:end,:]
end

function cia_at(table,T,nu)
    tg,ng,c=table
    first(tg)<=T<=last(tg) || error("CIA temperature outside table")
    j=clamp(searchsortedlast(tg,T),1,length(tg)-1)
    a=linear(ng,view(c,j,:),nu)
    b=linear(ng,view(c,j+1,:),nu)
    return linear(view(tg,j:j+1),[a,b],T)
end

function jupiter_optics(spec,paths)
    p=exp.(range(log(0.001),log(10.0);length=41))
    logp=(log.(p[1:end-1])+log.(p[2:end]))/2
    centers=exp.(logp)
    t=[linear(log.(spec["pressure_bar"]),spec["temperature_K"],y) for y in logp]
    ch4,he=fill(0.002,40),fill(0.136,40)
    nh3=@. 0.0003*min(1,centers^3)
    h2=@. 1-ch4-he-nh3
    column=PrescribedAtmosphere(temperature_K=t,pressure_hPa=1000 .* p,
        vmr=Dict(:H2=>h2,:He=>he,:NH3=>nh3,:CH4=>ch4))
    g=spec["gravity_ms2"]
    nu=spec["wavenumber_cm1"]
    wave=1e4/nu
    n=hydrostatic_columns(column;gravity_ms2=g).species_cm2
    pair=cia_table(paths["h2h2"],("H2","H2")),cia_table(paths["h2he"],("H2","He"))
    cia=[begin
        a,b=1e5*p[l],1e5*p[l+1]
        pair_integral=(b-a)*(b+a)/(2*column.mean_molar_mass_amu[l]*AMU*g*KB*t[l])*1e-10/LOSCHMIDT^2
        pair_integral*(h2[l]^2*cia_at(pair[1],t[l],nu)+h2[l]*he[l]*cia_at(pair[2],t[l],nu))
    end for l in eachindex(t)]
    row(a)=reshape(a,1,:)
    blank=zeros(1,length(t))
    absorbers=Dict(:CH4=>row(gas_packet(paths["ch4"],nu,t,centers)),
        :NH3=>row(gas_packet(paths["nh3"],nu,t,centers)),:H2=>row(cia./n[:H2]),:He=>blank)
    absorption=ColumnAbsorption(atmosphere=column,wavenumber_cm1=[nu],cross_sections_cm2=absorbers,
        provenance=Dict(:CH4=>"verified ExoMolOP MM",:NH3=>"verified ExoMolOP CoYuTe",
        :H2=>"effective H2-H2 plus H2-He CIA represented per H2 molecule",:He=>"He CIA counted in H2 packet"))
    inverse2=inv((wave*1e-4)^2)
    sigma_h2=inverse2^2*evalpoly(inverse2,(8.14e-45,1.28e-54,1.61e-64))
    w2=(0.04556335253/wave)^2
    alpha=(5.29177210544e-9)^3*evalpoly(w2,(1.383817,-2.7631796,1.2159289,-0.0188510))/
        evalpoly(w2,(1.0,-3.1117233,2.8718963,-0.7404416))
    sigma_he=(8pi/3)*(2pi/(wave*1e-4))^4*alpha^2
    rayleigh=ColumnRayleigh(atmosphere=column,wavenumber_cm1=[nu],
        cross_sections_cm2=Dict(:H2=>fill(sigma_h2,1,40),:He=>fill(sigma_he,1,40),:CH4=>blank,:NH3=>blank),
        depolarization=Dict(:H2=>fill(0.0221,1,40),:He=>blank,:CH4=>blank,:NH3=>blank),
        provenance=Dict(:H2=>"Dalgarno-Williams and Penndorf 0.0221",:He=>"Rohrmann free-atom dispersion",
                        :CH4=>"trace Rayleigh omitted",:NH3=>"trace Rayleigh omitted"))
    return column,absorption,rayleigh
end

function ammonia_cloud(spec,paths,column)
    records=[parse.(Float64,v) for v in split.(readlines(paths["ice"]))
        if length(v)==3 && tryparse(Float64,v[1])!==nothing && 1.462<=parse(Float64,v[1])<=2.439]
    table=reduce(hcat,records)
    entry=spec["data"]["ice"]
    data=CloudExamples.OpticalConstants(material="ammonia",phase="cubic crystalline ice",
        temperature_K=nothing,wavelength_um=table[1,:],n=table[2,:],k=table[3,:],
        source_url=entry["url"],citation="Martonchik et al. 1984, doi:10.1364/AO.23.000541",
        source_revision=entry["sha256"],scalar_index_treatment="isotropic spheres",
        interpolation=:linear_wavelength_n_k)
    cloud=CloudExamples.cloud_optics(data,column;wavenumber_cm1=[spec["wavenumber_cm1"]],
        gravity_ms2=spec["gravity_ms2"],tau_ext_ref=1.0,reference_wavelength_um=1.65,
        median_radius_um=0.30,sigma_ln_r=0.30,radius_min_um=0.05,radius_max_um=1.50,nquad_radius=128,
        cloud_pressure_hPa=700.,sigma_ln_z=0.15,center_kind=:median,optical_depth_domain=:modeled_column,
        particle_shape=:homogeneous_sphere,maximum_size_tail_probability=1e-6).population
    last=findlast(b->abs(b)>=1e-3,cloud.greek_coefs.β[:,1,1])
    last==9 || error("Physical example did not reproduce its documented coefficient support")
    phase=SC.GreekCoefs((getproperty(cloud.greek_coefs,f)[1:last,:,:] for f in FIELDS)...)
    return ColumnParticleOptics(name=cloud.name,atmosphere=column,wavenumber_cm1=cloud.wavenumber_cm1,
        extinction_optical_depth=cloud.extinction_optical_depth,single_scattering_albedo=cloud.single_scattering_albedo,
        greek_coefs=phase,phase_treatment="single-wavelength demonstration: |beta| >= 0.001 tail trim",
        provenance=cloud.provenance)
end

function main(data_root,output)
    ispath(output) && error("Choose a new output file")
    Base.ENDIAN_BOM == 0x04030201 || error("The tutorial h5dump reader requires little-endian storage")
    Sys.which("h5dump")!==nothing || error("Install HDF5 command-line tools (h5dump) for this tutorial")
    spec=TOML.parsefile(joinpath(@__DIR__,"jupiter_inputs.toml"))
    paths=verify_data(data_root,spec["data"])
    column,a,r=jupiter_optics(spec,paths)
    cloud=ammonia_cloud(spec,paths,column)
    common=(;phase_deg=spec["phase_deg"],horak_order=spec["horak_order"],
             gravity_ms2=spec["gravity_ms2"],surface_albedo=spec["surface_albedo"])
    results=with_logger(ConsoleLogger(stderr,Logging.Warn)) do
        clear=reflected_stokes(column,a,r;common...,nstreams=8)
        cloudy=reflected_stokes(column,a,r;common...,nstreams=5,particles=(cloud,))
        return ("clear"=>clear,"cloudy"=>cloudy)
    end
    output_rows=Dict{String,Any}()
    for (name,result) in results
        i,q,u,v=vec(result.reflectance)
        all(isfinite,(i,q,u,v)) && i>0 && hypot(q,u,v)<=i*(1+1e-9) || error("Unphysical tutorial Stokes values")
        output_rows[name]=Dict("I"=>i,"Q"=>q,"U"=>u,"V"=>v,"DoLP"=>hypot(q,u)/i,
            "weighted_streams_per_hemisphere"=>result.nstreams,"fourier_terms"=>result.fourier_terms)
    end
    output_rows["cloudy"]["I"]>output_rows["clear"]["I"] || error("Unexpected cloud comparison")
    output_rows["wavenumber_cm1"]=spec["wavenumber_cm1"]
    output_rows["phase_deg"]=spec["phase_deg"]
    output_rows["horak_order"]=spec["horak_order"]
    output_rows["scope"]="monochromatic pretabulated teaching example; not band-integrated"
    open(io->TOML.print(io,output_rows;sorted=true),output,"w")
end

if abspath(PROGRAM_FILE)==@__FILE__
    length(ARGS)==2 || error("Usage: run_jupiter.jl DATA_DIRECTORY NEW_RESULT_TOML")
    main(ARGS...)
end
