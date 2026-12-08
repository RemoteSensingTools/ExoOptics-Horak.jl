using Test, TOML, ExoOptics
include(joinpath(@__DIR__,"..","examples","release","community","CommunityExamples.jl"))

@testset "Community reflected-light numerical examples" begin
    examples = CommunityExamples
    record = examples.lambert_control()
    @test length(record["rows"])==18
    @test record["horak_order"]==6
    @test record["surface_albedo"]==0.2
    @test record["white_full_phase_analytic_limit"]==2/3
    @test all(r->r["Q"]==r["U"]==0 && r["I"]>0,record["rows"])
    @test all(r->isapprox(r["analytic_I"],(2*0.2/3)*(sin(deg2rad(r["phase_deg"]))+
        (pi-deg2rad(r["phase_deg"]))*cos(deg2rad(r["phase_deg"])))/pi),record["rows"])
    converted = examples.contrast(record;radius_over_separation=0.001)
    @test length(converted["rows"])==18
    @test all(i->converted["rows"][i]["contrast_I"]==record["rows"][i]["I"]*1e-6,1:18)
    @test all(r->r["planet_only_DOLP"]==0,converted["rows"])
    @test converted["not_total_unresolved_system_polarization"]
    for bad in (0,-1,NaN,Inf,true,1e-300,1e300)
        @test_throws ArgumentError examples.contrast(record;radius_over_separation=bad)
    end
    @test_throws ArgumentError examples.contrast(Dict("rows"=>record["rows"]);radius_over_separation=0.001)
    @test_throws ArgumentError examples.run_controls(String[])
    @test_throws ArgumentError examples.convert_contrast(String[])
    polarized = deepcopy(record)
    polarized["rows"][1]["Q"] = -0.01
    polarized["rows"][1]["U"] = 0.02
    @test_throws ArgumentError examples.contrast(polarized;radius_over_separation=0.001)
    polarized["outgoing_frame"] = "SWJ21 rotation-axis meridian"
    result = examples.contrast(polarized;radius_over_separation=0.001)
    @test result["rows"][1]["contrast_Q"]==-1e-8
    @test result["rows"][1]["contrast_U"]==2e-8
    @test result["rows"][1]["planet_only_DOLP"]≈hypot(-0.01,0.02)/record["rows"][1]["I"]
    for (key,value) in (("phase_deg",181),("wavelength_um",0),("phase_deg",true))
        invalid = deepcopy(record)
        invalid["rows"][1][key] = value
        @test_throws ArgumentError examples.contrast(invalid;radius_over_separation=0.001)
    end
    mktempdir() do root
        existing = joinpath(root,"existing.toml")
        write(existing,"preserve me\n")
        @test_throws ArgumentError examples.external_new_path(existing)
        @test read(existing,String)=="preserve me\n"
        @test_throws ArgumentError examples.external_new_path(joinpath(root,"wrong.csv"))
        @test examples.external_new_path(joinpath(root,"new.toml"))==joinpath(root,"new.toml")
        @test_throws ArgumentError examples.external_new_path(joinpath(dirname(pathof(ExoOptics)),"new.toml"))
        csv = joinpath(root,"sample.csv")
        examples.write_numeric_csv(csv,record["rows"],("phase_deg","I"))
        @test length(readlines(csv))==19
        @test_throws ArgumentError examples.write_numeric_csv(csv,record["rows"],("phase_deg","I"))
    end
    catalog = TOML.parsefile(joinpath(@__DIR__,"..","examples","release","community","catalog.toml"))
    @test length(catalog["example"])==5
    @test count(e->e["status"]=="data_and_scientific_approval_required",catalog["example"])==2
end
