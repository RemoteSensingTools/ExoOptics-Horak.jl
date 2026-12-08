using ExoOptics
using Test

@testset "Explicit absorber and complete broadener request" begin
    function request_grid(; metadata=(molecule="H2O",line_list="synthetic-test",
                                      source="synthetic fixture, not spectroscopy",
                                      units_sigma="cm^2/molecule",units_nu="cm^-1"),
                            partners=(:H2,:He,:self))
        CrossSectionGrid(; metadata,T_grid=[100.,200.],P_grid=[1.,10.],
            ν_grid=[1000.,2000.],sigma=Dict(p=>fill(1f-20,2,2,2) for p in partners))
    end
    g = request_grid()
    function request(grid=g; absorber=:H2O,
                     perturber_vmrs=[Dict(:H2=>.8,:He=>.1,:self=>.1)],
                     temperature_K=[150.],pressure_bar=[5.],wavenumber_cm1=[1500.])
        validate_opacity_request(grid; absorber,perturber_vmrs,
            temperature_K,pressure_bar,wavenumber_cm1)
    end
    snapshot = deepcopy(g)
    @test request() === g
    @test request(absorber=" H2O ") === g
    @test request(perturber_vmrs=[Dict("H2"=>.8,"He"=>.1,"self"=>.1)]) === g
    @test request(temperature_K=[100.,200.],pressure_bar=[1.,10.],
        wavenumber_cm1=[1000.,2000.],perturber_vmrs=[Dict(:H2=>1),Dict(:He=>1)]) === g
    @test request(perturber_vmrs=[Dict(:H2=>1.,:N2=>0.)]) === g
    @test request(perturber_vmrs=[Dict(:H2=>.8f0,:He=>.1f0,:self=>.1f0)]) === g
    @test request(perturber_vmrs=[Dict(:H2=>.8,:He=>.1f0,:self=>1-.8-Float64(.1f0))]) === g
    @test g.T_grid == snapshot.T_grid
    @test g.P_grid == snapshot.P_grid
    @test g.ν_grid == snapshot.ν_grid
    @test g.sigma == snapshot.sigma
    @test g.metadata == snapshot.metadata

    @testset "Source and absorber identity are explicit" begin
        for bad in (:CO2,:h2o,"water","", " ",nothing,1,true)
            @test_throws ArgumentError request(absorber=bad)
        end
        for metadata in ((units_sigma="cm^2/molecule",units_nu="cm^-1"),
                         merge(g.metadata,(molecule="CO2",)),
                         merge(g.metadata,(molecule="",)),
                         merge(g.metadata,(line_list=" ",)),
                         merge(g.metadata,(line_list=:synthetic,)),
                         merge(g.metadata,(source="",)),
                         merge(g.metadata,(source=nothing,)))
            @test_throws ArgumentError request(request_grid(;metadata))
        end
        @test request(request_grid(metadata=merge(g.metadata,(molecule=:H2O,)))) isa CrossSectionGrid
    end

    @testset "No positive partner is filtered or substituted" begin
        for unsupported in (:N2,:air,:H2O)
            @test_throws ArgumentError request(perturber_vmrs=[Dict(unsupported=>1.)])
        end
        # A tiny abundance remains a required partner even when 1-tiny rounds to 1.
        for tiny in (eps(Float64),1e-100,nextfloat(0.))
            @test_throws ArgumentError request(perturber_vmrs=[Dict(:H2=>1-tiny,:N2=>tiny)])
        end
        air = request_grid(partners=(:air,))
        @test request(air;perturber_vmrs=[Dict(:air=>1.)]) === air
        @test_throws ArgumentError request(air;perturber_vmrs=[Dict(:N2=>.79,:O2=>.21)])
        @test_throws ArgumentError request(air;perturber_vmrs=[Dict(:H2=>1.)])
        @test_throws ArgumentError request(temperature_K=[150.,150.],pressure_bar=[5.,5.],
            perturber_vmrs=[Dict(:H2=>1.),Dict(:H2=>.99,:N2=>.01)])
        self = request_grid(partners=(:self,))
        @test request(self;perturber_vmrs=[Dict(:self=>1.)]) === self
        @test_throws ArgumentError request(self;perturber_vmrs=[Dict(:H2O=>1.)])
    end

    @testset "Malformed or incomplete broadener mixtures fail" begin
        for bad in ([],Dict(:H2=>1.),nothing,[Dict()],
                    [Dict(:H2=>1.),Dict(:He=>1.)],[Dict(:H2=>1.) Dict(:He=>1.)],
                    [:H2],[Dict(:H2=>.5)],[Dict(:H2=>.8,:He=>.3)],
                    [Dict(:H2=>NaN)],[Dict(:H2=>Inf)],[Dict(:H2=>-1.)],
                    [Dict(:H2=>1.1)],[Dict(:H2=>true)],[Dict(:H2=>"1")],
                    [Dict(1=>1.)],[Dict(""=>1.)],
                    [Dict{Any,Any}(:H2=>.5,"H2"=>.5)])
            @test_throws ArgumentError request(perturber_vmrs=bad)
        end
        fractions = [Dict(:H2=>.8,:He=>.1,:self=>.1)]
        before = deepcopy(fractions)
        @test request(perturber_vmrs=fractions) === g
        @test fractions == before
        @test_throws ArgumentError request(perturber_vmrs=[Dict(:H2=>1-1e-6)])
        @test_throws ArgumentError request(perturber_vmrs=[Dict(:H2=>.8,:He=>.1,:self=>.10001)])
    end

    @testset "Coverage and table validity remain enforced" begin
        for query in ([prevfloat(100.)],[nextfloat(200.)],[NaN],[Inf],Float64[],[true])
            @test_throws ArgumentError request(temperature_K=query)
        end
        for query in ([prevfloat(1.)],[nextfloat(10.)],[-1.],[NaN],Float64[],[true])
            @test_throws ArgumentError request(pressure_bar=query)
        end
        for query in ([prevfloat(1000.)],[nextfloat(2000.)],[1700.,1600.],
                      [1500.,1500.],Float64[],[true])
            @test_throws ArgumentError request(wavenumber_cm1=query)
        end
        mutated = request_grid()
        mutated.sigma[:H2][1] = -1f-20
        @test_throws ArgumentError request(mutated)
        mutated = request_grid()
        delete!(mutated.sigma,:He)
        @test_throws ArgumentError request(mutated)
        @test_throws ArgumentError request(request_grid(metadata=merge(g.metadata,(units_nu="nm",))))
        @test ExoOptics.Opacity.sigma_mix(g,150.,5.,Dict{Symbol,Float64}()) == zeros(Float32,2)
        @test_throws ArgumentError request(perturber_vmrs=[Dict{Symbol,Float64}()])
    end
end
