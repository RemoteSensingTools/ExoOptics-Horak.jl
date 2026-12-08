using ExoOptics
using Test

@testset "Prescribed atmosphere input contract" begin
    @testset "Complete vertically varying composition and explicit units" begin
        # Synthetic input fixtures, not physical planetary benchmark scenes.
        temperatures = [100.,200.]
        pressures = [0.,0.1,1.]
        hydrogen = [.89,.79]
        column = PrescribedAtmosphere(temperature_K=temperatures,
            pressure_hPa=pressures,
            vmr=Dict("hydrogen"=>hydrogen, :He=>[.1,.2], :H2O=>.01))
        @test column isa PrescribedAtmosphere{Float64}
        @test nlayers(column) == 2
        @test column.temperature_K == temperatures
        @test column.pressure_hPa == pressures
        @test column.vmr[:H2] == hydrogen
        @test column.vmr[:H2O] == [.01,.01]
        @test validate_atmosphere(column) === column
        for layer in 1:2
            @test mean_molar_mass(column)[layer] ≈
                column.vmr[:H2][layer]*molecular_mass(:H2)+
                column.vmr[:He][layer]*molecular_mass(:He)+
                column.vmr[:H2O][layer]*molecular_mass(:H2O)
        end
        @test mean_molar_mass(column)[1] != mean_molar_mass(column)[2]
        reverse_order = Dict(:H2O=>.01, :He=>[.1,.2], :H2=>[.89,.79])
        rebuilt = PrescribedAtmosphere(temperature_K=temperatures,
            pressure_hPa=pressures, vmr=reverse_order)
        @test mean_molar_mass(rebuilt) == mean_molar_mass(column)
        temperatures[1] = 900
        pressures[1] = -1
        hydrogen[1] = .5
        @test column.temperature_K[1] == 100
        @test column.pressure_hPa[1] == 0
        @test column.vmr[:H2][1] == .89
        masscopy = mean_molar_mass(column)
        masscopy[1] = -1
        @test column.mean_molar_mass_amu[1] > 0
    end

    @testset "Float32 stays Float32" begin
        column = PrescribedAtmosphere(temperature_K=Float32[100,200],
            pressure_hPa=Float32[0,1,2],vmr=Dict(:H2=>.8f0,:He=>.2f0))
        @test column isa PrescribedAtmosphere{Float32}
        @test eltype(column.vmr[:H2]) == Float32
        @test eltype(mean_molar_mass(column)) == Float32
        @test validate_atmosphere(column) === column
    end

    @testset "No profile guessing or silent normalization" begin
        valid = Dict(:H2=>.8,:He=>.2)
        make(; temperature_K=[100.,200.],pressure_hPa=[0.,1.,2.],vmr=valid) =
            PrescribedAtmosphere(; temperature_K,pressure_hPa,vmr)
        for bad in ([], [0.,200.], [-1.,200.], [NaN,200.], [Inf,200.], Any[true,200.],
                    [100. 200.])
            @test_throws ArgumentError make(temperature_K=bad)
        end
        for bad in ([0.,1.], [-1.,1.,2.], [0.,0.,1.], [2.,1.,0.], [0.,NaN,2.],
                    [0.,1.,Inf], Any[false,1.,2.], [0. 1. 2.])
            @test_throws ArgumentError make(pressure_hPa=bad)
        end
        for bad in (Dict(), Dict(:H2=>.7,:He=>.2), Dict(:H2=>.9,:He=>.2),
                    Dict(:H2=>-.1,:He=>1.1), Dict(:H2=>true), Dict(:H2=>NaN),
                    Dict(:H2=>Inf), Dict(:H2=>[.8],:He=>.2),
                    Dict(:H2=>[.8,.7],:He=>.2), Dict(:H2=>[.8 .8],:He=>.2),
                    Dict(:H2=>[[.8],[.8]],:He=>.2), Dict(1=>1.),
                    Dict(:H2=>.8,"hydrogen"=>.0,:He=>.2), Dict(:UnknownGas=>1.))
            @test_throws ArgumentError make(vmr=bad)
        end
        @test_throws ArgumentError make(vmr=nothing)
    end

    @testset "Boundary validation detects mutated data" begin
        column() = PrescribedAtmosphere(temperature_K=[100.,200.],
            pressure_hPa=[0.,1.,2.],vmr=Dict(:H2=>.8,:He=>.2))
        p = column()
        p.vmr[:H2][1] = .7
        @test_throws ArgumentError validate_atmosphere(p)
        p = column()
        p.pressure_hPa[2] = 3
        @test_throws ArgumentError validate_atmosphere(p)
        p = column()
        p.temperature_K[1] = -1
        @test_throws ArgumentError validate_atmosphere(p)
        p = column()
        p.mean_molar_mass_amu[1] *= 2
        @test_throws ArgumentError validate_atmosphere(p)
        p = column()
        p.vmr[:H2][1],p.vmr[:He][1] = .7,.3
        @test_throws ArgumentError validate_atmosphere(p)
    end
end
