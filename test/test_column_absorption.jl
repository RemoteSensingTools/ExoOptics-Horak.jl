using ExoOptics
using Test

# Synthetic algebra fixtures, not approved physical atmospheres or opacity data.
function _column_absorption_fixture()
    column = PrescribedAtmosphere(temperature_K=[100.,200.],
        pressure_hPa=[0.,0.1,1.],
        vmr=Dict(:H2=>[.89,.79], :He=>[.1,.2], :H2O=>.01))
    wavenumbers = [1000.,1500.,2000.]
    sections = Dict(:H2=>[1e-27 2e-27; 2e-27 3e-27; 3e-27 4e-27],
        :He=>zeros(3,2), :H2O=>fill(1e-22,3,2))
    sources = Dict(:H2=>"synthetic algebra fixture, not a physical cross section",
        :He=>"explicit zero absorption for this algebra fixture only",
        :H2O=>"synthetic algebra fixture, not a physical cross section")
    return column,wavenumbers,sections,sources
end

@testset "One-column hydrostatic conversion and strict absorption assembly" begin
    @testset "Explicit units, layer composition and constant gravity" begin
        column,nu,sections,sources = _column_absorption_fixture()
        columns = hydrostatic_columns(column; gravity_ms2=10.)
        @test length(columns.total_cm2) == 2
        @test columns.pressure_bar ≈ [0.00005,0.00055]
        @test columns.temperature_K == [100.,200.]
        @test Set(keys(columns.species_cm2)) == Set(keys(column.vmr))
        for layer in 1:2
            mbar = sum(column.vmr[s][layer]*molecular_mass(s) for s in keys(column.vmr))
            expected = (column.pressure_hPa[layer+1]-column.pressure_hPa[layer]) *
                100/(10*mbar*1.66053907e-27)*1e-4
            @test columns.total_cm2[layer] ≈ expected
            @test sum(v[layer] for v in values(columns.species_cm2)) ≈ expected
            for s in keys(column.vmr)
                @test columns.species_cm2[s][layer] ≈ column.vmr[s][layer]*expected
            end
        end
        twice_g = hydrostatic_columns(column; gravity_ms2=20.)
        @test twice_g.total_cm2 ≈ columns.total_cm2/2
        columns.temperature_K[1] = -1
        columns.species_cm2[:H2][1] = -1
        @test column.temperature_K[1] == 100
        @test column.vmr[:H2][1] == .89
        for bad in (0.,-1.,NaN,Inf,true,nothing,"10")
            @test_throws ArgumentError hydrostatic_columns(column; gravity_ms2=bad)
        end
        column.pressure_hPa[2] = -1
        @test_throws ArgumentError hydrostatic_columns(column; gravity_ms2=10.)
        p32 = PrescribedAtmosphere(temperature_K=Float32[100,200],
            pressure_hPa=Float32[0,1,2], vmr=Dict(:H2=>.8f0,:He=>.2f0))
        cols32 = hydrostatic_columns(p32; gravity_ms2=10f0)
        @test eltype(cols32.total_cm2) == Float32
        @test eltype(cols32.pressure_bar) == Float32
        @test all(isfinite,cols32.total_cm2)
    end

    @testset "Physical-coordinate snapshots, complete species and absorption units" begin
        column,nu,sections,sources = _column_absorption_fixture()
        data = ColumnAbsorption(atmosphere=column,wavenumber_cm1=nu,
            cross_sections_cm2=sections,provenance=sources)
        tau = absorption_optical_depth(column,data; gravity_ms2=10.,wavenumber_cm1=nu)
        @test size(tau) == (3,2)
        for layer in 1:2, k in 1:3
            mbar = sum(column.vmr[s][layer]*molecular_mass(s) for s in keys(column.vmr))
            total = (column.pressure_hPa[layer+1]-column.pressure_hPa[layer]) *
                100/(10*mbar*1.66053907e-27)*1e-4
            expected = sum(sections[s][k,layer]*column.vmr[s][layer]*total for s in keys(sections))
            @test tau[k,layer] ≈ expected
        end
        @test absorption_optical_depth(column,data; gravity_ms2=20.,wavenumber_cm1=nu) ≈ tau/2
        sections[:H2][1] = -1
        nu[1] = 900
        sources[:He] = ""
        column.temperature_K[1] = 101
        @test data.cross_sections_cm2[:H2][1] == 1e-27
        @test data.wavenumber_cm1[1] == 1000
        @test !isempty(data.provenance[:He])
        @test data.atmosphere.temperature_K[1] == 100
        @test_throws ArgumentError absorption_optical_depth(column,data;
            gravity_ms2=10.,wavenumber_cm1=data.wavenumber_cm1)
    end

    @testset "No missing gas, alias collision, invalid array or undocumented zero" begin
        column,nu,sections,sources = _column_absorption_fixture()
        make(; atmosphere=column,wavenumber_cm1=nu,
               cross_sections_cm2=sections,provenance=sources) =
            ColumnAbsorption(; atmosphere,wavenumber_cm1,cross_sections_cm2,provenance)
        for bad in (Dict(),Dict(:H2=>sections[:H2],:H2O=>sections[:H2O]),
                    merge(sections,Dict(:CO2=>zeros(3,2))),
                    merge(sections,Dict("hydrogen"=>sections[:H2])),
                    merge(sections,Dict(:H2=>ones(2,2))),
                    merge(sections,Dict(:H2=>ones(6))),
                    merge(sections,Dict(:H2=>fill(-1.,3,2))),
                    merge(sections,Dict(:H2=>fill(NaN,3,2))),
                    merge(sections,Dict(:H2=>fill(Inf,3,2))),
                    merge(Dict{Symbol,Any}(sections),Dict(:H2=>fill(true,3,2))),
                    merge(sections,Dict(1=>zeros(3,2))), nothing)
            @test_throws ArgumentError make(cross_sections_cm2=bad)
        end
        for bad in (Dict(),Dict(:H2=>"fixture"),merge(sources,Dict(:He=>"")),
                    merge(sources,Dict(:He=>"   ")),merge(sources,Dict(:He=>nothing)),
                    merge(sources,Dict("helium"=>"duplicate")),nothing)
            @test_throws ArgumentError make(provenance=bad)
        end
        for bad in ([],[0.],[-1.],[NaN],[Inf],[true],[2000.,1000.],
                    [1000.,1000.],[1000. 2000.],1000.)
            @test_throws ArgumentError make(wavenumber_cm1=bad)
        end
        alias_sections = Dict("hydrogen"=>sections[:H2],"helium"=>sections[:He],"water"=>sections[:H2O])
        alias_sources = Dict("hydrogen"=>"fixture","helium"=>"explicit zero fixture","water"=>"fixture")
        @test make(cross_sections_cm2=alias_sections,provenance=alias_sources).cross_sections_cm2 == sections
    end

    @testset "Repeated assembly rechecks coordinates and storage" begin
        column,nu,sections,sources = _column_absorption_fixture()
        data() = ColumnAbsorption(atmosphere=column,wavenumber_cm1=nu,
            cross_sections_cm2=sections,provenance=sources)
        assemble(d; p=column, wavenumbers=nu) = absorption_optical_depth(p,d;
            gravity_ms2=10.,wavenumber_cm1=wavenumbers)
        for changed in (
            PrescribedAtmosphere(temperature_K=[101.,200.],pressure_hPa=column.pressure_hPa,vmr=column.vmr),
            PrescribedAtmosphere(temperature_K=column.temperature_K,pressure_hPa=[0.,.2,1.],vmr=column.vmr),
            PrescribedAtmosphere(temperature_K=column.temperature_K,pressure_hPa=column.pressure_hPa,
                vmr=Dict(:H2=>[.88,.78],:He=>[.11,.21],:H2O=>.01)))
            @test_throws ArgumentError assemble(data();p=changed)
        end
        @test_throws ArgumentError assemble(data();wavenumbers=[1000.,1500.,2001.])
        @test_throws ArgumentError assemble(data();wavenumbers=[2000.,1500.,1000.])
        d = data()
        d.cross_sections_cm2[:He][1] = -1
        @test_throws ArgumentError assemble(d)
        d = data()
        d.cross_sections_cm2[:He] = zeros(1,1)
        @test_throws ArgumentError assemble(d)
        d = data()
        delete!(d.cross_sections_cm2,:He)
        @test_throws ArgumentError assemble(d)
        d = data()
        d.provenance[:He] = ""
        @test_throws ArgumentError assemble(d)
        d = data()
        d.wavenumber_cm1[1] = NaN
        @test_throws ArgumentError assemble(d)
        d = data()
        d.cross_sections_cm2[:H2] .= floatmax(Float64)
        @test_throws ArgumentError assemble(d)
        onegas = PrescribedAtmosphere(temperature_K=[100.],pressure_hPa=[0.,1.],vmr=Dict(:H2=>1.))
        zero_abs = ColumnAbsorption(atmosphere=onegas,wavenumber_cm1=[1000.],
            cross_sections_cm2=Dict(:H2=>zeros(1,1)),provenance=Dict(:H2=>"explicit zero fixture"))
        @test absorption_optical_depth(onegas,zero_abs;
            gravity_ms2=10.,wavenumber_cm1=[1000.]) == zeros(1,1)
    end

    @testset "Float32 absorption assembly" begin
        p = PrescribedAtmosphere(temperature_K=Float32[100,200],
            pressure_hPa=Float32[0,1,2],vmr=Dict(:H2=>.8f0,:He=>.2f0))
        data = ColumnAbsorption(atmosphere=p,wavenumber_cm1=Float32[1000,2000],
            cross_sections_cm2=Dict(:H2=>fill(1f-24,2,2),:He=>zeros(Float32,2,2)),
            provenance=Dict(:H2=>"synthetic fixture",:He=>"explicit zero fixture"))
        tau = absorption_optical_depth(p,data;gravity_ms2=10f0,wavenumber_cm1=Float32[1000,2000])
        @test eltype(tau) == Float32
        @test eltype(data.wavenumber_cm1) == Float32
        @test all(x -> isfinite(x) && x > 0,tau)
        @test tau[1,:] ≈ hydrostatic_columns(p;gravity_ms2=10f0).species_cm2[:H2]*1f-24
    end
end
