using ExoOptics
using Test

# Synthetic algebra values, not molecular data or a planetary benchmark.
function _column_rayleigh_fixture()
    column = PrescribedAtmosphere(temperature_K=[200.,300.],
        pressure_hPa=[0.,1.,4.],vmr=Dict(:N2=>[.8,.3],:CO2=>[.2,.7]))
    nu = [1000.,1500.,2000.]
    sigma = Dict(:N2=>[1e-27 3e-27; 2e-27 4e-27; 3e-27 5e-27],
        :CO2=>[4e-27 2e-27; 3e-27 3e-27; 2e-27 4e-27])
    depol = Dict(:N2=>[0.0 .1; .1 .2; .2 .3],:CO2=>[.3 .2; .2 .1; .1 0.0])
    source = Dict(:N2=>"synthetic algebra fixture, not physical N2 data",
        :CO2=>"synthetic algebra fixture, not physical CO2 data")
    return column,nu,sigma,depol,source
end

function _rayleigh_coefficient_reference(rho)
    a = (1-rho)/(1+rho/2)
    b = (1-2rho)/(1+rho/2)
    return (α=[0.,0.,3a],β=[1.,0.,a/2],γ=[0.,0.,a*sqrt(1.5)],
            δ=[0.,1.5b,0.],ϵ=zeros(3),ζ=zeros(3))
end

@testset "Supplied molecular Rayleigh column and resolved phase mixing" begin
    @testset "Per-layer columns, spectral data and coefficient normalization" begin
        p,nu,sigma,rho,sources = _column_rayleigh_fixture()
        data = ColumnRayleigh(atmosphere=p,wavenumber_cm1=nu,
            cross_sections_cm2=sigma,depolarization=rho,provenance=sources)
        result = rayleigh_layer_properties(p,data;gravity_ms2=10.,wavenumber_cm1=nu)
        @test size(result.optical_depth) == (3,2)
        @test all(result.active)
        @test result.wavenumber_cm1 == nu
        @test Set(keys(result.species_optical_depth)) == Set(keys(p.vmr))
        for layer in 1:2, k in 1:3
            mass = sum(p.vmr[s][layer]*molecular_mass(s) for s in keys(p.vmr))
            total_column = (p.pressure_hPa[layer+1]-p.pressure_hPa[layer])*
                100/(10*mass*1.66053907e-27)*1e-4
            expected_tau = sum(p.vmr[s][layer]*sigma[s][k,layer] for s in keys(p.vmr))*total_column
            @test result.optical_depth[k,layer] ≈ expected_tau
            for s in keys(p.vmr)
                @test result.species_optical_depth[s][k,layer] ≈
                    total_column*p.vmr[s][layer]*sigma[s][k,layer]
            end
            for field in keys(_rayleigh_coefficient_reference(0.))
                expected = sum(result.species_optical_depth[s][k,layer]/expected_tau*
                    getproperty(_rayleigh_coefficient_reference(rho[s][k,layer]),field) for s in keys(p.vmr))
                @test size(getproperty(result.greek_coefs,field)) == (3,3,2)
                @test getproperty(result.greek_coefs,field)[:,k,layer] ≈ expected
            end
            @test result.greek_coefs.β[1,k,layer] ≈ 1
        end
        half_tau = rayleigh_layer_properties(p,data;gravity_ms2=20.,wavenumber_cm1=nu)
        @test half_tau.optical_depth ≈ result.optical_depth/2
        @test half_tau.greek_coefs ≈ result.greek_coefs
        weights = Dict(s=>result.species_optical_depth[s][1,1]/result.optical_depth[1,1] for s in keys(p.vmr))
        mean_rho = sum(weights[s]*rho[s][1,1] for s in keys(p.vmr))
        @test abs(result.greek_coefs.β[3,1,1]-_rayleigh_coefficient_reference(mean_rho).β[3]) > 1e-4
        @test result.greek_coefs.β[:,1,1] != result.greek_coefs.β[:,3,2]

        sigma[:N2][1] = -1
        rho[:N2][1] = 1
        nu[1] = 999
        sources[:N2] = ""
        p.temperature_K[1] = 201
        @test data.cross_sections_cm2[:N2][1] == 1e-27
        @test data.depolarization[:N2][1] == 0
        @test data.wavenumber_cm1[1] == 1000
        @test !isempty(data.provenance[:N2])
        @test data.atmosphere.temperature_K[1] == 200
        @test_throws ArgumentError rayleigh_layer_properties(p,data;
            gravity_ms2=10.,wavenumber_cm1=data.wavenumber_cm1)
    end

    @testset "Mixed native Fourier operators equal weighted species operators" begin
        p,nu,sigma,rho,sources = _column_rayleigh_fixture()
        data = ColumnRayleigh(atmosphere=p,wavenumber_cm1=nu,
            cross_sections_cm2=sigma,depolarization=rho,provenance=sources)
        result = rayleigh_layer_properties(p,data;gravity_ms2=10.,wavenumber_cm1=nu)
        S = ExoOptics.vSmartMOM.Scattering
        fields = (:α,:β,:γ,:δ,:ϵ,:ζ)
        for layer in 1:2, k in 1:3, m in 0:2
            greek = S.GreekCoefs((copy(getproperty(result.greek_coefs,f)[:,k,layer]) for f in fields)...)
            mixed = S.compute_Z_moments(S.Stokes_IQU(),[.2,.6,.9],greek,m;arr_type=Array)
            mixed_source = S.compute_Z_source_moments(S.Stokes_IQU(),[.2,.6,.9],.4,greek,m;arr_type=Array)
            individual = Dict(s=>S.compute_Z_moments(S.Stokes_IQU(),[.2,.6,.9],
                S.get_greek_rayleigh(rho[s][k,layer]),m;arr_type=Array) for s in keys(p.vmr))
            individual_source = Dict(s=>S.compute_Z_source_moments(S.Stokes_IQU(),[.2,.6,.9],.4,
                S.get_greek_rayleigh(rho[s][k,layer]),m;arr_type=Array) for s in keys(p.vmr))
            for block in 1:2
                expected = sum(result.species_optical_depth[s][k,layer]/result.optical_depth[k,layer]*
                    individual[s][block] for s in keys(p.vmr))
                @test mixed[block] ≈ expected
                expected_source = sum(result.species_optical_depth[s][k,layer]/result.optical_depth[k,layer]*
                    individual_source[s][block] for s in keys(p.vmr))
                @test mixed_source[block] ≈ expected_source
            end
        end
        for layer in 1:2, m in 0:2
            greek = S.GreekCoefs((copy(getproperty(result.greek_coefs,f)[:,:,layer]) for f in fields)...)
            spectral = S.compute_Z_moments(S.Stokes_IQU(),[.2,.6,.9],greek,m;arr_type=Array)
            spectral_source = S.compute_Z_source_moments(S.Stokes_IQU(),[.2,.6,.9],.4,greek,m;arr_type=Array)
            for block in 1:2
                @test size(spectral[block]) == (9,9,3)
                @test size(spectral_source[block]) == (9,3,3)
            end
            for k in 1:3
                one = S.GreekCoefs((copy(getproperty(result.greek_coefs,f)[:,k,layer]) for f in fields)...)
                one_diffuse = S.compute_Z_moments(S.Stokes_IQU(),[.2,.6,.9],one,m;arr_type=Array)
                one_source = S.compute_Z_source_moments(S.Stokes_IQU(),[.2,.6,.9],.4,one,m;arr_type=Array)
                for block in 1:2
                    @test spectral[block][:,:,k] ≈ one_diffuse[block]
                    @test spectral_source[block][:,:,k] ≈ one_source[block]
                end
            end
        end
        @test_throws DimensionMismatch S.compute_Z_moments(S.Stokes_IQU(),[.2,.6,.9],result.greek_coefs,0)
    end

    @testset "Complete data, domains, aliases and matrix dimensions" begin
        p,nu,sigma,rho,sources = _column_rayleigh_fixture()
        make(; atmosphere=p,wavenumber_cm1=nu,cross_sections_cm2=sigma,
               depolarization=rho,provenance=sources) =
            ColumnRayleigh(; atmosphere,wavenumber_cm1,cross_sections_cm2,depolarization,provenance)
        for bad in (nothing,Dict(),Dict(:N2=>sigma[:N2]),merge(sigma,Dict(:O2=>zeros(3,2))),
                    merge(sigma,Dict("nitrogen"=>sigma[:N2])),merge(sigma,Dict(:N2=>ones(2,2))),
                    merge(sigma,Dict(:N2=>ones(6))),merge(sigma,Dict(:N2=>fill(-1.,3,2))),
                    merge(sigma,Dict(:N2=>fill(NaN,3,2))),merge(sigma,Dict(:N2=>fill(Inf,3,2))),
                    merge(Dict{Symbol,Any}(sigma),Dict(:N2=>fill(true,3,2))))
            @test_throws ArgumentError make(cross_sections_cm2=bad)
        end
        for bad in (nothing,Dict(),Dict(:N2=>rho[:N2]),merge(rho,Dict(:O2=>zeros(3,2))),
                    merge(rho,Dict("nitrogen"=>rho[:N2])),merge(rho,Dict(:N2=>ones(2,2))),
                    merge(rho,Dict(:N2=>ones(6))),merge(rho,Dict(:N2=>fill(-1.,3,2))),
                    merge(rho,Dict(:N2=>fill(NaN,3,2))),merge(rho,Dict(:N2=>fill(Inf,3,2))),
                    merge(rho,Dict(:N2=>ones(3,2))),
                    merge(Dict{Symbol,Any}(rho),Dict(:N2=>fill(false,3,2))))
            @test_throws ArgumentError make(depolarization=bad)
        end
        for bad in (nothing,Dict(),Dict(:N2=>"fixture"),merge(sources,Dict(:N2=>"")),
                    merge(sources,Dict(:N2=>"  ")),merge(sources,Dict(:N2=>nothing)),
                    merge(sources,Dict("nitrogen"=>"duplicate")))
            @test_throws ArgumentError make(provenance=bad)
        end
        for bad in ([],[0.],[-1.],[NaN],[Inf],[false],[1500.,1000.],
                    [1000.,1000.],[1000. 1500.],1000.)
            @test_throws ArgumentError make(wavenumber_cm1=bad)
        end
        renamed(m) = Dict((s==:N2 ? "nitrogen" : "carbon dioxide")=>v for (s,v) in m)
        @test make(cross_sections_cm2=renamed(sigma),depolarization=renamed(rho),
            provenance=renamed(sources)).depolarization == rho
    end

    @testset "Exact zero, zero-abundance components and no numerical cutoff" begin
        p = PrescribedAtmosphere(temperature_K=[200.],pressure_hPa=[0.,1.],
            vmr=Dict(:N2=>1.,:CO2=>0.))
        sources = Dict(:N2=>"explicit zero synthetic fixture",:CO2=>"zero-abundance synthetic fixture")
        data = ColumnRayleigh(atmosphere=p,wavenumber_cm1=[1000.,2000.],
            cross_sections_cm2=Dict(:N2=>reshape([0.,1e-300],2,1),:CO2=>ones(2,1)),
            depolarization=Dict(:N2=>zeros(2,1),:CO2=>fill(.1,2,1)),provenance=sources)
        result = rayleigh_layer_properties(p,data;gravity_ms2=10.,wavenumber_cm1=[1000.,2000.])
        @test result.active[:,1] == [false,true]
        @test result.optical_depth[1,1] == 0
        @test result.optical_depth[2,1] > 0
        @test all(iszero,result.species_optical_depth[:CO2])
        for field in (:α,:β,:γ,:δ,:ϵ,:ζ)
            @test all(iszero,getproperty(result.greek_coefs,field)[:,1,1])
            @test getproperty(result.greek_coefs,field)[:,2,1] ≈
                getproperty(_rayleigh_coefficient_reference(0.),field)
        end
        @test_throws ArgumentError rayleigh_layer_properties(p,data;
            gravity_ms2=floatmax(Float64),wavenumber_cm1=[1000.,2000.])
    end

    @testset "Assembly rechecks mutations and exact coordinates" begin
        p,nu,sigma,rho,sources = _column_rayleigh_fixture()
        make() = ColumnRayleigh(atmosphere=p,wavenumber_cm1=nu,
            cross_sections_cm2=sigma,depolarization=rho,provenance=sources)
        assemble(d; column=p,wavenumbers=nu,gravity=10.) = rayleigh_layer_properties(column,d;
            gravity_ms2=gravity,wavenumber_cm1=wavenumbers)
        for bad in (0.,-1.,NaN,Inf,true,nothing,"10")
            @test_throws ArgumentError assemble(make();gravity=bad)
        end
        @test_throws ArgumentError assemble(make();wavenumbers=[1000.,1500.,2001.])
        @test_throws ArgumentError assemble(make();column=PrescribedAtmosphere(
            temperature_K=[200.,301.],pressure_hPa=p.pressure_hPa,vmr=p.vmr))
        @test_throws ArgumentError assemble(make();column=PrescribedAtmosphere(
            temperature_K=p.temperature_K,pressure_hPa=[0.,1.,5.],vmr=p.vmr))
        @test_throws ArgumentError assemble(make();column=PrescribedAtmosphere(
            temperature_K=p.temperature_K,pressure_hPa=p.pressure_hPa,
            vmr=Dict(:N2=>[.7,.3],:CO2=>[.3,.7])))
        for change! in (d->(d.cross_sections_cm2[:N2][1]=-1),
                        d->(d.cross_sections_cm2[:N2]=zeros(1,1)),
                        d->delete!(d.cross_sections_cm2,:N2),
                        d->(d.depolarization[:N2][1]=1),
                        d->(d.depolarization[:N2]=zeros(1,1)),
                        d->delete!(d.depolarization,:N2),
                        d->(d.provenance[:N2]=""),
                        d->(d.wavenumber_cm1[1]=NaN),
                        d->(d.atmosphere.mean_molar_mass_amu[1]=1))
            d = make()
            change!(d)
            @test_throws ArgumentError assemble(d)
        end
        d = make()
        d.cross_sections_cm2[:N2] .= floatmax(Float64)
        @test_throws ArgumentError assemble(d)
        d = make()
        d.cross_sections_cm2[:N2] .= 1e-276
        d.cross_sections_cm2[:CO2] .= 1e224
        @test_throws ArgumentError assemble(d)
        first_result = assemble(make())
        first_result.wavenumber_cm1[1] = -1
        first_result.greek_coefs.β[1] = -1
        @test assemble(make()).wavenumber_cm1 == nu
        @test assemble(make()).greek_coefs.β[1] ≈ 1
    end

    @testset "Float32 and input-order independence" begin
        p = PrescribedAtmosphere(temperature_K=Float32[200,300],pressure_hPa=Float32[0,1,4],
            vmr=Dict(:N2=>[.8f0,.3f0],:CO2=>[.2f0,.7f0]))
        sigma = Dict(:N2=>fill(1f-27,2,2),:CO2=>fill(2f-27,2,2))
        depol = Dict(:N2=>zeros(Float32,2,2),:CO2=>fill(.1f0,2,2))
        sources = Dict(:N2=>"synthetic fixture",:CO2=>"synthetic fixture")
        data = ColumnRayleigh(atmosphere=p,wavenumber_cm1=Float32[1000,2000],
            cross_sections_cm2=sigma,depolarization=depol,provenance=sources)
        result = rayleigh_layer_properties(p,data;gravity_ms2=10f0,wavenumber_cm1=Float32[1000,2000])
        @test eltype(result.optical_depth) == Float32
        @test eltype(result.greek_coefs.β) == Float32
        @test all(isfinite,result.optical_depth)
        @test result.greek_coefs.β[1,:,:] ≈ ones(Float32,2,2)
        reversed(m) = Dict(reverse(collect(m)))
        other = ColumnRayleigh(atmosphere=p,wavenumber_cm1=Float32[1000,2000],
            cross_sections_cm2=reversed(sigma),depolarization=reversed(depol),provenance=reversed(sources))
        repeat = rayleigh_layer_properties(p,other;gravity_ms2=10f0,wavenumber_cm1=Float32[1000,2000])
        @test repeat.optical_depth == result.optical_depth
        @test repeat.greek_coefs == result.greek_coefs ||
            all(f->getproperty(repeat.greek_coefs,f)==getproperty(result.greek_coefs,f),(:α,:β,:γ,:δ,:ϵ,:ζ))
    end
end
