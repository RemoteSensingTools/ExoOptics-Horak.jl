using Test
using ExoOptics

function _particle_greek(FT, nnu, layers; count=3, rayleigh=true)
    S = ExoOptics.vSmartMOM.Scattering
    fields = (:α,:β,:γ,:δ,:ϵ,:ζ)
    g = S.GreekCoefs(ntuple(_->zeros(FT,count,nnu,layers),6)...)
    if rayleigh
        native = S.get_greek_rayleigh(zero(FT))
        for f in fields, l in 1:layers, k in 1:nnu
            getproperty(g,f)[1:3,k,l] .= getproperty(native,f)
        end
    else
        g.β[1,:,:] .= one(FT)
    end
    return g
end

# Prescribed algebra values, not a selected physical cloud or Mie dataset.
function _particle_fixture(FT=Float64)
    p = PrescribedAtmosphere(temperature_K=FT[200,250],pressure_hPa=FT[0,1,3],
        vmr=Dict(:N2=>one(FT)))
    nu = FT[1000,2000]
    extinction = FT[.2 .3; .4 0]
    omega = FT[.5 1; 0 .2]
    greek = _particle_greek(FT,2,2)
    particle = ColumnParticleOptics(name="cloud_A",atmosphere=p,wavenumber_cm1=nu,
        extinction_optical_depth=extinction,single_scattering_albedo=omega,
        greek_coefs=greek,phase_treatment="No truncation in this synthetic fixture",
        provenance="Synthetic algebra fixture, not physical cloud optics")
    columns = hydrostatic_columns(p;gravity_ms2=FT(10))
    depth = FT[.01 0; 0 .02]
    ray = ColumnRayleigh(atmosphere=p,wavenumber_cm1=nu,
        cross_sections_cm2=Dict(:N2=>depth./reshape(columns.species_cm2[:N2],1,:)),
        depolarization=Dict(:N2=>zeros(FT,2,2)),provenance=Dict(:N2=>"Synthetic algebra fixture"))
    resolved = rayleigh_layer_properties(p,ray;gravity_ms2=FT(10),wavenumber_cm1=nu)
    return (;p,nu,extinction,omega,greek,particle,resolved)
end

@testset "Prescribed particle optics and exact column mixtures" begin
    @testset "Fixed units, snapshots and zero-scattering spectral points" begin
        for FT in (Float64,Float32)
            f = _particle_fixture(FT)
            gas_abs = fill(FT(.05),2,2)
            absorbed,mixed,particles = ExoOptics.ForwardModel._mix_column_particles(
                f.p,f.nu,gas_abs,f.resolved,[f.particle])
            @test absorbed ≈ gas_abs .+ f.extinction.*(1 .- f.omega)
            @test mixed.optical_depth ≈ f.resolved.optical_depth .+ f.extinction.*f.omega
            @test eltype(absorbed) == FT
            @test eltype(mixed.greek_coefs.β) == FT
            @test mixed.active == Bool[1 1; 0 1]
            @test mixed.greek_coefs.β[1,2,1] == 0
            @test all(isfinite,mixed.greek_coefs.β)
            @test length(particles) == 1
            @test particles[1] !== f.particle
            @test ExoOptics.ForwardModel._required_column_terms(mixed.greek_coefs,mixed.active) == 3
            native = ExoOptics.vSmartMOM.Scattering.get_greek_rayleigh(zero(FT))
            for field in (:α,:β,:γ,:δ,:ϵ,:ζ), l in 1:2, k in 1:2
                expected = mixed.active[k,l] ? getproperty(native,field) : zeros(FT,3)
                @test getproperty(mixed.greek_coefs,field)[:,k,l] ≈ expected
            end
            a,r,empty = ExoOptics.ForwardModel._mix_column_particles(f.p,f.nu,gas_abs,f.resolved,())
            @test a === gas_abs
            @test r.optical_depth === f.resolved.optical_depth
            @test isempty(empty)
            f.extinction[1] = -1
            f.omega[1] = -1
            f.greek.β[1] = -1
            f.p.temperature_K[1] = 201
            @test f.particle.extinction_optical_depth[1] == FT(.2)
            @test f.particle.single_scattering_albedo[1] == FT(.5)
            @test f.particle.greek_coefs.β[1] == 1
            @test f.particle.atmosphere.temperature_K[1] == 200
        end
    end

    @testset "Higher terms, component order and source precision" begin
        f = _particle_fixture()
        g = _particle_greek(Float32,2,2;count=4,rayleigh=false)
        g.β[4,:,:] .= .1f0
        g.β[1,:,:] .= 1f0+16eps(Float32)
        b = ColumnParticleOptics(name="cloud_B",atmosphere=f.p,wavenumber_cm1=f.nu,
            extinction_optical_depth=fill(.1,2,2),single_scattering_albedo=ones(2,2),
            greek_coefs=g,phase_treatment="Synthetic normalized coefficients, no truncation",
            provenance="Synthetic mixing test, not a cloud model")
        @test eltype(b.greek_coefs.β) == Float32
        @test b.greek_coefs.β[1] == 1f0+16eps(Float32)
        make(ps) = ExoOptics.ForwardModel._mix_column_particles(f.p,f.nu,zeros(2,2),f.resolved,ps)
        a,mixed,ps = make([f.particle,b])
        aa,mm,pp = make([b,f.particle])
        @test a == aa
        @test mixed.optical_depth == mm.optical_depth
        @test all(field->getproperty(mixed.greek_coefs,field)==getproperty(mm.greek_coefs,field),(:α,:β,:γ,:δ,:ϵ,:ζ))
        @test [p.name for p in ps] == ["cloud_A","cloud_B"]
        @test ExoOptics.ForwardModel._required_column_terms(mixed.greek_coefs,mixed.active) == 4
        @test eltype(mixed.greek_coefs.β) == Float64
        expected = .1/mixed.optical_depth[1,1]*Float64(.1f0)
        @test mixed.greek_coefs.β[4,1,1] ≈ expected
        @test_throws ArgumentError make([f.particle,f.particle])
        @test_throws ArgumentError make([nothing])
        @test_throws ArgumentError make(nothing)
        @test_throws ArgumentError ExoOptics.ForwardModel._mix_column_particles(f.p,f.nu.+1,zeros(2,2),f.resolved,[b])
        different = PrescribedAtmosphere(temperature_K=[201.,250.],pressure_hPa=f.p.pressure_hPa,vmr=f.p.vmr)
        @test_throws ArgumentError ExoOptics.ForwardModel._mix_column_particles(different,f.nu,zeros(2,2),f.resolved,[b])
    end

    @testset "Strict supplied-data and provenance checks" begin
        f = _particle_fixture()
        make(; name="test",atmosphere=f.p,wavenumber_cm1=f.nu,
              extinction_optical_depth=f.extinction,single_scattering_albedo=f.omega,
              greek_coefs=f.greek,phase_treatment="No truncation",provenance="Synthetic fixture") =
            ColumnParticleOptics(;name,atmosphere,wavenumber_cm1,extinction_optical_depth,
                single_scattering_albedo,greek_coefs,phase_treatment,provenance)
        for bad in (nothing,[],[.1],ones(1,1),fill(-1.,2,2),fill(NaN,2,2),fill(Inf,2,2),fill(true,2,2))
            @test_throws ArgumentError make(extinction_optical_depth=bad)
        end
        for bad in (nothing,[],ones(1,1),fill(-1.,2,2),fill(1.1,2,2),fill(NaN,2,2),fill(true,2,2))
            @test_throws ArgumentError make(single_scattering_albedo=bad)
        end
        for bad in (nothing,"", "  ")
            @test_throws ArgumentError make(name=bad)
            @test_throws ArgumentError make(phase_treatment=bad)
            @test_throws ArgumentError make(provenance=bad)
        end
        @test_throws ArgumentError make(greek_coefs=nothing)
        g = deepcopy(f.greek)
        g.γ = zeros(3,1,1)
        @test_throws ArgumentError make(greek_coefs=g)
        g = deepcopy(f.greek)
        g.β[1] = .5
        @test_throws ArgumentError make(greek_coefs=g)
        g = deepcopy(f.greek)
        g.β[1] = 1+64eps(Float64)
        @test_throws ArgumentError make(greek_coefs=g)
        g = deepcopy(f.greek)
        g.β[1] = 1+16eps(Float64)
        @test make(greek_coefs=g).greek_coefs.β[1] == g.β[1]
        @test_throws ArgumentError make(wavenumber_cm1=[2000.,1000.])
        zero_phase = ExoOptics.vSmartMOM.Scattering.GreekCoefs(ntuple(_->zeros(3,2,2),6)...)
        @test all(iszero,make(single_scattering_albedo=zeros(2,2),greek_coefs=zero_phase).greek_coefs.β)
        tiny = fill(nextfloat(0.),2,2)
        @test_throws ArgumentError make(extinction_optical_depth=tiny,single_scattering_albedo=fill(.5,2,2))
        p = make()
        p.extinction_optical_depth[1] = -1
        @test_throws ArgumentError ExoOptics.ForwardModel._mix_column_particles(f.p,f.nu,zeros(2,2),f.resolved,[p])
        p = make()
        p.greek_coefs.β[1] = 0
        @test_throws ArgumentError ExoOptics.ForwardModel._mix_column_particles(f.p,f.nu,zeros(2,2),f.resolved,[p])
    end
end
