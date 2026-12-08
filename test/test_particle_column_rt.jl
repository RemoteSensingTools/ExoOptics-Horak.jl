using Test
using ExoOptics

# Load test_column_particle_optics.jl and test_resolved_column_rt.jl first
# for the shared synthetic fixtures. No physical cloud model is chosen here.
function _rt_test_particle(f; omega_value=.7, higher=false, name="synthetic_population")
    FT = eltype(f.nu)
    nl = nlayers(f.column)
    nnu = length(f.nu)
    coefficients = _particle_greek(FT,nnu,nl;count=higher ? 4 : 3,rayleigh=!higher)
    if higher
        coefficients.β[4,:,:] .= FT(.1)
    elseif nl > 1
        native = ExoOptics.vSmartMOM.Scattering.get_greek_rayleigh(FT(.2))
        for field in (:α,:β,:γ,:δ,:ϵ,:ζ), k in 1:nnu
            getproperty(coefficients,field)[:,k,nl] .= getproperty(native,field)
        end
    end
    depth = [FT(.05+.01k+.02l) for k in 1:nnu,l in 1:nl]
    omega = [FT(omega_value)*(one(FT)-FT(.1)*(l-1)) for k in 1:nnu,l in 1:nl]
    return ColumnParticleOptics(name=name,atmosphere=f.column,wavenumber_cm1=f.nu,
        extinction_optical_depth=depth,single_scattering_albedo=omega,
        greek_coefs=coefficients,phase_treatment="No truncation, synthetic RT identity fixture",
        provenance="Synthetic final optical properties, not a physical particle dataset")
end

function _native_particle_reference(f, model, particles)
    RT = ExoOptics.vSmartMOM.CoreRT
    S = ExoOptics.vSmartMOM.Scattering
    FT = RT.float_type(f.template)
    base = deepcopy(f.template)
    populations = particles isa ColumnParticleOptics ? (particles,) : particles
    nnu,nl = size(model.scattering.optical_depth)
    # One native population per layer represents the same layer-dependent
    # supplied optics without using the new mixture implementation.
    optics = S.AerosolOptics{FT}[]
    depth = zeros(FT,length(populations)*nl,nnu,nl)
    for (j,particle) in enumerate(populations), l in 1:nl
        greek = S.GreekCoefs((copy(getproperty(particle.greek_coefs,field)[:,:,l])
            for field in (:α,:β,:γ,:δ,:ϵ,:ζ))...)
        push!(optics,S.AerosolOptics{FT}(greek_coefs=greek,
            ω̃=copy(particle.single_scattering_albedo[:,l]),k=ones(FT,nnu),fᵗ=zeros(FT,nnu)))
        depth[(j-1)*nl+l,:,l] .= particle.extinction_optical_depth[:,l]
    end
    aerosols = RT.AerosolState{FT,S.AerosolOptics{FT},Array{FT,3}}([optics],[depth])
    layers = RT.Optics(base.optics.rayleigh,aerosols,
        deepcopy(model.molecular_absorption),[copy(model.rayleigh.optical_depth)])
    reference = _replace_resolved_template(base;optics=layers)
    reference.solver.m_max_bands .= model.solver.m_max_bands
    reference.solver.n_fourier_moments_bands .= model.solver.n_fourier_moments_bands
    return reference
end

@testset "Prescribed particles through resolved native RT" begin
    @testset "Independent native aerosol channel with layer-dependent optics" begin
        for FT in (Float64,Float32), nl in (1,2), molecular in (false,true)
            f = _resolved_rt_fixture(;FT,layers=nl,scattering=molecular,absorption=true)
            p = _rt_test_particle(f)
            model = _ResolvedFM._resolved_column_model(f.template,f.column,f.absorbed,f.rayleigh;
                gravity_ms2=FT(10),wavenumber_cm1=f.nu,particles=[p])
            reference = _native_particle_reference(f,model,p)
            actual = _ResolvedRT.rt_run_toa(model)
            expected = _ResolvedRT.rt_run_toa(reference)
            tolerance = FT === Float64 ? 1e-10 : 5e-5
            @test actual ≈ expected rtol=tolerance atol=10eps(FT)
            @test all(isfinite,actual)
            @test all(>(0),actual[:,1,:])
            @test _ResolvedRT.n_aerosols(model) == 1
            @test _ResolvedRT.n_aerosols(reference) == nl
            @test model.molecular_absorption[1] ≈ f.tau_absorption
            expected_absorption = model.molecular_absorption[1] .+
                p.extinction_optical_depth.*(1 .- p.single_scattering_albedo)
            @test model.absorption[1] ≈ expected_absorption
            @test model.scattering.optical_depth ≈ model.rayleigh.optical_depth .+
                p.extinction_optical_depth.*p.single_scattering_albedo
            cache = _ResolvedRT.build_m_invariant_cache(
                ExoOptics.vSmartMOM.InelasticScattering.noRS{FT}(),[1],model)
            layers,fractions = _ResolvedRT.constructCoreOpticalProperties(
                ExoOptics.vSmartMOM.InelasticScattering.noRS{FT}(),[1],0,model,cache)
            for l in 1:nl
                expected_fraction = model.rayleigh.optical_depth[:,l]./layers[l].τ
                @test fractions[l][1] ≈ expected_fraction
            end
            @test_throws ArgumentError _ResolvedFM._resolved_column_model(
                reference,f.column,f.absorbed,f.rayleigh;
                gravity_ms2=FT(10),wavenumber_cm1=f.nu,particles=[p])
        end
    end

    @testset "Two supplied populations share the same gas column" begin
        for FT in (Float64,Float32)
            f = _resolved_rt_fixture(;FT,layers=2,scattering=true,absorption=true)
            first = _rt_test_particle(f;name="population_1")
            second = _rt_test_particle(f;name="population_2",omega_value=.4)
            second.extinction_optical_depth .*= FT(.3)
            model = _ResolvedFM._resolved_column_model(f.template,f.column,f.absorbed,f.rayleigh;
                gravity_ms2=FT(10),wavenumber_cm1=f.nu,particles=(first,second))
            reference = _native_particle_reference(f,model,(first,second))
            tolerance = FT === Float64 ? 1e-10 : 5e-5
            @test _ResolvedRT.rt_run_toa(model) ≈ _ResolvedRT.rt_run_toa(reference) rtol=tolerance atol=10eps(FT)
            @test _ResolvedRT.n_aerosols(model) == 2
            @test _ResolvedRT.n_aerosols(reference) == 4
            @test model.absorption[1] ≈ f.tau_absorption .+
                first.extinction_optical_depth.*(1 .- first.single_scattering_albedo) .+
                second.extinction_optical_depth.*(1 .- second.single_scattering_albedo)
            @test model.scattering.optical_depth ≈ model.rayleigh.optical_depth .+
                first.extinction_optical_depth.*first.single_scattering_albedo .+
                second.extinction_optical_depth.*second.single_scattering_albedo
        end
    end

    @testset "Exact-zero spectral scattering stays finite in a mixed band" begin
        f = _resolved_rt_fixture(absorption=true)
        f.rayleigh.cross_sections_cm2[:N2][1,:] .= 0
        p = _rt_test_particle(f)
        p.single_scattering_albedo[1,:] .= 0
        model = _ResolvedFM._resolved_column_model(f.template,f.column,f.absorbed,f.rayleigh;
            gravity_ms2=10.,wavenumber_cm1=f.nu,particles=[p])
        result = _ResolvedRT.rt_run_toa(model)
        tau = sum(model.absorption[1][1,:])
        mu0 = model.quad_points.μ₀
        mu = cosd(model.obs_geom.vza[1])
        @test result[1,1,1] ≈ .2mu0/pi*exp(-tau*(inv(mu0)+inv(mu))) rtol=1e-11
        @test result[1,2:3,1] == zeros(2)
        @test !model.scattering.active[1,1]
        @test all(isfinite,result)
        @test any(model.scattering.active)
    end

    @testset "All retained higher Fourier terms require explicit resolution" begin
        f = _resolved_rt_fixture(scattering=false)
        p = _rt_test_particle(f;higher=true)
        make(;template=f.template,max_m=nothing) = _ResolvedFM._resolved_column_model(
            template,f.column,f.absorbed,f.rayleigh;
            gravity_ms2=10.,wavenumber_cm1=f.nu,particles=[p],max_m)
        @test_throws ArgumentError make()
        model = make(max_m=4)
        @test _ResolvedRT.n_fourier_moments_bands(model) == [4]
        @test _ResolvedRT.n_fourier_moments_bands(f.template) == [3]
        reference = _native_particle_reference(f,model,p)
        @test _ResolvedRT.rt_run_toa(model) ≈ _ResolvedRT.rt_run_toa(reference) rtol=1e-10 atol=1e-12
        for bad in (0,-1,true,2,3,1.5)
            @test_throws ArgumentError make(max_m=bad)
        end
        p.greek_coefs.β[4,:,:] .= 1e-200
        @test_throws ArgumentError make(max_m=3)
        p_high = ColumnParticleOptics(name="high_order",atmosphere=f.column,wavenumber_cm1=f.nu,
            extinction_optical_depth=p.extinction_optical_depth,single_scattering_albedo=p.single_scattering_albedo,
            greek_coefs=_particle_greek(Float64,3,1;count=17,rayleigh=false),
            phase_treatment="Synthetic fixture, no truncation",provenance="Synthetic resolution rejection")
        p_high.greek_coefs.β[17,:,:] .= .01
        @test_throws ArgumentError _ResolvedFM._resolved_column_model(
            f.template,f.column,f.absorbed,f.rayleigh;
            gravity_ms2=10.,wavenumber_cm1=f.nu,particles=[p_high],max_m=17)
    end

    @testset "Weak molecular component survives when total layer is resolved" begin
        f = _resolved_rt_fixture()
        counts = hydrostatic_columns(f.column;gravity_ms2=10.).species_cm2[:N2][1]
        f.rayleigh.cross_sections_cm2[:N2] .= eps(Float64)/counts
        @test_throws ArgumentError _wrap_resolved(f)
        p = _rt_test_particle(f;higher=true)
        p.greek_coefs.β[4,:,:] .= 0
        model = _ResolvedFM._resolved_column_model(f.template,f.column,f.absorbed,f.rayleigh;
            gravity_ms2=10.,wavenumber_cm1=f.nu,particles=[p])
        @test all(>(0),model.rayleigh.optical_depth)
        @test all(>(0),model.scattering.greek_coefs.β[3,:,:])
        @test all(>(2eps(Float64)),model.scattering.optical_depth)
    end
end
