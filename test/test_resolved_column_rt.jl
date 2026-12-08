using Test
using ExoOptics

const _ResolvedRT = ExoOptics.vSmartMOM.CoreRT
const _ResolvedFM = ExoOptics.ForwardModel

# Encode the approved prescribed-optical-depth control as synthetic cross
# sections. This is not a molecular N2/He dataset or a new planet benchmark.
function _resolved_rt_fixture(; FT=Float64,layers=1,species=:N2,
                                scattering=true,absorption=false)
    params = ExoOptics.vSmartMOM.parameters_from_yaml(joinpath(@__DIR__,"..",
        "examples","release","inputs","ideal_rayleigh.yaml"))
    params.float_type = FT
    temperatures = fill(FT(250),layers)
    pressures = collect(range(FT(.01),FT(1000);length=layers+1))
    params.T = temperatures
    params.p = pressures
    params.q = zeros(FT,layers)
    nu = sort!(FT(1e4)./FT[1.25,1.65,2.2])
    params.spec_bands = [nu]
    column = PrescribedAtmosphere(temperature_K=temperatures,pressure_hPa=pressures,
        vmr=Dict(species=>one(FT)))
    columns = hydrostatic_columns(column;gravity_ms2=FT(10))
    total_rayleigh = scattering ? FT(.1).*(FT(1.25)./(FT(1e4)./nu)).^4 : zeros(FT,3)
    tau_rayleigh = repeat(total_rayleigh./FT(layers),1,layers)
    total_absorption = absorption ? FT[0,.2,.5] : zeros(FT,3)
    tau_absorption = repeat(total_absorption./FT(layers),1,layers)
    sigma_r = tau_rayleigh./reshape(columns.species_cm2[species],1,:)
    sigma_a = tau_absorption./reshape(columns.species_cm2[species],1,:)
    provenance = Dict(species=>"synthetic encoding of prescribed optical depth, not molecular spectroscopy")
    rayleigh = ColumnRayleigh(atmosphere=column,wavenumber_cm1=nu,
        cross_sections_cm2=Dict(species=>sigma_r),
        depolarization=Dict(species=>zeros(FT,3,layers)),provenance=provenance)
    absorbed = ColumnAbsorption(atmosphere=column,wavenumber_cm1=nu,
        cross_sections_cm2=Dict(species=>sigma_a),provenance=provenance)
    template = ExoOptics.vSmartMOM.model_from_parameters(params;external_solar=true)
    return (;params,column,nu,rayleigh,absorbed,template,tau_rayleigh,tau_absorption)
end

function _wrap_resolved(f;template=f.template,column=f.column,gravity=eltype(f.nu)(10),
                         wavenumbers=f.nu)
    return _ResolvedFM._resolved_column_model(template,column,f.absorbed,f.rayleigh;
        gravity_ms2=gravity,wavenumber_cm1=wavenumbers)
end

function _replace_resolved_template(base;surfaces=base.surfaces,optics=base.optics,
                                    sources=base.sources)
    return typeof(base)(base.architecture,base.solver,base.numerics,base.geometry,
        base.quad_points,base.atmosphere,optics,surfaces,sources)
end

@testset "Internal resolved-column native RT adapter" begin
    @testset "Native one-band accessor protocol" begin
        f = _resolved_rt_fixture()
        model = _wrap_resolved(f)
        @test _ResolvedRT.get_spec_bands(model) == [f.nu]
        if isdefined(_ResolvedRT,:common_band_surface)
            @test _ResolvedRT.common_band_surface(model,[1]) === _ResolvedRT.get_surface(model,1)
            for bad in (Int[],[2],[1,1],[1,2])
                @test_throws ArgumentError _ResolvedRT.common_band_surface(model,bad)
            end
        end
        if isdefined(_ResolvedRT,:_band_wavenumbers)
            grid = _ResolvedRT._band_wavenumbers(model,[1])
            @test grid == f.nu
            grid[1] = -1
            @test model.wavenumber_cm1 == f.nu
            for bad in (Int[],[2],[1,1],[1,2])
                @test_throws ArgumentError _ResolvedRT._band_wavenumbers(model,bad)
            end
        end
    end

    @testset "Equivalent prescribed inputs through unchanged native RT" begin
        for FT in (Float64,Float32), layers in (1,2), species in (:N2,:He)
            f = _resolved_rt_fixture(;FT,layers,species)
            old_rayleigh = deepcopy(f.template.τ_rayl)
            original_T = copy(f.template.profile.T)
            model = _wrap_resolved(f)
            reference = deepcopy(f.template)
            reference.τ_rayl[1] .= f.tau_rayleigh
            reference.τ_abs[1] .= f.tau_absorption
            actual = _ResolvedRT.rt_run_toa(model)
            expected = _ResolvedRT.rt_run_toa(reference)
            tolerance = FT === Float64 ? 1e-10 : 5e-5
            @test actual ≈ expected rtol=tolerance atol=eps(FT)*10
            @test size(actual) == (1,3,3)
            @test eltype(actual) == FT
            @test all(isfinite,actual)
            @test all(>(0),actual[:,1,:])
            @test f.template.τ_rayl == old_rayleigh
            @test f.template.profile.T == original_T
            @test all(iszero,model.template.τ_rayl[1])
            @test model.profile.vmr == f.column.vmr
            @test model.profile.p_half == f.column.pressure_hPa
            @test _ResolvedRT.get_spec_bands(model) == [f.nu]
            @test _ResolvedRT.n_fourier_moments_bands(model) == [3]
        end
    end

    @testset "Exact-zero scattering and Beer-Lambert surface attenuation" begin
        for FT in (Float64,Float32), absorption in (false,true)
            f = _resolved_rt_fixture(;FT,layers=2,scattering=false,absorption)
            model = _wrap_resolved(f)
            result = _ResolvedRT.rt_run_toa(model)
            mu0 = model.quad_points.μ₀
            mu = FT(cosd(model.obs_geom.vza[1]))
            total = vec(sum(f.tau_absorption;dims=2))
            expected = FT(.2)*mu0/FT(pi).*exp.(-total.*(inv(mu0)+inv(mu)))
            tolerance = FT === Float64 ? 1e-11 : 1e-5
            @test vec(result[1,1,:]) ≈ expected rtol=tolerance
            @test all(iszero,result[1,2:3,:])
            @test !any(model.rayleigh.active)
            cache = _ResolvedRT.build_m_invariant_cache(ExoOptics.vSmartMOM.InelasticScattering.noRS{FT}(),[1],model)
            layers,frac = _ResolvedRT.constructCoreOpticalProperties(
                ExoOptics.vSmartMOM.InelasticScattering.noRS{FT}(),[1],0,model,cache)
            @test all(x->all(iszero,x.ϖ),layers)
            @test all(v->all(iszero,v[1]),frac)
        end
    end

    @testset "State snapshots, spectral surface and explicit source" begin
        f = _resolved_rt_fixture()
        model = _wrap_resolved(f)
        original = _ResolvedRT.rt_run_toa(model)
        f.column.temperature_K[1] = 251
        f.template.geometry.sza = 30
        f.rayleigh.cross_sections_cm2[:N2] .= 0
        @test _ResolvedRT.rt_run_toa(model) == original
        @test model.column.temperature_K[1] == 250
        @test model.obs_geom.sza == 45
        zero_source = _ResolvedRT.SolarBeam(F₀=zeros(3,3))
        @test all(iszero,_ResolvedRT.rt_run_toa(model;sources=zero_source))
        doubled_source = _ResolvedRT.SolarBeam(F₀=[2. 2. 2.;0. 0. 0.;0. 0. 0.])
        @test _ResolvedRT.rt_run_toa(model;sources=doubled_source) ≈ 2original
        f = _resolved_rt_fixture(scattering=false,absorption=true)
        surface = _ResolvedRT.LambertianSurfaceSpectrum([.1,.2,.3])
        template = _replace_resolved_template(f.template;surfaces=[surface])
        model = _wrap_resolved(f;template)
        result = _ResolvedRT.rt_run_toa(model)
        mu0 = model.quad_points.μ₀
        mu = cosd(model.obs_geom.vza[1])
        expected = surface.albedo*mu0/pi.*exp.(-vec(sum(f.tau_absorption;dims=2)).*(inv(mu0)+inv(mu)))
        @test vec(result[1,1,:]) ≈ expected rtol=1e-11
    end

    @testset "Resolved per-layer phase blocks are passed without averaging" begin
        f = _resolved_rt_fixture(layers=2)
        f.rayleigh.depolarization[:N2][:,2] .= .2
        model = _wrap_resolved(f)
        rs = ExoOptics.vSmartMOM.InelasticScattering.noRS{Float64}()
        cache = _ResolvedRT.build_m_invariant_cache(rs,[1],model)
        @test cache.coefficients[1].β != cache.coefficients[2].β
        for m in 0:2
            layers,fractions = _ResolvedRT.constructCoreOpticalProperties(rs,[1],m,model,cache)
            @test length(layers) == 2
            for l in 1:2
                S = ExoOptics.vSmartMOM.Scattering
                zp,zm = S.compute_Z_moments(_ResolvedRT.polarization_type(model),
                    collect(model.quad_points.qp_μ),cache.coefficients[l],m)
                sp,sm = S.compute_Z_source_moments(_ResolvedRT.polarization_type(model),
                    collect(model.quad_points.qp_μ),model.quad_points.μ₀,cache.coefficients[l],m)
                @test layers[l].Z⁺⁺ == zp
                @test layers[l].Z⁻⁺ == zm
                @test layers[l].Z₀⁺ == sp
                @test layers[l].Z₀⁻ == sm
                @test fractions[l][1] == ones(3)
            end
        end
        @test_throws ArgumentError _ResolvedRT.build_m_invariant_cache(rs,[2],model)
        @test_throws ArgumentError _ResolvedRT.rt_run_toa(model;i_band=2)
    end

    @testset "Unsupported or inconsistent input cannot silently fall back" begin
        f = _resolved_rt_fixture()
        bad = deepcopy(f.template)
        bad.τ_abs[1][1] = .01
        @test_throws ArgumentError _wrap_resolved(f;template=bad)
        bad = deepcopy(f.template)
        bad.profile.T[1] = 251
        @test_throws ArgumentError _wrap_resolved(f;template=bad)
        bad = deepcopy(f.template)
        bad.profile.p_half[end] += 1
        @test_throws ArgumentError _wrap_resolved(f;template=bad)
        @test_throws ArgumentError _wrap_resolved(f;wavenumbers=f.nu.+1)
        params = deepcopy(f.params)
        params.float_type = Float32
        mixed = ExoOptics.vSmartMOM.model_from_parameters(params;external_solar=true)
        @test_throws ArgumentError _wrap_resolved(f;template=mixed)
        embedded = ExoOptics.vSmartMOM.model_from_parameters(f.params;external_solar=false)
        @test_throws ArgumentError _wrap_resolved(f;template=embedded)
        bad = deepcopy(f.template)
        bad.solver.m_max_bands[1] = 0
        bad.solver.n_fourier_moments_bands[1] = 1
        @test_throws ArgumentError _wrap_resolved(f;template=bad)
        bad = deepcopy(f.template)
        empty!(bad.solver.m_max_bands)
        @test_throws ArgumentError _wrap_resolved(f;template=bad)
        for surface in (_ResolvedRT.LambertianSurfaceScalar(-.1),
                        _ResolvedRT.LambertianSurfaceScalar(1.1),
                        _ResolvedRT.LambertianSurfaceScalar(NaN),
                        _ResolvedRT.LambertianSurfaceSpectrum([.1]),
                        _ResolvedRT.CoxMunkSurface(wind_speed=5.))
            bad = _replace_resolved_template(f.template;surfaces=[surface])
            @test_throws ArgumentError _wrap_resolved(f;template=bad)
        end
        model = _wrap_resolved(f)
        for source in (_ResolvedRT.NoSource(),
                       _ResolvedRT.SolarBeam(sza=35.),
                       _ResolvedRT.SolarBeam(F₀=ones(1,3)),
                       _ResolvedRT.SolarBeam(F₀=fill(NaN,3,3)),
                       _ResolvedRT.SolarBeam(F₀=fill(true,3,3)),
                       _ResolvedRT.SolarBeam(F₀=[-1. -1. -1.;0. 0. 0.;0. 0. 0.]),
                       _ResolvedRT.SolarBeam(F₀=[1. 1. 1.;2. 2. 2.;0. 0. 0.]))
            @test_throws ArgumentError _ResolvedRT.rt_run_toa(model;sources=source)
        end
        for FT in (Float64,Float32)
            f = _resolved_rt_fixture(;FT)
            counts = hydrostatic_columns(f.column;gravity_ms2=FT(10)).species_cm2[:N2][1]
            f.rayleigh.cross_sections_cm2[:N2] .= eps(FT)/counts
            @test_throws ArgumentError _wrap_resolved(f)
        end
        f = _resolved_rt_fixture()
        model = _wrap_resolved(f)
        model.absorption[1] .= .75floatmax(Float64)
        model.rayleigh.optical_depth .= .75floatmax(Float64)
        @test_throws ArgumentError _ResolvedRT.rt_run_toa(model)
        model = _wrap_resolved(f)
        model.rayleigh.optical_depth .= 1e-300
        model.absorption[1] .= 1e300
        @test_throws ArgumentError _ResolvedRT.rt_run_toa(model)
    end
end
