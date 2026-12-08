using Test
using ExoOptics
using ExoOptics.Geometry: relative_azimuth

# Synthetic optical-depth controls only. The test helpers deliberately supply
# the local incident Stokes vector instead of choosing a public source default.
function _homogeneous_beams(model,n=6)
    FT = _ResolvedRT.float_type(model)
    values = zeros(FT,_ResolvedRT.polarization_type(model).n,
                   length(model.wavenumber_cm1),n*n)
    values[1,:,:] .= one(FT)
    return values
end

function _homogeneous_run(model,degrees; n=6,
                           beams=_homogeneous_beams(model,n))
    return _ResolvedFM._homogeneous_horak_reflectance(model;
        theta_incl=pi/2,phi_pl=pi-deg2rad(degrees),local_incident_stokes=beams,n)
end

# Independently rebuild native models at each node, with the same supplied
# optics encoded through native molecular/aerosol channels. Derive azimuth
# and outgoing rotation from body-frame vectors, not the new disk driver.
function _homogeneous_native_reference(f,model,particles,beams;
                                         theta=pi/2,phi=pi/2,n=6)
    FT = _ResolvedRT.float_type(model)
    alpha = acos(clamp(-sin(theta)*cos(phi),-1.,1.))
    nodes = horak_nodes(HorakCrescentQuadrature(alpha,n;normalized=false);
                        theta_incl=theta,phi_pl=phi)
    view = (sin(theta)*cos(phi),sin(theta)*sin(phi),cos(theta))
    result = zeros(3,length(f.nu))
    for node in nodes
        params = deepcopy(f.params)
        params.sza = FT(acosd(node.mu0))
        params.vza = FT[acosd(node.mu)]
        cosnum = view[1]-node.nx*node.mu
        sinnum = node.ny*view[3]-node.nz*view[2]
        params.vaz = FT[rad2deg(atan(sinnum,cosnum))]
        base = ExoOptics.vSmartMOM.model_from_parameters(params;external_solar=true)
        if isempty(particles)
            base.τ_abs[1] .= f.tau_absorption
            base.τ_rayl[1] .= f.tau_rayleigh
        else
            base = _native_particle_reference(merge(f,(template=base,)),model,particles)
        end
        source = _ResolvedRT.SolarBeam(F₀=copy(beams[:,:,node.k]))
        local_values = _ResolvedRT.rt_run_toa(base;sources=source)
        mu = node.nx*view[1]+node.ny*view[2]+node.nz*view[3]
        den = sqrt(1-mu*mu)
        cb = (node.nz-mu*view[3])/(sin(theta)*den)
        sb = (-sin(phi)*node.nx+cos(phi)*node.ny)/den
        c2,s2 = 2cb*cb-1,2cb*sb
        for j in eachindex(f.nu)
            scale = node.weight/beams[1,j,node.k]
            q,u = local_values[1,2,j],local_values[1,3,j]
            result[1,j] += scale*local_values[1,1,j]
            result[2,j] += scale*(c2*q+s2*u)
            result[3,j] += scale*(-s2*q+c2*u)
        end
    end
    return result
end

@testset "One homogeneous supplied column over the Horak disk" begin
    @testset "Same-order Lambert normalization and explicit orders" begin
        for FT in (Float64,Float32)
            f = _resolved_rt_fixture(;FT,scattering=false)
            model = _wrap_resolved(f)
            tolerance = FT === Float64 ? 1e-10 : 5e-5
            for degrees in (0,30,60,90,120,150), n in (4,6,8)
                result = _homogeneous_run(model,degrees;n)
                expected = .2horak_lambert_phase(result.alpha,n;normalized=false)/pi
                @test result.reflectance[1,:] ≈ fill(expected,3) rtol=tolerance
                @test all(iszero,result.reflectance[2:3,:])
                @test result.horak_order == n && result.node_count == n*n
                @test result.normalization === :AgPhi
                @test result.rt_float_type === FT
                @test result.integration_float_type === Float64
                @test result.wavenumber_cm1 == f.nu
                @test result.output_stokes_frame === :SWJ21_rotation_axis_meridian
                @test result.incident_stokes_frame === :native_local_per_node
            end
        end
        f = _resolved_rt_fixture(scattering=false)
        model = _wrap_resolved(f)
        default = _ResolvedFM._homogeneous_horak_reflectance(model;
            theta_incl=pi/2,phi_pl=pi/2,local_incident_stokes=_homogeneous_beams(model))
        @test default.horak_order == 6 && default.node_count == 36
        @test default.reflectance == _homogeneous_run(model,90.).reflectance
        surface = _ResolvedRT.LambertianSurfaceScalar(1.)
        white = _wrap_resolved(f;template=_replace_resolved_template(f.template;surfaces=[surface]))
        full = _homogeneous_run(white,0.;n=64)
        @test full.reflectance[1,:] ≈ fill(2/3,3) rtol=2e-5 atol=2e-6
    end

    @testset "Full native disk parity with resolved gas and particle layers" begin
        for FT in (Float64,Float32), particles in (false,true)
            f,supplied,model = _geometry_reuse_fixture(;FT,particles)
            beams = _homogeneous_beams(model)
            # Different spectral irradiances must cancel from reflectance.
            beams[1,1,:] .= FT(2)
            beams[1,2,:] .= FT(.5)
            beams[1,3,:] .= FT(4)
            original_beams = copy(beams)
            original_T = copy(model.column.temperature_K)
            original_depth = copy(model.absorption[1])
            original_geometry = deepcopy(model.geometry)
            for degrees in (0,30,60,90,120,150)
                actual = _homogeneous_run(model,degrees;beams)
                expected = _homogeneous_native_reference(f,model,supplied,beams;
                    phi=pi-deg2rad(degrees))
                tolerance = FT === Float64 ? 1e-10 : 5e-5
                @test actual.reflectance ≈ expected rtol=tolerance atol=10eps(FT)
                @test all(isfinite,actual.reflectance)
                @test all(>(0),actual.reflectance[1,:])
                @test maximum(abs,actual.reflectance[3,:]) < 10eps(FT)
            end
            @test beams == original_beams
            @test model.column.temperature_K == original_T
            @test model.absorption[1] == original_depth
            @test model.geometry.sza == original_geometry.sza
            @test model.geometry.vza == original_geometry.vza
            @test model.geometry.vaz == original_geometry.vaz
            first = _homogeneous_run(model,90.;beams)
            unit = _homogeneous_run(model,90.)
            @test first.reflectance ≈ unit.reflectance rtol=(FT === Float64 ? 1e-10 : 5e-5)
            first.wavenumber_cm1[1] = -1
            @test model.wavenumber_cm1 == f.nu
        end
        f,supplied,model = _geometry_reuse_fixture(particles=true)
        beams = _homogeneous_beams(model)
        actual = _ResolvedFM._homogeneous_horak_reflectance(model;
            theta_incl=pi/3,phi_pl=pi/2,local_incident_stokes=beams)
        expected = _homogeneous_native_reference(f,model,supplied,beams;
            theta=pi/3,phi=pi/2)
        @test actual.reflectance ≈ expected rtol=1e-10 atol=1e-12
    end

    @testset "Scalar and full-Stokes unpolarized controls" begin
        for pol in (_ResolvedRT.Stokes_I(),_ResolvedRT.Stokes_IQUV())
            f = _resolved_rt_fixture()
            params = deepcopy(f.params)
            params.polarization_type = pol
            template = ExoOptics.vSmartMOM.model_from_parameters(params;external_solar=true)
            model = _wrap_resolved(f;template)
            result = _homogeneous_run(model,90.)
            @test size(result.reflectance) == (pol.n,3)
            @test all(isfinite,result.reflectance)
            @test all(>(0),result.reflectance[1,:])
            pol.n == 4 && @test all(iszero,result.reflectance[4,:])
        end
    end

    @testset "Previously approved thin-Rayleigh polarization limit" begin
        f = _resolved_rt_fixture()
        f.rayleigh.cross_sections_cm2[:N2] .*= 1e-5
        black = _ResolvedRT.LambertianSurfaceScalar(0.)
        model = _wrap_resolved(f;template=_replace_resolved_template(f.template;surfaces=[black]))
        for degrees in (0,30,60,90,120,150)
            result = _homogeneous_run(model,degrees;n=4)
            expected = sind(degrees)^2/(1+cosd(degrees)^2)
            for j in axes(result.reflectance,2)
                intensity,q,u = result.reflectance[:,j]
                @test intensity > 0
                @test abs(hypot(q,u)/intensity-expected) < 3e-4
                @test abs(u/intensity) < 1e-10
            end
        end
    end

    @testset "Explicit inputs and scope cannot silently change" begin
        _,_,model = _geometry_reuse_fixture()
        beams = _homogeneous_beams(model)
        run(;theta_incl=pi/2,phi_pl=pi/2,n=6,local_incident_stokes=beams) =
            _ResolvedFM._homogeneous_horak_reflectance(model;
                theta_incl,phi_pl,n,local_incident_stokes)
        @test_throws UndefKeywordError _ResolvedFM._homogeneous_horak_reflectance(model;
            theta_incl=pi/2,phi_pl=pi/2)
        for n in (0,-1,true,1.5,Inf,typemax(Int))
            @test_throws ArgumentError run(;n)
        end
        for theta_incl in (-1,4,NaN,Inf,true,"90")
            @test_throws ArgumentError run(;theta_incl)
        end
        for phi_pl in (NaN,Inf,true,"90")
            @test_throws ArgumentError run(;phi_pl)
        end
        @test_throws ArgumentError run(phi_pl=0.)
        for invalid in (zeros(3,3),zeros(3,3,35),zeros(2,3,36),
                        zeros(Float32,3,3,36),fill(true,3,3,36),nothing)
            @test_throws ArgumentError run(local_incident_stokes=invalid)
        end
        for value in (0.,-1.,NaN,Inf)
            bad = copy(beams)
            bad[1,1,:] .= value
            @test_throws ArgumentError run(local_incident_stokes=bad)
        end
        bad = copy(beams)
        bad[1,1,2] = 2
        @test_throws ArgumentError run(local_incident_stokes=bad)
        bad = copy(beams)
        bad[2,1,1] = 2
        @test_throws ArgumentError run(local_incident_stokes=bad)
        @test_throws MethodError _ResolvedFM._homogeneous_horak_reflectance(model;
            theta_incl=pi/2,phi_pl=pi/2,local_incident_stokes=beams,eta=.1)
        @test_throws MethodError _ResolvedFM._homogeneous_horak_reflectance(model;
            theta_incl=pi/2,phi_pl=pi/2,local_incident_stokes=beams,
            local_stokes=(node,grid)->zeros(3,3))
        _,_,model32 = _geometry_reuse_fixture(FT=Float32)
        tiny = _homogeneous_beams(model32)
        tiny[1,1,:] .= floatmax(Float32)
        tiny[2,1,1] = nextfloat(0f0)
        @test_throws ArgumentError _homogeneous_run(model32,90.;beams=tiny)
        f = _resolved_rt_fixture()
        params = deepcopy(f.params)
        params.polarization_type = _ResolvedRT.Stokes_IQ()
        @test_throws ArgumentError begin
            iq = _wrap_resolved(f;template=ExoOptics.vSmartMOM.model_from_parameters(params;external_solar=true))
            _homogeneous_run(iq,90.)
        end
        model.column.temperature_K[1] = NaN
        @test_throws ArgumentError run()
    end
end
