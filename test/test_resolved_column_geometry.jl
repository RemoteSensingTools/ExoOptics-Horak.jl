using Test
using ExoOptics

# Reuse the approved six-phase Horak control nodes. The signed azimuth is
# the same body-frame dot/triple product as the established geometry helper.
function _column_geometry_control_angles()
    angles = NamedTuple[]
    for degrees in (0,30,60,90,120,150)
        alpha = deg2rad(degrees)
        nodes = collect(horak_nodes(HorakCrescentQuadrature(alpha)))
        view = (-cos(alpha),sin(alpha),0.)
        for i in (1,18,36)
            node = nodes[i]
            cosine = view[1] - node.nx*node.mu
            sine = node.ny*view[3] - node.nz*view[2]
            push!(angles,(sza=acosd(node.mu0),vza=[acosd(node.mu)],
                          vaz=[rad2deg(atan(sine,cosine))]))
        end
    end
    return angles
end

function _geometry_reuse_fixture(;FT=Float64,particles=false)
    f = _resolved_rt_fixture(;FT,layers=2,scattering=true,absorption=true)
    supplied = particles ? [_rt_test_particle(f)] : ColumnParticleOptics[]
    model = _ResolvedFM._resolved_column_model(f.template,f.column,f.absorbed,f.rayleigh;
        gravity_ms2=FT(10),wavenumber_cm1=f.nu,particles=supplied)
    return f,supplied,model
end

@testset "Geometry-only reuse of one supplied column" begin
    @testset "Same optics as a fresh native template at Horak-node angles" begin
        for FT in (Float64,Float32), particles in (false,true)
            f,supplied,model = _geometry_reuse_fixture(;FT,particles)
            old_geometry = deepcopy(model.geometry)
            old_absorption = copy(model.absorption[1])
            old_scattering = deepcopy(model.scattering)
            for angles in _column_geometry_control_angles()
                changed = _ResolvedFM._resolved_column_geometry(model;angles...)
                params = deepcopy(f.params)
                params.sza = FT(angles.sza)
                params.vza = FT.(angles.vza)
                params.vaz = FT.(angles.vaz)
                fresh = ExoOptics.vSmartMOM.model_from_parameters(params;external_solar=true)
                reference = _ResolvedFM._resolved_column_model(fresh,f.column,f.absorbed,f.rayleigh;
                    gravity_ms2=FT(10),wavenumber_cm1=f.nu,particles=supplied)
                actual = _ResolvedRT.rt_run_toa(changed)
                expected = _ResolvedRT.rt_run_toa(reference)
                tolerance = FT === Float64 ? 1e-10 : 5e-5
                @test actual ≈ expected rtol=tolerance atol=10eps(FT)
                @test all(isfinite,actual)
                @test all(getproperty(changed,name) === getproperty(model,name) for name in
                    (:column,:absorption,:molecular_absorption,:rayleigh,
                     :scattering,:particles,:wavenumber_cm1))
                @test changed.solver === model.solver && changed.numerics === model.numerics
                @test _ResolvedRT.get_surface(changed,1) === _ResolvedRT.get_surface(model,1)
                @test changed.geometry !== model.geometry
                @test changed.quad_points.Nstreams == model.quad_points.Nstreams == 8
                @test _ResolvedRT.n_fourier_moments_bands(changed) == [3]
            end
            @test (model.geometry.sza,model.geometry.vza,model.geometry.vaz) ==
                (old_geometry.sza,old_geometry.vza,old_geometry.vaz)
            @test model.absorption[1] == old_absorption
            @test model.scattering.optical_depth == old_scattering.optical_depth
            @test all(getproperty(model.scattering.greek_coefs,name) ==
                      getproperty(old_scattering.greek_coefs,name) for name in
                      (:α,:β,:γ,:δ,:ϵ,:ζ))
        end
    end

    @testset "Independent geometry/source containers and multiple view directions" begin
        f,_,model = _geometry_reuse_fixture()
        vza,vaz = [10.,10.,50.],[-45.,45.,0.]
        source = _ResolvedRT.SolarBeam(F₀=[1. 1. 1.;0. 0. 0.;0. 0. 0.])
        changed = _ResolvedFM._resolved_column_geometry(model;sza=30.,vza,vaz,sources=source)
        vza[1] = 70
        vaz[1] = 70
        source.F₀[1,1] = 0
        @test changed.geometry.vza == [10.,10.,50.]
        @test changed.geometry.vaz == [-45.,45.,0.]
        @test changed.sources.F₀[1,1] == 1
        @test model.geometry.sza == 45
        @test model.sources.F₀ === nothing
        result = _ResolvedRT.rt_run_toa(changed)
        @test size(result) == (3,3,3)
        @test all(isfinite,result)
        explicit = _ResolvedRT.SolarBeam(sza=45.)
        explicit_model = _ResolvedFM._resolved_column_geometry(model;
            sza=45.,vza=[20.],vaz=[0.],sources=explicit)
        @test_throws ArgumentError _ResolvedFM._resolved_column_geometry(explicit_model;
            sza=30.,vza=[20.],vaz=[0.])
        replacement = _ResolvedFM._resolved_column_geometry(explicit_model;
            sza=30.,vza=[20.],vaz=[0.],sources=_ResolvedRT.SolarBeam(sza=30.))
        @test replacement.sources.sza == 30
        @test explicit_model.sources.sza == 45
    end

    @testset "Invalid geometry and changed stream rules are rejected" begin
        _,_,model = _geometry_reuse_fixture()
        for sza in (-1,90,NaN,Inf,true,"30")
            @test_throws ArgumentError _ResolvedFM._resolved_column_geometry(model;
                sza,vza=[20.],vaz=[0.])
        end
        for vza in (Float64[],[90.],[-1.],[NaN],[Inf],[true],20.)
            @test_throws ArgumentError _ResolvedFM._resolved_column_geometry(model;
                sza=30.,vza,vaz=[0.])
        end
        for vaz in (Float64[],[0.,0.],[NaN],[Inf],[true],20.)
            @test_throws ArgumentError _ResolvedFM._resolved_column_geometry(model;
                sza=30.,vza=[20.],vaz)
        end
        @test_throws ArgumentError _ResolvedFM._resolved_column_geometry(model;
            sza=30.,vza=[20.],vaz=[0.],sources=_ResolvedRT.NoSource())
        model.quad_points.wt_μ[1] *= 2
        @test_throws ArgumentError _ResolvedFM._resolved_column_geometry(model;
            sza=30.,vza=[20.],vaz=[0.])
        _,_,model32 = _geometry_reuse_fixture(FT=Float32)
        @test_throws ArgumentError _ResolvedFM._resolved_column_geometry(model32;
            sza=prevfloat(90.),vza=[20.],vaz=[0.])
        @test_throws ArgumentError _ResolvedFM._resolved_column_geometry(model32;
            sza=30.,vza=[20.],vaz=[1e100])
    end
end
