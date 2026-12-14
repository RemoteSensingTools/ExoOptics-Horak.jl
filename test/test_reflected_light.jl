using Test, ExoOptics

@testset "Restricted reflected-light CPU interface" begin
    column = PrescribedAtmosphere(temperature_K=[250.0],pressure_hPa=[1.0,1000.0],
        vmr=Dict(:H2=>[1.0]))
    nu=[6250.0,6500.0]
    zeroopt=Dict(:H2=>zeros(2,1))
    a=ColumnAbsorption(atmosphere=column,wavenumber_cm1=nu,cross_sections_cm2=zeroopt,
        provenance=Dict(:H2=>"zero molecular absorption, analytic control"))
    r=ColumnRayleigh(atmosphere=column,wavenumber_cm1=nu,cross_sections_cm2=zeroopt,
        depolarization=zeroopt,provenance=Dict(:H2=>"zero scattering, analytic control"))
    calculate(;kw...) = reflected_stokes(column,a,r;phase_deg=0.0,surface_albedo=1.0,
        gravity_ms2=25.0,kw...)
    x=calculate(;horak_order=4)
    @test x.reflectance[1,:] ≈ fill(2/3,2) rtol=0.01
    @test maximum(abs,x.reflectance[2:end,:]) <= 1e-12
    @test x.horak_order==4 && x.node_count==16 && x.nstreams==8
    @test x.wavenumber_cm1==nu && x.normalization===:AgPhi
    @test x.incident_polarization===:unpolarized
    @test x.output_stokes_frame===:SWJ21_rotation_axis_meridian
    @test column.temperature_K==[250.] && a.wavenumber_cm1==nu
    @test_throws ArgumentError calculate(;horak_order=true)
    @test_throws ArgumentError calculate(;nstreams=2)
    @test_throws ArgumentError calculate(;particles=(false,))
    @test_throws MethodError calculate(;incident_stokes=[1.,1.,0.,0.])
    @test_throws ArgumentError reflected_stokes(column,a,r;phase_deg=180,
        gravity_ms2=25.,surface_albedo=1.)
    @test_throws ArgumentError reflected_stokes(column,a,r;phase_deg=0,
        gravity_ms2=25.,surface_albedo=1.1)
    different=ColumnRayleigh(atmosphere=column,wavenumber_cm1=nu.+1,
        cross_sections_cm2=zeroopt,depolarization=zeroopt,provenance=r.provenance)
    @test_throws ArgumentError reflected_stokes(column,a,different;phase_deg=0,
        gravity_ms2=25.,surface_albedo=1.)
end
