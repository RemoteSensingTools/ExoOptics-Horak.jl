using ExoOptics
using Test

@testset "Restricted assembly entry point" begin
    expected_source = normpath(joinpath(@__DIR__,"..","src","ExoOptics.jl"))
    @test realpath(pathof(ExoOptics)) == realpath(expected_source)
    for name in (:run_forward, :build_thermal_emission, :disk_integrate,
                 :horak_disk_integrate, :ExoParams, :DummyOpacity,
                 :DummyChemistry, :VonZeipelGD, :FibonacciDiskQuadrature,
                 :HeterogeneousScene)
        @test !isdefined(ExoOptics,name)
    end
    @test HorakCrescentQuadrature(pi/2).n == 6
    @test HorakCrescentQuadrature(pi/2,4).n == 4
    @test length(collect(horak_nodes(HorakCrescentQuadrature(pi/2)))) == 36
    @test horak_lambert_phase(pi/2) == horak_lambert_phase(pi/2,6)
    @test horak_lambert_phase_exact(0)/pi ≈ 2/3
    @test_throws ArgumentError HorakCrescentQuadrature(pi)
    @test_throws ArgumentError HorakCrescentQuadrature(pi/2,0)
    for name in (:ColumnRayleigh,:rayleigh_layer_properties,:ColumnParticleOptics)
        @test isdefined(ExoOptics,name)
    end
    @test isdefined(ExoOptics.ForwardModel,:_ResolvedColumnModel)
    @test !isdefined(ExoOptics,:_resolved_column_model)
    @test isdefined(ExoOptics.ForwardModel,:_homogeneous_horak_reflectance)
    @test !isdefined(ExoOptics,:_homogeneous_horak_reflectance)
end

@testset "Selected spherical quadrature identities" begin
    for degrees in (0,30,60,90,120,150)
        alpha = deg2rad(degrees)
        nodes = horak_nodes(HorakCrescentQuadrature(alpha))
        raw = horak_nodes(HorakCrescentQuadrature(alpha;normalized=false))
        @test length(nodes) == 36
        @test all(n->isfinite(n.weight) && n.weight>0,nodes)
        @test all(n->0<n.mu<=1 && 0<n.mu0<=1,nodes)
        @test sum(n.weight for n in nodes) ≈ (1+cos(alpha))/4
        @test [n.weight for n in raw] ≈ 2pi.*[n.weight for n in nodes]
        @test sum(n.weight*n.mu0 for n in nodes) ≈ horak_lambert_phase(alpha;normalized=true)
    end
end

include("test_prescribed_atmosphere.jl")
include("test_opacity_request.jl")
include("test_column_absorption.jl")
include("test_column_rayleigh.jl")
include("test_column_particle_optics.jl")
include("test_resolved_column_rt.jl")
include("test_particle_column_rt.jl")
include("test_resolved_column_geometry.jl")
include("test_homogeneous_horak_rt.jl")
