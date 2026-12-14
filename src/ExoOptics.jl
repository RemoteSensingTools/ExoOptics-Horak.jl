"""Restricted CPU reflected-light interface for homogeneous spherical exoplanets."""
module ExoOptics

import vSmartMOM

const EXOOPTICS_VERSION = v"0.1.0"

module Geometry
using FastGaussQuadrature: gausslegendre
include("Geometry/StokesRotation.jl")
include("Geometry/HorakQuadrature.jl")
include("Geometry/ViewingFrame.jl")
end

module Inputs
include("Inputs/PhysicalInputs.jl")
include("Inputs/PrescribedAtmosphere.jl")
include("Inputs/HydrostaticColumns.jl")
end

module Opacity
include("Opacity/CrossSectionGrid.jl")
include("Opacity/OpacityValidation.jl")
end

module ForwardModel
import vSmartMOM
using ..Geometry: HorakCrescentQuadrature, horak_nodes, relative_azimuth,
                  stokes_rotation_angles, SWJ21_EXO
using ..Inputs: PrescribedAtmosphere, validate_atmosphere, hydrostatic_columns,
                nlayers, _canonical_species
include("ForwardModel/ColumnAbsorption.jl")
include("ForwardModel/ColumnRayleigh.jl")
include("ForwardModel/ColumnParticleOptics.jl")
include("ForwardModel/ResolvedColumnRT.jl")
include("ForwardModel/HomogeneousHorakRT.jl")
include("ForwardModel/ReflectedLight.jl")
end

using .Geometry: HorakCrescentQuadrature, HorakCrescentNode, horak_nodes,
                 horak_nodes_sphere_general, horak_lambert_phase,
                 horak_lambert_phase_exact
using .Inputs: PlanetBulkProperties, surface_gravity, GasMixture,
               parse_gas_mixture, molecular_mass, mean_molar_mass,
               PrescribedAtmosphere, validate_atmosphere, hydrostatic_columns,
               nlayers
using .Opacity: CrossSectionGrid, validate_opacity_grid, validate_opacity_coverage,
                validate_opacity_request
using .ForwardModel: ColumnAbsorption, absorption_optical_depth
using .ForwardModel: ColumnRayleigh, rayleigh_layer_properties, ColumnParticleOptics
using .ForwardModel: reflected_stokes

export EXOOPTICS_VERSION
export HorakCrescentQuadrature, HorakCrescentNode, horak_nodes,
       horak_nodes_sphere_general, horak_lambert_phase, horak_lambert_phase_exact
export PlanetBulkProperties, surface_gravity, GasMixture, parse_gas_mixture,
       molecular_mass, mean_molar_mass, PrescribedAtmosphere, validate_atmosphere,
       hydrostatic_columns, nlayers
export CrossSectionGrid, validate_opacity_grid, validate_opacity_coverage,
       validate_opacity_request
export ColumnAbsorption, absorption_optical_depth
export ColumnRayleigh, rayleigh_layer_properties, ColumnParticleOptics
export reflected_stokes

end
