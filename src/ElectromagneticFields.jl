module ElectromagneticFields

using GeometricBase
using LinearAlgebra
using PrecompileTools
using QuadratureRules: gauss_legendre_nodes, gauss_legendre_weights
using RuntimeGeneratedFunctions
using StaticArrays
using Symbolics
using Symbolics.SymbolicUtils: term

import ConstructionBase
import ForwardDiff
import NaNMath

import GeometricBase: functions, parameters, periodic

# This module is the default `cache_module` for the code `FieldFunctions` generates, so the bodies
# built during the precompile workload below land here and survive into the package image.
RuntimeGeneratedFunctions.init(@__MODULE__)

export ElectromagneticField

include("field.jl")

export AnalyticField, AnalyticEquilibrium, AnalyticPerturbation, ZeroPerturbation
export CartesianField, CartesianEquilibrium, CartesianPerturbation

# The ITER parameters shared by the three axisymmetric tokamak charts, which describe the same
# device in different coordinates.
const ITER_R₀ = 6.2
const ITER_B₀ = 5.3
const ITER_q₀ = √2

include("analytic/analytic_field.jl")
include("analytic/cartesian_field.jl")

export FieldFunction, FieldFunctions, @precompilable_fields, clear_field_cache!
export functions, parameters, periodic, coordinates, orientation
export equilibrium, perturbation
export to_cartesian, from_cartesian, DF, DF̄, J, rangemin, rangemax
export g♭, g♯, Dg♭, Dg♯, DDg♭, DDg♯
export A♭, A♯, DA♭, DDA♭, φ
export B, DB, DDB, B♭, B♯, B♮, B♭♭, DB♭
export b♭, b♯, b♮, Db♭, Db♮, DDb♭
export a♭, a♯, a♮, c♭, c♯, c♮
export E♭, E♯, DE♭

include("analytic/field_functions.jl")

export flux_label, boundary_label, pressure, rotational_transform, magnetic_axis,
       flux_surface

include("analytic/flux_functions.jl")

export MappedEquilibrium

include("analytic/mapped_field.jl")

export ABCEquilibrium
export AxisymmetricTokamakCartesianEquilibrium, AxisymmetricTokamakCartesianITER
export AxisymmetricTokamakCylindricalEquilibrium, AxisymmetricTokamakCylindricalITER
export AxisymmetricTokamakToroidalEquilibrium, AxisymmetricTokamakToroidalITER
export AxisymmetricTokamakToroidalRegularizationEquilibrium
export ConstantTransformEquilibrium, ShearedTransformEquilibrium
export CubicVacuumEquilibrium
export DipoleField
export EzCosZPerturbation
export FieldPeriodEquilibrium
export PenningTrapAsymmetricEquilibrium
export PenningTrapBottleEquilibrium
export PenningTrapUniformEquilibrium
export QuadraticPotentialsField
export AbstractSolovevEquilibrium
export SolovevEquilibrium, SolovevEquilibriumITER, SolovevEquilibriumNSTX,
       SolovevEquilibriumFRC
export SolovevXpointEquilibrium, SolovevXpointEquilibriumITER, SolovevXpointEquilibriumNSTX
export SolovevDoubleXpointEquilibrium, SolovevDoubleXpointEquilibriumNSTX
export SolovevSymmetricEquilibrium
export SingularEquilibrium
export SymmetricQuadraticEquilibrium
export ThetaPinchEquilibrium

include("analytic/abc.jl")
include("analytic/axisymmetric_tokamak_cartesian.jl")
include("analytic/axisymmetric_tokamak_cylindrical.jl")
include("analytic/axisymmetric_tokamak_toroidal.jl")
include("analytic/axisymmetric_tokamak_toroidal_regularization.jl")
include("analytic/cubic_vacuum.jl")
include("analytic/dipole.jl")
include("analytic/exact_3d.jl")
include("analytic/ezcosz.jl")
include("analytic/field_periods.jl")
include("analytic/penning_trap_asymmetric.jl")
include("analytic/penning_trap_bottle.jl")
include("analytic/penning_trap_uniform.jl")
include("analytic/quadratic_potentials.jl")
include("analytic/solovev_abstract.jl")
include("analytic/solovev.jl")
include("analytic/solovev_toroidal.jl")
include("analytic/solovev_symmetric.jl")
include("analytic/singular.jl")
include("analytic/symmetric_quadratic.jl")
include("analytic/theta_pinch.jl")

export plot_equilibrium, plot_equilibrium!
export plot_flux_surfaces, plot_flux_surfaces!

include("plots.jl")

# Building a field in a fresh session is dominated by Julia compiling Symbolics' own machinery for
# the expression types a trace produces, not by this package: on the toroidal tokamak the symbolic
# trace and code generation account for 11 of the 12 seconds and compiling the generated code for
# 0.6. The cost is per expression shape, and because the generated code takes the parameters as an
# argument rather than baking them in, the shape is fixed by the equilibrium's type alone.
#
# Tracing one field of each type here therefore settles it for every parameter value of that type.
# The specializations land in the package image, and so does `FIELD_CACHE`, so a fresh session
# finds the generated functions already built: the first field costs 0.03 s rather than 7.7 s, and
# every one after it 0.05 ms.
#
# The constructors sit inside `@compile_workload` rather than beside it in the setup block.
# `@setup_workload` code runs during precompilation, but PrecompileTools does not put it into the
# package image, so an equilibrium constructed there is compiled afresh in every session. The two
# placements measure 0.06 s and 0.70 s in a fresh process, at the same precompilation cost, for the
# twenty equilibria other than the two exact three-dimensional ones, the `CubicVacuumEquilibrium` and
# the `FieldPeriodEquilibrium`.
#
# Every Solov'ev preset is named, not one per type. Four of them repeat the two ITER presets'
# types, so the generated code is a cache hit for them, but each preset is its own function and
# needs compiling: naming those four costs 0.2 MB of package image and 0.2 s of precompilation,
# and it halves the constructor bill above, which is 0.11 s without them. The
# three `AxisymmetricTokamak*ITER` presets are left out: they wrap a constructor the workload
# already builds, and compiling them costs 10 µs.
#
# The price is this package's own precompilation, about 20 s against 1.4 s with no workload at all,
# paid once per version. The two exact three-dimensional equilibria have much longer expressions, and
# double it. A downstream package can do the same for a field of its own; see
# `@precompilable_fields`.
#
# A `MappedEquilibrium` has no trace and no entry in the cache. What it costs in a fresh session is the
# compilation of its nested derivatives, which the workload puts into the image as well. Its inverse
# exists inside the boundary only, so the workload gives it a cartesian point from there.
@setup_workload begin
    ξ = [0.5, 0.5, 0.5]

    @compile_workload begin
        equilibria = (ABCEquilibrium(),
            AxisymmetricTokamakCartesianEquilibrium(),
            AxisymmetricTokamakCylindricalEquilibrium(),
            AxisymmetricTokamakToroidalEquilibrium(),
            AxisymmetricTokamakToroidalRegularizationEquilibrium(),
            ConstantTransformEquilibrium(),
            ShearedTransformEquilibrium(),
            CubicVacuumEquilibrium(),
            DipoleField(),
            FieldPeriodEquilibrium(),
            PenningTrapUniformEquilibrium(),
            PenningTrapBottleEquilibrium(),
            PenningTrapAsymmetricEquilibrium(),
            QuadraticPotentialsField(),
            SingularEquilibrium(),
            SolovevEquilibriumFRC(),
            SolovevEquilibriumITER(),
            SolovevEquilibriumNSTX(),
            SolovevXpointEquilibriumITER(),
            SolovevXpointEquilibriumNSTX(),
            SolovevDoubleXpointEquilibriumNSTX(),
            SolovevSymmetricEquilibrium(),
            SymmetricQuadraticEquilibrium(),
            ThetaPinchEquilibrium())

        for equ in equilibria
            field = FieldFunctions(equ)
            x = equ isa MappedEquilibrium ?
                Vector(to_cartesian(field, 0.0, magnetic_axis(0.5, equ))) : ξ
            for name in FIELD_FUNCTION_NAMES
                getfield(@__MODULE__, name)(
                    field, 0.0, name === :from_cartesian ? x : ξ)
            end
            parameters(field)
            coordinates(field)
            orientation(field)
        end
    end
end

end
