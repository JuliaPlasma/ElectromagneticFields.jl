# ElectromagneticFields.jl

*Common Interface for Electromagnetic Fields*

[![Stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://juliaplasma.github.io/ElectromagneticFields.jl/stable/)
[![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://juliaplasma.github.io/ElectromagneticFields.jl/dev/)
[![License](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE.md)
[![PkgEval Status](https://juliaci.github.io/NanosoldierReports/pkgeval_badges/E/ElectromagneticFields.svg)](https://juliaci.github.io/NanosoldierReports/pkgeval_badges/E/ElectromagneticFields.html)
[![CI](https://github.com/JuliaPlasma/ElectromagneticFields.jl/actions/workflows/CI.yml/badge.svg)](https://github.com/JuliaPlasma/ElectromagneticFields.jl/actions/workflows/CI.yml)
[![Documentation](https://github.com/JuliaPlasma/ElectromagneticFields.jl/actions/workflows/Documenter.yml/badge.svg)](https://github.com/JuliaPlasma/ElectromagneticFields.jl/actions/workflows/Documenter.yml)
[![Coverage](https://codecov.io/gh/JuliaPlasma/ElectromagneticFields.jl/graph/badge.svg?token=shiEHXD1rj)](https://codecov.io/gh/JuliaPlasma/ElectromagneticFields.jl)
[![DOI](https://zenodo.org/badge/doi/10.5281/zenodo.3662494.svg)](https://doi.org/10.5281/zenodo.3662494)

ElectromagneticFields.jl provides analytical magnetic equilibria, electromagnetic fields, and perturbations on Cartesian and curvilinear coordinate charts (`AnalyticEquilibrium`, `AnalyticPerturbation`, `CartesianEquilibrium`, `CartesianPerturbation`).
From a field's potentials and chart geometry, `FieldFunctions` symbolically derives (via Symbolics.jl) and compiles (via RuntimeGeneratedFunctions.jl) cached, allocation-free, type-stable evaluation routines with common subexpression elimination (CSE).
All shipped equilibria are precompiled into the package image through a PrecompileTools workload, and downstream packages can precompile custom fields with `@precompilable_fields`.

See the [stable documentation](https://juliaplasma.github.io/ElectromagneticFields.jl/stable/) ([development version](https://juliaplasma.github.io/ElectromagneticFields.jl/dev/)) for full guides on [Usage](https://juliaplasma.github.io/ElectromagneticFields.jl/stable/usage/), [Interface](https://juliaplasma.github.io/ElectromagneticFields.jl/stable/interface/), [Code Generation](https://juliaplasma.github.io/ElectromagneticFields.jl/stable/generation/), [Analytic Fields](https://juliaplasma.github.io/ElectromagneticFields.jl/stable/analytic/), and [Plotting](https://juliaplasma.github.io/ElectromagneticFields.jl/stable/plotting/).

## Installation

ElectromagneticFields.jl requires Julia 1.12 or later.
Install it from the Julia REPL:

```julia
using Pkg
Pkg.add("ElectromagneticFields")
```

To use the optional plotting routines, install and load [Makie](https://docs.makie.org) or one of its backends, for example `Pkg.add("CairoMakie")` followed by `using CairoMakie`.

## Quick Start

Construct an equilibrium, build its compiled `FieldFunctions`, and evaluate field quantities at time `t` and chart coordinates `ξ` (passed either as a vector or as three scalar arguments):

```julia
using ElectromagneticFields

# Axisymmetric tokamak equilibrium in cylindrical (R, Z, ϕ) coordinates
equ = AxisymmetricTokamakCylindricalEquilibrium(6.2, 5.3, 2.0)

# Symbolically derive and compile evaluation routines
field = FieldFunctions(equ)

t = 0.0
ξ = [6.5, 0.5, 0.25]

B(field, t, ξ)      # magnetic field magnitude |B|
B♭(field, t, ξ)     # covariant magnetic field (SVector{3})
B♯(field, t, ξ)     # contravariant magnetic field (SVector{3})
B♮(field, t, ξ)     # physical orthonormal components (SVector{3})
```

Equilibria and compatible perturbations compose symbolically before code generation:

```julia
perturbed = FieldFunctions(ThetaPinchEquilibrium(), EzCosZPerturbation(2.0))
φ(perturbed, 0.0, [0.5, 0.5, 0.125])
E♭(perturbed, 0.0, [0.5, 0.5, 0.125])
```

## Capabilities

### Shipped Fields and Perturbations

- **Axisymmetric tokamak equilibria**: Cartesian (`AxisymmetricTokamakCartesianEquilibrium`), cylindrical (`AxisymmetricTokamakCylindricalEquilibrium`), and toroidal (`AxisymmetricTokamakToroidalEquilibrium`) charts, plus a toroidal variant in a gauge regular on the magnetic axis (`AxisymmetricTokamakToroidalRegularizationEquilibrium`), with ITER presets (`AxisymmetricTokamakCartesianITER`, `AxisymmetricTokamakCylindricalITER`, `AxisymmetricTokamakToroidalITER`).
- **Solov'ev Grad–Shafranov equilibria**: smooth (`SolovevEquilibrium`), single X-point (`SolovevXpointEquilibrium`), double X-point (`SolovevDoubleXpointEquilibrium`), and symmetric (`SolovevSymmetricEquilibrium`), with ITER, NSTX, and FRC presets (`SolovevEquilibriumITER`, `SolovevEquilibriumNSTX`, `SolovevEquilibriumFRC`, `SolovevXpointEquilibriumITER`, `SolovevXpointEquilibriumNSTX`, `SolovevDoubleXpointEquilibriumNSTX`).
- **Exact three-dimensional MHD equilibria with pressure**: constant (`ConstantTransformEquilibrium`) and sheared (`ShearedTransformEquilibrium`) rotational transform.
- **Exact vacuum field with nested toroidal flux surfaces**: `CubicVacuumEquilibrium`, without a symmetry direction and with the rotational transform −1, in the coordinates of its field lines.
- **Exact MHD equilibria with any number of field periods**: `FieldPeriodEquilibrium`, with pressure and an integer rotational transform, in the coordinates of its field lines. Some of them are knotted.
- **Penning traps**: uniform (`PenningTrapUniformEquilibrium`), magnetic bottle (`PenningTrapBottleEquilibrium`), and asymmetric (`PenningTrapAsymmetricEquilibrium`) configurations.
- **Other analytical fields**: Arnold–Beltrami–Childress (`ABCEquilibrium`), magnetic dipole (`DipoleField`), quadratic potentials (`QuadraticPotentialsField`), singular field (`SingularEquilibrium`), symmetric quadratic field (`SymmetricQuadraticEquilibrium`), and theta pinch (`ThetaPinchEquilibrium`).
- **Perturbations**: `EzCosZPerturbation` (1D Cartesian electrostatic perturbation), combined with any equilibrium on a matching chart via `FieldFunctions(equ, pert)` with volume-element (`J`) and metric consistency checks.

### Evaluation Interface

Every field and chart accessor returns a scalar or a `StaticArrays` tensor following the musical-isomorphism convention (`♭` covariant, `♯` contravariant, `♮` physical orthonormal frame, and leading `D`/`DD` for derivatives with respect to chart coordinates):

- **Potentials**: `A♭`, `A♯`, `DA♭`, `DDA♭`, `φ`
- **Magnetic field and two-form**: `B`, `DB`, `DDB`, `B♭`, `B♯`, `B♮`, `B♭♭`, `DB♭`
- **Unit magnetic field and adapted frame**: `b♭`, `b♯`, `b♮`, `Db♭`, `Db♮`, `DDb♭`, `a♭`, `a♯`, `a♮`, `c♭`, `c♯`, `c♮`
- **Electric field**: `E♭`, `E♯`, `DE♭`
- **Metric and derivatives**: `g♭`, `g♯`, `Dg♭`, `Dg♯`, `DDg♭`, `DDg♯`
- **Chart maps and bounds**: `to_cartesian`, `from_cartesian`, `DF`, `DF̄`, `J`, `rangemin`, `rangemax`

Metadata and container accessors return the corresponding stored values (`NamedTuple`, `Int`, `SVector{3, Bool}`, or field objects): `functions`, `parameters`, `coordinates`, `orientation`, `periodic`, `equilibrium`, `perturbation`.

The exact three-dimensional equilibria, the exact vacuum field, the equilibria with N field periods and the Solov'ev equilibria also have functions of the magnetic flux: `flux_label`, `boundary_label`, `pressure`, `magnetic_axis`, `flux_surface`, and `rotational_transform`.
Not every one of these equilibria has all of them.

### Plotting

Loading Makie activates the `ElectromagneticFieldsMakieExt` package extension, which provides `plot_equilibrium` and `plot_equilibrium!` methods for flux-surface contours (tokamak and Solov'ev equilibria), vector-potential component plots, and $|B|$ mid-plane contours (ABC field), and `plot_flux_surfaces` and `plot_flux_surfaces!` methods for flux surfaces in three dimensions:

```julia
using CairoMakie
using ElectromagneticFields

plot_equilibrium(SolovevEquilibriumITER())
```

## Extending and Precompiling Custom Fields

Custom fields subtype `CartesianEquilibrium` or `AnalyticEquilibrium` (and perturbations subtype `CartesianPerturbation` or `AnalyticPerturbation` under `ElectromagneticField` / `AnalyticField` / `CartesianField`).
For Cartesian charts, custom types extend the unexported covariant vector potential methods (`ElectromagneticFields.A₁`, `A₂`, `A₃`) and optionally `φ`, written generically for symbolic tracing and paired with a symbolic-compatible parametric constructor (or a custom `symbolic_copy` method); curvilinear charts also supply the coordinate maps, metric, `J`, `orientation`, and `periodic`.
A chart without an inverse in closed form subtypes `MappedEquilibrium` and supplies its map alone: every quantity then comes from automatic differentiation (via ForwardDiff.jl) in place of a symbolic trace, and `from_cartesian` inverts the map numerically inside the plasma boundary.
See the *Adding a Field* section of the [Code Generation](https://juliaplasma.github.io/ElectromagneticFields.jl/stable/generation/) guide for the constructor and symbolic-method requirements.

Generated code is keyed by field type rather than parameter values and cached across calls (`clear_field_cache!()` resets the cache after interactive method redefinitions; `cache = false` bypasses it, and `cse = false` disables common subexpression elimination).
Downstream packages can precompile fixed or custom fields into their own package image by calling `@precompilable_fields` and passing `cache_module = @__MODULE__` to `FieldFunctions`; see the [Code Generation](https://juliaplasma.github.io/ElectromagneticFields.jl/stable/generation/) documentation for details.

## References

- Antoine J. Cerfon, Jeffrey P. Freidberg. "One size fits all" analytic solutions to the Grad–Shafranov equation. [Physics of Plasmas 17, 032502, 2010](https://doi.org/10.1063/1.3328818).
- Opal Issan, Jonathan Citrin, Matt Landreman, Brendan Tracey. Analytic non-axisymmetric 3D MHD equilibria without stellarator symmetry. [arXiv:2610.07304, 2026](https://arxiv.org/abs/2610.07304).
- Matt Landreman. Analytic toroidal 3D MHD equilibria and steady Euler flows with invariant surfaces. [arXiv:2609.26742, 2026](https://arxiv.org/abs/2609.26742).
- Omar E. López. Exact nonsymmetric vacuum magnetic field with nested toroidal flux surfaces and nonzero rotational transform. [arXiv:2610.29921, 2026](https://arxiv.org/abs/2610.29921).
- Patrick J. McCarthy. Analytical solutions to the Grad–Shafranov equation for tokamak equilibrium with dissimilar source functions. [Physics of Plasmas 6, 3554, 1999](https://doi.org/10.1063/1.873630).
- Yanyan Shi, Yajuan Sun, Yulei Wang, Jian Liu. Study of adaptive symplectic methods for simulating charged particle dynamics. [Journal of Computational Dynamics 6, 429-448, 2019](https://doi.org/10.3934/jcd.2019022).

## Contributing

Contributions are welcome. See [CONTRIBUTING.md](CONTRIBUTING.md) for git hooks.
