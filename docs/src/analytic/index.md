# Analytic Fields

ElectromagneticFields.jl provides a collection of analytically known electromagnetic fields.
Each of them is a type taking the parameters of the field, from which `FieldFunctions`
makes the evaluation routines — see
[Usage](../usage.md) for the general workflow, [Coordinates](../coordinates.md) for the charts
listed below, [Fields](../fields.md) for the field quantities each of them provides, and
[Plotting](../plotting.md) for how the figures on the following pages are made.

| Field | Coordinates | |
|---|---|---|
| [Arnold-Beltrami-Childress Field](@ref) | ``(x,y,z)`` | three-dimensional field with chaotic field lines |
| [Axisymmetric Tokamak (Cartesian)](@ref) | ``(x,y,z)`` | simple tokamak with circular flux surfaces |
| [Axisymmetric Tokamak (Cylindrical)](@ref) | ``(R,Z,\phi)`` | the same field in cylindrical coordinates |
| [Axisymmetric Tokamak (Toroidal)](@ref) | ``(r,\theta,\phi)`` | the same field in toroidal coordinates |
| [Dipole](@ref) | ``(x,y,z)`` | magnetic dipole |
| [Exact Three-Dimensional Equilibria](@ref) | ``(x,y,z)`` | two MHD equilibria with pressure and no symmetry direction |
| [Exact Vacuum Field from a Cubic](@ref) | ``(\lambda,\beta,\varphi)`` | vacuum field with nested flux surfaces and no symmetry direction |
| [Exact Equilibria with N Field Periods](@ref) | ``(\rho,\zeta,\eta)`` | MHD equilibria with pressure and any number of field periods, some of them knotted |
| [Penning Traps](@ref) | ``(x,y,z)`` | three Penning trap configurations |
| [Quadratic Potentials](@ref) | ``(x,y,z)`` | electromagnetic field with quadratic potentials |
| [Singular Field](@ref) | ``(x,y,z)`` | magnetic field diverging on the axis |
| [Solov'ev Equilibrium](@ref) | ``(R,Z,\phi)`` | flexible Grad-Shafranov solutions, with and without X-point |
| [Symmetric Solov'ev Equilibrium](@ref) | ``(x,y,z)`` | up/down and left/right symmetric Solov'ev solution |
| [Symmetric Quadratic Field](@ref) | ``(x,y,z)`` | magnetic field growing quadratically with the radius |
| [Theta Pinch](@ref) | ``(x,y,z)`` | homogeneous field along the ``z`` axis |
| [Perturbations](@ref) | ``(x,y,z)`` | fields added to an equilibrium before code generation |
