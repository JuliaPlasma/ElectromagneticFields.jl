- **Two families of exact three-dimensional MHD equilibria with pressure**,
  `ConstantTransformEquilibrium` and `ShearedTransformEquilibrium`. They satisfy
  `(∇ × B) × B = ∇p` in closed form on nested toroidal flux surfaces without a symmetry direction,
  the first with the rotational transform 2 on every surface, the second with a transform that varies
  from surface to surface. They follow M. Landreman, arXiv:2609.26742, and O. Issan, J. Citrin,
  M. Landreman and B. Tracey, arXiv:2610.07304. The page "Exact Three-Dimensional Equilibria" derives
  every formula. Both are in the precompile workload, so the first field of a session stays fast, and
  the precompilation of the package takes about twice as long.
- **Functions of the magnetic flux**: `flux_label`, `boundary_label`, `pressure`, `magnetic_axis`,
  `flux_surface` and `rotational_transform`. The two exact three-dimensional equilibria have all six,
  `SolovevEquilibrium` has all but the last, and `SolovevXpointEquilibrium` has the first three. The
  pressure of a Solov'ev equilibrium exists for `α = 0` only, because its toroidal field is in force
  balance with a pressure in that case alone. A missing function throws an `ArgumentError`, and so
  does `flux_surface` at an angle where a surface is open, as the boundary of
  `SolovevEquilibriumFRC` is at `x = 0`.
- **`plot_flux_surfaces` and `plot_flux_surfaces!` draw flux surfaces in three dimensions**, with `|B|`
  as colour, a cut that shows the cross-sections, and field lines on request. They work for the two
  exact three-dimensional equilibria and for `SolovevEquilibrium`, and need Makie like
  `plot_equilibrium`.
