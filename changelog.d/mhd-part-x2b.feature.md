- **Exact MHD equilibria with any number of field periods**, `FieldPeriodEquilibrium`. They have pressure,
  nested toroidal flux surfaces and an integer rotational transform, in the coordinates of their field
  lines, and some of them are knotted. They follow O. Issan, L. José, M. Landreman, J. Citrin and B. Tracey,
  arXiv:2611.07672. They have all six functions of the magnetic flux and the pictures of
  `plot_flux_surfaces`. The constructor refuses parameters without a regular chart inside the boundary, but
  it does not test whether the plasma intersects itself. The page "Exact Equilibria with N Field Periods"
  derives the formulas.
