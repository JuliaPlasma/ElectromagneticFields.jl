- **An exact vacuum field with nested toroidal flux surfaces**, `CubicVacuumEquilibrium`. It has no
  symmetry direction and the rotational transform −1 on every surface, in the coordinates of its field
  lines. It follows O. E. López, arXiv:2610.29921, and has all six functions of the magnetic flux and the
  pictures of `plot_flux_surfaces`. The page "Exact Vacuum Field from a Cubic" derives every formula.
- **A chart can be given by its map to cartesian coordinates alone**, as a subtype of
  `MappedEquilibrium`. Such an equilibrium defines the map, the vector potential and `periodic`, and no
  metric, no volume element and no inverse. `FieldFunctions` gives every quantity from automatic
  differentiation, without a symbolic trace, and `from_cartesian` inverts the map numerically inside the
  plasma boundary. A perturbation throws an `ArgumentError`. ForwardDiff is a new dependency.
