
# ElectromagneticFields.jl -- Modules

```@docs
MappedEquilibrium
```

```@autodocs
Modules = [ElectromagneticFields]
Order   = [:constant, :type, :macro, :function]
Filter  = t -> !(t ∈ (plot_equilibrium, plot_equilibrium!, plot_flux_surfaces,
                      plot_flux_surfaces!, flux_label, boundary_label, pressure,
                      rotational_transform, magnetic_axis, flux_surface)) &&
               !(t isa Type && t <: ElectromagneticFields.AnalyticField)
```
