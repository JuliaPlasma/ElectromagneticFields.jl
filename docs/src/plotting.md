# Plotting

Most analytic equilibria can be plotted directly; the exceptions are the three Penning traps, which
have no plotting method and say so in an `ArgumentError`. The plotting routines are provided by a
package extension, so they become available as soon as [Makie](https://docs.makie.org) or one of its
backends is loaded. For documentation and other static output CairoMakie is the natural choice:

```@example plotting
using CairoMakie
using ElectromagneticFields

plot_equilibrium(SolovevEquilibriumITER())
```

What is shown depends on the field. For the tokamak and Solov'ev equilibria it is the poloidal flux
function ``\psi``, whose contours are the flux surfaces — that is the third covariant component
`A₃`, which is ``A_\phi`` in the toroidal charts and ``R \, A_y`` in the cartesian tokamak. The
Solov'ev equilibrium draws the plasma boundary on top in red; it is the only one that does. For the
remaining fields defined in cartesian coordinates the plot shows one panel per component of the
vector potential, and for the ABC field the absolute value of the magnetic field in the three
mid-planes. The two [exact three-dimensional equilibria](analytic/exact_3d.md), the
[exact vacuum field](analytic/cubic_vacuum.md) and the
[exact equilibria with N field periods](analytic/field_periods.md) show a flux surface in three
dimensions, as described in [Flux Surfaces in Three Dimensions](@ref).


## Adjusting the Plot

Every contour plot accepts the number of contour `levels`, the axis labels `title`, `xlabel` and
`ylabel`, the `aspect` ratio, and an opt-in `colorbar`. Most of them are sampled on a rectangular
grid and accordingly take its resolution as `nx` and `ny` and its extent as `xlims` and `ylims`;
the ABC field is the exception, being sampled on a cubic grid of `nx` points per direction. The
Solov'ev equilibrium takes `boundary` in addition, to switch off the plasma boundary drawn on top
of the flux surfaces. The figure `size` belongs to `plot_equilibrium` alone — `plot_equilibrium!`
draws into a figure that already has one.

Anything not recognised is forwarded to Makie's `contour!`, so e.g. `colormap` and `linewidth`
work too:

```@example plotting
plot_equilibrium(SolovevEquilibriumNSTX();
    xlims = (0.05, 2.3),
    ylims = (-2.25, +2.25),
    levels = 60,
    size = (350, 500),
    colormap = :plasma,
)
```

The colorbar, off by default, is built from the range of the data, since a line contour carries no
colormap Makie could derive one from:

```@example plotting
plot_equilibrium(ThetaPinchEquilibrium(); colorbar = true, size = (900, 400))
```


## Composing Figures

`plot_equilibrium` creates a figure of its own. To draw into an existing one — to compare
several configurations side by side, or to combine an equilibrium with other plots — use
`plot_equilibrium!`, which takes any Makie grid position as its first argument. It works the same
way for the fields that draw a single panel and for those that draw one per component:

```@example plotting
fig = Figure(size = (900, 400))

plot_equilibrium!(fig[1,1], SolovevEquilibriumITER();
    title = "ITER", xlims = (0.6, 1.4))
plot_equilibrium!(fig[1,2], SolovevEquilibriumNSTX();
    title = "NSTX", xlims = (0.05, 2.3), ylims = (-2.25, +2.25))
plot_equilibrium!(fig[1,3], SolovevEquilibriumFRC();
    title = "FRC", xlims = (0.0, 2.0), ylims = (-10.0, +10.0),
    aspect = AxisAspect(0.5))

fig
```

Note the `aspect` keyword on the last panel. By default the axes use `DataAspect()`, so that one
unit in ``R`` has the same length as one unit in ``Z``. That is the right choice almost
everywhere, but a field reversed configuration is so elongated that it would leave the panel a
thin sliver, hence the explicit aspect ratio.

`plot_equilibrium!` returns the `Axis` it created — or the vector of axes, for the fields that
draw more than one panel — so the axis can be adjusted afterwards:

```@example plotting
fig = Figure(size = (450, 400))

ax = plot_equilibrium!(fig[1,1], AxisymmetricTokamakCylindricalEquilibrium())
scatter!(ax, [1.0], [0.0]; marker = :xcross, color = :red, markersize = 15)
text!(ax, 1.02, 0.02; text = "magnetic axis", color = :red)

fig
```


## Flux Surfaces in Three Dimensions

`plot_flux_surfaces` draws flux surfaces as they lie in space, with ``|B|`` as colour. It needs the
[Flux Functions](@ref) of the equilibrium, which the two
[exact three-dimensional equilibria](analytic/exact_3d.md), the
[exact vacuum field](analytic/cubic_vacuum.md), the
[exact equilibria with N field periods](analytic/field_periods.md) and the smooth Solov'ev equilibrium
have:

```@example plotting
equ = SolovevEquilibriumITER()

fig = plot_flux_surfaces(equ)
save("flux_surfaces_solovev.png", fig) # hide
nothing # hide
```

![Plasma boundary of the ITER Solov'ev equilibrium](flux_surfaces_solovev.png)

By default it shows the plasma boundary. A quarter of the toroidal angle is cut away, and the two
cross-sections at the ends of the cut show the field from the magnetic axis to the boundary. `labels`
chooses the surfaces, `cut` the range of the toroidal angle, and `lines` the number of field lines on
the outermost surface:

```@example plotting
equ = ConstantTransformEquilibrium()

fig = plot_flux_surfaces(equ; cut = nothing, lines = 1)
save("flux_surfaces_line.png", fig) # hide
nothing # hide
```

![Closed flux surface with one field line](flux_surfaces_line.png)

The boundary of `SolovevEquilibriumFRC` is not a closed surface, so the default `labels` throw an
`ArgumentError` for it. [Magnetic Axis and Flux Surfaces](@ref) gives a label that draws.

The field line in the picture closes on itself after two poloidal turns. CairoMakie draws the objects
in the order of their creation and not by their distance from the camera, so **it draws a field line
also where a surface hides it**. For the same reason a cross-section can show through the surface in
front of it when `azimuth` or `elevation` turns the camera away from the cut. GLMakie, which has a
depth buffer, has neither limit.

Like its counterpart for contours, `plot_flux_surfaces!` draws into an existing figure:

```@example plotting
fig = Figure(size = (1000, 400))

plot_flux_surfaces!(fig[1,1], equ; labels = boundary_label(equ) / 4, title = "inner surface")
plot_flux_surfaces!(fig[1,2], equ; title = "boundary")
save("flux_surfaces_two.png", fig) # hide
nothing # hide
```

![An inner flux surface and the plasma boundary](flux_surfaces_two.png)


## Plotting by Hand

The routines above cover the flux surfaces and the vector potential, which is what one usually
wants to look at. For everything else, evaluate the field yourself and plot the result — the
generated functions return plain numbers and the grids are plain arrays, so there is nothing
special about it:

```@example plotting
field = FieldFunctions(AxisymmetricTokamakCylindricalEquilibrium())
nothing # hide
```

```@example plotting
Rgrid = LinRange(0.5, 1.5, 100)
Zgrid = LinRange(-0.5, 0.5, 120)

Bfield = [B(field, 0.0, Rgrid[i], Zgrid[j], 0.0)
          for i in eachindex(Rgrid), j in eachindex(Zgrid)]

fig = Figure(size = (500, 400))
ax = Axis(fig[1,1]; xlabel = L"R", ylabel = L"Z", title = L"|B| (R,Z)", aspect = DataAspect())
cf = contourf!(ax, Rgrid, Zgrid, Bfield; levels = 20)
Colorbar(fig[1,2], cf)

fig
```

The index order matters: `Bfield[i,j]` has to hold the value at `(Rgrid[i], Zgrid[j])`, which is
what the comprehension above produces and what Makie expects.


## Reference

```@docs
plot_equilibrium
plot_equilibrium!
plot_flux_surfaces
plot_flux_surfaces!
```
