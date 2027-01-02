
# fatou-ignore invalid-docstring-code
@doc raw"""
Plot an analytic equilibrium, typically as a contour plot of its vector potential.

```julia
plot_equilibrium(equ; size = ..., figure = NamedTuple(), kwargs...)
```

Creates a new `Makie.Figure`, draws `equ` into it and returns the figure.

Plotting is provided by a package extension, so `Makie` (or one of its backends,
e.g. `CairoMakie` or `GLMakie`) needs to be loaded for these methods to exist:

```julia
using CairoMakie
using ElectromagneticFields

plot_equilibrium(SolovevEquilibriumITER())
```

Which quantity is shown depends on the equilibrium. For the tokamak and Solov'ev
equilibria it is the poloidal flux function ``\psi``, whose contours are the flux
surfaces; that is the third covariant component `A₃` of the vector potential —
``A_\phi`` in the toroidal charts, ``R \, A_y`` in the cartesian tokamak. For the
remaining fields defined in cartesian coordinates it is a panel per vector potential
component, and for the ABC field the absolute value of the magnetic field in three
mid-planes. For [`ConstantTransformEquilibrium`](@ref),
[`ShearedTransformEquilibrium`](@ref), [`CubicVacuumEquilibrium`](@ref) and
[`FieldPeriodEquilibrium`](@ref) it is the picture of [`plot_flux_surfaces`](@ref).

The figure `size` defaults to one chosen per equilibrium, and everything in `figure`
is passed on to `Makie.Figure`. Both can carry a size; the precedence is the
per-equilibrium default first, then `figure`, then an explicit `size`. All remaining
keyword arguments are forwarded to [`plot_equilibrium!`](@ref).

See also [`plot_equilibrium!`](@ref).
"""
function plot_equilibrium end

@doc raw"""
Plot an analytic equilibrium into an existing figure.

```julia
plot_equilibrium!(position, equ; kwargs...)
```

Draws `equ` at `position`, which is any `Makie` grid position such as `fig[1,2]`, and
returns the `Axis` it created, or the vector of axes for the equilibria that draw more
than one panel. [`ConstantTransformEquilibrium`](@ref),
[`ShearedTransformEquilibrium`](@ref), [`CubicVacuumEquilibrium`](@ref) and
[`FieldPeriodEquilibrium`](@ref) return the `Axis3` of [`plot_flux_surfaces!`](@ref) and
take its keyword arguments in place of those below. This is what to use for composing
several equilibria into a single figure:

```julia
using CairoMakie
using ElectromagneticFields

fig = Figure(size = (1200, 400))
plot_equilibrium!(fig[1,1], SolovevEquilibriumITER())
plot_equilibrium!(fig[1,2], SolovevEquilibriumNSTX(); xlims = (0.05, 2.3), ylims = (-2.25, +2.25))
fig
```

Like [`plot_equilibrium`](@ref), this requires `Makie` to be loaded.

# Keyword Arguments

Common to every method that draws contours:

  - `levels`: number of contour levels, or the levels themselves
  - `title`, `xlabel`, `ylabel`: axis labels, each panel providing its own default
  - `aspect`: axis aspect ratio, `DataAspect()` by default
  - `colorbar`: draw a colorbar next to each panel, `false` by default

Anything not recognised is forwarded to `Makie.contour!`, so e.g. `colormap` and
`linewidth` work as well.

The remaining keywords depend on the field. Most methods take the resolution of the
evaluation grid as `nx` and `ny` and the plot range as `xlims` and `ylims`. The
exceptions are

  - `ABCEquilibrium`, which is sampled on a cubic grid of `nx` points per direction
    covering ``[0, 2\pi]``, and takes `ni` for the index of the mid-plane, by default
    the grid point closest to ``\pi`` (exactly ``\pi`` for odd `nx`);
  - `SolovevEquilibrium`, which takes `boundary` to switch off the plasma boundary
    drawn in red on top of the flux surfaces, resolved with `nτ` points. It is the
    only equilibrium that draws one.

For the Solov'ev equilibria, an integer `levels` counts levels spaced uniformly in
``\psi`` and anchored to the flux on the magnetic axis, with one level on the plasma
boundary and a quarter of them inside it. Spreading them over the sampled range
instead would spend nearly all of them on the far field, where ``\psi`` grows without
bound. Passing the levels themselves bypasses this, as everywhere else.

Not every equilibrium has a plotting method: the three Penning traps have none, and
report so in an `ArgumentError`. See the Plotting page of the documentation for how
to sample and plot such a field directly.
"""
function plot_equilibrium! end

"""
    plot_flux_surfaces(equ; size = (800, 600), figure = NamedTuple(), kwargs...)

Create a new `Makie.Figure`, draw flux surfaces of `equ` in three dimensions into it, with the
magnitude ``|B|`` of the magnetic field as colour, and return the figure.

`size` and `figure` work as in [`plot_equilibrium`](@ref). All remaining keyword arguments are
forwarded to [`plot_flux_surfaces!`](@ref), which lists them and the equilibria that have this
picture. `Makie` needs to be loaded for this method to exist.
"""
function plot_flux_surfaces end

"""
    plot_flux_surfaces!(position, equ; kwargs...)

Draw flux surfaces of `equ` in three dimensions at `position`, which is any `Makie` grid position
such as `fig[1,2]`, with the magnitude ``|B|`` of the magnetic field as colour. Returns the `Axis3`
it created. `Makie` needs to be loaded for this method to exist.

The picture exists for each equilibrium with methods of [`flux_surface`](@ref),
[`flux_label`](@ref), [`magnetic_axis`](@ref) and [`boundary_label`](@ref), from which a
[`FieldFunctions`](@ref) can be built: [`ConstantTransformEquilibrium`](@ref),
[`ShearedTransformEquilibrium`](@ref), [`CubicVacuumEquilibrium`](@ref),
[`FieldPeriodEquilibrium`](@ref) and [`SolovevEquilibrium`](@ref). Any other equilibrium throws an
`ArgumentError`.

The boundary ``ψ = 0`` of [`SolovevEquilibriumFRC`](@ref) is open at the axis of symmetry ``x = 0``, so
the default `labels` throw the `ArgumentError` of [`flux_surface`](@ref) for it. Its surfaces are
closed for labels below about ``-2.376 \\cdot 10^{-4}``, and
`labels = flux_label(magnetic_axis(0, equ), equ) / 100` draws a closed one.

# Keyword Arguments

  - `labels = (boundary_label(equ),)`: the flux labels of the surfaces. An open surface is drawn
    without an error where no angle of a coarse grid, which `nθ` sets, lies in its gap
  - `cut = (0, π/2)`: the range of the toroidal angle `ζ` of [`flux_surface`](@ref) that is removed
    from each surface, or `nothing`. The two cross-sections at its ends are drawn, from the magnetic
    axis to the outermost surface
  - `nθ = 65`, `nζ = 129`: number of points of each surface in the two angles
  - `lines = 0`: number of field lines on the outermost surface. They start on the cross-section at
    the end of the cut, and a cut does not shorten them
  - `linelength`: length of each field line in cartesian space, by default the circumference of the
    circle about the ``z`` axis through its first point
  - `nsteps = 2000`: number of Runge-Kutta steps along each field line
  - `colormap = :viridis`
  - `colorbar = true`: draw a colorbar next to the picture

Anything else is forwarded to `Makie.Axis3`. By default the three axes have one scale, the
only tick label of the ``z`` axis is 0, and the camera looks at the middle of the cut.
CairoMakie draws one object over the other in the order of their creation. So another `azimuth` or
`elevation` can show a cross-section through the surface in front of it, and a field line is visible
also where a surface hides it. GLMakie has neither limit.
"""
function plot_flux_surfaces! end
