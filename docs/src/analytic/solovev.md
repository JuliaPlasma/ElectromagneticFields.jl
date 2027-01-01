# Solov'ev Equilibrium

The Solov'ev equilibria are exact solutions of the Grad-Shafranov equation, parametrised by the
inverse aspect ratio ``\epsilon``, the elongation ``\kappa`` and the triangularity ``\delta`` of
the plasma boundary. Between them these three shape parameters cover configurations as different
as a conventional tokamak, a spherical torus and a field reversed configuration.

The coordinates are ``(R/R_0, Z/R_0, \phi)``, i.e. normalised to the major radius.


## Up/Down Symmetric Equilibrium

```@docs
SolovevEquilibrium
```

### Constructing the Field

The parameters can be given explicitly,

```@example solovev
using CairoMakie
using ElectromagneticFields

equ = SolovevEquilibrium(6.2, 5.3, 0.32, 1.7, 0.33, -0.155)
```

or one of the named configurations can be used. `SolovevEquilibriumITER`,
`SolovevEquilibriumNSTX` and `SolovevEquilibriumFRC` are provided:

```@example solovev
equ = SolovevEquilibriumITER()
```

### Plotting

The contours are the flux surfaces, and the plasma boundary is drawn on top in red:

```@example solovev
plot_equilibrium(equ)
```

The three named configurations side by side. Note how much of the aspect ratio, elongation and
triangularity is visible directly in the shape of the boundary:

```@example solovev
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


## Equilibrium with X-Point

```@docs
SolovevXpointEquilibrium
```

### Constructing the Field

The `Xpoint` configurations place an X-point below the plasma, turning the outermost closed flux
surface into a separatrix:

```@example solovev
equ_xpoint = SolovevXpointEquilibriumITER()
```

[`SolovevDoubleXpointEquilibriumNSTX`](@ref) gives a configuration with X-points above *and*
below the plasma.

### Plotting

```@example solovev
fig = Figure(size = (900, 400))

plot_equilibrium!(fig[1,1], SolovevXpointEquilibriumITER();
    title = "ITER", xlims = (0.6, 1.4))
plot_equilibrium!(fig[1,2], SolovevXpointEquilibriumNSTX();
    title = "NSTX", xlims = (0.05, 2.3), ylims = (-2.25, +2.25))
plot_equilibrium!(fig[1,3], SolovevDoubleXpointEquilibriumNSTX();
    title = "NSTX (double X-point)", xlims = (0.05, 2.3), ylims = (-2.25, +2.25))

fig
```

The X-point shows up as the saddle where the innermost open surface pinches off — for the double
X-point configuration there is one at the top and one at the bottom.


## Flux Functions and Force Balance

The flux function ``\psi`` is the flux label of all Solov'ev equilibria on this page, and it is zero on
the plasma boundary. The smooth equilibrium also has [`magnetic_axis`](@ref) and
[`flux_surface`](@ref), so its surfaces can be drawn in three dimensions:

```@example solovev
CairoMakie.activate!(type = "png") # hide
equ = SolovevEquilibriumITER()
fig = plot_flux_surfaces(equ; labels = (flux_label(magnetic_axis(0, equ), equ) / 4, 0.0))
CairoMakie.activate!(type = "svg") # hide
fig # hide
```

**The field is in force balance with a pressure for ``\alpha = 0`` only.** The covariant toroidal
component of ``\mathbf{B}`` is the constant ``F_0 = B_0`` here, so the field is the sum of the vacuum
toroidal field ``F_0 \nabla \phi`` and the poloidal field ``\nabla \psi \times \nabla \phi``. Only the
toroidal current is left, and with the major radius ``R = R_0 x``
```math
(\nabla \times \mathbf{B}) \times \mathbf{B} = - \frac{\Delta^{*} \psi}{R^2} \, \nabla \psi ,
\qquad
\Delta^{*} = R^2 \, \nabla \cdot \left( \frac{1}{R^2} \nabla \right) .
```
The flux function satisfies the Grad-Shafranov equation in the form
```math
x \, \frac{\partial}{\partial x} \left( \frac{1}{x} \frac{\partial \psi}{\partial x} \right)
+ \frac{\partial^2 \psi}{\partial y^2} = (1 - \alpha) \, x^2 + \alpha ,
```
whose left-hand side is ``R_0^2 \, \Delta^{*} \psi``. Hence
```math
(\nabla \times \mathbf{B}) \times \mathbf{B}
= - \frac{1}{R_0^4} \left( (1 - \alpha) + \frac{\alpha}{x^2} \right) \nabla \psi .
```
The right-hand side is the gradient of a pressure if the factor is a function of ``\psi``. For
``\alpha = 0`` it is a constant, and the pressure that vanishes on the boundary is
``p = - \psi / R_0^4``, in units with ``\mu_0 = 1``. For ``\alpha \neq 0`` the factor varies with
``x`` on a flux surface, and no pressure balances this field. The term with ``\alpha`` belongs to a
toroidal field that varies from surface to surface, ``F^2 = F_0^2 - 2 \alpha \psi / R_0^2``, which the
vector potential above does not contain.

So [`pressure`](@ref) throws an `ArgumentError` for ``\alpha \neq 0``. Of the named configurations
`SolovevEquilibriumFRC` and `SolovevDoubleXpointEquilibriumNSTX` have ``\alpha = 0``:

```@example solovev
equ = SolovevEquilibriumFRC()

pressure(magnetic_axis(0, equ), equ)
```


## Evaluating the Field

```@example solovev
field = FieldFunctions(SolovevEquilibriumITER())
nothing # hide
```

The coordinates are normalised to ``R_0``, so a physical grid has to be divided by it before the
generated functions are called:

```@example solovev
R₀ = parameters(field).R₀

nr, nz = 100, 120

Rgrid = LinRange(3.0, 9.0, nr)
Zgrid = LinRange(-5.0, +5.0, nz)

sample(f) = [f(0.0, Rgrid[i] / R₀, Zgrid[j] / R₀, 0.0)
             for i in eachindex(Rgrid), j in eachindex(Zgrid)]

Bfield = sample((t, ξ...) -> B(field, t, ξ...))
A_R = sample((t, ξ...) -> A♭(field, t, ξ...)[1])
A_Z = sample((t, ξ...) -> A♭(field, t, ξ...)[2])
A_ϕ = sample((t, ξ...) -> A♭(field, t, ξ...)[3])

extrema(Bfield)
```

The plasma boundary is the flux surface parametrised by the shape parameters, which the field
carries as data:

```@example solovev
ϵ, κ, δ = parameters(field).ϵ, parameters(field).κ, parameters(field).δ

τ = LinRange(0, 2π, 200)

boundary_R = R₀ .* (1 .+ ϵ .* cos.(τ .+ asin(δ) .* sin.(τ)))
boundary_Z = R₀ .* ϵ .* κ .* sin.(τ)

nothing # hide
```

Putting the two together, the field strength and the three components of the vector potential
with the boundary drawn on top. The toroidal field dominates by far, so the contours of ``|B|``
are almost the lines of constant ``R``, and it is ``A_\phi`` that carries the flux surfaces:

```@example solovev
fig = Figure(size = (800, 900))

panels = ((Bfield, L"|B| (R,Z)"), (A_ϕ, L"A_\phi (R,Z)"),
          (A_R, L"A_R (R,Z)"), (A_Z, L"A_Z (R,Z)"))

for (n, (vals, title)) in enumerate(panels)
    ax = Axis(fig[cld(n,2), mod1(n,2)];
        xlabel = L"R", ylabel = L"Z", title = title, aspect = DataAspect())
    contour!(ax, Rgrid, Zgrid, vals; levels = 25)
    lines!(ax, boundary_R, boundary_Z; color = :red, linewidth = 3)
end

fig
```
