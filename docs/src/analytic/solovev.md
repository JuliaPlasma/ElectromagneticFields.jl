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
equ = SolovevEquilibriumITER()
fig = plot_flux_surfaces(equ)
save("solovev_surface.png", fig) # hide
nothing # hide
```

![Plasma boundary of the ITER equilibrium in three dimensions](solovev_surface.png)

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


## Magnetic Axis and Flux Surfaces

The flux function is known in closed form, and its level sets are not. So [`magnetic_axis`](@ref) and
[`flux_surface`](@ref) find their points numerically.

**Magnetic axis.** ``\psi`` is even in ``y``, so ``\partial_y \psi = 0`` on the midplane ``y = 0``, and
a minimum of ``\psi (x, 0)`` there is a stationary point of ``\psi``. A golden-section search finds it
in ``[1 - \epsilon, 1 + \epsilon]``. Each step evaluates ``\psi`` at two inner points and keeps the
part of the interval with the smaller value, which is ``(\sqrt{5} - 1) / 2 \approx 0.618`` of its
length. Next to the minimum ``x_0``
```math
\psi (x, 0) = \psi (x_0, 0) + \tfrac{1}{2} \, \partial_x^2 \psi (x_0, 0) \, (x - x_0)^2 + \dots ,
```
so values of ``\psi`` with the relative rounding ``\varepsilon`` determine ``x_0`` only to the order of
``\sqrt{\varepsilon}``. The search stops when the length of the interval is
about ``\sqrt{\varepsilon}``, which is of the order of ``10^{-8}`` in double precision. The error of the label of the
axis is the square of that, of the order of ``\varepsilon``.

**Flux surface.** The point with the angle ``\theta`` is the first one on the ray
```math
x (r) = x_0 + r \cos \theta , \qquad y (r) = - r \sin \theta , \qquad r \ge 0 ,
```
where ``\psi`` reaches the label. Steps of ``\epsilon / 100`` in ``r`` go outwards until ``\psi`` is not
below the label any more. Then bisection halves the last step as often as the number type has digits,
53 times in double precision. The error of ``r`` after ``n`` halvings is at most
``2^{-n-1} \epsilon / 100``, so rounding decides the accuracy. The test suite finds the label to
``10^{-12}`` on the surfaces of the three named configurations.

**Assumptions.** ``\psi (x, 0)`` has one minimum between the two equatorial points, and ``\psi`` does
not cross the label twice within one step. The code does not check either of them.

**Open surfaces.** ``\psi`` contains ``\ln x`` and is defined for ``x > 0`` only. A surface that
reaches the axis of symmetry ``x = 0`` is open there, and a ray can reach ``x = 0`` before the label.
The search cannot tell that from a crossing while it runs: it takes a point without a value for one
beyond the surface, and bisection then ends at ``x = 0``. So the function looks at the label of the
point after the bisection, and throws an `ArgumentError` where it has no value. It throws the same
error for a ray that has not reached the label at ``r = 4 \epsilon \max (1, \kappa)``, which is more
than the diagonal of the plasma.

The boundary ``\psi = 0`` of `SolovevEquilibriumFRC` is such an open surface. At ``x = 0`` itself
`flux_label` returns `NaN`, because the formula contains ``0 \cdot \ln 0`` there. Its limit on the axis
of symmetry is
```math
\lim_{x \to 0^+} \psi (x, y) = c_1 + c_3 \, y^2 + 2 \, c_5 \, y^4 + 8 \, c_7 \, y^6 ,
```
and for this configuration the smallest value of the limit is about ``-2.376 \cdot 10^{-4}``, at
``|y| \approx 7.13``. The surfaces with a smaller label do not reach ``x = 0`` and are closed. The label
of the axis is ``-0.482``, so a hundredth of it gives a closed surface next to the boundary. The plasma
is ten times as high as wide, and its tips need more angles than the default of `nθ`:

```@example solovev
equ = SolovevEquilibriumFRC()
fig = plot_flux_surfaces(equ; labels = flux_label(magnetic_axis(0, equ), equ) / 100, nθ = 257)
save("solovev_frc.png", fig) # hide
nothing # hide
```

![Closed flux surface of the field reversed configuration](solovev_frc.png)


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
