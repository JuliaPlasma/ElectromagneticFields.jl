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

### Toroidal Field and Pressure

**The field is an MHD equilibrium for every ``\alpha``.** An axisymmetric field whose toroidal part
depends on the flux surface alone is
```math
\mathbf{B} = F(\psi) \, \nabla \phi + \nabla \psi \times \nabla \phi ,
```
where ``F`` is the covariant toroidal component. Its current has a toroidal part from ``\psi`` and a
poloidal part ``F'(\psi) \, \nabla \psi \times \nabla \phi`` from ``F``. With the major radius
``R = R_0 x`` the magnetic force is
```math
(\nabla \times \mathbf{B}) \times \mathbf{B}
= - \frac{1}{R^2} \left( \Delta^{*} \psi + F F' \right) \nabla \psi ,
\qquad
\Delta^{*} = R^2 \, \nabla \cdot \left( \frac{1}{R^2} \nabla \right) .
```
It balances a pressure ``p (\psi)``, in units with ``\mu_0 = 1``, if the Grad-Shafranov equation holds,
```math
\Delta^{*} \psi = - R^2 \, p'(\psi) - F F' (\psi) .
```
The flux function of this page satisfies
```math
x \, \frac{\partial}{\partial x} \left( \frac{1}{x} \frac{\partial \psi}{\partial x} \right)
+ \frac{\partial^2 \psi}{\partial y^2} = (1 - \alpha) \, x^2 + \alpha ,
```
whose left-hand side is ``R_0^2 \, \Delta^{*} \psi``. The two right-hand sides agree at every ``x`` on a
flux surface if the terms with ``x^2`` agree, and the terms without ``x``:
```math
p' = - \frac{1 - \alpha}{R_0^4} ,
\qquad
F F' = - \frac{\alpha}{R_0^2} .
```
Both are constants, so the integration is immediate. The pressure vanishes on the boundary ``\psi = 0``,
and ``B_0`` is the value of ``F`` there:
```math
p = - \frac{1 - \alpha}{R_0^4} \, \psi ,
\qquad
F^2 = B_0^2 - \frac{2 \alpha}{R_0^2} \, \psi .
```
``F`` has the sign of ``B_0``. For ``B_0 = 0`` it has the sign of the stored zero, so it is positive for
`0.0` and negative for `-0.0`.

``\psi`` is negative inside the plasma. So for ``\alpha > 0`` the toroidal field is larger there than
the vacuum field of the same ``B_0``, and for ``\alpha < 0`` it is smaller. For ``\alpha = 0`` it is the
vacuum field, and the pressure balances the poloidal field alone. For ``\alpha = 1`` the pressure is zero
everywhere, and the field is force-free. `SolovevEquilibriumNSTX` is of this kind, and
`SolovevEquilibriumFRC` and `SolovevDoubleXpointEquilibriumNSTX` have ``\alpha = 0``. The pressure and
the toroidal field on the axis of the three smooth configurations are:

```@example solovev
map((SolovevEquilibriumITER(), SolovevEquilibriumNSTX(), SolovevEquilibriumFRC())) do equ
    axis = magnetic_axis(0, equ)
    (α = equ.α, p = pressure(axis, equ), F = B♭(FieldFunctions(equ), 0, axis)[3], B₀ = equ.B₀)
end
```

**Force balance, checked.** With the covariant components of ``\mathbf{B}`` and their derivatives the
force follows without the metric. The difference to the pressure gradient is of the order of the
rounding:

```@example solovev
using LinearAlgebra

equ = SolovevEquilibriumITER()
field = FieldFunctions(equ)
ξ = [1.1, 0.2, 0.3]

D = DB♭(field, 0, ξ)
curl = [D[3,2] - D[2,3], D[1,3] - D[3,1], D[2,1] - D[1,2]]
force = cross(curl, B♯(field, 0, ξ))
∇p = -(1 - equ.α) / equ.R₀^4 * DA♭(field, 0, ξ)[3, :] # ψ is the third component of A

norm(force - ∇p) / (norm(curl) * norm(B♯(field, 0, ξ)))
```

**Where ``F^2 < 0``.** The formula has no real value where
```math
\alpha \, \psi > \tfrac{1}{2} \, B_0^2 R_0^2 .
```
The toroidal field is `NaN` there, and so is every quantity that contains it. For ``\alpha > 0`` this
region lies outside the plasma, where ``\psi`` is large enough. For ``\alpha < 0`` it lies inside, about
the magnetic axis, if ``B_0`` is too small for the chosen ``\alpha``. The constructors do not check this.
None of the named configurations has such a region inside the plasma. `SolovevEquilibriumNSTX` has one
outside:

```@example solovev
B♭(FieldFunctions(SolovevEquilibriumNSTX()), 0, [1.9, 0.3, 0.0])
```

For ``B_0 = 0`` and ``\alpha \neq 0``, ``F`` is zero on the boundary and its derivative is infinite
there.


### Vector Potential

The chart is left-handed, so the covariant toroidal field is
```math
F = \frac{x}{R_0} \left( \frac{\partial A_1}{\partial y} - \frac{\partial A_2}{\partial x} \right) .
```
The component ``A_2 = - \tfrac{1}{2} B_0 R_0 \ln x`` gives one half of the field ``B_0``. Then ``A_1`` has
to satisfy
```math
\frac{\partial A_1}{\partial y} = \frac{B_0 R_0}{2 x} + \frac{R_0}{x} \left( F(\psi) - B_0 \right) ,
```
and with ``A_1 = 0`` on the midplane
```math
A_1 (x, y) = \frac{B_0 R_0}{2} \, \frac{y}{x}
+ \frac{R_0}{x} \int_0^y \left( F (\psi (x, s)) - B_0 \right) ds .
```

**``A_1`` is an integral** because ``F`` is the root of a function of ``y`` that contains powers of ``y``
up to the sixth, and such a root has no antiderivative in elementary functions in general. For
``\alpha = 0`` the integrand is zero. The path goes from the midplane to the point along ``y``. Another
path, or another split of the field between ``A_1`` and ``A_2``, changes ``\mathbf{A}`` by a gradient. The
formula needs ``F`` on the whole path, so ``A_1`` has no value where the path crosses a region with
``F^2 < 0``, also if the magnetic field at the point itself has one. The code does not detect every such
point: it evaluates ``F`` at the nodes of the quadrature below, and returns `NaN` only if one of them
lies in the region. If the region is between two nodes, or between the last node and the point, the
result is a finite number without a meaning.

**Quadrature.** A Gauss-Legendre rule with 32 nodes ``t_i`` and weights ``w_i`` on ``[0, 1]`` gives
```math
\int_0^y f (x, s) \, ds \approx y \sum_{i=1}^{32} w_i \, f (x, t_i \, y) .
```
Its error falls geometrically with the number of nodes as long as ``F^2`` has no zero near the path. On
the boundary of `SolovevEquilibriumNSTX`, the named configuration with the largest error, 12 nodes leave
an error of about ``10^{-8}`` and 20 nodes one of about ``10^{-12}``. With 32 nodes only the rounding is
left. The nodes have double precision, so this is also the accuracy for parameters in `BigFloat`.

**What the quadrature affects.** The rules for the derivatives are
```math
\frac{\partial^k}{\partial x^k} \int_0^y f \, ds = \int_0^y \frac{\partial^k f}{\partial x^k} \, ds ,
\qquad
\frac{\partial}{\partial y} \int_0^y \frac{\partial^k f}{\partial x^k} \, ds
= \frac{\partial^k f}{\partial x^k} (x, y) .
```
The first one uses the same nodes, and the second one no quadrature. So these quantities of the generated
code contain the quadrature, and no others do:

- ``A_1`` in `A♭` and `A♯`,
- ``\partial_x A_1`` in `DA♭`,
- ``\partial_x^2 A_1`` in `DDA♭`.

The magnetic field contains ``A_1`` only through ``\partial_y A_1``. So ``\mathbf{B}``, its unit vectors
and all their derivatives have the accuracy of the number type, in `BigFloat` too. The quadrature
evaluates ``\psi`` 32 times, so for ``\alpha \neq 0`` the potential takes some microseconds where the
magnetic field takes some tens of nanoseconds.

A [`MappedEquilibrium`](@ref) that takes its potential from one of these equilibria has no generated
code. ForwardDiff differentiates the quadrature there, so for ``\alpha \neq 0`` the magnetic field
contains its error and takes some microseconds too.

**A subtype of `AbstractSolovevEquilibrium`** inherits ``A_1``. The integrand contains the flux function
of this page with the parameters `α` and `c` of the subtype, where `c` holds 7 or 12 coefficients. A
subtype with another ``A_3`` needs a method of `A₁` of its own. Without one, its field is not in force
balance, and no error tells so.

| statement | status |
|:--|:--|
| ``F (\psi)``, ``p (\psi)``, ``A_1`` and the rules for its derivatives | derived above |
| force balance of all named configurations | measured in the test suite, to ``10^{-12}`` of the terms |
| accuracy of ``A_1`` with 32 nodes | measured in the test suite for the named configurations, against a finer rule |
| ``F^2 > 0`` in the plasma | assumed; the code does not check it |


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
``\sqrt{\varepsilon}``. The search stops when the length of the interval is about
``\sqrt{\varepsilon}``, which is of the order of ``10^{-8}`` in double precision. The error of the
label of the axis is of the order of the square of that, ``\varepsilon``.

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
