# Exact Equilibria with N Field Periods

The fields on this page are exact solutions of the equations of a static MHD equilibrium,
```math
(\nabla \times \mathbf{B}) \times \mathbf{B} = \nabla p , \qquad \nabla \cdot \mathbf{B} = 0 ,
```
with pressure, nested toroidal flux surfaces and any number ``N`` of field periods. A field period is the
part of the torus that repeats ``N`` times around the ``z`` axis. The units have ``\mu_0 = 1``. Some of
the tori are knotted. The fields are elementary functions of the coordinates of their field lines, so they
serve as reference solutions for an equilibrium code and as three-dimensional test fields for particle and
field line integrators.

They are due to O. Issan, L. José, M. Landreman, J. Citrin and B. Tracey, *Non-axisymmetric MHD equilibria
with an arbitrary number of field periods*, [arXiv:2611.07672](https://arxiv.org/abs/2611.07672). The
length scale ``\rho_0`` of the paper is 1 here. The vacuum field outside the plasma, which the paper also
constructs, is not in this package.

The coordinates are ``(\rho, \zeta, \eta)``. ``\rho`` and ``\eta`` are constant on a field line, and
``\zeta`` is the time along it. The map to cartesian coordinates is a closed formula, and its inverse is
found numerically. The equilibrium therefore is a [`MappedEquilibrium`](@ref), which
[Charts Given by Their Map](@ref) describes.

```@docs
FieldPeriodEquilibrium
```


## First Example

```@example periods
using CairoMakie
using ElectromagneticFields
using LinearAlgebra

equ = FieldPeriodEquilibrium(3, -2, 0.97, 0.05)
```

This is an equilibrium of family 3 with three field periods. The plot shows the boundary with
``|\mathbf{B}|`` as colour:

```@example periods
fig = plot_equilibrium(equ; cut = nothing)
save("field_periods_family.png", fig) # hide
nothing # hide
```

![Boundary of an equilibrium with three field periods](field_periods_family.png)

[`flux_surface`](@ref) gives a point in the plasma, and a built field evaluates everything there. The
field has the contravariant components ``(0, 1, 0)``, up to rounding:

```@example periods
field = FieldFunctions(equ)
ξ = flux_surface(boundary_label(equ) / 2, 0.3, 0.7, equ)

B♯(field, 0.0, ξ)
```

The force balance is visible directly. The covariant components of the force come from the derivatives
`DB♭`, and the gradient of the pressure from central differences:

```@example periods
D = DB♭(field, 0.0, ξ)
force = (D - D') * B♯(field, 0.0, ξ)

h = 1e-5
unit(i) = [i == j ? 1.0 : 0.0 for j in 1:3]
∇p = [(pressure(ξ + h * unit(i), equ) - pressure(ξ - h * unit(i), equ)) / 2h for i in 1:3]

@assert isapprox(force, ∇p; rtol = 1e-6) # hide
force, ∇p
```

[`from_cartesian`](@ref) gives the chart coordinates of a cartesian point in the plasma:

```@example periods
x = to_cartesian(field, 0.0, ξ)
roundtrip = from_cartesian(field, 0.0, x) ≈ ξ
@assert roundtrip # hide
roundtrip
```

### A Knotted Torus

For ``1 < |m_2| < N`` the magnetic axis and the surfaces around it can be a knot. This one is the trefoil:

```@example periods
knot = FieldPeriodEquilibrium(3, 2, 0.5, 0.5)

fig = plot_equilibrium(knot; cut = nothing)
save("field_periods_trefoil.png", fig) # hide
nothing # hide
```

![Trefoil equilibrium](field_periods_trefoil.png)

CairoMakie draws the faces of a surface in the order of their distance and not pixel by pixel. The tube of
the trefoil is flat, so single faces of its far side can show through the near one. They are no gaps.


## Map, Field and Flux Functions

The three mode numbers are
```math
m_1 = m_2 - N , \qquad m_2 , \qquad m_3 = m_2 + N .
```
The amplitudes are functions of ``\rho``,
```math
C_1 = \frac{\operatorname{sign}(m_1) \, \rho^{m_1}}{m_1^2} , \qquad
C_3 = \frac{\rho^{- m_3}}{m_3^2} , \qquad
C_5 = \frac{2 \rho^{-N}}{N \sqrt{|m_1| \, m_3}} , \qquad
C_4 = \frac{N^2 C_5}{D_+} ,
```
```math
C_2 = C_2 (\rho_a) \left( \frac{\rho_a}{\rho} \right)^N \frac{D_- (\rho_a)}{D_- (\rho)} , \qquad
D_\pm = m_1 (m_1 + m_2) \, C_1 \pm m_3 (m_3 + m_2) \, C_3 .
```
The map and the field are
```math
x + i y = C_1 e^{i m_1 \zeta} + (C_2 + i \eta C_4) \, e^{i m_2 \zeta} - C_3 e^{i m_3 \zeta} , \qquad
z = \eta + C_5 \sin N \zeta , \qquad
\mathbf{B} = \partial_\zeta \mathbf{x} .
```
Every term of the map has the period ``2 \pi`` in ``\zeta``, so every field line closes. Because
``m_1``, ``m_2`` and ``m_3`` differ by multiples of ``N``, a shift of ``\zeta`` by ``2 \pi / N`` turns the
field about the ``z`` axis by the angle ``2 \pi m_2 / N``. This is the symmetry with ``N`` field periods.

| quantity | value |
|:--|:--|
| ``H (\rho, \eta)`` | ``(m_1 C_1 + m_3 C_3)^2 + m_2^2 \, (C_2^2 + \eta^2 C_4^2)`` |
| flux label | ``\psi = \frac{1}{2} \big( H (\rho, \eta) - H (\rho_a, 0) \big)`` |
| magnetic axis | ``\psi = 0``, that is ``\rho = \rho_a`` and ``\eta = 0`` |
| boundary | ``\psi = \psi_b`` |
| pressure | ``p = 2 \, (\psi_b - \psi)`` |
| signed determinant of the chart | ``\mathcal{J} = c_0 (\rho) - c_2 (\rho) \, \eta^2`` |
| vector potential | ``A = \big( c_0 \eta - \frac{1}{3} c_2 \eta^3 , \, 0 , \, 0 \big)`` |
| rotational transform | an integer, the same one on every surface |

[`flux_surface`](@ref) takes the angles ``\theta`` of
```math
\operatorname{sign} (\rho - \rho_a) \sqrt{H (\rho, 0) - H (\rho_a, 0)} = \sqrt{2 \psi} \cos \theta , \qquad
m_2 \, \eta \, C_4 (\rho) = \sqrt{2 \psi} \sin \theta ,
```
and ``\zeta``. The code finds ``\rho`` from the first equation by bisection, so dual numbers give no
correct derivatives of this function.


## Parameters, Limits and Domain

| parameter | range | default |
|:--|:--|:--|
| `N` | ``N \ge 1`` | 3 |
| `m₂` | ``m_2 \ne 0``, ``m_2 \ne N``, ``m_2 \ge 1 - N``, no common divisor with ``N`` | ``N + 1`` |
| `ρₐ` | positive and finite | 1 |
| `ψ_b` | positive and finite | ``1/50`` |
| `s` | 1 or ``-1`` | 1 |

Any other value throws an `ArgumentError`, and so do parameters that give no equilibrium. These conditions
must hold:

* The radicand of
  ```math
  C_2 (\rho_a) = s \left[ \frac{(m_1 C_1 + m_3 C_3) (m_1^2 C_1 - m_3^2 C_3) \, D_-}{m_2^3 D_+}
  \right]^{1/2}_{\rho = \rho_a}
  ```
  is not negative.
* It is not zero for ``m_1 > 1``. There the magnetic axis crosses itself.
* ``H (\rho, 0)`` has a minimum at ``\rho_a``.
* Inside the boundary, the label rises from the axis outwards, and ``D_+``, ``D_-`` and ``\mathcal{J}``
  have no zero.

The last condition limits ``\psi_b``. The limit has no closed form. The constructor evaluates the
functions on a grid of values of ``\rho``, so a zero between two points of the grid that it leaves again
before the next point can escape it. [The Search for the Boundary](@ref) describes the grid.

The constructor also throws an `ArgumentError` that names the precision, where the number type does not
resolve the surfaces between the axis and the boundary. This happens for a very small ``\psi_b``, and next
to a zero of ``D_-``, where a number can have no neighbour inside the boundary. A wider number type or a
larger ``\psi_b`` can help.

**The constructor does not test whether the plasma intersects itself.** This is a global property of the
torus without a closed form. Where two parts of the torus overlap, two points of the chart belong to one
point in space, and [`from_cartesian`](@ref) gives one of them. Look at a picture before you use new
parameters, for a knot above all.

### The Three Families and the Knots

| | ``m_2`` | ``N`` | necessary condition on ``\rho_a`` | ``\iota`` | chart |
|:--|:--|:--|:--|:--|:--|
| family 1 | ``N + 1`` | ``\ge 1`` | ``\rho_a \ge 1`` | 0 | right-handed |
| family 2 | 1 | ``\ge 2`` | ``\rho_a < \rho_*`` | 0 | right-handed |
| | 1 | ``\ge 3`` | ``\rho_* < \rho_a`` and ``\rho_a^2 < \frac{(N + 2)(N - 1)}{(N + 1)(N - 2)}`` | ``s N`` | left-handed |
| family 3 | ``1 - N`` | ``\ge 2`` | ``(N - 2) \, \rho_a^{2N - 2} < \frac{3N - 2}{2N - 1}`` | ``s N`` for ``\lvert C_2 \rvert < C_3 - C_1`` at ``\rho_a``, else ``- s N (N - 2)`` | left-handed |
| knots | ``1 < \lvert m_2 \rvert < N`` | ``\ge 3`` | | | |

The border of the two parts of family 2 is
```math
\rho_*^4 = \frac{(N + 2) (N - 1)^2}{(N - 2) (N + 1)^2} ,
```
and there is none for ``N = 2``, where the whole family belongs to the first line.
[Limits of the Axis](@ref) derives these conditions, and the section on the rotational transform below
gives ``\iota``. For family 3 with ``N = 3``, ``\iota`` is ``- 3 s`` for ``\rho_a`` below about 0.637 and
``3 s`` above it. For family 1, every ``\rho_a \ge 1`` has an axis. For the others, the minimum of
``H (\rho, 0)`` can restrict ``\rho_a`` further, and the constructor tests it. Family 3 with ``N \ge 3``
has ``|m_2| > 1`` and is also in the range of the knots, which is no separate construction. The same
formulas give fields with other mode numbers, and with a smaller ``\rho_a`` for ``m_2 = N + 1``.

These are the parameters of the figures 1 to 3 and 7 of the paper. The sign ``s`` is a choice of this page.

| ``N`` | ``m_2`` | ``\rho_a`` | ``\psi_b`` | ``s`` | ``\iota`` | kind |
|:--|:--|:--|:--|:--|:--|:--|
| 1, 2, 3, 5 | ``N + 1`` | 1 | 0.02 | 1 | 0 | family 1 |
| 3 | 1 | 0.75 | 0.32 | 1 | 0 | family 2 |
| 3 | 1 | 1.12 | 0.005, 0.02 | 1 | 3 | family 2 |
| 5 | 1 | 1.04 | 0.005 | 1 | 5 | family 2 |
| 3 | ``-2`` | 0.97 | 0.05 | 1 | 3 | family 3 |
| 5 | ``-4`` | 0.88 | 0.05 | 1 | 5 | family 3 |
| 3 | 2 | 0.5 | 0.5 | 1 | 3 | trefoil |

### Outside the Boundary

The quantities of a built field are given by their formulas at every point where ``\rho``, ``D_+``,
``D_-`` and ``\mathcal{J}`` are not zero, also outside the boundary. Different coordinates can belong to
the same point in space there. The label can fall again behind a maximum: for the trefoil it is negative
for a large ``\rho``. Such a point is not in the plasma. [`flux_surface`](@ref) throws an `ArgumentError`
for a label outside ``[0, \psi_b]``, and [`from_cartesian`](@ref) for a point outside the boundary.

The label is half the difference of two values of ``H``, and has the rounding error of ``H``. For the knot
with ``N = 5``, ``m_2 = 2`` and ``\rho_a = 1/2``, ``H`` is about 1900 on the axis and ``\psi_b = 1/2``. So
[`from_cartesian`](@ref) accepts a label above ``\psi_b`` by a multiple of this error.

**In `Float32`, [`from_cartesian`](@ref) can accept a point that is 1 % outside the boundary.** The
rounding error of a cartesian point, seen in the chart, grows with the norm of ``DF^{-1}``. Next to a
boundary where the chart is nearly singular, this error can exceed 1 % of the distance from the axis. The
coordinates that come back are then outside the region by no more than the bound of the test suite for the
error of the inverse map, 1000 `eps` times
``1 + \lVert DF^{-1} \rVert \, (1 + \lVert \mathbf{x} \rVert)``. In `Float64`, the test suite finds every
point refused that is 1 % outside the boundary of an example.

**[`from_cartesian`](@ref) can refuse a point inside the boundary.** It searches from the points of a grid,
and for some parameters no point of the grid leads to the solution. For ``N = 1``, ``m_2 = 4``,
``\rho_a = 1/2`` and ``\psi_b = 1/2000`` it refuses about 10 % of the points inside the boundary. For the
examples of the test suite, it finds every point that the suite maps to space and back.


## The Rotational Transform and its Sign

Every field line closes after one turn of ``\zeta``, and so does the axis. The axis need not run once
around the ``z`` axis, and a knotted one cannot be deformed into a circle. So the definition of ``\iota``
with a toroidal and a poloidal angle does not apply, and [`rotational_transform`](@ref) gives the **linking
number** of a field line with the magnetic axis. Both curves have the direction of ``\mathbf{B}``.

**The sign is opposite to the one in the paper.** For the families 2 and 3 with ``\iota \ne 0`` the paper
gives ``- s N``. The linking number for its figures is ``+ s N``.

The code uses a closed form, ``\iota = s N k``. With the amplitudes, ``D_-`` and
``\mathcal{J} = c_0`` on the axis, and with ``[\,\cdot\,]`` equal to 1 for a true statement and to 0 for a
false one,

| case | ``k`` |
|:--|:--|
| ``\lvert C_2 \rvert > \lvert C_1 - C_3 \rvert`` | ``\operatorname{sign} (C_1 - C_3) \operatorname{sign} (D_-) \operatorname{sign} (m_2) \, \big( \lvert m_2 \rvert - [m_2 \mathcal{J} > 0] \big)`` |
| else, ``C_1 > C_3`` and ``D_- > 0`` | ``1 - m_1`` |
| else, ``C_1 > C_3`` and ``D_- < 0`` | ``- m_1`` |
| else, ``m_2 > 0`` | ``- \lvert m_1 \rvert`` |
| else | ``m_3`` |

**This closed form is not proved, and it is not in the paper.** It was found and checked by a numerical
scan: the writhe of the axis plus the twist of a field line next to it, for ``N \le 5``,
``-6 \le m_2 \le 7``, 47 positions of the axis in ``[0.45, 1.6]`` and both signs ``s``. It agrees in each
case in which two numbers of points give the same integer. `scripts/scan_field_period_linking_number.jl`
repeats the scan.

The linking number can change only where the axis crosses itself. At ``|C_2| = |C_1 - C_3|`` the axis
meets the ``z`` axis, because ``x + i y = e^{i m_2 \zeta} (C_1 + C_2 - C_3)`` at ``\zeta = 0`` and
``x + i y = e^{i m_2 \zeta} (C_2 - C_1 + C_3)`` at ``\zeta = \pi / N``. By the symmetry it does so ``N``
times in the same point.

The Gauss integral measures ``\iota`` independently. With two closed curves ``\mathbf{x}(t)`` and
``\mathbf{y}(t')`` of period ``2 \pi``,
```math
\iota = \frac{1}{4 \pi} \int_0^{2\pi} \int_0^{2\pi}
\frac{(\mathbf{x} - \mathbf{y}) \cdot (\mathbf{x}' \times \mathbf{y}')}{|\mathbf{x} - \mathbf{y}|^3} \,
dt \, dt' .
```

```@example periods
n = 1200
nodes = [2π * i / n for i in 1:n]

ρη(ψ) = flux_surface(ψ, 0.3, 0.0, equ)[[1, 3]]
points(ρ, η) = [to_cartesian(field, 0.0, [ρ, ζ, η]) for ζ in nodes]
tangents(ρ, η) = [B♮(field, 0.0, [ρ, ζ, η]) for ζ in nodes]

line, dline = points(ρη(boundary_label(equ))...), tangents(ρη(boundary_label(equ))...)
axis, daxis = points(ρη(0.0)...), tangents(ρη(0.0)...)

gauss(r, dx, dy) = dot(r, cross(dx, dy)) / norm(r)^3
ι = sum(gauss(line[i] - axis[j], dline[i], daxis[j]) for i in 1:n, j in 1:n) * π / n^2

@assert isapprox(ι, rotational_transform(0.05, equ); atol = 0.3) # hide
round(ι; digits = 2), rotational_transform(boundary_label(equ), equ)
```

The sum converges slowly for two lines that are close to each other, as a field line near the axis is.


## Derivation

The paper gives the map, the field and the label. The steps below verify them, and add the vector
potential and the limits of the axis.

Write ``u = N \zeta``, ``C = C_2 + i \eta C_4``, ``X = m_1 C_1`` and ``Y = m_3 C_3``. A dot is the
derivative with respect to ``\zeta`` and ``L = \rho \, \partial_\rho``. From the definitions,
```math
L C_1 = X , \qquad L C_3 = - Y , \qquad L C_5 = - N C_5 , \qquad
D_\pm = (m_1 + m_2) X \pm (m_3 + m_2) Y .
```

### Three Identities

*The amplitude* ``C_5``. Its definition and ``X Y = \rho^{-2N} / (|m_1| \, m_3)`` give
```math
N^2 C_5^2 = 4 \, X Y . \tag{a}
```

*The amplitudes* ``C_2`` *and* ``C_4``. With ``m_1 + N = m_2`` and ``m_3 - N = m_2``,
```math
L D_\pm + N D_\pm = m_2 D_\mp .
```
``C_2`` is a constant times ``\rho^{-N} / D_-``, and ``C_4`` is a constant times ``\rho^{-N} / D_+``, so
```math
L C_2 = - m_2 \frac{D_+}{D_-} C_2 , \qquad
L C_4 = - m_2 \frac{D_-}{D_+} C_4 . \tag{b}
```

*A product.* With ``m_3 - m_1 = 2 N``, equation (a) and ``D_+ C_4 = N^2 C_5``,
```math
(X + Y) D_- - (X - Y) D_+ = - 4 N X Y = - N D_+ C_4 C_5 . \tag{c}
```

### The Field Lines

In the chart, ``\mathbf{B} = \partial_\zeta \mathbf{x}`` has the contravariant components
```math
B^\sharp = (0 , \, 1 , \, 0) .
```
So ``B^\zeta = 1``, and ``\zeta`` is the time along the field line with constant ``\rho`` and ``\eta``. The
divergence is ``\nabla \cdot \mathbf{B} = \partial_\zeta \mathcal{J} / \mathcal{J}`` with the signed
determinant ``\mathcal{J} = \det (\partial_\rho \mathbf{x} , \partial_\zeta \mathbf{x} ,
\partial_\eta \mathbf{x})``. It is zero when ``\mathcal{J}`` does not depend on ``\zeta``.

### The Determinant

Let ``a``, ``b``, ``c`` be the complex numbers ``x + i y`` of ``\partial_\rho \mathbf{x}``,
``\partial_\zeta \mathbf{x}`` and ``\partial_\eta \mathbf{x}``. Then
```math
\mathcal{J} = c_z \operatorname{Im} (\bar{a} b) + a_z \operatorname{Im} (\bar{b} c)
+ b_z \operatorname{Im} (\bar{c} a) ,
```
where the ``z`` components are ``a_z = C_5' \sin u``, ``b_z = N C_5 \cos u`` and ``c_z = 1``. The three
terms, times ``\rho``, are
```math
\begin{aligned}
\rho \operatorname{Im} (\bar{a} b) ={}& X^2 - Y^2 + m_2 (C_2 \, L C_2 + \eta^2 C_4 \, L C_4) \\
& + \cos u \, \big[ m_2 C_2 (X + Y) + (X - Y) \, L C_2 \big]
- \eta \sin u \, \big[ m_2 C_4 (X - Y) + (X + Y) \, L C_4 \big] , \\
\rho \, a_z \operatorname{Im} (\bar{b} c) ={}& - N C_4 C_5 \sin u \, \big[ (X + Y) \sin u - m_2 \eta C_4 \big] , \\
\rho \, b_z \operatorname{Im} (\bar{c} a) ={}& - N C_4 C_5 \cos u \, \big[ (X + Y) \cos u + L C_2 \big] .
\end{aligned}
```
In the first line the terms with ``\cos 2 u`` cancel, ``m_3 C_3 \, L C_1 + m_1 C_1 \, L C_3 = X Y - X Y``.
The factor of ``\cos u`` in the sum is, by (b) and (c),
```math
m_2 C_2 (X + Y) + L C_2 \, (X - Y - N C_4 C_5)
= m_2 C_2 \left[ X + Y - \frac{D_+}{D_-} \cdot \frac{(X + Y) D_-}{D_+} \right] = 0 ,
```
and the one of ``\eta \sin u`` is zero in the same way. The rest does not depend on ``\zeta``. With (b) and
(c) it is
```math
\mathcal{J} = c_0 - c_2 \eta^2 , \qquad
c_0 = q \, (X + Y)^2 - \frac{m_2^2 C_2^2}{q \, \rho^2} , \qquad
c_2 = q \, m_2^2 C_4^2 , \qquad q = \frac{D_-}{\rho D_+} .
```
This holds for every constant in ``C_2``. The determinant is linear in ``\eta^2``. So for a given ``\rho``
it has one sign inside the boundary when it has this sign at ``\eta = 0`` and on the boundary, which is
what the constructor tests.

### The Magnitude of the Field

With ``\dot{x} + i \dot{y} = i \, (X e^{i m_1 \zeta} + m_2 C e^{i m_2 \zeta} - Y e^{i m_3 \zeta})`` and
``\dot{z} = N C_5 \cos u``,
```math
|\mathbf{B}|^2 = X^2 + Y^2 + m_2^2 |C|^2 - 2 X Y \cos 2 u + \tfrac{1}{2} N^2 C_5^2 (1 + \cos 2 u)
+ 2 m_2 \big[ C_2 (X - Y) \cos u - \eta C_4 (X + Y) \sin u \big] .
```
By (a) the terms with ``\cos 2 u`` cancel, and ``X^2 + Y^2 + 2 X Y = (X + Y)^2``. Hence
```math
|\mathbf{B}|^2 = H (\rho, \eta) + 2 m_2 \big[ C_2 (X - Y) \cos u - \eta C_4 (X + Y) \sin u \big] .
\tag{d}
```
``H`` is the part that does not depend on ``\zeta``.

### Force Balance

Because ``\mathbf{B} \cdot \nabla = \partial_\zeta``, the force is
```math
(\nabla \times \mathbf{B}) \times \mathbf{B}
= (\mathbf{B} \cdot \nabla) \mathbf{B} - \tfrac{1}{2} \nabla |\mathbf{B}|^2
= \ddot{\mathbf{x}} - \tfrac{1}{2} \nabla |\mathbf{B}|^2 .
```
The claim is that it is the gradient of ``p = - H + \mathrm{const}``, which is ``- 2 \psi`` up to a
constant. In the chart this says
```math
\partial_i \mathbf{x} \cdot \ddot{\mathbf{x}}
= \partial_i \left( \tfrac{1}{2} |\mathbf{B}|^2 - H \right) , \qquad i \in \{ \rho , \zeta , \eta \} ,
```
and the function on the right is
``- \frac{1}{2} H + m_2 [ C_2 (X - Y) \cos u - \eta C_4 (X + Y) \sin u ]`` by (d).

*The component* ``\zeta``. The left side is ``\frac{1}{2} \partial_\zeta |\mathbf{B}|^2``, and ``H`` does
not depend on ``\zeta``.

*The component* ``\eta``. With
``\ddot{x} + i \ddot{y} = - (m_1 X e^{i m_1 \zeta} + m_2^2 C e^{i m_2 \zeta} - m_3 Y e^{i m_3 \zeta})`` and
``\ddot{z} = - N^2 C_5 \sin u``, the left and the right side are
```math
- m_2^2 \eta C_4^2 + \sin u \, \big[ C_4 (m_1 X + m_3 Y) - N^2 C_5 \big]
\quad \text{and} \quad
- m_2^2 \eta C_4^2 - m_2 C_4 (X + Y) \sin u .
```
They are equal because ``C_4 D_+ = N^2 C_5``.

*The component* ``\rho``, times ``\rho``. The left side is
```math
\begin{aligned}
& - m_1 X^2 + m_3 Y^2 + \tfrac{1}{2} N^3 C_5^2 - m_2^2 (C_2 \, L C_2 + \eta^2 C_4 \, L C_4) \\
& - \cos u \, \big[ m_2^2 C_2 (X + Y) + (m_1 X - m_3 Y) \, L C_2 \big]
+ \eta \sin u \, \big[ m_2^2 C_4 (X - Y) + (m_1 X + m_3 Y) \, L C_4 \big] ,
\end{aligned}
```
where the terms with ``\cos 2 u`` cancel by (a): they are
``(m_3 - m_1) X Y - \frac{1}{2} N^3 C_5^2 = 0``. The right side is
```math
\begin{aligned}
& - (X + Y) (m_1 X - m_3 Y) - m_2^2 (C_2 \, L C_2 + \eta^2 C_4 \, L C_4) \\
& + m_2 \cos u \, \big[ (X - Y) \, L C_2 + C_2 (m_1 X + m_3 Y) \big]
- m_2 \eta \sin u \, \big[ (X + Y) \, L C_4 + C_4 (m_1 X - m_3 Y) \big] .
\end{aligned}
```

* The parts without ``u`` agree, because ``(m_3 - m_1) X Y = 2 N X Y = \frac{1}{2} N^3 C_5^2``.
* The parts with ``\cos u`` agree when ``D_- \, L C_2 + m_2 D_+ C_2 = 0``, which is (b).
* The parts with ``\sin u`` agree when ``D_+ \, L C_4 + m_2 D_- C_4 = 0``, which is (b).

So the force balance holds for every constant in ``C_2``. With ``p = 0`` on the boundary,
``p = 2 (\psi_b - \psi)``. The label ``\psi`` is a function of ``\rho`` and ``\eta`` alone, so
``\mathbf{B} \cdot \nabla \psi = 0``.

### The Axis

The constant in ``C_2`` puts the axis at ``\rho_a``. At ``\eta = 0``, (b) gives
```math
\tfrac{1}{2} L H (\rho, 0) = (X + Y) (m_1 X - m_3 Y) - m_2^3 \frac{D_+}{D_-} C_2^2 .
```
It is zero at ``\rho_a`` when
```math
C_2 (\rho_a)^2 = \frac{(X + Y) (m_1 X - m_3 Y) D_-}{m_2^3 D_+} ,
```
which is the formula above with ``m_1 X = m_1^2 C_1`` and ``m_3 Y = m_3^2 C_3``. ``H`` depends on ``\eta``
through ``m_2^2 \eta^2 C_4^2 \ge 0``. So where ``H (\rho, 0)`` has a minimum at ``\rho_a``, ``\psi`` has one
at ``(\rho_a, 0)``, and the levels of ``\psi`` near it are closed curves in the ``(\rho, \eta)`` plane. The
angle ``\theta`` of [`flux_surface`](@ref) is the polar angle in the coordinates
``\pm \sqrt{H (\rho, 0) - H (\rho_a, 0)}`` and ``m_2 \eta C_4``, in which the levels are circles. ``\zeta``
is an angle, so the surfaces are nested tori as long as the map is one-to-one.

For ``C_2 (\rho_a) = 0`` and ``m_1 > 1`` the two signs of ``s`` give the same axis, and the scan of the
linking number gives different integers on the two sides. This is why the constructor refuses it.

### Limits of the Axis

``X + Y = \rho^{m_1} / |m_1| + \rho^{-m_3} / m_3`` is positive. So the radicand has the sign of
``m_2 \, (m_1 X - m_3 Y) \, D_- D_+`` at ``\rho_a``, where
``m_1 X - m_3 Y = \operatorname{sign} (m_1) \rho^{m_1} - \rho^{-m_3}``.

On the axis the determinant has a simple form. With ``C_2^2`` from above,
```math
c_0 = \frac{X + Y}{\rho \, m_2 D_+} \big[ m_2 (X + Y) D_- - (m_1 X - m_3 Y) D_+ \big]
= \frac{N \, (X + Y)}{\rho \, m_2 D_+} \big[ (m_1 + m_2) X^2 + (m_3 + m_2) Y^2 \big] ,
```
because the terms with ``X Y`` in the bracket cancel.

*Family 1*, ``m_1 = 1``, ``m_2 = N + 1``, ``m_3 = 2 N + 1``. For ``\rho_a \ge 1`` all factors of the radicand
are positive or zero: ``\rho - \rho^{-m_3} \ge 0``, ``D_+ > 0``, and
``D_- = (N + 2) \rho - \frac{3 N + 2}{2 N + 1} \rho^{-m_3} > 0``. A derivative of ``L H`` with (b) gives on
the axis
```math
\tfrac{1}{2} L^2 H = (m_1 X - m_3 Y)^2 + (X + Y) (m_1^2 X + m_3^2 Y)
+ m_2 (X + Y) (m_1 X - m_3 Y) \left( 3 \frac{D_+}{D_-} - \frac{D_-}{D_+} \right) .
```
For ``D_+ \ge D_- > 0`` every term is positive or zero and the second one is positive, so ``H`` has a
minimum. ``c_0`` is positive, and the chart is right-handed.

*Family 2*, ``m_1 = 1 - N``, ``m_2 = 1``, ``m_3 = N + 1``, for ``N \ge 2``. Here ``m_1 X - m_3 Y < 0`` and
``D_- = - \frac{N - 2}{N - 1} \rho^{1 - N} - \frac{N + 2}{N + 1} \rho^{-N - 1} < 0``, so the radicand is
positive when ``D_+ > 0``. This is the upper limit for ``\rho_a^2`` in the table. The sign of ``c_0`` is that
of ``(2 - N) X^2 + (N + 2) Y^2``, which changes at ``\rho_*``. There the chart is singular on the axis, and
the two parts of the family have different orientations.

*Family 3*, ``m_1 = 1 - 2 N``, ``m_2 = 1 - N``, ``m_3 = 1``, for ``N \ge 2``. Here ``m_1 X - m_3 Y < 0``,
``m_2 < 0`` and ``D_+ < 0``, so the radicand is positive when ``D_- < 0``. This is the condition in the
table. ``m_2 D_+`` is positive, and ``(m_1 + m_2) X^2 + (m_3 + m_2) Y^2 = (2 - 3 N) X^2 + (2 - N) Y^2`` is
negative, so the chart is left-handed.

### The Search for the Boundary

The constructor looks for the two points of the boundary with ``\eta = 0``. On each side of the axis it
goes outwards in steps, as long as the label rises, is below ``\psi_b``, and ``D_+`` and ``D_-`` keep their
signs. A bisection then finds the end to neighbouring numbers. The first step is 1/64 of the distance
``2 \sqrt{\psi_b / H''}`` to the boundary where ``H (\rho, 0)`` is a parabola, with the second derivative
on the axis and the rounding error of ``H`` in place of a smaller ``\psi_b``. A step is at least 1/256 of
the distance from the axis and at most ``\rho / 16``, and it changes ``\rho`` by at least one number of the
type. Then the determinant is tested at 129 values of ``\rho`` between the two points.

The search ends, because a boundary far from the axis belongs to no regular chart. Write
```math
f (\rho) = \frac{c_0}{q} = (X + Y)^2 - \frac{m_2^2 C_2^2}{(q \rho)^2} , \qquad q \rho = \frac{D_-}{D_+} .
```
``q`` keeps its sign between the axis and the boundary, so ``f`` must do so too, and
``f - \big( 2 \psi_b + H (\rho_a, 0) - H (\rho, 0) \big)`` must have the same sign.

* *For ``f (\rho_a) > 0``*, the second condition on the axis is ``2 \psi_b < f (\rho_a)``. With
  ``f \le (X + Y)^2 \le H`` it follows that ``H (\rho, 0) < 2 H (\rho_a, 0)`` inside the boundary.
* *For ``f (\rho_a) < 0``*, ``f`` must stay negative. But for ``\rho \to 0``, and for
  ``\rho \to \infty`` with ``m_2 > N``, one of the powers in ``X + Y`` tends to infinity,
  ``|D_- / D_+|`` tends to 1 and ``C_2`` tends to 0. So ``f`` becomes positive.
* For ``\rho \to \infty`` with ``m_2 < N``, ``H (\rho, 0)`` tends to 0, so the label falls. The exceptions
  are the mode numbers ``N = 2`` with ``m_2 = \pm 1``, where ``C_2`` tends to infinity. There the side
  ``\rho < \rho_a`` alone limits ``\psi_b``.

The constructor refuses a boundary where ``\rho`` and ``\rho_a`` differ by a factor of more than about
``2^{64}``. That this factor is large enough is assumed and not proved.

### Vector Potential

The paper gives no vector potential in this form. In the chart,
``B^i = \epsilon^{ijk} \partial_j A_k / \mathcal{J}``. With ``A = (A_1, 0, 0)`` this is
```math
B^\sharp = \frac{1}{\mathcal{J}} \, \big( 0 , \, \partial_\eta A_1 , \, - \partial_\zeta A_1 \big) .
```
It is ``(0, 1, 0)`` when ``A_1`` does not depend on ``\zeta`` and ``\partial_\eta A_1 = \mathcal{J}``. Both
can hold, because ``\mathcal{J}`` does not depend on ``\zeta``. The solution that is zero for ``\eta = 0``
is
```math
A = \left( c_0 (\rho) \, \eta - \tfrac{1}{3} c_2 (\rho) \, \eta^3 , \, 0 , \, 0 \right) .
```

```@example periods
signed = det(DF(field, 0.0, ξ))
shifted = det(DF(field, 0.0, ξ + [0, 1, 0]))
checks = (B♯(field, 0.0, ξ) ≈ [0, 1, 0],
          signed ≈ orientation(field) * J(field, 0.0, ξ),
          signed ≈ shifted,
          DA♭(field, 0.0, ξ)[1, 3] ≈ signed)
@assert all(checks) # hide
checks
```

### The Inverse Map

[Charts Given by Their Map](@ref) describes the method. Three things differ for this equilibrium:

* Newton's method starts from the points of a grid inside the boundary, the nearest one first, until one
  gives a solution inside the boundary. Two parts of a knotted or strongly shaped torus come close to each
  other, and the nearest point can be in the wrong one. The grid has ``512 \max (|m_1|, |m_2|, m_3)``
  points. A point is refused only after the iteration from each of them, so a refusal takes much longer
  than a solution: 10 ms in place of 0.2 ms for ``N = 1``, ``m_2 = 2``, and 90 ms in place of 1 ms for
  ``N = 10``, ``m_2 = 11``, both with ``\rho_a = 1`` and ``\psi_b = 1/50``. These are medians for points 1 %
  outside the boundary and on it, on an Apple M4 Max with one thread of Julia 1.13.6, in
  `Float64`. In `BigFloat`, a refusal can take a minute: one point took 30 s for ``N = 1``, ``m_2 = 2``
  and 65 s for ``N = 3``, ``m_2 = 4``, with the same ``\rho_a`` and ``\psi_b``, on a loaded machine.
* A trial point must have a determinant with the sign of the one on the axis, in place of a label of at
  most four times that of the boundary. Close to a zero of ``\mathcal{J}``, a point just inside the
  boundary and one just outside it can have the same image, and this condition separates them.
* A solution is accepted when its label is not above ``\psi_b`` by more than its rounding error, which the
  size of ``H`` and the gradient of the label give, and when ``\rho`` is between the two points of the
  boundary with ``\eta = 0``, up to rounding. Without the second condition, a point behind a
  maximum of the label would pass.


## What is Proved, Measured and Assumed

| statement | status | label in the theory note |
|:--|:--|:--|
| ``B^\sharp``, determinant, ``\nabla \cdot \mathbf{B} = 0``, force balance, label | proved above, after the paper | none |
| vector potential | proved above | `cor:periods` |
| orientation and conditions of the three families | proved above | none |
| the map is one-to-one inside the boundary | assumed; the package does not test it | none |
| closed form of ``\iota`` | found and checked by a numerical scan, not proved | none |
| ``\iota`` of 25 parameter sets | measured with the Gauss integral in the test suite | |
| field, map and determinant in the code | compared with the formulas of the paper in the test suite, in three precisions | |
| inverse map | measured: the test suite maps points inside the boundary to space and back | |
| the boundary is regular for each ``\psi_b`` that the constructor accepts | assumed between the points of its grid; measured for the examples in the test suite | |
| no regular chart has a boundary with ``\rho`` beyond ``2^{\pm 64} \rho_a`` | assumed; the limits of ``f`` above are proved, the factor is not | |

The theory note is the LaTeX note with the derivations for the equilibrium codes that use these
fields as reference solutions. It is not public.
