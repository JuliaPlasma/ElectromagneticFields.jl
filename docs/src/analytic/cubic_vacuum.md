# Exact Vacuum Field from a Cubic

The field on this page is an exact solution of the vacuum equations
```math
\nabla \times \mathbf{B} = 0 , \qquad \nabla \cdot \mathbf{B} = 0
```
with nested toroidal flux surfaces, a rotational transform that is not zero, and no symmetry direction.
It is given by algebraic and trigonometric functions of the coordinates of its field lines, so it serves
as a reference solution for an equilibrium code and as a three-dimensional test field for particle and
field line integrators.

The field is due to O. E. López, *Exact nonsymmetric vacuum magnetic field with nested toroidal flux
surfaces and nonzero rotational transform*, [arXiv:2610.29921](https://arxiv.org/abs/2610.29921).

The coordinates are ``(\lambda, \beta, \varphi)``. Two of them are constant on a field line, and the
third one is the angle along it. The map from these coordinates to the cartesian ones is a closed
formula, and its inverse is the root of a cubic equation. The equilibrium therefore is a
[`MappedEquilibrium`](@ref), which [Charts Given by Their Map](@ref) describes.

```@docs
CubicVacuumEquilibrium
```


## First Example

```@example cubic
using CairoMakie
using ElectromagneticFields
using LinearAlgebra

equ = CubicVacuumEquilibrium()
```

The plot shows the boundary with ``|\mathbf{B}|`` as colour:

```@example cubic
fig = plot_equilibrium(equ; cut = nothing)
save("cubic_vacuum.png", fig) # hide
nothing # hide
```

![Boundary of the vacuum field](cubic_vacuum.png)

[`flux_surface`](@ref) gives a point inside the boundary, and a built field evaluates everything there.
The covariant components of the field are ``(0, 0, B_0)``, up to rounding:

```@example cubic
field = FieldFunctions(equ)
ξ = flux_surface(0.5, 0.3, 0.7, equ)

B♭(field, 0.0, ξ)
```

The physical components have a length that varies from point to point:

```@example cubic
B♮(field, 0.0, ξ), B(field, 0.0, ξ)
```

[`from_cartesian`](@ref) gives the chart coordinates of a cartesian point inside the boundary:

```@example cubic
x = to_cartesian(field, 0.0, ξ)
roundtrip = from_cartesian(field, 0.0, x) ≈ ξ
@assert roundtrip # hide
roundtrip
```


## Parameter, Limits and Domain

| parameter | range | default |
|:--|:--|:--|
| `B₀` | finite and not zero | ``1`` |

A value outside this range throws an `ArgumentError`. ``B_0`` scales the field and does not change the
surfaces. A negative ``B_0`` reverses the field.

| quantity | value |
|:--|:--|
| flux label | ``\psi = 900 \, (\lambda - \frac{3}{20})^2 + 100 \, (\beta - \frac{1}{50})^2`` |
| magnetic axis | ``\psi = 0``, that is ``\lambda = \frac{3}{20}`` and ``\beta = \frac{1}{50}`` |
| boundary | ``\psi = 1`` |
| pressure | ``0`` |
| rotational transform | ``\iota = -1`` on every surface |
| range of the coordinates inside the boundary | ``\frac{7}{60} \le \lambda \le \frac{11}{60}``, ``- \frac{2}{25} \le \beta \le \frac{3}{25}``, ``0 \le \varphi < 2 \pi`` |

A label outside ``[0, 1]`` has no [`flux_surface`](@ref), and the function throws an `ArgumentError`.
The choice of the boundary is that of the paper: inside it the map is one-to-one.

The quantities of a built field are given by their formulas at every point with ``\lambda > 0`` and
``D \neq 0``, also outside the boundary. Here ``D`` is the derivative of the cubic in
[The Cubic and its Gradient](@ref), which is not zero inside the boundary. Outside it the formulas still
describe a vacuum field near the point, but different coordinates can belong to the same point in space.
Where ``D = 0``, as at ``\lambda \approx 0.3553``, ``\beta = 0``, ``\varphi = \pi / 2``, the map has a
singular derivative and the field is not finite. A negative ``\lambda`` throws a `DomainError`, and
``\lambda = 0`` is a singular point of the chart. [`from_cartesian`](@ref) throws an `ArgumentError` for
a point outside the boundary.


## The Rotational Transform and its Sign

Every field line closes after one turn of ``\varphi``, because ``\lambda`` and ``\beta`` are constant on
it and the map has the period ``2 \pi`` in ``\varphi``. The magnetic axis is such a line too.

The axis does not run once around the ``z`` axis, so the definition of ``\iota`` with a toroidal and a
poloidal angle about that axis does not apply. [`rotational_transform`](@ref) gives the linking number
of a field line with the magnetic axis, for one turn along the axis. The paper counts the turns of the
line about the axis, from a direction that itself makes no turn about it, which is the same number. Both
curves have the direction of increasing ``\varphi``. The linking number does not change when both
directions are reversed, so the sign of ``\iota`` does not depend on the sign of ``B_0``. Here it is
``-1``: each line winds once around the axis, in the left-handed sense.

The Gauss integral measures it. With two closed curves ``\mathbf{x}(s)`` and ``\mathbf{y}(s')`` of
period ``2 \pi``,
```math
\iota = \frac{1}{4 \pi} \int_0^{2\pi} \int_0^{2\pi}
\frac{(\mathbf{x} - \mathbf{y}) \cdot (\mathbf{x}' \times \mathbf{y}')}{|\mathbf{x} - \mathbf{y}|^3} \,
ds \, ds' .
```

```@example cubic
n = 400
nodes = [2π * i / n for i in 1:n]

point(ψ, φ) = to_cartesian(field, 0.0, flux_surface(ψ, 0.0, φ, equ))
tangent(ψ, φ) = DF(field, 0.0, flux_surface(ψ, 0.0, φ, equ))[:, 3]

line, axis = point.(1.0, nodes), point.(0.0, nodes)
dline, daxis = tangent.(1.0, nodes), tangent.(0.0, nodes)

gauss(r, dx, dy) = dot(r, cross(dx, dy)) / norm(r)^3
ι = sum(gauss(line[i] - axis[j], dline[i], daxis[j]) for i in 1:n, j in 1:n) * π / n^2

@assert isapprox(ι, -1; atol = 1e-3) # hide
round(ι; digits = 3), rotational_transform(1.0, equ)
```


## Derivation

The formulas are those of the docstring. The derivation follows the construction of the paper, and adds
the vector potential and the components of the field in the chart.

### The Cubic and its Gradient

Let ``\zeta = u + i v`` be a complex number, and
```math
\mathbf{N} (\zeta) = \big( 1 - \zeta^2 , \, i (1 + \zeta^2) , \, 2 \zeta \big)^T , \qquad
H (\zeta) = 2 \zeta^2 + 2 i \zeta^3 .
```
The equation ``\mathbf{N} (\zeta) \cdot \mathbf{x} = H (\zeta)`` is a cubic for ``\zeta`` at each point
``\mathbf{x}``. Where the derivative
```math
D = \partial_\zeta \big( H - \mathbf{N} \cdot \mathbf{x} \big)
= 6 i \zeta^2 + 2 (x - i y + 2) \, \zeta - 2 z
```
is not zero, a root is a smooth function ``\zeta (\mathbf{x})``. The gradient of the equation is
``\mathbf{N} = D \, \nabla \zeta``, hence
```math
\nabla \zeta = \frac{\mathbf{N}}{D} .
```

The vector ``\mathbf{N}`` is a null vector,
```math
\mathbf{N} \cdot \mathbf{N} = (1 - \zeta^2)^2 - (1 + \zeta^2)^2 + 4 \zeta^2 = 0 ,
```
and the derivative of this identity is ``\mathbf{N} \cdot \mathbf{N}' = 0``, with
``' = \partial_\zeta``. So ``\nabla \zeta \cdot \nabla \zeta = 0``. In
```math
\Delta \zeta = \nabla \cdot \frac{\mathbf{N}}{D}
= \frac{\mathbf{N}' \cdot \nabla \zeta}{D} - \frac{\mathbf{N} \cdot \nabla D}{D^2} , \qquad
\nabla D = D' \, \nabla \zeta - \mathbf{N}' ,
```
every term is a multiple of ``\mathbf{N} \cdot \mathbf{N}'`` or of ``\mathbf{N} \cdot \mathbf{N}``, so
``\Delta \zeta = 0``. For an analytic function ``f``,
``\Delta f(\zeta) = f'' \, \nabla \zeta \cdot \nabla \zeta + f' \Delta \zeta = 0``: every analytic
function of ``\zeta`` is harmonic.

### The Field

Take ``\log \zeta = \frac{1}{2} \log \lambda + i \varphi`` with ``\lambda = |\zeta|^2``. Its imaginary part
is harmonic, and the angle ``\varphi`` is determined up to a multiple of ``2 \pi``. So
```math
\mathbf{B} = B_0 \nabla \varphi = B_0 \operatorname{Im} \frac{\mathbf{N}}{\zeta D}
```
is single-valued and satisfies ``\nabla \times \mathbf{B} = 0`` and ``\nabla \cdot \mathbf{B} = 0``
where ``\zeta`` and ``D`` are not zero.

The gradient of ``\log \zeta`` is a null vector as well. Its real and its imaginary part therefore are
orthogonal and have the same length,
```math
\nabla \lambda \cdot \nabla \varphi = 0 , \qquad
|\nabla \lambda| = 2 \lambda \, |\nabla \varphi| .
```
The first equation is ``\mathbf{B} \cdot \nabla \lambda = 0``: ``\lambda`` is constant on a field line.

### The Map

The cubic is linear in ``\mathbf{x}``. Its real and its imaginary part are two equations,
```math
\operatorname{Re} \mathbf{N} \cdot \mathbf{x} = \operatorname{Re} H , \qquad
\operatorname{Im} \mathbf{N} \cdot \mathbf{x} = \operatorname{Im} H ,
```
so the points with a given root ``\zeta`` form a straight line. From ``\mathbf{N} \cdot \mathbf{N} = 0``
and ``|\mathbf{N}|^2 = |1 - \zeta^2|^2 + |1 + \zeta^2|^2 + 4 |\zeta|^2 = 2 (1 + \lambda)^2`` it follows
that ``\operatorname{Re} \mathbf{N}`` and ``\operatorname{Im} \mathbf{N}`` are orthogonal and have the
length ``1 + \lambda``. The unit vector
```math
\mathbf{n} = \frac{1}{1 + \lambda} \, (2 u , \, 2 v , \, \lambda - 1)^T
```
is orthogonal to both, because
``(1 - \zeta^2) \, 2 u + i (1 + \zeta^2) \, 2 v + 2 \zeta (\lambda - 1)
= 2 \zeta - 2 \zeta^2 \bar{\zeta} + 2 \zeta (\lambda - 1) = 0``. So the solution of the two equations is
```math
\mathbf{x} = \frac{\operatorname{Re} (H \bar{\mathbf{N}})}{(1 + \lambda)^2} + s \, \mathbf{n} , \qquad
s = \mathbf{n} \cdot \mathbf{x} ,
```
with a free number ``s``.

*The choice of the third coordinate.* ``s`` is not constant on a field line. Let a dot be the derivative
with respect to ``\varphi`` along the line. ``\mathbf{B}`` is a linear combination of
``\operatorname{Re} \mathbf{N}`` and ``\operatorname{Im} \mathbf{N}``, so
``\mathbf{n} \cdot \dot{\mathbf{x}} = 0``. With ``\dot{u} = - v`` and ``\dot{v} = u``,
```math
\dot{s} = \dot{\mathbf{n}} \cdot \mathbf{x} = \frac{2 \, (u y - v x)}{1 + \lambda} .
```
The imaginary part of ``\bar{\zeta} \, \mathbf{N} \cdot \mathbf{x} = \bar{\zeta} H`` gives the numerator.
On the left it is ``(1 + \lambda) (u y - v x)``, because
``\bar{\zeta} \, \mathbf{N} = \big( \bar{\zeta} - \lambda \zeta , \, i (\bar{\zeta} + \lambda \zeta) , \,
2 \lambda \big)``. On the right it is
``\operatorname{Im} (2 \lambda \zeta + 2 i \lambda \zeta^2) = 2 \lambda \, (v + u^2 - v^2)``. Therefore
```math
\dot{s} = \frac{4 \lambda \, (v + u^2 - v^2)}{(1 + \lambda)^2} = - \dot{\kappa} , \qquad
\kappa = \frac{4 \lambda \, u \, (1 - v)}{(1 + \lambda)^2} ,
```
because ``\frac{d}{d \varphi} \, u (1 - v) = - v + v^2 - u^2``. So
```math
\beta = s + \kappa = \mathbf{n} \cdot \mathbf{x} + \kappa
```
is constant on a field line, and ``s = \beta - \kappa`` in the solution above is the map of the docstring.

### Components of the Field

The covariant components of ``B_0 \nabla \varphi`` in the coordinates
``(\lambda, \beta, \varphi)`` are the derivatives of ``B_0 \varphi`` with respect to them,
```math
B^\flat = (0 , \, 0 , \, B_0) .
```

The field lines are the curves with constant ``\lambda`` and ``\beta``. So ``\partial_\varphi \mathbf{x}``
is parallel to ``\mathbf{B}``, and ``\partial_\varphi \mathbf{x} \cdot \nabla \varphi = 1`` gives
```math
\partial_\varphi \mathbf{x} = \frac{\nabla \varphi}{|\nabla \varphi|^2} , \qquad
B^\sharp = \left( 0 , \, 0 , \, \frac{|\mathbf{B}|^2}{B_0} \right) , \qquad
|\mathbf{B}|^2 = B_0^2 \, \frac{(1 + \lambda)^2}{\lambda \, |D|^2} .
```
The last equation is the length of ``\operatorname{Im} (\mathbf{N} / (\zeta D))``. The real and the
imaginary part of a null vector have the same length, which here is
``|\mathbf{N}| / (\sqrt{2} \, |\zeta| \, |D|)``.

### Vector Potential

The paper gives the field in the form
``\mathbf{B} = \frac{B_0}{2 \lambda} \nabla \lambda \times \nabla \beta`` and no vector potential. The
form follows from the lengths and the directions of the gradients:

* ``\nabla \beta = \mathbf{n} + c \, \nabla \lambda`` with some ``c``. The three vectors
  ``\nabla \lambda``, ``\nabla \varphi`` and ``\mathbf{n}`` are orthogonal to each other.
  ``\nabla \beta`` has no component along ``\nabla \varphi``, because ``\beta`` is constant on a field
  line, and its component along ``\mathbf{n} = \partial_\beta \mathbf{x}`` is 1.
* So ``\nabla \lambda \times \nabla \beta = \nabla \lambda \times \mathbf{n}`` is parallel to
  ``\nabla \varphi`` and has the length ``|\nabla \lambda| = 2 \lambda \, |\nabla \varphi|``.
* It has the direction of ``+ \nabla \varphi``. Multiplication of ``\mathbf{N}`` by a complex number turns
  the pair ``(\operatorname{Re} \mathbf{N}, \operatorname{Im} \mathbf{N})`` in its plane and scales it, so
  ``\nabla \lambda \times \nabla \varphi`` is a positive multiple of
  ``\operatorname{Re} \mathbf{N} \times \operatorname{Im} \mathbf{N} = - (1 + \lambda)^2 \, \mathbf{n}``.
  The sign in the last equation is that at ``\zeta = 0``, where the vectors are ``\mathbf{e}_x``,
  ``\mathbf{e}_y`` and ``\mathbf{n} = - \mathbf{e}_z``, and it cannot change, because the length of the
  product is never zero. Then ``\nabla \lambda``, ``\mathbf{n}``, ``\nabla \varphi`` is a right-handed
  orthogonal system.

Hence
```math
\mathbf{B} = B_0 \nabla \varphi = \frac{B_0}{2 \lambda} \, \nabla \lambda \times \nabla \beta
= \nabla \times \left( \tfrac{1}{2} B_0 \log \lambda \; \nabla \beta \right) ,
```
and the covariant components of the vector potential are
``A = (0 , \, \frac{1}{2} B_0 \log \lambda , \, 0)``.

The volume element follows from the same equation,
```math
\frac{1}{J} = \nabla \lambda \cdot (\nabla \beta \times \nabla \varphi)
= \nabla \varphi \cdot (\nabla \lambda \times \nabla \beta) = 2 \lambda \, |\nabla \varphi|^2 , \qquad
J = \frac{B_0^2}{2 \lambda \, |\mathbf{B}|^2} > 0 ,
```
so the chart is right-handed.

```@example cubic
λ = ξ[1]
checks = (B♭(field, 0.0, ξ) ≈ [0, 0, equ.B₀],
          B♯(field, 0.0, ξ) ≈ [0, 0, B(field, 0.0, ξ)^2 / equ.B₀],
          A♭(field, 0.0, ξ) ≈ [0, equ.B₀ * log(λ) / 2, 0],
          J(field, 0.0, ξ) ≈ equ.B₀^2 / (2λ * B(field, 0.0, ξ)^2),
          det(DF(field, 0.0, ξ)) > 0)
@assert all(checks) # hide
checks
```

### Flux Surfaces

Every function of ``\lambda`` and ``\beta`` is constant on a field line. For the label ``\psi`` of the
docstring, a level with ``0 < \psi \le 1`` is an ellipse in the ``(\lambda, \beta)`` plane, and
``\varphi`` is an angle. Where the map is one-to-one and ``J`` is finite, the levels are nested tori around
the closed curve ``\psi = 0``.


## What is Proved, Measured and Assumed

| statement | status | label in the theory note |
|:--|:--|:--|
| vacuum field, map, constants on a field line | proved above, after the paper | none |
| ``B^\flat``, ``B^\sharp``, vector potential, volume element, orientation | proved above | none |
| the map is one-to-one inside the boundary, and ``D \neq 0`` there | proved in arXiv:2610.29921 with interval arithmetic on a computer; used here | none |
| the field has no symmetry direction | proved in arXiv:2610.29921 | none |
| ``\iota = -1`` | proved in arXiv:2610.29921; measured with the Gauss integral above and in the test suite | none |
| field and map in the code | compared with the formulas of the paper in the test suite, in three precisions | |
| inverse map | measured: the test suite maps points inside the boundary to space and back | |

The theory note is the LaTeX note with the derivations for the equilibrium codes that use these
fields as reference solutions. It is not public.
