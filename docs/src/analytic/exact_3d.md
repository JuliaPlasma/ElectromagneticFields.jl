# Exact Three-Dimensional Equilibria

The two fields on this page are exact solutions of the equations of a static MHD equilibrium,
```math
(\nabla \times \mathbf{B}) \times \mathbf{B} = \nabla p , \qquad \nabla \cdot \mathbf{B} = 0 ,
```
with nested toroidal flux surfaces, a pressure gradient and no symmetry direction. The units have
``\mu_0 = 1``. Both are elementary functions, so they serve as reference solutions for an
equilibrium code and as three-dimensional test fields for particle and field line integrators.

* [`ConstantTransformEquilibrium`](@ref) has the rotational transform ``\iota = 2`` on every flux
  surface.
* [`ShearedTransformEquilibrium`](@ref) has a rotational transform that varies from surface to
  surface.

Both fields are due to M. Landreman, *Analytic toroidal 3D MHD equilibria and steady Euler flows with
invariant surfaces*, [arXiv:2609.26742](https://arxiv.org/abs/2609.26742). Their extensions without
stellarator symmetry, which are the parameters `τ₀` and `τ₁`, are due to O. Issan, J. Citrin,
M. Landreman and B. Tracey, *Analytic non-axisymmetric 3D MHD equilibria without stellarator
symmetry*, [arXiv:2610.07304](https://arxiv.org/abs/2610.07304).

The coordinates are cartesian, ``(x,y,z)``, and the torus goes around the ``z`` axis.


## Constant Rotational Transform

```@docs
ConstantTransformEquilibrium
```

### First Example

```@example exact3d
using CairoMakie
using ElectromagneticFields
using LinearAlgebra

equ = ConstantTransformEquilibrium()
```

The plot shows the boundary with ``|\mathbf{B}|`` as colour. A quarter of the toroidal angle is cut
away, and the cross-sections at the two ends of the cut show the field inside:

```@example exact3d
fig = plot_equilibrium(equ)
save("constant_transform.png", fig) # hide
nothing # hide
```

![Boundary of the equilibrium with constant rotational transform](constant_transform.png)

[`flux_surface`](@ref) gives a point in the plasma, and a built field evaluates everything there. The
force balance is visible directly: the current ``\mathbf{J} = \nabla \times \mathbf{B}`` comes from
the derivatives `DB♭`, and the gradient of the pressure from a central difference.

```@example exact3d
field = FieldFunctions(equ)
x = flux_surface(boundary_label(equ) / 2, 0.3, 0.7, equ)

D = DB♭(field, 0.0, x)
current = [D[3,2] - D[2,3], D[1,3] - D[3,1], D[2,1] - D[1,2]]

h = 1e-5
∇p = [(pressure(x + h * e, equ) - pressure(x - h * e, equ)) / 2h for e in eachcol(I(3))]

@assert norm(cross(current, B♭(field, 0.0, x)) - ∇p) < 1e-8 * norm(∇p) # hide
[cross(current, B♭(field, 0.0, x)) ∇p]
```

### Parameters, Limits and Domain

| parameter | range | default |
|:--|:--|:--|
| `ϵ` | ``0 \le \epsilon < 1`` | ``1/2`` |
| `τ₀` | ``-1 < \tau_0 < 1`` | ``0`` |
| `ψ_b` | ``0 < \psi_b < (1 - \Omega^2 \epsilon)^2 / 4`` with ``\Omega^2 = 1 - \tau_0^2`` | ``1/64`` |

Parameters outside these ranges throw an `ArgumentError`. For ``\epsilon = 0`` the field is
axisymmetric, and for ``\tau_0 = 0`` it is stellarator symmetric.

The flux surfaces end at the label ``(1 - \Omega^2 \epsilon)^2 / 4``, which can be far beyond the
boundary ``\psi_b``. The field is defined in the whole region ``s > 0``, ``F^2 > 0``, and is `NaN`
elsewhere. Between the boundary and the last surface [`flux_label`](@ref) gives the value of the
formula, and [`pressure`](@ref) is negative.


## Sheared Rotational Transform

```@docs
ShearedTransformEquilibrium
```

### First Example

```@example exact3d
equ = ShearedTransformEquilibrium()
fig = plot_equilibrium(equ)
save("sheared_transform.png", fig) # hide
nothing # hide
```

![Boundary of the equilibrium with sheared rotational transform](sheared_transform.png)

The rotational transform is a function of the flux label:

```@example exact3d
labels = range(0, boundary_label(equ); length = 50)

fig = Figure(size = (500, 350))
ax = Axis(fig[1,1]; xlabel = L"\psi", ylabel = L"\iota")
lines!(ax, labels, [rotational_transform(ψ, equ) for ψ in labels])
fig
```

### Parameters, Limits and Domain

| parameter | range | default |
|:--|:--|:--|
| `ϵ` | ``0 \le \epsilon < \infty`` | ``4`` |
| `S` | ``\arcsin \sqrt{2 \psi_b} < S < \infty`` | ``7/2`` |
| `λ` | ``0 < \lambda < \infty`` | ``7/2`` |
| `τ₁` | any finite number | ``0`` |
| `ψ_b` | ``0 < \psi_b < 1/2`` | ``1/10`` |

Parameters outside these ranges throw an `ArgumentError`. For ``\epsilon = 0`` the field is
axisymmetric, and for ``\tau_1 = 0`` it is stellarator symmetric.

A label ``\psi`` has a flux surface for ``0 \le \psi < 1/2`` and ``\arcsin \sqrt{2 \psi} < S``. The
field is periodic in ``z`` with the period ``2 \pi / \lambda``, and defined everywhere but on the
segment ``x = 0``, ``|y| \le \sqrt{\epsilon}``, where the square root of the formula has its branch
cut and the field is `NaN`. No flux surface meets that segment.

[`rotational_transform`](@ref) evaluates two integrals with the trapezoidal rule, which converges
geometrically. Where the rule needs ``2^{20}`` points or more, the function throws an error. This
happens next to the label ``1/2``, where the integrands are too close to a singularity; for the default
parameters in double precision it is within about ``2.5 \cdot 10^{-9}`` of it. It also happens next to
the label ``\frac{1}{2} \sin^2 S`` for ``\epsilon = 0`` and ``S < \pi/2``, and at every label for a
very large ``\epsilon``; in double precision the integrals converge for
``\epsilon = 3 \cdot 10^4`` and not for ``10^5`` at the labels up to ``0.3``. ``\iota`` decreases like
``e^{-|\tau_1|}`` for a large ``|\tau_1|``, and the function throws an error where it underflows to 0,
as for ``\tau_1 = 10^3``. The function ``\sinh`` in the toroidal integrand overflows above an argument
of about 710 in double precision and 89 in single precision, and such a point counts as 0. This does
not matter for ``|\tau_1| - \epsilon / 2`` up to about 670 (70 in single precision). Beyond that,
where ``\iota`` is tiny, it can have a large relative error before the function throws an error.


## The Rotational Transform and its Sign

``\iota`` is the number of poloidal turns of a field line per toroidal turn. The toroidal angle
counts counter-clockwise seen from above. The poloidal angle counts clockwise about the magnetic axis
in the half-plane with ``R`` to the right and ``z`` up, so that (minor radius, poloidal angle,
toroidal angle) is right-handed. Both fields have ``\iota > 0`` with these angles.

The angle `θ` of [`flux_surface`](@ref) is not this poloidal angle. It labels the points of a surface
in the closed form of the surface, and each type defines its own.


## Derivation: Constant Rotational Transform

The formulas are those of the docstring: ``a = \sqrt{1 + \epsilon}``, ``b = \sqrt{1 - \epsilon}``,
``\Omega^2 = 1 - \tau_0^2``, ``s = x^2/a^2 + y^2/b^2``, ``g = 2z + \tau_0 s`` and
``F = \sqrt{s (2 - \Omega^2 s) - g^2}``.

### Vector Potential

The papers give the field and no vector potential. In the gauge ``A_z = 0`` the horizontal components
of ``\nabla \times \mathbf{A} = \mathbf{B}`` are
```math
\partial_z A_x = B_y = \frac{1}{s} \left( g y + \frac{b}{a} F x \right) , \qquad
\partial_z A_y = - B_x = - \frac{1}{s} \left( g x - \frac{a}{b} F y \right) .
```
At fixed ``x`` and ``y``, ``s`` is constant and ``dg = 2 \, dz``. With ``C^2 = s (2 - \Omega^2 s)``,
so that ``F = \sqrt{C^2 - g^2}``, the two integrals are
```math
\int g \, dz = \frac{g^2}{4} , \qquad
\int F \, dz = \frac{1}{4} \left( g F + C^2 \arctan \frac{g}{F} \right) .
```
Hence
```math
A_x = \frac{g^2}{4s} \, y + \beta \, \frac{b x}{a} + c_x (x,y) , \qquad
A_y = - \frac{g^2}{4s} \, x + \beta \, \frac{a y}{b} + c_y (x,y) , \qquad
\beta = \frac{1}{4} \left( \frac{g F}{s} + (2 - \Omega^2 s) \arctan \frac{g}{F} \right) .
```
The functions ``c_x`` and ``c_y`` follow from the vertical component. Take
``c_x = - \gamma(s) \, y`` and ``c_y = \gamma(s) \, x``, and ``\alpha = \gamma(s) - g^2 / (4s)``, so
that ``A_x = - \alpha y + \beta \, b x / a`` and ``A_y = \alpha x + \beta \, a y / b``. Both
``\alpha`` and ``\beta`` depend on ``x`` and ``y`` through ``s`` alone once ``z`` is fixed. Write
``' = \partial_s + \tau_0 \partial_g`` for that derivative. With ``\partial_x s = 2 x / a^2`` and
``\partial_y s = 2 y / b^2`` the terms with ``\beta'`` cancel,
```math
\frac{a y}{b} \, \frac{2 x}{a^2} \, \beta' - \frac{b x}{a} \, \frac{2 y}{b^2} \, \beta' = 0 ,
```
and those with ``\alpha`` give
```math
\partial_x A_y - \partial_y A_x = 2 \alpha + 2 s \, \alpha' = 2 \, (s \alpha)'
= 2 \, \frac{d (s \gamma)}{ds} - \tau_0 g .
```
The field has ``B_z = 1 - s - 2 \tau_0 z = 1 - \Omega^2 s - \tau_0 g``. So
``2 \, d(s \gamma) / ds = 1 - \Omega^2 s``, and the solution that is regular at ``s = 0`` is
``\gamma = \frac{1}{2} - \frac{1}{4} \Omega^2 s``. This is the ``\alpha`` of the docstring. Because
``\mathbf{B}`` is a curl, ``\nabla \cdot \mathbf{B} = 0``.

### Flux Surfaces and Field Lines

Let ``c`` be a complex number with ``|c| < \frac{1}{2}``, and
```math
q = c \, e^{-2 i \zeta} , \qquad
L^2 = \tfrac{1}{2} \left( 1 + \sqrt{1 - 4 |q|^2} \right) , \qquad
w = e^{i \zeta} \left( L + \frac{q}{L} \right) = L \, e^{i \zeta} + \frac{c}{L} \, e^{- i \zeta} ,
```
```math
x = \frac{a}{\Omega} \operatorname{Re} w , \qquad
y = \frac{b}{\Omega} \operatorname{Im} w , \qquad
z = \frac{\operatorname{Im} q}{\Omega} - \frac{\tau_0 |w|^2}{2 \Omega^2} .
```
``L^2`` is a root of ``l^2 - l + |q|^2 = 0``, so ``L^2 + |q|^2 / L^2 = 1`` and
``|w|^2 = 1 + 2 \operatorname{Re} q``. This gives the quantities of the field at the point,
```math
\Omega^2 s = |w|^2 = 1 + 2 \operatorname{Re} q , \qquad
\Omega g = 2 \operatorname{Im} q , \qquad
\Omega F = \sqrt{1 - 4 |q|^2} = 2 L^2 - 1 .
```

*The curve at fixed ``c`` is a field line with* ``\mathbf{B} = \Omega \, \partial_\zeta \mathbf{x}``.
Since ``L`` does not depend on ``\zeta``,
```math
\partial_\zeta w = i \, e^{i \zeta} \left( L - \frac{q}{L} \right)
= i w \, \frac{(L^2 - q)(L^2 + \bar{q})}{|L^2 + q|^2}
= i w \, \frac{(2 L^2 - 1) - 2 i \operatorname{Im} q}{|w|^2}
= w \, \frac{g + i F}{\Omega s} .
```
With ``w / \Omega = x/a + i y/b`` the real and the imaginary part are ``B_x / a`` and ``B_y / b``. For
the third component, ``\partial_\zeta q = - 2 i q`` and
``\partial_\zeta |w|^2 = 4 \operatorname{Im} q`` give
``\Omega \, \partial_\zeta z = - 2 \operatorname{Re} q - 2 \tau_0 \operatorname{Im} q / \Omega
= 1 - \Omega^2 s - \tau_0 g = B_z``.

*The curve closes after one toroidal turn and two poloidal turns.* The axis has
``c = - \frac{1}{2} \Omega^2 \epsilon``, as the next section shows, and ``c`` differs from it by
``\sqrt{\psi} \, e^{i \theta}``. At the toroidal position ``\zeta`` the field line is displaced from
the axis by ``\sqrt{\psi} \, e^{i (\theta - 2 \zeta)}`` in the plane of ``q``. There
``\operatorname{Re} q`` grows with ``R`` and ``\operatorname{Im} q`` with ``z``, so the displacement
turns clockwise, twice while ``\zeta`` goes once around counter-clockwise. Hence ``\iota = 2``.

### Force Balance, Flux Label and Pressure

``\mathbf{J} \times \mathbf{B} = (\mathbf{B} \cdot \nabla) \mathbf{B} - \nabla \frac{1}{2} |\mathbf{B}|^2``,
and ``\mathbf{B} = \Omega \, \partial_\zeta \mathbf{x}`` gives
``(\mathbf{B} \cdot \nabla) \mathbf{B} = \Omega^2 \, \partial_\zeta^2 \mathbf{x}``. On a field line
``x`` and ``y`` oscillate with the frequency 1, and ``z`` oscillates with the frequency 2 about
``z_0 = - \tau_0 / (2 \Omega^2)``. So
```math
\Omega^2 \, \partial_\zeta^2 \mathbf{x}
= - \Omega^2 \, \big( x , \, y , \, 4 (z - z_0) \big)^T = - \nabla Q , \qquad
Q = \tfrac{1}{2} \Omega^2 (x^2 + y^2 + 4 z^2) + 2 \tau_0 z ,
```
and ``\mathbf{J} \times \mathbf{B} = - \nabla E`` with ``E = Q + \frac{1}{2} |\mathbf{B}|^2``. The
field is in force balance with the pressure ``p = \mathrm{const} - E``.

``E`` is the energy of three oscillators, less the constant ``2 \Omega^2 z_0^2 = \tau_0^2 / (2 \Omega^2)``
from completing the square in ``z``. An oscillator with the frequency ``\nu`` and the amplitude ``r``
contributes ``\frac{1}{2} \Omega^2 \nu^2 r^2``. The squared amplitudes are
``a^2 (1 + 2 \operatorname{Re} c) / \Omega^2`` for ``x``,
``b^2 (1 - 2 \operatorname{Re} c) / \Omega^2`` for ``y``, and
``|c|^2 (1 / \Omega^2 + \tau_0^2 / \Omega^4) = |c|^2 / \Omega^4`` for ``z``. Therefore
```math
E = 1 + 2 \epsilon \operatorname{Re} c + \frac{2 |c|^2}{\Omega^2} - \frac{\tau_0^2}{2 \Omega^2}
= 1 - \frac{\tau_0^2}{2 \Omega^2} - \frac{\Omega^2 \epsilon^2}{2}
+ \frac{2}{\Omega^2} \left| c + \tfrac{1}{2} \Omega^2 \epsilon \right|^2 .
```
With the label ``\psi = |c + \frac{1}{2} \Omega^2 \epsilon|^2`` this is the formula for ``\psi`` in the
docstring, its surfaces are ``c = - \frac{1}{2} \Omega^2 \epsilon + \sqrt{\psi} \, e^{i \theta}``, and
the pressure that vanishes at ``\psi_b`` is ``p = 2 (\psi_b - \psi) / \Omega^2``.

*Limit of the surfaces.* ``F`` is real for ``|q| = |c| \le \frac{1}{2}``. The largest ``|c|`` on a
surface is ``\frac{1}{2} \Omega^2 \epsilon + \sqrt{\psi}``, so the surfaces end at
``\sqrt{\psi} = \frac{1}{2} (1 - \Omega^2 \epsilon)``.


## Derivation: Sheared Rotational Transform

### Complex Form and Real Form

With ``\omega = x + i y`` the papers write the field as
```math
B_x + i B_y = \frac{i \, e^{- i \lambda z} \sin \Xi}{2 K} , \qquad
\lambda B_z = \operatorname{Re} \left( e^{- i \lambda z} \cos \Xi \right) , \qquad
\Xi = \omega K + \frac{\pi}{2} - S + i \tau_1 , \qquad
K = \sqrt{\bar{\omega}^2 + \epsilon} .
```
The package evaluates it in real arithmetic. Let ``\omega K = P + i Q``. Its square is
``|\omega|^4 + \epsilon \omega^2 = u + i v`` with the ``u`` and ``v`` of the docstring, and the root
with ``P > 0`` is ``P = \sqrt{(M + u)/2}``, ``Q = v / (2P)`` with ``M = |u + i v| = P^2 + Q^2``. With
``q = Q + \tau_1`` and ``\xi = P - S``,
```math
\sin \Xi = \cos (\xi + i q) = \cos \xi \cosh q - i \sin \xi \sinh q , \qquad
\cos \Xi = - \sin (\xi + i q) = - \sin \xi \cosh q - i \cos \xi \sinh q .
```
The product ``i \, e^{- i \lambda z} \sin \Xi`` is ``c + i d`` with the ``c`` and ``d`` of the
docstring, and ``1/K = \omega (P - i Q) / M``. This gives the real form of the field.

### Vector Potential

``\mathbf{A} = (B_x, B_y, 0) / \lambda`` satisfies ``\nabla \times \mathbf{A} = \mathbf{B}``. Let
``W = B_x + i B_y``. The horizontal part of the curl, as a complex number, is
``i \, \partial_z W / \lambda = W``, because ``W`` depends on ``z`` through ``e^{- i \lambda z}``. The
vertical part is ``2 \operatorname{Im} (\partial_\omega W) / \lambda``. ``K`` depends on
``\bar{\omega}`` alone, so ``\partial_\omega \Xi = K`` and
``2 \, \partial_\omega W = i \, e^{- i \lambda z} \cos \Xi``, whose imaginary part is ``\lambda B_z``.

### Force Balance, Flux Label and Pressure

The same identity reads ``\nabla \times (B_x, B_y, 0) = \lambda \mathbf{B}``, so
``\mathbf{J} = \lambda \mathbf{B} + \nabla B_z \times \mathbf{e}_z`` and
```math
\mathbf{J} \times \mathbf{B} = (\mathbf{B} \cdot \nabla B_z) \, \mathbf{e}_z - B_z \nabla B_z .
```
For a real function ``f``, ``B_x \partial_x f + B_y \partial_y f = 2 \operatorname{Re} (W \partial_\omega f)``.
Take ``f = \lambda B_z``, and use ``\partial_\omega \bar{\Xi} = |\omega|^2 / \bar{K}``:
```math
2 \operatorname{Re} (W \partial_\omega f)
= 2 \operatorname{Re} \left[ - \frac{i}{4} \left( e^{- 2 i \lambda z} \sin^2 \Xi
+ |\sin \Xi|^2 \frac{|\omega|^2}{|K|^2} \right) \right]
= \tfrac{1}{2} \operatorname{Im} \left( e^{- 2 i \lambda z} \sin^2 \Xi \right) .
```
The vertical part is
``B_z \, \partial_z f = \frac{1}{2} \operatorname{Im} \big( e^{- 2 i \lambda z} \cos^2 \Xi \big)``.
The sum is ``\mathbf{B} \cdot \nabla (\lambda B_z) = - \frac{1}{2} \sin 2 \lambda z``, hence
```math
\mathbf{J} \times \mathbf{B} = - \frac{\sin 2 \lambda z}{2 \lambda} \, \mathbf{e}_z - B_z \nabla B_z
= - \frac{1}{\lambda^2} \nabla \psi , \qquad
\psi = \tfrac{1}{2} \left( \sin^2 \lambda z + (\lambda B_z)^2 \right) .
```
So ``p = (\psi_b - \psi) / \lambda^2``, and ``\mathbf{B} \cdot \nabla \psi = 0`` follows from
``\mathbf{B} \cdot (\mathbf{J} \times \mathbf{B}) = 0``.

### Flux Surfaces

With ``k = \sqrt{2 \psi}``, the surface is ``\sin \lambda z = - k \sin \theta``,
``\lambda B_z = k \cos \theta``. With ``c_1 = \cos \lambda z \cosh q`` and
``c_2 = \sin \lambda z \sinh q`` the second equation reads
```math
c_1 \sin \xi + c_2 \cos \xi = \sqrt{c_1^2 + c_2^2} \, \sin \left( \xi + \arctan \frac{c_2}{c_1} \right)
= - k \cos \theta ,
```
so ``P = \sigma`` with
```math
\sigma = S - \arcsin \frac{k \cos \theta}{\sqrt{c_1^2 + c_2^2}} - \arctan \frac{c_2}{c_1}
= S - \arctan \frac{k \cos \theta}{\sqrt{1 - k^2 + \sinh^2 q}} - \arctan (\tan \lambda z \tanh q) .
```
The second form uses ``c_1^2 + c_2^2 = \cos^2 \lambda z + \sinh^2 q`` and is the one in the code,
because its argument cannot leave the domain of the function by rounding. The point with ``P = \sigma``
and ``Q = \frac{1}{2} \epsilon \sin 2 \zeta`` is
```math
x = \sqrt{\tfrac{1}{2} (H - \epsilon)} \, \cos \zeta , \qquad
y = \sqrt{\tfrac{1}{2} (H + \epsilon)} \, \sin \zeta , \qquad
H = \sqrt{4 \sigma^2 + \epsilon^2} ,
```
because then ``v = 2 \epsilon x y = \epsilon \sigma \sin 2 \zeta = 2 P Q`` and, with
``x^2 + y^2 = \frac{1}{2} (H - \epsilon \cos 2 \zeta)`` and
``x^2 - y^2 = \frac{1}{2} (H \cos 2 \zeta - \epsilon)``, also ``u = \sigma^2 - Q^2``.

*Limit of the surfaces.* ``\xi = \sigma - S`` satisfies ``|\xi| \le \arcsin k``. From
``(\alpha \cosh q + \beta \sinh q)^2 \ge \alpha^2 - \beta^2`` with
``\alpha = \cos \lambda z \sin \xi`` and ``\beta = \sin \lambda z \cos \xi``,
```math
k^2 = \sin^2 \lambda z + (\lambda B_z)^2
\ge \sin^2 \lambda z + \cos^2 \lambda z \sin^2 \xi - \sin^2 \lambda z \cos^2 \xi = \sin^2 \xi .
```
For ``k \to 0`` the ``\xi`` of the surface goes to 0, and it is continuous in ``k``. Because
``|\sin \xi| \le k < 1``, it never reaches ``\pm \pi / 2``, and ``|\xi| \le \arcsin k`` follows.
So ``S > \arcsin k`` is sufficient for ``\sigma > 0`` on the whole surface, which keeps it away from
the branch cut ``P = 0``.

### Rotational Transform

Along a field line, parametrised by ``\dot{\mathbf{x}} = \mathbf{B}``, let
``\rho = |\omega|^2 / |K|^2``. Then ``\partial_\omega (\omega K) = K`` and
``\partial_{\bar{\omega}} (\omega K) = |\omega|^2 / K`` give
```math
\dot{P} + i \dot{Q} = W K + \bar{W} \, \frac{|\omega|^2}{K}
= \tfrac{1}{2} (c + i d) + \tfrac{1}{2} \rho \, (c - i d) .
```
On the surface ``|\omega|^4 = \frac{1}{4} (H - \epsilon \cos 2\zeta)^2`` and
``|\omega|^2 |K|^2 = M = \frac{1}{4} (H^2 - \epsilon^2 \cos^2 2\zeta)``, so
``\rho = (H - \epsilon \cos 2\zeta) / (H + \epsilon \cos 2\zeta)``. With
``\dot{Q} = \epsilon \cos 2\zeta \, \dot{\zeta}``,
```math
\dot{\sigma} = \frac{H \, c}{H + \epsilon \cos 2 \zeta} , \qquad
\dot{\zeta} = \frac{d}{H + \epsilon \cos 2 \zeta} .
```
On the surface ``d = \sqrt{c_1^2 + c_2^2 - k^2 \cos^2 \theta} = \sqrt{\cosh^2 q - k^2}``, and from
``c^2 + d^2 = |\sin \Xi|^2 = \cos^2 \xi + \sinh^2 q`` follows ``c^2 = k^2 - \sin^2 \xi``. In the
parameter ``\tau`` with ``d\tau = dt / (H + \epsilon \cos 2\zeta)`` the two motions separate:
```math
\frac{d \sigma}{d \tau} = \pm H(\sigma) \sqrt{k^2 - \sin^2 (\sigma - S)} , \qquad
\frac{d \zeta}{d \tau} = \sqrt{\cosh^2 \left( \tfrac{1}{2} \epsilon \sin 2 \zeta + \tau_1 \right) - k^2} .
```
``\sigma`` oscillates between ``S - \arcsin k`` and ``S + \arcsin k``, and one period is one poloidal
turn. With the substitution
```math
\sigma = \sigma_0 (\chi) = S + \arcsin \frac{k \cos \chi}{\sqrt{1 - k^2 \sin^2 \chi}}
= S + \arctan \frac{k \cos \chi}{\sqrt{1 - k^2}}
```
its period in ``\tau`` is
``\int_0^{2\pi} \big( 4 \sigma_0^2 + \epsilon^2 \big)^{-1/2} \big( 1 - k^2 \sin^2 \chi \big)^{-1/2} d\chi``.
The ratio of the time of a toroidal turn to this period is, with the mean value
``\langle \cdot \rangle`` over one period of the angle,
```math
\iota (\psi) = \frac{ \left\langle \left( \cosh^2 (\frac{1}{2} \epsilon \sin 2 \zeta + \tau_1) - k^2 \right)^{-1/2} \right\rangle_\zeta }
{ \left\langle \left( 4 \sigma_0^2 + \epsilon^2 \right)^{-1/2} \left( 1 - k^2 \sin^2 \chi \right)^{-1/2} \right\rangle_\chi } .
```
The sign is positive: ``\zeta`` increases along ``\mathbf{B}``, which is counter-clockwise seen from
above. From ``\dot{z} = B_z``, ``\sin \lambda z = - k \sin \theta`` and ``\lambda B_z = k \cos \theta``
follows ``\dot{\theta} = - \cos \lambda z < 0``. To first order in ``k`` and for ``q = 0`` the
displacement from the axis is proportional to ``- \cos \theta`` in ``R`` and ``- \sin \theta`` in
``z``, so a decreasing ``\theta`` is a clockwise turn.

Two limits serve as checks. On the axis ``k = 0`` and
``\iota = \sqrt{4 S^2 + \epsilon^2} \, \big\langle 1 / \cosh (\frac{1}{2} \epsilon \sin 2 \zeta + \tau_1) \big\rangle_\zeta``,
which for ``\epsilon = 0`` is ``2 S / \cosh \tau_1``:

```@example exact3d
ι = rotational_transform(0, ShearedTransformEquilibrium(0.0, 3.0, 3.5, 0.7, 0.1))

@assert ι ≈ 6 / cosh(0.7) # hide
(ι, 6 / cosh(0.7))
```

### Convergence of the Integrals

Both integrands have the period ``2 \pi``, the toroidal one in ``u = 2 \zeta``, and are analytic in a
strip ``|\operatorname{Im}| < \delta`` about the real axis. The trapezoidal rule with ``n`` points
integrates every Fourier mode exactly but those whose number is a nonzero multiple of ``n``. The
coefficient of the mode ``m`` is ``O(e^{-|m| \delta'})`` for every ``\delta' < \delta``, so the error is
``O(e^{-n \delta'})``. The code computes ``\delta`` from the singularities of the integrands, and ``n``
from ``\delta``.

*Toroidal integrand.* ``\cosh^2 q - k^2 = \sinh^2 q + k'^2`` with ``k' = \sqrt{1 - k^2}`` is zero only
where ``|\operatorname{Im} q| \ge \arcsin k'``. For ``q = \frac{1}{2} \epsilon \sin u + \tau_1``,
```math
|\operatorname{Im} q| = \tfrac{1}{2} \epsilon \, |\cos (\operatorname{Re} u) \sinh (\operatorname{Im} u)|
\le \tfrac{1}{2} \epsilon \sinh |\operatorname{Im} u| ,
```
so there is no singularity for ``|\operatorname{Im} u| < \delta`` with
``\sinh \delta = 2 \arcsin (k') / \epsilon``. This width holds for every ``\tau_1``.

*Poloidal integrand.* ``1 - k^2 \sin^2 \chi = k'^2 + k^2 \cos^2 \chi`` is zero at
``\cos \chi = \pm i k' / k``, which gives ``\sinh \delta = k' / k``. This is also where the arctangent
in ``\sigma_0`` has its branch points. ``4 \sigma_0^2 + \epsilon^2`` is zero at
``\sigma_0 = \pm \frac{1}{2} i \epsilon``, that is
```math
\arctan \frac{k \cos \chi}{k'} = - S \pm \tfrac{1}{2} i \epsilon , \qquad
\cos \chi = - \frac{k'}{k} \tan \left( S \mp \tfrac{1}{2} i \epsilon \right) .
```
The real part of the arctangent is between ``- \pi / 2`` and ``\pi / 2``, so this zero exists for
``S < \pi / 2`` only. ``\delta`` is the smaller one of the two distances from the real axis.

*Number of points.* The code takes ``n \ge \ln (4 / \varepsilon) / \delta`` with the unit
``\varepsilon`` of the number type. In a scan of 20000 random parameter sets, which
`scripts/scan_rotational_transform_quadrature.jl` repeats, the relative error of either mean value was
at most ``4 e^{-n \delta}``, so the error is of the order of the rounding. The strips shrink
next to ``\psi = 1/2``, where ``k' \to 0``, and for a large ``\epsilon``. There the integrands have
narrow peaks, ``n`` grows, and the code throws an error for ``n \ge 2^{20}``.

The code does not compare two grids instead, because their agreement is no evidence. For
``\epsilon = 400``, ``S = 7/2``, ``\tau_1 = - 100 \sin (\pi / 16)`` and ``\psi = 1/10`` the rules with 32
and with 64 points for ``\zeta`` miss every peak of the toroidal integrand. They agree on
``\iota \approx 3.2 \cdot 10^{-7}``, and the value is ``2.00996``.


## What is Proved, Measured and Assumed

| statement | status | label in the theory note |
|:--|:--|:--|
| force balance of the first field for ``\tau_0 = 0`` | proved above | `prop:exact` |
| nested surfaces of the first field for ``\tau_0 = 0`` | proved above | `cor:witness` |
| vector potential of the first field, and everything with ``\tau_0 \neq 0`` | proved above | none |
| vector potential of the second field | proved above | `prop:sheared` |
| force balance, surfaces and ``\iota`` of the second field | proved above | none |
| field, label, pressure and surfaces in the code | compared with the formulas of the papers in the test suite | |
| ``\iota`` and its sign | measured on traced field lines in the test suite | |
| geometric convergence of the two integrals, and the strips | proved above | none |
| the factor 4 in the error of the integrals | measured | none |
| different ``(\psi, \theta, \zeta)`` with ``\psi > 0`` and both angles in ``[0, 2\pi)`` give different points of the first field | assumed here; the inverse map is in arXiv:2609.26742 | |

The theory note is the LaTeX note with the derivations for the equilibrium codes that use these
fields as reference solutions. It is not public.
