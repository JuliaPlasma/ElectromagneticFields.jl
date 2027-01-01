
#
# Axisymmetric Solov'ev equilibra in (R/R₀,Z/R₀,ϕ) coordinates.
# Based on Cerfon & Freidberg, Physics of Plasmas 17, 032502, 2010,
#       and Freidberg, Ideal Magnetohydrodynamics, 2014.
#
# The ψᵢ below are the homogeneous solutions of the Grad-Shafranov equation. The constructors
# impose the geometric boundary conditions on them symbolically and solve the resulting dense
# linear system for the coefficients c.
#

function ψ₀(x::AbstractVector{T}, a) where {T <: Number}
    x[1]^4 / 8 + a * (x[1]^2 * NaNMath.log(x[1]) / 2 - x[1]^4 / 8)
end

function ψ₁(x::AbstractVector{T}) where {T <: Number}
    one(T)
end

function ψ₂(x::AbstractVector{T}) where {T <: Number}
    x[1]^2
end

function ψ₃(x::AbstractVector{T}) where {T <: Number}
    x[2]^2 - x[1]^2 * NaNMath.log(x[1])
end

function ψ₄(x::AbstractVector{T}) where {T <: Number}
    x[1]^4 - 4 * x[1]^2 * x[2]^2
end

function ψ₅(x::AbstractVector{T}) where {T <: Number}
    2 * x[2]^4 - 9 * x[2]^2 * x[1]^2 + 3 * x[1]^4 * NaNMath.log(x[1]) -
    12 * x[1]^2 * x[2]^2 * NaNMath.log(x[1])
end

function ψ₆(x::AbstractVector{T}) where {T <: Number}
    x[1]^6 - 12 * x[1]^4 * x[2]^2 + 8 * x[1]^2 * x[2]^4
end

function ψ₇(x::AbstractVector{T}) where {T <: Number}
    8 * x[2]^6 - 140 * x[2]^4 * x[1]^2 + 75 * x[2]^2 * x[1]^4 -
    15 * x[1]^6 * NaNMath.log(x[1]) +
    180 * x[1]^4 * x[2]^2 * NaNMath.log(x[1]) - 120 * x[1]^2 * x[2]^4 * NaNMath.log(x[1])
end

function ψ₈(x::AbstractVector{T}) where {T <: Number}
    x[2]
end

function ψ₉(x::AbstractVector{T}) where {T <: Number}
    x[2] * x[1]^2
end

function ψ₁₀(x::AbstractVector{T}) where {T <: Number}
    x[2]^3 - 3 * x[2] * x[1]^2 * NaNMath.log(x[1])
end

function ψ₁₁(x::AbstractVector{T}) where {T <: Number}
    3 * x[2] * x[1]^4 - 4 * x[2]^3 * x[1]^2
end

function ψ₁₂(x::AbstractVector{T}) where {T <: Number}
    8 * x[2]^5 - 45 * x[2] * x[1]^4 - 80 * x[2]^3 * x[1]^2 * NaNMath.log(x[1]) +
    60 * x[2] * x[1]^4 * NaNMath.log(x[1])
end

# ψ for the 7 coefficients of an equilibrium with up-down symmetry, or for the 12 of one without it.
function _solovev_flux(x, α, c)
    ψ = (ψ₀(x, α) + c[1] * ψ₁(x)
         + c[2] * ψ₂(x)
         + c[3] * ψ₃(x)
         + c[4] * ψ₄(x)
         + c[5] * ψ₅(x)
         + c[6] * ψ₆(x)
         + c[7] * ψ₇(x))
    length(c) == 7 && return ψ
    (ψ + c[8] * ψ₈(x)
     + c[9] * ψ₉(x)
     + c[10] * ψ₁₀(x)
     + c[11] * ψ₁₁(x)
     + c[12] * ψ₁₂(x))
end

# Evaluate a symbolic expression at a point, as a Float.
#
# `substitute` folds arithmetic but not `log`, so a substituted expression still carries an
# unevaluated `NaNMath.log(1.32)` and cannot be converted to a number. Building a function of the
# variables and calling it evaluates the whole expression, and it is the machinery this package
# already emits its field code with, applied one step earlier.
function _solovev_eval(expr, pairs...)
    f = Symbolics.build_function(expr, map(first, pairs)...; expression = Val{false})
    f(map(last, pairs)...)
end

# ∂ⁿ/∂vⁿ. `Symbolics.derivative` takes no order argument, so apply it n times.
function _solovev_derivative(expr, v, n::Int = 1)
    for _ in 1:n
        expr = Symbolics.derivative(expr, v)
    end
    expr
end

@doc raw"""
Axisymmetric Solov'ev equilibra in (R/R₀,Z/R₀,ϕ) coordinates.
Based on Cerfon & Freidberg, Physics of Plasmas 17, 032502, 2010,
    and Freidberg, Ideal Magnetohydrodynamics, 2014.

The covariant components of the vector potential are given by
```math
A (x, y, \phi) = \left( \frac{B_0 R_0}{2} \, \frac{y}{x} + \frac{R_0}{x} \int_0^y \left( F(\psi(x,s)) - B_0 \right) ds , \, - \frac{B_0 R_0}{2} \, \ln x , \, \psi(x,y) \right)^T ,
```

with $x = R/R_0$ and $y = Z/R_0$, and with the covariant toroidal field
```math
F (\psi) = \pm \sqrt{B_0^2 - \frac{2 \alpha}{R_0^2} \, \psi} ,
```

which has the sign of $B_0$ and is `NaN` where the root has no real value. The integral is zero for
$\alpha = 0$. Otherwise a Gauss-Legendre rule with 32 nodes in double precision evaluates it, so $A_1$
and its derivatives with respect to $x$ alone have at most the accuracy of `Float64`, in `BigFloat`
too. $\partial_y A_1$ and the magnetic field contain no quadrature.

The normalised poloidal flux $\psi$ is given by
```math
\psi (x,y) = \psi_0 + \sum \limits_{i=1}^{7} c_i \psi_i (x,y) ,
```

with
```math
\begin{aligned}
\psi_{0} &= \frac{x^4}{8} + \alpha \left( \frac{1}{2} x^2 \, \ln x - \frac{x^4}{8} \right) , \\
\psi_{1} &= 1 , \\
\psi_{2} &= x^2 , \\
\psi_{3} &= y^2 - x^2 \, \ln x , \\
\psi_{4} &= x^4 - 4 x^2 y^2 , \\
\psi_{5} &= 2 y^4 - 9 y^2 x^2 + 3 x^4 \, \ln x - 12 x^2 y^2 \, \ln x , \\
\psi_{6} &= x^6 - 12 x^4 y^2 + 8 x^2 y^4 , \\
\psi_{7} &= 8 y^6 - 140 y^4 x^2 + 75 y^2 x^4 - 15 x^6 \, \ln x + 180 x^4 y^2 \, \ln x - 120 x^2 y^4 \, \ln x .
\end{aligned}
```

This formula describes exact solutions of the Grad-Shafranov equation with up-down symmetry.
The constants $c_i$ are determined from boundary constraints on $\psi$, that are derived from
the following analytic model for a smooth, elongated "D" shaped cross section:
```math
\begin{aligned}
x &= 1 + \epsilon \, \cos (\tau + \delta_0 \, \sin \tau) , \\
y &= \epsilon \kappa \, \sin (\tau) ,
\end{aligned}
```
where $0 \leq \tau < 2 \pi$, $\epsilon = a / R_0$ is the inverse aspect ratio, $\kappa$ the elongation,
and $\sin \delta_0 = \delta$ is the triangularity.

Defining three test points, namely
- the high point $(1 - \delta \epsilon, \kappa \epsilon)$,
- the inner equatorial point $(1 - \epsilon, 0)$,
- and the outer equatorial point $(1 + \epsilon, 0)$,

the following geometric constraints can be posed on the solution:
```math
\begin{aligned}
\psi (1 + \epsilon, 0) &= 0 , \\
\psi (1 - \epsilon, 0) &= 0 , \\
\psi (1 - \delta \epsilon, \kappa \epsilon) &= 0 , \\
\psi_{x} (1 - \delta \epsilon, \kappa \epsilon) &= 0 , \\
\psi_{yy} (1 + \epsilon, 0) &= - N_1 \psi_{x} (1 + \epsilon, 0) , \\
\psi_{yy} (1 - \epsilon, 0) &= - N_2 \psi_{x} (1 - \epsilon, 0) , \\
\psi_{xx} (1 - \delta \epsilon, \kappa \epsilon) &= - N_3 \psi_y (1 - \delta \epsilon, \kappa \epsilon) .
\end{aligned}
```

The first three equations define the three test points, the fourth equations enforces the high
point to be a maximum, and the last three equations define the curvature at the test points.

The coefficients $N_j$ can be found from the analytic model cross section as
```math
\begin{aligned}
N_1 &= \left[ \frac{d^2 x}{dy^2} \right]_{\tau = 0}     = - \frac{(1 + \delta_0)^2}{\epsilon \kappa^2} , \\
N_2 &= \left[ \frac{d^2 x}{dy^2} \right]_{\tau = \pi}   = \hphantom{-} \frac{(1 - \delta_0)^2}{\epsilon \kappa^2} , \\
N_3 &= \left[ \frac{d^2 x}{dy^2} \right]_{\tau = \pi/2} = - \frac{\kappa}{\epsilon \, \cos^2 \delta_0} .
\end{aligned}
```

For a given value of the constant $a$ above conditions reduce to a set of seven linear
inhomogeneous algebraic equations for the unknown $c_i$, which can easily be solved.


Parameters:
* `R₀`: position of magnetic axis
* `B₀`: covariant toroidal field at the plasma boundary
* `ϵ`:  inverse aspect ratio
* `κ`:  elongation
* `δ`:  triangularity
* `α`:  free constant, determined to match a given beta value

[`flux_label`](@ref) is ``\psi``, and [`boundary_label`](@ref) is 0. The angle `θ` of
[`flux_surface`](@ref) is the clockwise angle about the magnetic axis in the plane ``(x, y)``, and
`ζ` is the toroidal angle ``\phi``. [`pressure`](@ref) is ``- (1 - \alpha) \, \psi / R_0^4``, in units
with ``\mu_0 = 1``.

``\psi`` is defined for ``x > 0`` only. A flux surface that reaches ``x = 0`` is open there, and
[`flux_surface`](@ref) throws an `ArgumentError` for each angle `θ` at which it has no point. The
boundary ``\psi = 0`` of [`SolovevEquilibriumFRC`](@ref) is such a surface. The surfaces of that
equilibrium are closed for ``\psi`` below about ``-2.376 \cdot 10^{-4}``, the smallest limit of
``\psi`` for ``x \to 0``.

[`SolovevEquilibriumITER`](@ref), [`SolovevEquilibriumNSTX`](@ref) and
[`SolovevEquilibriumFRC`](@ref) return this equilibrium with published parameters.
"""
struct SolovevEquilibrium{T <: Number} <: AbstractSolovevEquilibrium
    name::String
    R₀::T
    B₀::T
    ϵ::T
    κ::T
    δ::T
    α::T
    c::Vector{T}

    function SolovevEquilibrium{T}(
            R₀::T, B₀::T, ϵ::T, κ::T, δ::T, α::T, c::Vector{T}) where {T <: Number}
        new("Solovev Equilibrium", R₀, B₀, ϵ, κ, δ, α, c)
    end
end

function SolovevEquilibrium(R₀::T, B₀::T, ϵ::T, κ::T, δ::T, α::T) where {T <: Number}
    n = 7
    A = zeros(T, n, n + 1)

    Symbolics.@variables x₁ x₂ x₃
    x = [x₁, x₂, x₃]
    ψ = [ψ₁(x), ψ₂(x), ψ₃(x), ψ₄(x), ψ₅(x), ψ₆(x), ψ₇(x), -ψ₀(x, α)]

    for i in axes(A, 2)
        A[1, i] = _solovev_eval(ψ[i], x[1] => 1 + ϵ, x[2] => 0)
        A[2, i] = _solovev_eval(ψ[i], x[1] => 1 - ϵ, x[2] => 0)
        A[3, i] = _solovev_eval(ψ[i], x[1] => 1 - δ * ϵ, x[2] => κ * ϵ)
        A[4, i] = _solovev_eval(
            _solovev_derivative(ψ[i], x[1]), x[1] => 1 - δ * ϵ, x[2] => κ * ϵ)
        A[5, i] = _solovev_eval(_solovev_derivative(ψ[i], x[2], 2),
            x[1] => 1 + ϵ, x[2] => 0) -
                  (1 + asin(δ))^2 / (ϵ * κ^2) *
                  _solovev_eval(_solovev_derivative(ψ[i], x[1]), x[1] => 1 + ϵ, x[2] => 0)
        A[6, i] = _solovev_eval(_solovev_derivative(ψ[i], x[2], 2),
            x[1] => 1 - ϵ, x[2] => 0) +
                  (1 - asin(δ))^2 / (ϵ * κ^2) *
                  _solovev_eval(_solovev_derivative(ψ[i], x[1]), x[1] => 1 - ϵ, x[2] => 0)
        A[7, i] = _solovev_eval(_solovev_derivative(ψ[i], x[1], 2),
            x[1] => 1 - δ * ϵ, x[2] => κ * ϵ) -
                  κ / (ϵ * (1 - δ^2)) *
                  _solovev_eval(_solovev_derivative(ψ[i], x[2]),
            x[1] => 1 - δ * ϵ, x[2] => κ * ϵ)
    end

    c = A[1:n, 1:n] \ A[1:n, n + 1]

    SolovevEquilibrium{T}(R₀, B₀, ϵ, κ, δ, α, c)
end

"[`SolovevEquilibrium`](@ref) with ITER's parameters."
SolovevEquilibriumITER() = SolovevEquilibrium(6.2, 5.3, 0.32, 1.7, 0.33, -0.155)
# SolovevEquilibriumTFTR() = SolovevEquilibrium(2.5, 5.6, 0.345, 1.0, 0.0,  )
# SolovevEquilibriumJET()  = SolovevEquilibrium(3.0, 3.6, 0.333, 1.7, 0.25, )
"[`SolovevEquilibrium`](@ref) with NSTX's parameters."
SolovevEquilibriumNSTX() = SolovevEquilibrium(0.85, 0.30, 0.78, 2.00, 0.35, 1.0)
# SolovevEquilibriumMAST() = SolovevEquilibrium(0.85, 0.52, 0.77, 2.45, 0.50,  )
# Cerfon & Freidberg, Sec. VIII: an FRC "is very elongated (i.e. κ ~ 10) and has zero toroidal field
# (i.e. B₀ = 0) implying that A = 0", approximated by their first method with ϵ = 0.99 and δ = 0.7.
# `B₀ = 0` is the physics — the toroidal field is absent and A₃ = ψ carries the poloidal field alone.
# `R₀` is the major radius the paper normalises with (R = R₀x, Z = R₀y), so it cannot be zero: it
# enters the metric as g₁₁ = g₂₂ = R₀². One is the natural choice in these normalised coordinates.
"[`SolovevEquilibrium`](@ref) approximating a field-reversed configuration."
SolovevEquilibriumFRC() = SolovevEquilibrium(1.0, 0.0, 0.99, 10.0, 0.7, 0.0)
# Their second method, ϵ = 1 and δ = 1, needs the half-ellipse constraints of their Eqs. (23)–(25)
# rather than the seven above — with ϵ = 1 the inner equatorial point falls on x₁ = 0 and log(x₁)
# diverges — so it stays out until those are implemented.
# SolovevEquilibriumFRC2() = SolovevEquilibrium(1.0, 0.0, 1.00, 10., 1.0, 0.0)

function Base.show(io::IO, equ::SolovevEquilibrium)
    print(io, "SolovevEquilibrium Equilibrium with\n")
    print(io, "  R₀ = ", equ.R₀, "\n")
    print(io, "  B₀ = ", equ.B₀, "\n")
    print(io, "  ϵ  = ", equ.ϵ, "\n")
    print(io, "  κ  = ", equ.κ, "\n")
    print(io, "  δ  = ", equ.δ, "\n")
    print(io, "  α  = ", equ.α)
end

A₃(x::AbstractVector{<:Number}, equ::SolovevEquilibrium) = _solovev_flux(x, equ.α, equ.c)

# ψ is symmetric about the midplane and has one minimum on it inside the plasma, which a
# golden-section search finds. ψ is flat at its minimum, so √eps is the accuracy that it determines.
function magnetic_axis(ζ::Real, equ::SolovevEquilibrium)
    ψ(x) = flux_label(SVector(x, zero(x), zero(x)), equ)
    lo, hi = 1 - equ.ϵ, 1 + equ.ϵ
    ratio = (sqrt(oftype(lo, 5)) - 1) / 2
    while hi - lo > sqrt(eps(hi))
        left, right = hi - ratio * (hi - lo), lo + ratio * (hi - lo)
        ψ(left) < ψ(right) ? (hi = right) : (lo = left)
    end
    [(lo + hi) / 2, zero(lo), ζ]
end

function _open_flux_surface(ψ)
    throw(ArgumentError("the flux surface with the label $ψ is not closed"))
end

# The point is the first one on the ray from the axis in the direction θ where ψ reaches the label:
# steps of ϵ/100 bracket it, and bisection finds it. ψ is NaN for x ≤ 0, and a comparison with NaN is
# false, so the search treats such a point as one beyond the surface. On a ray that reaches x = 0
# before the label, the bisection ends at x = 0 and the label at `hi` is NaN. That test comes after the
# bisection, because the first bracket of a closed surface can hold both the surface and x = 0.
function flux_surface(ψ::Real, θ::Real, ζ::Real, equ::SolovevEquilibrium)
    x₀, y₀, _ = magnetic_axis(ζ, equ)
    label(r) = flux_label(SVector(x₀ + r * cos(θ), y₀ - r * sin(θ), zero(r)), equ)
    label(zero(x₀)) ≤ ψ ≤ boundary_label(equ) || _no_flux_surface(ψ, equ)

    Δr = equ.ϵ / 100
    lo, hi = zero(Δr), Δr
    while label(hi) < ψ
        lo, hi = hi, hi + Δr
        # The plasma fits into a box with the sides 2ϵ and 2ϵκ.
        hi > 4 * equ.ϵ * max(1, equ.κ) && _open_flux_surface(ψ)
    end
    for _ in 1:precision(lo)
        mid = (lo + hi) / 2
        label(mid) < ψ ? (lo = mid) : (hi = mid)
    end
    isnan(label(hi)) && _open_flux_surface(ψ)
    r = (lo + hi) / 2
    [x₀ + r * cos(θ), y₀ - r * sin(θ), ζ]
end

@doc raw"""
Axisymmetric Solov'ev equilibra with X-point in (R/R₀,Z/R₀,phi) coordinates.
Based on Cerfon & Freidberg, Physics of Plasmas 17, 032502, 2010,
    and Freidberg, Ideal Magnetohydrodynamics, 2014.

The covariant components of the vector potential are given by
```math
A (x, y, \phi) = \left( \frac{B_0 R_0}{2} \, \frac{y}{x} + \frac{R_0}{x} \int_0^y \left( F(\psi(x,s)) - B_0 \right) ds , \, - \frac{B_0 R_0}{2} \, \ln x , \, \psi(x,y) \right)^T ,
```

with $x = R/R_0$ and $y = Z/R_0$, and with the covariant toroidal field
```math
F (\psi) = \pm \sqrt{B_0^2 - \frac{2 \alpha}{R_0^2} \, \psi} ,
```

which has the sign of $B_0$ and is `NaN` where the root has no real value. The integral is zero for
$\alpha = 0$. Otherwise a Gauss-Legendre rule with 32 nodes in double precision evaluates it, so $A_1$
and its derivatives with respect to $x$ alone have at most the accuracy of `Float64`, in `BigFloat`
too. $\partial_y A_1$ and the magnetic field contain no quadrature.

The normalised poloidal flux $\psi$ is given by
```math
\psi (x,y) = \psi_0 + \sum \limits_{i=1}^{12} c_i \psi_i (x,y) ,
```

with
```math
\begin{aligned}
\psi_{0}  &= \frac{x^4}{8} + \alpha \left( \frac{1}{2} x^2 \, \ln x - \frac{x^4}{8} \right) , \\
\psi_{1}  &= 1 , \\
\psi_{2}  &= x^2 , \\
\psi_{3}  &= y^2 - x^2 \, \ln x , \\
\psi_{4}  &= x^4 - 4 x^2 y^2 , \\
\psi_{5}  &= 2 y^4 - 9 y^2 x^2 + 3 x^4 \, \ln x - 12 x^2 y^2 \, \ln x , \\
\psi_{6}  &= x^6 - 12 x^4 y^2 + 8 x^2 y^4 , \\
\psi_{7}  &= 8 y^6 - 140 y^4 x^2 + 75 y^2 x^4 - 15 x^6 \, \ln x + 180 x^4 y^2 \, \ln x - 120 x^2 y^4 \, \ln x , \\
\psi_{8}  &= y , \\
\psi_{9}  &= y x^2 , \\
\psi_{10} &= y^3 - 3 y x^2 \, \ln x , \\
\psi_{11} &= 3 y x^4 - 4 y^3 x^2 , \\
\psi_{12} &= 8 y^5 - 45 y x^4 - 80 y^3 x^2 \, \ln x + 60 y x^4 \, \ln x .
\end{aligned}
```

This formula describes exact solutions of the Grad-Shafranov equation with up-down asymmetry.
The constants $c_i$ are determined from boundary constraints on $\psi$, that are derived from
the following analytic model for a smooth, elongated "D" shaped cross section:
```math
\begin{aligned}
x &= 1 + \epsilon \, \cos (\tau + \arcsin \delta \, \sin \tau) , \\
y &= \epsilon \kappa \, \sin (\tau) ,
\end{aligned}
```
where $0 \leq \tau < 2 \pi$, $\epsilon = a / R_0$ is the inverse aspect ratio, $\kappa$ the elongation,
and $\sin \delta_0 = \delta$ is the triangularity.

Defining four test points, namely
- the high point $(1 - \delta \epsilon, \kappa \epsilon)$,
- the inner equatorial point $(1 - \epsilon, 0)$,
- and the outer equatorial point $(1 + \epsilon, 0)$,
- the position of the X-point $(x_{\mathrm{sep}}, y_{\mathrm{sep}})$,

the following geometric constraints can be posed on the solution:
```math
\begin{aligned}
\psi (1 + \epsilon, 0) &= 0 , \\
\psi (1 - \epsilon, 0) &= 0 , \\
\psi (1 - \delta \epsilon, \kappa \epsilon) &= 0 , \\
\psi (x_{\mathrm{sep}}, y_{\mathrm{sep}}) &= 0 , \\
\psi_{y} (1 + \epsilon, 0) &= 0 , \\
\psi_{y} (1 - \epsilon, 0) &= 0 , \\
\psi_{x} (1 - \delta \epsilon, \kappa \epsilon) &= 0 , \\
\psi_{x} (x_{\mathrm{sep}}, y_{\mathrm{sep}}) &= 0 , \\
\psi_{y} (x_{\mathrm{sep}}, y_{\mathrm{sep}}) &= 0 , \\
\psi_{yy} (1 + \epsilon, 0) &= - N_1 \psi_{x} (1 + \epsilon, 0) , \\
\psi_{yy} (1 - \epsilon, 0) &= - N_2 \psi_{x} (1 - \epsilon, 0) , \\
\psi_{xx} (1 - \delta \epsilon, \kappa \epsilon) &= - N_3 \psi_y (1 - \delta \epsilon, \kappa \epsilon) .
\end{aligned}
```

The first four equations define the four test points, the fifth and sixth equations define the up-down
symmetry, the seventh equations enforces the high point to be a maximum, the eighth and ninth eqaution
set the $x$- and $y$-components of the magnetic field at the X-point to zero, and the last three
equations define the curvature at the first three test points.

The coefficients $N_j$ can be found from the analytic model cross section as
```math
\begin{aligned}
N_1 &= \left[ \frac{d^2 x}{dy^2} \right]_{\tau = 0}     = - \frac{(1 + \delta_0)^2}{\epsilon \kappa^2} , \\
N_2 &= \left[ \frac{d^2 x}{dy^2} \right]_{\tau = \pi}   = \hphantom{-} \frac{(1 - \delta_0)^2}{\epsilon \kappa^2} , \\
N_3 &= \left[ \frac{d^2 x}{dy^2} \right]_{\tau = \pi/2} = - \frac{\kappa}{\epsilon \, \cos^2 \delta_0} .
\end{aligned}
```

For a given value of the constant $a$ above conditions reduce to a set of seven linear
inhomogeneous algebraic equations for the unknown $c_i$, which can easily be solved.


Parameters:
* `R₀`: position of magnetic axis
* `B₀`: covariant toroidal field at the plasma boundary
* `ϵ`:  inverse aspect ratio
* `κ`:  elongation
* `δ`:  triangularity
* `α`:  free constant, determined to match a given beta value
* `xsep`: x position of the X point
* `ysep`: y position of the X point

[`flux_label`](@ref) is ``\psi``, and [`boundary_label`](@ref) is 0. [`pressure`](@ref) is
``- (1 - \alpha) \, \psi / R_0^4``, in units with ``\mu_0 = 1``. [`flux_surface`](@ref) and
[`magnetic_axis`](@ref) have no method for this type.

[`SolovevXpointEquilibriumITER`](@ref), [`SolovevXpointEquilibriumNSTX`](@ref) and
[`SolovevDoubleXpointEquilibriumNSTX`](@ref) return this equilibrium with published parameters.
"""
struct SolovevXpointEquilibrium{T <: Number} <: AbstractSolovevEquilibrium
    name::String
    R₀::T
    B₀::T
    ϵ::T
    κ::T
    δ::T
    α::T
    xsep::T
    ysep::T
    c::Vector{T}

    function SolovevXpointEquilibrium{T}(R₀::T, B₀::T, ϵ::T, κ::T, δ::T, α::T, xsep::T,
            ysep::T, c::Vector{T}) where {T <: Number}
        new("Solovev Equilibrium with X-point", R₀, B₀, ϵ, κ, δ, α, xsep, ysep, c)
    end
end

function SolovevXpointEquilibrium(
        R₀::T, B₀::T, ϵ::T, κ::T, δ::T, α::T, xsep::T, ysep::T) where {T <: Number}
    n = 12
    A = zeros(T, n, n + 1)

    Symbolics.@variables x₁ x₂ x₃
    x = [x₁, x₂, x₃]
    ψ = [ψ₁(x), ψ₂(x), ψ₃(x), ψ₄(x), ψ₅(x), ψ₆(x), ψ₇(x),
        ψ₈(x), ψ₉(x), ψ₁₀(x), ψ₁₁(x), ψ₁₂(x), -ψ₀(x, α)]

    for i in axes(A, 2)
        A[1, i] = _solovev_eval(ψ[i], x[1] => 1 + ϵ, x[2] => 0)
        A[2, i] = _solovev_eval(ψ[i], x[1] => 1 - ϵ, x[2] => 0)
        A[3, i] = _solovev_eval(ψ[i], x[1] => 1 - δ * ϵ, x[2] => κ * ϵ)
        A[4, i] = _solovev_eval(ψ[i], x[1] => xsep, x[2] => ysep)
        A[5, i] = _solovev_eval(
            _solovev_derivative(ψ[i], x[2]), x[1] => 1 + ϵ, x[2] => 0)
        A[6, i] = _solovev_eval(
            _solovev_derivative(ψ[i], x[2]), x[1] => 1 - ϵ, x[2] => 0)
        A[7, i] = _solovev_eval(
            _solovev_derivative(ψ[i], x[1]), x[1] => 1 - δ * ϵ, x[2] => κ * ϵ)
        A[8, i] = _solovev_eval(
            _solovev_derivative(ψ[i], x[1]), x[1] => xsep, x[2] => ysep)
        A[9, i] = _solovev_eval(
            _solovev_derivative(ψ[i], x[2]), x[1] => xsep, x[2] => ysep)
        A[10, i] = _solovev_eval(_solovev_derivative(ψ[i], x[2], 2),
            x[1] => 1 + ϵ, x[2] => 0) -
                   (1 + asin(δ))^2 / (ϵ * κ^2) *
                   _solovev_eval(_solovev_derivative(ψ[i], x[1]), x[1] => 1 + ϵ, x[2] => 0)
        A[11, i] = _solovev_eval(_solovev_derivative(ψ[i], x[2], 2),
            x[1] => 1 - ϵ, x[2] => 0) +
                   (1 - asin(δ))^2 / (ϵ * κ^2) *
                   _solovev_eval(_solovev_derivative(ψ[i], x[1]), x[1] => 1 - ϵ, x[2] => 0)
        A[12, i] = _solovev_eval(_solovev_derivative(ψ[i], x[1], 2),
            x[1] => 1 - δ * ϵ, x[2] => κ * ϵ) -
                   κ / (ϵ * (1 - δ^2)) *
                   _solovev_eval(_solovev_derivative(ψ[i], x[2]),
            x[1] => 1 - δ * ϵ, x[2] => κ * ϵ)
    end

    c = A[1:n, 1:n] \ A[1:n, n + 1]

    SolovevXpointEquilibrium{T}(R₀, B₀, ϵ, κ, δ, α, xsep, ysep, c)
end

"""
    SolovevDoubleXpointEquilibrium(R₀, B₀, ϵ, κ, δ, α, xsep, ysep)

A [`SolovevXpointEquilibrium`](@ref) built from the seven up-down symmetric constraints alone, so
that the X-point at `(xsep, ysep)` is mirrored by one at `(xsep, -ysep)`. The five asymmetric
coefficients are zero.
"""
function SolovevDoubleXpointEquilibrium(
        R₀::T, B₀::T, ϵ::T, κ::T, δ::T, α::T, xsep::T, ysep::T) where {T <: Number}
    n = 7
    A = zeros(T, n, n + 1)

    Symbolics.@variables x₁ x₂ x₃
    x = [x₁, x₂, x₃]
    ψ = [ψ₁(x), ψ₂(x), ψ₃(x), ψ₄(x), ψ₅(x), ψ₆(x), ψ₇(x), -ψ₀(x, α)]

    for i in axes(A, 2)
        A[1, i] = _solovev_eval(ψ[i], x[1] => 1 + ϵ, x[2] => 0)
        A[2, i] = _solovev_eval(ψ[i], x[1] => 1 - ϵ, x[2] => 0)
        A[3, i] = _solovev_eval(ψ[i], x[1] => xsep, x[2] => ysep)
        A[4, i] = _solovev_eval(
            _solovev_derivative(ψ[i], x[1]), x[1] => xsep, x[2] => ysep)
        A[5, i] = _solovev_eval(
            _solovev_derivative(ψ[i], x[2]), x[1] => xsep, x[2] => ysep)
        A[6, i] = _solovev_eval(_solovev_derivative(ψ[i], x[2], 2),
            x[1] => 1 + ϵ, x[2] => 0) -
                  (1 + asin(δ))^2 / (ϵ * κ^2) *
                  _solovev_eval(_solovev_derivative(ψ[i], x[1]), x[1] => 1 + ϵ, x[2] => 0)
        A[7, i] = _solovev_eval(_solovev_derivative(ψ[i], x[2], 2),
            x[1] => 1 - ϵ, x[2] => 0) +
                  (1 - asin(δ))^2 / (ϵ * κ^2) *
                  _solovev_eval(_solovev_derivative(ψ[i], x[1]), x[1] => 1 - ϵ, x[2] => 0)
    end

    c = vcat(A[1:n, 1:n] \ A[1:n, n + 1], zeros(T, 5))

    SolovevXpointEquilibrium{T}(R₀, B₀, ϵ, κ, δ, α, xsep, ysep, c)
end

"[`SolovevXpointEquilibrium`](@ref) with ITER's parameters."
function SolovevXpointEquilibriumITER()
    SolovevXpointEquilibrium(6.2, 5.3, 0.32, 1.7, 0.33, -0.155, 0.88, -0.60)
end
"[`SolovevXpointEquilibrium`](@ref) with NSTX's parameters."
function SolovevXpointEquilibriumNSTX()
    SolovevXpointEquilibrium(0.85, 0.3, 0.78, 2.0, 0.35, -0.05, 0.70, -1.71)
end
"[`SolovevDoubleXpointEquilibrium`](@ref) with NSTX's parameters."
function SolovevDoubleXpointEquilibriumNSTX()
    SolovevDoubleXpointEquilibrium(0.85, 0.3, 0.78, 2.0, 0.35, 0.0, 0.70, -1.71)
end

function Base.show(io::IO, equ::SolovevXpointEquilibrium)
    print(io, "Solovev Xpoint Equilibrium with\n")
    print(io, "  R₀ = ", equ.R₀, "\n")
    print(io, "  B₀ = ", equ.B₀, "\n")
    print(io, "  ϵ  = ", equ.ϵ, "\n")
    print(io, "  κ  = ", equ.κ, "\n")
    print(io, "  δ  = ", equ.δ, "\n")
    print(io, "  α  = ", equ.α, "\n")
    print(io, "  xsep  = ", equ.xsep, "\n")
    print(io, "  ysep  = ", equ.ysep)
end

function A₃(x::AbstractVector{<:Number}, equ::SolovevXpointEquilibrium)
    _solovev_flux(x, equ.α, equ.c)
end
