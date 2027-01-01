
# Two families of exact three-dimensional MHD equilibria with pressure. The derivation of every
# formula in this file is on the documentation page "Exact Three-Dimensional Equilibria".

@doc raw"""
    ConstantTransformEquilibrium(ϵ = 1//2, τ₀ = 0, ψ_b = 1//64)

Exact three-dimensional MHD equilibrium with pressure in ``(x,y,z)`` coordinates, whose rotational
transform is ``ι = 2`` on every flux surface. Based on M. Landreman,
[arXiv:2609.26742](https://arxiv.org/abs/2609.26742), and for ``τ_0 \neq 0`` on O. Issan, J. Citrin,
M. Landreman and B. Tracey, [arXiv:2610.07304](https://arxiv.org/abs/2610.07304).

With ``a = \sqrt{1+ϵ}``, ``b = \sqrt{1-ϵ}``, ``Ω^2 = 1 - τ_0^2``, ``s = x^2/a^2 + y^2/b^2``,
``g = 2z + τ_0 s`` and ``F = \sqrt{s (2 - Ω^2 s) - g^2}`` the magnetic field is
```math
B (x,y,z) = \left( \frac{g x - a F y / b}{s} , \, \frac{g y + b F x / a}{s} , \, 1 - s - 2 τ_0 z \right)^T ,
```
and the covariant components of the vector potential are given by
```math
A (x,y,z) = \left( - α y + β \, \frac{b x}{a} , \, α x + β \, \frac{a y}{b} , \, 0 \right)^T ,
\qquad
α = \frac{1}{2} - \frac{Ω^2 s}{4} - \frac{g^2}{4 s} ,
\qquad
β = \frac{1}{4} \left( \frac{g F}{s} + (2 - Ω^2 s) \arctan \frac{g}{F} \right) .
```

The flux label is ``ψ = \frac{1}{2} Ω^2 \big( \frac{1}{2} Ω^2 (x^2 + y^2 + 4 z^2) + 2 τ_0 z +
\frac{1}{2} |B|^2 - 1 + τ_0^2 / (2 Ω^2) + \frac{1}{2} Ω^2 ϵ^2 \big)``. It is zero on the magnetic
axis, and the pressure is ``p = 2 (ψ_b - ψ) / Ω^2``.

The angles of [`flux_surface`](@ref) are those of the closed form
```math
\begin{aligned}
q &= \big( - \tfrac{1}{2} Ω^2 ϵ + \sqrt{ψ} \, e^{i θ} \big) \, e^{- 2 i ζ} , &
L^2 &= \tfrac{1}{2} \big( 1 + \sqrt{1 - 4 |q|^2} \big) , &
w &= e^{i ζ} (L + q / L) , \\
x &= \frac{a}{Ω} \operatorname{Re} w , &
y &= \frac{b}{Ω} \operatorname{Im} w , &
z &= \frac{\operatorname{Im} q}{Ω} - \frac{τ_0 |w|^2}{2 Ω^2} .
\end{aligned}
```
Here ``ζ`` runs along the field line and ``θ`` is constant on it.

Parameters:
* `ϵ`: deviation from axisymmetry, in ``[0, 1)``; the field is axisymmetric for ``ϵ = 0``
* `τ₀`: deviation from stellarator symmetry, in ``(-1, 1)``
* `ψ_b`: flux label of the plasma boundary, in ``(0, (1 - Ω^2 ϵ)^2 / 4)``

Parameters outside these ranges throw an `ArgumentError`. The flux surfaces end at the upper limit of
``ψ_b``. The field is real where ``s > 0`` and ``F^2 > 0``, and `NaN` elsewhere.
"""
struct ConstantTransformEquilibrium{T <: Number} <: CartesianEquilibrium
    name::String
    ϵ::T
    τ₀::T
    ψ_b::T

    # The symbolic trace calls this constructor, so the ranges are checked in the outer one.
    function ConstantTransformEquilibrium{T}(ϵ::T, τ₀::T, ψ_b::T) where {T <: Number}
        new("ConstantTransformEquilibrium", ϵ, τ₀, ψ_b)
    end
end

# The defaults are exact numbers, so they do not decide the element type.
function ConstantTransformEquilibrium(ϵ::Real = 1 // 2, τ₀::Real = 0, ψ_b::Real = 1 // 64)
    ϵ, τ₀, ψ_b = float.(promote(ϵ, τ₀, ψ_b))
    0 ≤ ϵ < 1 || throw(ArgumentError("ϵ must be in [0, 1), got $ϵ"))
    abs(τ₀) < 1 || throw(ArgumentError("τ₀ must be in (-1, 1), got $τ₀"))
    0 < ψ_b < _last_label(ϵ, τ₀) || throw(ArgumentError(
        "ψ_b must be in (0, (1 - (1 - τ₀²) ϵ)²/4) = (0, $(_last_label(ϵ, τ₀))), got $ψ_b"))
    ConstantTransformEquilibrium{typeof(ϵ)}(ϵ, τ₀, ψ_b)
end

# The label at which the flux surfaces end: |q| reaches 1/2 there, and F reaches zero.
_last_label(ϵ, τ₀) = (1 - (1 - τ₀^2) * ϵ)^2 / 4

function Base.show(io::IO, equ::ConstantTransformEquilibrium)
    print(io, "Exact 3D Equilibrium with constant rotational transform and\n")
    print(io, "  ϵ   = ", equ.ϵ, "\n")
    print(io, "  τ₀  = ", equ.τ₀, "\n")
    print(io, "  ψ_b = ", equ.ψ_b)
end

# The quantities that the vector potential and the flux label share. `NaNMath.sqrt`, because the
# precompile workload evaluates every field at one point, which is outside the domain of this one.
function _constant_transform(x, equ)
    a, b, Ω² = sqrt(1 + equ.ϵ), sqrt(1 - equ.ϵ), 1 - equ.τ₀^2
    s = (x[1] / a)^2 + (x[2] / b)^2
    g = 2 * x[3] + equ.τ₀ * s
    F = NaNMath.sqrt(s * (2 - Ω² * s) - g^2)
    (; a, b, Ω², s, g, F)
end

function _constant_transform_potential(x, equ)
    (; a, b, Ω², s, g, F) = _constant_transform(x, equ)
    α = (2 - Ω² * s - g^2 / s) / 4
    β = (g * F / s + (2 - Ω² * s) * atan(g / F)) / 4
    (; a, b, α, β)
end

function A₁(x::AbstractVector, equ::ConstantTransformEquilibrium)
    (; a, b, α, β) = _constant_transform_potential(x, equ)
    -α * x[2] + β * b * x[1] / a
end

function A₂(x::AbstractVector, equ::ConstantTransformEquilibrium)
    (; a, b, α, β) = _constant_transform_potential(x, equ)
    α * x[1] + β * a * x[2] / b
end

A₃(x::AbstractVector, ::ConstantTransformEquilibrium) = zero(eltype(x))

get_functions(::ConstantTransformEquilibrium) = (X = X, Y = Y, Z = Z)

function flux_label(x::AbstractVector, equ::ConstantTransformEquilibrium)
    (; a, b, Ω², s, g, F) = _constant_transform(x, equ)
    B² = ((g * x[1] - a * F * x[2] / b)^2 + (g * x[2] + b * F * x[1] / a)^2) / s^2 +
         (1 - s - 2 * equ.τ₀ * x[3])^2
    Q = Ω² * (x[1]^2 + x[2]^2 + 4 * x[3]^2) / 2 + 2 * equ.τ₀ * x[3]
    # The label is a square, but next to the axis the sum can round below zero.
    max(Ω² * (Q + B² / 2 - 1 + equ.τ₀^2 / (2 * Ω²) + Ω² * equ.ϵ^2 / 2) / 2, 0)
end

_pressure_slope(equ::ConstantTransformEquilibrium) = -2 / (1 - equ.τ₀^2)

# The arguments of `flux_surface` in one floating-point type. Without it the square root or the sine
# of an integer is a `Float64`, whatever the type of the equilibrium.
_float_arguments(ψ, θ, ζ, ϵ) = float.(promote(ψ, θ, ζ, ϵ))[1:3]

function _check_label(ψ, equ::ConstantTransformEquilibrium)
    0 ≤ ψ < _last_label(equ.ϵ, equ.τ₀) || _no_flux_surface(ψ, equ)
end

function flux_surface(ψ::Real, θ::Real, ζ::Real, equ::ConstantTransformEquilibrium)
    _check_label(ψ, equ)
    ψ, θ, ζ = _float_arguments(ψ, θ, ζ, equ.ϵ)
    Ω² = 1 - equ.τ₀^2
    Ω = sqrt(Ω²)
    q = (sqrt(ψ) * cis(θ) - Ω² * equ.ϵ / 2) * cis(-2ζ)
    # |q| < 1/2 on every surface, but next to the last one the difference can round below zero.
    L = sqrt((1 + sqrt(max(1 - 4 * abs2(q), 0))) / 2)
    w = cis(ζ) * (L + q / L)
    [sqrt(1 + equ.ϵ) * real(w) / Ω,
        sqrt(1 - equ.ϵ) * imag(w) / Ω,
        imag(q) / Ω - equ.τ₀ * abs2(w) / (2 * Ω²)]
end

function rotational_transform(ψ::Real, equ::ConstantTransformEquilibrium)
    _check_label(ψ, equ)
    convert(float(promote_type(typeof(ψ), typeof(equ.ϵ))), 2)
end

@doc raw"""
    ShearedTransformEquilibrium(ϵ = 4, S = 7//2, λ = 7//2, τ₁ = 0, ψ_b = 1//10)

Exact three-dimensional MHD equilibrium with pressure in ``(x,y,z)`` coordinates, whose rotational
transform varies from one flux surface to the next. Based on M. Landreman,
[arXiv:2609.26742](https://arxiv.org/abs/2609.26742), and for ``τ_1 \neq 0`` on O. Issan, J. Citrin,
M. Landreman and B. Tracey, [arXiv:2610.07304](https://arxiv.org/abs/2610.07304).

With
```math
\begin{aligned}
u &= (x^2 + y^2)^2 + ϵ (x^2 - y^2) , &
v &= 2 ϵ x y , &
M &= \sqrt{u^2 + v^2} , \\
P &= \sqrt{(M + u) / 2} , &
Q &= v / (2 P) , &
q &= Q + τ_1 ,
\end{aligned}
```
the magnetic field is
```math
\begin{aligned}
B_x + i B_y &= \frac{c + i d}{2 M} \, \big( (x P + y Q) + i (y P - x Q) \big) , \\
c &= \sin λz \cos (P - S) \cosh q + \cos λz \sin (P - S) \sinh q , \\
d &= \cos λz \cos (P - S) \cosh q - \sin λz \sin (P - S) \sinh q , \\
λ B_z &= - \cos λz \sin (P - S) \cosh q - \sin λz \cos (P - S) \sinh q ,
\end{aligned}
```
and the covariant components of the vector potential are given by
```math
A (x,y,z) = \frac{1}{λ} \left( B_x , \, B_y , \, 0 \right)^T .
```

The flux label is ``ψ = \frac{1}{2} \big( \sin^2 λz + (λ B_z)^2 \big)``. It is zero on the magnetic
axis, and the pressure is ``p = (ψ_b - ψ) / λ^2``.

The angles of [`flux_surface`](@ref) are those of the closed form
```math
\begin{aligned}
k &= \sqrt{2 ψ} , &
\sin λz &= - k \sin θ , &
q &= \tfrac{1}{2} ϵ \sin 2ζ + τ_1 , \\
H &= \sqrt{4 σ^2 + ϵ^2} , &
x &= \sqrt{(H - ϵ) / 2} \, \cos ζ , &
y &= \sqrt{(H + ϵ) / 2} \, \sin ζ ,
\end{aligned}
```
with
```math
σ = S - \arctan \frac{k \cos θ}{\sqrt{1 - k^2 + \sinh^2 q}} - \arctan (\tan λz \tanh q) .
```

Parameters:
* `ϵ`: deviation from axisymmetry, not negative; the field is axisymmetric for ``ϵ = 0``
* `S`: position of the magnetic axis, which is at ``P = S`` for ``τ_1 = 0``
* `λ`: wave number in ``z``, positive
* `τ₁`: deviation from stellarator symmetry
* `ψ_b`: flux label of the plasma boundary, in ``(0, 1/2)`` and with ``\arcsin \sqrt{2 ψ_b} < S``

Parameters outside these ranges throw an `ArgumentError`. The field is periodic in ``z``, and
`NaN` on the segment ``x = 0``, ``|y| ≤ \sqrt{ϵ}`` of each plane of constant ``z``, which no flux
surface meets.
"""
struct ShearedTransformEquilibrium{T <: Number} <: CartesianEquilibrium
    name::String
    ϵ::T
    S::T
    λ::T
    τ₁::T
    ψ_b::T

    # The symbolic trace calls this constructor, so the ranges are checked in the outer one.
    function ShearedTransformEquilibrium{T}(
            ϵ::T, S::T, λ::T, τ₁::T, ψ_b::T) where {T <: Number}
        new("ShearedTransformEquilibrium", ϵ, S, λ, τ₁, ψ_b)
    end
end

# The defaults are exact numbers, so they do not decide the element type.
function ShearedTransformEquilibrium(ϵ::Real = 4, S::Real = 7 // 2, λ::Real = 7 // 2,
        τ₁::Real = 0, ψ_b::Real = 1 // 10)
    ϵ, S, λ, τ₁, ψ_b = float.(promote(ϵ, S, λ, τ₁, ψ_b))
    0 ≤ ϵ < Inf || throw(ArgumentError("ϵ must be finite and not negative, got $ϵ"))
    0 < λ < Inf || throw(ArgumentError("λ must be finite and positive, got $λ"))
    isfinite(τ₁) || throw(ArgumentError("τ₁ must be finite, got $τ₁"))
    0 < ψ_b < 1 // 2 || throw(ArgumentError("ψ_b must be in (0, 1/2), got $ψ_b"))
    asin(sqrt(2ψ_b)) < S < Inf || throw(ArgumentError(
        "S must be finite and larger than asin(√(2ψ_b)) = $(asin(sqrt(2ψ_b))), got $S"))
    ShearedTransformEquilibrium{typeof(ϵ)}(ϵ, S, λ, τ₁, ψ_b)
end

function Base.show(io::IO, equ::ShearedTransformEquilibrium)
    print(io, "Exact 3D Equilibrium with sheared rotational transform and\n")
    print(io, "  ϵ   = ", equ.ϵ, "\n")
    print(io, "  S   = ", equ.S, "\n")
    print(io, "  λ   = ", equ.λ, "\n")
    print(io, "  τ₁  = ", equ.τ₁, "\n")
    print(io, "  ψ_b = ", equ.ψ_b)
end

# The quantities that the vector potential and the flux label share. The papers write the field in
# complex numbers; a complex root in `A₁` makes the symbolic trace about ten times slower.
function _sheared_transform(x, equ)
    u = (x[1]^2 + x[2]^2)^2 + equ.ϵ * (x[1]^2 - x[2]^2)
    v = 2 * equ.ϵ * x[1] * x[2]
    M = sqrt(u^2 + v^2)
    P = sqrt((M + u) / 2)
    Q = v / (2 * P)
    (; M, P, Q, sinP = sin(P - equ.S), cosP = cos(P - equ.S),
        sinhq = sinh(Q + equ.τ₁), coshq = cosh(Q + equ.τ₁),
        sinz = sin(equ.λ * x[3]), cosz = cos(equ.λ * x[3]))
end

function A₁(x::AbstractVector, equ::ShearedTransformEquilibrium)
    (; M, P, Q, sinP, cosP, sinhq, coshq, sinz, cosz) = _sheared_transform(x, equ)
    c = sinz * cosP * coshq + cosz * sinP * sinhq
    d = cosz * cosP * coshq - sinz * sinP * sinhq
    (c * (x[1] * P + x[2] * Q) - d * (x[2] * P - x[1] * Q)) / (2 * equ.λ * M)
end

function A₂(x::AbstractVector, equ::ShearedTransformEquilibrium)
    (; M, P, Q, sinP, cosP, sinhq, coshq, sinz, cosz) = _sheared_transform(x, equ)
    c = sinz * cosP * coshq + cosz * sinP * sinhq
    d = cosz * cosP * coshq - sinz * sinP * sinhq
    (c * (x[2] * P - x[1] * Q) + d * (x[1] * P + x[2] * Q)) / (2 * equ.λ * M)
end

A₃(x::AbstractVector, ::ShearedTransformEquilibrium) = zero(eltype(x))

get_functions(::ShearedTransformEquilibrium) = (X = X, Y = Y, Z = Z)

function flux_label(x::AbstractVector, equ::ShearedTransformEquilibrium)
    (; sinP, cosP, sinhq, coshq, sinz, cosz) = _sheared_transform(x, equ)
    (sinz^2 + (cosz * sinP * coshq + sinz * cosP * sinhq)^2) / 2
end

_pressure_slope(equ::ShearedTransformEquilibrium) = -1 / equ.λ^2

function _check_label(ψ, equ::ShearedTransformEquilibrium)
    0 ≤ ψ < 1 // 2 && asin(sqrt(2ψ)) < equ.S || _no_flux_surface(ψ, equ)
end

function flux_surface(ψ::Real, θ::Real, ζ::Real, equ::ShearedTransformEquilibrium)
    _check_label(ψ, equ)
    ψ, θ, ζ = _float_arguments(ψ, θ, ζ, equ.ϵ)
    k = sqrt(2ψ)
    sinz = -k * sin(θ)
    cosz = sqrt(1 - sinz^2)
    sinhq, coshq = sinh(equ.ϵ * sin(2ζ) / 2 + equ.τ₁), cosh(equ.ϵ * sin(2ζ) / 2 + equ.τ₁)
    σ = equ.S - atan(k * cos(θ), sqrt(1 - 2ψ + sinhq^2)) - atan(sinz * sinhq, cosz * coshq)
    H = hypot(2σ, equ.ϵ)
    [sqrt((H - equ.ϵ) / 2) * cos(ζ), sqrt((H + equ.ϵ) / 2) * sin(ζ), asin(sinz) / equ.λ]
end

# ι is the ratio of two mean values of functions with the period 2π that are analytic in a strip
# |Im| < δ about the real axis. The error of the trapezoidal rule with n points is of the order of
# exp(-n δ), so δ gives the number of points. Two grids that agree are no evidence of convergence:
# both can miss a narrow peak, or have the same error.
function rotational_transform(ψ::Real, equ::ShearedTransformEquilibrium)
    _check_label(ψ, equ)
    T = float(promote_type(typeof(ψ), typeof(equ.ϵ)))
    k, k′ = sqrt(2 * T(ψ)), sqrt(1 - 2 * T(ψ))

    # the argument is 2ζ
    toroidal(u) = 1 / hypot(k′, sinh(equ.ϵ * sin(u) / 2 + equ.τ₁))
    function poloidal(χ)
        σ = equ.S + atan(k * cos(χ), k′)
        1 / (hypot(2σ, equ.ϵ) * hypot(k′, k * cos(χ)))
    end

    # The toroidal integrand is singular where |Im(ϵ sin(u) / 2)| is at least asin(k′).
    toroidal_strip = asinh(2 * asin(k′) / equ.ϵ)
    # The poloidal one is singular at cos(χ) = ±i k′/k and, for S < π/2, at 2σ = ±i ϵ.
    poloidal_strip = asinh(k′ / k)
    if equ.S < T(π) / 2
        pole = acos(k′ / k * tan(complex(T(equ.S), T(equ.ϵ) / 2)))
        poloidal_strip = min(poloidal_strip, abs(imag(pole)))
    end

    function mean(f, strip)
        # the measured error is at most 4 exp(-n δ), relative
        points = log(4 / eps(T)) / strip
        points < 2^20 ||
            error("the integrals for the rotational transform do not converge for the label $ψ")
        # at least one point, because δ is `Inf` for a constant, which is the case for ϵ = 0 or k = 0
        n = max(1, ceil(Int, points))
        # `2 * T(π)`, because `2π` is a `Float64`.
        sum(i -> f(2 * T(π) * i / n), 1:n) / n
    end
    ι = mean(toroidal, toroidal_strip) / mean(poloidal, poloidal_strip)
    iszero(ι) && error("the rotational transform underflows to 0 for the label $ψ")
    ι
end

const Exact3DEquilibrium = Union{ConstantTransformEquilibrium, ShearedTransformEquilibrium}

boundary_label(equ::Exact3DEquilibrium) = equ.ψ_b

# On the surface with the label 0 every θ gives the same point.
function magnetic_axis(ζ::Real, equ::Exact3DEquilibrium)
    flux_surface(zero(equ.ϵ), zero(equ.ϵ), ζ, equ)
end
