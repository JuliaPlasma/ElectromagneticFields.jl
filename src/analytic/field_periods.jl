# Exact MHD equilibria with any number of field periods, and knotted ones. The derivation of every
# formula in this file is on the documentation page "Exact Equilibria with N Field Periods".

@doc raw"""
    FieldPeriodEquilibrium(N = 3, m₂ = N + 1, ρₐ = 1, ψ_b = 1//50, s = 1)

Exact MHD equilibrium with pressure, nested toroidal flux surfaces and `N` field periods, in the
coordinates ``(ρ, ζ, η)`` of its field lines. Based on O. Issan, L. José, M. Landreman, J. Citrin and
B. Tracey, [arXiv:2611.07672](https://arxiv.org/abs/2611.07672), with the length scale ``ρ_0 = 1``.

With ``m_1 = m_2 - N``, ``m_3 = m_2 + N`` and the amplitudes
```math
C_1 = \frac{\operatorname{sign}(m_1) \, ρ^{m_1}}{m_1^2} , \quad
C_3 = \frac{ρ^{- m_3}}{m_3^2} , \quad
C_5 = \frac{2 ρ^{-N}}{N \sqrt{|m_1| \, m_3}} , \quad
D_\pm = m_1 (m_1 + m_2) \, C_1 \pm m_3 (m_3 + m_2) \, C_3 ,
```
```math
C_4 = \frac{N^2 C_5}{D_+} , \quad
C_2 = C_2 (ρ_a) \left( \frac{ρ_a}{ρ} \right)^N \frac{D_- (ρ_a)}{D_- (ρ)} , \quad
C_2 (ρ_a) = s \left[ \frac{(m_1 C_1 + m_3 C_3) (m_1^2 C_1 - m_3^2 C_3) \, D_-}{m_2^3 D_+}
\right]^{1/2}_{ρ = ρ_a}
```
the map to cartesian coordinates is
```math
x + i y = C_1 e^{i m_1 ζ} + (C_2 + i η C_4) \, e^{i m_2 ζ} - C_3 e^{i m_3 ζ} , \qquad
z = η + C_5 \sin N ζ .
```
The magnetic field is ``\mathbf{B} = \partial_ζ \mathbf{x}``, so ``ζ`` is the time along a field line, and
every field line closes. The covariant components of the vector potential are given by
```math
A (ρ, ζ, η) = \left( c_0 (ρ) \, η - \tfrac{1}{3} c_2 (ρ) \, η^3 , \, 0 , \, 0 \right)^T ,
```
where ``c_0 - c_2 η^2`` is the signed determinant of the chart.

The flux label is ``ψ = (H (ρ, η) - H (ρ_a, 0)) / 2`` with
``H = (m_1 C_1 + m_3 C_3)^2 + m_2^2 (C_2^2 + η^2 C_4^2)``. It is 0 on the magnetic axis ``ρ = ρ_a``,
``η = 0``, and ``ψ_b`` on the boundary. The pressure is ``2 (ψ_b - ψ)``. The angles of
[`flux_surface`](@ref) are those of
```math
\operatorname{sign} (ρ - ρ_a) \sqrt{H (ρ, 0) - H (ρ_a, 0)} = \sqrt{2 ψ} \cos θ , \qquad
m_2 \, η \, C_4 (ρ) = \sqrt{2 ψ} \sin θ ,
```
and it throws an `ArgumentError` for a label outside ``[0, ψ_b]``. It finds ``ρ`` by bisection, so dual
numbers give no correct derivatives of it. The [`rotational_transform`](@ref) is an integer, the same one
on every surface. It is the linking number of a field line with the axis, and it is opposite in sign to
``ι`` in the paper.

Parameters:
* `N`: number of field periods, at least 1
* `m₂`: middle mode number, not 0 and not `N`, at least `1 - N`, and without a common divisor with `N`
* `ρₐ`: position of the magnetic axis, positive
* `ψ_b`: flux label of the boundary, positive
* `s`: sign of ``C_2``, 1 or -1

The default ``m_2 = N + 1`` is the family 1 of the paper. ``m_2 = 1`` is the family 2,
``m_2 = 1 - N`` is the family 3. For ``1 < |m_2| < N`` the magnetic axis can be a knot.

The constructor throws an `ArgumentError` for any other value, and where the parameters give no
equilibrium: without a magnetic axis at ``ρ_a``, with an axis that crosses itself because
``C_2 (ρ_a) = 0`` and ``m_1 > 1``, or with a region inside the boundary in which the surfaces end or the
chart is singular. It looks for such a point on a grid of values of ``ρ``. It also throws an
`ArgumentError` where the number type does not resolve the surfaces between the axis and the boundary.
**It does not test whether the plasma intersects itself.** Where it does, two points of the chart belong
to one point in space, and [`from_cartesian`](@ref) gives one of them.

The [`orientation`](@ref ElectromagneticFields.orientation) of the chart depends on the parameters. ``ζ``
has the period ``2π``. The formulas hold beyond the boundary, up to the zeros of ``ρ``, ``D_+`` and
``D_-``.
"""
struct FieldPeriodEquilibrium{T <: Real} <: MappedEquilibrium
    name::String
    N::Int
    m₂::Int
    ρₐ::T
    ψ_b::T
    s::Int

    k₂::T               # C₂(ρ) = k₂ / (ρ^N D₋(ρ))
    k₅::T               # C₅(ρ) = k₅ / ρ^N
    Hₐ::T               # H on the magnetic axis
    ρ₋::T               # the two points of the boundary with η = 0
    ρ₊::T
    orientation::Int
    ι::Int

    function FieldPeriodEquilibrium(N::Integer = 3, m₂::Integer = N + 1, ρₐ::Real = 1,
            ψ_b::Real = 1 // 50, s::Integer = 1)
        N, m₂, s = Int(N), Int(m₂), Int(s)
        ρₐ, ψ_b = float.(promote(ρₐ, ψ_b))
        T = typeof(ρₐ)
        m₁ = m₂ - N
        N ≥ 1 && m₂ + N ≥ 1 && !iszero(m₁) && !iszero(m₂) && gcd(m₂, N) == 1 ||
            throw(ArgumentError("the mode numbers N = $N and m₂ = $m₂ give no field"))
        abs(s) == 1 || throw(ArgumentError("s must be 1 or -1, got $s"))
        0 < ρₐ < Inf || throw(ArgumentError("ρₐ must be positive and finite, got $ρₐ"))
        0 < ψ_b < Inf || throw(ArgumentError("ψ_b must be positive and finite, got $ψ_b"))

        (; p, q, G, D₊, D₋) = _field_period_sums(ρₐ, N, m₂)
        radicand = G * (sign(m₁) * p - q) * D₋ / (T(m₂)^3 * D₊)
        radicand ≥ 0 || throw(ArgumentError("there is no magnetic axis at ρₐ = $ρₐ"))
        iszero(radicand) && m₁ > 1 &&
            throw(ArgumentError("the magnetic axis crosses itself at ρₐ = $ρₐ"))

        modes = (; N, m₂, k₂ = s * sqrt(radicand) * ρₐ^N * D₋,
            k₅ = 2 / (N * sqrt(T(abs(m₁) * (m₂ + N)))))
        curvature = ForwardDiff.derivative(
            y -> ForwardDiff.derivative(ρ -> _field_period_height(ρ, modes), y), ρₐ)
        curvature > 0 || throw(ArgumentError("there is no magnetic axis at ρₐ = $ρₐ"))

        # 1/64 of the distance to the boundary where H is a parabola, with the rounding error of H in place
        # of a smaller label
        Hₐ = _field_period_height(ρₐ, modes)
        step = sqrt(max(ψ_b, eps(Hₐ)) / curvature) / 32
        ρ₋ = _field_period_extent(modes, ρₐ, ψ_b, step, -1)
        ρ₊ = _field_period_extent(modes, ρₐ, ψ_b, step, 1)
        _field_period_regular(modes, Hₐ, ρₐ, ψ_b, ρ₋, ρ₊) ||
            throw(_singular_chart(ψ_b))

        c₀, _ = _field_period_determinant(ρₐ, modes)
        new{T}("FieldPeriodEquilibrium", N, m₂, ρₐ, ψ_b, s, modes.k₂, modes.k₅, Hₐ, ρ₋, ρ₊,
            c₀ > 0 ? 1 : -1, s * N * _field_period_turns(ρₐ, modes))
    end
end

# The other fields follow from these five.
get_parameters(::FieldPeriodEquilibrium) = (:N, :m₂, :ρₐ, :ψ_b, :s)

function Base.show(io::IO, equ::FieldPeriodEquilibrium)
    print(io, "Exact Equilibrium with N Field Periods with\n")
    print(io, "  N  = ", equ.N, "\n")
    print(io, "  m₂ = ", equ.m₂, "\n")
    print(io, "  ρₐ = ", equ.ρₐ, "\n")
    print(io, "  ψ_b = ", equ.ψ_b, "\n")
    print(io, "  s  = ", equ.s)
end

# The functions of ρ below take the equilibrium or, in its constructor, a named tuple with `N`, `m₂`,
# `k₂` and `k₅`.

# G = m₁C₁ + m₃C₃ and D±, from p = ρ^m₁ and q = ρ^(-m₃). The factors of C₁ and C₃ are cancelled, so the
# difference m₁²C₁ - m₃²C₃ = ±p - q is exactly zero for ρ = 1 and m₁ > 0.
function _field_period_sums(ρ, N, m₂)
    m₁, m₃ = m₂ - N, m₂ + N
    p, q = ρ^m₁, 1 / ρ^m₃
    d₁, d₃ = (m₁ + m₂) * p / abs(m₁), (m₃ + m₂) * q / m₃
    (; p, q, G = p / abs(m₁) + q / m₃, D₊ = d₁ + d₃, D₋ = d₁ - d₃)
end

function _field_period_amplitudes(ρ, modes)
    (; N, m₂, k₂, k₅) = modes
    m₁, m₃ = m₂ - N, m₂ + N
    (; p, q, G, D₊, D₋) = _field_period_sums(ρ, N, m₂)
    C₁, C₃, C₅ = sign(m₁) * p / m₁^2, q / m₃^2, k₅ / ρ^N
    C₂, C₄ = k₂ / (ρ^N * D₋), N^2 * C₅ / D₊
    (; C₁, C₂, C₃, C₄, C₅, G, D₊, D₋)
end

# H(ρ, 0)
function _field_period_height(ρ, modes)
    (; C₂, G) = _field_period_amplitudes(ρ, modes)
    G^2 + modes.m₂^2 * C₂^2
end

# c₀ and c₂ of the signed determinant c₀(ρ) - c₂(ρ) η² of the chart
function _field_period_determinant(ρ, modes)
    (; C₂, C₄, G, D₊, D₋) = _field_period_amplitudes(ρ, modes)
    r = D₋ / (ρ * D₊)
    r * G^2 - modes.m₂^2 * C₂^2 / (r * ρ^2), r * modes.m₂^2 * C₄^2
end

# The point of the boundary with η = 0 on one side of the axis, `side` = ±1. Up to there the label must
# rise and D₊ and D₋ must keep their signs.
function _field_period_extent(modes, ρₐ, ψ_b, step, side)
    Hₐ = _field_period_height(ρₐ, modes)
    (; D₊, D₋) = _field_period_amplitudes(ρₐ, modes)
    label(ρ) = (_field_period_height(ρ, modes) - Hₐ) / 2
    function rising(ρ)
        d = _field_period_amplitudes(ρ, modes)
        sign(d.D₊) == sign(D₊) && sign(d.D₋) == sign(D₋) &&
            side * ForwardDiff.derivative(label, ρ) > 0
    end
    inside(ρ) = rising(ρ) && label(ρ) < ψ_b

    # A step grows with the distance from the axis, so the search ends also where the boundary is many
    # steps away, and it changes ρ by at least one number of the type.
    function next(ρ)
        moved = ρ + side * min(max(step, abs(ρ - ρₐ) / 256), ρ / 16)
        moved != ρ ? moved : side > 0 ? nextfloat(ρ) : prevfloat(ρ)
    end
    ρ = ρₐ
    while inside(next(ρ))
        ρ = next(ρ)
        # A regular chart ends before ρ is this far from the axis, see the documentation.
        abs(exponent(ρ) - exponent(ρₐ)) ≤ 64 || throw(_singular_chart(ψ_b))
    end
    ρ, outside = _bisect(inside, ρ, next(ρ))
    ρ != ρₐ && rising(outside) && return ρ
    # a label up to the rounding error of H says nothing about the end of the surfaces
    label(ρ) > 4 * eps(Hₐ) &&
        throw(ArgumentError("the surfaces end before the label ψ_b = $ψ_b"))
    throw(ArgumentError("the precision of $(typeof(ρₐ)) does not resolve the surfaces between the " *
                        "axis ρₐ = $ρₐ and the label ψ_b = $ψ_b"))
end

function _singular_chart(ψ_b)
    ArgumentError("the chart is singular inside the surface with the label ψ_b = $ψ_b")
end

# Neighbouring numbers `a` and `b` with a condition that holds at `a` and not at `b`, from two numbers
# with this property.
function _bisect(condition, a, b)
    while true
        c = (a + b) / 2
        (c == a || c == b) && return a, b
        condition(c) ? (a = c) : (b = c)
    end
end

# True when the determinant has one sign inside the boundary. It is linear in η², so it has its extreme
# values for each ρ at η = 0 and on the boundary.
function _field_period_regular(modes, Hₐ, ρₐ, ψ_b, ρ₋, ρ₊)
    sign_on_axis = sign(_field_period_determinant(ρₐ, modes)[1])
    all(0:128) do i
        ρ = ρ₋ + (ρ₊ - ρ₋) * i / 128
        c₀, c₂ = _field_period_determinant(ρ, modes)
        C₄ = _field_period_amplitudes(ρ, modes).C₄
        η² = (2 * ψ_b + Hₐ - _field_period_height(ρ, modes)) / (modes.m₂ * C₄)^2
        sign(c₀) == sign(c₀ - c₂ * η²) == sign_on_axis
    end
end

# The linking number of a field line with the axis, divided by s N. The closed form was found and checked
# with a numerical scan over the parameters, which `scripts/scan_field_period_linking_number.jl` repeats.
# It is not proved, and it is not in the paper.
function _field_period_turns(ρₐ, modes)
    (; N, m₂) = modes
    m₁, m₃ = m₂ - N, m₂ + N
    (; C₁, C₂, C₃, D₋) = _field_period_amplitudes(ρₐ, modes)
    c₀, _ = _field_period_determinant(ρₐ, modes)
    if abs(C₂) > abs(C₁ - C₃)
        direction = (C₁ > C₃) == (D₋ > 0) ? 1 : -1
        direction * sign(m₂) * (abs(m₂) - (m₂ * c₀ > 0))
    elseif C₁ > C₃
        D₋ > 0 ? 1 - m₁ : -m₁
    else
        m₂ > 0 ? -abs(m₁) : m₃
    end
end

function _field_period_map(ξ, equ)
    ρ, ζ, η = ξ
    (; N, m₂) = equ
    (; C₁, C₂, C₃, C₄, C₅) = _field_period_amplitudes(ρ, equ)
    s₁, c₁ = sincos((m₂ - N) * ζ)
    s₂, c₂ = sincos(m₂ * ζ)
    s₃, c₃ = sincos((m₂ + N) * ζ)
    SVector(C₁ * c₁ + C₂ * c₂ - η * C₄ * s₂ - C₃ * c₃,
        C₁ * s₁ + C₂ * s₂ + η * C₄ * c₂ - C₃ * s₃,
        η + C₅ * sin(N * ζ))
end

x¹(ξ::AbstractVector, equ::FieldPeriodEquilibrium) = _field_period_map(ξ, equ)[1]
x²(ξ::AbstractVector, equ::FieldPeriodEquilibrium) = _field_period_map(ξ, equ)[2]
x³(ξ::AbstractVector, equ::FieldPeriodEquilibrium) = _field_period_map(ξ, equ)[3]
_map(equ::FieldPeriodEquilibrium, ξ) = _field_period_map(ξ, equ)

function A₁(ξ::AbstractVector, equ::FieldPeriodEquilibrium)
    ρ, _, η = ξ
    c₀, c₂ = _field_period_determinant(ρ, equ)
    c₀ * η - c₂ * η^3 / 3
end
A₂(ξ::AbstractVector, ::FieldPeriodEquilibrium) = zero(eltype(ξ))
A₃(ξ::AbstractVector, ::FieldPeriodEquilibrium) = zero(eltype(ξ))

orientation(equ::FieldPeriodEquilibrium) = equ.orientation
GeometricBase.periodic(::FieldPeriodEquilibrium) = SVector(false, true, false)
minx²(::AbstractVector{T}, ::FieldPeriodEquilibrium) where {T} = zero(T)
maxx²(::AbstractVector{T}, ::FieldPeriodEquilibrium) where {T} = 2 * T(π)

function flux_label(ξ::AbstractVector, equ::FieldPeriodEquilibrium)
    ρ, _, η = _coordinates(ξ)
    C₄ = _field_period_amplitudes(ρ, equ).C₄
    (_field_period_height(ρ, equ) - equ.Hₐ + (equ.m₂ * η * C₄)^2) / 2
end

boundary_label(equ::FieldPeriodEquilibrium) = equ.ψ_b
_pressure_slope(::FieldPeriodEquilibrium) = -2

# The map can take a point just inside the boundary and one just outside it to the same point in space,
# and two parts of the torus can come close to each other. So Newton's method starts from every point of a
# grid inside the boundary, the nearest one first, until one gives a solution. The grid has 16 points per
# period of the fastest function of ζ.
function _starts(equ::FieldPeriodEquilibrium, x::SVector{3, T}) where {T}
    (; N, m₂, ψ_b) = equ
    nζ = 16 * max(abs(m₂ - N), abs(m₂), m₂ + N)
    section = [flux_surface((i // 4)^2 * ψ_b, 2 * T(π) * j / 8, zero(T), equ)
               for i in 1:4, j in 1:8]
    grid = [SVector{3, T}(ρ, 2 * T(π) * k / nζ, η) for (ρ, _, η) in section, k in 1:nζ]
    distances = [norm(_map(equ, ξ) - x) for ξ in grid]
    (grid[i] for i in sortperm(vec(distances))), maximum(ξ -> norm(_map(equ, ξ)), grid)
end

# The solution just outside the boundary is behind a zero of the determinant.
function _allowed(equ::FieldPeriodEquilibrium, ξ, label)
    c₀, c₂ = _field_period_determinant(ξ[1], equ)
    equ.orientation * (c₀ - c₂ * ξ[3]^2) > 0
end

# The label is half the difference of two values of H, so it has the rounding error of H next to the one
# that comes from the point in space. It can fall again behind a maximum, so a label below the one of the
# boundary does not put a point inside it. The stored numbers have the precision of `S`.
function _inside(equ::FieldPeriodEquilibrium{S}, ξ::SVector{3, T}, label, size) where {S, T}
    precision = max(eps(T), eps(S))
    slope = ForwardDiff.gradient(y -> flux_label(y, equ), ξ)
    gradient = transpose(_tangent(equ, ξ)) \ slope    # in space
    tolerance = (8 * precision * equ.Hₐ + 32 * eps(T) * size * norm(gradient)) / equ.ψ_b
    slack = 2^14 * precision * equ.ρₐ    # the label decides close to the boundary
    label(ξ) ≤ 1 + tolerance && equ.ρ₋ - slack ≤ ξ[1] ≤ equ.ρ₊ + slack
end

function _check_label(ψ, equ::FieldPeriodEquilibrium)
    0 ≤ ψ ≤ equ.ψ_b || _no_flux_surface(ψ, equ)
end

function flux_surface(ψ::Real, θ::Real, ζ::Real, equ::FieldPeriodEquilibrium)
    _check_label(ψ, equ)
    ψ, θ, ζ = _float_arguments(ψ, θ, ζ, equ.ρₐ)
    sinθ, cosθ = sincos(θ)
    label = ψ * cosθ^2    # of the point (ρ, 0)
    below(ρ) = (_field_period_height(ρ, equ) - equ.Hₐ) / 2 < label
    ρₐ, end_of_side = oftype(ψ, equ.ρₐ), oftype(ψ, cosθ > 0 ? equ.ρ₊ : equ.ρ₋)
    ρ = iszero(label) ? ρₐ : first(_bisect(below, ρₐ, end_of_side))
    [ρ, ζ, sqrt(2 * ψ) * sinθ / (equ.m₂ * _field_period_amplitudes(ρ, equ).C₄)]
end

# On the surface with the label 0 every θ gives the same point.
function magnetic_axis(ζ::Real, equ::FieldPeriodEquilibrium)
    flux_surface(zero(equ.ρₐ), zero(equ.ρₐ), ζ, equ)
end

function rotational_transform(ψ::Real, equ::FieldPeriodEquilibrium)
    _check_label(ψ, equ)
    convert(float(promote_type(typeof(ψ), typeof(equ.ρₐ))), equ.ι)
end
