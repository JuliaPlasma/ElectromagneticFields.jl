# An exact vacuum field with nested flux surfaces. The derivation of every formula in this file is on
# the documentation page "Exact Vacuum Field from a Cubic".

@doc raw"""
    CubicVacuumEquilibrium(B₀ = 1.0)

Exact vacuum magnetic field without a symmetry direction that has nested toroidal flux surfaces, in
the coordinates ``(λ, β, φ)`` of its field lines. Based on O. E. López,
[arXiv:2610.29921](https://arxiv.org/abs/2610.29921).

With ``u + i v = ζ = \sqrt{λ} \, e^{i φ}`` and
```math
\mathbf{N} = \big( 1 - ζ^2 , \, i (1 + ζ^2) , \, 2 ζ \big)^T , \qquad
H = 2 ζ^2 + 2 i ζ^3 , \qquad
κ = \frac{4 λ u (1 - v)}{(1 + λ)^2}
```
the map to cartesian coordinates is
```math
\mathbf{x} (λ, β, φ) = \frac{\operatorname{Re} (H \bar{\mathbf{N}})}{(1 + λ)^2}
+ \frac{β - κ}{1 + λ} \, (2 u , \, 2 v , \, λ - 1)^T .
```
The magnetic field is ``\mathbf{B} = B_0 \nabla φ``, and the covariant components of the vector
potential are given by
```math
A (λ, β, φ) = \left( 0 , \, \tfrac{1}{2} B_0 \log λ , \, 0 \right)^T .
```

``λ`` and ``β`` are constant on a field line and ``φ`` runs along it. The flux label is
``ψ = 900 (λ - \frac{3}{20})^2 + 100 (β - \frac{1}{50})^2``, which is 0 on the magnetic axis and 1 on
the boundary. The angles of [`flux_surface`](@ref) are those of
```math
λ = \frac{3}{20} + \frac{\sqrt{ψ}}{30} \cos θ , \qquad
β = \frac{1}{50} + \frac{\sqrt{ψ}}{10} \sin θ , \qquad
φ = ζ ,
```
and it throws an `ArgumentError` for a label outside ``[0, 1]``. The pressure is 0 and the
[`rotational_transform`](@ref) is ``-1`` on every surface.

Parameters:
* `B₀`: strength of the field, finite and not zero; any other value throws an `ArgumentError`

The chart is right-handed and ``φ`` has the period ``2π``. The paper shows that the map is one-to-one
inside the boundary, and [`from_cartesian`](@ref) inverts it there. The formulas hold beyond the
boundary, where the map is not one-to-one everywhere. They throw a `DomainError` for ``λ < 0`` and are
singular at ``λ = 0`` and where ``ζ`` is a double root of the cubic
``\mathbf{N} (ζ) \cdot \mathbf{x} = H (ζ)``.
"""
struct CubicVacuumEquilibrium{T <: Real} <: MappedEquilibrium
    name::String
    B₀::T

    function CubicVacuumEquilibrium{T}(B₀::T) where {T <: Real}
        isfinite(B₀) && !iszero(B₀) ||
            throw(ArgumentError("B₀ must be finite and not zero, got $B₀"))
        new("CubicVacuumEquilibrium", B₀)
    end
end

function CubicVacuumEquilibrium(B₀::Real = 1.0)
    B₀ = float(B₀)
    CubicVacuumEquilibrium{typeof(B₀)}(B₀)
end

function Base.show(io::IO, equ::CubicVacuumEquilibrium)
    print(io, "Exact Vacuum Field from a Cubic with\n")
    print(io, "  B₀ = ", equ.B₀)
end

# The map of the docstring in real arithmetic, with the powers of ζ from the multiples of φ.
function _cubic_vacuum_map(ξ)
    λ, β, φ = ξ
    σ = sqrt(λ)
    v, u = σ .* sincos(φ)
    im₂, re₂ = λ .* sincos(2φ)
    im₃, re₃ = (λ * σ) .* sincos(3φ)
    κ = 4 * λ * u * (1 - v) / (1 + λ)^2
    reH, imH = 2 * (re₂ - im₃), 2 * (im₂ + re₃)
    reN = SVector(1 - re₂, -im₂, 2 * u)
    imN = SVector(-im₂, 1 + re₂, 2 * v)
    (reH * reN + imH * imN) / (1 + λ)^2 + (β - κ) / (1 + λ) * SVector(2 * u, 2 * v, λ - 1)
end

x¹(ξ::AbstractVector, ::CubicVacuumEquilibrium) = _cubic_vacuum_map(ξ)[1]
x²(ξ::AbstractVector, ::CubicVacuumEquilibrium) = _cubic_vacuum_map(ξ)[2]
x³(ξ::AbstractVector, ::CubicVacuumEquilibrium) = _cubic_vacuum_map(ξ)[3]
_map(::CubicVacuumEquilibrium, ξ) = _cubic_vacuum_map(ξ)

A₁(ξ::AbstractVector, ::CubicVacuumEquilibrium) = zero(eltype(ξ))
A₂(ξ::AbstractVector, equ::CubicVacuumEquilibrium) = equ.B₀ * log(ξ[1]) / 2
A₃(ξ::AbstractVector, ::CubicVacuumEquilibrium) = zero(eltype(ξ))

orientation(::CubicVacuumEquilibrium) = 1
GeometricBase.periodic(::CubicVacuumEquilibrium) = SVector(false, false, true)
minx³(::AbstractVector{T}, ::CubicVacuumEquilibrium) where {T} = zero(T)
maxx³(::AbstractVector{T}, ::CubicVacuumEquilibrium) where {T} = 2 * T(π)

# The rational numbers keep the type and the precision of the coordinates.
function flux_label(ξ::AbstractVector, ::CubicVacuumEquilibrium)
    900 * (float(ξ[1]) - 3 // 20)^2 + 100 * (float(ξ[2]) - 1 // 50)^2
end

boundary_label(equ::CubicVacuumEquilibrium) = one(equ.B₀)

pressure(ξ::AbstractVector, equ::CubicVacuumEquilibrium) = zero(flux_label(ξ, equ))

function _check_label(ψ, equ::CubicVacuumEquilibrium)
    0 ≤ ψ ≤ 1 || _no_flux_surface(ψ, equ)
end

function flux_surface(ψ::Real, θ::Real, ζ::Real, equ::CubicVacuumEquilibrium)
    _check_label(ψ, equ)
    ψ, θ, ζ = _float_arguments(ψ, θ, ζ, equ.B₀)
    r = sqrt(ψ)
    [3 // 20 + r * cos(θ) / 30, 1 // 50 + r * sin(θ) / 10, ζ]
end

# On the surface with the label 0 every θ gives the same point.
function magnetic_axis(ζ::Real, equ::CubicVacuumEquilibrium)
    flux_surface(zero(equ.B₀), zero(equ.B₀), ζ, equ)
end

function rotational_transform(ψ::Real, equ::CubicVacuumEquilibrium)
    _check_label(ψ, equ)
    convert(float(promote_type(typeof(ψ), typeof(equ.B₀))), -1)
end
