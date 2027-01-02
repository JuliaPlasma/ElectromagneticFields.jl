
# Functions of the magnetic flux. They are plain functions of the equilibrium, evaluated without
# generated code. The fallbacks here say that an equilibrium does not have the quantity; an
# equilibrium that has it adds its method next to its vector potential.

function _no_flux_function(name, equ)
    throw(ArgumentError("$name is not defined for $(typeof(equ))"))
end

function _no_flux_surface(ψ, equ)
    throw(ArgumentError("$(typeof(equ)) has no flux surface with the label $ψ"))
end

@doc raw"""
    flux_label(ξ, equ)
    flux_label(field::FieldFunctions, t, ξ)
    flux_label(field::FieldFunctions, t, ξ₁, ξ₂, ξ₃)

The flux label ``ψ`` at the chart coordinates `ξ`: a function that is constant on each flux surface,
so ``\mathbf{B} \cdot \nabla ψ = 0``, and smallest on the magnetic axis.

A point outside the flux surfaces gives the value of the formula, which is `NaN` where the formula
has no real value. The methods for a built field convert the result to `float(eltype(ξ))`.

Throws an `ArgumentError` for an equilibrium without a flux label, and for a field that was built
with a perturbation, because the perturbed field need not have the flux surfaces of its equilibrium.

See also [`boundary_label`](@ref), [`flux_surface`](@ref), [`pressure`](@ref).
"""
function flux_label(::AbstractVector, equ::AnalyticEquilibrium)
    _no_flux_function("flux_label", equ)
end

"""
    boundary_label(equ)

The [`flux_label`](@ref) of the plasma boundary of `equ`.

Throws an `ArgumentError` for an equilibrium without a flux label.
"""
boundary_label(equ::AnalyticEquilibrium) = _no_flux_function("boundary_label", equ)

"""
    magnetic_axis(ζ, equ)

The point of the magnetic axis at the toroidal angle `ζ`, as a `Vector` of chart coordinates. It is
the point with the smallest [`flux_label`](@ref) on its cross-section. `ζ` is the angle that
[`flux_surface`](@ref) takes.

Throws an `ArgumentError` for an equilibrium without this function.
"""
magnetic_axis(::Real, equ::AnalyticEquilibrium) = _no_flux_function("magnetic_axis", equ)

"""
    flux_surface(ψ, θ, ζ, equ)

The point with the poloidal angle `θ` and the toroidal angle `ζ` on the flux surface with the
[`flux_label`](@ref) `ψ`, as a `Vector` of chart coordinates. Both angles have the period 2π. Their
definition depends on the equilibrium, and the documentation of each type gives it.

Throws an `ArgumentError` for a label without a flux surface and for an equilibrium without this
function. [`ConstantTransformEquilibrium`](@ref) and [`ShearedTransformEquilibrium`](@ref) also have
the surfaces between the boundary and the last surface of the field. [`CubicVacuumEquilibrium`](@ref),
[`FieldPeriodEquilibrium`](@ref) and [`SolovevEquilibrium`](@ref) have none beyond the boundary. The
surfaces of the latter can be open at the axis of symmetry ``x = 0``, as the boundary ``ψ = 0`` of
[`SolovevEquilibriumFRC`](@ref) is, while the surfaces of that equilibrium with a label below about
``-2.376 \\cdot 10^{-4}`` are closed. An angle `θ` without a point on an open surface throws an `ArgumentError`.
"""
function flux_surface(::Real, ::Real, ::Real, equ::AnalyticEquilibrium)
    _no_flux_function("flux_surface", equ)
end

@doc raw"""
    rotational_transform(ψ, equ)

The rotational transform ``ι``, the number of poloidal turns of a field line per toroidal turn, on
the flux surface with the [`flux_label`](@ref) `ψ`.

The toroidal angle counts counter-clockwise seen from above. The poloidal angle counts clockwise
about the axis in the half-plane with ``R`` to the right and ``z`` up, so that (minor radius,
poloidal angle, toroidal angle) is right-handed.

These two angles need a magnetic axis that runs once around the ``z`` axis. For any other axis, such as
the one of [`CubicVacuumEquilibrium`](@ref) or the knotted ones of [`FieldPeriodEquilibrium`](@ref),
``ι`` is the linking number of a closed field line with the axis, divided by the number
of turns that the line makes along the axis. Both curves have the direction of ``\mathbf{B}``. Where the
first definition applies, this one gives the same number with the same sign.

Throws an `ArgumentError` for a label without a flux surface and for an equilibrium without this
function. For [`ShearedTransformEquilibrium`](@ref) it is a ratio of two integrals, and an
`ErrorException` says that they do not converge, as next to the label 1/2, or that the result
underflows to 0, as for a very large `|τ₁|`.
"""
function rotational_transform(::Real, equ::AnalyticEquilibrium)
    _no_flux_function("rotational_transform", equ)
end

# dp/dψ, which is a constant for every equilibrium here that has a pressure.
_pressure_slope(equ::AnalyticEquilibrium) = _no_flux_function("pressure", equ)

@doc raw"""
    pressure(ξ, equ)
    pressure(field::FieldFunctions, t, ξ)
    pressure(field::FieldFunctions, t, ξ₁, ξ₂, ξ₃)

The pressure ``p`` at the chart coordinates `ξ` that balances the magnetic force,
``(\nabla \times \mathbf{B}) \times \mathbf{B} = \nabla p``, in units with ``μ_0 = 1``. It is zero
on the boundary, where [`flux_label`](@ref) equals [`boundary_label`](@ref), and negative at a point
between the boundary and the last flux surface.

The methods for a built field convert the result to `float(eltype(ξ))`.

Throws an `ArgumentError` for an equilibrium without a pressure, and for a field that was built with
a perturbation.
"""
function pressure(ξ::AbstractVector, equ::AnalyticEquilibrium)
    _pressure_slope(equ) * (flux_label(ξ, equ) - boundary_label(equ))
end

for f in (:flux_label, :pressure)
    message = "$f is not defined for a field with a perturbation"

    @eval begin
        function $f(field::FieldFunctions, t, ξ::AbstractVector)
            perturbation(field) isa ZeroPerturbation || throw(ArgumentError($message))
            convert(float(eltype(ξ)), $f(ξ, equilibrium(field)))
        end

        $f(field::FieldFunctions, t, ξ₁, ξ₂, ξ₃) = $f(field, t, SVector(ξ₁, ξ₂, ξ₃))
    end
end
