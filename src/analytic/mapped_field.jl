# Fields in a chart that is given by its map alone. Every quantity is evaluated at the point from
# nested forward-mode derivatives of the map and of the potentials, without a symbolic trace and
# without generated code. The documentation page "Code Generation" compares the two ways.

"""
    MappedEquilibrium

Supertype of the equilibria whose chart is given by its map to cartesian coordinates alone, for a
chart without an inverse in closed form or with a map that is too long for the symbolic trace.

A subtype `E` defines

* `x¹(ξ, equ::E)`, `x²`, `x³`: the map,
* `A₁(ξ, equ::E)`, `A₂`, `A₃`: the covariant components of the vector potential, and
* `periodic(equ::E)`: an `SVector{3, Bool}` that says which coordinates have the period 2π,

and may define

* `φ(ξ, equ::E)`: the electrostatic potential, 0 by default,
* `orientation(equ::E)`: -1 for a left-handed chart. It is +1 by default, and may depend on the
  instance. The sign of the field comes from the map and does not need it,
* `minx¹(ξ, equ::E)` to `maxx³`: the bounds of the coordinates,
* `get_functions(equ::E)`: the coordinate helpers, and
* the flux functions [`flux_label`](@ref), [`boundary_label`](@ref), [`magnetic_axis`](@ref) and
  [`flux_surface`](@ref), without which the chart has no inverse.

These methods are called with the dual numbers of ForwardDiff as coordinates, so they must accept any
real number type. They may branch on the value of a coordinate.

[`FieldFunctions`](@ref) gives every quantity of such an equilibrium, and the metric coefficients
`g₁₁(ξ, equ)` to `g₃₃(ξ, equ)` and the volume element `J(ξ, equ)` come from the map. A perturbation
throws an `ArgumentError`.

[`from_cartesian`](@ref) solves the equations of the map by Newton's method, for the points on and
inside the boundary. It throws an `ArgumentError` for every other point and for an equilibrium without
the flux functions. It needs a map that is one-to-one with a regular derivative on this region, and
formulas that hold up to four times the flux label of the boundary, counted from the one of the axis.
For a point of ForwardDiff's dual numbers it gives the derivatives of the inverse map too.
"""
abstract type MappedEquilibrium <: AnalyticEquilibrium end

# The derivative index is the last one, as in the generated functions. The third and the fourth index
# go through a flat vector of a static size, without which nested derivatives are not inferred.
_derivative(f::F, ξ) where {F} = ForwardDiff.jacobian(f, ξ)
function _matrix_derivative(f::F, ξ) where {F}
    SArray{Tuple{3, 3, 3}}(_derivative(η -> SVector{9}(f(η)), ξ))
end
function _second_matrix_derivative(f::F, ξ) where {F}
    SArray{Tuple{3, 3, 3, 3}}(_derivative(η -> SVector{27}(_matrix_derivative(f, η)), ξ))
end

_map(equ, ξ) = SVector(x¹(ξ, equ), x²(ξ, equ), x³(ξ, equ))
_potential(equ, ξ) = SVector(A₁(ξ, equ), A₂(ξ, equ), A₃(ξ, equ))
_tangent(equ, ξ) = _derivative(η -> _map(equ, η), ξ)
_volume(equ, ξ) = abs(det(_tangent(equ, ξ)))
function _metric(equ, ξ)
    F = _tangent(equ, ξ)
    transpose(F) * F
end
_inverse_metric(equ, ξ) = inv(_metric(equ, ξ))
_potential_derivative(equ, ξ) = _derivative(η -> _potential(equ, η), ξ)

function _two_form(equ, ξ)
    D = _potential_derivative(equ, ξ)
    (transpose(D) - D) / 2
end

# The signed determinant, so the field has the right sign in a left-handed chart too.
function _contravariant(F, equ, ξ)
    D = _potential_derivative(equ, ξ)
    SVector(D[3, 2] - D[2, 3], D[1, 3] - D[3, 1], D[2, 1] - D[1, 2]) / det(F)
end
_contravariant(equ, ξ) = _contravariant(_tangent(equ, ξ), equ, ξ)
function _magnetic_field(equ, ξ)
    F = _tangent(equ, ξ)
    B♯ = _contravariant(F, equ, ξ)
    F, B♯, F * B♯
end
function _physical(equ, ξ)
    _, _, B♮ = _magnetic_field(equ, ξ)
    B♮
end
function _covariant(equ, ξ)
    F, _, B♮ = _magnetic_field(equ, ξ)
    transpose(F) * B♮
end
_magnitude(equ, ξ) = norm(_physical(equ, ξ))
_magnitude_gradient(equ, ξ) = ForwardDiff.gradient(η -> _magnitude(equ, η), ξ)

function _unit_contravariant(equ, ξ)
    _, B♯, B♮ = _magnetic_field(equ, ξ)
    B♯ / norm(B♮)
end
function _unit_physical(equ, ξ)
    _, _, B♮ = _magnetic_field(equ, ξ)
    B♮ / norm(B♮)
end
function _unit_covariant(equ, ξ)
    F, _, B♮ = _magnetic_field(equ, ξ)
    (transpose(F) * B♮) / norm(B♮)
end
_unit_covariant_derivative(equ, ξ) = _derivative(η -> _unit_covariant(equ, η), ξ)

# The physical components of a, which is ∂ᵢx × b for the first coordinate direction that is not
# parallel to b. With b = bʲ ∂ⱼx this is the sum of bʲ ∂ᵢx × ∂ⱼx over j ≠ i. In this form it is zero
# exactly where the two components of b are, while ∂ᵢx × b leaves a rounding error there.
function _perpendicular_frame(equ, ξ)
    F, B♯, B♮ = _magnetic_field(equ, ξ)
    B = norm(B♮)
    b♯, b♮ = B♯ / B, B♮ / B
    ∂₁, ∂₂, ∂₃ = F[:, 1], F[:, 2], F[:, 3]
    a = b♯[2] * cross(∂₁, ∂₂) + b♯[3] * cross(∂₁, ∂₃)
    iszero(a) && (a = b♯[1] * cross(∂₂, ∂₁) + b♯[3] * cross(∂₂, ∂₃))
    F, b♮, a / norm(a)
end
function _first_perpendicular(equ, ξ)
    _, _, a♮ = _perpendicular_frame(equ, ξ)
    a♮
end
function _second_perpendicular(equ, ξ)
    _, b♮, a♮ = _perpendicular_frame(equ, ξ)
    cross(b♮, a♮)
end
function _first_perpendicular_covariant(equ, ξ)
    F, _, a♮ = _perpendicular_frame(equ, ξ)
    transpose(F) * a♮
end
function _first_perpendicular_contravariant(equ, ξ)
    F, _, a♮ = _perpendicular_frame(equ, ξ)
    F \ a♮
end
function _second_perpendicular_covariant(equ, ξ)
    F, b♮, a♮ = _perpendicular_frame(equ, ξ)
    transpose(F) * cross(b♮, a♮)
end
function _second_perpendicular_contravariant(equ, ξ)
    F, b♮, a♮ = _perpendicular_frame(equ, ξ)
    F \ cross(b♮, a♮)
end

_electric(equ, ξ) = -ForwardDiff.gradient(η -> φ(η, equ), ξ)

# Without these methods the metric is the identity, which is the default of a cartesian chart.
for (i, row) in enumerate(((:g₁₁, :g₁₂, :g₁₃), (:g₂₁, :g₂₂, :g₂₃), (:g₃₁, :g₃₂, :g₃₃))),
    (j, name) in enumerate(row)

    @eval function $name(ξ::AbstractVector, equ::MappedEquilibrium)
        _metric(equ, _coordinates(ξ))[$i, $j]
    end
end
J(ξ::AbstractVector, equ::MappedEquilibrium) = _volume(equ, _coordinates(ξ))

# Integers become floating-point numbers, because a derivative is no integer.
_coordinates(ξ) = float.(SVector{3}(ξ))

"""
How a [`MappedEquilibrium`](@ref) gives each quantity of a [`FieldFunctions`](@ref), as functions of
`(equ, ξ)`. The keys are the [`FIELD_FUNCTION_NAMES`](@ref).
"""
const MAPPED_FUNCTIONS = (
    # chart
    to_cartesian = _map,
    from_cartesian = (equ, x) -> _inverse_map(equ, x),
    DF = _tangent,
    DF̄ = (equ, ξ) -> inv(_tangent(equ, ξ)),
    J = _volume,
    rangemin = (equ, ξ) -> SVector(minx¹(ξ, equ), minx²(ξ, equ), minx³(ξ, equ)),
    rangemax = (equ, ξ) -> SVector(maxx¹(ξ, equ), maxx²(ξ, equ), maxx³(ξ, equ)),

    # metric
    g♭ = _metric,
    g♯ = _inverse_metric,
    Dg♭ = (equ, ξ) -> _matrix_derivative(η -> _metric(equ, η), ξ),
    Dg♯ = (equ, ξ) -> _matrix_derivative(η -> _inverse_metric(equ, η), ξ),
    DDg♭ = (equ, ξ) -> _second_matrix_derivative(η -> _metric(equ, η), ξ),
    DDg♯ = (equ, ξ) -> _second_matrix_derivative(η -> _inverse_metric(equ, η), ξ),

    # vector potential and scalar potential
    A♭ = _potential,
    A♯ = (equ, ξ) -> _inverse_metric(equ, ξ) * _potential(equ, ξ),
    DA♭ = _potential_derivative,
    DDA♭ = (equ, ξ) -> _matrix_derivative(η -> _potential_derivative(equ, η), ξ),
    φ = (equ, ξ) -> φ(ξ, equ),

    # magnetic field
    B = _magnitude,
    DB = _magnitude_gradient,
    DDB = (equ, ξ) -> _derivative(η -> _magnitude_gradient(equ, η), ξ),
    B♭ = _covariant,
    B♯ = _contravariant,
    B♮ = _physical,
    B♭♭ = _two_form,
    DB♭ = (equ, ξ) -> _derivative(η -> _covariant(equ, η), ξ),

    # unit magnetic field
    b♭ = _unit_covariant,
    b♯ = _unit_contravariant,
    b♮ = _unit_physical,
    Db♭ = _unit_covariant_derivative,
    Db♮ = (equ, ξ) -> _derivative(η -> _unit_physical(equ, η), ξ),
    DDb♭ = (equ, ξ) -> _matrix_derivative(η -> _unit_covariant_derivative(equ, η), ξ),

    # perpendicular frame
    a♭ = _first_perpendicular_covariant,
    a♯ = _first_perpendicular_contravariant,
    a♮ = _first_perpendicular,
    c♭ = _second_perpendicular_covariant,
    c♯ = _second_perpendicular_contravariant,
    c♮ = _second_perpendicular,

    # electric field
    E♭ = _electric,
    E♯ = (equ, ξ) -> _inverse_metric(equ, ξ) * _electric(equ, ξ),
    DE♭ = (equ, ξ) -> _derivative(η -> _electric(equ, η), ξ)
)

"""
    MappedFunction(f, equ)

A quantity `f(equ, ξ)` of a [`MappedEquilibrium`](@ref), called with the arguments of a
[`FieldFunction`](@ref) and with the same conversions: the coordinates become an `SVector` and the
result gets the type `float(eltype(ξ))`.
"""
struct MappedFunction{F, ET}
    f::F
    equ::ET
end

@inline function (fun::MappedFunction)(t, ξ::AbstractVector)
    _astype(float(eltype(ξ)), fun.f(fun.equ, _coordinates(ξ)))
end
@inline (fun::MappedFunction)(t, ξ₁, ξ₂, ξ₃) = fun(t, SVector(ξ₁, ξ₂, ξ₃))

# The keywords are those of the symbolic generator. Nothing is generated here, so they change nothing.
function FieldFunctions(equ::MappedEquilibrium,
        pert::AnalyticPerturbation = ZeroPerturbation();
        cse = true, cache_module = @__MODULE__, cache = true)
    pert isa ZeroPerturbation || throw(ArgumentError(
        "$(typeof(equ)) is given by the map of its chart and takes no perturbation"))

    names = parameter_names(equ)
    par = NamedTuple{names}(map(name -> getfield(equ, name), names))
    crd = if hasmethod(get_functions, Tuple{typeof(equ)})
        map(f -> MappedFunction((equ, ξ) -> f(ξ, equ), equ), get_functions(equ))
    else
        NamedTuple()
    end
    fns = map(f -> MappedFunction(f, equ), MAPPED_FUNCTIONS)

    FieldFunctions(equ, pert, par, crd,
        GeometricBase.periodic(equ), orientation(equ), fns)
end

# The inverse map
#
# The flux functions bound the region where the map is one-to-one, and give the points from which
# Newton's method starts. A solution outside the boundary is refused, because the equations can have
# several solutions there.

# The points from which Newton's method starts, in the order of the attempts, and the size of the
# numbers in the map, which sets its rounding error.
function _starts(equ::MappedEquilibrium, x::SVector{3, T}) where {T}
    nθ, nζ = 8, 64
    ψ₁ = T(boundary_label(equ))
    angle(i, n) = 2 * T(π) * i / n
    axis = (SVector{3, T}(magnetic_axis(angle(j, nζ), equ)) for j in 1:nζ)
    boundary = (SVector{3, T}(flux_surface(ψ₁, angle(i, nθ), angle(j, nζ), equ))
    for i in 1:nθ, j in 1:nζ)
    distance(ξ) = norm(_map(equ, ξ) - x)
    starts = (argmin(distance, axis), argmin(distance, boundary))
    starts, maximum(ξ -> norm(_map(equ, ξ)), boundary)
end

# Whether the iteration may go to `ξ`. The formulas of the map must hold there. `label` is the flux label
# in the scale that is 0 on the axis and 1 on the boundary, here and below.
_allowed(::MappedEquilibrium, ξ, label) = label(ξ) ≤ 4

# Whether the solution `ξ` is a point on or inside the boundary. A point of the boundary itself can come
# back with a label above 1 by rounding. `size` is the size of the numbers in the map.
function _inside(::MappedEquilibrium, ξ::SVector{3, T}, label, size) where {T}
    label(ξ) ≤ 1 + 1024 * eps(T)
end

function _inverse_map(equ, x::SVector{3, T}) where {T}
    all(isfinite, x) || throw(ArgumentError("the point $x is not finite"))

    ψ₀ = T(flux_label(magnetic_axis(zero(T), equ), equ))
    ψ₁ = T(boundary_label(equ))
    label(ξ) = (T(flux_label(ξ, equ)) - ψ₀) / (ψ₁ - ψ₀)

    starts, size = _starts(equ, x)
    scale = norm(x) + size
    outside() = ArgumentError("the point $x is not inside the boundary of $(typeof(equ))")
    # the norm of a finite point can overflow, and then no residual says that a solution is right
    isfinite(scale) || throw(outside())

    for start in starts
        ξ, residual = _newton(equ, x, start, label, 8 * eps(T) * scale)
        if residual ≤ 64 * eps(T) * scale && _inside(equ, ξ, label, size)
            per = GeometricBase.periodic(equ)
            return SVector{3, T}(ntuple(
                i -> per[i] ? _periodic_coordinate(ξ[i]) : ξ[i], Val(3)))
        end
    end
    throw(outside())
end

# The solution at the value of a dual number, with the derivative of the inverse function. The
# iteration itself gives no derivative, because its start and its stop depend on the value alone.
function _inverse_map(equ, x::SVector{3, <:ForwardDiff.Dual})
    value = ForwardDiff.value.(x)
    ξ = _inverse_map(equ, value)
    ξ + _tangent(equ, ξ) \ (x - value)
end

# Newton's method for `_map(equ, ξ) = x`, with a step that is halved until the residual falls. The
# trial points stay where `_allowed` holds. The residual falls by about `fraction * residual`, which is a
# rounding error for a fraction below `eps(T)`, so the halving ends there.
function _newton(equ, x::SVector{3, T}, ξ, label, tolerance) where {T}
    residual = norm(_map(equ, ξ) - x)
    for _ in 1:100
        residual ≤ tolerance && break
        step = SVector{3, T}(_tangent(equ, ξ) \ (_map(equ, ξ) - x))
        previous = residual
        fraction = one(T)
        while residual == previous && fraction ≥ eps(T)
            trial = ξ - fraction * step
            if _allowed(equ, trial, label)
                d = norm(_map(equ, trial) - x)
                d < residual && ((ξ, residual) = (trial, d))
            end
            fraction /= 2
        end
        residual < previous || break
    end
    ξ, residual
end

# The coordinate in [0, 2π). `mod` gives 2π itself for a small negative number.
function _periodic_coordinate(ξ::T) where {T}
    period = 2 * T(π)
    reduced = mod(ξ, period)
    reduced < period ? reduced : zero(T)
end

function from_cartesian(x::AbstractVector, equ::MappedEquilibrium)
    Vector(_inverse_map(equ, _coordinates(x)))
end
