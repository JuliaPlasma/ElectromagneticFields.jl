using ElectromagneticFields
using LinearAlgebra
using Random
using StaticArrays
using Test

using ElectromagneticFields: FIELD_FUNCTION_NAMES, ForwardDiff

include("../helpers/allocations.jl")

module MappedCharts

using ElectromagneticFields
using StaticArrays: SVector
import ElectromagneticFields: A₁, A₂, A₃, φ, x¹, x², x³, X, get_functions, orientation
import ElectromagneticFields: boundary_label, flux_label, flux_surface, magnetic_axis
import ElectromagneticFields: periodic

# An equilibrium of the package, seen through its map and its potentials alone.
struct Seen{ET} <: MappedEquilibrium
    name::String
    equ::ET
end
Seen(equ) = Seen("Seen", equ)

for f in (:x¹, :x², :x³, :A₁, :A₂, :A₃, :φ)
    @eval $f(ξ::AbstractVector, seen::Seen) = $f(ξ, seen.equ)
end
orientation(seen::Seen) = orientation(seen.equ)
periodic(seen::Seen) = periodic(seen.equ)

# The Solov'ev equilibrium has flux functions too. Its label is negative inside the boundary.
flux_label(ξ::AbstractVector, seen::Seen{<:SolovevEquilibrium}) = flux_label(ξ, seen.equ)
boundary_label(seen::Seen{<:SolovevEquilibrium}) = boundary_label(seen.equ)
magnetic_axis(ζ::Real, seen::Seen{<:SolovevEquilibrium}) = magnetic_axis(ζ, seen.equ)
function flux_surface(ψ::Real, θ::Real, ζ::Real, seen::Seen{<:SolovevEquilibrium})
    flux_surface(ψ, θ, ζ, seen.equ)
end

# A curved chart, whose field is along the first coordinate direction. `s = -1` reverses the third
# coordinate, so the orientation belongs to the instance and not to the type.
struct Along{T <: Real} <: MappedEquilibrium
    name::String
    s::T
end
Along(s) = Along("Along", s)

x¹(ξ::AbstractVector, ::Along) = 2 * ξ[1] + ξ[2]^2
x²(ξ::AbstractVector, ::Along) = ξ[2] + sin(ξ[1])
x³(ξ::AbstractVector, equ::Along) = equ.s * ξ[3] + ξ[1]^2
A₁(ξ::AbstractVector, ::Along) = zero(ξ[1])
A₂(ξ::AbstractVector, ::Along) = zero(ξ[1])
A₃(ξ::AbstractVector, ::Along) = ξ[2] + ξ[2]^3
orientation(equ::Along) = Int(sign(equ.s))
periodic(::Along) = SVector(false, false, false)
get_functions(::Along) = (X = X,)
X(ξ::AbstractVector, equ::Along) = equ.s * ξ[3]

# A torus whose cross-section is the unit disc, bent by two shears. Each shear is one-to-one and keeps
# areas, so the map is one-to-one. The label is 5 on the axis and 6 on the boundary, and the formulas
# hold up to 9, which is four times the boundary counted from the axis, and no further.
struct Bent <: MappedEquilibrium
    name::String
    c::Float64
    a::Float64
end
Bent(c, a) = Bent("Bent", c, a)

function section(ξ, equ::Bent)
    flux_label(ξ, equ) ≤ 9.001 || throw(DomainError(ξ, "no point of the chart"))
    X = ξ[1] + equ.c * ξ[2]^2
    X, ξ[2] + equ.a * X^3
end
x¹(ξ::AbstractVector, equ::Bent) = (20 + section(ξ, equ)[1]) * cos(ξ[3])
x²(ξ::AbstractVector, equ::Bent) = (20 + section(ξ, equ)[1]) * sin(ξ[3])
x³(ξ::AbstractVector, equ::Bent) = section(ξ, equ)[2]
A₁(ξ::AbstractVector, ::Bent) = zero(ξ[1])
A₂(ξ::AbstractVector, ::Bent) = ξ[1]
A₃(ξ::AbstractVector, ::Bent) = zero(ξ[1])
orientation(::Bent) = -1
periodic(::Bent) = SVector(false, false, true)
flux_label(ξ::AbstractVector, ::Bent) = 5 + ξ[1]^2 + ξ[2]^2
boundary_label(::Bent) = 6.0
function flux_surface(ψ::Real, θ::Real, ζ::Real, ::Bent)
    [sqrt(ψ - 5) * cos(θ), sqrt(ψ - 5) * sin(θ), ζ]
end
magnetic_axis(ζ::Real, ::Bent) = [0.0, 0.0, ζ]

# A torus whose cross-section is stretched along u. The derivative f′(u) = u²(1 - u²)² + δ is positive,
# so the map is one-to-one, but it is δ on the axis and on a part of the boundary.
struct Flat <: MappedEquilibrium
    name::String
    δ::Float64
end
Flat(δ) = Flat("Flat", δ)

radius(ξ, equ::Flat) = 20 + ξ[1]^3 / 3 - 2 * ξ[1]^5 / 5 + ξ[1]^7 / 7 + equ.δ * ξ[1]
x¹(ξ::AbstractVector, equ::Flat) = radius(ξ, equ) * cos(ξ[3])
x²(ξ::AbstractVector, equ::Flat) = radius(ξ, equ) * sin(ξ[3])
x³(ξ::AbstractVector, ::Flat) = ξ[2]
A₁(ξ::AbstractVector, ::Flat) = zero(ξ[1])
A₂(ξ::AbstractVector, ::Flat) = ξ[1]
A₃(ξ::AbstractVector, ::Flat) = zero(ξ[1])
orientation(::Flat) = -1
periodic(::Flat) = SVector(false, false, true)
flux_label(ξ::AbstractVector, ::Flat) = ξ[1]^2 + ξ[2]^2
boundary_label(::Flat) = 1.0
function flux_surface(ψ::Real, θ::Real, ζ::Real, ::Flat)
    [sqrt(ψ) * cos(θ), sqrt(ψ) * sin(θ), ζ]
end
magnetic_axis(ζ::Real, ::Flat) = [0.0, 0.0, ζ]

# A chart that does not say which of its coordinates are periodic.
struct Unanswered <: MappedEquilibrium
    name::String
end
for f in (:x¹, :x², :x³, :A₁, :A₂, :A₃)
    @eval $f(ξ::AbstractVector, ::Unanswered) = ξ[1]
end

end

using .MappedCharts: Along, Bent, Flat, Seen, Unanswered

@testset "$(rpad("Names", 60))" begin
    @test Base.isexported(ElectromagneticFields, :MappedEquilibrium)
    @test MappedEquilibrium <: ElectromagneticFields.AnalyticEquilibrium
end

# The charts are a left-handed one, one with a scalar potential, and one with a vector parameter.
const SEEN = ((AxisymmetricTokamakToroidalEquilibrium(), SVector(0.3, 0.7, 0.4)),
    (PenningTrapAsymmetricEquilibrium(), SVector(0.3, -0.7, 0.4)),
    (SolovevEquilibriumITER(), SVector(1.1, 0.1, 0.4)))

@testset "$(rpad("The symbolic generator: $(nameof(typeof(equ)))", 60))" for (equ, ξ) in SEEN
    symbolic, mapped = FieldFunctions(equ), FieldFunctions(Seen(equ))
    @test keys(functions(mapped)) == FIELD_FUNCTION_NAMES
    @test orientation(mapped) == orientation(symbolic)
    @test periodic(mapped) == periodic(symbolic)

    # a map needs no inverse and no bounds, so these three are not compared
    @testset "$name" for name in setdiff(FIELD_FUNCTION_NAMES,
        (:from_cartesian, :rangemin, :rangemax))
        f = getfield(ElectromagneticFields, name)
        a, b = f(mapped, 0.0, ξ), f(symbolic, 0.0, ξ)
        @test typeof(a) == typeof(b)
        @test norm(a - b) ≤ 1E-11 * max(norm(b), 1)
        @test f(mapped, 0.0, ξ...) == a
        @test f(mapped, 0.0, Vector(ξ)) == a
        @test eltype(f(mapped, 0.0f0, Float32.(ξ))) == Float32
        @test min_allocated(f, mapped, 0.0, ξ) == 0
    end
    @test rangemin(mapped, ξ) == fill(-Inf, 3) && rangemax(mapped, ξ) == fill(Inf, 3)

    # the metric and the volume element without a built field
    seen = equilibrium(mapped)
    metric = ElectromagneticFields.g(ξ, seen)
    @test norm(metric - g♭(symbolic, 0.0, ξ)) ≤ 1E-11 * norm(metric)
    @test J(ξ, seen) ≈ J(symbolic, 0.0, ξ) rtol = 1E-11
    @test J(ξ, seen) > 0
    @test to_cartesian(ξ, seen) ≈ to_cartesian(symbolic, 0.0, ξ) rtol = 1E-14
end

# b is parallel to ∂₁x everywhere, so the frame comes from ∂₂x.
@testset "$(rpad("A field along the first coordinate direction", 60))" begin
    for s in (1.0, -3.0), ξ in (SVector(0.3, 0.7, 0.4), SVector(-1.1, 0.2, 2.0))

        field = FieldFunctions(Along(s))
        F = DF(field, 0.0, ξ)
        b = s * F[:, 1] / abs(s) / norm(F[:, 1])
        @test b♮(field, 0.0, ξ) ≈ b rtol = 1E-14
        @test B♯(field, 0.0, ξ) ≈ [(1 + 3 * ξ[2]^2) / det(F), 0, 0] rtol = 1E-14
        a = cross(F[:, 2], b)
        @test a♮(field, 0.0, ξ) ≈ a / norm(a) rtol = 1E-14
        @test c♮(field, 0.0, ξ) ≈ cross(b, a) / norm(a) rtol = 1E-14
        @test F * a♯(field, 0.0, ξ) ≈ a / norm(a) rtol = 1E-13
        @test F' * c♮(field, 0.0, ξ) ≈ c♭(field, 0.0, ξ) rtol = 1E-13

        # the orientation of this instance, and the coordinate helper of the type
        @test orientation(field) == sign(s)
        @test orientation(field) * J(field, 0.0, ξ) ≈ det(F) rtol = 1E-14
        @test coordinates(field).X(0.0, ξ) == s * ξ[3]
        @test keys(coordinates(field)) == (:X,)
    end
end

@testset "$(rpad("Construction", 60))" begin
    entries = length(ElectromagneticFields.FIELD_CACHE)
    equ = Along(2.0)
    field = FieldFunctions(equ)
    @test length(ElectromagneticFields.FIELD_CACHE) == entries
    @test equilibrium(field) === equ
    @test perturbation(field) isa ZeroPerturbation
    @test parameters(field) == (s = 2.0,)
    @test isempty(coordinates(FieldFunctions(Seen(ThetaPinchEquilibrium()))))
    @test occursin("Parameters", repr(field))

    # the keywords of the generator are accepted
    ξ = SVector(0.3, 0.7, 0.4)
    other = FieldFunctions(equ; cse = false, cache = false, cache_module = Main)
    @test B♮(other, 0.0, ξ) == B♮(field, 0.0, ξ)

    @test_throws r"^ArgumentError: .* takes no perturbation" FieldFunctions(
        equ, EzCosZPerturbation(0.1))

    err = try
        FieldFunctions(Unanswered("Unanswered"))
    catch e
        e
    end
    @test err isa MethodError && err.f === periodic

    # integers give the values of the same floating-point numbers
    @test B♮(field, 0, [1, 2, 3]) == B♮(field, 0.0, [1.0, 2.0, 3.0])
    @test J([1, 2, 3], equ) == J([1.0, 2.0, 3.0], equ)
end

# The label of this equilibrium is 0 on the boundary and negative inside it.
@testset "$(rpad("Inverse map: a label that is negative inside", 60))" begin
    equ = Seen(SolovevEquilibriumITER())
    field = FieldFunctions(equ)
    ψ₀ = flux_label(magnetic_axis(0.0, equ), equ)
    for f in (0.0, 0.3, 1.0), θ in (0.4, 2.5, 3.9), ζ in (0.1, 4.4)
        ξ = flux_surface(ψ₀ * (1 - f), θ, ζ, equ)
        x = to_cartesian(field, 0.0, ξ)
        @test from_cartesian(field, 0.0, x) ≈ ξ atol = 1E-12
    end
    for θ in (0.4, 2.5, 3.9)
        ξ = flux_surface(0.0, θ, 0.3, equ)
        axis = magnetic_axis(0.3, equ)
        x = to_cartesian(field, 0.0, axis + 1.01 * (ξ - axis))
        @test_throws r"^ArgumentError: .* is not inside the boundary" from_cartesian(
            field, 0.0, x)
    end
end

# Newton's method with full steps, or from the axis or the boundary alone, misses some of these points.
@testset "$(rpad("Inverse map: a strongly bent chart", 60))" begin
    rng = Xoshiro(2610)
    for equ in (Bent(1.0, 1.0), Bent(3.0, 0.1))
        field = FieldFunctions(equ)
        @test all(1:2000) do _
            ξ = SVector{3}(flux_surface(5 + rand(rng), 2π * rand(rng), 2π * rand(rng), equ))
            x = to_cartesian(field, 0.0, ξ)
            norm(from_cartesian(field, 0.0, x) - ξ) ≤ 1E-10
        end
    end
end

# A full step is about 1/δ times the distance to the solution here, so it is halved many times.
@testset "$(rpad("Inverse map: a nearly singular derivative", 60))" begin
    for δ in (1.0, 1E-3, 1E-6, 1E-9, 1E-12)
        field = FieldFunctions(Flat(δ))
        for u in (-0.9, -0.6, -0.3, 0.1, 0.35, 0.5, 0.8), v in (-0.3, 0.0, 0.4)

            ξ = SVector(u, v, 0.4)
            @test from_cartesian(field, 0.0, to_cartesian(field, 0.0, ξ)) ≈ ξ atol = 1E-10
        end
    end
end

# The derivatives of the inverse map with respect to the cartesian point.
@testset "$(rpad("Inverse map: derivatives", 60))" begin
    for (equ, ξ) in ((CubicVacuumEquilibrium(), SVector(0.155, 0.03, 0.7)),
        (Bent(1.0, 1.0), SVector(0.3, -0.4, 6.1)))
        field = FieldFunctions(equ)
        inverse(x) = from_cartesian(field, 0.0, x)
        x = to_cartesian(field, 0.0, ξ)
        derivative = ForwardDiff.jacobian(inverse, x)
        @test derivative ≈ DF̄(field, 0.0, ξ) rtol = 1E-12
        @test ForwardDiff.jacobian(y -> from_cartesian(y, equ), x) ≈ derivative rtol = 1E-12

        # the second derivatives, from DF̄ and the chain rule
        second = ForwardDiff.jacobian(y -> SVector{9}(ForwardDiff.jacobian(inverse, y)), x)
        chain = ForwardDiff.jacobian(η -> SVector{9}(DF̄(field, 0.0, η)), ξ) * derivative
        @test second ≈ chain rtol = 1E-10

        # a dual number does not change the value
        seeded = inverse(ForwardDiff.Dual.(x, 1.0))
        @test ForwardDiff.value.(seeded) == inverse(x)
        @test_throws r"^ArgumentError: the point .* is not inside the boundary" inverse(
            ForwardDiff.Dual.(2 * x, 1.0))
    end
end

@testset "$(rpad("Inverse map: an equilibrium without flux functions", 60))" begin
    equ = Seen(AxisymmetricTokamakToroidalEquilibrium())
    for (x, message) in (
        (SVector(1.3, 0.2, 0.1), r"^ArgumentError: magnetic_axis is not defined for"),
        (SVector(NaN, 0.2, 0.1), r"^ArgumentError: the point .* is not finite"))
        @test_throws message from_cartesian(FieldFunctions(equ), 0.0, x)
        @test_throws message from_cartesian(x, equ)
    end
end

@testset "$(rpad("Inverse map: the range of a periodic coordinate", 60))" begin
    for T in (Float32, Float64, BigFloat)
        reduce(ξ) = ElectromagneticFields._periodic_coordinate(ξ)
        @test reduce(T(-1)) ≈ 2 * T(π) - 1 rtol = 4eps(T)
        @test reduce(T(7)) ≈ 7 - 2 * T(π) atol = 8eps(T)
        @test reduce(T(1)) == 1
        # the sum with 2π rounds to 2π here, which is no point of the range
        @test reduce(-eps(T)^2) == 0
        @test reduce(2 * T(π)) == 0
    end
end
