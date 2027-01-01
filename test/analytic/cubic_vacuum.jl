using ElectromagneticFields
using LinearAlgebra
using Random
using StaticArrays
using Test

include("../helpers/cubic_vacuum_paper.jl")

const ANGLES = Iterators.product((0.4, 2.5, 3.9), (0.1, 1.7, 4.4))

function points(T)
    [SVector{3, T}(cubic_surface(T(ψ), θ, ζ)) for ψ in (0, 3 // 10, 1), (θ, ζ) in ANGLES]
end

@testset "$(rpad("Types and defaults", 60))" begin
    @test Base.isexported(ElectromagneticFields, :CubicVacuumEquilibrium)
    @test CubicVacuumEquilibrium <: MappedEquilibrium
    @test CubicVacuumEquilibrium() isa CubicVacuumEquilibrium{Float64}
    @test CubicVacuumEquilibrium().B₀ == 1
    for (B₀, T) in ((2, Float64), (5 // 2, Float64), (2.0f0, Float32), (big(2.0), BigFloat))
        equ = CubicVacuumEquilibrium(B₀)
        @test equ isa CubicVacuumEquilibrium{T}
        @test equ.B₀ == B₀
    end
    for B₀ in (0, 0.0, -0.0, NaN, Inf, -Inf, NaN32)
        @test_throws r"^ArgumentError: B₀ must be finite and not zero" CubicVacuumEquilibrium(B₀)
    end
    @test occursin("B₀ = -2.5", repr(CubicVacuumEquilibrium(-2.5)))

    field = FieldFunctions(CubicVacuumEquilibrium(-2.5))
    @test parameters(field) == (B₀ = -2.5,)
    @test periodic(field) === SVector(false, false, true)
    @test orientation(field) == 1
end

@testset "$(rpad("The field is that of the paper", 60))" begin
    for (T, tolerance) in ((Float32, 2.0f-5), (Float64, 1E-13), (BigFloat, big"1e-70")),
        B₀ in (1, -2.5, 1E-3, 1E3)

        equ = CubicVacuumEquilibrium(T(B₀))
        field = FieldFunctions(equ)
        scale = abs(T(B₀))
        for ξ in points(T)
            exact = T(B₀) * cubic_field(ξ)
            @test to_cartesian(field, zero(T), ξ) ≈ cubic_map(ξ) atol = tolerance
            @test to_cartesian(ξ, equ) == to_cartesian(field, zero(T), ξ)
            @test B♮(field, zero(T), ξ) isa SVector{3, T}
            @test B♮(field, zero(T), ξ) ≈ exact rtol = tolerance
            @test B(field, zero(T), ξ) ≈ norm(exact) rtol = tolerance
            # B is B₀ times the gradient of φ, so its covariant components are constant.
            @test norm(B♭(field, zero(T), ξ) - T(B₀) * [0, 0, 1]) ≤ 10 * tolerance * scale
            @test norm(DB♭(field, zero(T), ξ)) ≤ 10 * tolerance * scale
            # φ runs along the field
            Bvec = B♯(field, zero(T), ξ) / T(B₀)
            @test abs(Bvec[1]) + abs(Bvec[2]) ≤ tolerance * Bvec[3]

            @test orientation(field) * J(field, zero(T), ξ) ≈ det(DF(field, zero(T), ξ)) rtol = tolerance
            # the closed form of the volume element
            @test J(field, zero(T), ξ) ≈ T(B₀)^2 / (2 * ξ[1] * dot(exact, exact)) rtol = 10 *
                                                                                         tolerance
        end
    end
end

@testset "$(rpad("Values that are no points of the chart", 60))" begin
    field = FieldFunctions(CubicVacuumEquilibrium())
    for i in 1:3
        ξ = [0.15, 0.02, 0.1]
        ξ[i] = NaN
        @test all(isnan, B♮(field, 0.0, ξ))
    end
    # from the square root of λ and from the sine of φ
    @test_throws r"^DomainError with -0\.1:" B♮(field, 0.0, [-0.1, 0.02, 0.1])
    @test_throws r"^DomainError with Inf:" B♮(field, 0.0, [0.15, 0.02, Inf])
    @test B♮(field, 0, [1, 0, 0]) == B♮(field, 0.0, [1.0, 0.0, 0.0])

    for T in (Float32, Float64, BigFloat)
        ξ = T[0.15, 0.02, 0.1]
        @test rangemin(field, ξ) == [-Inf, -Inf, 0]
        @test rangemax(field, ξ) == [Inf, Inf, 2 * T(π)]
        @test rangemax(field, ξ) isa SVector{3, T}
    end
end

@testset "$(rpad("Flux functions", 60))" begin
    for T in (Float32, Float64, BigFloat)
        equ = CubicVacuumEquilibrium(T(2))
        field = FieldFunctions(equ)
        @test boundary_label(equ) isa T && boundary_label(equ) == 1
        for ζ in (T(0.1), T(4.4))
            axis = magnetic_axis(ζ, equ)
            @test axis isa Vector{T}
            @test axis ≈ cubic_surface(zero(T), 0, ζ) rtol = 4eps(T)
            @test flux_label(axis, equ) ≤ 100eps(T)
            for ψ in (T(0), T(0.3), T(1)), θ in (T(0.4), T(3.9))

                ξ = flux_surface(ψ, θ, ζ, equ)
                @test ξ isa Vector{T}
                @test ξ ≈ cubic_surface(ψ, θ, ζ) rtol = 8eps(T)
                @test flux_label(ξ, equ) isa T
                @test flux_label(ξ, equ) ≈ ψ atol = 100eps(T)
                @test flux_label(ξ, equ) ≈ cubic_label(ξ) atol = 100eps(T)
                @test flux_label(field, zero(T), ξ) == flux_label(ξ, equ)
                @test pressure(ξ, equ) isa T && iszero(pressure(ξ, equ))
                @test pressure(field, zero(T), ξ) === pressure(ξ, equ) ||
                      T === BigFloat && iszero(pressure(field, zero(T), ξ))
            end
        end
    end

    # an integer or a rational number does not decide the element type
    equ = CubicVacuumEquilibrium(2.0f0)
    @test flux_surface(1 // 4, 1, 1, equ) isa Vector{Float32}
    @test magnetic_axis(0, equ) isa Vector{Float32}
    @test flux_surface(0.25, 1.0f0, 1.0f0, equ) isa Vector{Float64}
    @test rotational_transform(0, equ) === -1.0f0
    @test rotational_transform(0.5, equ) === -1.0

    for ψ in (-0.1, -nextfloat(0.0), nextfloat(1.0), Inf, NaN)
        @test_throws r"^ArgumentError: .* has no flux surface" flux_surface(ψ, 0.1, 0.1, equ)
        @test_throws r"^ArgumentError: .* has no flux surface" rotational_transform(ψ, equ)
    end
end

@testset "$(rpad("Rotational transform", 60))" begin
    # a line on a torus with two clockwise poloidal turns per toroidal turn, for which ι = 2
    circle(t) = [cos(t), sin(t), 0.0]
    line(t) = [(1 + 0.2cos(2t)) * cos(t), (1 + 0.2cos(2t)) * sin(t), -0.2sin(2t)]
    @test linking(line, circle; n = 400) ≈ 2 atol = 1E-8

    equ = CubicVacuumEquilibrium()
    field = FieldFunctions(equ)
    curve(ψ, θ) = ζ -> to_cartesian(field, 0.0, SVector{3}(flux_surface(ψ, θ, ζ, equ)))
    for ψ in (0.1, 0.9)
        @test linking(curve(ψ, 0.3), curve(0.0, 0.0)) ≈ rotational_transform(ψ, equ) atol = 1E-6
    end
end

"The distance of two points of the chart, with the last coordinate taken modulo 2π."
function chart_distance(ξ, η)
    norm([ξ[1] - η[1], ξ[2] - η[2], rem2pi(ξ[3] - η[3], RoundNearest)])
end

@testset "$(rpad("Inverse map inside the boundary", 60))" begin
    rng = Xoshiro(2610)
    for (T, n) in ((Float32, 2000), (Float64, 2000), (BigFloat, 20))
        equ = CubicVacuumEquilibrium(T(1))
        field = FieldFunctions(equ)
        function check(ξ)
            x = to_cartesian(field, zero(T), ξ)
            y = from_cartesian(field, zero(T), x)
            y isa SVector{3, T} && 0 ≤ y[3] < 2 * T(π) && chart_distance(y, ξ) ≤ 2000eps(T)
        end
        @test all(check, points(T))
        # many points, a third of them on the boundary, and the ends of the range of φ
        @test all(1:n) do i
            ψ = i % 3 == 0 ? one(T) : T(rand(rng))
            check(SVector{3, T}(cubic_surface(ψ, 2π * rand(rng), 2π * rand(rng))))
        end
        @test all(φ -> check(SVector{3, T}(0.15, 0.03, φ)), (0, 1E-4, -1E-4, -1, 7, 0.01))

        ξ = SVector{3, T}(0.15, 0.03, -1)
        x = to_cartesian(field, zero(T), ξ)
        @test from_cartesian(field, zero(T), x)[3] ≈ 2 * T(π) - 1 atol = 2000eps(T)
        x = to_cartesian(field, zero(T), SVector{3, T}(0.15, 0.03, 0.01))
        @test from_cartesian(field, zero(T), x)[3] ≈ T(0.01) atol = 2000eps(T)

        y = from_cartesian(x, equ)
        @test y isa Vector{T} && y == from_cartesian(field, zero(T), x)
        @test from_cartesian(field, zero(T), x...) == y
    end

    # the type of the point decides, and not the one of the equilibrium
    field = FieldFunctions(CubicVacuumEquilibrium(1.0))
    ξ = SVector(0.15f0, 0.03f0, 0.7f0)
    y = from_cartesian(field, 0.0, to_cartesian(field, 0.0, ξ))
    @test y isa SVector{3, Float32}
    @test y ≈ ξ atol = 2000eps(Float32)
end

@testset "$(rpad("Inverse map outside the boundary", 60))" begin
    rng = Xoshiro(29921)
    for T in (Float32, Float64, BigFloat)
        equ = CubicVacuumEquilibrium(T(1))
        field = FieldFunctions(equ)
        function refused(x)
            try
                from_cartesian(field, zero(T), SVector{3, T}(x))
                false
            catch err
                err isa ArgumentError || rethrow()
                true
            end
        end
        outside(ψ, θ, ζ) = to_cartesian(field, zero(T),
            SVector{3, T}(T(3) / 20 + sqrt(T(ψ)) * cos(T(θ)) / 30,
                T(1) / 50 + sqrt(T(ψ)) * sin(T(θ)) / 10, ζ))
        # the centre of the axis is in the hole of the torus
        hole = sum(outside(0, 0, 2π * i / 90) for i in 1:90) / 90

        @test !refused(outside(0.999, 0.0, 0.3))    # control
        # the norm of the last point overflows
        for x in (outside(1.001, 0.0, 0.3), outside(1.5, 0.0, 2.0), hole, [50, 0, 0],
            [1E6, 1E6, 0], [NaN, 0, 0], [0, 0, Inf], [-Inf, 0, 0], fill(floatmax(T) / 2, 3),
            fill(floatmax(T), 3))
            @test refused(x)
            @test_throws r"^ArgumentError: the point .* is not " from_cartesian(T.(x), equ)
        end
        # many places outside the boundary, with a label between 1 and 2
        for _ in 1:(T === BigFloat ? 5 : 300)
            @test refused(outside(1.001 + rand(rng), 2π * rand(rng), 2π * rand(rng)))
        end
    end

    equ = CubicVacuumEquilibrium()
    @test_throws r"^ArgumentError: the point .* is not finite" from_cartesian([NaN, 0, 0], equ)
    @test_throws r"^ArgumentError: the point .* is not inside the boundary" from_cartesian(
        [50, 0, 0], equ)
end

# The new session shows that the type needs no generated code.
@testset "$(rpad("A new session makes no trace", 60))" begin
    script = """
    using ElectromagneticFields
    const CACHE = ElectromagneticFields.FIELD_CACHE
    entries = length(CACHE)
    field = FieldFunctions(CubicVacuumEquilibrium(1.7))
    for name in ElectromagneticFields.FIELD_FUNCTION_NAMES
        name === :from_cartesian ||
            getfield(ElectromagneticFields, name)(field, 0.0, [0.155, 0.03, 0.7])
    end
    print(length(CACHE) - entries)
    """
    project = Base.active_project()
    output = read(`$(Base.julia_cmd()) --startup-file=no --project=$project -e $script`, String)
    @test output == "0"
end
