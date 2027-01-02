using ElectromagneticFields
using LinearAlgebra
using Random
using StaticArrays
using Test

using ElectromagneticFields: ForwardDiff

include("../helpers/cubic_vacuum_paper.jl")    # `linking`
include("../helpers/field_periods_paper.jl")

build(T, (N, m₂, ρₐ, ψ_b, s, _)) = FieldPeriodEquilibrium(N, m₂, T(ρₐ), T(ψ_b), s)
paper(T, (N, m₂, ρₐ, _, s, _)) = field_periods_paper(N, m₂, T(ρₐ), s)

"Points on the axis, inside and on the boundary."
function points(T, equ)
    [SVector{3, T}(flux_surface(T(f) * boundary_label(equ), T(θ), T(ζ), equ))
     for f in (0.0, 0.25, 1.0), θ in (0.4, 2.5, 3.9), ζ in (0.1, 1.7, 4.4)]
end

"The value of H on the axis. The label is a difference from it, so it has the rounding error of H."
size_of_H(e) = paper(Float64, e).H(e[3], 0.0)

@testset "$(rpad("Types and defaults", 60))" begin
    @test Base.isexported(ElectromagneticFields, :FieldPeriodEquilibrium)
    @test FieldPeriodEquilibrium <: MappedEquilibrium
    @test FieldPeriodEquilibrium() isa FieldPeriodEquilibrium{Float64}
    @test FieldPeriodEquilibrium(3, 4, 1, 1 // 50) isa FieldPeriodEquilibrium{Float64}
    @test FieldPeriodEquilibrium(3, 4, 1.0f0) isa FieldPeriodEquilibrium{Float32}
    @test FieldPeriodEquilibrium(3, 4, 1, 0.02f0) isa FieldPeriodEquilibrium{Float32}
    @test FieldPeriodEquilibrium(3, 4, 1.0f0, 0.02) isa FieldPeriodEquilibrium{Float64}
    @test FieldPeriodEquilibrium(3, 4, big"1.0", big"0.02") isa
          FieldPeriodEquilibrium{BigFloat}

    field = FieldFunctions(FieldPeriodEquilibrium())
    @test parameters(field) == (N = 3, m₂ = 4, ρₐ = 1.0, ψ_b = 0.02, s = 1)
    @test parameters(FieldFunctions(FieldPeriodEquilibrium(5))).m₂ == 6
    small = FieldPeriodEquilibrium(Int8(3), Int8(-2), 0.97, 0.05, Int8(-1))
    @test parameters(FieldFunctions(small)) ==
          (N = 3, m₂ = -2, ρₐ = 0.97, ψ_b = 0.05, s = -1)
    @test periodic(field) === SVector(false, true, false)
    @test_throws r"^ArgumentError: .* takes no perturbation" FieldFunctions(
        FieldPeriodEquilibrium(), EzCosZPerturbation(0.1))

    text = repr(FieldPeriodEquilibrium(3, -2, 0.97, 0.05, -1))
    @test all(occursin(text), ("N  = 3", "m₂ = -2", "ρₐ = 0.97", "ψ_b = 0.05", "s  = -1"))
end

@testset "$(rpad("The field is that of the paper", 60))" begin
    for (T, tolerance) in ((Float32, 2.0f-4), (Float64, 1E-12), (BigFloat, big"1e-68")),
        e in FIELD_PERIOD_EXAMPLES

        equ = build(T, e)
        field = FieldFunctions(equ)
        exact = paper(T, e)
        for ξ in points(T, equ)
            b = exact.B(ξ)
            @test to_cartesian(field, zero(T), ξ) ≈ exact.x(ξ) rtol = tolerance
            @test B♮(field, zero(T), ξ) isa SVector{3, T}
            @test B♮(field, zero(T), ξ) ≈ b rtol = tolerance
            # ζ is the time along the field line
            @test norm(B♯(field, zero(T), ξ) - [0, 1, 0]) ≤ 10 * tolerance
            signed = orientation(field) * J(field, zero(T), ξ)
            @test signed ≈ exact.jacobian(ξ) rtol = 10 * tolerance
        end
    end
end

@testset "$(rpad("Force balance", 60))" begin
    for e in FIELD_PERIOD_EXAMPLES
        equ = build(Float64, e)
        field = FieldFunctions(equ)
        for ξ in points(Float64, equ)
            d, b = DB♭(field, 0.0, ξ), B♯(field, 0.0, ξ)
            force = (d - transpose(d)) * b
            @test norm(force - ForwardDiff.gradient(y -> pressure(y, equ), ξ)) ≤
                  1E-11 * max(norm(d), 1)
            flux_label(ξ, equ) > 0.1 * boundary_label(equ) && @test norm(force) > 1E-3
            slope = ForwardDiff.gradient(y -> flux_label(y, equ), ξ)
            @test abs(dot(slope, b)) ≤ 1E-12 * size_of_H(e)
        end
    end
end

# A shift of ζ by 2π/N turns the whole field about the z axis by 2π m₂/N.
@testset "$(rpad("The number of field periods", 60))" begin
    for e in FIELD_PERIOD_EXAMPLES
        equ = build(Float64, e)
        field = FieldFunctions(equ)
        ξ = SVector{3}(flux_surface(boundary_label(equ), 0.4, 0.3, equ))
        turned(n) = B♮(field, 0.0, ξ + SVector(0, 2π / n, 0))
        function rotation(n)
            (s, c) = sincos(2π * e[2] / n)
            [c -s 0; s c 0; 0 0 1]
        end
        @test turned(e[1]) ≈ rotation(e[1]) * B♮(field, 0.0, ξ) rtol = 1E-13
        @test !isapprox(turned(2e[1]), rotation(2e[1]) * B♮(field, 0.0, ξ); rtol = 1E-2)
    end
end

@testset "$(rpad("Values that are no points of the chart", 60))" begin
    field = FieldFunctions(FieldPeriodEquilibrium())
    for ξ in ([NaN, 0.2, 0.01], [1.0, NaN, 0.01], [1.0, 0.2, NaN])
        @test all(isnan, B♮(field, 0.0, ξ)[1:2])
    end
    @test_throws r"^DomainError with Inf:" B♮(field, 0.0, [1.0, Inf, 0.01])
    @test B♮(field, 0, [1, 0, 0]) == B♮(field, 0.0, [1.0, 0.0, 0.0])

    for T in (Float32, Float64, BigFloat)
        ξ = T[1.0, 0.2, 0.01]
        @test rangemin(field, ξ) == [-Inf, 0, -Inf]
        @test rangemax(field, ξ) == [Inf, 2 * T(π), Inf]
        @test rangemax(field, ξ) isa SVector{3, T}
    end
end

@testset "$(rpad("Refused parameters", 60))" begin
    # no field period, m₁ = 0, m₂ = 0, m₃ < 1, and a common divisor
    modes = r"^ArgumentError: the mode numbers .* give no field"
    for (N, m₂) in ((0, 1), (-1, 2), (3, 3), (1, 1), (1, 0), (3, -4), (2, -3), (3, -3))
        @test_throws modes FieldPeriodEquilibrium(N, m₂, 1.1, 0.0001)
    end
    for (N, m₂) in ((2, 4), (4, 6), (4, -2))
        @test_throws modes FieldPeriodEquilibrium(N, m₂, 1.1, 0.0001)
    end
    sign_of_C₂ = r"^ArgumentError: s must be 1 or -1"
    for s in (0, 2, -2)
        @test_throws sign_of_C₂ FieldPeriodEquilibrium(3, 4, 1.0, 0.02, s)
    end
    position = r"^ArgumentError: ρₐ must be positive and finite"
    boundary = r"^ArgumentError: ψ_b must be positive and finite"
    for bad in (0, 0.0, -0.0, -1.0, NaN, Inf, -Inf, NaN32)
        @test_throws position FieldPeriodEquilibrium(3, 4, bad, 0.02)
        @test_throws boundary FieldPeriodEquilibrium(3, 4, 1.0, bad)
    end

    # a negative radicand, for the families 1 and 3, and a maximum of H
    no_axis = r"^ArgumentError: there is no magnetic axis at ρₐ"
    for (N, m₂, ρₐ) in ((3, 4, 0.9), (3, -2, 1.1), (3, 1, 1.4)), T in (Float32, Float64)

        @test_throws no_axis FieldPeriodEquilibrium(N, m₂, T(ρₐ), T(0.0001))
    end
    # C₂ = 0 is allowed for m₁ = 1 only
    crossing = r"^ArgumentError: the magnetic axis crosses itself at ρₐ"
    for (N, m₂) in ((2, 5), (5, 7)), T in (Float32, Float64, BigFloat)

        @test_throws crossing FieldPeriodEquilibrium(N, m₂, one(T), T(0.0001))
    end
    @test FieldPeriodEquilibrium(2, 5, 1.1, 0.0001) isa FieldPeriodEquilibrium
end

function accepted(N, m₂, ρₐ, ψ_b, s = 1)
    try
        FieldPeriodEquilibrium(N, m₂, ρₐ, ψ_b, s)
        true
    catch err
        err isa ArgumentError || rethrow()
        false
    end
end

"True when no zero of the Jacobian or of D± and no turning point of the label is inside `ψ_b`."
function regular(e, ψ_b; n = 40_000)
    exact = paper(Float64, e)
    ρₐ = e[3]
    sign_of_J = sign(exact.jacobian((ρₐ, 0.0, 0.0)))
    all((1, -1)) do side
        ψ = 0.0
        for k in 1:(100n)    # an end for a label that rises and never reaches `ψ_b`
            ρ = ρₐ + side * k * ρₐ / n
            previous, ψ = ψ, exact.label((ρ, 0.0, 0.0))
            ρ > 0 && all(σ -> exact.D(ρ, σ) * exact.D(ρₐ, σ) > 0, (1, -1)) || return false
            ψ ≥ ψ_b && return true
            ψ > previous || return false
            η = sqrt(2 * (ψ_b - ψ)) / (e[2] * exact.C₄(ρ))
            all(z -> exact.jacobian((ρ, 0.0, z)) * sign_of_J > 0, (0.0, η)) || return false
        end
        false
    end
end

@testset "$(rpad("The largest boundary", 60))" begin
    for e in FIELD_PERIOD_EXAMPLES
        e[5] == 1 || continue
        last = e[4]
        while last < 1E4 * e[4] && accepted(e[1:3]..., 1.01 * last)
            last *= 1.01
        end
        @test last < 1E4 * e[4]
        # the refusal is not too early either
        @test regular(e, last) && !regular(e, 1.03 * last)

        equ = FieldPeriodEquilibrium(e[1:3]..., last)
        exact = paper(Float64, e)
        signs(ξ) = sign.((exact.jacobian(ξ), exact.D(ξ[1], 1), exact.D(ξ[1], -1)))
        expected = signs((e[3], 0.0, 0.0))
        labels, angles = range(0, last; length = 12), range(0, 2π; length = 60)
        @test all(Iterators.product(labels, angles)) do (ψ, θ)
            signs(flux_surface(ψ, θ, 0.0, equ)) == expected
        end
    end

    # the two messages
    ending = r"^ArgumentError: the surfaces end before the label"
    singular = r"^ArgumentError: the chart is singular inside the surface"
    @test_throws ending FieldPeriodEquilibrium(3, 1, 1.12, 0.5)
    @test_throws singular FieldPeriodEquilibrium(3, 1, 0.75, 0.5)
    # C₂ = 0, so the label is finite at the zero of D₋
    @test_throws ending FieldPeriodEquilibrium(3, 4, 1.0, 50.0)
    @test !accepted(3, 4, 1.0, 1E100)
    @test accepted(3, 4, 1.0, 1E-12)
    # a label far below the rounding error of H
    for e in FIELD_PERIOD_EXAMPLES
        @test accepted(e[1:3]..., 1E-40, e[5])
    end
end

"The message of the constructor, or an empty string for parameters that it accepts."
function refusal(N, m₂, ρₐ, ψ_b)
    try
        FieldPeriodEquilibrium(N, m₂, ρₐ, ψ_b)
        ""
    catch err
        err isa ArgumentError || rethrow()
        err.msg
    end
end

# A search for the boundary that does not end makes this testset hang.
@testset "$(rpad("The search for the boundary ends", 60))" begin
    ending, precision = "the surfaces end before the label", "does not resolve the surfaces"
    for T in (Float16, Float32, Float64, BigFloat), e in FIELD_PERIOD_EXAMPLES

        for ψ_b in (floatmax(T), floatmax(T) / 2)
            @test !isempty(refusal(e[1], e[2], T(e[3]), ψ_b))
        end
        for ψ_b in (nextfloat(zero(T)), floatmin(T))
            @test !occursin(ending, refusal(e[1], e[2], T(e[3]), ψ_b))
        end
    end

    # steps below the distance of two numbers
    for (N, m₂, ρₐ, ψ_b) in ((5, 6, 0.8817183f0, 0.002f0), (5, 8, 0.95f0, 1.0f-10),
        (100, 99, 0.95f0, 1.0f-12))
        @test !occursin(ending, refusal(N, m₂, ρₐ, ψ_b))
    end
    for ρₐ in Float16(0.6):Float16(0.01):Float16(0.7)
        # the boundary is 15 to 25 numbers away, and a first step is less than half of one
        equ = FieldPeriodEquilibrium(1, 2, ρₐ, Float16(0.01))
        exact = FieldPeriodEquilibrium(1, 2, big(ρₐ), big(Float16(0.01)))
        @test equ.ρ₋ ≈ exact.ρ₋ atol = 4 * eps(ρₐ)
        @test equ.ρ₊ ≈ exact.ρ₊ atol = 4 * eps(ρₐ)
    end

    # No number is between the axis and a zero of D₋. In BigFloat the boundary on the other side is too many
    # first steps away for a search with constant steps.
    for T in (Float32, Float64, BigFloat), N in (1, 3, 5)

        D₋(ρ) = ElectromagneticFields._field_period_sums(ρ, N, N + 1).D₋
        ρₐ, _ = ElectromagneticFields._bisect(ρ -> D₋(ρ) < 0, T(0.8), T(0.95))
        @test occursin(precision, refusal(N, N + 1, ρₐ, T(0.002)))
        @test occursin(string(T), refusal(N, N + 1, ρₐ, T(0.002)))
    end

    # A label below the rounding error of H does not show an end of the surfaces, and the axis is no point
    # of the boundary.
    rng = Xoshiro(57)
    for (T, ψ_b) in ((Float32, 1.0f-11), (Float64, 1E-25))
        @test all(1:5000) do _
            N, ρₐ = rand(rng, 2:20), T(0.9 + 0.1 * rand(rng))
            message = refusal(N, 1, ρₐ, ψ_b)
            isempty(message) || return !occursin(ending, message)
            equ = FieldPeriodEquilibrium(N, 1, ρₐ, ψ_b)
            equ.ρ₋ < ρₐ < equ.ρ₊
        end
    end
end

@testset "$(rpad("Flux functions", 60))" begin
    for T in (Float32, Float64, BigFloat), e in FIELD_PERIOD_EXAMPLES

        equ = build(T, e)
        field = FieldFunctions(equ)
        exact = paper(T, e)
        ψ_b = T(e[4])
        tolerance = 200 * eps(T) * T(size_of_H(e))
        @test boundary_label(equ) isa T && boundary_label(equ) == ψ_b
        @test magnetic_axis(T(0.3), equ) isa Vector{T}
        @test magnetic_axis(T(0.3), equ) == [T(e[3]), T(0.3), 0]
        for f in (0, 0.25, 1), θ in (T(0.4), T(2.5), T(3.9)), ζ in (T(0.1), T(4.4))
            ψ = T(f) * ψ_b
            ξ = flux_surface(ψ, θ, ζ, equ)
            @test ξ isa Vector{T} && ξ[2] == ζ
            @test flux_label(ξ, equ) ≈ ψ atol = tolerance
            @test flux_label(ξ, equ) ≈ exact.label(ξ) atol = tolerance
            @test flux_label(field, zero(T), ξ) == flux_label(ξ, equ)
            @test pressure(ξ, equ) isa T && rotational_transform(ψ, equ) isa T
            @test pressure(ξ, equ) ≈ 2 * (ψ_b - ψ) atol = 3 * tolerance

            # the definition of the angle
            radial = sqrt(max(2 * exact.label((ξ[1], ζ, zero(T))), 0))
            @test radial^2 / 2 ≈ ψ * cos(θ)^2 atol = tolerance
            f == 1 && @test sign(ξ[1] - T(e[3])) == sign(cos(θ))
            @test e[2] * ξ[3] * exact.C₄(ξ[1]) ≈ sqrt(2 * ψ) * sin(θ) rtol = 100 * eps(T)
        end
    end

    # an integer or a rational number does not decide the element type
    equ = FieldPeriodEquilibrium(3, 4, 1.0f0)
    @test flux_surface(1 // 100, 1, 1, equ) isa Vector{Float32}
    @test magnetic_axis(0, equ) isa Vector{Float32}
    @test flux_surface(0.01, 1.0f0, 1.0f0, equ) isa Vector{Float64}
    @test rotational_transform(0, equ) === 0.0f0
    @test rotational_transform(0.01, equ) === 0.0

    equ = FieldPeriodEquilibrium()
    message = r"^ArgumentError: .* has no flux surface"
    for ψ in (-0.001, -nextfloat(0.0), nextfloat(0.02), Inf, NaN)
        @test_throws message flux_surface(ψ, 0.1, 0.1, equ)
        @test_throws message rotational_transform(ψ, equ)
    end
end

@testset "$(rpad("Rotational transform", 60))" begin
    # The last two reach cases of the closed form that no example has: |C₂| < C₁ - C₃ with D₋ < 0, and
    # |C₂| > |C₁ - C₃| with m₂ < 0.
    for e in [FIELD_PERIOD_EXAMPLES; (3, 4, 0.8, 0.01, 1, -3); (3, -2, 0.5, 0.05, 1, -3)]
        equ = build(Float64, e)
        field = FieldFunctions(equ)
        ψ_b = boundary_label(equ)
        curve(ξ) = ζ -> to_cartesian(field, 0.0, SVector(ξ[1], ζ, ξ[3]))
        line, axis = curve(flux_surface(ψ_b, 0.3, 0.0, equ)), curve(magnetic_axis(0.0, equ))
        @test rotational_transform(ψ_b, equ) == rotational_transform(0.0, equ) == e[6]
        @test linking(line, axis; n = 2400) ≈ e[6] atol = 0.3
    end
end

"The distance of two points of the chart, with the second coordinate taken modulo 2π."
function chart_distance(ξ, η)
    norm([ξ[1] - η[1], rem2pi(ξ[2] - η[2], RoundNearest), ξ[3] - η[3]])
end

"The error of the inverse map that a rounding error of the cartesian point makes."
function inverse_error(field, ξ::SVector{3, T}, x) where {T}
    sensitivity = opnorm(Float64.(DF̄(field, zero(T), ξ)))
    1000 * eps(T) * (1 + sensitivity * (1 + norm(x)))
end

@testset "$(rpad("Inverse map inside the boundary", 60))" begin
    rng = Xoshiro(2611)
    for T in (Float32, Float64), e in FIELD_PERIOD_EXAMPLES

        equ = build(T, e)
        field = FieldFunctions(equ)
        function check(ξ)
            x = to_cartesian(field, zero(T), ξ)
            y = from_cartesian(field, zero(T), x)
            y isa SVector{3, T} && 0 ≤ y[2] < 2 * T(π) &&
                chart_distance(y, ξ) ≤ inverse_error(field, ξ, x)
        end
        @test all(check, points(T, equ))
        # many points, a third of them on the boundary, because some parts of an example are hard to reach
        @test all(1:400) do i
            ψ = T(e[4]) * (i % 3 == 0 ? one(T) : T(rand(rng)))
            check(SVector{3, T}(flux_surface(ψ, T(2π * rand(rng)), T(2π * rand(rng)), equ)))
        end
        # the two ends of the boundary, where ρ has its extreme values
        @test all(Iterators.product((T(0), T(π)), range(0, 6; length = 50))) do (θ, ζ)
            check(SVector{3, T}(flux_surface(T(e[4]), θ, T(ζ), equ)))
        end
    end

    # In the first two charts, the 48 nearest starts of the grid do not find every point. The second plasma
    # intersects itself, so a point can come back as another point inside the boundary with the same image.
    for T in (Float32, Float64),
        (N, m₂, ρₐ, ψ_b, n) in ((6, 7, 0.55, 0.05, 400), (5, 7, 0.55, 0.1, 400),
            (1, 3, 0.7137, 0.00396, 1000))

        equ = FieldPeriodEquilibrium(N, m₂, T(ρₐ), T(ψ_b))
        field = FieldFunctions(equ)
        rounding = 200 * eps(T) * T(size_of_H((N, m₂, ρₐ, ψ_b, 1, 0)))
        @test all(1:n) do i
            ψ = boundary_label(equ) * (i % 3 == 0 ? one(T) : T(rand(rng)))
            ξ = SVector{3, T}(flux_surface(ψ, T(2π * rand(rng)), T(2π * rand(rng)), equ))
            x = to_cartesian(field, zero(T), ξ)
            y = from_cartesian(field, zero(T), x)
            norm(to_cartesian(field, zero(T), y) - x) ≤ 1000 * eps(T) * (1 + norm(x)) &&
                flux_label(y, equ) ≤ boundary_label(equ) + rounding
        end
    end

    # No start finds about 3 % of the points of this chart, and the 500 nearest ones miss 7 %.
    equ = FieldPeriodEquilibrium(1, 4, 0.49, 0.02)
    refused = count(1:1000) do _
        x = to_cartesian(flux_surface(0.02 * rand(rng), 2π * rand(rng), 2π * rand(rng), equ), equ)
        try
            from_cartesian(x, equ)
            false
        catch err
            err isa ArgumentError || rethrow()
            true
        end
    end
    @test refused ≤ 50

    # The determinant of this chart is zero close to the boundary. A point just outside has the same image
    # as one on the boundary there, up to the rounding error of Float32.
    equ = build(Float32, FIELD_PERIOD_EXAMPLES[7])
    field = FieldFunctions(equ)
    angles = [(θ, ζ)
              for θ in [range(1.25, 1.45; length = 20); range(4.85, 5.05; length = 20)]
              for ζ in range(0, 6; length = 40)]
    append!(angles, [
        (5.1187983, 5.5419946), (5.1968875, 5.540596), (1.1783608, 0.71277004)])
    @test all(angles) do (θ, ζ)
        ξ = SVector{3, Float32}(flux_surface(0.02f0, Float32(θ), Float32(ζ), equ))
        x = to_cartesian(field, 0.0f0, ξ)
        y = from_cartesian(field, 0.0f0, x)
        orientation(field) * det(DF(field, 0.0f0, y)) > 0 &&
            chart_distance(y, ξ) ≤ inverse_error(field, ξ, x)
    end

    equ = build(BigFloat, FIELD_PERIOD_EXAMPLES[3])
    ξ = SVector{3}(flux_surface(big"0.01", big"0.4", big"1.7", equ))
    @test norm(from_cartesian(to_cartesian(ξ, equ), equ) - ξ) < 1E-70

    # The type of the point decides, and not the one of the equilibrium. At θ = π/2 the whole label comes
    # from η, next to a value of H that the equilibrium holds in its own precision.
    for (T, S) in ((Float32, Float64), (Float64, Float32)), e in FIELD_PERIOD_EXAMPLES

        equ = build(S, e)
        field = FieldFunctions(equ)
        top = flux_surface(boundary_label(equ), T(π) / 2, T(0.1), equ)
        for ξ in push!(vec(points(T, equ)), SVector{3, T}(top))
            x = to_cartesian(field, zero(T), ξ)
            y = from_cartesian(field, zero(T), x)
            @test y isa SVector{3, T}
            @test chart_distance(y, ξ) ≤ inverse_error(field, ξ, x)
        end
    end
end

@testset "$(rpad("Inverse map outside the boundary", 60))" begin
    message = r"^ArgumentError: the point .* is not inside the boundary"
    for T in (Float32, Float64), e in FIELD_PERIOD_EXAMPLES

        equ = build(T, e)
        field = FieldFunctions(equ)
        # Next to a nearly singular chart the rounding error of a Float32 point exceeds the distance of 1 %
        # from the boundary. Then the point may pass, with coordinates inside that error.
        function refused(ξ)
            axis = magnetic_axis(ξ[2], equ)
            x = SVector{3, T}(to_cartesian(axis + T(1.01) * (ξ - axis), equ))
            y = try
                from_cartesian(field, zero(T), x)
            catch err
                err isa ArgumentError || rethrow()
                return occursin("is not inside the boundary", err.msg)
            end
            T == Float32 && chart_distance(y, ξ) ≤ inverse_error(field, y, x)
        end
        # few points, because a refusal tries every start
        @test all(zip(range(0, 9π / 5; length = 10), range(0.3, 6; length = 10))) do (θ, ζ)
            refused(flux_surface(boundary_label(equ), T(θ), T(ζ), equ))
        end
        @test_throws message from_cartesian(T[0, 0, 100], equ)
    end

    # the label of the trefoil falls again behind a maximum
    for T in (Float32, Float64)
        knot = FieldPeriodEquilibrium(3, 2, T(0.5), T(0.5))
        for ρ in (3, 5)
            far = T[ρ, 0.3, 0]
            @test flux_label(far, knot) < boundary_label(knot)
            @test_throws message from_cartesian(to_cartesian(far, knot), knot)
        end
    end
end

# The new session shows that the type needs no generated code.
@testset "$(rpad("A new session makes no trace", 60))" begin
    script = """
    using ElectromagneticFields
    const CACHE = ElectromagneticFields.FIELD_CACHE
    entries = length(CACHE)
    field = FieldFunctions(FieldPeriodEquilibrium(5, 1, 1.04, 0.005))
    for name in ElectromagneticFields.FIELD_FUNCTION_NAMES
        name === :from_cartesian ||
            getfield(ElectromagneticFields, name)(field, 0.0, [1.041, 0.7, 0.001])
    end
    print(length(CACHE) - entries)
    """
    project = Base.active_project()
    command = `$(Base.julia_cmd()) --startup-file=no --project=$project -e $script`
    @test read(command, String) == "0"
end
