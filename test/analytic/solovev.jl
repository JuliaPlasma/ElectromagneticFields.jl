using ElectromagneticFields
using LinearAlgebra
using StaticArrays
using Test

@testset "$(rpad("Flux label of the Solov'ev equilibria", 60))" begin
    ξ = [1.1, 0.1, 0.3]
    for equ in (SolovevEquilibriumITER(), SolovevEquilibriumNSTX(), SolovevEquilibriumFRC(),
        SolovevXpointEquilibriumITER(), SolovevDoubleXpointEquilibriumNSTX())
        field = FieldFunctions(equ)
        @test flux_label(ξ, equ) ≈ A♭(field, 0.0, ξ)[3] rtol = 1E-12
        @test flux_label(field, 0.0, ξ) == flux_label(ξ, equ)
        @test boundary_label(equ) === 0.0
    end
end

@testset "$(rpad("Axis and surfaces of the Solov'ev equilibria", 60))" begin
    for equ in (SolovevEquilibriumITER(), SolovevEquilibriumNSTX(), SolovevEquilibriumFRC())
        axis = magnetic_axis(0.7, equ)
        @test axis isa Vector{Float64}
        @test axis[2:3] == [0.0, 0.7]
        ψ₀ = flux_label(axis, equ)
        @test ψ₀ < 0
        for d in (1E-4, -1E-4), e in ([1, 0, 0], [0, 1, 0])

            @test flux_label(axis + d * e, equ) > ψ₀
        end
        # no point of the midplane has a smaller label
        @test all(x -> flux_label([x, 0.0, 0.0], equ) ≥ ψ₀ - 1E-15,
            range(1 - equ.ϵ, 1 + equ.ϵ; length = 1001))

        for f in (1.0, 0.9, 0.5, 0.1, 0.0), θ in (0.0, 0.3, 1.5, π, 4.0)

            x = flux_surface(f * ψ₀, θ, 0.7, equ)
            @test x isa Vector{Float64} && length(x) == 3
            @test flux_label(x, equ) ≈ f * ψ₀ atol = 1E-12
            @test x[3] == 0.7
            # θ is the clockwise angle about the axis
            f == 1 && continue
            @test cis(θ) ≈ sign(complex(x[1] - axis[1], -x[2])) atol = 1E-6
        end

        for ψ in (2ψ₀, 0.1, nextfloat(0.0), NaN)
            @test_throws r"^ArgumentError: .* has no flux surface" flux_surface(
                ψ, 0.1, 0.1, equ)
        end
    end

    equ = SolovevXpointEquilibriumITER()
    @test_throws "ArgumentError: magnetic_axis is not defined" magnetic_axis(0.1, equ)
    @test_throws "ArgumentError: flux_surface is not defined" flux_surface(0.0, 0.1, 0.1, equ)
end

# ψ = x⁴/8 - x²/4 + 1/10 does not depend on y, so its axis is at x = 1, and the ray in the direction
# of y never leaves the surface.
@testset "$(rpad("A Solov'ev field with open surfaces", 60))" begin
    equ = SolovevEquilibrium{Float64}(
        1.0, 1.0, 0.5, 1.0, 0.0, 0.0, [0.1, -0.25, 0.0, 0.0, 0.0, 0.0, 0.0])
    @test magnetic_axis(0.0, equ)[1] ≈ 1 atol = 1E-7
    @test flux_surface(-0.02, 0.0, 0.0, equ)[1] ≈ sqrt(1 + sqrt(0.04)) rtol = 1E-12
    @test_throws r"^ArgumentError: the flux surface with the label -0.02 is not closed" flux_surface(
        -0.02, π / 2, 0.0, equ)
end

# Parameters near those of ITER and NSTX as decimal strings, so that each number type gets its own
# rounding of them. Every `α` is nonzero, so that ψ₀ takes part with both of its terms.
const SOLOVEV_PARAMETERS = (
    (SolovevEquilibrium, ("6.2", "5.3", "0.32", "1.7", "0.33", "-0.155")),
    (SolovevXpointEquilibrium,
        ("6.2", "5.3", "0.32", "1.7", "0.33", "-0.155", "0.88", "-0.60")),
    (SolovevDoubleXpointEquilibrium,
        ("0.85", "0.3", "0.78", "2.0", "0.35", "-0.05", "0.70", "-1.71")))

"""
The residuals of the boundary conditions in the docstrings, with central differences of step `h`.
`N₁`, `N₂` and `N₃` are the curvatures of the boundary at the outer, the inner and the high point.
"""
function boundary_residuals(build, equ, h)
    (; ϵ, κ, δ) = equ
    ψ(x, y) = flux_label([x, y, zero(x)], equ)
    ψx(x, y) = (ψ(x + h, y) - ψ(x - h, y)) / 2h
    ψy(x, y) = (ψ(x, y + h) - ψ(x, y - h)) / 2h
    ψxx(x, y) = (ψ(x + h, y) - 2ψ(x, y) + ψ(x - h, y)) / h^2
    ψyy(x, y) = (ψ(x, y + h) - 2ψ(x, y) + ψ(x, y - h)) / h^2
    N₁ = -(1 + asin(δ))^2 / (ϵ * κ^2)
    N₂ = (1 - asin(δ))^2 / (ϵ * κ^2)
    N₃ = -κ / (ϵ * cos(asin(δ))^2)
    outer, inner, high = (1 + ϵ, zero(ϵ)), (1 - ϵ, zero(ϵ)), (1 - δ * ϵ, κ * ϵ)

    residuals = [ψ(outer...), ψ(inner...), ψy(outer...), ψy(inner...),
        ψyy(outer...) + N₁ * ψx(outer...), ψyy(inner...) + N₂ * ψx(inner...)]
    build === SolovevDoubleXpointEquilibrium ||
        append!(residuals, [ψ(high...), ψx(high...), ψxx(high...) + N₃ * ψy(high...)])
    if build !== SolovevEquilibrium
        sep = (equ.xsep, equ.ysep)
        append!(residuals, [ψ(sep...), ψx(sep...), ψy(sep...)])
    end
    residuals
end

@testset "$(rpad("Number types of the Solov'ev equilibria", 60))" begin
    for (build, parameters) in SOLOVEV_PARAMETERS
        reference = build(parse.(BigFloat, parameters)...)
        @test reference.c isa Vector{BigFloat}

        # The differences have an error of h² = 1E-30. Rounding to Float64 anywhere in the
        # construction leaves residuals of about 1E-16.
        @test maximum(abs, boundary_residuals(build, reference, big"1E-15")) < 1E-25

        for T in (Float32, Float64)
            equ = build(parse.(T, parameters)...)
            @test equ.c isa Vector{T}
            @test equ.R₀ isa T
            for x in (0.75, 1.0, 1.25), y in (-0.4, 0.0, 0.3)

                label = flux_label(T[x, y, 0], equ)
                @test label isa T
                # The label is of order 0.1, and the linear system for the coefficients amplifies the
                # rounding: the largest difference is about 2 eps(T).
                @test label ≈ flux_label(big.([x, y, 0.0]), reference) atol = 20 * eps(T)
            end
        end
    end

    for T in (Float32, BigFloat)
        equ = SolovevEquilibrium(parse.(T, last(first(SOLOVEV_PARAMETERS)))...)
        axis = magnetic_axis(T(0.7), equ)
        @test axis isa Vector{T}
        ψ = flux_label(axis, equ) / 2
        x = flux_surface(ψ, T(1.5), T(0.7), equ)
        @test x isa Vector{T}
        @test flux_label(x, equ) ≈ ψ atol = 20 * eps(T)
    end
end

"The largest error of the label at 721 angles, and the number of angles without a point."
function label_error(ψ, equ)
    largest, refused = 0.0, 0
    for θ in range(0, 2π; length = 721)
        x = try
            flux_surface(ψ, θ, 0.0, equ)
        catch e
            e isa ArgumentError && endswith(e.msg, "is not closed") || rethrow()
            refused += 1
            continue
        end
        # `max` keeps a NaN
        largest = max(largest, abs(flux_label(x, equ) - ψ))
    end
    largest, refused
end

@testset "$(rpad("Solov'ev surfaces that are open at x = 0", 60))" begin
    frc = SolovevEquilibriumFRC()
    x₀ = magnetic_axis(0.0, frc)[1]
    # the direction from the axis to the point (0, y)
    θ(y) = atan(-y, -x₀)

    for y in (4, 7, 8.5, -4, -7, -8.5)
        @test_throws r"^ArgumentError: the flux surface with the label .* is not closed" flux_surface(
            0.0, θ(y), 0.0, frc)
    end
    # at ±3.9 one step of the search goes over both the surface and x = 0
    for y in (3, 3.9, 9, -3, -3.9, -9)
        x = flux_surface(0.0, θ(y), 0.0, frc)
        @test x[1] > 0
        @test flux_label(x, frc) ≈ 0 atol = 1E-12
    end

    # ψ = x⁴/8 - x²/4 - 1/10 is -1/10 at x = 0, so the surface has no point between the axis and there
    equ = SolovevEquilibrium{Float64}(
        1.0, 1.0, 0.5, 1.0, 0.0, 0.0, [-0.1, -0.25, 0.0, 0.0, 0.0, 0.0, 0.0])
    @test_throws r"^ArgumentError: the flux surface with the label .* is not closed" flux_surface(
        -0.02, π, 0.0, equ)
    @test flux_label(flux_surface(-0.02, 0.0, 0.0, equ), equ) ≈ -0.02 atol = 1E-12

    for equ in (SolovevEquilibriumITER(), SolovevEquilibriumNSTX(), frc)
        ψ₀ = flux_label(magnetic_axis(0.0, equ), equ)
        for f in (0.01, 0.1, 0.5)
            largest, refused = label_error(f * ψ₀, equ)
            @test largest ≤ 1E-12
            @test refused == 0
        end
        largest, refused = label_error(0.0, equ)
        @test largest ≤ 1E-12
        @test (refused > 0) == (equ === frc)
    end

    # the smallest label on x = 0 separates the closed surfaces of the FRC from the open ones
    limit = minimum(y -> flux_label([1E-9, y, 0.0], frc), range(0, 10; length = 10_001))
    @test limit ≈ -2.376E-4 rtol = 1E-3
    @test label_error(1.001 * limit, frc)[2] == 0
    @test_throws r"^ArgumentError: the flux surface with the label .* is not closed" flux_surface(
        0.999 * limit, θ(7.128), 0.0, frc)
end

@testset "$(rpad("Pressure of the Solov'ev equilibria", 60))" begin
    ξ = SVector(1.1, 0.1, 0.3)

    for equ in (SolovevEquilibriumITER(), SolovevEquilibriumNSTX(),
        SolovevXpointEquilibriumITER())
        @test_throws r"^ArgumentError: pressure is not defined for .* α = " pressure(ξ, equ)
    end

    for equ in (SolovevEquilibrium(6.2, 5.3, 0.32, 1.7, 0.33, 0.0),
        SolovevDoubleXpointEquilibriumNSTX())
        field = FieldFunctions(equ)
        D = DB♭(field, 0.0, ξ)
        # det(DF) J with upper indices. The factor is the one that the covariant components of the
        # cross product need, so J × B follows without the metric.
        current = SVector(D[3, 2] - D[2, 3], D[1, 3] - D[3, 1], D[2, 1] - D[1, 2])
        force = cross(current, B♯(field, 0.0, ξ))
        h = 1E-4
        ∇p = [(pressure(ξ + h * (j .== 1:3), equ) - pressure(ξ - h * (j .== 1:3), equ)) /
              2h
              for j in 1:3]
        @test norm(force - ∇p) < 1E-5 * norm(∇p)
        @test pressure(ξ, equ) ≈ -flux_label(ξ, equ) / equ.R₀^4 rtol = 1E-14
    end
end
