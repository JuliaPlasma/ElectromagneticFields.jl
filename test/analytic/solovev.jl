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
