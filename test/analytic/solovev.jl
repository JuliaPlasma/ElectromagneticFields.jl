using ElectromagneticFields
using LinearAlgebra
using StaticArrays
using Test

include("../helpers/allocations.jl")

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

const SOLOVEV_PRESETS = (
    SolovevEquilibriumITER(), SolovevEquilibriumNSTX(), SolovevEquilibriumFRC(),
    SolovevXpointEquilibriumITER(), SolovevXpointEquilibriumNSTX(),
    SolovevDoubleXpointEquilibriumNSTX())

"`n` points on the boundary model of `equ`, shrunk towards (1, 0) by the factor `s`."
function model_points(equ, s, n)
    (; ϵ, κ, δ) = equ
    map(0:(n - 1)) do i
        τ = 2 * oftype(ϵ, π) * i / n
        [1 + s * ϵ * cos(τ + asin(δ) * sin(τ)), s * κ * ϵ * sin(τ), oftype(ϵ, 3) / 10]
    end
end

"The covariant toroidal field ±√(B₀² - 2αψ/R₀²), with the sign of B₀."
toroidal(ψ, equ) = copysign(sqrt(equ.B₀^2 - 2 * equ.α * ψ / equ.R₀^2), equ.B₀)

"""
The covariant force J × B minus ∇p, relative to the size of the terms in it.

The factor det(DF) in the current is the one that the covariant components of the cross product
need, so the force follows without the metric. ψ is the third component of the potential.
"""
function force_residual(field, equ, ξ)
    D, b = DB♭(field, 0, ξ), B♯(field, 0, ξ)
    current = SVector(D[3, 2] - D[2, 3], D[1, 3] - D[3, 1], D[2, 1] - D[1, 2])
    ∇p = -(1 - equ.α) / equ.R₀^4 * DA♭(field, 0, ξ)[3, :]
    norm(cross(current, b) - ∇p) / (norm(current) * norm(b) + norm(∇p))
end

@testset "$(rpad("Force balance of the Solov'ev equilibria", 60))" begin
    # a negative B₀, and no toroidal field on the boundary beside one inside the plasma
    others = (SolovevEquilibrium(0.85, -0.3, 0.78, 2.0, 0.35, 0.5),
        SolovevEquilibrium(1.3, 0.0, 0.32, 1.7, 0.33, 0.5))

    for equ in (SOLOVEV_PRESETS..., others...)
        field = FieldFunctions(equ)
        for s in (0.2, 0.6, 0.9), ξ in model_points(equ, s, 8)

            ψ = flux_label(ξ, equ)
            @test force_residual(field, equ, ξ) ≤ 1E-12
            @test B♭(field, 0, ξ)[3] ≈ toroidal(ψ, equ) rtol=1E-12 atol=1E-15
            @test pressure(ξ, equ) ≈ -(1 - equ.α) * ψ / equ.R₀^4 rtol = 1E-14
            @test all(f -> all(isfinite, f(field, 0, ξ)),
                (A♭, DA♭, DDA♭, B♭, DB♭, DB, DDB, b♭, Db♭, DDb♭, a♭, c♭))

            # The poloidal field is the one of ψ alone: √g Bˣ = ∂ψ/∂y and √g Bʸ = -∂ψ/∂x with the
            # signed √g = -x R₀³, and A₂ has no term with α.
            ∂ψ = DA♭(field, 0, ξ)[3, :]
            @test B♭(field, 0, ξ)[1:2] ≈ [-∂ψ[2], ∂ψ[1]] / (ξ[1] * equ.R₀) rtol = 1E-12
            @test A♭(field, 0, ξ)[2] ≈ -equ.B₀ * equ.R₀ * log(ξ[1]) / 2 rtol = 1E-14

            # DDb♭ contains the second derivative of the toroidal field. The central difference of
            # Db♭ with the step h has an error of the order of h² and of eps/h.
            DD, h = DDb♭(field, 0, ξ), 1E-5
            for k in 1:2
                e = h * (1:3 .== k)
                slope = (Db♭(field, 0, ξ + e) - Db♭(field, 0, ξ - e)) / 2h
                @test norm(DD[:, :, k] - slope) ≤ 1E-6 * (1 + norm(DD))
            end
        end
    end
end

@testset "$(rpad("Pressure gradient of the Solov'ev equilibria", 60))" begin
    ξ, h = SVector(1.1, 0.1, 0.3), 1E-4
    for equ in SOLOVEV_PRESETS
        field = FieldFunctions(equ)
        slope = [(pressure(ξ + h * (j .== 1:3), equ) - pressure(ξ - h * (j .== 1:3), equ)) /
                 2h
                 for j in 1:3]
        ∇p = -(1 - equ.α) / equ.R₀^4 * DA♭(field, 0, ξ)[3, :]
        @test norm(slope - ∇p) ≤ 1E-5 * norm(∇p)
        @test pressure(field, 0, ξ) == pressure(ξ, equ)
    end
end

@testset "$(rpad("A Solov'ev field with a constant toroidal component", 60))" begin
    for equ in (SolovevEquilibriumFRC(), SolovevDoubleXpointEquilibriumNSTX())
        field = FieldFunctions(equ)
        for ξ in model_points(equ, 0.9, 12)
            @test B♭(field, 0, ξ)[3] ≈ equ.B₀ rtol=4*eps() atol=0
            @test A♭(field, 0, ξ)[1] ≈ equ.B₀ * equ.R₀ * ξ[2] / (2 * ξ[1]) rtol=4*eps() atol=0
        end
    end
end

@testset "$(rpad("A Solov'ev field where F² < 0", 60))" begin
    equ = SolovevEquilibriumNSTX()
    field = FieldFunctions(equ)
    ξ = [1.9, 0.3, 0.0]
    @test flux_label(ξ, equ) > equ.B₀^2 * equ.R₀^2 / (2 * equ.α)
    b = B♭(field, 0, ξ)
    @test isnan(b[3])
    @test all(isfinite, b[1:2])
    @test isnan(A♭(field, 0, ξ)[1])
    @test all(isfinite, A♭(field, 0, ξ)[2:3])
end

@testset "$(rpad("Toroidal field derivatives where F = 0", 60))" begin
    for B₀ in (0.0, -0.0), α in (0.5, -0.5)

        s = copysign(1.0, B₀)
        @test ElectromagneticFields._toroidal_field(0, 0.0, 1.0, B₀, α) === s * 0.0
        @test ElectromagneticFields._toroidal_field(1, 0.0, 1.0, B₀, α) ===
              -s * sign(α) * Inf
        @test ElectromagneticFields._toroidal_field(1, 0.0, 1.0, B₀, α) ===
              ElectromagneticFields.ForwardDiff.derivative(
            ψ -> ElectromagneticFields._toroidal_field(0, ψ, 1.0, B₀, α), 0.0)
        @test ElectromagneticFields._toroidal_field(2, 0.0, 1.0, B₀, α) === -s * Inf
    end
end

# ∫ (F(ψ(x, s)) - B₀) ds from 0 to y in BigFloat, with 20 Gauss nodes on each of 8 intervals. The
# nodes are the eigenvalues of the Jacobi matrix, so the reference shares no rule with the package.
const GAUSS = eigen(SymTridiagonal(zeros(20), [k / sqrt(4k^2 - 1) for k in 1:19]))

function reference_potential(x, y, equ)
    f(s) = toroidal(flux_label([x, s, 0], equ), equ) - big(equ.B₀)
    h = y / 8
    integral = h * sum(GAUSS.vectors[1, i]^2 *
                   f(h * (j + (1 + big(GAUSS.values[i])) / 2)) for i in 1:20, j in 0:7)
    equ.B₀ * equ.R₀ * y / 2x + equ.R₀ / x * integral
end

@testset "$(rpad("Vector potential of the Solov'ev equilibria", 60))" begin
    for equ in SOLOVEV_PRESETS
        field = FieldFunctions(equ)
        scale = 1 + equ.R₀ * abs(equ.B₀)
        # ψ has no value at x ≤ 0, which the vertical segments of the FRC come close to
        size = equ.κ > 5 ? 0.9 : 1.0
        for ξ in model_points(equ, size, 12)
            x, y = big(ξ[1]), big(ξ[2])
            @test abs(A♭(field, 0, ξ)[1] - reference_potential(x, y, equ)) ≤
                  1E-14 * scale / x

            h = big"1E-6"
            ref(k) = reference_potential(x + k * h, y, equ)
            @test abs(DA♭(field, 0, ξ)[1, 1] - (ref(1) - ref(-1)) / 2h) ≤ 1E-9 * scale / x^4
            DD = DDA♭(field, 0, ξ)
            @test abs(DD[1, 1, 1] - (ref(1) - 2ref(0) + ref(-1)) / h^2) ≤ 1E-7 * scale / x^6
            @test DD[1, 1, 2] ≈ DD[1, 2, 1] rtol=1E-12 atol=1E-14
        end
    end
end

@testset "$(rpad("Number types of the toroidal field", 60))" begin
    for T in (Float32, Float64, BigFloat)
        equ = SolovevEquilibrium(parse.(T, (
            "0.85", "0.3", "0.78", "2.0", "0.35", "1.0"))...)
        field = FieldFunctions(equ)
        for ξ in model_points(equ, T(6) / 10, 8)
            @test eltype(B♭(field, 0, ξ)) == T
            @test eltype(A♭(field, 0, ξ)) == T
            @test force_residual(field, equ, ξ) ≤ 1000 * eps(T)
            # The quadrature rule has the nodes of Float64.
            tolerance = T === BigFloat ? 1E-14 : 100 * eps(T)
            reference = reference_potential(big(ξ[1]), big(ξ[2]), equ)
            @test abs(A♭(field, 0, ξ)[1] - reference) ≤ tolerance
        end
        # A built field converts its result, so the two functions in it are called here directly.
        x, y = T(11) / 10, T(1) / 5
        for α in (zero(T), one(T)), order in 0:2

            @test @inferred(ElectromagneticFields._toroidal_field(
                order, x, equ.R₀, equ.B₀, α)) isa T
            @test @inferred(ElectromagneticFields._toroidal_integral(
                order, x, y, equ.R₀, equ.B₀, α, equ.c[1], equ.c[2], equ.c[3], equ.c[4],
                equ.c[5], equ.c[6], equ.c[7])) isa T
        end
    end

    # A narrower ψ promotes with the equilibrium parameters for both α = 0 and α ≠ 0.
    for α in (0.0, 0.5), order in 0:2

        @test @inferred(ElectromagneticFields._toroidal_field(
            order, Float32(0.0), 1.0, 0.5, α)) isa Float64
    end
end

# A `MappedEquilibrium` can forward its potential to a Solov'ev equilibrium. Then A₁ gets numbers, and
# dual numbers for the derivatives, in place of the symbols of a trace.
@testset "$(rpad("The potential of the Solov'ev equilibria without a trace", 60))" begin
    potential(ξ, equ) = ElectromagneticFields.A₁(ξ, equ)
    gradient(ξ, equ) = ElectromagneticFields.ForwardDiff.gradient(x -> potential(x, equ), ξ)
    for equ in SOLOVEV_PRESETS
        field = FieldFunctions(equ)
        for ξ in SVector{3}.(model_points(equ, 0.9, 8))
            @test potential(ξ, equ) ≈ A♭(field, 0, ξ)[1] rtol=1E-13 atol=1E-15
            @test gradient(ξ, equ) ≈ DA♭(field, 0, ξ)[1, :] rtol=1E-11 atol=1E-13
            @test min_allocated(potential, ξ, equ) == 0
            @test min_allocated(gradient, ξ, equ) == 0
        end
    end
    @test min_allocated(collect, [1.0, 2.0]) > 0
end

@testset "$(rpad("The smooth Solov'ev presets share their code", 60))" begin
    iter, nstx, frc = FieldFunctions.((SolovevEquilibriumITER(), SolovevEquilibriumNSTX(),
        SolovevEquilibriumFRC()))
    @test functions(iter).A♭.f === functions(nstx).A♭.f === functions(frc).A♭.f
    @test functions(iter).B♭.f === functions(nstx).B♭.f === functions(frc).B♭.f
end

# A₁ enters the quantities of a field with two derivatives at most.
@testset "$(rpad("No third x-derivative of the toroidal integral", 60))" begin
    Symbolics = ElectromagneticFields.Symbolics
    x, y = Symbolics.variable(:x), Symbolics.variable(:y)
    second = Symbolics.derivative(
        Symbolics.derivative(
            ElectromagneticFields.A₁([x, y, 0], SolovevEquilibriumITER()), x), x)
    @test_throws r"^ArgumentError: .* has no x-derivative of the order 3" Symbolics.derivative(
        second, x)
end
