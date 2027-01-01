using ElectromagneticFields
using LinearAlgebra
using StaticArrays
using Test

include("../helpers/exact_3d_papers.jl")

# With and without stellarator symmetry, and the axisymmetric limit ϵ = 0.
const CONSTANT = ((0.5, 0.0, 1 / 64), (0.5, 0.5, 0.05), (0.3, -0.4, 0.02), (0.0, 0.0, 0.1))
const SHEARED = ((4.0, 3.5, 3.5, 0.0, 0.1), (1.2, 1.4, 1.6, 0.4, 0.15),
    (0.0, 3.0, 3.5, 0.0, 0.1))

"Each equilibrium with the field, the label and the slope of the pressure from the papers."
function cases(T)
    [[(; equ = ConstantTransformEquilibrium(T.(p)...),
          paper = constant_transform_paper(T.(p[1:2])...)) for p in CONSTANT];
     [(; equ = ShearedTransformEquilibrium(T.(p)...),
          paper = sheared_transform_paper(T.(p[1:4])...)) for p in SHEARED]]
end

const ANGLES = Iterators.product((0.4, 2.5, 3.9), (0.1, 1.7, 4.4))

function points(equ, T)
    [flux_surface(T(f) * equ.ψ_b, T(θ), T(ζ), equ)
     for f in (1 // 10, 1), (θ, ζ) in ANGLES]
end

"Central differences in 256 bits, with a truncation error of about 1e-40."
function ∂(f, x, j; h = big"1e-20")
    e = h * (j .== 1:3)
    (f(x + e) - f(x - e)) / 2h
end

curl(D) = [D[3, 2] - D[2, 3], D[1, 3] - D[3, 1], D[2, 1] - D[1, 2]]

@testset "$(rpad("Types and defaults", 60))" begin
    for E in (ConstantTransformEquilibrium, ShearedTransformEquilibrium)
        @test E <: CartesianEquilibrium
        @test E() isa E{Float64}
    end

    equ = ConstantTransformEquilibrium()
    @test (equ.ϵ, equ.τ₀, equ.ψ_b) == (0.5, 0.0, 1 / 64)
    equ = ShearedTransformEquilibrium()
    @test (equ.ϵ, equ.S, equ.λ, equ.τ₁, equ.ψ_b) == (4.0, 3.5, 3.5, 0.0, 0.1)

    # integers and rationals give floating-point numbers, and the defaults decide no type
    @test ConstantTransformEquilibrium(0, 0, 1 // 64) isa
          ConstantTransformEquilibrium{Float64}
    @test ShearedTransformEquilibrium(4, 3, 2, 1, 1 // 10) isa
          ShearedTransformEquilibrium{Float64}
    @test ConstantTransformEquilibrium(0.3f0) isa ConstantTransformEquilibrium{Float32}
    @test ConstantTransformEquilibrium(0.3f0, 0.1) isa ConstantTransformEquilibrium{Float64}
    @test ShearedTransformEquilibrium(big(2)) isa ShearedTransformEquilibrium{BigFloat}

    @test occursin("τ₀  = -0.4", repr(ConstantTransformEquilibrium(0.3, -0.4, 0.02)))
    @test occursin("τ₁  = 0.4", repr(ShearedTransformEquilibrium(1.2, 1.4, 1.6, 0.4, 0.15)))
end

@testset "$(rpad("Parameters outside the ranges", 60))" begin
    # the limits of ψ_b and of S, from their formulas
    last_label(ϵ, τ₀) = (1 - (1 - τ₀^2) * ϵ)^2 / 4
    smallest_S = asin(sqrt(0.2))

    for (message, parameters) in (
        (r"^ArgumentError: ϵ must be in",
        ((1.0, 0.0, 0.01), (-0.1, 0.0, 0.01),
            (-nextfloat(0.0), 0.0, 0.01), (NaN, 0.0, 0.01), (Inf, 0.0, 0.01))),
        (r"^ArgumentError: τ₀ must be in",
        ((0.5, 1.0, 0.01), (0.5, -1.0, 0.01), (0.5, NaN, 0.01), (0.5, Inf, 0.01))),
        (r"^ArgumentError: ψ_b must be in",
        ((0.5, 0.0, 0.0), (0.5, 0.0, -0.1), (0.5, 0.0, NaN), (0.5, 0.0, Inf),
            (0.5, 0.0, last_label(0.5, 0.0)), (0.5, 0.5, last_label(0.5, 0.5))))
    )
        for p in parameters
            @test_throws message ConstantTransformEquilibrium(p...)
        end
    end
    for p in ((0.0, 0.0, 0.01), (prevfloat(1.0), 0.9, 0.01), (0.5, prevfloat(1.0), 0.01),
        (0.5, nextfloat(-1.0), 0.01), (0.5, 0.0, nextfloat(0.0)),
        (0.5, 0.0, prevfloat(last_label(0.5, 0.0))),
        (0.5, 0.5, prevfloat(last_label(0.5, 0.5))))
        @test ConstantTransformEquilibrium(p...).ψ_b == p[3]
    end

    for (message, parameters) in (
        (r"^ArgumentError: ϵ must be finite",
        ((-nextfloat(0.0), 3.5, 3.5, 0.0, 0.1),
            (NaN, 3.5, 3.5, 0.0, 0.1), (Inf, 3.5, 3.5, 0.0, 0.1))),
        (r"^ArgumentError: λ must be finite",
        ((4.0, 3.5, 0.0, 0.0, 0.1),
            (4.0, 3.5, -1.0, 0.0, 0.1), (4.0, 3.5, NaN, 0.0, 0.1),
            (4.0, 3.5, Inf, 0.0, 0.1))),
        (r"^ArgumentError: τ₁ must be finite",
        ((4.0, 3.5, 3.5, Inf, 0.1),
            (4.0, 3.5, 3.5, -Inf, 0.1), (4.0, 3.5, 3.5, NaN, 0.1))),
        (r"^ArgumentError: ψ_b must be in",
        ((4.0, 3.5, 3.5, 0.0, 0.0),
            (4.0, 3.5, 3.5, 0.0, 0.5), (4.0, 3.5, 3.5, 0.0, -0.1),
            (4.0, 3.5, 3.5, 0.0, NaN))),
        (r"^ArgumentError: S must be finite",
        ((4.0, smallest_S, 3.5, 0.0, 0.1),
            (4.0, 0.1, 3.5, 0.0, 0.1), (4.0, NaN, 3.5, 0.0, 0.1), (4.0, Inf, 3.5, 0.0, 0.1)))
    )
        for p in parameters
            @test_throws message ShearedTransformEquilibrium(p...)
        end
    end
    for p in ((0.0, 3.5, 3.5, 0.0, 0.1), (4.0, 3.5, nextfloat(0.0), 0.0, 0.1),
        (4.0, 3.5, 3.5, 0.0, nextfloat(0.0)), (4.0, 3.5, 3.5, -2.0, prevfloat(0.5)),
        (4.0, nextfloat(smallest_S), 3.5, 0.0, 0.1))
        equ = ShearedTransformEquilibrium(p...)
        @test (equ.ϵ, equ.S, equ.λ, equ.τ₁, equ.ψ_b) == p
    end
end

@testset "$(rpad("The field is that of the papers", 60))" begin
    for (; equ, paper) in cases(Float64)
        field = FieldFunctions(equ)
        for x in points(equ, Float64)
            exact = paper.field(x)
            @test B♭(field, 0.0, x) ≈ exact rtol = 1E-11
            @test B(field, 0.0, x) ≈ norm(exact) rtol = 1E-11
        end
    end

    # the vector potential of the equilibrium itself, in 256 bits
    for (; equ, paper) in cases(BigFloat), x in points(equ, BigFloat)

        D = reduce(hcat, [∂(x -> ElectromagneticFields.A(x, equ), x, j) for j in 1:3])
        @test norm(curl(D) - paper.field(x)) < 1E-30
    end
end

@testset "$(rpad("Force balance, label and pressure", 60))" begin
    for ((; equ, paper), exact) in zip(cases(Float64), cases(BigFloat))
        field = FieldFunctions(equ)
        for x in points(equ, Float64)
            J = curl(DB♭(field, 0.0, x))
            Bvec = B♭(field, 0.0, x)
            # the gradient of the papers' label, in 256 bits, so its rounding does not enter
            ∇ψ = Float64[∂(exact.paper.label, big.(x), j) for j in 1:3]
            force = cross(J, Bvec)
            scale = norm(J) * norm(Bvec)
            @test norm(force - paper.slope * ∇ψ) ≤ 1E-9 * scale
            @test norm(force - paper.slope / 2 * ∇ψ) > 1E-4 * scale    # control
            @test abs(dot(Bvec, ∇ψ)) ≤ 1E-10 * norm(Bvec) * max(norm(∇ψ), 1E-3)

            @test pressure(x, equ) ≈ paper.slope * (paper.label(x) - equ.ψ_b) atol = 1E-12
            @test flux_label(field, 0.0, x) == flux_label(x, equ)
            @test flux_label(field, 0.0, x...) == flux_label(x, equ)
            @test pressure(field, 0.0, x) == pressure(x, equ)
            @test pressure(field, 0.0, x...) == pressure(x, equ)
        end
    end

    for T in (Float32, Float64, BigFloat), (; equ, paper) in cases(T), x in points(equ, T)
        @test flux_label(x, equ) isa T
        @test flux_label(x, equ) ≈ paper.label(x) atol = 200eps(T)
        @test pressure(x, equ) isa T
    end

    # a built field gives the type of the coordinates
    field = FieldFunctions(ConstantTransformEquilibrium())
    x = Float32.(magnetic_axis(0.3, equilibrium(field)))
    @test flux_label(field, 0.0, x) isa Float32
    @test pressure(field, 0.0, x...) isa Float32
end

"The flux surface of the closed form, without the package."
function closed_form(equ::ConstantTransformEquilibrium, ψ, θ, ζ)
    Ω² = 1 - equ.τ₀^2
    Ω = sqrt(Ω²)
    q = complex(-Ω² * equ.ϵ / 2 + sqrt(ψ) * cos(θ), sqrt(ψ) * sin(θ)) * cis(-2ζ)
    L = sqrt((1 + sqrt(1 - 4abs2(q))) / 2)
    w = cis(ζ) * (L + q / L)
    [sqrt(1 + equ.ϵ) * real(w) / Ω, sqrt(1 - equ.ϵ) * imag(w) / Ω,
        imag(q) / Ω - equ.τ₀ * abs2(w) / 2Ω²]
end

function closed_form(equ::ShearedTransformEquilibrium, ψ, θ, ζ)
    k = sqrt(2ψ)
    sz, q = -k * sin(θ), equ.ϵ / 2 * sin(2ζ) + equ.τ₁
    c₁, c₂ = sqrt(1 - sz^2) * cosh(q), sz * sinh(q)
    σ = equ.S - asin(k * cos(θ) / hypot(c₁, c₂)) - atan(c₂ / c₁)
    H = sqrt(4σ^2 + equ.ϵ^2)
    [sqrt((H - equ.ϵ) / 2) * cos(ζ), sqrt((H + equ.ϵ) / 2) * sin(ζ), asin(sz) / equ.λ]
end

@testset "$(rpad("Flux surfaces and the magnetic axis", 60))" begin
    for T in (Float32, Float64, BigFloat), (; equ, paper) in cases(T)

        @test boundary_label(equ) === equ.ψ_b
        for f in (0, 1 // 10, 1), (θ, ζ) in ANGLES

            ψ = T(f) * equ.ψ_b
            x = flux_surface(ψ, T(θ), T(ζ), equ)
            @test x isa Vector{T} && length(x) == 3
            @test paper.label(x) ≈ ψ atol = 1000eps(T)
            @test x ≈ closed_form(equ, ψ, T(θ), T(ζ)) atol = 1000eps(T)
        end
        for ζ in T.((0.1, 1.7, 4.4))
            x = magnetic_axis(ζ, equ)
            @test x isa Vector{T}
            @test x ≈ closed_form(equ, zero(T), zero(T), ζ) atol = 1000eps(T)
            @test paper.label(x) ≈ 0 atol = 1000eps(T)
            @test pressure(x, equ) ≈ -paper.slope * equ.ψ_b rtol = 1E4 * eps(T)
            @test pressure(flux_surface(equ.ψ_b, T(0.3), ζ, equ), equ) ≈ 0 atol = 1000eps(T)
        end
    end

    # rounding gives no point of the axis a label below 0, which has no surface
    for (;equ) in cases(Float64), ζ in range(0, 2π; length = 101)

        @test flux_label(magnetic_axis(ζ, equ), equ) ≥ 0
    end

    # an integer or a rational number does not decide the element type
    for equ in (ConstantTransformEquilibrium(0.5f0), ShearedTransformEquilibrium(4.0f0))
        @test flux_surface(0, 1.0f0, 1.0f0, equ) isa Vector{Float32}
        @test flux_surface(0.01f0, 1, 1.0f0, equ) isa Vector{Float32}
        @test flux_surface(0.01f0, 1.0f0, 1, equ) isa Vector{Float32}
        @test flux_surface(1 // 100, 1, 1, equ) isa Vector{Float32}
        @test magnetic_axis(0, equ) isa Vector{Float32}
        @test flux_surface(0.01, 1.0f0, 1.0f0, equ) isa Vector{Float64}
    end
end

@testset "$(rpad("Labels without a surface", 60))" begin
    # the last surface of each field is beyond its boundary
    constant = ConstantTransformEquilibrium(0.5, 0.5, 0.01)
    sheared = ShearedTransformEquilibrium()
    narrow = ShearedTransformEquilibrium(4.0, 0.5, 3.5, 0.0, 0.1)    # here S gives the limit
    limits = ((constant, (1 - 0.75 * 0.5)^2 / 4), (sheared, 0.5), (narrow, sin(0.5)^2 / 2))

    for (equ, limit) in limits
        for ψ in (-nextfloat(0.0), -0.01, nextfloat(limit, 4), 0.6, Inf, NaN)
            @test_throws r"^ArgumentError: .* has no flux surface" flux_surface(ψ, 0.1, 0.2, equ)
            @test_throws r"^ArgumentError: .* has no flux surface" rotational_transform(ψ, equ)
        end
        for ψ in (0.05, 0.99 * limit), θ in range(0, 2π; length = 9)

            @test ψ > equ.ψ_b || equ === sheared || equ === narrow
            @test flux_label(flux_surface(ψ, θ, 0.2, equ), equ) ≈ ψ atol = 1E-13
        end
        # every angle has a point also on the last surface, where rounding enters the roots
        for ψ in prevfloat.(limit, 1:4), θ in range(0, 2π; length = 33),
            ζ in range(0, 2π; length = 9)
            @test all(isfinite, flux_surface(ψ, θ, ζ, equ))
        end
    end

    # The limits themselves have no surface. Both are exact numbers here, and next to 1/4 the
    # rounding of these two angles makes the inner root of the closed form negative.
    symmetric = ConstantTransformEquilibrium(0.0, 0.0, 0.1)
    for (equ, limit) in ((symmetric, 0.25), (sheared, 0.5))
        @test_throws r"^ArgumentError: .* has no flux surface" flux_surface(limit, 0.1, 0.2, equ)
    end
    @test all(isfinite, flux_surface(prevfloat(0.25), 3.2, 2.7, symmetric))
end

@testset "$(rpad("Points outside the surfaces", 60))" begin
    for equ in (ConstantTransformEquilibrium(), ShearedTransformEquilibrium())
        ψ = 3 // 2 * equ.ψ_b
        x = flux_surface(ψ, 1.0, 1.0, equ)
        @test flux_label(x, equ) ≈ ψ atol = 1E-13
        @test pressure(x, equ) < 0
    end

    # F is not real here
    @test isnan(flux_label([0.5, 0.5, 0.5], ConstantTransformEquilibrium()))
    # the segment of the branch cut, |y| ≤ √ϵ = 2, and a point beyond its end
    @test isnan(flux_label([0.0, 1.9, 0.1], ShearedTransformEquilibrium()))
    @test isfinite(flux_label([0.0, 2.1, 0.1], ShearedTransformEquilibrium()))
end

"Poloidal turns per toroidal turn of a field line of the built field, with the signs of the docstring."
function winding(equ, x; turns = 60, dt = 0.02)
    b(x) = B♯(field, 0.0, x)
    field = FieldFunctions(equ)

    # the point of the axis at the geometric angle φ, by Newton's method for its angle ζ
    function axis(φ)
        ζ = φ
        p(ζ) = complex(magnetic_axis(ζ, equ)[1:2]...)
        for _ in 1:10
            ζ -= angle(p(ζ) * cis(-φ)) * 2E-6 / angle(p(ζ + 1E-6) / p(ζ - 1E-6))
        end
        magnetic_axis(ζ, equ)
    end
    function offset(x, φ)
        a = axis(φ)
        complex(hypot(x[1], x[2]) - hypot(a[1], a[2]), -(x[3] - a[3]))
    end

    φ₀ = angle(complex(x[1], x[2]))
    d, poloidal, φ = offset(x, φ₀), 0.0, 0.0
    while abs(φ) < 2π * turns
        k₁ = b(x)
        k₂ = b(x + dt / 2 * k₁)
        k₃ = b(x + dt / 2 * k₂)
        k₄ = b(x + dt * k₃)
        y = x + dt / 6 * (k₁ + 2k₂ + 2k₃ + k₄)
        φ += angle(complex(y[1], y[2]) / complex(x[1], x[2]))
        next = offset(y, φ₀ + φ)
        poloidal += angle(next / d)
        x, d = y, next
    end
    poloidal / φ
end

"""
The transform of the sheared family from another form of its integrals: with `sin(σ - S) = k sin(u)`
in place of the angle of the package, and a fixed number of points.
"""
function sheared_transform_reference(ϵ, S, τ₁, ψ; n = 2000)
    T = typeof(ψ)
    k = sqrt(2ψ)
    nodes = [2 * T(π) * i / n for i in 1:n]
    toroidal = sum(ζ -> 1 / sqrt(cosh(ϵ / 2 * sin(2ζ) + τ₁)^2 - k^2), nodes)
    poloidal = sum(nodes) do u
        1 / sqrt((4 * (S + asin(k * sin(u)))^2 + ϵ^2) * (1 - k^2 * sin(u)^2))
    end
    toroidal / poloidal
end

@testset "$(rpad("Rotational transform", 60))" begin
    for p in CONSTANT[1:2]
        equ = ConstantTransformEquilibrium(p...)
        @test rotational_transform(p[3] / 2, equ) === 2.0
        x = SVector{3}(flux_surface(p[3] / 2, 0.3, 0.1, equ))
        @test winding(equ, x) ≈ 2 atol = 2E-2
    end
    for p in SHEARED[1:2], ψ in (0.02, 0.1)

        equ = ShearedTransformEquilibrium(p...)
        x = SVector{3}(flux_surface(ψ, 0.3, 0.1, equ))
        @test winding(equ, x) ≈ rotational_transform(ψ, equ) atol = 1.5E-2
    end

    # the same integrals in another variable, in 256 bits
    for p in SHEARED, ψ in (0.02, 0.1)

        exact = sheared_transform_reference(big.(p[1:2])..., big(p[4]), big(ψ))
        for T in (Float32, Float64, BigFloat)
            equ = ShearedTransformEquilibrium(T.(p)...)
            ι = @inferred rotational_transform(T(ψ), equ)
            @test ι isa T
            # T(ψ) differs from ψ by rounding, which moves ι by a few eps
            T === BigFloat || @test ι ≈ exact rtol = 100eps(T)
        end
        equ = ShearedTransformEquilibrium(big.(p)...)
        @test rotational_transform(big(ψ), equ) ≈ exact rtol = 1E-70
    end

    # shear, and the closed form on the axis of the axisymmetric field: ι = 2S / cosh(τ₁)
    equ = ShearedTransformEquilibrium()
    @test abs(rotational_transform(0.02, equ) - rotational_transform(0.1, equ)) > 1E-2
    @test rotational_transform(0.0, equ) ≈ rotational_transform(1E-10, equ) rtol = 1E-8
    equ = ShearedTransformEquilibrium(0.0, 3.0, 3.5, 0.7, 0.1)
    @test rotational_transform(0, equ) ≈ 6 / cosh(0.7) rtol = 1E-14

    # the wider of the two types decides
    @test rotational_transform(0.02, ConstantTransformEquilibrium(0.5f0)) isa Float64
    @test rotational_transform(0.02, ShearedTransformEquilibrium(4.0f0)) isa Float64
    @test rotational_transform(0.02f0, ShearedTransformEquilibrium()) isa Float64

    # Inputs for which the trapezoidal rules with 32 and 64 points agree and are both wrong. In the
    # first one they miss the narrow peaks of the toroidal integrand, in the other two the errors of
    # the poloidal integrals are equal.
    for (ϵ, S, τ₁, ψ) in ((400.0, 3.5, -100sin(π / 16), 0.1),
        (0.01, 0.9317760359523092, 0.0, 0.32), (0.03, 0.9302906095996616, 0.0, 0.32))
        exact = sheared_transform_reference(big.((ϵ, S, τ₁, ψ))...; n = 2^14)
        equ = ShearedTransformEquilibrium(ϵ, S, 1.0, τ₁, ψ)
        @test rotational_transform(ψ, equ) ≈ exact rtol = 1E-12
    end

    # narrow peaks at many places between the points, and integrands close to a singularity
    for ϵ in (0.0, 0.1, 30.0), S in (0.7, 1.5, 1.6), ψ in (0.0, 0.1, 0.2), j in 0:3
        τ₁ = ϵ / 2 * sin(j * π / 8 + 0.01)
        exact = sheared_transform_reference(big.((ϵ, S, τ₁, ψ))...; n = 1000)
        equ = ShearedTransformEquilibrium(ϵ, S, 1.0, τ₁, 0.1)
        @test rotational_transform(ψ, equ) ≈ exact rtol = 1E-13
    end

    # the singularity at 2σ = ±iϵ is the nearest one here, and 256 bits show an error in its place
    exact = sheared_transform_reference(big.((0.1, 0.69, 0.0, 0.2))...)
    equ = ShearedTransformEquilibrium(big.((0.1, 0.69, 1.0, 0.0, 0.1))...)
    @test rotational_transform(big(0.2), equ) ≈ exact rtol = 1E-70

    # next to the label 1/2 the integrands are almost singular, and for a large ϵ the peaks are narrow
    equ = ShearedTransformEquilibrium()
    @test_throws r"do not converge" rotational_transform(prevfloat(0.5), equ)
    @test_throws r"do not converge" rotational_transform(
        0.1, ShearedTransformEquilibrium(1E5))
    # every sample of the toroidal integrand underflows to 0 here
    @test_throws r"underflows to 0" rotational_transform(
        0.1, ShearedTransformEquilibrium(4.0, 3.5, 1.0, 1E3, 0.1))
end

# The equilibria of the precompile workload are in the cache of a new session. This session may have
# filled the cache itself, so the test needs a new one. The parameters are not the defaults.
@testset "$(rpad("A new session makes no trace", 60))" begin
    script = """
    using ElectromagneticFields
    const CACHE = ElectromagneticFields.FIELD_CACHE
    entries = length(CACHE)
    FieldFunctions(ConstantTransformEquilibrium(0.3, 0.2, 0.01))
    constant = length(CACHE) - entries
    FieldFunctions(ShearedTransformEquilibrium(1.2, 1.4, 1.6, 0.4, 0.15))
    sheared = length(CACHE) - entries - constant
    FieldFunctions(ThetaPinchEquilibrium(); cse = false)
    print((constant, sheared, length(CACHE) - entries))
    """
    project = Base.active_project()
    output = read(`$(Base.julia_cmd()) --startup-file=no --project=$project -e $script`, String)
    # the last number is a control: a field that is not in the workload adds an entry
    @test output == "(0, 0, 1)"
end
