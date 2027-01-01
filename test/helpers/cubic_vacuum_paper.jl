# The vacuum field of O. E. López, arXiv:2610.29921, as the paper writes it, for any real number type
# and without the package. Equation numbers are those of the paper.

using LinearAlgebra: cross, dot, norm

cubic_N(ζ) = [1 - ζ^2, im * (1 + ζ^2), 2ζ]
cubic_D(ζ, x) = 6im * ζ^2 + 2 * (complex(x[1], -x[2]) + 2) * ζ - 2x[3]

"The map (13), from the linear system for `x` that the paper solves."
function cubic_map((λ, β, φ))
    ζ = sqrt(λ) * cis(φ)
    u, v = reim(ζ)
    H = 2ζ^2 + 2im * ζ^3
    rows = vcat(transpose(real(cubic_N(ζ))), transpose(imag(cubic_N(ζ))),
        transpose([2u, 2v, λ - 1] / (1 + λ)))
    rows \ [real(H), imag(H), β - 4λ * u * (1 - v) / (1 + λ)^2]
end

"The field (3) for `B₀ = 1`, in cartesian components."
function cubic_field(ξ)
    ζ = sqrt(ξ[1]) * cis(ξ[3])
    imag(cubic_N(ζ) / (ζ * cubic_D(ζ, cubic_map(ξ))))
end

"The label (8a)."
cubic_label((λ, β, φ)) = 900 * (λ - 3 // 20)^2 + 100 * (β - 1 // 50)^2

"The point of the chart on the surface `ψ`, from the ellipse (8a)."
function cubic_surface(ψ, θ, ζ)
    T = typeof(ψ)
    [T(3) / 20 + sqrt(ψ) * cos(T(θ)) / 30, T(1) / 50 + sqrt(ψ) * sin(T(θ)) / 10, T(ζ)]
end

"""
The Gauss linking number of two closed curves with the period 2π, by the trapezoidal rule with `n`
points on each.
"""
function linking(a, b; n = 1200, h = 1e-5)
    nodes = [2π * i / n for i in 1:n]
    sample(c) = [c(s) for s in nodes], [(c(s + h) - c(s - h)) / 2h for s in nodes]
    (x, dx), (y, dy) = sample(a), sample(b)
    total = 0.0
    for i in 1:n, j in 1:n

        r = x[i] - y[j]
        total += dot(r, cross(dx[i], dy[j])) / norm(r)^3
    end
    total * (2π / n)^2 / 4π
end
