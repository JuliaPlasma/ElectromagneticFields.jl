# The equilibria with N field periods of O. Issan, L. José, M. Landreman, J. Citrin and B. Tracey,
# arXiv:2611.07672, as the paper writes them for ρ₀ = 1, for any real number type and without the
# package. Equation numbers are those of the paper. A point is (ρ, ζ, η).

"The functions (3) to (9) and (33) for the mode numbers `m₂ - N`, `m₂` and `m₂ + N`."
function field_periods_paper(N, m₂, ρₐ, s)
    m₁, m₃ = m₂ - N, m₂ + N
    C₁(ρ) = sign(m₁) * ρ^m₁ / m₁^2
    C₃(ρ) = (1 / ρ)^m₃ / m₃^2
    C₅(ρ) = 2 / (N * sqrt(oftype(ρ, abs(m₁) * m₃))) * (1 / ρ)^N
    D(ρ, σ) = m₁ * (m₁ + m₂) * C₁(ρ) + σ * m₃ * (m₃ + m₂) * C₃(ρ)
    # m₁²C₁ - m₃²C₃ without its factors, because the square root turns a rounding error of the
    # difference, which is zero for m₁ > 0 and ρₐ = 1, into one of its square root
    C₂ₐ = s * sqrt((m₁ * C₁(ρₐ) + m₃ * C₃(ρₐ)) * (sign(m₁) * ρₐ^m₁ - (1 / ρₐ)^m₃) *
               D(ρₐ, -1) / (oftype(ρₐ, m₂)^3 * D(ρₐ, 1)))
    C₂(ρ) = C₂ₐ * (ρₐ / ρ)^N * D(ρₐ, -1) / D(ρ, -1)
    C₄(ρ) = N^2 * C₅(ρ) / D(ρ, 1)
    function x((ρ, ζ, η))
        w = C₁(ρ) * cis(m₁ * ζ) + (C₂(ρ) + im * η * C₄(ρ)) * cis(m₂ * ζ) -
            C₃(ρ) * cis(m₃ * ζ)
        [real(w), imag(w), η + C₅(ρ) * sin(N * ζ)]
    end
    function B((ρ, ζ, η))
        w = im * m₁ * C₁(ρ) * cis(m₁ * ζ) +
            im * m₂ * (C₂(ρ) + im * η * C₄(ρ)) * cis(m₂ * ζ) -
            im * m₃ * C₃(ρ) * cis(m₃ * ζ)
        [real(w), imag(w), N * C₅(ρ) * cos(N * ζ)]
    end
    H(ρ, η) = (m₁ * C₁(ρ) + m₃ * C₃(ρ))^2 + m₂^2 * (C₂(ρ)^2 + η^2 * C₄(ρ)^2)
    label((ρ, _, η)) = (H(ρ, η) - H(ρₐ, zero(ρₐ))) / 2
    function jacobian((ρ, _, η))
        D(ρ, -1) / (ρ * D(ρ, 1)) *
        ((m₁ * C₁(ρ) + m₃ * C₃(ρ))^2 - m₂^2 * η^2 * C₄(ρ)^2) -
        D(ρ, 1) / (ρ * D(ρ, -1)) * m₂^2 * C₂(ρ)^2
    end
    (; x, B, H, label, jacobian, C₄, D)
end

# N, m₂, ρₐ, ψ_b, s and the linking number of a field line with the axis. The first eleven are those of
# the figures of the paper.
const FIELD_PERIOD_EXAMPLES = [
    (1, 2, 1.0, 0.02, 1, 0), (2, 3, 1.0, 0.02, 1, 0), (3, 4, 1.0, 0.02, 1, 0),
    (5, 6, 1.0, 0.02, 1, 0), (3, 1, 0.75, 0.32, 1, 0), (3, 1, 1.12, 0.005, 1, 3),
    (3, 1, 1.12, 0.02, 1, 3), (5, 1, 1.04, 0.005, 1, 5), (3, -2, 0.97, 0.05, 1, 3),
    (5, -4, 0.88, 0.05, 1, 5), (3, 2, 0.5, 0.5, 1, 3),
    # the other sign, and the families 1 and 2 with another axis
    (3, 1, 1.12, 0.005, -1, -3), (3, -2, 0.97, 0.05, -1, -3), (3, 2, 0.5, 0.5, -1, -3),
    (3, 4, 1.1, 0.02, -1, 0), (2, 1, 0.8, 0.02, 1, 0),
    # knots, and field lines that wind more than once around the z axis
    (5, 2, 0.5, 0.5, 1, 5), (4, 3, 0.5, 0.5, 1, 8), (2, 5, 1.1, 0.002, 1, -4),
    (1, 2, 0.5, 0.02, 1, 1), (3, 2, 0.9, 0.02, 1, -3),
    # |C₂| > C₁ - C₃ > 0
    (2, 3, 0.664, 0.02, 1, -4), (3, 4, 0.664, 0.02, 1, -9)]
