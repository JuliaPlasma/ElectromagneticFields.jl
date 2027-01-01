# The two exact three-dimensional equilibria as the papers write them, for any real number type and
# without the package: M. Landreman, arXiv:2609.26742, and O. Issan et al., arXiv:2610.07304.

"Field and flux label of the family with ι = 2: arXiv:2610.07304, equations (4)-(7)."
function constant_transform_paper(ϵ, τ₀)
    a, b, Ω² = sqrt(1 + ϵ), sqrt(1 - ϵ), 1 - τ₀^2
    function field((x, y, z))
        s = (x / a)^2 + (y / b)^2
        F = sqrt(1 - (1 - s)^2 - 4z^2 - 4τ₀ * s * z)
        g = 2z + τ₀ * s
        [(g * x - a * F * y / b) / s, (g * y + b * F * x / a) / s, 1 - s - 2τ₀ * z]
    end
    function label(r)
        Q = Ω² / 2 * (r[1]^2 + r[2]^2 + 4r[3]^2) + 2τ₀ * r[3]
        Ω² / 2 * (Q + sum(abs2, field(r)) / 2 - 1 + τ₀^2 / 2Ω² + Ω² * ϵ^2 / 2)
    end
    (; field, label, slope = -2 / Ω²)
end

"Field and flux label of the sheared family: arXiv:2610.07304, equations (16)-(18)."
function sheared_transform_paper(ϵ, S, λ, τ₁)
    function field((x, y, z))
        ω = complex(x, y)
        K = conj(ω) * sqrt(1 + ϵ / conj(ω)^2)
        Ξ = ω * K + oftype(x, π) / 2 - S + im * τ₁
        e = cis(-λ * z)
        W = im * e * sin(Ξ) / 2K
        [real(W), imag(W), real(e * cos(Ξ)) / λ]
    end
    label(r) = (sin(λ * r[3])^2 + (λ * field(r)[3])^2) / 2
    (; field, label, slope = -1 / λ^2)
end
