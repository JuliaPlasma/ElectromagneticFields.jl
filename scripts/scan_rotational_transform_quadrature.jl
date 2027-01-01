# Measure the factor in the error of the two integrals for the rotational transform.
#
# `rotational_transform` of a `ShearedTransformEquilibrium` is the ratio of two mean values over a
# period. The page "Exact Three-Dimensional Equilibria" proves that the relative error of the
# trapezoidal rule with n points falls like exp(-n δ), with δ the half-width of the strip where the
# integrand is analytic. It does not prove the constant: the code takes n ≥ log(4 / ε) / δ, and the
# factor 4 is measured here.
#
# The script draws random parameters, which include labels next to both ends of the range and
# ϵ from 1e-3 to 100. It takes n so small that exp(-n δ) is about 1e-1, 1e-3 and 1e-6, far above the
# rounding, and compares with the rule whose error is exp(-45). The largest error / exp(-n δ) has
# to be at most 4.
#
# The control repeats the scan with a strip that is 1.3 times as wide as the one of the page. The
# factor then has to exceed 4: it shows that the scan detects a wrong strip.
#
# The integrands and the strips are transcribed from the page, because the code has them inside
# `rotational_transform`.
#
# Run it from the repository root:
#
#     julia --startup-file=no scripts/scan_rotational_transform_quadrature.jl

using Random

const FACTOR = 4
const NSETS = 20000
# parameter sets that need more points than this for the reference value are left out
const NMAX = 20000

trapezoidal(f, n) = sum(i -> f(2π * i / n), 1:n) / n

function random_parameters(rng)
    ψ = rand(rng, Bool) ? 0.499 * rand(rng) : 0.5 - 10.0^(-1 - 2 * rand(rng))
    ϵ = 10.0^(-3 + 5 * rand(rng))
    # S is larger than asin(k), otherwise the surfaces are not nested
    S = asin(sqrt(2ψ)) * (1 + 10.0^(-3 + 4 * rand(rng)))
    τ₁ = rand(rng, Bool) ? ϵ / 2 * (2 * rand(rng) - 1) : 5 * randn(rng)
    (; ψ, ϵ, S, τ₁)
end

"The toroidal and the poloidal integrand, each with the half-width of its strip."
function integrands((; ψ, ϵ, S, τ₁))
    k, k′ = sqrt(2ψ), sqrt(1 - 2ψ)
    toroidal(u) = 1 / hypot(k′, sinh(ϵ * sin(u) / 2 + τ₁))
    poloidal(χ) = 1 / (hypot(2 * (S + atan(k * cos(χ), k′)), ϵ) * hypot(k′, k * cos(χ)))
    poloidal_strip = asinh(k′ / k)
    if S < π / 2
        pole = acos(k′ / k * tan(complex(S, ϵ / 2)))
        poloidal_strip = min(poloidal_strip, abs(imag(pole)))
    end
    (toroidal = (toroidal, asinh(2 * asin(k′) / ϵ)), poloidal = (poloidal, poloidal_strip))
end

"""
The largest error / exp(-n δ) of each integral, with the strips multiplied by `widening`, and the
number of integrals that were compared.
"""
function scan(widening)
    rng = Xoshiro(11)
    largest = Dict(:toroidal => 0.0, :poloidal => 0.0)
    compared = Dict(:toroidal => 0, :poloidal => 0)
    for _ in 1:NSETS
        for (name, (f, strip)) in pairs(integrands(random_parameters(rng)))
            m = ceil(Int, 45 / strip)
            m > NMAX && continue
            compared[name] += 1
            reference = trapezoidal(f, m)
            δ = widening * strip
            for target in (1e-1, 1e-3, 1e-6)
                n = ceil(Int, log(1 / target) / δ)
                # for a wide strip one point can reach the rounding
                exp(-n * δ) > 1e-9 || continue
                factor = abs(trapezoidal(f, n) / reference - 1) / exp(-n * δ)
                # `max` keeps a NaN
                largest[name] = max(largest[name], factor)
            end
        end
    end
    largest, compared
end

function report(title, (largest, compared))
    println(title)
    for name in (:toroidal, :poloidal)
        println("  ", rpad(name, 10), "largest factor ", round(largest[name]; digits = 2),
            " in ", compared[name], " of ", NSETS, " parameter sets")
    end
    largest
end

measured = report("strips of the page", scan(1.0))
control = report("control, strips 1.3 times as wide", scan(1.3))

ok = all(≤(FACTOR), values(measured))
detects = all(>(FACTOR), values(control))
println()
println(ok ? "the factor is at most $FACTOR" : "THE FACTOR EXCEEDS $FACTOR")
detects || println("THE CONTROL DOES NOT FAIL")
exit(ok && detects ? 0 : 1)
