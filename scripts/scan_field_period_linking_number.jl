# Compare the rotational transform of `FieldPeriodEquilibrium` with the geometry of its axis.
#
# The transform is the linking number of a field line with the magnetic axis. The code has a closed form
# for it, which the page "Exact Equilibria with N Field Periods" gives and does not prove. This script is
# its evidence.
#
# In the limit of a field line at the axis, the linking number is the writhe of the axis plus the twist of
# the field line about it. Both are integrals over the axis, so no distance between two curves enters. The
# axis and the field come from the formulas of the paper in `test/helpers/field_periods_paper.jl`, and
# the closed form comes from the package.
#
# The scan takes N ≤ 5, -6 ≤ m₂ ≤ 7, 47 positions of the axis in [0.45, 1.6] and both signs of C₂. A case
# counts when two numbers of points give the same integer. Next to a parameter at which the axis crosses
# itself the writhe converges slowly, and such a case is left out.
#
# The control compares the closed form with the twist alone. It has to differ in some cases: it shows that
# the scan detects a wrong number.
#
# Run it from the repository root. It takes about half a minute with 4 threads:
#
#     julia --startup-file=no --project=. --threads=4 scripts/scan_field_period_linking_number.jl

using ElectromagneticFields
using LinearAlgebra

include(joinpath(@__DIR__, "..", "test", "helpers", "field_periods_paper.jl"))

"The mean value over a period of ζ of the writhe and of the twist of ∂x/∂ρ about the axis."
function writhe_and_twist(paper, ρₐ, n)
    ζs = [2π * i / n for i in 1:n]
    x = [paper.x((ρₐ, ζ, 0.0)) for ζ in ζs]
    b = [paper.B((ρₐ, ζ, 0.0)) for ζ in ζs]
    writhe = 0.0
    for i in 1:n, j in 1:n

        i == j && continue
        r = x[i] - x[j]
        writhe += dot(r, cross(b[i], b[j])) / norm(r)^3
    end
    function normal(ζ)
        tangent = normalize(paper.B((ρₐ, ζ, 0.0)))
        v = paper.x((ρₐ * (1 + 1e-5), ζ, 0.0)) - paper.x((ρₐ * (1 - 1e-5), ζ, 0.0))
        normalize(v - dot(v, tangent) * tangent)
    end
    h = 1e-4
    twist = sum(eachindex(ζs)) do i
        dot(normalize(b[i]), cross(normal(ζs[i]), normal(ζs[i] + h) - normal(ζs[i] - h))) /
        2h
    end
    writhe * (2π / n)^2 / 4π, twist / n
end

"The linking number and the twist, or `nothing` where two numbers of points give no common integer."
function linking_number(paper, ρₐ)
    for (n, m) in ((300, 450), (1200, 1500))
        writhe, twist = writhe_and_twist(paper, ρₐ, n)
        value = writhe + twist
        isinteger = abs(value - round(value)) < 0.02
        isinteger && abs(sum(writhe_and_twist(paper, ρₐ, m)) - value) < 0.02 &&
            return round(Int, value), twist
    end
    nothing
end

"The equilibrium with a small plasma, or `nothing` where the constructor refuses the parameters."
function equilibrium(N, m₂, ρₐ, s)
    try
        FieldPeriodEquilibrium(N, m₂, ρₐ, 1e-6, s)
    catch err
        err isa ArgumentError || rethrow()
        nothing
    end
end

cases = [(N, m₂, ρₐ, s)
         for N in 1:5, m₂ in -6:7, ρₐ in range(0.45, 1.6; length = 47), s in (1, -1)]
results = Vector{Symbol}(undef, length(cases))
detected = zeros(Bool, length(cases))
Threads.@threads for i in eachindex(cases)
    N, m₂, ρₐ, s = cases[i]
    equ = equilibrium(N, m₂, ρₐ, s)
    measured = equ === nothing ? nothing :
               linking_number(field_periods_paper(N, m₂, ρₐ, s), ρₐ)
    if equ === nothing
        results[i] = :refused
    elseif measured === nothing
        results[i] = :unclear
    else
        number, twist = measured
        results[i] = number == rotational_transform(0.0, equ) ? :equal : :different
        detected[i] = abs(twist - rotational_transform(0.0, equ)) > 0.5
    end
end

for result in (:refused, :unclear, :equal, :different)
    println(rpad(result, 10), count(==(result), results))
end
println("control, the twist alone differs in ", count(detected), " cases")

ok = count(==(:different), results) == 0 && count(==(:equal), results) ≥ 2000
println(ok ? "the closed form agrees" : "THE CLOSED FORM IS NOT CONFIRMED")
any(detected) || println("THE CONTROL DOES NOT FAIL")
exit(ok && any(detected) ? 0 : 1)
