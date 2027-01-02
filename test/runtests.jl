using SafeTestsets

const GROUPS = isempty(ARGS) ? ["core", "slow"] : ARGS

if "core" in GROUPS
    @safetestset "Aqua" include("quality/aqua.jl")
    @safetestset "ExplicitImports" include("quality/explicit_imports.jl")
    @safetestset "JET" include("quality/jet.jl")
    @safetestset "Plots" include("plots.jl")
    @safetestset "Flux functions" include("analytic/flux_functions.jl")
    @safetestset "Solov'ev flux functions" include("analytic/solovev.jl")
    @safetestset "Exact 3D equilibria" include("analytic/exact_3d.jl")
    @safetestset "Mapped charts" include("analytic/mapped_field.jl")
    @safetestset "Vacuum field from a cubic" include("analytic/cubic_vacuum.jl")
    @safetestset "Equilibria with N field periods" include("analytic/field_periods.jl")
end
if "slow" in GROUPS
    @safetestset "Analytic equilibria" include("analytic/equilibria.jl")
end
