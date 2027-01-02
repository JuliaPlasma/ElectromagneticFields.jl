using ExplicitImports
using ElectromagneticFields
using Test

# Each name in an ignore tuple carries its owner in a comment.
const NON_PUBLIC_QUALIFIED = (
    :Dual,  # ForwardDiff
    :derivative,  # ForwardDiff
    :gradient,  # ForwardDiff
    :jacobian,  # ForwardDiff
    :log,  # NaNMath
    :sqrt,  # NaNMath
    :value  # ForwardDiff
)
const MAKIE_EXT_NON_PUBLIC_IMPORTS = (
    :A₁,  # ElectromagneticFields
    :A₂,  # ElectromagneticFields
    :A₃,  # ElectromagneticFields
    :ξ¹,  # ElectromagneticFields
    :ξ²  # ElectromagneticFields
)

# `test_explicit_imports` walks any extension already loaded in this process, so the root call
# includes `MAKIE_EXT_NON_PUBLIC_IMPORTS` alongside the package's own non-public accesses.
# `ElectromagneticFields` relies on implicit imports from its dependencies.
test_explicit_imports(ElectromagneticFields;
    no_implicit_imports = false,
    all_explicit_imports_are_public = (; ignore = MAKIE_EXT_NON_PUBLIC_IMPORTS),
    all_qualified_accesses_are_public = (; ignore = NON_PUBLIC_QUALIFIED))

using CairoMakie
const MAKIE_EXT = Base.get_extension(ElectromagneticFields, :ElectromagneticFieldsMakieExt)
@test MAKIE_EXT isa Module

# `ElectromagneticFieldsMakieExt` relies on implicit imports from `ElectromagneticFields` and `Makie`.
test_explicit_imports(MAKIE_EXT;
    no_implicit_imports = false,
    all_explicit_imports_are_public = (; ignore = MAKIE_EXT_NON_PUBLIC_IMPORTS))
