using ElectromagneticFields
using Test

const ξ = [0.8, 0.5, -0.2]

@testset "$(rpad("Names of the flux functions", 60))" begin
    for name in (:flux_label, :boundary_label, :pressure, :rotational_transform,
        :magnetic_axis, :flux_surface, :plot_flux_surfaces, :plot_flux_surfaces!,
        :ConstantTransformEquilibrium, :ShearedTransformEquilibrium)
        @test Base.isexported(ElectromagneticFields, name)
    end
end

# The message names the function and the type.
@testset "$(rpad("Equilibria without the quantity", 60))" begin
    for equ in (ThetaPinchEquilibrium(), SolovevSymmetricEquilibrium(),
        AxisymmetricTokamakCylindricalEquilibrium())
        field = FieldFunctions(equ)
        for (name, call) in (
            "flux_label" => () -> flux_label(ξ, equ),
            "flux_label" => () -> flux_label(field, 0.0, ξ),
            "boundary_label" => () -> boundary_label(equ),
            "pressure" => () -> pressure(ξ, equ),
            "pressure" => () -> pressure(field, 0.0, ξ),
            "magnetic_axis" => () -> magnetic_axis(0.1, equ),
            "flux_surface" => () -> flux_surface(0.1, 0.1, 0.1, equ),
            "rotational_transform" => () -> rotational_transform(0.1, equ))
            @test_throws "ArgumentError: $name is not defined for $(typeof(equ))" call()
        end
    end
end

@testset "$(rpad("A perturbed field has no label and no pressure", 60))" begin
    equ = ConstantTransformEquilibrium()
    field = FieldFunctions(equ, EzCosZPerturbation(0.1))
    @test_throws r"^ArgumentError: flux_label is not defined for a field with a perturbation" flux_label(
        field, 0.0, ξ)
    @test_throws r"^ArgumentError: flux_label is not defined for a field with a perturbation" flux_label(
        field, 0.0, ξ...)
    @test_throws r"^ArgumentError: pressure is not defined for a field with a perturbation" pressure(
        field, 0.0, ξ)
    @test_throws r"^ArgumentError: pressure is not defined for a field with a perturbation" pressure(
        field, 0.0, ξ...)
    # the equilibrium of the field still has them
    @test isfinite(flux_label(ξ, equilibrium(field)))
end
