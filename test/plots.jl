
using CairoMakie
using ElectromagneticFields
using Test

include("helpers/cubic_vacuum_paper.jl")

# One instance of every equilibrium that has a plotting method. Loading CairoMakie above is what
# brings the extension into scope, so this testset doubles as a check that it is found at all.
const plot_equilibria = (
    ABCEquilibrium(),
    AxisymmetricTokamakCartesianEquilibrium(),
    AxisymmetricTokamakCylindricalEquilibrium(),
    AxisymmetricTokamakToroidalEquilibrium(),
    DipoleField(),
    QuadraticPotentialsField(),
    SingularEquilibrium(),
    SolovevSymmetricEquilibrium(),
    SymmetricQuadraticEquilibrium(),
    ThetaPinchEquilibrium(),
    SolovevEquilibriumITER(),
    SolovevEquilibriumNSTX(),
    SolovevEquilibriumFRC(),
    SolovevXpointEquilibriumITER(),
    SolovevDoubleXpointEquilibriumNSTX()
)

# ABC is sampled on a cubic grid, so it takes neither `ny` nor `xlims`/`ylims` and has to sit out
# the tests that vary them.
const rectangular_equilibria = filter(equ -> !(equ isa ABCEquilibrium), plot_equilibria)

isaxis(x) = x isa Makie.Axis || (x isa AbstractVector && all(ax -> ax isa Makie.Axis, x))

@testset "$(rpad("Plotting",60))" begin
    for equ in plot_equilibria
        @test plot_equilibrium(equ) isa Makie.Figure
    end

    # keywords are forwarded to the axis and the contour call, and the per-panel
    # defaults must not collide with what the caller passes
    for equ in plot_equilibria
        @test plot_equilibrium(equ; levels = 5, colorbar = true, colormap = :plasma) isa
              Makie.Figure
    end

    # `size` and `figure` can both carry a figure size, so the precedence is part of the interface:
    # the size chosen for the equilibrium, then `figure`, then an explicit `size`
    figuresize(fig) = Tuple(Makie.widths(fig.scene.viewport[]))
    let equ = ThetaPinchEquilibrium()
        @test figuresize(plot_equilibrium(equ)) == (800, 400)
        @test figuresize(plot_equilibrium(equ; size = (320, 240))) == (320, 240)
        @test figuresize(plot_equilibrium(equ; figure = (; size = (360, 260)))) ==
              (360, 260)
        @test figuresize(plot_equilibrium(equ; size = (320, 240), figure = (;
            size = (360, 260)))) == (320, 240)
    end

    # A non-square grid is what guards against the value matrices being transposed:
    # Makie rejects a matrix whose dimensions do not match (length(x), length(y)),
    # while a square grid accepts a transposed one silently.
    for equ in rectangular_equilibria
        @test plot_equilibrium(equ; nx = 37, ny = 53) isa Makie.Figure
    end

    # plot ranges away from the defaults
    for equ in rectangular_equilibria
        @test plot_equilibrium(equ; xlims = (0.6, 1.4), ylims = (-0.4, +0.4)) isa
              Makie.Figure
    end

    # the singular field diverges on the z axis, so its logarithmic contour levels have
    # to cope with a grid that hits the axis, and with a window in which a component of
    # the vector potential does not change sign
    @test plot_equilibrium(SingularEquilibrium(); nx = 101, ny = 101) isa Makie.Figure
    @test plot_equilibrium(SingularEquilibrium(); nx = 101, ny = 101, colorbar = true) isa
          Makie.Figure
    @test plot_equilibrium(SingularEquilibrium(); xlims = (2.0, 3.0), ylims = (
        2.0, 3.0)) isa
          Makie.Figure

    # drawing into an existing figure, which is how several equilibria are composed,
    # returns the axis or axes that were created
    fig = Makie.Figure()
    for (n, equ) in enumerate(plot_equilibria)
        @test isaxis(plot_equilibrium!(fig[1, n], equ))
    end

    # every position type the extension accepts
    fig = Makie.Figure()
    @test isaxis(plot_equilibrium!(fig[1, 1], SolovevEquilibriumITER()))
    @test isaxis(plot_equilibrium!(fig[1, 2][1, 1], SolovevEquilibriumNSTX()))
    @test isaxis(plot_equilibrium!(Makie.GridLayout(fig[1, 3]), ThetaPinchEquilibrium()))

    # equilibria without a plotting method
    @test_throws ArgumentError plot_equilibrium(PenningTrapUniformEquilibrium())
    @test_throws ArgumentError plot_equilibrium(PenningTrapBottleEquilibrium())
    @test_throws ArgumentError plot_equilibrium(PenningTrapAsymmetricEquilibrium())
end

surfaces(ax) = filter(p -> p isa Makie.Surface, ax.scene.plots)
curves(ax) = filter(p -> p isa Makie.Lines, ax.scene.plots)

"The chart coordinates of the vertex `(i, j)` of a surface plot."
function vertex(field, p, i, j)
    from_cartesian(field, 0.0, [Float64(p[k][][i, j]) for k in 1:3])
end

@testset "$(rpad("Flux surfaces: $(nameof(typeof(equ)))",60))" for equ in (
    ConstantTransformEquilibrium(), ShearedTransformEquilibrium(), SolovevEquilibriumITER())
    field = FieldFunctions(equ)
    outer = boundary_label(equ)
    inner = (flux_label(magnetic_axis(0.0, equ), equ) + outer) / 2

    fig = Makie.Figure()
    full = plot_flux_surfaces!(fig[1, 1], equ; cut = nothing, nθ = 17, nζ = 25)
    # the labels in descending order: the plot sorts them, because CairoMakie draws in that order
    cut = plot_flux_surfaces!(fig[1, 2], equ; labels = (outer, inner), cut = (0, π / 2),
        lines = 3, nθ = 17, nζ = 25, nsteps = 200)

    @test full isa Makie.Axis3
    @test length(surfaces(full)) == 1 && isempty(curves(full))
    @test length(surfaces(cut)) == 4    # two surfaces and the two cross-sections
    @test length(curves(cut)) == 3

    # the label and the colour of each vertex are those of the field
    for (p, label) in (
        (surfaces(full)[1], outer), (surfaces(cut)[1], inner), (surfaces(cut)[2], outer))
        @test size(p[1][]) == (17, 25)
        for i in (1, 7, 17), j in (1, 12, 25)

            ξ = vertex(field, p, i, j)
            @test flux_label(ξ, equ) ≈ label atol = 1E-5
            @test p.color[][i, j] ≈ B(field, 0.0, ξ) rtol = 1E-5
        end
    end

    # a cross-section runs from the axis to the outermost surface, at the two ends of the cut
    for (p, ζ) in zip(surfaces(cut)[3:4], (π / 2, 2π))
        nr = size(p[1][], 2)
        x = to_cartesian(field, 0.0, magnetic_axis(ζ, equ))
        @test all(Float64[p[k][][i, 1] for k in 1:3] ≈ x for i in 1:17)
        labels = [flux_label(vertex(field, p, 7, j), equ) for j in 1:nr]
        @test issorted(labels)
        @test last(labels) ≈ outer atol = 1E-5
        x = to_cartesian(field, 0.0, flux_surface(outer, 2π * 6 / 16, ζ, equ))
        @test Float64[p[k][][7, nr] for k in 1:3] ≈ x
        @test p.color[][7, 9] ≈ B(field, 0.0, vertex(field, p, 7, 9)) rtol = 1E-5
    end

    # one range of colours for all surfaces of a picture
    @test allequal(p -> p.colorrange[], surfaces(cut))
    lo, hi = surfaces(cut)[1].colorrange[]
    @test extrema(Iterators.flatten(p.color[] for p in surfaces(cut))) == (lo, hi)

    # The cut is a range of ζ, which is not the geometric angle, so only its middle is tested.
    middle(p) = count(abs.(mod2pi.(atan.(p[2][], p[1][])) .- π / 4) .< 0.3)
    @test all(==(0), middle.(surfaces(cut)[1:2]))
    @test middle(surfaces(full)[1]) > 0    # control

    # the field lines stay on the outermost surface, and have the length of a circle about z
    for (i, line) in enumerate(curves(cut))
        q = line[1][]
        @test length(q) == 201
        for x in q[1:50:end]
            @test flux_label(from_cartesian(field, 0.0, Float64.(x)), equ) ≈ outer atol = 1E-4
        end
        @test q[1] ≈
              to_cartesian(field, 0.0, flux_surface(outer, 2π * i / 3, π / 2, equ))
        len = sum(n -> hypot((q[n + 1] - q[n])...), 1:200)
        @test len ≈ 2π * hypot(q[1][1], q[1][2]) rtol = 1E-2
    end

    mktempdir() do dir
        Makie.save(joinpath(dir, "figure.png"), fig)
        @test filesize(joinpath(dir, "figure.png")) > 10_000
    end
end

@testset "$(rpad("Flux surfaces: keywords",60))" begin
    equ = ConstantTransformEquilibrium()
    opts = (; nθ = 9, nζ = 9)
    figuresize(fig) = Tuple(Makie.widths(fig.scene.viewport[]))
    axis3(fig) = only(filter(x -> x isa Makie.Axis3, fig.content))
    draw(; kw...) = plot_flux_surfaces!(Makie.Figure()[1, 1], equ; opts..., kw...)

    @test figuresize(plot_flux_surfaces(equ; opts...)) == (800, 600)
    @test figuresize(plot_flux_surfaces(equ; opts..., figure = (; size = (360, 260)))) ==
          (360, 260)
    @test figuresize(plot_flux_surfaces(equ; opts..., size = (320, 240),
        figure = (; size = (360, 260)))) == (320, 240)

    # one Colorbar, or none
    for colorbar in (true, false)
        fig = plot_flux_surfaces(equ; opts..., colorbar)
        @test count(x -> x isa Makie.Colorbar, fig.content) == colorbar
    end

    # the length of the field lines, the colours, and the keywords of the axis
    line = only(curves(draw(; lines = 1, linelength = 0.5, nsteps = 50)))[1][]
    @test sum(n -> hypot((line[n + 1] - line[n])...), 1:50) ≈ 0.5 rtol = 1E-3
    plasma = Makie.to_colormap(:plasma)
    @test Makie.to_colormap(surfaces(draw(; colormap = :plasma))[1].colormap[]) == plasma
    @test draw(; title = "a title").title[] == "a title"
    @test draw().ztickformat[]([-0.2, 0.0, 0.2]) == ["", "0", ""]

    # the camera looks at the middle of the cut, unless the caller says otherwise
    x = magnetic_axis(5π / 4, equ)
    @test draw(; cut = (π, 3π / 2)).azimuth[] ≈ atan(x[2], x[1])
    @test draw(; azimuth = 0.3).azimuth[] == 0.3

    # a label may be a number of its own
    @test length(surfaces(draw(; labels = 0.01, cut = nothing))) == 1

    @test_throws r"^ArgumentError: labels must hold" draw(; labels = ())
    for cut in ((1, 1), (1, 0), (0, 2π), (0, NaN))
        @test_throws r"^ArgumentError: cut must be" draw(; cut)
    end
    @test_throws "ArgumentError: boundary_label is not defined" plot_flux_surfaces(ThetaPinchEquilibrium())
    @test_throws "ArgumentError: flux_surface is not defined" plot_flux_surfaces(SolovevXpointEquilibriumITER())

    # the boundary of the FRC is open at x = 0, and a surface inside it is closed
    frc = SolovevEquilibriumFRC()
    @test_throws r"^ArgumentError: the flux surface with the label .* is not closed" plot_flux_surfaces(frc)
    inside = flux_label(magnetic_axis(0, frc), frc) / 100
    # The smallest and the largest label that have a surface. On the last surface of the first field
    # |B| is NaN at some vertices. In the second one the labels of the cross-section round upwards.
    symmetric = ConstantTransformEquilibrium(0.5, 0.0, prevfloat(0.0625))
    asymmetric = ConstantTransformEquilibrium(0.7, 0.5, prevfloat((1 - 0.75 * 0.7)^2 / 4))
    mktempdir() do dir
        for (n, (equ, label)) in enumerate(((frc, inside), (equ, 0),
            (symmetric, symmetric.ψ_b), (asymmetric, asymmetric.ψ_b)))
            fig = plot_flux_surfaces(equ; labels = label)
            @test all(isfinite, surfaces(axis3(fig))[1].colorrange[])
            Makie.save(joinpath(dir, "$n.png"), fig)
            @test filesize(joinpath(dir, "$n.png")) > 10_000
        end
    end

    # the exact three-dimensional fields have this picture as their default one
    for equ in (equ, ShearedTransformEquilibrium(), CubicVacuumEquilibrium(),
        FieldPeriodEquilibrium())
        fig = plot_equilibrium(equ; opts..., colorbar = false)
        @test figuresize(fig) == (800, 600)
        @test length(surfaces(axis3(fig))) == 3
        ax = plot_equilibrium!(Makie.Figure()[1, 1], equ; opts..., cut = nothing)
        @test ax isa Makie.Axis3 && length(surfaces(ax)) == 1
    end
end

# The points and the colours are those of the formulas of the paper. The inverse map has no value at
# a vertex of the boundary that single precision rounds outwards, so no test here needs it.
@testset "$(rpad("Flux surfaces: CubicVacuumEquilibrium",60))" begin
    equ = CubicVacuumEquilibrium()
    nθ, nζ = 17, 25
    θ, φ = range(0, 2π; length = nθ), range(1.2, 2π; length = nζ)
    at(p, i, j) = Float64[p[k][][i, j] for k in 1:3]

    ax = plot_flux_surfaces!(
        Makie.Figure()[1, 1], equ; labels = (1.0, 0.3), cut = (0.0, 1.2),
        lines = 2, nsteps = 200, nθ, nζ)
    sheets = surfaces(ax)
    @test length(sheets) == 4 && length(curves(ax)) == 2
    for (p, ψ) in zip(sheets, (0.3, 1.0)), i in 1:nθ, j in 1:nζ
        ξ = cubic_surface(ψ, θ[i], φ[j])
        @test at(p, i, j) ≈ cubic_map(ξ) atol = 1E-6
        @test p.color[][i, j] ≈ norm(cubic_field(ξ)) rtol = 1E-6
    end
    for (p, ζ) in zip(sheets[3:4], (1.2, 2π)), i in 1:nθ

        @test at(p, i, 1) ≈ cubic_map([0.15, 0.02, ζ]) atol = 1E-6
        @test at(p, i, size(p[1][], 2)) ≈ cubic_map(cubic_surface(1.0, θ[i], ζ)) atol = 1E-6
    end

    # the whole surface is closed in both angles
    whole = only(surfaces(plot_flux_surfaces!(
        Makie.Figure()[1, 1], equ; cut = nothing, nθ, nζ)))
    @test all(i -> at(whole, i, 1) ≈ at(whole, i, nζ), 1:nθ)
    @test all(j -> at(whole, 1, j) ≈ at(whole, nθ, j), 1:nζ)
end
