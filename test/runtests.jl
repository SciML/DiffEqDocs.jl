using DiffEqDocs, DifferentialEquations
using Test
using ExplicitImports

# Tests are just for docs generation

@testset "ExplicitImports" begin
    @test check_no_implicit_imports(DiffEqDocs) === nothing
    @test check_no_stale_explicit_imports(DiffEqDocs) === nothing
end

@testset "Documenter errors" begin
    makefile = readlines(joinpath(pkgdir(DiffEqDocs), "docs", "make.jl"))
    warnonly = only(filter(line -> occursin("warnonly =", line), makefile))
    @test !occursin(":cross_references", warnonly)

    imports = join(makefile, '\n')
    @test occursin("OrdinaryDiffEqFunctionMap", imports)
    @test occursin("OrdinaryDiffEqNewmark", imports)
end

module BouncingBallExample

    using DiffEqDocs: DiffEqDocs
    using Test

    const CALLBACKS_PAGE = joinpath(pkgdir(DiffEqDocs), "docs", "src", "features", "callback_functions.md")
    const EXAMPLE_BLOCKS = eachmatch(r"^```@example callback6\n(.*?)^```"ms, read(CALLBACKS_PAGE, String))
    # Load the ODE and callback definitions before the plotting block.
    for block in Iterators.take(EXAMPLE_BLOCKS, 2)
        include_string(@__MODULE__, block.captures[1], CALLBACKS_PAGE)
    end

    @testset "Bouncing ball callback" begin
        @testset "$contact" for (contact, x0, times, flags, final_x) in (
                ("corner contact", 1.0, [1.0], [(true, true)], 0.45),
                ("separate contacts", 1.25, [1.0, 1.25], [(true, false), (false, true)], 0.225),
            )
            event_times = Float64[]
            event_flags = NTuple{2, Bool}[]
            function record_and_bounce!(integrator, simultaneous_events)
                push!(event_times, integrator.t)
                push!(event_flags, Tuple(simultaneous_events .!= 0))
                return affect!(integrator, simultaneous_events)
            end

            callback = DE.VectorContinuousCallback(condition, record_and_bounce!, 2)
            prob = DE.ODEProblem(f, [1.0, -1.0, x0, -1.0], (0.0, 1.5), 0.0)
            sol = DE.solve(prob, DE.Tsit5(); callback, dt = 0.125, adaptive = false)

            @test event_times ≈ times
            @test event_flags == flags
            @test sol(first(event_times); continuity = :right)[2] ≈ 0.9
            @test sol(last(event_times); continuity = :right)[4] ≈ 0.9
            @test sol(1.5)[3] ≈ final_x
        end
    end

end
