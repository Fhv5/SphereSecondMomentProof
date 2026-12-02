using SphereSecondMomentProof,Test

@testset "SSMP package boundary" begin
    root=normpath(joinpath(@__DIR__,".."))
    census=joinpath(root,"data","census")
    @test readdir(census)==["5spheres.g6"]
    codes=filter(!isempty,strip.(readlines(joinpath(census,"5spheres.g6"))))
    @test length(codes)==20
    graphs=decode_graph6.(codes)
    @test all(g->g.n==5 && is_connected(g),graphs)
    @test encode_graph6.(graphs)==codes
    @test length(unique(canonical_graph_key.(graphs)))==20
    @test_throws ArgumentError run_ssmp(n=4,action=:plan)
    @test_throws ArgumentError run_ssmp(mode=:invalid,action=:plan)
    @test_throws ArgumentError run_ssmp(action=:invalid)
end

module PlanningTests
include("../src/runner/input.jl")
include("../src/runner/report.jl")
include("../src/runner/checks.jl")
mktempdir(planning_checks,mkpath(joinpath(WORKSPACE,"output")))
end
