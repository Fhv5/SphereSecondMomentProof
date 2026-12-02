# End-to-end checks for the five-sphere run.
using SphereSecondMomentProof, JSON3, Test

@testset "Five-sphere local minimum classification" begin
    output = run_ssmp(n=5,mode=:both,graphs="all",action=:run)
    results = JSON3.read(read(joinpath(output,"results.json"),String),Dict{String,Any})
    minimum = results["minimum"]
    coverage = results["coverage"]
    @test minimum["global_result_status"]=="five_sphere_value_and_equality_closed"
    @test minimum["equality_status"]=="unique_triangular_bipyramid_orbit"
    @test minimum["connected_local_classification"]=="unique_bipyramid"
    @test length(minimum["graph_verdicts"])==20
    graphs = minimum["graph_verdicts"]
    @test count(g->g["route"]=="spatial_leaf_proposition" && g["minimum_status"]=="excluded_from_local_minima",values(graphs))==10
    @test graphs["Dn{"]["minimum_status"]=="target_candidate"
    @test count(g->g["minimum_status"]=="excluded_from_local_minima",values(graphs))==19
    @test graphs["D`{"]["route"]=="analytic_critical_family"
    @test graphs["D`{"]["general_solver_status"]=="not_required"
    @test length(minimum["case_verdicts"])==72
    @test length(Set(c["graph6"] for c in minimum["case_verdicts"]))==9
    @test all(c->c["graph6"]!="D`{",minimum["case_verdicts"])
    @test coverage["covered_cases"]==coverage["expected_cases"]==83
    @test coverage["covered_search_cases"]==coverage["expected_search_cases"]==72
    @test isempty(coverage["pending_cases"])
    candidates = minimum["candidate_verdicts"]
    @test all(c->c["verdict"]!="excluded_by_moment",candidates)
    @test sort([c["graph6"] for c in candidates if c["verdict"]=="excluded_by_first_order"]) == ["DF{","Df{"]
    @test [c["graph6"] for c in candidates if c["verdict"]=="attains_target"] == ["Dn{"]
    @test length(candidates)==8
    @test all(c->c["graph6"]!="D`{",candidates)
    negative = filter(c->c["verdict"]=="excluded_by_second_order",candidates)
    @test sort([(c["graph6"],c["source_candidate"]) for c in negative]) ==
        sort([("Dhc",1),("Dlc",1),("Djs",1),("Djs",2),("Dl{",2)])
    for c in negative
        value = c["second_order"]["curvature"]
        if c["engine"]=="planar"
            @test parse(BigInt,value["upper"]["numerator"]) < 0
            @test parse(BigInt,value["upper"]["denominator"]) > 0
        else
            @test value["minimal_polynomial"]=="5*t + 16" && value["real_root_index"]==1
        end
    end
    @test isfile(joinpath(output,"summary.md"))
end
