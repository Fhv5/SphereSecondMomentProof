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
    @test length(minimum["case_verdicts"])==81
    @test coverage["covered_cases"]==87
    @test coverage["expected_cases"]==91
    @test length(coverage["pending_cases"])==4
    @test all(c->c["status"]=="special_treatment_required" && occursin("Positive algebraic dimension",c["reason"]),coverage["pending_cases"])
    candidates = minimum["candidate_verdicts"]
    @test all(c->c["verdict"]!="excluded_by_moment",candidates)
    @test sort([c["graph6"] for c in candidates if c["verdict"]=="excluded_by_first_order"]) == ["DF{","Df{"]
    @test [c["graph6"] for c in candidates if c["verdict"]=="attains_target"] == ["Dn{"]
    family = filter(c->c["verdict"]=="excluded_by_family_proposition",candidates)
    @test length(family)==2
    @test all(c->c["engine"]=="planar" && c["search_status"]=="first_order_pending",family)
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
