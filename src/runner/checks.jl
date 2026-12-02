using Test

function planning_checks(output)
    mkpath(output)
    @testset "Five-sphere planning and reports" begin
        all_options=ssmp_options(["--mode=both","--graphs=all","--output=$output"])
        census,jobs=ssmp_plan(all_options)
        @test length(census.selected)==20
        @test length(census.indices)==9
        @test length(census.leaves)==10
        census_check=five_sphere_census_exhaustion(census)
        @test census_check["checked"]
        @test census_check["nine_contact_seed_graph6"]=="Dn{"
        @test all(leaf -> leaf["minimum_candidates_exhausted"] && leaf["witness_checked"] &&
            leaf["bounds_checked"],census.leaves)
        @test count(j -> j["engine"]=="planar",jobs)==9
        @test count(j -> j["engine"]=="spatial",jobs)==63
        @test Set(j["graph6"] for j in jobs)==Set(census.codes[census.indices])
        @test all(j -> startswith(j["name"],"planar-g6-") || startswith(j["name"],"g6-"),jobs)
        @test all(j -> j["engine"]!="spatial" || j["rank"]==3,jobs)
        @test count(i -> planar_obstruction(census.graphs[i])!==nothing,census.indices)==6
        family=only(census.family_exclusions)
        @test family["graph6"]=="D`{"
        family_witness=family["structural_witness"]
        @test family_witness["checked_pattern"]=="universal vertex and two disjoint outer contacts"
        @test all(i -> isnothing(family_graph_witness(census.graphs[i])),census.indices)
        relabelled=GraphInput.graph_from_edges(5,[(1,2),(1,3),(1,4),(1,5),(2,5),(3,4)])
        @test family_graph_witness(relabelled)["central_vertex"]==1
        @test moment_verdict(Dict("lower"=>rational_record(47//10),"upper"=>rational_record(24//5)))["relation"]=="strictly_above"
        @test moment_verdict(Dict("lower"=>rational_record(14//3),"upper"=>rational_record(14//3)))["relation"]=="inconclusive"
        @test moment_verdict(Dict("minimal_polynomial"=>"3*t - 14","real_root_index"=>1))["relation"]=="equal"
        @test moment_verdict(Dict("minimal_polynomial"=>"5*t - 24","real_root_index"=>1))["relation"]=="strictly_above"
        @test moment_verdict(Dict("minimal_polynomial"=>"t^2 - 1","real_root_index"=>2))["relation"]=="inconclusive"
        moment_candidate=Dict("source_case"=>"check","source_candidate"=>1,
            "status"=>"candidate","M"=>Dict("lower"=>rational_record(5//1),"upper"=>rational_record(5//1)),
            "second_order"=>Dict("status"=>"negative_direction"))
        @test candidate_minimum_verdict("Dhc","planar",moment_candidate)["verdict"]=="excluded_by_second_order"
        delete!(moment_candidate,"second_order")
        @test candidate_minimum_verdict("Dhc","planar",moment_candidate)["verdict"]=="unresolved"
        @test haskey(ssmp_identity(),"data/exact/triangular-bipyramid.json")
        for index in census.indices
            obstruction=planar_obstruction(census.graphs[index])
            if obstruction!==nothing
                @test length(obstruction["common_neighbors"])>=3
                @test all(v -> v ∉ obstruction["common_neighbors"],obstruction["centers"])
            end
        end
        for workers in (1,2),mode in ("planar","spatial","both")
            options=ssmp_options(["--mode=$mode","--graphs=Dhc","--workers=$workers","--output=$output"])
            selected,planned=ssmp_plan(options)
            queues=ssmp_queues(planned,workers,mode)
            names=[job["name"] for q in queues for job in q["jobs"]]
            @test length(names)==length(unique(names))==length(planned)
            @test all(q -> all(j -> j["engine"]==q["engine"],q["jobs"]),queues)
            @test length(planned)==(mode=="both" ? 10 : mode=="planar" ? 1 : 9)
            records=Dict(j["name"]=>Dict{String,Any}("status"=>"covered","solutions"=>Dict{String,Any}[]) for j in planned)
            summary=ssmp_summary(options,selected,planned,records)
            @test summary["selected_mode_status"]=="covered"
            @test summary["full_selected_graphs_in_3d"]==(mode=="both")
            records[first(planned)["name"]]["status"]="special_treatment_required"
            @test ssmp_summary(options,selected,planned,records)["selected_mode_status"]=="unresolved"
        end
        leaves_only=ssmp_options(["--mode=both","--graphs=D?{","--output=$output"])
        leaf_census,leaf_jobs=ssmp_plan(leaves_only)
        @test isempty(leaf_jobs)
        @test ssmp_summary(leaves_only,leaf_census,leaf_jobs,Dict())["full_selected_graphs_in_3d"]
        for mode in ("planar","spatial","both")
            options=merge(all_options,(;mode,selection="D`{"))
            selected,planned=ssmp_plan(options)
            @test isempty(planned)
            @test all(q->isempty(q["jobs"]),ssmp_queues(planned,2,mode))
            summary=ssmp_summary(options,selected,planned,Dict())
            @test summary["covered_cases"]==summary["expected_cases"]==1
            @test summary["covered_search_cases"]==summary["expected_search_cases"]==0
            @test isempty(summary["pending_cases"]) && summary["full_selected_graphs_in_3d"]
            minimum=minimum_verdicts(options,selected,planned,Dict(),summary)
            verdict=minimum["graph_verdicts"]["D`{"]
            @test verdict==family && verdict["minimum_status"]=="excluded_from_local_minima"
            @test verdict["citation"]==FAMILY_PROPOSITION
            @test read_rational(verdict["feasible_second_variation"])==-12//5
            @test isempty(minimum["case_verdicts"]) && isempty(minimum["candidate_verdicts"])
            @test minimum["connected_minimum_status"]=="unresolved"
            report=markdown_report(Dict("coverage"=>summary,"minimum"=>minimum),selected)
            @test occursin("1 by Proposition 9.3",report) && occursin("-12/5",report)
            @test !occursin("cases/",report)
        end
        target_source=Dict{String,Any}("source_case"=>"checked-target","source_candidate"=>1,
            "status"=>"candidate","rank"=>3,"configuration_key"=>"exact-distance-key",
            "second_order"=>Dict("status"=>"rolling_rigid"),
            "M"=>Dict("minimal_polynomial"=>"3*t - 14","real_root_index"=>1),
            "lambdas"=>[Dict("minimal_polynomial"=>"3*t - 1","real_root_index"=>1) for _ in 1:9])
        target_summary=Dict("graphs"=>Dict("Dn{"=>Dict("branches"=>Dict("spatial"=>Dict("candidates"=>[target_source])))))
        target_verdict=[Dict("graph6"=>"Dn{","engine"=>"spatial",
            "source_case"=>"checked-target","source_candidate"=>1,"verdict"=>"attains_target")]
        @test target_rigidity_witness(census,target_summary,target_verdict)["status"]=="verified"
        pop!(target_source["lambdas"])
        @test target_rigidity_witness(census,target_summary,target_verdict)["status"]=="unresolved"
        @test_throws Exception ssmp_options(["--mode=other"])
        @test_throws Exception ssmp_census("1")
        @test_throws Exception ssmp_options(["--output=src/output"])
        @test_throws Exception ssmp_options(["--workers=3"])
        save_record(joinpath(output,"planning-checks.json"),Dict("status"=>"passed"))
    end
end

function engine_checks(options)
    if options.engine=="planar"
        @testset "Planar search and physical multipliers" begin
            T=ArbReal{options.precision}
            balance=T[1 0 1; 0 1 1]
            solve_status,lambda=D.FullEquilibrium.enclose_multipliers(T,balance,T[2,3,5])
            @test solve_status==:ok
            @test all(!IS.zero_excluded(lambda[i]-T(i+1)) for i in 1:2)
            @test first(D.FullEquilibrium.enclose_multipliers(T,balance,T[2,3,6]))==:stationarity
            @test planar_multiplier_status([T(0),T(1)])=="candidate"
            @test planar_multiplier_status([ArbNumerics.setinterval(T(-1),T(1))])=="first_order_pending"
            @test planar_multiplier_status([T(-1),T(1)])=="first_order_discarded"
            graph=AB.graph_data("Dhc")
            tree=LS.rooted_tree(graph)
            pi_value=acos(T(-1))
            lambda=(T(5)+sqrt(T(5)))/T(10)
            state=[T(3)*pi_value/T(5),T(2)*pi_value/T(5),pi_value/T(5),lambda]
            radius=IS.enclosing_rational(T,1//1000000)
            box=[ArbNumerics.setinterval(ArbNumerics.lowerbound(x-radius),ArbNumerics.upperbound(x+radius)) for x in state]
            evaluator=x -> LS.reduced_kkt(T,graph,tree,x[1:3],x[4:4])
            status,image=LS.interval_krawczyk(T,evaluator,box)
            @test status==:unique
            terms=LS.reduced_terms(T,graph,tree,image[1:3])
            candidate=LS.IsolatedCandidate(box,image,image[1:3],terms.centers,terms.moment,:flexible_critical_root)
            record=planar_candidate(graph,tree,candidate,options.precision)
            @test record["rank"]==2
            @test record["first_order"]=="decided"
            @test record["status"]=="candidate"
            @test haskey(record,"second_order")
            @test record["second_order"]["status"]!="not_performed"
            @test length(record["lambdas"])==5
            @test all(c -> c[3]==IS.interval_record(T(0)),record["c"])
            moment=IS.restore_interval(T,record["M"])
            @test !IS.zero_excluded(moment-(T(5)+sqrt(T(5))))
            limited=merge(options,(;boxes=8))
            result=planar_case(Dict("name"=>"bounded-planar","graph6"=>"Dhc"),joinpath(options.output,"bounded-planar"),limited)
            @test result["status"]=="unresolved"
            @test !isempty(result["unresolved_boxes"])
            census=ssmp_census("D]o")
            blocked=planar_case(Dict("name"=>"blocked-planar","graph6"=>census.codes[8]),options.output,options)
            @test blocked["status"]=="covered"
            @test isempty(blocked["solutions"])
            save_record(joinpath(options.output,"planar-checks.json"),Dict("status"=>"passed"))
        end
    else
        @testset "Exact spatial search" begin
            census,jobs=ssmp_plan(merge(options,(;mode="spatial",selection="Dn{")))
            job=first(filter(j -> j["kind"]=="regular",jobs))
            result=SpatialSearch.case_worker(spatial_job(job),joinpath(options.output,"bounded-spatial"))
            @test result["status"]=="covered"
            admissible=filter(s -> get(s,"status","")=="candidate",result["solutions"])
            @test length(admissible)==1
            @test only(admissible)["rank"]==3
            @test only(admissible)["M"]["minimal_polynomial"]=="3*t - 14"
            @test only(admissible)["second_order"]["status"]=="rolling_rigid"
            normalized=ssmp_candidate("spatial",only(admissible),job["name"],1)
            @test normalized["representation"]=="real_algebraic"
            @test normalized["first_order"]=="decided"
            @test normalized["second_order"]["status"]=="rolling_rigid"
            @test length(normalized["c"])==5
            save_record(joinpath(options.output,"spatial-checks.json"),Dict("status"=>"passed"))
        end
    end
end
