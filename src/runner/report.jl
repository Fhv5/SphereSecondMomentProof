# Graph and candidate results.
include("minimum_verdicts.jl")

function ssmp_candidate(engine,solution,case_name,index)
    if engine=="planar"
        return merge(solution,Dict("source_case"=>case_name,"source_candidate"=>index))
    end
    return Dict("source_case"=>case_name,"source_candidate"=>index,"rank"=>3,
        "representation"=>"real_algebraic","status"=>solution["status"],
        "first_order"=>solution["status"]=="multiplier_family_unresolved" ? "pending" : "decided",
        "second_order"=>get(solution,"second_order",Dict("status"=>"not_applicable")),
        "c"=>solution["coordinates"],"lambdas"=>solution["lambdas"],"M"=>solution["M"],
        "configuration_key"=>solution["configuration_key"],
        "multiplier_directions"=>get(solution,"multiplier_directions",[]))
end

function ssmp_summary(options,census,jobs,records)
    graphs=Dict{String,Any}()
    for index in census.indices
        branches=Dict{String,Any}()
        for engine in ("planar","spatial")
            selected=filter(j -> j["graph_index"]==index && j["engine"]==engine,jobs)
            if isempty(selected)
                branches[engine]=Dict("status"=>"not_requested","expected_cases"=>0,"covered_cases"=>0,"candidates"=>Dict{String,Any}[])
                continue
            end
            pending=String[]
            candidates=Dict{String,Any}[]
            exact_seen=Dict{String,Any}()
            for job in selected
                result=get(records,job["name"],Dict())
                get(result,"status","")=="covered" || push!(pending,job["name"])
                for (number,solution) in enumerate(get(result,"solutions",[]))
                    if engine=="spatial" && !haskey(solution,"configuration_key")
                        solution["status"] in ("inadmissible","not_critical") ||
                            error("Missing spatial configuration key in $(job["name"])")
                        continue
                    end
                    candidate=ssmp_candidate(engine,solution,job["name"],number)
                    if engine=="spatial"
                        key=candidate["configuration_key"]
                        if haskey(exact_seen,key)
                            prior=exact_seen[key]
                            prior["status"]==candidate["status"] &&
                                all(k -> prior["M"][k]==candidate["M"][k],("minimal_polynomial","real_root_index")) || error("Conflicting algebraic candidate records")
                            continue
                        end
                        exact_seen[key]=candidate
                    end
                    push!(candidates,candidate)
                end
            end
            branches[engine]=Dict("status"=>isempty(pending) ? "covered" : "unresolved",
                "expected_cases"=>length(selected),"covered_cases"=>length(selected)-length(pending),
                "pending_cases"=>pending,"candidates"=>candidates,
                "retained_candidates"=>count(c -> c["status"]!="first_order_discarded",candidates),
                "first_order_pending"=>count(c -> c["first_order"]=="pending",candidates))
        end
        requested=[branch for branch in values(branches) if branch["status"]!="not_requested"]
        selected_covered=all(branch -> branch["status"]=="covered",requested)
        both_covered=all(branch -> branch["status"]=="covered",values(branches))
        retained=sum(get(branch,"retained_candidates",0) for branch in values(branches))
        first_order_pending=sum(get(branch,"first_order_pending",0) for branch in values(branches))
        disposition=!both_covered ? "full_spatial_scope_not_closed" : retained==0 ? "no_minimum_candidates" : "candidate_graph"
        graphs[census.codes[index]]=Dict("graph6"=>census.codes[index],
            "selected_mode_status"=>selected_covered ? "covered" : "unresolved",
            "full_spatial_status"=>both_covered ? "covered" : "unresolved",
            "disposition"=>disposition,"first_order_pending"=>first_order_pending,"branches"=>branches)
    end
    pending=[Dict("case"=>job["name"],"status"=>get(get(records,job["name"],Dict()),"status","not_attempted"),
        "reason"=>get(get(records,job["name"],Dict()),"reason","Pending or unattempted computation"))
        for job in jobs if get(get(records,job["name"],Dict()),"status","")!="covered"]
    covered_search_cases=length(jobs)-length(pending)
    for leaf in census.leaves
        graphs[leaf["graph6"]]=Dict("graph6"=>leaf["graph6"],"disposition"=>leaf["status"],
            "full_spatial_status"=>get(leaf,"minimum_candidates_exhausted",false) ? "covered" : "unresolved",
            "leaf"=>leaf)
        get(leaf,"minimum_candidates_exhausted",false) || push!(pending,Dict("case"=>leaf["graph6"],
            "status"=>leaf["status"],"reason"=>"Leaf exclusion lacks a checked structural witness"))
    end
    for exclusion in census.family_exclusions
        code=exclusion["graph6"]
        graphs[code]=Dict("graph6"=>code,"full_spatial_status"=>"covered",
            "disposition"=>"excluded_by_family_proposition","family_exclusion"=>exclusion)
    end
    expected=length(jobs)+length(census.leaves)+length(census.family_exclusions)
    return Dict("mode"=>options.mode,"sphere_count"=>5,"selection"=>options.selection,
        "selected_mode_status"=>isempty(pending) ? "covered" : "unresolved",
        "full_selected_graphs_in_3d"=>isempty(pending) && (options.mode=="both" || isempty(census.indices)),
        "scope"=>"Structural exclusions and requested search cases for selected connected five-sphere graphs",
        "expected_cases"=>expected,"covered_cases"=>expected-length(pending),
        "expected_search_cases"=>length(jobs),"covered_search_cases"=>covered_search_cases,
        "graphs"=>graphs,"pending_cases"=>pending,"leaf_graphs"=>census.leaves,
        "planar_scope"=>"Minimum candidates; nonnegative-multiplier feasibility during search",
        "spatial_scope"=>"Algebraic critical configurations followed by physical first order")
end

function write_ssmp_report(options)
    check_ssmp_identity(options)
    census,jobs=ssmp_plan(options)
    records=Dict{String,Any}()
    for job in jobs
        path=joinpath(options.output,"cases",job["name"],"result.json")
        isfile(path) || continue
        record=read_record(path)
        if get(record,"status","")=="running"
            record["status"]="unresolved"
            record["reason"]="Worker ended before completing this case"
            for file in readdir(options.output)
                startswith(file,"active-$(job["engine"])-") && endswith(file,".json") || continue
                active=read_record(joinpath(options.output,file))
                get(active,"case","")==job["name"] || continue
                interruption=joinpath(options.output,replace(file,"active-"=>"interruption-"))
                isfile(interruption) && (record["reason"]=read_record(interruption)["reason"])
            end
            save_record(path,record)
        end
        records[job["name"]]=record
    end
    summary=ssmp_summary(options,census,jobs,records)
    minimum = minimum_verdicts(options,census,jobs,records,summary)
    summary["minimum_result_status"] = minimum["global_result_status"]
    results = Dict("coverage"=>summary, "minimum"=>minimum)
    save_record(joinpath(options.output,"results.json"),results)
    save_text(joinpath(options.output,"summary.md"),markdown_report(results,census))
    files = ["run.json","plan.json","results.json","summary.md"]
    for job in jobs, name in ("system.json","result.json")
        path = "cases/" * job["name"] * "/" * name
        isfile(joinpath(options.output,path)) && push!(files,path)
    end
    hashes = Dict(path=>bytes2hex(sha256(read(joinpath(options.output,path)))) for path in files)
    save_record(joinpath(options.output,"evidence-manifest.json"),Dict("sha256"=>hashes))
    return summary
end

function markdown_report(results,census)
    coverage = results["coverage"]
    minimum = results["minimum"]
    io = IOBuffer()
    println(io,"# Five-sphere second moment\n")
    if haskey(coverage,"expected_search_cases")
        leaf_count=count(leaf->leaf["minimum_candidates_exhausted"],coverage["leaf_graphs"])
        families=[g for g in values(minimum["graph_verdicts"]) if g["route"]=="analytic_critical_family"]
        println(io,"Graphs excluded before search: ",leaf_count," by the leaf proposition and ",
            length(families)," by Proposition 9.3.")
        for g in families
            curvature=read_rational(g["feasible_second_variation"])
            println(io,"Graph ``",g["graph6"],"`` consists of two triangles sharing a vertex. ",
                "Every admissible critical configuration admits a feasible motion with second variation ",
                numerator(curvature),"/",denominator(curvature),".")
        end
        println(io,"\nSearch cases completed: ",coverage["covered_search_cases"],"/",coverage["expected_search_cases"],".")
    else
        println(io,"General search coverage: ",coverage["covered_cases"],"/",coverage["expected_cases"],".")
    end
    println(io,"\nConnected local minimum classification: ",replace(minimum["connected_local_classification"],'_'=>' '),".")
    println(io,"\nGlobal minimum: ",replace(minimum["global_result_status"],'_'=>' '),".")
    if minimum["equality_status"]=="unique_triangular_bipyramid_orbit"
        moment = minimum["target_moment"]
        println(io,"\nThe triangular bipyramid attains ",moment["numerator"],"/",moment["denominator"],
            ", uniquely up to isometry and relabelling.")
    end
    println(io,"\n| Contact graph | Method | Minimum decision |\n| --- | --- | --- |")
    for index in census.selected
        code = census.codes[index]
        g = minimum["graph_verdicts"][code]
        println(io,"| ``",code,"`` | ",replace(g["route"],'_'=>' ')," | ",replace(g["minimum_status"],'_'=>' ')," |")
    end
    println(io,"\n## Candidates from the search\n")
    candidates = minimum["candidate_verdicts"]
    searched = Set(c["graph6"] for c in minimum["case_verdicts"])
    represented = Set(c["graph6"] for c in candidates)
    empty_graphs = [code for code in census.codes if code in searched && !(code in represented) &&
        coverage["graphs"][code]["full_spatial_status"] == "covered"]
    println(io,"Graphs assigned to search: ",length(searched),". Candidate records: ",length(candidates),
        " from ",length(represented)," graphs.")
    if !isempty(candidates)
        println(io,"Planar entries are isolated boxes and spatial entries are algebraic roots.")
    end
    if !isempty(empty_graphs)
        println(io,"The search retained no candidate for ",join(("``"*g*"``" for g in empty_graphs),", "),".")
    end
    if !isempty(candidates)
        println(io,"\n| Graph6 | Candidate in its source case | Decision |\n| --- | --- | --- |")
    end
    for c in candidates
        path = "cases/" * c["source_case"] * "/result.json"
        kind = c["engine"]=="planar" ? "Planar box" : "Spatial root"
        decision = c["verdict"]
        reason = if decision=="excluded_by_first_order"
            "A contact multiplier is negative."
        elseif decision=="excluded_by_family_proposition"
            "The critical family admits a feasible descent."
        elseif decision=="excluded_by_second_order"
            "A feasible direction has negative second variation."
        elseif decision=="attains_target"
            "Attains the target moment."
        else
            c["reason"] * "."
        end
        println(io,"| ``",c["graph6"],"`` | [",kind," #",c["source_candidate"],"](",path,") | ",reason," |")
    end
    pending = coverage["pending_cases"]
    if !isempty(pending)
        println(io,"\n## Cases left open by the general search\n")
        cases = Dict(c["case"]=>c for c in minimum["case_verdicts"])
        for code in census.codes
            group = filter(c->haskey(cases,c["case"]) && cases[c["case"]]["graph6"]==code,pending)
            isempty(group) && continue
            graph = minimum["graph_verdicts"][code]
            if graph["route"]=="analytic_critical_family" && all(c->
                    c["status"]=="special_treatment_required" &&
                    startswith(c["reason"],"Positive algebraic dimension"),group)
                links = ["["*c["case"][findlast(==('-'),c["case"])+1:end]*"](cases/"*c["case"]*"/result.json)" for c in group]
                println(io,"- ``",code,"`` (two triangles sharing a vertex). The ",length(group),
                    " spatial systems (",join(links,", "),") have positive algebraic dimension. ",
                    "The solver leaves their solution sets open. The family proposition covers all admissible critical configurations ",
                    "of this graph and gives a feasible motion with second variation −12/5. This excludes a local minimum.")
            else
                for c in group
                    println(io,"- ``",code,"`` · ",cases[c["case"]]["engine"]," · ",c["case"]," · ",c["reason"],".")
                end
            end
        end
    end
    return String(take!(io))
end
