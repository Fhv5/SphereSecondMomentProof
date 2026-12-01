# Preserve exact algebraic objects and outward intervals in the same candidate report.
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

# Aggregate selected branches without confusing a one-dimension result with full spatial coverage.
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
                    engine=="spatial" && !haskey(solution,"configuration_key") && continue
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
    for leaf in census.leaves
        graphs[leaf["graph6"]]=Dict("graph6"=>leaf["graph6"],"disposition"=>leaf["status"],
            "full_spatial_status"=>get(leaf,"minimum_candidates_exhausted",false) ? "covered" : "unresolved",
            "leaf"=>leaf)
        get(leaf,"minimum_candidates_exhausted",false) || push!(pending,Dict("case"=>leaf["graph6"],
            "status"=>leaf["status"],"reason"=>"Leaf exclusion lacks a checked structural witness"))
    end
    return Dict("mode"=>options.mode,"sphere_count"=>5,"selection"=>options.selection,
        "selected_mode_status"=>isempty(pending) ? "covered" : "unresolved",
        "full_selected_graphs_in_3d"=>isempty(pending) && (options.mode=="both" || isempty(census.indices)),
        "scope"=>"Selected connected five-sphere graphs; leaf exclusion and requested dimension branches",
        "expected_cases"=>length(jobs)+length(census.leaves),
        "covered_cases"=>length(jobs)+length(census.leaves)-length(pending),
        "graphs"=>graphs,"pending_cases"=>pending,"leaf_graphs"=>census.leaves,
        "second_order"=>"attempted_per_candidate","special_family_analysis"=>"not_performed",
        "moment_comparison"=>"not_performed",
        "planar_scope"=>"Minimum candidates; nonnegative-multiplier feasibility during search",
        "spatial_scope"=>"Algebraic critical configurations followed by physical first order")
end

# Save a unified report and retain interrupted, unsupported and special cases as unresolved.
function write_ssmp_report(options)
    check_ssmp_identity(options)
    census,jobs=ssmp_plan(options)
    records=Dict{String,Any}()
    for job in jobs
        path=joinpath(options.output,job["name"],"result.toml")
        isfile(path) || continue
        record=read_record(path)
        if get(record,"status","")=="running"
            record["status"]="unresolved"
            record["reason"]="Worker ended before completing this case"
            for file in readdir(options.output)
                startswith(file,"active-$(job["engine"])-") && endswith(file,".toml") || continue
                active=read_record(joinpath(options.output,file))
                get(active,"case","")==job["name"] || continue
                interruption=joinpath(options.output,replace(file,"active-"=>"interruption-",".toml"=>".txt"))
                isfile(interruption) && (record["reason"]=strip(read_text(interruption)))
            end
            save_record(path,record)
        end
        records[job["name"]]=record
    end
    summary=ssmp_summary(options,census,jobs,records)
    summary["worker_interruptions"]=[Dict("worker"=>file,"reason"=>strip(read_text(joinpath(options.output,file))))
        for file in readdir(options.output) if startswith(file,"interruption-") && endswith(file,".txt")]
    minimum=minimum_verdicts(options,census,jobs,records,summary)
    summary["minimum_result_status"]=minimum["global_result_status"]
    summary["special_family_analysis"]="graph-level exclusion by prop:family; general algebraic cases retained"
    summary["moment_comparison"]="exact/outward candidate verdicts in minimum-verdicts.toml"
    save_record(joinpath(options.output,"summary.toml"),summary)
    save_record(joinpath(options.output,"minimum-verdicts.toml"),minimum)
    save_record(joinpath(options.output,"census-verdict.toml"),minimum["census_check"])
    save_record(joinpath(options.output,"target-verdict.toml"),minimum["target_rigidity_witness"])
    graph_lines=["graph6\troute\tminimum_status\tgeneral_solver_status\tcitation"]
    for index in census.selected
        record=minimum["graph_verdicts"][census.codes[index]]
        push!(graph_lines,join((record["graph6"],record["route"],record["minimum_status"],
            get(record,"general_solver_status","not_applicable"),get(record,"citation","")),'\t'))
    end
    save_text(joinpath(options.output,"graph-verdicts.tsv"),join(graph_lines,'\n')*"\n")
    case_lines=["graph6\tcase\tengine\tsolver_status\tminimum_status\tcitation"]
    for record in minimum["case_verdicts"]
        push!(case_lines,join((record["graph6"],record["case"],record["engine"],
            record["solver_status"],record["minimum_status"],get(record,"citation","")),'\t'))
    end
    save_text(joinpath(options.output,"case-verdicts.tsv"),join(case_lines,'\n')*"\n")
    candidate_lines=["graph6\tengine\tsource_case\tsource_candidate\tsearch_status\tsecond_order_status\tminimum_verdict\tmoment_relation\tcomparison_basis\tcitation"]
    for record in minimum["candidate_verdicts"]
        comparison=get(record,"moment_comparison",Dict())
        push!(candidate_lines,join((record["graph6"],record["engine"],record["source_case"],
            string(record["source_candidate"]),record["search_status"],
            get(record["second_order"],"status","not_performed"),record["verdict"],
            get(comparison,"relation","not_needed"),get(comparison,"comparison_basis",""),
            get(record,"citation","")),'\t'))
    end
    save_text(joinpath(options.output,"candidate-verdicts.tsv"),join(candidate_lines,'\n')*"\n")
    lines=["# SSMP five-sphere verification report","",
        "Requested branches: $(options.mode). General critical-system coverage: $(summary["covered_cases"])/$(summary["expected_cases"]); status: $(summary["selected_mode_status"]).",
        "Five-sphere minimum result: $(minimum["global_result_status"]). General critical-system coverage and the minimum conclusion are recorded separately.",
        "Leaf exclusions use the spatial five-sphere argument. The analytic family exclusion and exact/outward moment comparisons are recorded separately from general solver coverage.","",
        "Planar candidates are interval objects; duplicate angular boxes are retained. Spatial objects use exact algebraic distance keys.","",
        "| graph6 | Leaf exclusion | Planar | Spatial | Retained candidates | First-order pending |",
        "| --- | --- | --- | --- | ---: | ---: |"]
    for index in census.selected
        graph=summary["graphs"][census.codes[index]]
        if haskey(graph,"leaf")
            push!(lines,"| ``$(census.codes[index])`` | $(graph["leaf"]["status"]) | — | — | 0 | 0 |")
            continue
        end
        planar,spatial=graph["branches"]["planar"],graph["branches"]["spatial"]
        label(branch)=branch["status"]*" "*string(branch["covered_cases"])*"/"*string(branch["expected_cases"])
        push!(lines,"| ``$(graph["graph6"])`` | — | $(label(planar)) | $(label(spatial)) | $(get(planar,"retained_candidates",0)+get(spatial,"retained_candidates",0)) | $(graph["first_order_pending"]) |")
    end
    push!(lines,"","## Pending cases")
    for record in summary["pending_cases"]
        family_case=any(c->c["case"]==record["case"] &&
            c["minimum_status"]=="excluded_by_family_proposition",minimum["case_verdicts"])
        reason=family_case ?
            "positive algebraic dimension; complex-system decomposition unresolved; minimum excluded by prop:family" :
            record["reason"]
        push!(lines,"- $(record["case"]): $(record["status"]); $reason")
    end
    push!(lines,"","## Minimum-candidate verdicts","",
        "Connected minimum-candidate comparison: $(minimum["connected_minimum_status"]). Global result: $(minimum["global_result_status"]). Equality: $(minimum["equality_status"]).",
        "Candidate decisions test second order before moment comparison. Any moment comparison uses exact linear algebraic roots or outward rational interval endpoints.")
    if haskey(minimum["graph_verdicts"],"D`{")
        push!(lines,"For graph6 ``D`{``, Proposition `prop:family` in `proof/five-sphere-results.tex` excludes every admissible critical realization by a feasible second variation of `-12/5`; positive-dimensional general-solver cases remain recorded separately.")
    end
    push!(lines,"","| graph6 | Minimum route | Minimum verdict | General solver | Citation |",
        "| --- | --- | --- | --- | --- |")
    for index in census.selected
        record=minimum["graph_verdicts"][census.codes[index]]
        push!(lines,"| ``$(record["graph6"])`` | $(record["route"]) | $(record["minimum_status"]) | $(get(record,"general_solver_status","—")) | $(get(record,"citation","—")) |")
    end
    push!(lines,"","## Isolated-root decisions","",
        "| graph6 | Search | Second order | Minimum verdict | Moment relation |",
        "| --- | --- | --- | --- | --- |")
    for record in minimum["candidate_verdicts"]
        comparison=get(record,"moment_comparison",Dict())
        push!(lines,"| ``$(record["graph6"])`` | $(record["search_status"]) | $(get(record["second_order"],"status","not_performed")) | $(record["verdict"]) | $(get(comparison,"relation","not_needed")) |")
    end
    push!(lines,"","The equality record checks the nine-contact pattern, rank three, the exact moment and all nine positive algebraic multipliers; rigidity and disconnected equality follow from `prop:target` and `thm:five-sphere-global` in the same manuscript.",
        "Per-case and per-candidate decisions: `case-verdicts.tsv`, `candidate-verdicts.tsv`, and `minimum-verdicts.toml`.")
    save_text(joinpath(options.output,"summary.md"),join(lines,'\n')*"\n")
    digests=Dict{String,String}()
    for (directory,_,names) in walkdir(options.output),name in names
        startswith(basename(directory),"stage-") && continue
        name in ("run.lock","stop.request","evidence-manifest.toml") && continue
        startswith(name,"active-") && continue
        path=joinpath(directory,name)
        relative=replace(relpath(path,options.output),'\\'=>'/')
        digests[relative]=bytes2hex(sha256(read(path)))
    end
    save_record(joinpath(options.output,"evidence-manifest.toml"),Dict(
        "source_identity_file"=>"run.toml","file_sha256"=>digests,
        "purpose"=>"Bind candidate, case, graph and comparison outputs to one run"))
    return summary
end
