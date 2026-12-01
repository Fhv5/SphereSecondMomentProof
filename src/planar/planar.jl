using ArbNumerics, LinearAlgebra
const D=AngularSearch
const LS=D.CandidateSearch.LeaflessSearch
const LE=D.CandidateSearch.LeafExclusion
const IS=D.IntervalSafety

# Decide multiplier signs only when interval endpoints establish the result.
function planar_multiplier_status(multipliers)
    any(x -> upperbound(x)<0,multipliers) && return "first_order_discarded"
    all(x -> lowerbound(x)>=0,multipliers) && return "candidate"
    return "first_order_pending"
end

# Transfer an isolated angular root to centered three-coordinate boxes and full physical multipliers.
function planar_candidate(graph,tree,candidate,precision)
    T=ArbReal{precision}
    terms=LS.reduced_terms(T,graph,tree,T.(candidate.angle_box))
    matrix=LE.contact_matrix_interval(T,terms.raw,graph)
    solve_status,multipliers=D.FullEquilibrium.enclose_multipliers(T,matrix,vec(terms.centers))
    solve_status==:stationarity && error("Physical equilibrium is incompatible with the isolated root")
    solve_status==:rank && error("Full multiplier independence remains unresolved")
    residual=LE.plain_transpose(matrix)*multipliers-vec(terms.centers)
    any(IS.zero_excluded,residual) && error("Physical equilibrium does not match the isolated root")
    status=planar_multiplier_status(multipliers)
    second_order=status=="candidate" ? interval_second_order(graph,terms.centers,multipliers,T) :
        Dict("status"=>"not_applicable")
    return Dict("representation"=>"outward_interval","rank"=>2,"status"=>status,
        "first_order"=>status=="first_order_pending" ? "pending" : "decided",
        "second_order"=>second_order,
        "c"=>[[IS.interval_record(terms.centers[1,i]),IS.interval_record(terms.centers[2,i]),["0","1","0","1"]] for i in 1:graph.n],
        "lambdas"=>IS.interval_record.(multipliers),"M"=>IS.interval_record(terms.moment),
        "kind"=>string(candidate.kind),"angular_state"=>IS.interval_record.(candidate.root_state_box),
        "isolation_box"=>IS.interval_record.(candidate.isolation_box))
end

# Exhaust one planar graph domain using the internal angular engine.
function planar_case(job,directory,options)
    graph_input=GraphInput.decode_graph6(job["graph6"])
    obstruction=planar_obstruction(graph_input)
    if obstruction!==nothing
        return Dict("status"=>"covered","engine"=>"planar","graph6"=>job["graph6"],
            "solutions"=>Dict{String,Any}[],"elapsed_seconds"=>0.0,"planar_obstruction"=>obstruction)
    end
    graph=LE.graph_data(job["graph6"])
    tree=LS.rooted_tree(graph)
    started=time()
    last_progress=Ref(started)
    trace=(box,reason) -> begin
        isfile(joinpath(options.output,"stop.request")) && throw(InterruptException())
        if time()-last_progress[]>=10
            println("$(job["name"]): +$(round(time()-started;digits=1)) s; last=$reason; depth=$(box.depth)")
            flush(stdout)
            last_progress[]=time()
        end
    end
    result=D.MinimumCandidateSearch.search_candidate_graph(job["graph6"],
        LS.SearchOptions(precision=options.precision,max_boxes=options.boxes);trace)
    solutions=Dict{String,Any}[]
    transfer_errors=String[]
    for candidate in result.candidates
        try
            push!(solutions,planar_candidate(graph,tree,candidate,options.precision))
        catch value
            value isa InterruptException && rethrow()
            push!(transfer_errors,sprint(showerror,value))
        end
    end
    LS.write_search_reports([result],5,directory)
    pending=[Dict("lower"=>string.(box.lower),"upper"=>string.(box.upper),"depth"=>box.depth) for box in result.unresolved_boxes]
    covered=result.status==:complete && isempty(transfer_errors)
    return Dict("status"=>covered ? "covered" : "unresolved","engine"=>"planar",
        "graph6"=>job["graph6"],"elapsed_seconds"=>time()-started,
        "solutions"=>solutions,"angular_domain_status"=>string(result.status),
        "raw_candidate_boxes"=>length(result.candidates),"unresolved_boxes"=>pending,
        "transfer_errors"=>transfer_errors,"reason"=>covered ? "" : "Angular domain or candidate transfer remains unresolved",
        "statistics"=>Dict(string(k)=>getfield(result.stats,k) for k in fieldnames(typeof(result.stats))))
end
