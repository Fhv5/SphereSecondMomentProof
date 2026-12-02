const TARGET_REFERENCE = read_record(joinpath(WORKSPACE,"data","exact","triangular-bipyramid.json"))
const TARGET_GRAPH = GraphInput.decode_graph6(TARGET_REFERENCE["graph6"])
TARGET_GRAPH.n == TARGET_REFERENCE["sphere_count"] == 5 && length(TARGET_GRAPH.edges) == 9 ||
    error("Expected the five-vertex triangular bipyramid contact graph")
const FIVE_SPHERE_TARGET = read_rational(TARGET_REFERENCE["moment"])
const FAMILY_PROPOSITION="prop:family"

function five_sphere_census_exhaustion(census)
    edges=[(i,j) for j in 2:5 for i in 1:j-1]
    classes=Dict{String,Any}()
    for mask in 0:(2^length(edges)-1)
        chosen=[edges[k] for k in eachindex(edges) if (mask & (1 << (k-1)))!=0]
        graph=GraphInput.graph_from_edges(5,chosen)
        GraphInput.is_connected(graph) || continue
        classes[GraphInput.canonical_graph_key(graph)]=graph
    end
    listed=Set(GraphInput.canonical_graph_key(g) for g in census.graphs)
    complete=GraphInput.canonical_graph_key(GraphInput.graph_from_edges(5,edges))
    omitted=setdiff(Set(keys(classes)),listed)
    seed=[census.codes[i] for i in eachindex(census.codes) if length(census.graphs[i].edges)==9]
    checked=length(classes)==21 && length(listed)==20 && omitted==Set([complete]) && length(seed)==1
    return Dict("checked"=>checked,"connected_abstract_classes"=>length(classes),
        "listed_contact_classes"=>length(listed),"omitted_classes"=>length(omitted),
        "omitted_is_complete_graph"=>omitted==Set([complete]),
        "nine_contact_seed_graph6"=>length(seed)==1 ? only(seed) : "unresolved",
        "geometric_argument"=>"K5 Gram-rank obstruction and full-rank triangular-bipyramid contact-distance submersion",
        "citation"=>"prop:census")
end

function family_graph_witness(graph)
    graph.n==5 || return nothing
    A=GraphInput.contact_adjacency(graph)
    for center in 1:5
        outer=[v for v in 1:5 if v!=center]
        all(A[center,v] for v in outer) || continue
        pairs=[[u,v] for (i,u) in enumerate(outer) for v in outer[i+1:end] if A[u,v]]
        length(pairs)==2 && length(unique(v for pair in pairs for v in pair))==4 || continue
        return Dict("central_vertex"=>center,"outer_contact_pairs"=>pairs,
            "checked_pattern"=>"universal vertex and two disjoint outer contacts")
    end
    return nothing
end

function exact_linear_root(record)
    record isa AbstractDict || return nothing
    get(record,"real_root_index",0)==1 || return nothing
    polynomial=get(record,"minimal_polynomial","")
    matchdata=match(r"^([+-]?[0-9]+)\*t(?: ([+-]) ([0-9]+))?$",polynomial)
    matchdata===nothing && return nothing
    a=parse(BigInt,matchdata.captures[1]); a==0 && return nothing
    sign=matchdata.captures[2]
    constant=sign===nothing ? BigInt(0) :
        (sign=="+" ? BigInt(1) : BigInt(-1))*parse(BigInt,matchdata.captures[3])
    return -constant//a
end

function moment_verdict(record,target=FIVE_SPHERE_TARGET)
    exact=exact_linear_root(record)
    if exact!==nothing
        relation=exact>target ? "strictly_above" : exact==target ? "equal" : "below"
        return Dict("relation"=>relation,"comparison_basis"=>"exact_linear_algebraic_root",
            "value"=>rational_record(exact))
    end
    if record isa AbstractDict && haskey(record,"lower") && haskey(record,"upper")
        endpoints=try
            lo=read_rational(record["lower"])
            hi=read_rational(record["upper"])
            lo<=hi ? (lo,hi) : nothing
        catch
            nothing
        end
        endpoints===nothing && return Dict("relation"=>"inconclusive","comparison_basis"=>"invalid_interval_record")
        lo,hi=endpoints
        relation=lo>target ? "strictly_above" : hi<target ? "below" : "inconclusive"
        return Dict("relation"=>relation,"comparison_basis"=>"outward_rational_endpoints",
            "lower"=>rational_record(lo),"upper"=>rational_record(hi))
    end
    return Dict("relation"=>"inconclusive","comparison_basis"=>"unsupported_moment_representation")
end

function candidate_minimum_verdict(graph6,engine,candidate,family)
    record=Dict{String,Any}("graph6"=>graph6,"engine"=>engine,
        "source_case"=>candidate["source_case"],"source_candidate"=>candidate["source_candidate"],
        "search_status"=>candidate["status"],
        "second_order"=>get(candidate,"second_order",Dict("status"=>"not_performed")))
    if family!==nothing
        record["verdict"]="excluded_by_family_proposition"
        record["reason"]="negative feasible second variation -12/5"
        record["citation"]=FAMILY_PROPOSITION
        return record
    end
    if candidate["status"]=="first_order_discarded"
        record["verdict"]="excluded_by_first_order"
        record["reason"]="checked negative physical multiplier"
        return record
    end
    if candidate["status"]!="candidate"
        record["verdict"]="unresolved"
        record["reason"]="first-order conditions remain unverified"
        return record
    end
    second_order=record["second_order"]
    second_status=get(second_order,"status","not_performed")
    if second_status=="negative_direction"
        record["verdict"]="excluded_by_second_order"
        record["reason"]="negative intrinsic second variation from exact or outward interval bounds"
        return record
    end
    if !(second_status in ("rolling_rigid","positive_definite","nonnegative",
        "inconclusive","unresolved_contact_rank","unresolved_rigid_rank"))
        record["verdict"]="unresolved"
        record["reason"]="second-order analysis has no recognized decision"
        return record
    end
    comparison=moment_verdict(candidate["M"])
    record["moment_comparison"]=comparison
    relation=comparison["relation"]
    record["verdict"]=relation=="strictly_above" ? "excluded_by_moment" :
        relation=="equal" && second_status in ("rolling_rigid","positive_definite","nonnegative") ?
        "attains_target" : "unresolved"
    record["reason"]=relation=="below" ? "candidate moment below proposed target" :
        relation=="inconclusive" ? "moment comparison inconclusive" :
        relation=="equal" ? "exact moment equals target" : "moment above target by exact or outward interval comparison"
    return record
end

function target_rigidity_witness(census,summary,equality)
    length(equality)==1 || return Dict("status"=>"unresolved","reason"=>"equality candidate is not unique")
    verdict=only(equality)
    index=findfirst(==(verdict["graph6"]),census.codes)
    index===nothing && return Dict("status"=>"unresolved","reason"=>"equality graph is absent")
    graph=census.graphs[index]
    nine_contacts=GraphInput.isomorphic(graph,TARGET_GRAPH)
    source=[c for c in summary["graphs"][verdict["graph6"]]["branches"][verdict["engine"]]["candidates"]
        if c["source_case"]==verdict["source_case"] && c["source_candidate"]==verdict["source_candidate"]]
    length(source)==1 || return Dict("status"=>"unresolved","reason"=>"equality source is ambiguous")
    candidate=only(source)
    multipliers=get(candidate,"lambdas",[])
    values=map(exact_linear_root,multipliers)
    positive=length(values)==9 && all(v->v!==nothing && v>0,values)
    exact_moment=exact_linear_root(candidate["M"])==FIVE_SPHERE_TARGET
    rank_three=get(candidate,"rank",0)==3
    unique_geometry=haskey(candidate,"configuration_key") && !isempty(candidate["configuration_key"])
    second_order=get(get(candidate,"second_order",Dict()),"status","not_performed")=="rolling_rigid"
    checked=nine_contacts && positive && exact_moment && rank_three && unique_geometry &&
        second_order && candidate["status"]=="candidate"
    return Dict("status"=>checked ? "verified" : "unresolved",
        "graph6"=>verdict["graph6"],"nine_contacts"=>nine_contacts,
        "exact_positive_multipliers"=>positive,"multipliers"=>[v===nothing ? "unresolved" : string(v) for v in values],
        "exact_target_moment"=>exact_moment,"rank_three"=>rank_three,
        "second_order_rolling_rigid"=>second_order,
        "exact_configuration_key"=>unique_geometry,
        "rigidity_reason"=>"K5 minus one edge: equatorial triangle and two noncoplanar three-contact attachments",
        "citation"=>"prop:target")
end

function minimum_verdicts(options,census,jobs,records,summary)
    census_check=five_sphere_census_exhaustion(census)
    graph_records=Dict{String,Any}()
    candidate_records=Dict{String,Any}[]
    case_records=Dict{String,Any}[]
    for job in jobs
        source=get(records,job["name"],Dict())
        family=family_graph_witness(census.graphs[job["graph_index"]])
        minimum_status=family===nothing ?
            (get(source,"status","")=="covered" ? "solver_covered" : "unresolved") :
            "excluded_by_family_proposition"
        case_record=Dict{String,Any}("graph6"=>job["graph6"],"case"=>job["name"],
            "engine"=>job["engine"],"solver_status"=>get(source,"status","not_attempted"),
            "minimum_status"=>minimum_status)
        family!==nothing && (case_record["citation"]=FAMILY_PROPOSITION)
        push!(case_records,case_record)
    end
    for index in census.selected
        graph6=census.codes[index]
        graph=summary["graphs"][graph6]
        if haskey(graph,"leaf")
            covered=get(graph["leaf"],"minimum_candidates_exhausted",false)
            graph_records[graph6]=Dict("graph6"=>graph6,"route"=>"spatial_leaf_proposition",
                "minimum_status"=>covered ? "excluded_from_local_minima" : "unresolved",
                "citation"=>"prop:leaves","structural_witness"=>graph["leaf"])
            continue
        end
        family=family_graph_witness(census.graphs[index])
        for engine in ("planar","spatial"),candidate in graph["branches"][engine]["candidates"]
            push!(candidate_records,candidate_minimum_verdict(graph6,engine,candidate,family))
        end
        if family!==nothing
            graph_records[graph6]=Dict("graph6"=>graph6,"route"=>"analytic_critical_family",
                "minimum_status"=>"excluded_from_local_minima",
                "citation"=>FAMILY_PROPOSITION,
                "reason"=>"complete admissible critical family; feasible second variation -12/5",
                "family_moment"=>rational_record(8//1),"structural_witness"=>family,
                "general_solver_status"=>graph["full_spatial_status"])
            continue
        end
        own=[c for c in candidate_records if c["graph6"]==graph6]
        covered=graph["full_spatial_status"]=="covered"
        unresolved=any(c->c["verdict"]=="unresolved",own)
        equality=count(c->c["verdict"]=="attains_target",own)
        minimum_status=!covered || unresolved ? "unresolved" :
            equality>0 ? "target_candidate" :
            any(c->c["verdict"]=="excluded_by_moment",own) ? "excluded_from_global_minimum" : "excluded_from_local_minima"
        graph_records[graph6]=Dict("graph6"=>graph6,"route"=>"planar_and_spatial_search",
            "minimum_status"=>minimum_status,"general_solver_status"=>graph["full_spatial_status"],
            "retained_target_candidates"=>equality,"candidate_verdicts"=>length(own))
    end
    all_selected=length(census.selected)==length(census.codes)
    both=options.mode=="both"
    all_decided=all(r->r["minimum_status"]!="unresolved",values(graph_records))
    equality=[c for c in candidate_records if c["verdict"]=="attains_target"]
    connected_status=census_check["checked"] && all_selected && both && all_decided && length(equality)==1 ?
        "candidate_comparison_closed" : "unresolved"
    target=target_rigidity_witness(census,summary,equality)
    global_status=connected_status=="candidate_comparison_closed" && target["status"]=="verified" ?
        "five_sphere_value_and_equality_closed" : "unresolved"
    local_closed = global_status=="five_sphere_value_and_equality_closed" &&
        all(c->c["verdict"]!="excluded_by_moment",candidate_records)
    return Dict("connected_local_classification"=>local_closed ? "unique_bipyramid" : "unresolved",
        "sphere_count"=>5,"target_moment"=>rational_record(FIVE_SPHERE_TARGET),
        "scope"=>"global-minimum candidate exclusions; general critical search tracked separately",
        "general_solver_status"=>summary["selected_mode_status"],
        "connected_minimum_status"=>connected_status,
        "global_result_status"=>global_status,
        "equality_status"=>global_status=="five_sphere_value_and_equality_closed" ?
            "unique_triangular_bipyramid_orbit" : "unresolved",
        "target_rigidity_witness"=>target,
        "classification_citation"=>"thm:five-sphere-global",
        "census_check"=>census_check,
        "family_proposition"=>Dict("label"=>FAMILY_PROPOSITION,
            "reason"=>"negative feasible second variation -12/5"),
        "graph_verdicts"=>graph_records,"case_verdicts"=>case_records,
        "candidate_verdicts"=>candidate_records)
end
