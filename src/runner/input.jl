using SHA
const WORKSPACE=normpath(joinpath(@__DIR__,"../.."))
include("../shared/records.jl")
using .RecordIO
include("../shared/rationals.jl")
module GraphInput
include("../model/contact_graph.jl")
include("../methods/graphs/graph_encoding.jl")
end
module SpatialPlanning
include("../spatial/minors/cases.jl")
end
include("../shared/five_sphere_leaf_exhaustion.jl")

function ssmp_options(arguments)
    values=Dict("mode"=>"both","graphs"=>"all","workers"=>"2","output"=>"output/ssmp-n5-both",
        "precision"=>"512","max-boxes"=>"3000000","resume"=>"true","slot"=>"1",
        "engine"=>"planar","action"=>"run")
    for argument in arguments
        startswith(argument,"--") && occursin('=',argument) || error("Use --name=value")
        name,value=split(argument[3:end],'=';limit=2)
        haskey(values,name) || error("Unknown option $name")
        values[name]=value
    end
    values["mode"] in ("planar","spatial","both") || error("Use mode planar, spatial or both")
    values["engine"] in ("planar","spatial") || error("Invalid engine")
    values["action"] in ("run","checks","plan","report") || error("Invalid action")
    values["resume"] in ("true","false") || error("Invalid resume flag")
    workers,slot=parse(Int,values["workers"]),parse(Int,values["slot"])
    workers in (1,2) && slot in (1,2) || error("Use one or two workers")
    precision,boxes=parse(Int,values["precision"]),parse(Int,values["max-boxes"])
    128<=precision<=2048 && boxes>0 || error("Invalid mathematical settings")
    output=abspath(joinpath(WORKSPACE,values["output"]))
    root=abspath(joinpath(WORKSPACE,"output"))*string(Base.Filesystem.path_separator)
    startswith(lowercase(output),lowercase(root)) || error("Output must be under workspace/output")
    return (;mode=values["mode"],selection=values["graphs"],workers,slot,output,precision,boxes,
        resume=values["resume"]=="true",engine=values["engine"],action=values["action"])
end

const FAMILY_PROPOSITION="prop:family"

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

function ssmp_census(selection)
    codes=filter(!isempty,strip.(readlines(joinpath(WORKSPACE,"data/census/5spheres.g6"))))
    graphs=GraphInput.decode_graph6.(codes)
    GraphInput.validate_census(graphs,5;expected=20)
    leafless=findall(g -> all(v -> GraphInput.degree(g,v)>=2,1:5),graphs)
    selected_codes=selection=="all" ? codes : split(selection,',')
    !isempty(selected_codes) && length(unique(selected_codes))==length(selected_codes) &&
        all(code -> code in codes,selected_codes) || error("Select unique graph6 codes from the five-sphere census")
    selected=findall(code -> code in selected_codes,codes)
    leaf_indices=setdiff(selected,leafless)
    leaves=[FiveSphereLeafExhaustion.leaf_result(graphs[i],codes[i],GraphInput.degree,
        GraphInput.contact_adjacency(graphs[i]),GraphInput.is_connected) for i in leaf_indices]
    indices=Int[]
    family_exclusions=Dict{String,Any}[]
    for i in intersect(selected,leafless)
        witness=family_graph_witness(graphs[i])
        if isnothing(witness)
            push!(indices,i)
        else
            push!(family_exclusions,Dict("graph6"=>codes[i],"route"=>"analytic_critical_family",
                "minimum_status"=>"excluded_from_local_minima","citation"=>FAMILY_PROPOSITION,
                "structural_witness"=>witness,"family_moment"=>rational_record(8//1),
                "feasible_second_variation"=>rational_record(-12//5),"general_solver_status"=>"not_required"))
        end
    end
    return (;codes,graphs,indices,selected,leaf_indices,leaves,family_exclusions)
end

function planar_obstruction(graph)
    adjacency=GraphInput.contact_adjacency(graph)
    for j in 2:graph.n,i in 1:j-1
        common=findall(adjacency[:,i].&adjacency[:,j])
        if length(common)>=3
            return Dict("centers"=>[i,j],"common_neighbors"=>common,
                "reason"=>"Two distinct planar centers have at most two common distance-two centers")
        end
    end
    return nothing
end

function ssmp_plan(options)
    census=ssmp_census(options.selection)
    jobs=Dict{String,Any}[]
    if options.mode in ("planar","both")
        for index in census.indices
            push!(jobs,Dict("name"=>"planar-g6-$(bytes2hex(codeunits(census.codes[index])))","engine"=>"planar",
                "graph_index"=>index,"graph6"=>census.codes[index],"rank"=>2))
        end
    end
    if options.mode in ("spatial","both")
        spatial=SpatialPlanning.case_plan(census.indices,census.codes,census.graphs)
        for job in SpatialPlanning.schedule_cases(spatial,census.graphs)
            record=Dict{String,Any}(string(k)=>v for (k,v) in pairs(job))
            record["group"]=job.group
            record["name"]=job.name
            record["engine"]="spatial"
            record["graph_index"]=job.index
            record["graph6"]=job.code
            push!(jobs,record)
        end
    end
    return census,jobs
end

function ssmp_identity()
    paths=String[]
    for (folder,_,names) in walkdir(joinpath(WORKSPACE,"src")),name in names
        endswith(name,".jl") || endswith(name,".ps1") || continue
        push!(paths,joinpath(folder,name))
    end
    append!(paths,[joinpath(WORKSPACE,path) for path in ("data/census/5spheres.g6",
        "Project.toml","Manifest.toml","scripts/run_analysis.jl",
        "data/exact/triangular-bipyramid.json")])
    return Dict(replace(relpath(path,WORKSPACE),'\\'=>'/')=>bytes2hex(sha256(read(path))) for path in sort(unique(paths)))
end

function check_ssmp_identity(options)
    record=read_record(joinpath(options.output,"run.json"))
    record["identity"]==ssmp_identity() || error("Sources changed; use a new output directory")
    record["mode"]==options.mode && record["selection"]==options.selection || error("Selection changed; use a new output directory")
    if options.action != "report"
        record["precision"] == options.precision && record["max_boxes"] == options.boxes ||
            error("Precision or subdivision limit changed")
    end
    return record
end

function ssmp_queues(jobs,workers,mode)
    queues=Dict{String,Any}[]
    if mode=="both" && workers==2
        for (slot,engine) in enumerate(("planar","spatial"))
            push!(queues,Dict("slot"=>slot,"engine"=>engine,"jobs"=>filter(j -> j["engine"]==engine,jobs)))
        end
    else
        engines=mode=="both" ? ("planar","spatial") : (mode,)
        for engine in engines
            selected=filter(j -> j["engine"]==engine,jobs)
            for slot in 1:workers
                push!(queues,Dict("slot"=>slot,"engine"=>engine,"jobs"=>selected[slot:workers:end]))
            end
        end
    end
    return queues
end
