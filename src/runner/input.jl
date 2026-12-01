using SHA, TOML
const WORKSPACE=normpath(joinpath(@__DIR__,"../.."))
include("../spatial/shared/records.jl")
using .RecordIO
module GraphInput
include("../model/contact_graph.jl")
include("../methods/graphs/graph_encoding.jl")
end
module SpatialPlanning
include("../spatial/minors/cases.jl")
end
include("../shared/five_sphere_leaf_exhaustion.jl")

# Parse the selected dimension branches and operational settings.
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

# Load the maintained census; graph6 codes are the public graph identifiers.
function ssmp_census(selection)
    codes=filter(!isempty,strip.(readlines(joinpath(WORKSPACE,"data/census/5spheres.g6"))))
    graphs=GraphInput.decode_graph6.(codes)
    GraphInput.validate_census(graphs,5;expected=20)
    leafless=findall(g -> all(v -> GraphInput.degree(g,v)>=2,1:5),graphs)
    selected_codes=selection=="all" ? codes : split(selection,',')
    !isempty(selected_codes) && length(unique(selected_codes))==length(selected_codes) &&
        all(code -> code in codes,selected_codes) || error("Select unique graph6 codes from the five-sphere census")
    selected=findall(code -> code in selected_codes,codes)
    indices=intersect(selected,leafless)
    leaf_indices=setdiff(selected,leafless)
    leaves=[FiveSphereLeafExhaustion.leaf_result(graphs[i],codes[i],GraphInput.degree,
        GraphInput.contact_adjacency(graphs[i]),GraphInput.is_connected) for i in leaf_indices]
    return (;codes,graphs,indices,selected,leaf_indices,leaves)
end

# Find a uniform planar obstruction from two vertices with at least three common neighbors.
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

# Plan angular graph searches and every rank-three algebraic witness without planar algebra cases.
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
        spatial=filter(job -> job.rank==3,SpatialPlanning.case_plan(census.indices,census.codes,census.graphs))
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

# Hash local orchestration, both mathematical engines, pinned environments and the only census input.
function ssmp_identity()
    paths=String[]
    for (folder,_,names) in walkdir(joinpath(WORKSPACE,"src")),name in names
        endswith(name,".jl") || endswith(name,".ps1") || continue
        push!(paths,joinpath(folder,name))
    end
    append!(paths,[joinpath(WORKSPACE,path) for path in ("data/census/5spheres.g6",
        "Project.toml","Manifest.toml","scripts/run_analysis.jl",
        "env/spatial/Project.toml","env/spatial/Manifest.toml",
        "env/planar/Project.toml","env/planar/Manifest.toml",
        "proof/five-sphere-results.tex")])
    return Dict(relpath(path,WORKSPACE)=>bytes2hex(sha256(read(path))) for path in sort(unique(paths)))
end

# Reject source or selection changes before reusing execution results.
function check_ssmp_identity(options)
    record=read_record(joinpath(options.output,"run.toml"))
    record["identity"]==ssmp_identity() || error("Sources changed; use a new output directory")
    record["mode"]==options.mode && record["selection"]==options.selection || error("Selection changed; use a new output directory")
    return record
end

# Assign independent jobs to at most two workers, keeping each worker in one library environment.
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
