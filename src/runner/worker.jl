include("input.jl")
include("report.jl")
include("../spatial/shared/process_limits.jl")
using LinearAlgebra
const OPTIONS=ssmp_options(ARGS)

# Apply one-thread, below-normal-priority and hard private-memory limits to this worker.
function worker_resources()
    BLAS.set_num_threads(1)
    Sys.iswindows() || return nothing
    process=ccall((:GetCurrentProcess,"kernel32"),Ptr{Cvoid},())
    ccall((:SetPriorityClass,"kernel32"),Int32,(Ptr{Cvoid},UInt32),process,UInt32(0x4000))!=0 || error("Cannot set priority")
    memory=parse(Int,get(ENV,"SSMP_MEMORY_MIB","2048"))
    memory>=512 || error("Invalid memory budget")
    handle=memory_job(memory)
    attach_memory_job(handle,getpid())
    return handle
end

const MEMORY_JOB=worker_resources()
mkpath(OPTIONS.output)
check_ssmp_identity(OPTIONS)
const ACTIVE_PATH=joinpath(OPTIONS.output,"active-$(OPTIONS.engine)-$(OPTIONS.slot).toml")
save_record(ACTIVE_PATH,Dict("phase"=>"loading_dependencies","started"=>time()))
ENV["SSMP_STAGE_DIRECTORY"]=joinpath(OPTIONS.output,"stage-$(OPTIONS.engine)-$(OPTIONS.slot)")
mkpath(ENV["SSMP_STAGE_DIRECTORY"])
println("Worker $(OPTIONS.slot): engine=$(OPTIONS.engine); one compute thread")
flush(stdout)
if OPTIONS.engine=="planar"
    save_text(joinpath(ENV["SSMP_STAGE_DIRECTORY"],"stage.txt"),"loading_ArbNumerics")
    include("../planar/engine.jl")
    include("../planar/second_order.jl")
    include("../planar/planar.jl")
else
    include("../spatial/minors/spatial_search.jl")
end

# Adapt a saved spatial queue entry to the unchanged algebraic worker interface.
function spatial_job(job)
    return (;index=job["graph_index"],code=job["graph6"],rank=3,pivot=Int.(job["pivot"]),
        kind=job["kind"],columns=Int.(job["columns"]),rank_witness=Int.(job["rank_witness"]),
        group=job["group"],name=job["name"])
end

# Process a homogeneous queue and preserve unfinished or special cases in its output.
function ssmp_worker(options)
    queue=read_record(joinpath(options.output,"queue-$(options.engine)-$(options.slot).toml"))
    for job in queue["jobs"]
        isfile(joinpath(options.output,"stop.request")) && break
        directory=joinpath(options.output,job["name"])
        path=joinpath(directory,"result.toml")
        prior=isfile(path) ? read_record(path) : Dict()
        if options.resume && get(prior,"status","") in ("covered","special_treatment_required")
            println("$(job["name"]): reusing compatible own-run result ($(prior["status"]))")
            continue
        end
        started=time()
        save_record(ACTIVE_PATH,Dict("phase"=>"running","case"=>job["name"],"started"=>started))
        save_record(path,Dict("status"=>"running","started"=>started,"graph6"=>job["graph6"],"solutions"=>Dict{String,Any}[]))
        println("$(job["name"]): starting")
        flush(stdout)
        try
            result=options.engine=="planar" ? planar_case(job,directory,options) :
                SpatialSearch.case_worker(spatial_job(job),directory)
            result["started"]=started
            result["engine"]=options.engine
            result["graph_index"]=job["graph_index"]
            save_record(path,result)
            println("$(job["name"]): $(result["status"])")
        catch value
            record=isfile(path) ? read_record(path) : Dict{String,Any}()
            record["status"]=value isa InterruptException || value isa OutOfMemoryError ? "unresolved" : "error"
            record["reason"]=value isa InterruptException ? "requested_stop" : sprint(showerror,value,catch_backtrace())
            record["elapsed_seconds"]=time()-started
            save_record(path,record)
            println("$(job["name"]): $(record["status"]); $(record["reason"])")
            value isa InterruptException && rethrow()
        end
        flush(stdout)
    end
    check_ssmp_identity(options)
    save_record(ACTIVE_PATH,Dict("phase"=>"finished","started"=>time()))
end

if OPTIONS.action=="checks"
    include("checks.jl")
    engine_checks(OPTIONS)
else
    ssmp_worker(OPTIONS)
end
