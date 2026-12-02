include("input.jl")
include("report.jl")

function prepare_ssmp(options)
    census,jobs=ssmp_plan(options)
    mkpath(options.output)
    path=joinpath(options.output,"run.json")
    if isfile(path)
        options.resume || error("A fresh run requires a new output directory")
        check_ssmp_identity(options)
    end
    record=Dict("mode"=>options.mode,"selection"=>options.selection,"identity"=>ssmp_identity(),
        "indices"=>census.indices,"workers"=>options.workers,"precision"=>options.precision,
        "max_boxes"=>options.boxes,"expected_cases"=>length(jobs))
    save_record(path,record)
    queues=ssmp_queues(jobs,options.workers,options.mode)
    for queue in queues
        file="queue-$(queue["engine"])-$(queue["slot"]).json"
        save_record(joinpath(options.output,file),queue)
    end
    save_record(joinpath(options.output,"plan.json"),Dict("jobs"=>jobs,"queues"=>queues,
        "leaf_graphs"=>census.leaves,"family_exclusions"=>census.family_exclusions))
    return nothing
end

options=ssmp_options(ARGS)
if options.action=="report"
    result=write_ssmp_report(options)
    result["selected_mode_status"]=="covered" ||
        result["minimum_result_status"]=="five_sphere_value_and_equality_closed" || exit(2)
elseif options.action=="checks"
    include("checks.jl")
    planning_checks(options.output)
else
    prepare_ssmp(options)
end
