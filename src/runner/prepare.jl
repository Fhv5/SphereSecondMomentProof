include("input.jl")
include("report.jl")

# Bind a run to its inputs and write independent homogeneous worker queues.
function prepare_ssmp(options)
    census,jobs=ssmp_plan(options)
    mkpath(options.output)
    path=joinpath(options.output,"run.toml")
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
        file="queue-$(queue["engine"])-$(queue["slot"]).toml"
        save_record(joinpath(options.output,file),queue)
    end
    save_record(joinpath(options.output,"plan.toml"),Dict("jobs"=>jobs,"queues"=>queues,"leaf_graphs"=>census.leaves))
    println("Planned $(length(jobs)) dimension cases and $(length(census.leaves)) leaf exclusions for $(length(census.selected)) graph6 graphs; mode=$(options.mode)")
    return nothing
end

options=ssmp_options(ARGS)
if options.action=="report"
    result=write_ssmp_report(options)
    println("General critical-system coverage: $(result["selected_mode_status"]); covered $(result["covered_cases"])/$(result["expected_cases"])")
    println("Five-sphere minimum result: $(result["minimum_result_status"])")
    println("Report: $(joinpath(options.output,"summary.md"))")
    result["selected_mode_status"]=="covered" ||
        result["minimum_result_status"]=="five_sphere_value_and_equality_closed" || exit(2)
elseif options.action=="checks"
    include("checks.jl")
    planning_checks(options.output)
else
    prepare_ssmp(options)
end
