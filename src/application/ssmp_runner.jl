"""Run the five-sphere SSMP search and save its evidence in the ignored output directory."""
function run_ssmp(;n::Int=5,mode::Symbol=:both,graphs::AbstractString="all",
                   action::Symbol=:run,workers::Int=2,precision::Int=512,
                   max_boxes::Int=3_000_000,output::Union{Nothing,AbstractString}=nothing)
    n==5 || throw(ArgumentError("SSMP accepts five spheres only"))
    mode in (:planar,:spatial,:both) || throw(ArgumentError("invalid mode"))
    action in (:run,:checks,:plan,:report) || throw(ArgumentError("invalid action"))
    Sys.iswindows() || throw(ArgumentError("the supervised launcher currently requires Windows"))
    shell=Sys.which("powershell.exe")
    shell===nothing && throw(ArgumentError("PowerShell is required for the supervised launcher"))
    workspace=normpath(joinpath(@__DIR__,"../.."))
    script=joinpath(workspace,"src","runner","run.ps1")
    isfile(script) || throw(ArgumentError("SSMP launcher is missing"))
    destination=output===nothing ? joinpath(workspace,"output",
        "ssmp-n5-"*Dates.format(Dates.now(),"yyyymmdd-HHMMSS")*"-"*string(time_ns())) :
        abspath(String(output))
    relative_output=relpath(destination,workspace)
    startswith(lowercase(relative_output),"output"*string(Base.Filesystem.path_separator)) ||
        throw(ArgumentError("output must be under the workspace output directory"))
    arguments=String[shell,"-NoProfile","-ExecutionPolicy","Bypass","-File",script,
        "-Mode",string(mode),"-Action",string(action),"-Graphs",String(graphs),
        "-Workers",string(workers),"-Precision",string(precision),
        "-MaxBoxes",string(max_boxes),"-OutputDirectory",relative_output,
        "-JuliaPath",Base.julia_cmd().exec[1],"-AllowConcurrentRuns"]
    action==:report || push!(arguments,"-Fresh")
    run(Cmd(arguments))
    return destination
end
