using SphereSecondMomentProof

function options(arguments)
    values=Dict("n"=>"5","mode"=>"both","action"=>"run","graphs"=>"all",
        "workers"=>"2","precision"=>"512","max-boxes"=>"3000000")
    for argument in arguments
        startswith(argument,"--") && occursin('=',argument) || error("Use --name=value")
        key,value=split(argument[3:end],'=';limit=2)
        haskey(values,key) || key=="output" || error("Unknown option: $key")
        values[key]=value
    end
    return values
end

function main(arguments)
    v=options(arguments)
    path=run_ssmp(n=parse(Int,v["n"]),mode=Symbol(v["mode"]),
        action=Symbol(v["action"]),graphs=v["graphs"],workers=parse(Int,v["workers"]),
        precision=parse(Int,v["precision"]),max_boxes=parse(Int,v["max-boxes"]),
        output=get(v,"output",nothing))
    println("SSMP output: $path")
end

abspath(PROGRAM_FILE)==abspath(@__FILE__) && main(ARGS)
