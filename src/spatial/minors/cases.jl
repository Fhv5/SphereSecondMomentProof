function case_subsets(n,k)
    0<=k<=n<8*sizeof(UInt) || error("Unsupported subset size")
    return [[i for i in 1:n if !iszero(mask & (UInt(1)<<(i-1)))]
        for mask in UInt(0):((UInt(1)<<n)-UInt(1)) if count_ones(mask)==k]
end

function schedule_cases(jobs,graphs)
    return sort(jobs;by=job -> (10-length(graphs[job.index].edges),
        job.kind=="regular" ? 0 : 1,job.index,job.group,job.name))
end

function case_plan(indices,codes,graphs)
    jobs=NamedTuple[]
    for kind in ("regular","exceptional"),index in indices
        graph=graphs[index]
        graph.n==5 || error("Only five-sphere cases are supported")
        k=10-length(graph.edges)
        rank=3
        pivot=Int[]
        witnesses=kind=="regular" ? case_subsets(k,1) : case_subsets(4,3)
        for witness in witnesses
            group="g6-$(bytes2hex(codeunits(codes[index])))-rank3-$(kind)"
            columns=kind=="regular" ? witness : Int[]
            rank_witness=kind=="exceptional" ? witness : Int[]
            suffix=kind=="regular" ? "minor"*join(columns,'-') : "rankblock"*join(rank_witness,'-')
            name=group*"-"*suffix
            push!(jobs,(;index,code=codes[index],rank,pivot,kind,columns,rank_witness,group,name))
        end
    end
    return jobs
end
