# Enumerate all column selections for the supported five-sphere distance systems.
function case_subsets(n,k)
    0<=k<=n<8*sizeof(UInt) || error("Unsupported subset size")
    return [[i for i in 1:n if !iszero(mask & (UInt(1)<<(i-1)))]
        for mask in UInt(0):((UInt(1)<<n)-UInt(1)) if count_ones(mask)==k]
end

# Process spatial cases first and smaller distance systems before larger systems.
function schedule_cases(jobs,graphs)
    return sort(jobs;by=job -> (job.rank==3 ? 0 : 1,10-length(graphs[job.index].edges),
        job.kind=="regular" ? 0 : 1,job.index,job.group,job.name))
end

# List every regular rank witness and every exceptional spatial Gram witness.
function case_plan(indices,codes,graphs)
    jobs=NamedTuple[]
    for rank in (3,2),kind in ("regular","exceptional"),index in indices
        graph=graphs[index]
        graph.n==5 || error("Only five-sphere cases are supported")
        k=10-length(graph.edges)
        p=rank==3 ? 1 : 3
        blocks=rank==3 ? [Int[]] : case_subsets(4,2)
        witnesses=kind=="regular" ? (k<p ? [Int[]] : case_subsets(k,p)) :
            (rank==3 ? case_subsets(4,3) : [Int[]])
        for pivot in blocks,witness in witnesses
            group="g6-$(bytes2hex(codeunits(codes[index])))-rank$(rank)-$(kind)"*(isempty(pivot) ? "" : "-pivot"*join(pivot,'-'))
            columns=kind=="regular" ? witness : Int[]
            rank_witness=kind=="exceptional" && rank==3 ? witness : Int[]
            suffix=kind=="regular" ? (isempty(columns) ? "empty" : "minor"*join(columns,'-')) :
                (isempty(rank_witness) ? "dependent" : "rankblock"*join(rank_witness,'-'))
            name=group*"-"*suffix
            push!(jobs,(;index,code=codes[index],rank,pivot,kind,columns,rank_witness,group,name))
        end
    end
    return jobs
end
