struct ProjectedSystem
    problem::DistanceProblem
    branch::Branch
    ring::QQMPolyRing
    variables::Vector{QQMPolyRingElem}
    equations::Vector{QQMPolyRingElem}
    constraints::Vector{QQMPolyRingElem}
    jacobian::Matrix{QQMPolyRingElem}
    distance_count::Int
    columns::Vector{Int}
    rank_witness::Vector{Int}
    nonzero_condition::QQMPolyRingElem
end

# Express membership of the moment gradient in the full-row-rank Jacobian's row space.
function moment_span_equations(jacobian,gradient)
    p,k=size(jacobian)
    p<=k || error("A regular constraint Jacobian cannot have more rows than columns")
    augmented=vcat(jacobian,reshape(fill(gradient,k),1,k))
    return [small_det(augmented[:,columns]) for columns in subsets(k,p+1)]
end

# Build one graph-derived system using only free squared distances and one inverse variable.
function projected_system(problem,job)
    branch=Branch(job.rank,copy(job.pivot),Symbol(job.kind))
    raw,_=rank_constraints(problem,branch)
    k,p=length(problem.free),length(raw)
    ring,variables=polynomial_ring(QQ,vcat(["x$i" for i in 1:k],["s"]))
    values=[ring(4) for _ in problem.pairs]
    for (i,position) in enumerate(problem.free)
        values[position]=variables[i]
    end
    specialize(f)=evaluate(f,values)
    h=specialize.(raw)
    jacobian=[specialize(derivative(raw[i],j)) for i in 1:p,j in problem.free]
    pivot_test=isempty(branch.pivot) ? one(ring) : specialize(small_det(problem.gram[branch.pivot,branch.pivot]))
    equations=copy(h)
    nonzero=one(ring)
    if branch.kind==:regular
        isempty(job.rank_witness) || error("Unexpected spatial witness in a regular case")
        if k<p
            isempty(job.columns) || error("Unexpected Jacobian columns in an empty case")
            equations=[one(ring)]
        else
            job.columns in subsets(k,p) || error("Incomplete or invalid regular rank witness")
            append!(equations,moment_span_equations(jacobian,ring(1//(2problem.graph.n))))
            nonzero=pivot_test*small_det(jacobian[:,job.columns])
            push!(equations,last(variables)*nonzero-1)
        end
    elseif branch.kind==:exceptional
        isempty(job.columns) || error("Unexpected Jacobian witness in an exceptional case")
        if p<=k
            append!(equations,[small_det(jacobian[:,columns]) for columns in subsets(k,p)])
        end
        if isempty(branch.pivot)
            job.rank_witness in subsets(size(problem.gram,1),branch.rank) || error("Invalid spatial rank witness")
            nonzero=specialize(small_det(problem.gram[job.rank_witness,job.rank_witness]))
        else
            isempty(job.rank_witness) || error("Unexpected extra planar rank witness")
            nonzero=pivot_test
        end
        push!(equations,last(variables)*nonzero-1)
    else
        error("Unsupported branch kind")
    end
    return ProjectedSystem(problem,branch,ring,variables,equations,h,jacobian,k,
        copy(job.columns),copy(job.rank_witness),nonzero)
end

# Record the equations and selected witness without adding multiplier unknowns.
function system_record(system::ProjectedSystem)
    return Dict("rank"=>system.branch.rank,"pivot"=>system.branch.pivot,
        "kind"=>string(system.branch.kind),"variables"=>string.(system.variables),
        "equations"=>string.(system.equations),"free_pairs"=>[collect(system.problem.pairs[i]) for i in system.problem.free],
        "jacobian_columns"=>system.columns,"spatial_rank_witness"=>system.rank_witness,
        "nonzero_condition"=>string(system.nonzero_condition),"multiplier_unknowns"=>0,
        "variable_count"=>length(system.variables),
        "maximum_equation_degree"=>maximum(total_degree,filter(!iszero,system.equations);init=0))
end
