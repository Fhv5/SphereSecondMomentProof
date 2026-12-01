struct DistanceProblem
    graph::ContactGraph
    pairs::Vector{Tuple{Int,Int}}
    free::Vector{Int}
    ring::QQMPolyRing
    distances::Vector{QQMPolyRingElem}
    gram::Matrix{QQMPolyRingElem}
end

struct Branch
    rank::Int
    pivot::Vector{Int}
    kind::Symbol
end

struct PolynomialSystem
    problem::DistanceProblem
    branch::Branch
    ring::QQMPolyRing
    variables::Vector{QQMPolyRingElem}
    equations::Vector{QQMPolyRingElem}
    constraints::Vector{QQMPolyRingElem}
    contact_derivatives::Matrix{QQMPolyRingElem}
    distance_count::Int
    geometry_only::Bool
end

# List increasing subsets without adding another dependency.
function subsets(n, k)
    result = Vector{Int}[]
    function visit(prefix, start)
        length(prefix) == k && (push!(result, copy(prefix)); return)
        for i in start:n-(k-length(prefix))+1
            visit([prefix; i], i+1)
        end
    end
    visit(Int[], 1)
    return result
end

# Evaluate small determinants without floating arithmetic or division.
function small_det(matrix)
    n = size(matrix, 1)
    n == size(matrix, 2) || error("Non-square determinant")
    n == 0 && return 1
    n == 1 && return matrix[1,1]
    return sum((-1)^(1+j) * matrix[1,j] * small_det(matrix[2:end, [i for i in 1:n if i != j]]) for j in 1:n)
end

# Form a Gram matrix anchored at the first vertex from squared distances.
function gram_matrix(n, pairs, distances)
    lookup = Dict(pair => i for (i, pair) in enumerate(pairs))
    d(i,j) = i == j ? zero(first(distances)) : distances[lookup[minmax(i,j)]]
    return [(d(1,i+1)+d(1,j+1)-d(i+1,j+1))/2 for i in 1:n-1, j in 1:n-1]
end

# Build the same rational distance model for every input graph.
function distance_problem(graph)
    pairs = [(i,j) for j in 2:graph.n for i in 1:j-1]
    ring, distances = polynomial_ring(QQ, ["d$(i)_$(j)" for (i,j) in pairs])
    adjacency = contact_adjacency(graph)
    free = findall(pair -> !adjacency[pair...], pairs)
    return DistanceProblem(graph, pairs, free, ring, distances, gram_matrix(graph.n,pairs,distances))
end

# Enumerate dimension branches independently of graph identifiers.
function branches(problem)
    n = problem.graph.n
    result = Branch[]
    for r in (3,2)
        r < n || continue
        pivots = n-1 == r+1 && r == 3 ? [Int[]] : subsets(n-1,r)
        for pivot in pivots
            push!(result, Branch(r,pivot,:regular))
            push!(result, Branch(r,pivot,:exceptional))
        end
    end
    return result
end

# Express a rank condition by a determinant or an invertible principal block.
function rank_constraints(problem, branch)
    B = problem.gram
    if isempty(branch.pivot)
        h = [small_det(B)]
        rank_measure = sum(small_det(B[I,I])^2 for I in subsets(size(B,1),branch.rank))
        return h, rank_measure
    end
    I = branch.pivot
    rest = setdiff(1:size(B,1),I)
    A = B[I,I]
    determinant = small_det(A)
    adjugate = [(-1)^(i+j)*small_det(A[[a for a in 1:length(I) if a != j],
        [a for a in 1:length(I) if a != i]]) for i in eachindex(I), j in eachindex(I)]
    h = [determinant*B[u,v]-sum(B[u,I[i]]*adjugate[i,j]*B[I[j],v]
        for i in eachindex(I), j in eachindex(I)) for (vindex,v) in enumerate(rest) for u in rest[1:vindex]]
    return h, determinant
end

# Generate critical equations and a separate branch for dependent constraints.
function polynomial_system(problem, branch)
    raw, rank_measure = rank_constraints(problem,branch)
    k, p = length(problem.free), length(raw)
    geometry_only = branch.kind==:regular && k==p
    names = ["x$i" for i in 1:k]
    branch.kind == :regular && !geometry_only && append!(names,["mu$i" for i in 1:p])
    saturated = branch.kind == :exceptional || !isempty(branch.pivot) || geometry_only
    saturated && push!(names,"s")
    ring, variables = polynomial_ring(QQ,names)
    values = [ring(4) for _ in problem.pairs]
    for (i,position) in enumerate(problem.free)
        values[position] = variables[i]
    end
    specialize(f) = evaluate(f,values)
    h = specialize.(raw)
    jacobian = [specialize(derivative(raw[i],j)) for i in 1:p, j in problem.free]
    minors = p > k ? QQMPolyRingElem[] : [small_det(jacobian[:,I]) for I in subsets(k,p)]
    equations = copy(h)
    if branch.kind == :regular
        if p > k
            equations = [one(ring)]
        else
            if !geometry_only
                for j in 1:k
                    push!(equations,ring(1//(2problem.graph.n))-sum(variables[k+i]*jacobian[i,j] for i in 1:p))
                end
            end
            if saturated
                rank_test = length(minors)==1 ? only(minors) : sum(f^2 for f in minors)
                pivot_test = isempty(branch.pivot) ? one(ring) : specialize(rank_measure)
                push!(equations,last(variables)*pivot_test*rank_test-1)
            end
        end
    else
        append!(equations,minors)
        push!(equations,last(variables)*specialize(rank_measure)-1)
    end
    contacts = setdiff(eachindex(problem.pairs),problem.free)
    derivatives = [specialize(derivative(raw[i],j)) for i in 1:p, j in contacts]
    return PolynomialSystem(problem,branch,ring,variables,equations,h,derivatives,k,geometry_only)
end

# Preserve systems as readable equations with their variable and branch order.
function system_record(system)
    return Dict("rank"=>system.branch.rank,"pivot"=>system.branch.pivot,
        "kind"=>string(system.branch.kind),"variables"=>string.(system.variables),
        "geometry_only"=>system.geometry_only,
        "equations"=>string.(system.equations),"free_pairs"=>[collect(system.problem.pairs[i]) for i in system.problem.free])
end
