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

function small_det(matrix)
    n = size(matrix, 1)
    n == size(matrix, 2) || error("Non-square determinant")
    n == 0 && return 1
    n == 1 && return matrix[1,1]
    return sum((-1)^(1+j) * matrix[1,j] * small_det(matrix[2:end, [i for i in 1:n if i != j]]) for j in 1:n)
end

function gram_matrix(n, pairs, distances)
    lookup = Dict(pair => i for (i, pair) in enumerate(pairs))
    d(i,j) = i == j ? zero(first(distances)) : distances[lookup[minmax(i,j)]]
    return [(d(1,i+1)+d(1,j+1)-d(i+1,j+1))/2 for i in 1:n-1, j in 1:n-1]
end

function distance_problem(graph)
    pairs = [(i,j) for j in 2:graph.n for i in 1:j-1]
    ring, distances = polynomial_ring(QQ, ["d$(i)_$(j)" for (i,j) in pairs])
    adjacency = contact_adjacency(graph)
    free = findall(pair -> !adjacency[pair...], pairs)
    return DistanceProblem(graph, pairs, free, ring, distances, gram_matrix(graph.n,pairs,distances))
end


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
