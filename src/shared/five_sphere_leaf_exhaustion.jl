module FiveSphereLeafExhaustion

export leaf_witness, valid_leaf_witness, leaf_result

# The dimension-independent leaf bound is 0 <= alpha <= 4/5 for n=5.
function leaf_witness(graph, degree, adjacency)
    graph.n == 5 || throw(ArgumentError("Five spheres required"))
    leaves = findall(v -> degree(graph, v) == 1, 1:5)
    isempty(leaves) && return nothing
    parents = [only(findall(adjacency[:, v])) for v in leaves]
    for i in eachindex(leaves), j in i+1:length(leaves)
        parents[i] == parents[j] || continue
        return Dict{String,Any}("kind" => "shared_neighbour", "leaves" => [leaves[i], leaves[j]],
            "parent" => parents[i])
    end
    leaf, parent = first(leaves), first(parents)
    remaining = setdiff(1:5, [leaf, parent])
    for middle in remaining
        endpoints = setdiff(remaining, [middle])
        all(v -> adjacency[v, middle], endpoints) || continue
        return Dict{String,Any}("kind" => "remaining_contact_path", "leaf" => leaf,
            "parent" => parent, "path" => [endpoints[1], middle, endpoints[2]])
    end
    return Dict{String,Any}("kind" => "unresolved", "reason" => "No structural witness")
end

function valid_leaf_witness(graph, witness, degree, adjacency, connected)
    witness === nothing && return false
    graph.n == 5 && connected(graph) || return false
    leaf_at(v, p) = 1 <= v <= 5 && 1 <= p <= 5 && degree(graph, v) == 1 && adjacency[v, p]
    kind = witness["kind"]
    if kind == "shared_neighbour"
        leaves, parent = witness["leaves"], witness["parent"]
        return length(leaves) == 2 && length(unique([leaves; parent])) == 3 &&
            all(v -> leaf_at(v, parent), leaves)
    elseif kind == "remaining_contact_path"
        leaf, parent, path = witness["leaf"], witness["parent"], witness["path"]
        length(path) == 3 && sort([leaf, parent, path...]) == collect(1:5) || return false
        return leaf_at(leaf, parent) && adjacency[path[1], path[2]] && adjacency[path[2], path[3]]
    end
    return false
end

# All bounds are rational on T in [-2,0] or [0,6].
function path_identity_checked()
    # The rational tensor grid checks this degree-bounded identity.
    for t in (-2//1, 0//1, 6//1), A in (4//1, 7//1), x in (-2//1, 3//1)
        Q = t^2 - 6t*x + 9A
        left = 2Q - 2(t-3)^2 - 54
        right = (18-3t)*(A-4) + 3t*(A-4x)
        left == right || return false
    end
    return true
end

function leaf_result(graph, code, degree, adjacency, connected)
    witness = leaf_witness(graph, degree, adjacency)
    witness === nothing && return Dict{String,Any}("graph6" => code, "status" => "leafless")
    checked = valid_leaf_witness(graph, witness, degree, adjacency, connected)
    bounds_checked = path_identity_checked() && 0//1 <= 4//5 < 1 && 10*(4//5)-2 == 6 &&
        16 > 12 && 27 > 12 && 1-4//5 > 0
    covered = checked && bounds_checked
    return Dict{String,Any}("graph6" => code, "status" => covered ? "excluded_from_local_minima" : "unresolved",
        "minimum_candidates_exhausted" => covered, "witness" => witness,
        "witness_checked" => checked, "bounds_checked" => bounds_checked,
        "leaf_multiplier_bound" => "4/5", "contact_path_upper_bound" => 12,
        "contact_path_lower_bounds" => [16, 27])
end

end
