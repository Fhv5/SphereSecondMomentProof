# Decode short graph6 with strict header, length and padding checks.
function decode_graph6(code::AbstractString)
    bytes = collect(codeunits(strip(code)))
    isempty(bytes) && throw(ArgumentError("empty graph6"))
    all(b -> 63 <= b <= 126, bytes) || throw(ArgumentError("invalid graph6 character"))
    n = Int(first(bytes)) - 63
    1 <= n <= 62 || throw(ArgumentError("unsupported graph6 header"))
    count = n * (n - 1) ÷ 2
    length(bytes) == 1 + cld(count, 6) || throw(ArgumentError("invalid graph6 length"))
    bits = [((Int(b) - 63) >> shift) & 1 for b in bytes[2:end] for shift in 5:-1:0]
    all(iszero, bits[count+1:end]) || throw(ArgumentError("nonzero graph6 padding"))
    edges = Tuple{Int,Int}[]
    index = 1
    for j in 2:n, i in 1:j-1
        bits[index] == 1 && push!(edges, (i, j))
        index += 1
    end
    return ContactGraph(n, edges)
end

# Encode a labelled graph in the short graph6 representation.
function encode_graph6(g::ContactGraph)
    1 <= g.n <= 62 || throw(ArgumentError("short graph6 order required"))
    adjacency = contact_adjacency(g)
    bits = [Int(adjacency[i,j]) for j in 2:g.n for i in 1:j-1]
    append!(bits, zeros(Int, mod(-length(bits), 6)))
    return String(UInt8[UInt8(g.n+63);
        [UInt8(63+sum(bits[k+a] << (5-a) for a in 0:5)) for k in 1:6:length(bits)]])
end

# Construct a labelled contact graph from edge pairs.
graph_from_edges(n, edges) = ContactGraph(n, edges)

# Find an isomorphism that maps source vertices to target vertices.
function graph_label_mapping(g::ContactGraph, h::ContactGraph)
    g.n == h.n && num_contacts(g) == num_contacts(h) || return nothing
    first, second = contact_adjacency(g), contact_adjacency(h)
    degrees_first, degrees_second = vec(sum(first; dims=2)), vec(sum(second; dims=2))
    sort(degrees_first) == sort(degrees_second) || return nothing
    order = sortperm(1:g.n; by=v -> -degrees_first[v])
    mapping, used = zeros(Int, g.n), falses(g.n)
    function visit(k)
        k > g.n && return true
        v = order[k]
        for w in 1:h.n
            used[w] && continue
            degrees_first[v] == degrees_second[w] || continue
            all(first[v,u] == second[w,mapping[u]] for u in order[1:k-1]) || continue
            mapping[v] = w
            used[w] = true
            visit(k+1) && return true
            mapping[v] = 0
            used[w] = false
        end
        return false
    end
    return visit(1) ? mapping : nothing
end

# Decide graph isomorphism independently of graph6 labels.
isomorphic(g::ContactGraph, h::ContactGraph) = graph_label_mapping(g, h) !== nothing

# Enumerate vertex permutations for small graph utilities.
function _graph_permutations(n::Integer)
    result = Vector{Vector{Int}}()
    function visit(prefix, remaining)
        isempty(remaining) && (push!(result, copy(prefix)); return)
        for vertex in remaining
            visit([prefix; vertex], filter(!=(vertex), remaining))
        end
    end
    visit(Int[], collect(1:n))
    return result
end

# Compute an adjacency key independent of vertex labels for small graphs.
function canonical_graph_key(g::ContactGraph)
    adjacency = contact_adjacency(g)
    return minimum(join(adjacency[p[i],p[j]] ? '1' : '0' for j in 2:g.n for i in 1:j-1)
        for p in _graph_permutations(g.n))
end

# Validate supplied connected graphs without inferring mathematical completeness.
function validate_census(graphs::AbstractVector{<:ContactGraph}, n::Integer; expected=nothing)
    isempty(graphs) && throw(ArgumentError("empty census"))
    for (index, graph) in enumerate(graphs)
        graph.n == n && is_connected(graph) || throw(ArgumentError("wrong order or disconnected census graph"))
        any(other -> isomorphic(graph, other), graphs[1:index-1]) &&
            throw(ArgumentError("repeated census isomorphism class"))
    end
    expected === nothing || length(graphs) == expected ||
        throw(ArgumentError("unexpected census size: $(length(graphs))"))
    return graphs
end
