"""Canonical undirected contact edge, with `src < dst`."""
struct ContactEdge
    src::Int
    dst::Int

    function ContactEdge(u::Integer, v::Integer)
        u != v || throw(ArgumentError("self loops are not valid contact edges"))
        u >= 1 && v >= 1 || throw(ArgumentError("vertex indices must be positive"))
        u < v ? new(Int(u), Int(v)) : new(Int(v), Int(u))
    end
end

Base.:(==)(a::ContactEdge, b::ContactEdge) = a.src == b.src && a.dst == b.dst
Base.hash(e::ContactEdge, h::UInt) = hash((e.src, e.dst), h)

"""Simple contact graph. Duplicate and reversed edges are canonicalized."""
struct ContactGraph
    n::Int
    edges::Vector{ContactEdge}

    function ContactGraph(n::Integer, edges)
        n >= 1 || throw(ArgumentError("a graph must have at least one vertex"))
        normalized = ContactEdge[]
        for e in edges
            edge = if e isa ContactEdge
                e
            elseif (e isa Tuple || e isa AbstractVector) && length(e) == 2 && all(x -> x isa Integer, e)
                ContactEdge(e[1], e[2])
            else
                throw(ArgumentError("each edge must be ContactEdge or a pair of integer vertex indices"))
            end
            edge.dst <= n || throw(ArgumentError("edge vertices must lie in 1:$n"))
            push!(normalized, edge)
        end
        sort!(unique!(normalized); by=e -> (e.src, e.dst))
        new(Int(n), normalized)
    end
end

ContactGraph(n::Integer) = ContactGraph(n, ContactEdge[])
num_contacts(g::ContactGraph) = length(g.edges)

function degree(g::ContactGraph, vertex::Integer)
    1 <= vertex <= g.n || throw(BoundsError(1:g.n, vertex))
    return count(e -> e.src == vertex || e.dst == vertex, g.edges)
end

"""Boolean adjacency matrix of the declared contact graph (not its Jacobian)."""
function contact_adjacency(g::ContactGraph)
    adjacency = falses(g.n, g.n)
    for e in g.edges
        adjacency[e.src, e.dst] = adjacency[e.dst, e.src] = true
    end
    return adjacency
end

function is_connected(g::ContactGraph)
    adjacency = contact_adjacency(g)
    seen = falses(g.n)
    pending = [1]
    seen[1] = true
    while !isempty(pending)
        u = pop!(pending)
        for v in 1:g.n
            if adjacency[u, v] && !seen[v]
                seen[v] = true
                push!(pending, v)
            end
        end
    end
    return all(seen)
end
