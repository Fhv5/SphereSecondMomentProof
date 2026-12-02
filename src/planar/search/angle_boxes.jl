module AngleBoxes

using ArbNumerics
using ...AngularSearch: decode_graph6

const RationalBig = Rational{BigInt}

struct PlanarGraph
    code::String
    n::Int
    edges::Vector{Tuple{Int,Int}}
    adjacency::Vector{Vector{Int}}
    nonedges::Vector{Tuple{Int,Int}}
    leaves::Vector{Int}
end

struct AngleBox
    lower::Vector{RationalBig}
    upper::Vector{RationalBig}
    depth::Int
end

function graph_data(code::AbstractString)
    code = String(code)
    contact_graph = decode_graph6(code)
    n = contact_graph.n
    edges = sort([(edge.src, edge.dst) for edge in contact_graph.edges],
                 by=edge -> (edge[2], edge[1]))
    neighbors = [Int[] for _ in 1:n]
    edge_set = Set(edges)
    for (left, right) in edges
        push!(neighbors[left], right)
        push!(neighbors[right], left)
    end
    nonedges = [(i, j) for i in 1:(n - 1) for j in (i + 1):n if !((i, j) in edge_set)]
    leaves = [i for i in 1:n if length(neighbors[i]) == 1]
    return PlanarGraph(code, n, edges, neighbors, nonedges, leaves)
end

function contact_matrix_interval(::Type{T}, centers, graph::PlanarGraph) where {T<:ArbReal}
    matrix = fill(T(0), length(graph.edges), 2 * graph.n)
    for (row, (left, right)) in enumerate(graph.edges)
        dx = centers[1, left] - centers[1, right]
        dy = centers[2, left] - centers[2, right]
        matrix[row, 2left - 1] = dx
        matrix[row, 2left] = dy
        matrix[row, 2right - 1] = -dx
        matrix[row, 2right] = -dy
    end
    return matrix
end

function squared_gap(centers, left::Int, right::Int, four)
    dx = centers[1, left] - centers[1, right]
    dy = centers[2, left] - centers[2, right]
    return dx * dx + dy * dy - four
end

function midpoint_float_matrix(matrix)
    return [Float64(midpoint(matrix[row, column]))
            for row in axes(matrix, 1), column in axes(matrix, 2)]
end

function plain_transpose(matrix::AbstractMatrix{T}) where {T}
    result = Matrix{T}(undef, size(matrix, 2), size(matrix, 1))
    for row in axes(matrix, 1), column in axes(matrix, 2)
        result[column, row] = matrix[row, column]
    end
    return result
end

function widest_dimension(box::AngleBox)
    widths = box.upper .- box.lower
    _, index = findmax(widths)
    return index, widths[index]
end

function split_box(box::AngleBox, dimension::Int)
    middle = (box.lower[dimension] + box.upper[dimension]) / 2
    left_upper = copy(box.upper)
    left_upper[dimension] = middle
    right_lower = copy(box.lower)
    right_lower[dimension] = middle
    return (
        AngleBox(copy(box.lower), left_upper, box.depth + 1),
        AngleBox(right_lower, copy(box.upper), box.depth + 1),
    )
end

end
