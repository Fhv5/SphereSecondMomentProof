module SphereSecondMomentProof

using Dates

include("model/contact_graph.jl")
include("methods/graphs/graph_encoding.jl")
include("application/ssmp_runner.jl")

export ContactEdge,ContactGraph,decode_graph6,encode_graph6,
    graph_from_edges,contact_adjacency,degree,is_connected,
    canonical_graph_key,validate_census,run_ssmp

end
