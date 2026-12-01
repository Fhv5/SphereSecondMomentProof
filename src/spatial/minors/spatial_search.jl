module SpatialSearch

const SHARED_SPATIAL=normpath(joinpath(@__DIR__,"../shared"))
include(joinpath(SHARED_SPATIAL,"records.jl"))
using .RecordIO
dependency_stage(name)=haskey(ENV,"SSMP_STAGE_DIRECTORY") &&
    save_text(joinpath(ENV["SSMP_STAGE_DIRECTORY"],"stage.txt"),name)
dependency_stage("loading_Nemo")
using Nemo
dependency_stage("loading_Groebner")
using Groebner
dependency_stage("loading_RUR")
using RationalUnivariateRepresentation
using LinearAlgebra, Random

module GraphInput
include("../../model/contact_graph.jl")
include("../../methods/graphs/graph_encoding.jl")
end
using .GraphInput: ContactGraph, decode_graph6, contact_adjacency, is_connected

include("cases.jl")
include("../homogeneous/homogeneous_basis.jl")
include(joinpath(SHARED_SPATIAL,"systems.jl"))
include(joinpath(SHARED_SPATIAL,"algebra.jl"))
include("reduced_algebra.jl")
include(joinpath(SHARED_SPATIAL,"geometry.jl"))
include("systems.jl")
include("second_order.jl")
include("geometry.jl")
include("worker.jl")

end
