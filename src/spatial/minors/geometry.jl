# Recover physical multipliers once and classify a projected algebraic root.
function classify_point(system::ProjectedSystem,point)
    iszero(polynomial_value(system.nonzero_condition,point)) && error("Selected rank witness vanished")
    geometry=admissible_distances(system,point)
    geometry===nothing && return Dict{String,Any}("status"=>"inadmissible"),nothing
    distances,B=geometry
    X=configuration(B,system.branch.rank)
    status,lambdas,directions=physical_multipliers(system.problem.graph,X)
    if status==:inconsistent
        system.branch.kind==:regular && error("Projected regular criticality failed the original multiplier equations")
        return Dict{String,Any}("status"=>"not_critical"),nothing
    end
    check_configuration(system.problem.graph,system.problem.pairs,distances,X,lambdas)
    for direction in directions
        check_equilibrium(system.problem.graph,X,lambdas+direction)
    end
    label=status==:affine ? "multiplier_family_unresolved" :
        (any(x -> x<0,lambdas) ? "first_order_discarded" : "candidate")
    record=Dict("status"=>label,"rank"=>system.branch.rank,
        "M"=>algebraic_record(sum(distances)/(2system.problem.graph.n)),
        "squared_distances"=>algebraic_record.(distances),
        "coordinates"=>[algebraic_record.(X[:,i]) for i in axes(X,2)],
        "lambdas"=>algebraic_record.(lambdas),"multiplier_directions"=>[algebraic_record.(v) for v in directions])
    if label=="candidate"
        record["second_order"]=exact_second_order(system.problem.graph,X,lambdas)
    end
    key=canonical_distances(system.problem,distances)
    record["configuration_key"]=join((begin
        value=algebraic_record(distance)
        value["minimal_polynomial"]*":"*string(value["real_root_index"])
    end for distance in key),";")
    return record,key
end
