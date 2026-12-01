# Solve one independent witness case and save its roots and original first-order analysis.
function case_worker(job,directory)
    mkpath(directory)
    graph=decode_graph6(job.code)
    graph.n==5 && is_connected(graph) || error("Only connected five-sphere graphs are supported")
    BLAS.set_num_threads(1)
    progress(stage)=(save_text(joinpath(directory,"stage.txt"),stage);println("$(job.name): $stage");flush(stdout))
    result=Dict{String,Any}("graph6"=>job.code,"graph_index"=>job.index,"group"=>job.group,
        "status"=>"unresolved","jacobian_columns"=>job.columns,"spatial_rank_witness"=>job.rank_witness)
    result["algebra_method"]="reduced_representation_v2"
    started=time()
    previous=BASIS_PROGRESS[]
    BASIS_PROGRESS[]=progress
    try
        progress("building_projected_system")
        system=projected_system(distance_problem(graph),job)
        metadata=system_record(system)
        save_record(joinpath(directory,"system.toml"),metadata)
        println("$(job.name): $(metadata["variable_count"]) variables; maximum degree=$(metadata["maximum_equation_degree"])")
        flush(stdout)
        solutions=solve_system(system.equations;progress)
        result["algebraic_status"]=string(solutions.status)
        result["quotient_dimension"]=solutions.quotient_dimension
        result["basis"]=string.(solutions.basis)
        result["total_parameter_roots"]=solutions.polynomial===nothing ? 0 : degree(solutions.polynomial)
        result["real_system_roots"]=length(solutions.points)
        result["real_parameter_roots"]=length(solutions.parameters)
        result["solutions"]=Dict{String,Any}[]
        if solutions.polynomial!==nothing
            result["representation_checks"]="Forward equations and separator in Q[t]/P; reverse relations to quotient-dimension power modulo the original basis; algebraic parameter-root checks"
            result["parameter_polynomial"]=string(solutions.polynomial)
            result["coordinate_numerators"]=string.(solutions.numerators)
            result["coordinate_denominator"]=string(derivative(solutions.polynomial))
            result["separating_form"]=string.(solutions.separator)
        end
        progress("recovering_geometry_and_physical_multipliers")
        seen=Set{Tuple}()
        for (i,point) in enumerate(solutions.points)
            progress("geometry_and_first_order_root_$(i)_of_$(length(solutions.points))")
            record,key=classify_point(system,point)
            record["parameter"]=algebraic_record(solutions.parameters[i])
            if key!==nothing
                record["same_configuration_in_this_case"]=key in seen
                push!(seen,key)
            end
            push!(result["solutions"],record)
        end
        special=solutions.status==:positive_dimensional ||
            any(r -> r["status"]=="multiplier_family_unresolved",result["solutions"])
        result["status"]=special ? "special_treatment_required" : "covered"
        solutions.status==:positive_dimensional &&
            (result["reason"]="Positive algebraic dimension; admissible geometric families remain undetermined")
        result["elapsed_seconds"]=time()-started
        save_record(joinpath(directory,"result.toml"),result)
        progress(result["status"])
    catch error_value
        result["status"]=error_value isa OutOfMemoryError ? "unresolved" : "error"
        error_value isa OutOfMemoryError && (result["reason"]="memory_limit")
        result["error"]=sprint(showerror,error_value,catch_backtrace())
        result["elapsed_seconds"]=time()-started
        save_record(joinpath(directory,"result.toml"),result)
        rethrow()
    finally
        BASIS_PROGRESS[]=previous
    end
    return result
end
