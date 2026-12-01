# Raise a value while reducing every multiplication in the selected quotient.
function quotient_power(value,exponent,reduce)
    exponent>=0 || error("Negative quotient exponent")
    result,factor=one(parent(value)),reduce(value)
    while exponent>0
        isodd(exponent) && (result=reduce(result*factor))
        exponent>>=1
        exponent>0 && (factor=reduce(factor*factor))
    end
    return reduce(result)
end

# Evaluate a univariate polynomial without expanding powers outside the quotient.
function quotient_univariate_value(polynomial,value,reduce)
    result=zero(parent(value))
    value=reduce(value)
    for i in degree(polynomial):-1:0
        result=reduce(result*value+coeff(polynomial,i))
    end
    return result
end

# Share reduced coordinate powers across all forward-substitution checks.
function quotient_substitution(values,reduce)
    powers=[Dict(0=>one(parent(value)),1=>reduce(value)) for value in values]
    function substitute(polynomial)
        result=zero(parent(first(values)))
        for (coefficient,exponents) in zip(coefficients(polynomial),exponent_vectors(polynomial))
            term=one(parent(first(values)))*coefficient
            for i in eachindex(values)
                exponent=exponents[i]
                iszero(exponent) && continue
                power=get!(powers[i],exponent) do
                    quotient_power(values[i],exponent,reduce)
                end
                term=reduce(term*power)
            end
            result+=term
        end
        return reduce(result)
    end
    return substitute
end

# Check both representation directions with the original nilpotency bound and reduced intermediates.
function verify_reduced_representation(equations,basis,dimension,polynomial,numerators,separator;progress=identity)
    n=ngens(parent(first(equations)))
    length(numerators)==length(separator)==n || error("Representation size mismatch")
    dimension>0 || error("Representation requires a finite nonempty quotient")
    degree(polynomial)>0 && isone(gcd(polynomial,derivative(polynomial))) || error("Non-squarefree parameter polynomial")
    denominator=derivative(polynomial)
    inverse=invmod(denominator,polynomial)
    reduce_parameter(value)=rem(value,polynomial)
    coordinates=[reduce_parameter(value*inverse) for value in numerators]
    substitute=quotient_substitution(coordinates,reduce_parameter)
    for (i,equation) in enumerate(equations)
        progress("representation_forward_equation_$(i)_of_$(length(equations))")
        iszero(substitute(equation)) || error("Representation does not satisfy input")
    end
    t=gen(parent(polynomial))
    progress("representation_separator_identity")
    iszero(reduce_parameter(sum(separator[i]*coordinates[i] for i in 1:n)-t)) || error("Separator identity failed")
    reduce_basis(value)=only(Groebner.normalform(basis,[value];ordering=Groebner.DegRevLex(),check=false))
    x=gens(parent(first(equations)))
    T=reduce_basis(sum(separator[i]*x[i] for i in 1:n))
    progress("representation_reverse_parameter_relation")
    relation=quotient_univariate_value(polynomial,T,reduce_basis)
    iszero(quotient_power(relation,dimension,reduce_basis)) || error("Representation omits original solutions")
    progress("representation_reverse_denominator")
    denominator_T=quotient_univariate_value(denominator,T,reduce_basis)
    for i in 1:n
        progress("representation_reverse_coordinate_$(i)_of_$(n)")
        numerator_T=quotient_univariate_value(numerators[i],T,reduce_basis)
        relation=reduce_basis(denominator_T*x[i]-numerator_T)
        iszero(quotient_power(relation,dimension,reduce_basis)) || error("Representation omits original solutions")
    end
    return coordinates
end

# Recover only real points through native algebraic evaluation of the verified representation.
function representation_real_points(polynomial,coordinates;progress=identity)
    progress("isolating_parameter_roots_degree_$(degree(polynomial))")
    parameters=roots(QQBarField(),polynomial)
    length(parameters)==degree(polynomial) || error("Parameter root count mismatch")
    real_parameters=filter(isreal,parameters)
    progress("real_parameters_$(length(real_parameters))_of_$(length(parameters))")
    points=Vector{QQBarFieldElem}[]
    for (i,parameter) in enumerate(real_parameters)
        progress("real_root_$(i)_of_$(length(real_parameters))_parameter_check")
        iszero(evaluate(polynomial,parameter)) || error("Parameter is not a root")
        point=QQBarFieldElem[]
        for (j,coordinate) in enumerate(coordinates)
            progress("real_root_$(i)_of_$(length(real_parameters))_coordinate_$(j)_of_$(length(coordinates))")
            push!(point,evaluate(coordinate,parameter))
        end
        all(isreal,point) || error("A rational representation at a real parameter produced a nonreal coordinate")
        push!(points,point)
    end
    return points,real_parameters
end

# Solve distance systems with reduced identities and native evaluation of real parameter roots.
function solve_system(equations::Vector{QQMPolyRingElem};progress=identity)
    progress("rational_basis")
    basis=checked_basis(equations)
    dimension=quotient_size(basis)
    progress("quotient_dimension_$(dimension)")
    empty_result(status)=AlgebraicSolutions(status,basis,dimension,nothing,QQPolyRingElem[],QQFieldElem[],
        Vector{QQBarFieldElem}[],QQBarFieldElem[])
    dimension==0 && return empty_result(:empty)
    dimension<0 && return empty_result(:positive_dimensional)
    progress("univariate_representation")
    Random.seed!(0x53534d50)
    data,separator=zdim_parameterization(equations;get_separating_element=true,
        verbose=false,parallelism=:serial,search_strategy=:deterministic)
    ring,t=polynomial_ring(QQ,"t")
    polynomial=ring(QQ.(first(data)))
    numerators=[ring(QQ.(value)) for value in data[2:end]]
    separator=QQ.(separator)
    progress("representation_degree_$(degree(polynomial))_quotient_dimension_$(dimension)")
    coordinates=verify_reduced_representation(equations,basis,dimension,polynomial,numerators,separator;progress)
    points,parameters=representation_real_points(polynomial,coordinates;progress)
    return AlgebraicSolutions(:finite,basis,dimension,polynomial,numerators,separator,points,parameters)
end
