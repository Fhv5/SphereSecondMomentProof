struct AlgebraicSolutions
    status::Symbol
    basis::Vector{QQMPolyRingElem}
    quotient_dimension::Int
    polynomial::Union{Nothing,QQPolyRingElem}
    numerators::Vector{QQPolyRingElem}
    separator::Vector{QQFieldElem}
    points::Vector{Vector{QQBarFieldElem}}
    parameters::Vector{QQBarFieldElem}
end

# Count the quotient basis or detect positive algebraic dimension.
function quotient_size(basis; limit=20000)
    ring = parent(first(basis))
    n = ngens(ring)
    any(f -> isone(f) || (!iszero(f) && total_degree(f)==0),basis) && return 0
    function leading_exponents(f)
        exponents = collect(exponent_vectors(f))
        function smaller(a,b)
            sum(a)!=sum(b) && return sum(a)<sum(b)
            for i in n:-1:1
                a[i]!=b[i] && return a[i]>b[i]
            end
            return false
        end
        return last(sort(exponents;lt=smaller))
    end
    leads = leading_exponents.(filter(!iszero,basis))
    all(i -> any(e -> e[i]>0 && all(j -> j==i || e[j]==0,1:n),leads),1:n) || return -1
    divisible(e) = any(a -> all(e[i]>=a[i] for i in 1:n),leads)
    seen = Set{Tuple}()
    pending = [zeros(Int,n)]
    while !isempty(pending)
        e = pop!(pending)
        Tuple(e) in seen && continue
        divisible(e) && continue
        push!(seen,Tuple(e))
        length(seen)<=limit || error("Quotient dimension exceeds configured limit $limit")
        for i in 1:n
            next = copy(e); next[i]+=1
            push!(pending,next)
        end
    end
    return length(seen)
end

# Evaluate a multivariate rational polynomial over an arbitrary exact coefficient ring.
function polynomial_value(f, values)
    result = zero(first(values))
    for (coefficient, exponents) in zip(coefficients(f),exponent_vectors(f))
        term = one(first(values))*coefficient
        for i in eachindex(values)
            exponents[i] == 0 || (term *= values[i]^exponents[i])
        end
        result += term
    end
    return result
end

# Compose a univariate polynomial by Horner evaluation.
function univariate_value(f,value)
    result = zero(value)
    for i in degree(f):-1:0
        result = result*value+coeff(f,i)
    end
    return result
end

# Raise a polynomial modulo a verified basis without expanding high powers.
function power_normalform(f,exponent,basis)
    reduce(value) = only(Groebner.normalform(basis,[value];ordering=Groebner.DegRevLex(),check=false))
    result, factor = one(parent(f)),reduce(f)
    while exponent>0
        isodd(exponent) && (result=reduce(result*factor))
        exponent >>= 1
        exponent>0 && (factor=reduce(factor*factor))
    end
    return result
end

# Prove that the univariate representation and the original system have the same solutions.
function verify_representation(equations,basis,dimension,polynomial,numerators,separator)
    n = ngens(parent(first(equations)))
    length(numerators)==length(separator)==n || error("Representation size mismatch")
    degree(polynomial)>0 && isone(gcd(polynomial,derivative(polynomial))) || error("Non-squarefree parameter polynomial")
    denominator = derivative(polynomial)
    inverse = invmod(denominator,polynomial)
    coordinates = [rem(f*inverse,polynomial) for f in numerators]
    for f in equations
        iszero(rem(polynomial_value(f,coordinates),polynomial)) || error("Representation does not satisfy input")
    end
    t = gen(parent(polynomial))
    iszero(rem(sum(separator[i]*coordinates[i] for i in 1:n)-t,polynomial)) || error("Separator identity failed")
    x = gens(parent(first(equations)))
    T = sum(separator[i]*x[i] for i in 1:n)
    obligations = [univariate_value(polynomial,T)]
    append!(obligations,[univariate_value(denominator,T)*x[i]-univariate_value(numerators[i],T) for i in 1:n])
    for f in obligations
        iszero(power_normalform(f,dimension,basis)) || error("Representation omits original solutions")
    end
    return coordinates
end

# Solve finite systems and retain every real root using algebraic-number arithmetic.
function solve_system(equations; progress=identity)
    progress("rational_basis")
    basis = checked_basis(equations)
    dimension = quotient_size(basis)
    empty_result(status) = AlgebraicSolutions(status,basis,dimension,nothing,QQPolyRingElem[],QQFieldElem[],
        Vector{QQBarFieldElem}[],QQBarFieldElem[])
    dimension == 0 && return empty_result(:empty)
    dimension < 0 && return empty_result(:positive_dimensional)
    progress("univariate_representation")
    Random.seed!(0x53534d50)
    data, separator = zdim_parameterization(equations;get_separating_element=true,
        verbose=false,parallelism=:serial,search_strategy=:deterministic)
    ring,t = polynomial_ring(QQ,"t")
    polynomial = ring(QQ.(first(data)))
    numerators = [ring(QQ.(f)) for f in data[2:end]]
    separator = QQ.(separator)
    progress("representation_identities")
    coordinates = verify_representation(equations,basis,dimension,polynomial,numerators,separator)
    progress("algebraic_roots")
    algebraic = QQBarField()
    parameters = roots(algebraic,polynomial)
    length(parameters)==degree(polynomial) || error("Parameter root count mismatch")
    points, real_parameters = Vector{QQBarFieldElem}[],QQBarFieldElem[]
    for parameter in parameters
        point = [univariate_value(f,parameter) for f in coordinates]
        all(isreal,point) || continue
        all(f -> iszero(polynomial_value(f,point)),equations) || error("Algebraic root does not satisfy input")
        push!(points,point); push!(real_parameters,parameter)
    end
    return AlgebraicSolutions(:finite,basis,dimension,polynomial,numerators,separator,points,real_parameters)
end
