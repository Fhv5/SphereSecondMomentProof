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
