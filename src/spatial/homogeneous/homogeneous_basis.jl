# Check that each nonzero polynomial has one total degree.
homogeneous_polynomial(f)=iszero(f) || length(Set(sum(e) for e in exponent_vectors(f)))==1

const BASIS_PROGRESS=Ref{Function}(identity)

# Add the final variable explicitly and check recovery of every input at h=1.
function homogeneous_problem(inputs)
    isempty(inputs) && error("Empty polynomial system")
    original=parent(first(inputs))
    all(f -> parent(f)==original,inputs) || error("Mixed polynomial rings")
    base_ring(original)==QQ || error("Homogeneous solving requires rational coefficients")
    names=string.(gens(original))
    auxiliary="homogeneous_h"
    while auxiliary in names
        auxiliary*="_"
    end
    extended,variables=polynomial_ring(QQ,vcat(names,[auxiliary]))
    h=last(variables)
    lifted=QQMPolyRingElem[]
    recover(f)=evaluate(f,vcat(gens(original),[one(original)]))
    for f in inputs
        degree=iszero(f) ? 0 : total_degree(f)
        lift=zero(extended)
        for (coefficient,exponents) in zip(coefficients(f),exponent_vectors(f))
            term=extended(coefficient)*h^(degree-sum(exponents))
            for i in eachindex(exponents)
                exponents[i]==0 || (term*=variables[i]^exponents[i])
            end
            lift+=term
        end
        homogeneous_polynomial(lift) || error("Homogeneous transformation failed")
        recover(lift)==f || error("Original equation was changed")
        push!(lifted,lift)
    end
    return (;original,extended,variables,equations=lifted,recover)
end

# Obtain the original ideal's basis through a deterministically checked homogeneous computation.
function checked_basis(inputs;progress=BASIS_PROGRESS[])
    progress("homogenizing_equations")
    problem=homogeneous_problem(inputs)
    nonzero=filter(!iszero,problem.equations)
    isempty(nonzero) && return [zero(problem.original)]
    progress("homogeneous_basis")
    lifted_basis=Groebner.groebner(nonzero;ordering=Groebner.DegRevLex(),
        homogenize=:no,certify=true,linalg=:deterministic,tasks=1)
    all(homogeneous_polynomial,lifted_basis) || error("Returned homogeneous basis has mixed degrees")
    progress("checking_homogeneous_basis")
    Groebner.isgroebner(lifted_basis;ordering=Groebner.DegRevLex(),certify=true) ||
        error("Homogeneous basis criterion failed")
    all(iszero,Groebner.normalform(lifted_basis,problem.equations;
        ordering=Groebner.DegRevLex(),check=false)) || error("Homogeneous input containment failed")
    progress("recovering_original_basis")
    basis=filter(!iszero,problem.recover.(lifted_basis))
    isempty(basis) && error("Nonzero ideal lost during recovery")
    Groebner.isgroebner(basis;ordering=Groebner.DegRevLex(),certify=true) ||
        error("Recovered basis criterion failed")
    all(iszero,Groebner.normalform(basis,inputs;ordering=Groebner.DegRevLex(),check=false)) ||
        error("Original input containment failed")
    return basis
end
