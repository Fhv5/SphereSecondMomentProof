using ArbNumerics, LinearAlgebra

function interval_contact_tangent(graph,centers)
    T=eltype(centers)
    matrix=fill(T(0),length(graph.edges),3graph.n)
    for (row,(u,v)) in enumerate(graph.edges),axis in 1:3
        difference=centers[axis,u]-centers[axis,v]
        matrix[row,3(u-1)+axis]=difference
        matrix[row,3(v-1)+axis]=-difference
    end
    return matrix
end

function interval_rigid_motions(centers)
    T=eltype(centers)
    n=size(centers,2)
    result=fill(T(0),3n,6)
    for i in 1:n
        x,y,z=centers[:,i]
        a=3(i-1)
        result[a+1,1]=1;result[a+2,2]=1;result[a+3,3]=1
        result[a+2,4]=-z;result[a+3,4]=y
        result[a+1,5]=z;result[a+3,5]=-x
        result[a+1,6]=-y;result[a+2,6]=x
    end
    return result
end

function interval_lagrangian_hessian(graph,multipliers,::Type{T}) where {T<:ArbReal}
    n=graph.n
    scalar=[(i==j ? T(1) : T(0))-T(1)/T(n) for i in 1:n,j in 1:n]
    for (k,(u,v)) in enumerate(graph.edges)
        scalar[u,u]-=multipliers[k];scalar[v,v]-=multipliers[k]
        scalar[u,v]+=multipliers[k];scalar[v,u]+=multipliers[k]
    end
    result=fill(T(0),3n,3n)
    for i in 1:n,j in 1:n,axis in 1:3
        result[3(i-1)+axis,3(j-1)+axis]=scalar[i,j]
    end
    return result
end

function verified_column_pivots(matrix,count)
    count==0 && return Int[],nothing
    numerical=Float64.(midpoint.(matrix))
    all(isfinite,numerical) || return nothing,nothing
    permutation=collect(qr(numerical,ColumnNorm()).p)
    selected=permutation[1:count]
    inverse=AngularSearch.IntervalSafety.verified_inverse(matrix[:,selected])
    return inverse===nothing ? (nothing,nothing) : (selected,first(inverse))
end

function interval_positive_definite(matrix)
    T=eltype(matrix)
    n=size(matrix,1)
    factors=fill(T(0),n,n)
    for j in 1:n
        pivot=matrix[j,j]
        for k in 1:j-1
            pivot-=factors[j,k]^2
        end
        lowerbound(pivot)>0 || return false
        factors[j,j]=sqrt(pivot)
        for i in j+1:n
            value=matrix[i,j]
            for k in 1:j-1
                value-=factors[i,k]*factors[j,k]
            end
            factors[i,j]=value/factors[j,j]
        end
    end
    return true
end

"""Check intrinsic second order for an isolated planar root in ambient three-space."""
function interval_second_order(graph,planar_centers,multipliers,::Type{T}) where {T<:ArbReal}
    safety=AngularSearch.IntervalSafety
    centers=vcat(planar_centers,fill(T(0),1,graph.n))
    A=interval_contact_tangent(graph,centers)
    pivots,inverse=verified_column_pivots(A,length(graph.edges))
    pivots===nothing && return Dict("status"=>"unresolved_contact_rank")
    free=setdiff(collect(1:3graph.n),pivots)
    K=fill(T(0),3graph.n,length(free))
    for (j,column) in enumerate(free)
        K[column,j]=T(1)
    end
    K[pivots,:].=-(inverse*A[:,free])
    rigid=interval_rigid_motions(centers)
    rigid_rows,_=verified_column_pivots(transpose(rigid[free,:]),6)
    rigid_rows===nothing && return Dict("status"=>"unresolved_rigid_rank",
        "contact_rank"=>length(graph.edges))
    internal=setdiff(collect(1:length(free)),rigid_rows)
    B=K[:,internal]
    H=interval_lagrangian_hessian(graph,multipliers,T)
    restricted=transpose(B)*H*B
    symmetric=[(restricted[i,j]+restricted[j,i])/T(2) for i in axes(restricted,1),j in axes(restricted,2)]
    dimension=length(internal)
    values=Dict{String,Any}("contact_rank"=>length(graph.edges),
        "internal_dimension"=>dimension,
        "restricted_hessian"=>[[safety.interval_record(symmetric[i,j]) for j in 1:dimension]
            for i in 1:dimension])
    if dimension==0
        values["status"]="rolling_rigid"
        return values
    end
    numerical=Float64.(midpoint.(symmetric))
    if all(isfinite,numerical)
        spectral=eigen(Symmetric(numerical))
        for index in sortperm(spectral.values)
            direction=T.(spectral.vectors[:,index])
            curvature=dot(direction,symmetric*direction)
            if upperbound(curvature)<0
                values["status"]="negative_direction"
                values["direction"]=safety.interval_record.(direction)
                values["curvature"]=safety.interval_record(curvature)
                return values
            end
        end
    end
    values["status"]=interval_positive_definite(symmetric) ? "positive_definite" : "inconclusive"
    return values
end
