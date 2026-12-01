function exact_kernel(matrix)
    work=copy(matrix)
    rows,columns=size(work)
    pivots=Int[]
    pivot_row=1
    for column in 1:columns
        pivot_row>rows && break
        chosen=findfirst(i->!iszero(work[i,column]),pivot_row:rows)
        chosen===nothing && continue
        selected=pivot_row+chosen-1
        work[pivot_row,:],work[selected,:]=copy(work[selected,:]),copy(work[pivot_row,:])
        work[pivot_row,:]./=work[pivot_row,column]
        for i in 1:rows
            i==pivot_row && continue
            factor=work[i,column]
            iszero(factor) || (work[i,:].-=factor.*work[pivot_row,:])
        end
        push!(pivots,column)
        pivot_row+=1
    end
    free=setdiff(collect(1:columns),pivots)
    zero_value=QQBarField()(0)
    basis=fill(zero_value,columns,length(free))
    for (j,column) in enumerate(free)
        basis[column,j]=1
        for (i,pivot) in enumerate(pivots)
            basis[pivot,j]=-work[i,column]
        end
    end
    all(iszero,matrix*basis) || error("Exact tangent kernel check failed")
    return basis,length(pivots)
end

function contact_tangent_matrix(graph,X)
    zero_value=QQBarField()(0)
    matrix=fill(zero_value,length(graph.edges),3graph.n)
    for (row,edge) in enumerate(graph.edges),axis in 1:3
        difference=X[axis,edge.src]-X[axis,edge.dst]
        matrix[row,3(edge.src-1)+axis]=difference
        matrix[row,3(edge.dst-1)+axis]=-difference
    end
    return matrix
end

function rigid_motion_matrix(X)
    n=size(X,2)
    result=fill(QQBarField()(0),3n,6)
    for i in 1:n
        x,y,z=X[:,i]
        a=3(i-1)
        result[a+1,1]=1;result[a+2,2]=1;result[a+3,3]=1
        result[a+2,4]=-z;result[a+3,4]=y
        result[a+1,5]=z;result[a+3,5]=-x
        result[a+1,6]=-y;result[a+2,6]=x
    end
    return result
end

function exact_lagrangian_hessian(graph,lambdas)
    n=graph.n
    zero_value=QQBarField()(0)
    scalar=[(i==j ? one(zero_value) : zero_value)-one(zero_value)/n for i in 1:n,j in 1:n]
    for (k,edge) in enumerate(graph.edges)
        u,v=edge.src,edge.dst
        scalar[u,u]-=lambdas[k];scalar[v,v]-=lambdas[k]
        scalar[u,v]+=lambdas[k];scalar[v,u]+=lambdas[k]
    end
    result=fill(zero_value,3n,3n)
    for i in 1:n,j in 1:n,axis in 1:3
        result[3(i-1)+axis,3(j-1)+axis]=scalar[i,j]
    end
    return result
end

function negative_quadratic_direction(matrix)
    n=size(matrix,1)
    n==0 && return nothing
    zero_value=QQBarField()(0)
    for i in 1:n
        if matrix[i,i]<0
            direction=fill(zero_value,n)
            direction[i]=1
            return direction
        end
    end
    for i in 1:n,j in 1:n
        if i!=j && iszero(matrix[i,i]) && !iszero(matrix[i,j])
            direction=fill(zero_value,n)
            direction[i]=1
            direction[j]=-matrix[i,j]/(matrix[j,j]+1)
            return direction
        end
    end
    pivot=findfirst(i->matrix[i,i]>0,1:n)
    pivot===nothing && return nothing
    remaining=[i for i in 1:n if i!=pivot]
    coupling=matrix[remaining,pivot]
    schur=matrix[remaining,remaining]-coupling*transpose(coupling)/matrix[pivot,pivot]
    reduced=negative_quadratic_direction(schur)
    reduced===nothing && return nothing
    direction=fill(zero_value,n)
    direction[remaining]=reduced
    direction[pivot]=-sum(matrix[pivot,remaining].*reduced)/matrix[pivot,pivot]
    return direction
end

"""Classify the exact intrinsic Hessian on the smooth contact locus."""
function exact_second_order(graph,X,lambdas)
    A=contact_tangent_matrix(graph,X)
    tangent,rank_A=exact_kernel(A)
    rank_A==length(graph.edges) || return Dict("status"=>"unresolved_contact_rank","contact_rank"=>rank_A)
    rigid=rigid_motion_matrix(X)
    all(iszero,A*rigid) || error("Rigid motions are not contact tangent")
    internal,combined_rank=exact_kernel(vcat(A,transpose(rigid)))
    combined_rank==rank_A+6 || return Dict("status"=>"unresolved_rigid_rank","contact_rank"=>rank_A)
    H=exact_lagrangian_hessian(graph,lambdas)
    restricted=transpose(internal)*H*internal
    restricted==transpose(restricted) || error("Restricted Hessian symmetry failed")
    dimension=size(restricted,1)
    checks=Dict{String,Any}[]
    negative=nothing
    for order in 1:dimension,indices in subsets(dimension,order)
        determinant=small_det(restricted[indices,indices])
        push!(checks,Dict("indices"=>indices,"value"=>algebraic_record(determinant)))
        if determinant<0 && negative===nothing
            negative=length(checks)
        end
    end
    result=Dict("status"=>dimension==0 ? "rolling_rigid" :
        negative===nothing ? "nonnegative" : "negative_direction",
        "contact_rank"=>rank_A,"internal_dimension"=>dimension,
        "principal_minors"=>checks,"negative_minor_index"=>negative===nothing ? 0 : negative)
    if negative!==nothing
        direction=negative_quadratic_direction(restricted)
        direction===nothing && error("Negative principal minor lacks a tangent direction")
        curvature=sum(direction[i]*restricted[i,j]*direction[j] for i in 1:dimension,j in 1:dimension)
        curvature<0 || error("Exact second-order direction is not negative")
        result["internal_direction"]=algebraic_record.(direction)
        result["curvature"]=algebraic_record(curvature)
    end
    return result
end
