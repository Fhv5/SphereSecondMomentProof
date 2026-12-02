function algebraic_record(value)
    ring,t = polynomial_ring(QQ,"t")
    polynomial = minpoly(ring,value)
    balls = ArbField(128)
    real_roots = sort(filter(isreal,roots(QQBarField(),polynomial)))
    index = findfirst(==(value),real_roots)
    index===nothing && error("Real embedding was not found among its polynomial roots")
    return Dict("minimal_polynomial"=>string(polynomial),"real_root_index"=>index,"enclosure"=>string(balls(value)))
end

function admissible_distances(system,point)
    problem = system.problem
    field = QQBarField()
    distances = [field(4) for _ in problem.pairs]
    for (i,j) in enumerate(problem.free)
        distances[j] = point[i]
        distances[j]>4 || return nothing
    end
    B = gram_matrix(problem.graph.n,problem.pairs,distances)
    for k in 1:size(B,1), I in subsets(size(B,1),k)
        small_det(B[I,I])>=0 || return nothing
    end
    r = system.branch.rank
    any(I -> small_det(B[I,I])>0,subsets(size(B,1),r)) || return nothing
    all(I -> iszero(small_det(B[I,I])),subsets(size(B,1),r+1)) || return nothing
    if !isempty(system.branch.pivot)
        small_det(B[system.branch.pivot,system.branch.pivot])>0 || return nothing
    end
    return distances,B
end

function configuration(B,r)
    field = QQBarField()
    I = first(filter(I -> small_det(B[I,I])>0,subsets(size(B,1),r)))
    L = [field(0) for _ in 1:r, _ in 1:r]
    for i in 1:r, j in 1:i
        value = B[I[i],I[j]]-sum((L[i,k]*L[j,k] for k in 1:j-1);init=field(0))
        L[i,j] = i==j ? sqrt(value) : value/L[j,j]
    end
    X = [field(0) for _ in 1:3, _ in 1:size(B,1)+1]
    for j in axes(B,2), i in 1:r
        X[i,j+1]=(B[I[i],j]-sum((L[i,k]*X[k,j+1] for k in 1:i-1);init=field(0)))/L[i,i]
    end
    for i in 1:3
        center = sum(X[i,:])/size(X,2)
        X[i,:] .-= center
    end
    return X
end

function physical_multipliers(graph,X)
    field = QQBarField()
    m = length(graph.edges)
    A = [field(0) for _ in 1:3graph.n, _ in 1:m+1]
    for (j,e) in enumerate(graph.edges), a in 1:3
        value = X[a,e.src]-X[a,e.dst]
        A[3(e.src-1)+a,j] = value
        A[3(e.dst-1)+a,j] = -value
    end
    A[:,end] = vec(X)
    row = 1
    pivots = Int[]
    for column in 1:m
        selected = findfirst(i -> !iszero(A[i,column]),row:size(A,1))
        selected === nothing && continue
        pivot = row+selected-1
        A[row,:],A[pivot,:] = copy(A[pivot,:]),copy(A[row,:])
        A[row,:] ./= A[row,column]
        for i in axes(A,1)
            i==row && continue
            factor = A[i,column]
            iszero(factor) || (A[i,:] .-= factor.*A[row,:])
        end
        push!(pivots,column); row+=1
    end
    any(i -> all(iszero,A[i,1:m]) && !iszero(A[i,end]),axes(A,1)) && return :inconsistent,QQBarFieldElem[],Vector{QQBarFieldElem}[]
    particular = [field(0) for _ in 1:m]
    for (i,j) in enumerate(pivots)
        particular[j] = A[i,end]
    end
    directions = Vector{QQBarFieldElem}[]
    for column in setdiff(1:m,pivots)
        vector = [field(0) for _ in 1:m]; vector[column]=1
        for (i,j) in enumerate(pivots)
            vector[j]=-A[i,column]
        end
        push!(directions,vector)
    end
    return isempty(directions) ? :unique : :affine,particular,directions
end

function check_equilibrium(graph,X,lambdas)
    residual = copy(X)
    for (i,e) in enumerate(graph.edges), a in 1:3
        term = lambdas[i]*(X[a,e.src]-X[a,e.dst])
        residual[a,e.src]-=term; residual[a,e.dst]+=term
    end
    all(iszero,residual) || error("Physical multiplier equilibrium failed")
    return nothing
end

function check_configuration(graph,pairs,distances,X,lambdas)
    all(iszero,sum(X;dims=2)) || error("Configuration is not centered")
    lookup=Dict(pair=>i for (i,pair) in enumerate(pairs))
    all(e -> distances[lookup[(e.src,e.dst)]]==4,graph.edges) || error("Declared contact distance failed")
    for (i,(u,v)) in enumerate(pairs)
        sum((X[a,u]-X[a,v])^2 for a in 1:3)==distances[i] || error("Distance reconstruction failed")
    end
    check_equilibrium(graph,X,lambdas)
    sum(x^2 for x in X)/2 == sum(distances)/(2graph.n) || error("Moment identity failed")
    return nothing
end

function canonical_distances(problem,distances)
    adjacency = contact_adjacency(problem.graph)
    lookup = Dict(pair=>i for (i,pair) in enumerate(problem.pairs))
    permutations = GraphInput._graph_permutations(problem.graph.n)
    keys = [Tuple(distances[lookup[minmax(p[i],p[j])]] for (i,j) in problem.pairs)
        for p in permutations if adjacency[p,p]==adjacency]
    return minimum(keys)
end
