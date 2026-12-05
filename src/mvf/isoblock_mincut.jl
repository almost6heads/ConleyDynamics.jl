#
# Internal helper functions for isolating blocks: Minimum cuts
#
# A subset S of a finite poset is convex if and only if S = K \ D for
# two down-sets D ⊆ K. With indicator variables for K and D all
# constraints are implications, and maximizing w(K) - w(D) is a
# maximum-weight closure problem, which is solved by one minimum cut.
#

function isoblock_csr(nnodes::Int, from::Vector{Int}, to::Vector{Int})
    #
    # Create compressed adjacency lists: The targets of the
    # node u are given by adj[ptr[u]:ptr[u+1]-1]
    #
    ptr = zeros(Int, nnodes+1)
    for u in from
        ptr[u] += 1
    end
    acc = 1
    for u in 1:nnodes
        d = ptr[u]
        ptr[u] = acc
        acc += d
    end
    ptr[nnodes+1] = acc

    pos = ptr[1:nnodes]
    adj = Vector{Int}(undef, length(from))
    for k in 1:length(from)
        adj[pos[from[k]]] = to[k]
        pos[from[k]] += 1
    end
    return ptr, adj
end

function isoblock_propagate!(fix::Vector{Int8}, val::Int8, ptr::Vector{Int},
                             adj::Vector{Int}, seeds::Vector{Int})
    #
    # Give all nodes which are reachable from the seeds the value val.
    # Return false if one of them has the opposite value already.
    #
    stack = Vector{Int}()
    for u in seeds
        if fix[u] == -val
            return false
        end
        if fix[u] == 0
            fix[u] = val
            push!(stack, u)
        end
    end
    while !isempty(stack)
        u = pop!(stack)
        for k in ptr[u]:ptr[u+1]-1
            v = adj[k]
            if fix[v] == -val
                return false
            end
            if fix[v] == 0
                fix[v] = val
                push!(stack, v)
            end
        end
    end
    return true
end

function isoblock_max_convex(n::Int, hi::Vector{Int}, lo::Vector{Int},
                             w::Vector{Int}, forced::BitVector, forbidden::BitVector)
    #
    # Find a maximum-weight convex subset of a poset with n elements
    #
    # The relations lo[k] < hi[k] generate the order, and the transitive
    # closure is not needed. The weights w are nonnegative integers. The
    # elements in forced have to be in the set, the ones in forbidden
    # cannot be. The function returns (S, value) with S::BitVector, or
    # nothing if no convex set satisfies the constraints.
    #
    # The values fixed by forced are propagated along the implications
    # first, which also decides feasibility. The remaining variables form
    # a closure problem without infinite capacities at the source and the
    # sink, which is solved by one maximum flow.
    #
    if !all(>=(0), w)
        throw(ArgumentError("isoblock_max_convex: The weights have to be nonnegative"))
    end
    if sum(Float64, w; init=0.0) >= 2.0^60
        throw(ArgumentError("isoblock_max_convex: The sum of the weights is too large"))
    end
    if any(forced .& forbidden)
        return nothing
    end

    # Implications u => v between the variables k_p = p and d_p = n+p,
    # which encode D ⊆ K, that K and D are down-sets, and k_p => d_p for
    # every forbidden element p

    m    = 2 * length(hi) + n + count(forbidden)
    from = Vector{Int}(undef, m)
    to   = Vector{Int}(undef, m)
    j = 0
    for p in 1:n
        j += 1
        from[j] = n + p
        to[j]   = p
        if forbidden[p]
            j += 1
            from[j] = p
            to[j]   = n + p
        end
    end
    for k in 1:length(hi)
        j += 1
        from[j] = hi[k]
        to[j]   = lo[k]
        j += 1
        from[j] = n + hi[k]
        to[j]   = n + lo[k]
    end

    # A forced element p has k_p = 1 and d_p = 0. The value 1 propagates
    # forward along the implications, the value 0 backward.

    fix = zeros(Int8, 2*n)
    fptr, fadj = isoblock_csr(2*n, from, to)
    bptr, badj = isoblock_csr(2*n, to, from)
    fp = findall(forced)
    if !isoblock_propagate!(fix, Int8(1), fptr, fadj, fp)
        return nothing
    end
    if !isoblock_propagate!(fix, Int8(-1), bptr, badj, fp .+ n)
        return nothing
    end

    # Create the network on the free variables. A node on the source
    # side of the minimum cut gets the value 1.

    free = findall(==(0), fix)
    nf   = length(free)
    if nf > 0
        node = zeros(Int, 2*n)
        node[free] = 1:nf
        s   = nf + 1
        t   = nf + 2
        big = 1 + sum(w)
        tl  = Vector{Int}()
        hd  = Vector{Int}()
        cp  = Vector{Int}()
        sizehint!(tl, m+nf)
        sizehint!(hd, m+nf)
        sizehint!(cp, m+nf)

        # One gains w_p if k_p = 1, and one loses w_p if d_p = 1

        for v in free
            p = v <= n ? v : v - n
            w[p] > 0 || continue
            if v <= n
                push!(tl, s)
                push!(hd, node[v])
            else
                push!(tl, node[v])
                push!(hd, t)
            end
            push!(cp, w[p])
        end

        # The implications have infinite capacity

        for k in 1:m
            if (node[from[k]] > 0) && (node[to[k]] > 0)
                push!(tl, node[from[k]])
                push!(hd, node[to[k]])
                push!(cp, big)
            end
        end

        net = IsoblockFlowNetwork(nf+2, tl, hd, cp)
        isoblock_maxflow!(net, s, t)
        side = isoblock_sink_side(net, t)
        for k in 1:nf
            fix[free[k]] = side[k] ? Int8(-1) : Int8(1)
        end
    end

    # Return the set K \ D and its weight

    S = falses(n)
    for p in 1:n
        S[p] = (fix[p] == 1) && (fix[n+p] != 1)
    end
    return S, sum(w[S]; init=0)
end

function isoblock_facet_relations(lc::AbstractComplex)
    #
    # Return the generating relations lo[k] < hi[k] of the face
    # order, i.e., all pairs of a cell and one of its facets
    #
    facets = lc.boundary.columns::Vector{Vector{Int}}
    m  = sum(length, facets; init=0)
    hi = Vector{Int}(undef, m)
    lo = Vector{Int}(undef, m)
    j = 0
    for c in 1:lc.ncells
        for f in facets[c]
            j += 1
            hi[j] = c
            lo[j] = f
        end
    end
    return hi, lo
end

function isoblock_largest_trivial(lc::AbstractComplex, A::Vector{Int}, B::Vector{Int},
                                  w::Vector{Int}=ones(Int, lc.ncells))
    #
    # Find the largest locally closed set which contains A and avoids B,
    # i.e., the largest isolating block of the trivial multivector field.
    # The function returns (S, value) with S as sorted cell indices, or
    # nothing if the problem is infeasible.
    #
    hi, lo = isoblock_facet_relations(lc)
    res = isoblock_max_convex(lc.ncells, hi, lo, w,
                              isoblock_indicator(lc.ncells, A),
                              isoblock_indicator(lc.ncells, B))
    if res === nothing
        return nothing
    end
    return findall(res[1]), res[2]
end

function isoblock_restricted(lc::AbstractComplex, mvs::Vector{Vector{Int}},
                             forced::BitVector, forbidden::BitVector,
                             w::Vector{Int})
    #
    # Solve the restricted problem, i.e., find a largest convex set for
    # the order ≤_V generated by the face relation and the multivectors.
    # The result is locally closed and V-compatible. The function returns
    # (S, value) with S::BitVector, or nothing if it is infeasible.
    #
    n = lc.ncells

    # Strongly connected components of the multivector flow graph,
    # in which the cells of a multivector form a directed cycle

    nxt = zeros(Int, n)
    for mv in mvs
        lmv = length(mv)
        lmv > 1 || continue
        for k in 1:lmv
            nxt[mv[k]] = mv[mod1(k+1, lmv)]
        end
    end
    facets = lc.boundary.columns::Vector{Vector{Int}}
    comp, ncomp = isoblock_scc(facets, nxt)

    # Generating relations of the quotient poset. Duplicate relations
    # are kept, since parallel arcs do not change the minimum cut.

    hi = Vector{Int}()
    lo = Vector{Int}()
    sizehint!(hi, n)
    sizehint!(lo, n)
    for c in 1:n
        for f in facets[c]
            if comp[c] != comp[f]
                push!(hi, comp[c])
                push!(lo, comp[f])
            end
        end
    end

    # Weights and constraints of the components

    wcomp = zeros(Int, ncomp)
    fcomp = falses(ncomp)
    bcomp = falses(ncomp)
    for c in 1:n
        wcomp[comp[c]] += w[c]
        if forced[c]
            fcomp[comp[c]] = true
        end
        if forbidden[c]
            bcomp[comp[c]] = true
        end
    end

    # Solve the problem on the quotient and lift the result

    res = isoblock_max_convex(ncomp, hi, lo, wcomp, fcomp, bcomp)
    if res === nothing
        return nothing
    end
    S = BitVector([res[1][comp[c]] for c in 1:n])
    return S, res[2]
end
