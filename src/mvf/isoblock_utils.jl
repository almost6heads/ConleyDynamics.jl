#
# Internal helper functions for isolating blocks: Cell sets,
# multivector partitions, hulls, and strongly connected components
#

function isoblock_cells(lc::AbstractComplex, cells::AbstractVector, fname::String)
    #
    # Convert a list of cells to index form. Besides the types in Cells,
    # empty vectors of any type, such as [], and ranges are accepted.
    # Indices are checked to be in range. Vectors of Bool are rejected,
    # since they would otherwise be read as the indices 1 and 0.
    #
    if isempty(cells)
        return Vector{Int}()
    end
    if any(c -> c isa Bool, cells)
        throw(ArgumentError(fname * ": Cells have to be given by indices " *
                            "or by labels, not by a Bool vector"))
    end
    if all(c -> c isa Integer, cells)
        for c in cells
            if !(1 <= c <= lc.ncells)
                throw(ArgumentError(fname * ": Cell index $c out of range"))
            end
        end
        return Vector{Int}(cells)
    end
    if all(c -> c isa AbstractString, cells)
        for c in cells
            if !haskey(lc.indices, c)
                throw(ArgumentError(fname * ": Unknown cell label \"$c\""))
            end
        end
        return convert_cells(lc, Vector{String}(cells))
    end
    throw(ArgumentError(fname * ": Cells have to be given by indices or by labels"))
end

function isoblock_cellsubsets(lc::AbstractComplex, sets::AbstractVector, fname::String)
    #
    # Convert a list of cell subsets to index form
    #
    return Vector{Int}[isoblock_cells(lc, set, fname) for set in sets]
end

function isoblock_indicator(ncells::Int, cells::Vector{Int})
    #
    # Return the indicator vector of a set of cells
    #
    ind = falses(ncells)
    for c in cells
        if !(1 <= c <= ncells)
            throw(ArgumentError("isoblock_indicator: Cell index $c out of range"))
        end
        ind[c] = true
    end
    return ind
end

function isoblock_partition(lc::AbstractComplex, mvf::Vector{Vector{Int}},
                            fname::String)
    #
    # Complete the list of nontrivial multivectors by all singletons.
    # The function returns the multivectors mvs and the multivector
    # index mvid of every cell. The multivectors have to be disjoint
    # and locally closed. The name fname of the calling function is
    # used in the error messages.
    #
    n    = lc.ncells
    mvid = zeros(Int, n)
    mvs  = Vector{Vector{Int}}()

    # Collect the nontrivial multivectors and check that they are disjoint

    for mv in mvf
        mvu = unique(mv)
        isempty(mvu) && continue
        id = length(mvs) + 1
        for c in mvu
            if !(1 <= c <= n)
                throw(ArgumentError(fname * ": Multivector cell $c " *
                                    "out of range"))
            end
            if mvid[c] != 0
                throw(ArgumentError(fname * ": The multivectors " *
                                    "overlap in cell $c"))
            end
            mvid[c] = id
        end
        push!(mvs, sort(mvu))
    end

    # Check that the multivectors are locally closed, and add the singletons

    isoblock_check_lc(lc, mvs, mvid, fname)
    for c in 1:n
        if mvid[c] == 0
            push!(mvs, [c])
            mvid[c] = length(mvs)
        end
    end

    return mvs, mvid
end

function isoblock_check_lc(lc::AbstractComplex, mvs::Vector{Vector{Int}},
                           mvid::Vector{Int}, fname::String)
    #
    # Check that all multivectors are locally closed. A multivector is
    # locally closed if and only if no cell outside of it lies strictly
    # between two of its cells. Such a cell lies below a cell of the
    # multivector, and it therefore suffices to search downward from the
    # multivector, through cells outside of it, for one of its cells.
    #
    facets = lc.boundary.columns::Vector{Vector{Int}}
    seen   = zeros(Int, lc.ncells)
    stack  = Vector{Int}()
    for id in 1:length(mvs)
        mv = mvs[id]
        length(mv) > 1 || continue
        empty!(stack)
        for c in mv
            for f in facets[c]
                if (mvid[f] != id) && (seen[f] != id)
                    seen[f] = id
                    push!(stack, f)
                end
            end
        end
        while !isempty(stack)
            c = pop!(stack)
            for f in facets[c]
                if mvid[f] == id
                    throw(ArgumentError(fname * ": The multivector " *
                                        "$(mv) is not locally closed"))
                end
                if seen[f] != id
                    seen[f] = id
                    push!(stack, f)
                end
            end
        end
    end
    return nothing
end

function isoblock_is_lc(lc::AbstractComplex, inS::BitVector)
    #
    # Check whether a set S is locally closed. A cell outside S which
    # lies strictly between two cells of S lies below a cell of S, so
    # search downward from S through cells outside S for a cell of S.
    #
    facets = lc.boundary.columns::Vector{Vector{Int}}
    seen   = falses(length(inS))
    stack  = Vector{Int}()
    for c in findall(inS)
        for f in facets[c]
            if !inS[f] && !seen[f]
                seen[f] = true
                push!(stack, f)
            end
        end
    end
    while !isempty(stack)
        x = pop!(stack)
        for f in facets[x]
            if inS[f]
                return false
            end
            if !seen[f]
                seen[f] = true
                push!(stack, f)
            end
        end
    end
    return true
end

function isoblock_saturate(T::BitVector, mvs::Vector{Vector{Int}})
    #
    # Return the smallest V-compatible superset of T
    #
    S = copy(T)
    for mv in mvs
        if any(c -> T[c], mv)
            S[mv] .= true
        end
    end
    return S
end

function isoblock_is_compatible(S::BitVector, mvs::Vector{Vector{Int}})
    #
    # Check whether S is V-compatible, i.e., a union of multivectors
    #
    for mv in mvs
        k = count(c -> S[c], mv)
        if (k != 0) && (k != length(mv))
            return false
        end
    end
    return true
end

function isoblock_vhull(lc::AbstractComplex, mvs::Vector{Vector{Int}},
                        mvid::Vector{Int}, A::BitVector)
    #
    # Determine the smallest locally closed and V-compatible set which
    # contains A. This set is the closure of A under two rules: Add the
    # multivector of a cell, and add every cell in cl(S) ∩ op(S). The
    # marks for cl(S) and op(S) are extended incrementally, so that
    # every cell is visited at most once in each direction.
    #
    n    = lc.ncells
    down = lc.boundary.columns::Vector{Vector{Int}}
    up   = lc.boundary.rows::Vector{Vector{Int}}
    S    = falses(n)
    cl   = falses(n)
    op   = falses(n)
    todo = Vector{Int}()
    walk = Vector{Int}()

    # Add the multivectors of the cells in A

    function addmv!(c)
        for d in mvs[mvid[c]]
            if !S[d]
                S[d] = true
                push!(todo, d)
            end
        end
    end

    for c in findall(A)
        addmv!(c)
    end

    # Process the added cells, downward for the closure,
    # and upward for the open hull

    while !isempty(todo)
        c = pop!(todo)
        for (mark, other, adj) in ((cl, op, down), (op, cl, up))
            mark[c] && continue
            mark[c] = true
            push!(walk, c)
            while !isempty(walk)
                x = pop!(walk)
                if other[x] && !S[x]
                    addmv!(x)
                end
                for y in adj[x]
                    if !mark[y]
                        mark[y] = true
                        push!(walk, y)
                    end
                end
            end
        end
    end

    return S
end

function isoblock_scc(down::Vector{Vector{Int}}, nxt::Vector{Int})
    #
    # Determine the strongly connected components of the digraph with the
    # arcs c -> f for all f in down[c], and c -> nxt[c] if nxt[c] > 0.
    # This is an iterative version of Tarjan's algorithm, which avoids
    # deep recursion. The function returns the component of every vertex
    # and the number of components.
    #
    n       = length(down)
    index   = zeros(Int, n)
    low     = zeros(Int, n)
    onstack = falses(n)
    comp    = zeros(Int, n)
    edgeptr = zeros(Int, n)
    stack   = Vector{Int}()
    calls   = Vector{Int}()
    idx     = 0
    ncomp   = 0

    for root in 1:n
        index[root] == 0 || continue
        idx += 1
        index[root] = idx
        low[root]   = idx
        push!(stack, root)
        onstack[root] = true
        push!(calls, root)

        while !isempty(calls)
            v = last(calls)
            edgeptr[v] += 1
            k  = edgeptr[v]
            nf = length(down[v])
            if k > nf + 1

                # All arcs of v are done: v is finished

                pop!(calls)
                if low[v] == index[v]
                    ncomp += 1
                    while true
                        u = pop!(stack)
                        onstack[u] = false
                        comp[u] = ncomp
                        u == v && break
                    end
                end
                if !isempty(calls)
                    p = last(calls)
                    low[p] = min(low[p], low[v])
                end
            else

                # Follow the k-th arc of v

                w = k <= nf ? down[v][k] : nxt[v]
                w == 0 && continue
                if index[w] == 0
                    idx += 1
                    index[w] = idx
                    low[w]   = idx
                    push!(stack, w)
                    onstack[w] = true
                    push!(calls, w)
                elseif onstack[w]
                    low[v] = min(low[v], index[w])
                end
            end
        end
    end

    return comp, ncomp
end

function isoblock_reach(adj::Vector{Vector{Int}}, seeds::Vector{Int})
    #
    # Determine all cells which are reachable from
    # the seeds along adj, including the seeds
    #
    mark  = falses(length(adj))
    stack = Vector{Int}()
    for c in seeds
        if !mark[c]
            mark[c] = true
            push!(stack, c)
        end
    end
    while !isempty(stack)
        c = pop!(stack)
        for d in adj[c]
            if !mark[d]
                mark[d] = true
                push!(stack, d)
            end
        end
    end
    return mark
end
