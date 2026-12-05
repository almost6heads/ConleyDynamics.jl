#
# Internal helper functions for isolating blocks: Greedy augmentation
# of a feasible set by whole multivectors
#

struct IsoblockScratch
    #
    # Work space of the augmentation. The vectors seen1 and seen2 hold
    # stamps for the candidate search and for the reachability tests,
    # and stamp contains the current stamp.
    #
    seen1::Vector{Int}
    seen2::Vector{Int}
    stamp::Base.RefValue{Int}
    cand::Vector{Int}
    stack::Vector{Int}
end

function IsoblockScratch(n::Int)
    #
    # Create the work space for a complex with n cells
    #
    return IsoblockScratch(zeros(Int, n), zeros(Int, n), Ref(0),
                           Vector{Int}(), Vector{Int}())
end

function isoblock_reaches_set(sc::IsoblockScratch, adj::Vector{Vector{Int}},
                              y::Int, inS::BitVector)
    #
    # Check whether a nontrivial walk along adj from y hits the set S
    #
    sc.stamp[] += 1
    st = sc.stamp[]
    stack = sc.stack
    empty!(stack)
    push!(stack, y)
    while !isempty(stack)
        c = pop!(stack)
        for d in adj[c]
            if inS[d]
                return true
            end
            if sc.seen2[d] != st
                sc.seen2[d] = st
                push!(stack, d)
            end
        end
    end
    return false
end

function isoblock_blocking_cell(sc::IsoblockScratch, down::Vector{Vector{Int}},
                                up::Vector{Vector{Int}}, mv::Vector{Int}, S::BitVector)
    #
    # The set S already contains the multivector mv. Return a cell y
    # outside S with cells of S strictly below and strictly above it,
    # or 0 if S is locally closed. Since S without mv is locally closed,
    # such a cell y lies strictly above or strictly below mv.
    #
    cand = sc.cand
    empty!(cand)

    # Collect all cells strictly above and strictly below mv

    for adj in (up, down)
        sc.stamp[] += 1
        st = sc.stamp[]
        k = length(cand) + 1
        for c in mv
            for d in adj[c]
                if sc.seen1[d] != st
                    sc.seen1[d] = st
                    push!(cand, d)
                end
            end
        end
        while k <= length(cand)
            c = cand[k]
            k += 1
            for d in adj[c]
                if sc.seen1[d] != st
                    sc.seen1[d] = st
                    push!(cand, d)
                end
            end
        end
    end

    # Find a candidate outside S between two cells of S

    for y in cand
        S[y] && continue
        if isoblock_reaches_set(sc, down, y, S) && isoblock_reaches_set(sc, up, y, S)
            return y
        end
    end
    return 0
end

function isoblock_augment(lc::AbstractComplex, mvs::Vector{Vector{Int}},
                          S0::BitVector, forbidden::BitVector, w::Vector{Int};
                          rng::Union{Nothing,AbstractRNG}=nothing)
    #
    # Augment a feasible set greedily by whole multivectors
    #
    # The multivectors which are disjoint from forbidden are added, the
    # heaviest first, or in a random order if rng is given, as long as
    # the set stays locally closed. The initial set S0 has to be locally
    # closed and V-compatible. A multivector which cannot be added has a
    # blocking cell y outside the set. It stays blocked as long as y is
    # outside the set, since the set only grows, and it is therefore
    # only tested again after y has been added.
    #
    down = lc.boundary.columns::Vector{Vector{Int}}
    up   = lc.boundary.rows::Vector{Vector{Int}}
    n    = lc.ncells
    nmv  = length(mvs)
    S    = copy(S0)
    sc   = IsoblockScratch(n)

    # Order the multivectors. The sort is stable, so that ties are
    # broken by the multivector index.

    if rng === nothing
        mvw   = [sum(w[c] for c in mv) for mv in mvs]
        order = sortperm(mvw; rev=true, alg=MergeSort)
    else
        order = randperm(rng, nmv)
    end
    rank = invperm(order)

    # The queue contains the ranks of the candidate multivectors.
    # A sorted vector is a heap.

    heap = Vector{Int}()
    for k in 1:nmv
        S[mvs[k][1]] && continue
        any(c -> forbidden[c], mvs[k]) && continue
        push!(heap, rank[k])
    end
    sort!(heap)

    # Waiting lists of the multivectors which are blocked by a cell

    whead = zeros(Int, n)
    wnext = zeros(Int, nmv)

    while !isempty(heap)
        k  = order[isoblock_heappop!(heap)]
        mv = mvs[k]
        S[mv[1]] && continue
        S[mv] .= true
        y = isoblock_blocking_cell(sc, down, up, mv, S)
        if y == 0

            # The multivector stays, so release the multivectors
            # which wait for one of its cells

            for c in mv
                j = whead[c]
                whead[c] = 0
                while j != 0
                    if !S[mvs[j][1]]
                        isoblock_heappush!(heap, rank[j])
                    end
                    jnext = wnext[j]
                    wnext[j] = 0
                    j = jnext
                end
            end
        else

            # The multivector is removed again, and it waits for y

            S[mv] .= false
            wnext[k] = whead[y]
            whead[y] = k
        end
    end

    return S
end

function isoblock_heappush!(h::Vector{Int}, x::Int)
    #
    # Insert x into the binary min-heap h
    #
    push!(h, x)
    k = length(h)
    while k > 1
        p = k >> 1
        if h[p] <= h[k]
            break
        end
        h[p], h[k] = h[k], h[p]
        k = p
    end
    return h
end

function isoblock_heappop!(h::Vector{Int})
    #
    # Remove and return the smallest element of the binary min-heap h
    #
    top   = h[1]
    hlast = pop!(h)
    if !isempty(h)
        h[1] = hlast
        k = 1
        m = length(h)
        while true
            l = 2*k
            r = l + 1
            s = k
            if (l <= m) && (h[l] < h[s])
                s = l
            end
            if (r <= m) && (h[r] < h[s])
                s = r
            end
            if s == k
                break
            end
            h[k], h[s] = h[s], h[k]
            k = s
        end
    end
    return top
end
