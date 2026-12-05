export invariant_part

"""
    invariant_part(lc::AbstractComplex, mvf::CellSubsets, S::Cells)

Determine the invariant part of a set of cells for a multivector field.

The input argument `lc` contains the Lefschetz complex, and `mvf`
describes the multivector field. As usual, `mvf` only lists the
nontrivial multivectors. The invariant part of the set `S` consists of
all cells of `S` which lie on an essential solution in `S`. These are
the cells which can be reached from a recurrent component of the
multivector flow inside `S`, and from which a recurrent component can
be reached. A strongly connected component is recurrent if it meets at
least two multivectors, or if it lies in a single critical multivector,
i.e., in one with nonzero Conley index. The set `S` does not have to be
locally closed or a union of multivectors.

The function returns the invariant part as a sorted `Vector{Int}`.
"""
function invariant_part(lc::AbstractComplex, mvf::AbstractVector, S::AbstractVector)
    #
    # Determine the invariant part of a set of cells
    #
    fname  = "invariant_part"
    n      = lc.ncells
    mvs, mvid = isoblock_partition(lc, isoblock_cellsubsets(lc, mvf, fname), fname)
    inS    = isoblock_indicator(n, isoblock_cells(lc, S, fname))
    facets = lc.boundary.columns::Vector{Vector{Int}}

    # Multivector flow inside S: There is an arc from c to every face of
    # c in S, and the cells of a multivector which lie in S form a
    # directed cycle. Cells outside S are isolated. Faces and not only
    # facets are needed, since the flow can jump from a cell to any of
    # its faces, and the facets in between may lie outside S. If S is
    # locally closed, the facets in S suffice, since every cell between
    # two cells of S lies in S.

    Slc   = isoblock_is_lc(lc, inS)
    down  = [Vector{Int}() for _ in 1:n]
    mark  = zeros(Int, n)
    stack = Vector{Int}()
    for c in 1:n
        inS[c] || continue
        if Slc
            down[c] = Int[f for f in facets[c] if inS[f]]
        else
            empty!(stack)
            push!(stack, c)
            mark[c] = c
            while !isempty(stack)
                x = pop!(stack)
                for f in facets[x]
                    mark[f] == c && continue
                    mark[f] = c
                    push!(stack, f)
                    if inS[f]
                        push!(down[c], f)
                    end
                end
            end
        end
    end

    nxt = zeros(Int, n)
    for mv in mvs
        mvS = [c for c in mv if inS[c]]
        lmv = length(mvS)
        lmv > 1 || continue
        for k in 1:lmv
            nxt[mvS[k]] = mvS[mod1(k+1, lmv)]
        end
    end

    comp, ncomp = isoblock_scc(down, nxt)

    # Determine the recurrent components. A component within one
    # multivector is recurrent if and only if the multivector is
    # critical, and criticality is a property of the whole multivector,
    # not of its part in S. Singletons are always critical.

    members = [Vector{Int}() for _ in 1:ncomp]
    for c in 1:n
        if inS[c]
            push!(members[comp[c]], c)
        end
    end

    rec  = falses(ncomp)
    crit = Dict{Int,Bool}()
    for k in 1:ncomp
        cells = members[k]
        isempty(cells) && continue
        id = mvid[cells[1]]
        if any(c -> mvid[c] != id, cells)
            rec[k] = true
        elseif length(mvs[id]) == 1
            rec[k] = true
        else
            if !haskey(crit, id)
                crit[id] = sum(conley_index(lc, mvs[id])) > 0
            end
            rec[k] = crit[id]
        end
    end

    # Find the cells which are reachable from a recurrent component,
    # and from which a recurrent component can be reached

    succ = [Vector{Int}() for _ in 1:n]
    pred = [Vector{Int}() for _ in 1:n]
    for c in 1:n
        succ[c] = copy(down[c])
        if nxt[c] > 0
            push!(succ[c], nxt[c])
        end
        for d in succ[c]
            push!(pred[d], c)
        end
    end
    seeds = [c for c in 1:n if inS[c] && rec[comp[c]]]
    fw = isoblock_reach(succ, seeds)
    bw = isoblock_reach(pred, seeds)

    # Return the result

    return findall(fw .& bw .& inS)
end
