export isoblock_component

"""
    isoblock_component(lc::AbstractComplex, mvf::CellSubsets, S::Cells,
                       A::Cells=Int[]; [weight=:cells])

Determine the part of an isolating block which is connected to a set of
cells.

The input argument `lc` contains the Lefschetz complex, and `mvf`
describes the multivector field. The set `S` has to be an isolating
block, i.e., it has to be locally closed and a union of multivectors,
and an `ArgumentError` is thrown otherwise. Two cells of `S` are
connected if one is a facet of the other, or if they lie in the same
multivector. Every union of components of an isolating block is again
an isolating block.

The function returns the union of the components which meet `A`, as a
sorted `Vector{Int}`. If `A` is empty, then it returns the heaviest
component for the given `weight` (as in [`largest_isoblock`](@ref)),
where ties are broken by the smallest cell index. Applied to the result
of `largest_isoblock`, this is a heuristic for a large connected block.
"""
function isoblock_component(lc::AbstractComplex, mvf::AbstractVector,
                            S::AbstractVector, A::AbstractVector=Int[];
                            weight=:cells)
    #
    # Determine the components of an isolating block which meet A
    #
    fname = "isoblock_component"
    n = lc.ncells
    mvs, mvid = isoblock_partition(lc, isoblock_cellsubsets(lc, mvf, fname), fname)
    inS = isoblock_indicator(n, isoblock_cells(lc, S, fname))
    AI  = isoblock_cells(lc, A, fname)

    # Check the input

    if !all(c -> inS[c], AI)
        throw(ArgumentError(fname * ": The set A has to be contained in S"))
    end
    if isempty(S)
        return Vector{Int}()
    end
    if !isoblock_is_compatible(inS, mvs) ||
       !lefschetz_is_locally_closed(lc, findall(inS))
        throw(ArgumentError(fname * ": The set S has to be an isolating block, " *
                            "i.e., locally closed and a union of multivectors"))
    end

    # Union-find over the facet incidences and the multivectors in S

    facets = lc.boundary.columns::Vector{Vector{Int}}
    parent = collect(1:n)

    function root(x)
        while parent[x] != x
            parent[x] = parent[parent[x]]
            x = parent[x]
        end
        return x
    end

    function link!(a, b)
        ra = root(a)
        rb = root(b)
        if ra != rb
            parent[max(ra, rb)] = min(ra, rb)
        end
    end

    for c in 1:n
        inS[c] || continue
        for f in facets[c]
            if inS[f]
                link!(c, f)
            end
        end
        mv = mvs[mvid[c]]
        if mv[1] != c
            link!(mv[1], c)
        end
    end

    # Select the components

    if isempty(AI)
        wr = isoblock_raw_weights(lc, weight, fname)
        cw = zeros(n)
        for c in 1:n
            if inS[c]
                cw[root(c)] += wr[c]
            end
        end
        roots = [r for r in 1:n if inS[r] && (root(r) == r)]
        best  = argmax(r -> (cw[r], -r), roots)
        keep  = Set(best)
    else
        keep = Set(root(c) for c in AI)
    end

    # Return the result

    return [c for c in 1:n if inS[c] && (root(c) in keep)]
end
