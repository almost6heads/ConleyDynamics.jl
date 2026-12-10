export cyclic_nonwinding_cycles

"""
    cycles = cyclic_nonwinding_cycles(out::Vector{Vector{Int}}, C::Vector{Int},
                                      param::Vector{<:Real}; sheets::Int=2)

Find the cycles of a digraph which do not wind around a circular
parameter.

The adjacency lists `out` describe a digraph, for example the multivector
digraph from `mvf_digraph`, `C` is a set of its vertices, and `param[k]`
is a parameter in `[0,1)` of the vertex `C[k]`, for example as computed
by [`cyclic_partition_circular`](@ref). The increment of the parameter
along an edge is the difference of its values modulo one, taken in
`(-1/2,1/2]`, and the winding number of a cycle in the digraph is the
sum of these increments, which is an integer. A cycle along which the
parameter advances, such as the cycles of the multivector digraph which
follow a periodic orbit, has winding number one or larger.

The function finds the cycles with winding number zero. For this, it
lifts the digraph restricted to `C` to the cover with `sheets` sheets,
in which the vertex `C[k]` on the sheet `s` has the height
`s + param[k]` for `s = 0, ..., sheets-1`, and in which an edge raises
the height by the increment of the parameter. Edges which leave the
cover are dropped. Every cycle of the cover projects to a cycle in the
digraph with winding number zero, and conversely every such cycle whose
lifted heights span an interval of length less than `sheets - 1`
appears in the cover. The strongly connected components of the cover
with more than one vertex are projected to `C`, and projections which
share a vertex are combined.

The function returns the vector `cycles` of the resulting sets, as in
`cyclic_local_cycles`: Every set is a sorted vector of vertices of the
digraph, i.e., of elements of `C` such as multivector indices, and not
of positions in `C`. The sets are pairwise disjoint and sorted by their
smallest vertex, and the result is empty if there is no cycle with
winding number zero. If the subcollections are the sectors of the
parameter, as in `cyclic_partition_circular`, and if the increments
along such a cycle are smaller than `1/p` in absolute value, then the
cycle violates hypothesis (C4) of `check_cyclic_conditions`, unless at
least one of its multivectors has its mouth in the mouth of `U`. If
such a cycle is an artifact of the mesh, the union of its multivectors can be passed to
`create_strong_mvf` as a merge set. In contrast to `cyclic_local_cycles`,
no window length has to be chosen, and every cycle found by
`cyclic_local_cycles` with a window shorter than `1/2` is also found
here.

Cycles with a negative winding number, i.e., cycles which run once or
more around the whole circle against the direction of the parameter, do
not close in the cover and are therefore not found. Such a cycle also
violates hypothesis (C4), since a path along it reaches the
subcollection `C_{i+2}` before `C_{i+1}`, so that it is still detected
by `check_cyclic_conditions`. It is not a local artifact of the mesh,
and merging it is not a sensible remedy.
"""
function cyclic_nonwinding_cycles(out::Vector{Vector{Int}}, C::Vector{Int},
                                  param::Vector{<:Real};
                                  sheets::Int=2)
    #
    # Find the cycles of a digraph which do not wind around a parameter
    #
    fname = "cyclic_nonwinding_cycles"

    # Check the input

    if length(param) != length(C)
        throw(ArgumentError(fname * ": The vectors param and C must have " *
                            "the same length"))
    end
    if sheets < 2
        throw(ArgumentError(fname * ": The number of sheets has to be at least 2"))
    end

    # Map the vertices of C to their positions

    nC  = length(C)
    pos = Dict{Int,Int}()
    for k in 1:nC
        pos[C[k]] = k
    end

    # Build the cover. The vertex C[k] on the sheet s has the index
    # k + nC * s, and an edge from C[k] to C[m] changes the sheet by
    # the integer part of the lifted height param[k] + increment

    g = Graphs.SimpleDiGraph(nC * sheets)
    for k in 1:nC
        pk = Float64(param[k])
        for w in out[C[k]]
            m = get(pos, w, 0)
            m == 0 && continue
            pm    = Float64(param[m])
            shift = round(Int, pk + cyclic_increment(pk, pm) - pm)
            for s in 0:(sheets - 1)
                t = s + shift
                (0 <= t < sheets) || continue
                Graphs.add_edge!(g, k + nC * s, m + nC * t)
            end
        end
    end

    # Project the nontrivial strongly connected components to C, and
    # combine the projections which share a vertex

    owner = zeros(Int, nC)
    sets  = Vector{Vector{Int}}()
    for comp in Graphs.strongly_connected_components(g)
        length(comp) > 1 || continue
        verts = unique([mod1(j, nC) for j in comp])
        hits  = unique([owner[k] for k in verts if owner[k] != 0])
        if isempty(hits)
            push!(sets, verts)
            target = length(sets)
        else
            target = hits[1]
            append!(sets[target], verts)
            for h in hits[2:end]
                append!(sets[target], sets[h])
                empty!(sets[h])
            end
        end
        for k in sets[target]
            owner[k] = target
        end
    end

    # Return the components as sorted vertex sets, sorted by their
    # smallest vertex

    cycles = [sort(unique(C[S])) for S in sets if !isempty(S)]
    return sort(cycles, by=first)
end
