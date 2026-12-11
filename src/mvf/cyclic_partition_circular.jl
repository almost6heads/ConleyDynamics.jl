export cyclic_partition_circular

"""
    labels, param = cyclic_partition_circular(lc::AbstractComplex,
                        mvf::Vector{Vector{Int}}, C::Vector{Int},
                        theta::Vector{Float64}, p::Int; out=nothing,
                        offset::Real=0.0)

Split a set of multivectors into `p` sectors of a circular coordinate.

The input argument `lc` contains the Lefschetz complex, and the
multivector field `mvf` has to contain all multivectors, including the
singletons, see `mvf_with_singletons`. The vector `C` contains the
indices of the multivectors of a set `U`, usually a Morse set with the
Conley index of a periodic orbit, and `theta` contains circular
coordinates with values in `[0,1)` for all cells of the closure of `U`,
as computed by [`circular_coordinates`](@ref) from a generator of the
first cohomology of this closure. Cells outside the closure can have
the value `NaN`.

Every multivector `mvf[C[k]]` is assigned the circular mean `param[k]`
of the coordinates of its vertices. The orientation of the circle is
chosen in the direction of the flow. For every edge of the multivector
digraph within `C`, the increment of the parameter along the edge is
its difference modulo one, taken in `(-1/2,1/2]`. If the sum of these
increments is negative, the parameter is replaced by `-param` modulo
one, so that the parameter increases on average along the edges. The
multivector digraph can be passed as `out` if it has been computed
with `mvf_digraph` already.

The circle is divided into `p` sectors of length `1/p`, and the sector
with the number `j` contains the parameters `x` for which `x + offset`
lies in `[(j-1)/p, j/p)` modulo one. The optional argument `offset`
rotates the sectors. This matters mostly for `p = 3`, where a single
edge of the digraph which turns backward across the start of a sector
already violates hypothesis (C4).

The function returns two vectors of the same length as `C`. The entry
`labels[k]` is the number between `1` and `p` of the sector which
contains `param[k]`, i.e., the labels can be passed to
`check_cyclic_conditions`. The vector `param` contains the oriented
parameters in `[0,1)`, which can be passed to `cyclic_local_cycles` and
`cyclic_nonwinding_cycles`.
"""
function cyclic_partition_circular(lc::AbstractComplex, mvf::Vector{Vector{Int}},
                                   C::Vector{Int}, theta::Vector{Float64}, p::Int;
                                   out=nothing, offset::Real=0.0)
    #
    # Split a set of multivectors into sectors of a circular coordinate
    #
    fname = "cyclic_partition_circular"

    # Check the input

    if p < 1
        throw(ArgumentError(fname * ": The number of sectors has to be positive"))
    end
    if length(theta) != lc.ncells
        throw(ArgumentError(fname * ": The vector theta has to contain one " *
                            "value for every cell"))
    end
    if out === nothing
        out, _, _ = mvf_digraph(lc, mvf)
    elseif length(out) != length(mvf)
        throw(ArgumentError(fname * ": The digraph out does not belong to " *
                            "the multivector field"))
    end

    # Compute the circular mean of the coordinates of the vertices of
    # every multivector

    nC    = length(C)
    param = zeros(nC)
    for k in 1:nC
        vertices = lefschetz_skeleton(lc, mvf[C[k]], 0)
        cs = 0.0
        sn = 0.0
        for v in vertices
            if isnan(theta[v])
                throw(ArgumentError(fname * ": The vector theta has to be " *
                                    "defined on the closure of the multivectors"))
            end
            cs += cospi(2.0 * theta[v])
            sn += sinpi(2.0 * theta[v])
        end
        param[k] = circ_mod1(atan(sn, cs) / (2.0 * pi))
    end

    # Orient the parameter in the direction of the edges of the digraph

    pos = Dict{Int,Int}()
    for k in 1:nC
        pos[C[k]] = k
    end

    total = 0.0
    for k in 1:nC
        for w in out[C[k]]
            m = get(pos, w, 0)
            m == 0 && continue
            total += cyclic_increment(param[k], param[m])
        end
    end
    if total < 0.0
        for k in 1:nC
            param[k] = circ_mod1(-param[k])
        end
    end

    # Determine the sectors

    labels = zeros(Int, nC)
    for k in 1:nC
        x = circ_mod1(param[k] + Float64(offset))
        labels[k] = 1 + min(p - 1, floor(Int, x * p))
    end

    # Return the results

    return labels, param
end

function cyclic_increment(a::Float64, b::Float64)
    #
    # Determine the increment from a to b on the circle R/Z, as the
    # representative of b - a modulo one in the interval (-1/2,1/2]
    #
    d = mod(b - a, 1.0)
    if d > 0.5
        d = d - 1.0
    end
    return d
end
