export largest_isoblock, IsoblockDetails

"""
    IsoblockDetails

Details of the computation in [`largest_isoblock`](@ref), which are
returned together with the block when the keyword `details=true` is
given. The fields are
* `value`: The weight of the block, in the units of the weight criterion.
* `upper`: An upper bound for the weight of any feasible set.
* `status::Symbol`: One of `:optimal`, `:bounded`, or `:infeasible`.

For `:optimal` the block is optimal (for integer weights exactly, and
for all other weights with respect to the rounded weights). For
`:bounded` the optimum lies between `value` and `upper`. For
`:infeasible` the block is empty, and both `value` and `upper` are zero.
"""
struct IsoblockDetails{T<:Real}
    value::T
    upper::T
    status::Symbol
    function IsoblockDetails(value::T, upper::T, status::Symbol) where {T<:Real}
        if !(status in (:optimal, :bounded, :infeasible))
            throw(ArgumentError("IsoblockDetails: Unknown status :$status"))
        end
        return new{T}(value, upper, status)
    end
end

function Base.show(io::IO, d::IsoblockDetails)
    print(io, "IsoblockDetails(status=:", d.status, ", value=", d.value,
          ", upper=", d.upper, ")")
end

function Base.show(io::IO, ::MIME"text/plain", d::IsoblockDetails)
    println(io, "IsoblockDetails")
    println(io, "  status: ", d.status)
    print(io, "  value:  ", d.value, "  (upper bound ", d.upper, ")")
end

"""
    largest_isoblock(lc::AbstractComplex, mvf::CellSubsets,
                     A::Cells, B::Cells=Int[];
                     [weight=:cells, restarts=0, rng=Xoshiro(1),
                     details=false])

Find a large isolating block of a multivector field, which contains the
cells in `A` and avoids the cells in `B`.

The input argument `lc` contains the Lefschetz complex, and `mvf`
describes the multivector field. As in the other functions of the
package, `mvf` only lists the nontrivial multivectors. The cells in
`A` have to be contained in the block, and the cells in `B` have to
be avoided. Both can be given by indices or by labels, and `A` may be
empty. An isolating block is a set `N` such that every path `x, y, z`
of the multivector field with `x` and `z` in `N` also has `y` in `N`.
These are exactly the locally closed sets which are unions of
multivectors, see Dey, Lipinski, Soriano-Trigueros (Found. Comput.
Math., 2026), Proposition 4.3.

The function returns the cells of the block as a sorted vector of cell
indices. With `details=true` it returns the tuple `(S, details)`, where
`details` is an [`IsoblockDetails`](@ref) object with the weight of the
block, an upper bound for the optimum, and the status. The problem is
infeasible exactly if the multivectors which every block containing
`A` has to contain meet `B`, and in this case the returned block is
empty. Since every feasible block contains `A`, an empty block for a
nonempty set `A` always means that the problem is infeasible, and for
an empty set `A` the problem is always feasible.

The weight of the block is maximized. The `weight` criterion is one of
* `:cells` (default): The number of cells.
* `:measure`: The length, area, or volume of the cells of top
  dimension, which needs a `EuclideanComplex`.
* A vector with one nonnegative entry per cell, or a function of the
  cell index.
Weights which are not integers are scaled to integers. If some cells
have weight zero, then ties are broken in favor of blocks with more cells.

The method is exact for the trivial multivector field. In general, the
returned block is feasible, and `details.upper` is an upper bound for
the optimum, so the block is optimal if `details.value == details.upper`.

The block is found by adding whole multivectors greedily, the heaviest
first, to two starting sets. With `restarts=k` the greedy step is
repeated `k` more times with random orders, and the best block is kept.
This often finds a better block for small and medium complexes, and it
never returns a worse one. Each restart costs about as much as one
greedy step, which is about a quarter of the total time for large
complexes. The restarts stop as soon as the block is optimal. The
random orders are drawn from `rng`, and the default generator with a
fixed seed makes the result reproducible.
"""
function largest_isoblock(lc::AbstractComplex, mvf::AbstractVector,
                          A::AbstractVector, B::AbstractVector=Int[];
                          weight=:cells, restarts::Integer=0,
                          rng::AbstractRNG=Xoshiro(1), details::Bool=false)
    #
    # Find a large isolating block which contains A and avoids B
    #
    # This is a thin wrapper, so that a literal details keyword
    # determines the return type
    #
    if restarts < 0
        throw(ArgumentError("largest_isoblock: The number of restarts " *
                            "has to be nonnegative"))
    end
    S, d = isoblock_compute(lc, mvf, A, B, weight, Int(restarts), rng)
    return details ? (S, d) : S
end

function isoblock_compute(lc::AbstractComplex, mvf::AbstractVector,
                          A::AbstractVector, B::AbstractVector, weight,
                          restarts::Int, rng::AbstractRNG)
    #
    # Compute the isolating block and the details of the computation
    #
    # The steps are the V-hull of A, the relaxed problem for the upper
    # bound, the restricted problem, and the greedy augmentation
    #
    fname = "largest_isoblock"
    n = lc.ncells

    # Convert the input and determine the integer weights

    wr = isoblock_raw_weights(lc, weight, fname)
    w, w0, scale, K = isoblock_weights(wr)
    report(x) = scale == 1.0 ? x : round(x / scale; sigdigits=12)
    mvs, mvid = isoblock_partition(lc, isoblock_cellsubsets(lc, mvf, fname), fname)
    Aind = isoblock_indicator(n, isoblock_cells(lc, A, fname))
    Bind = isoblock_saturate(isoblock_indicator(n, isoblock_cells(lc, B, fname)), mvs)

    # Feasibility is decided by the V-hull of A

    H = isoblock_vhull(lc, mvs, mvid, Aind)
    if any(H .& Bind)
        z = report(0)
        return Vector{Int}(), IsoblockDetails(z, z, :infeasible)
    end

    # Upper bound by the relaxed problem, with the forced set H

    hi, lo = isoblock_facet_relations(lc)
    Sup, upcomb = isoblock_max_convex(n, hi, lo, w, H, Bind)
    upval = upcomb ÷ K

    if isoblock_is_compatible(Sup, mvs)

        # The relaxed solution is an isolating block, hence optimal

        S = Sup
    else

        # Lower bound: Augment both the solution of the restricted
        # problem and the hull, and keep the better result

        lorest = isoblock_restricted(lc, mvs, H, Bind, w)
        if (lorest === nothing) || (lorest[1] == H)
            starts = [H]
        else
            starts = [H, lorest[1]]
        end
        S = isoblock_augment(lc, mvs, starts[1], Bind, w)
        best = sum(w[S])
        if length(starts) == 2
            S2 = isoblock_augment(lc, mvs, starts[2], Bind, w)
            v2 = sum(w[S2])
            if v2 > best
                S = S2
                best = v2
            end
        end

        # The restarts use random orders and alternate between
        # the two starting sets. They stop once S is optimal.

        for k in 1:restarts
            if sum(w0[S]) == upval
                break
            end
            S2 = isoblock_augment(lc, mvs, starts[mod1(k, length(starts))], Bind, w;
                                  rng=rng)
            v2 = sum(w[S2])
            if v2 > best
                S = S2
                best = v2
            end
        end
    end

    # Return the results

    val = sum(w0[S])
    status = val == upval ? :optimal : :bounded
    return findall(S), IsoblockDetails(report(val), report(upval), status)
end
