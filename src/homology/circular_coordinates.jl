export circular_coordinates

"""
    circular_coordinates(lc::AbstractComplex, subc::Cells, alpha::Vector;
                         [weights::Vector{<:Real}=ones(lc.ncells),
                          tol::Real=1e-10])

Compute circular coordinates on a closed subcomplex from a 1-cocycle.

The input argument `lc` contains the Lefschetz complex, and `subc` is a
closed subcomplex, given by indices or by labels. The vector `alpha`
contains a 1-cocycle on `subc`, with one value per cell of `lc`, over
the field of the boundary matrix, for example a column of the matrix
`gens[2]` returned by [`cohomology_generators`](@ref). Only the values
on the edges of `subc` are used.

The cocycle is first lifted to an integral cocycle. Over `GF(p)` with
an odd prime `p`, every value is replaced by its representative in
`(-p/2, p/2]`, and over the rationals the cocycle is multiplied by the
least common multiple of the denominators and divided by the greatest
common divisor of the resulting integers. In the latter case, all
positive multiples of `alpha` give the same circular coordinates, and
the values have to be integers or rationals, not floating point
numbers.
If the result is not a cocycle over the integers, the function raises
an error. This can also happen for a cocycle over `GF(p)` which is
cohomologous to an integral one, for example after adding a coboundary
to a generator, since only the values of the given cocycle are lifted.
The generators computed by [`cohomology_generators`](@ref) usually
pass this test. Then the
function determines the real vertex function `f` for which the
cocycle `alpha + delta f` has the smallest weighted norm, by the
method of conjugate gradients. This harmonic cocycle is cohomologous to
`alpha`, and the circular coordinate of a vertex `v` is `f(v) mod 1`.
Along an integral cycle `z`, these coordinates wind `alpha(z)` times
around the circle, as long as the harmonic cocycle is less than `1/2`
in absolute value on the edges of `z`. The optional argument `weights`
contains positive weights for the edges, indexed by the cells of `lc`,
and `tol` is the relative residual at which the iteration stops. If
the iteration ends before this residual is reached, a warning is
shown.

The function returns a vector `theta` of length `lc.ncells` with values
in `[0,1)`. For the vertices it contains the circular coordinates,
for the other cells of `subc` the circular mean of the coordinates of
their vertices, and for the cells outside of `subc` the value `NaN`.

The boundary of every edge of `subc` has to be of the form `w - v`
for two vertices `v` and `w`, as in simplicial and cubical complexes.
Since the orientations of the edges are lost over `GF(2)`, the boundary
matrix has to be over the rationals or over `GF(p)` with `p` odd.

# Examples
```jldoctest
julia> labels = ["a", "b", "c", "d", "e"];

julia> edges = [["a", "b"], ["b", "c"], ["c", "d"], ["d", "e"], ["a", "e"]];

julia> sc = create_simplicial_complex(labels, edges, p=3);

julia> cgens = cohomology_generators(sc);

julia> println(sc.labels[sparse_get_nz_column(cgens[2], 1)])
["bc"]

julia> theta = circular_coordinates(sc, sparse_get_column(cgens[2], 1));

julia> println(sc.labels)
["a", "b", "c", "d", "e", "ab", "ae", "bc", "cd", "de"]

julia> println(round.(theta, digits=3))
[0.2, 0.4, 0.6, 0.8, 0.0, 0.3, 0.1, 0.5, 0.7, 0.9]
```
"""
function circular_coordinates(lc::AbstractComplex, subc::Vector{Int},
                              alpha::Vector;
                              weights::Vector{<:Real}=ones(lc.ncells),
                              tol::Real=1e-10)
    #
    # Compute circular coordinates on a closed subcomplex from a 1-cocycle
    #
    fname = "circular_coordinates"
    p     = lc.boundary.char

    # Check the input

    if p == 2
        throw(ArgumentError(fname * ": The boundary matrix has to be " *
                            "over the rationals or GF(p) with p odd"))
    end
    if length(alpha) != lc.ncells
        throw(ArgumentError(fname * ": The cochain needs one value " *
                            "per cell"))
    end
    if length(weights) != lc.ncells
        throw(ArgumentError(fname * ": The weights need one value " *
                            "per cell"))
    end
    if !lefschetz_is_closed(lc, subc)
        throw(ArgumentError(fname * ": The subcomplex has to be closed"))
    end
    if p == 0 && !all(x -> x isa Union{Integer,Rational}, alpha)
        throw(ArgumentError(fname * ": Over the rationals the cochain " *
                            "needs integer or rational values"))
    end

    # Determine the edges and the integral cocycle

    subcI = sort(unique(subc))
    verts, vindex, edges, eminus, eplus = circ_edge_lists(lc, subcI, fname)
    alphaZ, scale = circ_integral_cocycle(lc, subcI, alpha, fname)

    edgeweights = Float64.(weights[edges])
    if any(w -> !(w > 0.0), edgeweights)
        throw(ArgumentError(fname * ": The edge weights have to be " *
                            "positive"))
    end

    # Find the harmonic cocycle by conjugate gradients

    f, iter, relres = circ_harmonic_cg(length(verts), eminus, eplus,
                                       edgeweights,
                                       Float64.(alphaZ[edges]),
                                       tol=Float64(tol))
    if !(relres <= tol)
        @warn fname * ": The conjugate gradient iteration stopped after " *
              "$(iter) iterations with the relative residual $(relres)"
    end

    # Extend the coordinates to all cells

    thetav = circ_mod1.(f)
    theta  = circ_cell_means(lc, subcI, vindex, thetav)
    for (m, k) in enumerate(verts)
        theta[k] = thetav[m]
    end

    # Return the results

    return theta
end

function circular_coordinates(lc::AbstractComplex, subc::Vector{String},
                              alpha::Vector;
                              weights::Vector{<:Real}=ones(lc.ncells),
                              tol::Real=1e-10)
    #
    # Compute circular coordinates on a closed subcomplex from a 1-cocycle
    #

    # Convert the subcomplex to index form and compute the coordinates

    subcI = convert_cells(lc, subc)
    return circular_coordinates(lc, subcI, alpha, weights=weights, tol=tol)
end

"""
    circular_coordinates(lc::AbstractComplex, alpha::Vector;
                         [weights::Vector{<:Real}=ones(lc.ncells),
                          tol::Real=1e-10])

Compute circular coordinates on a Lefschetz complex from a 1-cocycle.

This is the method above with `subc` equal to all of `lc`.
"""
function circular_coordinates(lc::AbstractComplex, alpha::Vector;
                              weights::Vector{<:Real}=ones(lc.ncells),
                              tol::Real=1e-10)
    #
    # Compute circular coordinates on a Lefschetz complex from a 1-cocycle
    #

    # Compute the coordinates on the whole complex

    subcI = collect(1:lc.ncells)
    return circular_coordinates(lc, subcI, alpha, weights=weights, tol=tol)
end
