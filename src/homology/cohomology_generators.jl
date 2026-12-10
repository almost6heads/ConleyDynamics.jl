export cohomology_generators

"""
    cohomology_generators(lc::AbstractComplex; [algorithm::String="morse"])

Compute generators of the cohomology of a Lefschetz complex.

The input argument `lc` contains the Lefschetz complex, and the
computations are performed over the field associated with its
boundary matrix. A `k`-cochain assigns a field element to every
`k`-cell, and its coboundary is given by the transpose of the boundary
matrix. A cochain is a cocycle if its coboundary vanishes. The
function returns a vector `gens` of sparse matrices, where `gens[k+1]`
contains the cocycles in dimension `k` as its columns. The rows of
these matrices are indexed by the cells of `lc`, and the cohomology
classes of the columns of `gens[k+1]` form a basis of the cohomology
in dimension `k`. Over a field, the cohomology and the homology have
the same dimensions, and the number of columns of `gens[k+1]` is
therefore the Betti number in dimension `k`.

The cohomology of `lc` is the homology of the dual complex, whose
boundary matrix is the transpose of the boundary matrix of `lc`, with
the order of the cells reversed. The function computes generators of
the homology of the dual complex. The optional argument `algorithm`
selects one of two algorithms, as in [`homology_generators`](@ref):

* `algorithm = "morse"` reduces the dual complex by iterated Morse
  matchings, and lifts the generators of the final Morse complex,
* `algorithm = "matrix"` uses the standard reduction algorithm on the
  full coboundary matrix.

By default, the function uses the Morse reduction algorithm `morse`.

# Examples
```jldoctest
julia> sc = simplicial_torus(2);

julia> cgens = cohomology_generators(sc);

julia> println([g.ncol for g in cgens])
[1, 2, 1]

julia> println(sparse_is_zero(sparse_transpose(sc.boundary) * cgens[2]))
true

julia> rp2 = simplicial_projective_plane(2);

julia> println([g.ncol for g in cohomology_generators(rp2)])
[1, 1, 1]

julia> rp0 = simplicial_projective_plane(0);

julia> println([g.ncol for g in cohomology_generators(rp0)])
[1, 0, 0]
```
"""
function cohomology_generators(lc::AbstractComplex; algorithm::String="morse")
    #
    # Compute generators of the cohomology of a Lefschetz complex
    #
    fname = "cohomology_generators"

    # Compute and return the generators

    gens = hgen_complex_generators(lc, algorithm, true, fname)
    return gens
end

"""
    cohomology_generators(lc::AbstractComplex, subc::Cells;
                          [algorithm::String="morse"])

Compute generators of the cohomology of a Lefschetz complex, given as
a locally closed subset of an ambient Lefschetz complex.

This method computes generators of the cohomology of the Lefschetz
complex given by the locally closed subset `subc` of the ambient
Lefschetz complex `lc`. Note that this is the cohomology of `subc`
itself, with the coboundary operator of `lc` restricted to `subc`. It
is not the relative cohomology of `lc` with respect to `subc`, which
can be computed with [`relative_cohomology_generators`](@ref). If
`subc` is closed, then the method returns generators of the
cohomology of the subcomplex `subc`. In general, the cohomology of
`subc` is isomorphic to the relative cohomology of the pair
`(cl(subc), mo(subc))`, where `mo(subc) = cl(subc) \\ subc` denotes
the mouth. In particular, for an isolated invariant set `subc` of a
multivector field, the generators are cocycles which generate its
cohomological Conley index.

The cells in `subc` can be given by indices or by labels. As in the
first method, the function returns a vector `gens` of sparse
matrices, where `gens[k+1]` contains the cocycles in dimension `k` as
its columns. The rows are indexed by all cells of `lc`, and the
cocycles are supported in `subc`. An error is raised if `subc` is not
locally closed.
"""
function cohomology_generators(lc::AbstractComplex, subc::Cells;
                               algorithm::String="morse")
    #
    # Compute generators of the cohomology of a Lefschetz subcomplex
    #
    fname = "cohomology_generators"

    # Convert the cells to index form

    if subc isa Vector{Int}
        subcI = subc
    else
        subcI = convert_cells(lc, subc)
    end

    # Compute and return the generators

    gens = hgen_subcomplex_generators(lc, subcI, algorithm, true, fname)
    return gens
end
