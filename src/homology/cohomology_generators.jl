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
a subcomplex.

This method computes generators of the cohomology of the Lefschetz
complex given by the locally closed subset `subc` of the ambient
Lefschetz complex `lc`. The cells in `subc` can be given by indices
or by labels. As in the first method, the function returns a vector
`gens` of sparse matrices, where `gens[k+1]` contains the cocycles in
dimension `k` as its columns. The rows are indexed by all cells of
`lc`, and the cocycles are supported in `subc`. If `subc` is the
difference of two closed sets `K` and `L` with `L ⊂ K`, then these
are generators of the relative cohomology of the pair `(K,L)`. In
particular, for an isolated invariant set `subc` of a multivector
field, they are cocycles which generate its cohomological Conley
index. An error is raised if `subc` is not locally closed.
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

"""
    cohomology_generators(lc::AbstractComplex, subc::Cells, subc0::Cells;
                          [algorithm::String="morse"])

Compute generators of the relative cohomology of a Lefschetz complex
with respect to a pair of closed subcomplexes.

This method computes generators of the relative cohomology of the
pair `(cl(subc), cl(subc0))`. The cells in `subc` and `subc0` can be
given by indices or by labels, and an error is raised if `cl(subc0)`
is not a subset of `cl(subc)`. The function returns a vector `gens`
of sparse matrices, where `gens[k+1]` contains the cocycles in
dimension `k` as its columns. The rows are indexed by all cells of
`lc`, and the cocycles are supported in the locally closed set
`cl(subc) \\ cl(subc0)`.
"""
function cohomology_generators(lc::AbstractComplex, subc::Cells, subc0::Cells;
                               algorithm::String="morse")
    #
    # Compute generators of the relative cohomology of a pair
    #
    fname = "cohomology_generators"

    # Convert the cells to index form

    if subc isa Vector{Int}
        subcI = subc
    else
        subcI = convert_cells(lc, subc)
    end

    if subc0 isa Vector{Int}
        subc0I = subc0
    else
        subc0I = convert_cells(lc, subc0)
    end

    # Compute and return the generators

    gens = hgen_pair_generators(lc, subcI, subc0I, algorithm, true, fname)
    return gens
end
