export homology_generators

"""
    homology_generators(lc::AbstractComplex; [algorithm::String="morse"])

Compute generators of the homology of a Lefschetz complex.

The input argument `lc` contains the Lefschetz complex, and the
computations are performed over the field associated with its
boundary matrix. The function returns a vector `gens` of sparse
matrices, where `gens[k+1]` contains the generators in dimension `k`
as its columns. The rows of these matrices are indexed by the cells
of `lc`, i.e., every column is a cycle of the complex, and the
homology classes of the columns of `gens[k+1]` form a basis of the
homology in dimension `k`. In particular, the number of columns of
`gens[k+1]` is the Betti number in dimension `k`. The generators are
not unique, and the function makes no attempt to find generators
with small support.

The optional argument `algorithm` selects one of two algorithms:

* `algorithm = "morse"` reduces the complex by iterated Morse matchings,
  computes generators of the final Morse complex, and lifts them to
  the complex via the chain equivalences of Harker, Mischaikow, Mrozek,
  Nanda (FoCM, 2014),
* `algorithm = "matrix"` uses the standard reduction algorithm on the
  full boundary matrix, and keeps track of the basis matrix.

By default, the function uses the Morse reduction algorithm `morse`,
which is considerably faster and uses less memory for large complexes.

# Examples
```jldoctest
julia> sc = simplicial_torus(2);

julia> gens = homology_generators(sc);

julia> println([g.ncol for g in gens])
[1, 2, 1]

julia> println(sparse_is_zero(sc.boundary * gens[2]))
true
```
"""
function homology_generators(lc::AbstractComplex; algorithm::String="morse")
    #
    # Compute generators of the homology of a Lefschetz complex
    #
    fname = "homology_generators"

    # Compute and return the generators

    gens = hgen_complex_generators(lc, algorithm, false, fname)
    return gens
end

"""
    homology_generators(lc::AbstractComplex, subc::Cells;
                        [algorithm::String="morse"])

Compute generators of the homology of a Lefschetz complex, given as a
subcomplex.

This method computes generators of the homology of the Lefschetz
complex given by the locally closed subset `subc` of the ambient
Lefschetz complex `lc`, as in the corresponding method of
[`homology`](@ref). The cells in `subc` can be given by indices or by
labels. As in the first method, the function returns a vector `gens`
of sparse matrices, where `gens[k+1]` contains the generators in
dimension `k` as its columns. The rows are indexed by all cells of
`lc`, and the generators are supported in `subc`. If `subc` is the
difference of two closed sets `K` and `L` with `L ⊂ K`, then these
are generators of the relative homology of the pair `(K,L)`. An error
is raised if `subc` is not locally closed.
"""
function homology_generators(lc::AbstractComplex, subc::Cells;
                             algorithm::String="morse")
    #
    # Compute generators of the homology of a Lefschetz subcomplex
    #
    fname = "homology_generators"

    # Convert the cells to index form

    if subc isa Vector{Int}
        subcI = subc
    else
        subcI = convert_cells(lc, subc)
    end

    # Compute and return the generators

    gens = hgen_subcomplex_generators(lc, subcI, algorithm, false, fname)
    return gens
end

"""
    homology_generators(lc::AbstractComplex, subc::Cells, subc0::Cells;
                        [algorithm::String="morse"])

Compute generators of the relative homology of a Lefschetz complex
with respect to a pair of closed subcomplexes.

This method computes generators of the relative homology of the pair
`(cl(subc), cl(subc0))`, as in the corresponding method of
[`relative_homology`](@ref). The cells in `subc` and `subc0` can be
given by indices or by labels, and an error is raised if `cl(subc0)`
is not a subset of `cl(subc)`. The function returns a vector `gens`
of sparse matrices, where `gens[k+1]` contains the generators in
dimension `k` as its columns. The rows are indexed by all cells of
`lc`, and the generators are relative cycles which are supported in
the locally closed set `cl(subc) \\ cl(subc0)`.
"""
function homology_generators(lc::AbstractComplex, subc::Cells, subc0::Cells;
                             algorithm::String="morse")
    #
    # Compute generators of the relative homology of a pair
    #
    fname = "homology_generators"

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

    gens = hgen_pair_generators(lc, subcI, subc0I, algorithm, false, fname)
    return gens
end
