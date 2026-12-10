export relative_cohomology_generators

"""
    relative_cohomology_generators(lc::AbstractComplex, subc::Cells;
                                   [algorithm::String="morse"])

Compute generators of the relative cohomology of a Lefschetz complex
with respect to a closed subcomplex.

The input argument `lc` contains the Lefschetz complex, and the
closed subcomplex is the closure `cl(subc)` of the cells in `subc`,
which can be given by indices or by labels. The function computes
generators of the relative cohomology of the pair `(lc, cl(subc))`.
Since the computations are performed over a field, the corresponding
Betti numbers agree with the ones given by the method
`relative_homology(lc, subc)`. The function returns a vector `gens` of
sparse matrices, where `gens[k+1]` contains the cocycles in dimension
`k` as its columns. The rows are indexed by all cells of `lc`, and
the cocycles are supported in the open set `lc \\ cl(subc)`. The
optional argument `algorithm` selects the algorithm as in
[`cohomology_generators`](@ref).

Note that this differs from the method `cohomology_generators(lc, subc)`,
which computes generators of the cohomology of the locally closed set
`subc` itself.

# Examples
```jldoctest
julia> sc = create_simplicial_complex(["a","b","c"], [["a","b","c"]]);

julia> gens = relative_cohomology_generators(sc, ["ab","ac","bc"]);

julia> println([g.ncol for g in gens])
[0, 0, 1]

julia> println(sc.labels[sparse_get_nz_column(gens[3], 1)])
["abc"]

julia> bnd = ["a","b","c","ab","ac","bc"];

julia> println([g.ncol for g in cohomology_generators(sc, bnd)])
[1, 1, 0]
```
"""
function relative_cohomology_generators(lc::AbstractComplex, subc::Cells;
                                        algorithm::String="morse")
    #
    # Compute generators of the relative cohomology of a Lefschetz complex
    #
    fname = "relative_cohomology_generators"

    # Convert the cells to index form

    if subc isa Vector{Int}
        subcI = subc
    else
        subcI = convert_cells(lc, subc)
    end

    # Compute and return the generators

    allcells = Vector{Int}(1:lc.ncells)
    gens = hgen_pair_generators(lc, allcells, subcI, algorithm, true, fname)
    return gens
end

"""
    relative_cohomology_generators(lc::AbstractComplex, subc::Cells,
                                   subc0::Cells; [algorithm::String="morse"])

Compute generators of the relative cohomology of a Lefschetz complex
with respect to a pair of closed subcomplexes.

This method computes generators of the relative cohomology of the pair
`(cl(subc), cl(subc0))`, whose Betti numbers agree with the ones
given by the method `relative_homology(lc, subc, subc0)`. The cells in
`subc` and `subc0` can be given by indices or by labels, and an error
is raised if `cl(subc0)` is not a subset of `cl(subc)`. The function
returns a vector `gens` of sparse matrices, where `gens[k+1]`
contains the cocycles in dimension `k` as its columns. The rows are
indexed by all cells of `lc`, and the cocycles are supported in the
locally closed set `cl(subc) \\ cl(subc0)`.
"""
function relative_cohomology_generators(lc::AbstractComplex, subc::Cells,
                                        subc0::Cells;
                                        algorithm::String="morse")
    #
    # Compute generators of the relative cohomology of a pair
    #
    fname = "relative_cohomology_generators"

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
