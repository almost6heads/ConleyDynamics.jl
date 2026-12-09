export persistent_homology

"""
    persistent_homology(lc::AbstractComplex, filtration::Vector{Int};
                        [algorithm::String])

Compute the persistent homology of a Lefschetz complex filtration over
the field associated with the Lefschetz complex boundary matrix.

The function returns the two values
* `phsingles::Vector{Vector{Int}}`
* `phpairs::Vector{Vector{Tuple{Int,Int}}}`
It assumes that the order given by the filtration values is admissible,
i.e., the permuted boundary matrix is strictly upper triangular. The
function returns the starting filtration values for infinite length
persistence intervals in `phsingles`, and the birth- and death-filtration
values for finite length persistence intervals in `phpairs`. Both lists
are sorted in every dimension, so that the result does not depend on
the algorithm. It is
possible to invoke the persistent homology computation with one of
three different algorithms, by passing the optional
argument `algorithm::String`:

* `algorithm = "matrix"` selects the standard matrix algorithm,
  as for example described in the book by Edelsbrunner and Harer,
* `algorithm = "morse"` selects an algorithm based on Morse
  reductions,
* `algorithm = "pmorse"` selects a parallelized algorithm based
  on Morse reductions.

By default, the function uses the Morse reduction algorithm `morse`.
All algorithms return the same persistence intervals. For filtrations
of large complexes, such as sublevel set filtrations or filtrations with
a single level, the algorithm `morse` is usually faster than `matrix`,
but it needs about twice as much memory. The algorithm `matrix` can be
faster if the filtration values of neighboring cells are unrelated, for
example for random filtration values.
"""
function persistent_homology(lc::AbstractComplex, filtration::Vector{Int};
                             algorithm::String="morse")
    #
    # Compute the persistent homology of a Lefschetz complex filtration
    #
    fname = "persistent_homology"

    # Select the method of choice

    if uppercase(algorithm) == "MATRIX"
        phsingles, phpairs = ph_matrix_reduce(lc, filtration)
    elseif uppercase(algorithm) == "MORSE"
        phsingles, phpairs = ph_morse_reduce(lc, filtration)
    elseif uppercase(algorithm) == "PMORSE"
        phsingles, phpairs = ph_morse_reduce(lc, filtration, parallel=true)
    else
        throw(ArgumentError(fname * ": Unknown algorithm " * algorithm))
    end

    # Sort the intervals and return the results

    for k in 1:length(phsingles)
        sort!(phsingles[k])
    end
    for k in 1:length(phpairs)
        sort!(phpairs[k])
    end
    return phsingles, phpairs
end

