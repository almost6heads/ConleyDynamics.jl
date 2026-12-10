#
# Internal helper functions for homology and cohomology generators:
# Dual matrices, Morse reductions with generator lifting, and the
# assembly of the generator matrices
#
# The Morse reductions follow Harker, Mischaikow, Mrozek, Nanda
# (FoCM, 2014). A matching of the boundary matrix defines the chain
# equivalences psi = pi_A (id + bnd gamma) and phi = (id + gamma bnd) iota_A
# between the complex and its Morse complex, with psi phi = id. Homology
# generators of the Morse complex are lifted to the complex by phi. The
# matching is iterated as in Harker, Mischaikow, Spendlove (JACT, 2021),
# until no further reduction is possible. Cohomology generators are the
# homology generators of the dual complex, whose boundary matrix is the
# transpose of the original one, with the cells in reversed order. This
# is the cochain complex, see Forman (Trans. AMS, 2002), Section 3.
#

function hgen_dual_matrix(bnd::SparseMatrix)
    #
    # Create the coboundary matrix as the boundary matrix of the dual
    # complex. The cell k of the original complex becomes the cell
    # n+1-k of the dual complex, so that the dual matrix is strictly
    # upper triangular whenever the original one is. The matrix is
    # built directly from the columns and rows of bnd. Since these
    # are sorted, traversing the columns of bnd from the last to the
    # first one creates sorted columns of the dual matrix
    #
    nr      = bnd.nrow
    nc      = bnd.ncol
    columns = bnd.columns::Vector{Vector{Int}}
    rows    = bnd.rows::Vector{Vector{Int}}

    # Create the columns and entries of the dual matrix

    dcolumns = [Vector{Int}() for _ in 1:nr]
    dentries = [Vector{typeof(bnd.zero)}() for _ in 1:nr]
    for r in 1:nr
        sizehint!(dcolumns[nr+1-r], length(rows[r]))
        sizehint!(dentries[nr+1-r], length(rows[r]))
    end

    for c in nc:-1:1
        for (r, v) in zip(columns[c], bnd.entries[c])
            push!(dcolumns[nr+1-r], nc + 1 - c)
            push!(dentries[nr+1-r], v)
        end
    end

    # Create the rows of the dual matrix

    drows = [Vector{Int}() for _ in 1:nc]
    for c in 1:nc
        drows[nc+1-c] = [nr + 1 - r for r in Iterators.reverse(columns[c])]
    end

    # Return the dual matrix

    dual = SparseMatrix{typeof(bnd.zero)}(nc, nr, bnd.char, bnd.zero, bnd.one,
                                          dentries, dcolumns, drows)
    return dual
end

function hgen_chain_add!(wl::MorseWorkspace, c::Int, val, p::Int)
    #
    # Add val to the coefficient of the cell c in the chain which is
    # stored in the work vector of wl, and keep track of the modified
    # cells. The heap of wl is not used
    #
    wl.x[c] = scalar_add(wl.x[c], val, p)
    if !wl.touched[c]
        wl.touched[c] = true
        push!(wl.rlist, c)
    end
end

function hgen_lift_chain(ws::MorseWorkspace, wl::MorseWorkspace,
                         bnd::SparseMatrix, issource::Vector{Bool},
                         arrows::Dict{Int,Int}, zrows::Vector{Int},
                         zvals::Vector)
    #
    # Lift a chain z of the Morse complex to the chain phi(z) =
    # z + gamma(bnd z) of the complex with boundary matrix bnd. The
    # chain z is given by the cells zrows of bnd, which have to be
    # critical, and the coefficients zvals. The function uses the
    # Gamma algorithm of Harker, Mischaikow, Mrozek, Nanda, as in
    # morse_psi!, with the workspace ws for the boundary. In addition,
    # it records the multiples omega of the matched cells k, whose sum
    # is gamma(bnd z), in the work vector of wl. The function returns
    # the lifted chain as sorted lists of cells and nonzero
    # coefficients, and it leaves both workspaces clean
    #
    p       = bnd.char
    tzero   = bnd.zero
    columns = bnd.columns::Vector{Vector{Int}}

    # Start with the chain z and its boundary

    for (c, a) in zip(zrows, zvals)
        hgen_chain_add!(wl, c, a, p)
        for (r, v) in zip(columns[c], bnd.entries[c])
            morse_add!(ws, issource, r, scalar_multiply(a, v, p), p)
        end
    end

    # Remove the sources from the largest to the smallest, and record
    # the multiples of the matched cells

    while !isempty(ws.heap)
        q = heap_pop!(ws.heap)
        ws.inheap[q] = false
        iszero(ws.x[q]) && continue

        k     = arrows[q]
        omega = scalar_multiply(-ws.x[q], scalar_inverse(bnd[q,k], p), p)
        hgen_chain_add!(wl, k, omega, p)

        for (r, v) in zip(columns[k], bnd.entries[k])
            morse_add!(ws, issource, r, scalar_multiply(omega, v, p), p)
        end
    end

    # Extract the lifted chain

    lrows = sort([c for c in wl.rlist if !iszero(wl.x[c])])
    lvals = [wl.x[c] for c in lrows]

    # Clean up the workspaces

    for r in ws.rlist
        ws.x[r]       = tzero
        ws.touched[r] = false
    end
    empty!(ws.rlist)

    for c in wl.rlist
        wl.x[c]       = tzero
        wl.touched[c] = false
    end
    empty!(wl.rlist)

    # Return the lifted chain

    return lrows, lvals
end

function hgen_morse_levels(bnd::SparseMatrix)
    #
    # Reduce the strictly upper triangular boundary matrix bnd by
    # iterated Morse matchings, until a matching does not reduce the
    # matrix any further. The function returns the vector of levels,
    # where every level is a tuple of the boundary matrix, the
    # matching, and the critical cells of the matching in increasing
    # order, as well as the final boundary matrix, and the cells of
    # bnd which correspond to its rows and columns
    #
    levels  = Vector{Tuple{SparseMatrix,Matching,Vector{Int}}}()
    current = bnd
    cvector = collect(1:bnd.nrow)

    # Iterate the matchings

    while current.nrow > 0
        filter = fill(1, current.nrow)
        match  = matching(current, filter)
        if length(match.critical) == current.nrow
            break
        end

        newmatrix, newcells = morse_delta(current, match)
        push!(levels, (current, match, newcells))

        current = newmatrix
        cvector = cvector[newcells]
    end

    # Return the results

    return levels, current, cvector
end

function hgen_final_generators(dfinal::SparseMatrix)
    #
    # Compute homology generators of the complex with the strictly
    # upper triangular boundary matrix dfinal by the standard
    # reduction algorithm. For every column j which does not belong
    # to a persistence pair, the column j of the basis matrix is a
    # cycle, and these cycles form a basis of the homology. The
    # function returns the vector of these columns j, and the
    # generators as lists of rows and nonzero values
    #
    gcols = Vector{Int}()
    grows = Vector{Vector{Int}}()
    gvals = Vector{Vector{typeof(dfinal.zero)}}()
    dfinal.nrow == 0 && return gcols, grows, gvals

    # Reduce the matrix and keep track of the basis

    singles, pairs, basis = ph_reduce!(deepcopy(dfinal); returnbasis=true)

    # Extract the generators

    for j in singles
        push!(gcols, j)
        push!(grows, copy(basis.columns[j]))
        push!(gvals, copy(basis.entries[j]))
    end

    # Return the results

    return gcols, grows, gvals
end

function hgen_generators_morse(bnd::SparseMatrix)
    #
    # Compute homology generators of the complex with the strictly
    # upper triangular boundary matrix bnd, using iterated Morse
    # reductions. The function returns the cells of bnd which
    # correspond to the generators (the critical cells of the final
    # Morse complex), and the generators as lists of cells of bnd
    # and nonzero values
    #

    # Reduce the complex and find the generators of the final complex

    levels, dfinal, cvector = hgen_morse_levels(bnd)
    gcols, grows, gvals = hgen_final_generators(dfinal)

    # Lift the generators through the levels, from the last level
    # to the first one

    for m in length(levels):-1:1
        lmatrix, lmatch, lcells = levels[m]

        issource = fill(false, lmatrix.nrow)
        for s in lmatch.sources
            issource[s] = true
        end
        ws = MorseWorkspace(lmatrix)
        wl = MorseWorkspace(lmatrix)

        for k in 1:length(grows)
            zrows = lcells[grows[k]]
            grows[k], gvals[k] = hgen_lift_chain(ws, wl, lmatrix, issource,
                                                 lmatch.arrows, zrows,
                                                 gvals[k])
        end
    end

    # Return the results

    gcells = cvector[gcols]
    return gcells, grows, gvals
end

function hgen_generators(bnd::SparseMatrix, dims::Vector{Int}, maxdim::Int,
                         algorithm::String, dual::Bool)
    #
    # Compute homology generators (dual=false) or cohomology generators
    # (dual=true) of the complex with strictly upper triangular boundary
    # matrix bnd, whose cells have the dimensions dims. The function
    # returns a vector of sparse matrices, where the entry k+1 contains
    # the generators in dimension k as its columns. The rows of these
    # matrices are indexed by the cells of bnd. The algorithm has to
    # be "morse" or "matrix", which is checked by the caller
    #
    n = bnd.nrow

    # Determine the matrix which is reduced

    if dual
        rmatrix = hgen_dual_matrix(bnd)
    else
        rmatrix = bnd
    end

    # Compute the generators

    if lowercase(algorithm) == "morse"
        gcells, grows, gvals = hgen_generators_morse(rmatrix)
    else
        gcells, grows, gvals = hgen_final_generators(rmatrix)
    end

    # Translate the cells back to the original complex

    if dual
        gcells = [n + 1 - c for c in gcells]
        for k in 1:length(grows)
            grows[k] = [n + 1 - c for c in Iterators.reverse(grows[k])]
            gvals[k] = reverse(gvals[k])
        end
    end

    # Assemble the generator matrices by dimension

    rlists = [Vector{Int}() for _ in 0:maxdim]
    clists = [Vector{Int}() for _ in 0:maxdim]
    vlists = [Vector{typeof(bnd.zero)}() for _ in 0:maxdim]
    counts = fill(0, maxdim+1)

    for k in sortperm(gcells)
        d = dims[gcells[k]] + 1
        counts[d] += 1
        append!(rlists[d], grows[k])
        append!(clists[d], fill(counts[d], length(grows[k])))
        append!(vlists[d], gvals[k])
    end

    gens = [sparse_from_lists(n, counts[d], bnd.char, bnd.zero, bnd.one,
                              rlists[d], clists[d], vlists[d])
            for d in 1:maxdim+1]

    # Return the results

    return gens
end

function hgen_zero_generators(lc::AbstractComplex)
    #
    # Create the generator matrices of the empty set, one matrix
    # without columns for every dimension of lc
    #
    bnd  = lc.boundary
    gens = [sparse_from_lists(lc.ncells, 0, bnd.char, bnd.zero, bnd.one,
                              Vector{Int}(), Vector{Int}(),
                              Vector{typeof(bnd.zero)}())
            for _ in 0:lc.dim]
    return gens
end

function hgen_convert_cells(lc::AbstractComplex,
                            subc::Union{Cells,Vector{Any}}, fname::String)
    #
    # Convert a set of cells given by indices or labels to index form.
    # An untyped vector, such as an empty vector [], is accepted if all
    # of its elements are indices or all of them are labels
    #
    if subc isa Vector{Int}
        return subc
    elseif subc isa Vector{String}
        return convert_cells(lc, subc)
    elseif all(x -> x isa Int, subc)
        return Vector{Int}(subc)
    elseif all(x -> x isa String, subc)
        return convert_cells(lc, Vector{String}(subc))
    else
        throw(ArgumentError(fname * ": The cells have to be given " *
                            "by indices or by labels"))
    end
end

function hgen_check_algorithm(algorithm::String, fname::String)
    #
    # Make sure that the algorithm is supported
    #
    if !(lowercase(algorithm) in ("morse", "matrix"))
        throw(ArgumentError(fname * ": Unknown algorithm " * algorithm))
    end
end

function hgen_complex_generators(lc::AbstractComplex, algorithm::String,
                                 dual::Bool, fname::String)
    #
    # Compute homology or cohomology generators of a Lefschetz complex.
    # The cells of a Lefschetz complex are ordered by nondecreasing
    # dimension, so its boundary matrix is strictly upper triangular
    #
    hgen_check_algorithm(algorithm, fname)

    # Compute and return the generators

    gens = hgen_generators(lc.boundary, lc.dimensions, lc.dim, algorithm,
                           dual)
    return gens
end

function hgen_subcomplex_generators(lc::AbstractComplex, subcI::Vector{Int},
                                    algorithm::String, dual::Bool,
                                    fname::String)
    #
    # Compute homology or cohomology generators of the Lefschetz
    # complex given by the locally closed subset subcI of lc, which
    # is given in index form. The rows of the returned generator
    # matrices are indexed by the cells of lc, and there is one
    # matrix for every dimension of lc
    #
    hgen_check_algorithm(algorithm, fname)

    # Deal with the empty set and check the input

    if isempty(subcI)
        return hgen_zero_generators(lc)
    end

    subcI = sort(unique(subcI))
    if !lefschetz_is_locally_closed(lc, subcI)
        throw(ArgumentError(fname * ": The set of cells has to be locally closed"))
    end

    # Compute the generators of the subcomplex

    lcsub   = lefschetz_subcomplex(lc, subcI, validate=false)
    subgens = hgen_complex_generators(lcsub, algorithm, dual, fname)
    sub2lc  = [lc.indices[l] for l in lcsub.labels]

    # Translate the generators to the cells of lc

    gens = hgen_zero_generators(lc)
    for d in 0:lcsub.dim
        gr, gc, gch, gz, go, rr, cc, vv = lists_from_sparse(subgens[d+1])
        gens[d+1] = sparse_from_lists(lc.ncells, gc, gch, gz, go,
                                      sub2lc[rr], cc, vv)
    end

    # Return the results

    return gens
end

function hgen_pair_generators(lc::AbstractComplex, subcI::Vector{Int},
                              subc0I::Vector{Int}, algorithm::String,
                              dual::Bool, fname::String)
    #
    # Compute homology or cohomology generators of the pair of closed
    # sets cl(subcI) and cl(subc0I), where cl(subc0I) has to be
    # contained in cl(subcI). These are the generators of the locally
    # closed set cl(subcI) minus cl(subc0I)
    #
    hgen_check_algorithm(algorithm, fname)

    # Compute the closures and check the inclusion

    clsubc  = lefschetz_closure(lc, subcI)
    clsubc0 = lefschetz_closure(lc, subc0I)

    inclsubc = falses(lc.ncells)
    inclsubc[clsubc] .= true
    if !all(c -> inclsubc[c], clsubc0)
        msg = ": The closure of subc0 has to be contained in the closure of subc"
        throw(ArgumentError(fname * msg))
    end

    # Compute the generators of the difference

    inclsubc[clsubc0] .= false
    diffset = findall(inclsubc)
    gens = hgen_subcomplex_generators(lc, diffset, algorithm, dual, fname)

    # Return the results

    return gens
end
