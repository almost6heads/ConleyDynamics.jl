#
# Internal helper functions for isolating blocks: Cell weights
#

function isoblock_raw_weights(lc::AbstractComplex, weight, fname::String)
    #
    # Determine the cell weights in their original units. The criterion
    # weight is one of :cells, :measure (the measure of the cells of top
    # dimension, and zero for all other cells), a vector of real numbers,
    # or a function or other callable object of the cell index.
    #
    n = lc.ncells
    if weight === :cells
        wr = ones(n)
    elseif weight === :measure
        if !(lc isa EuclideanComplex)
            throw(ArgumentError(fname * ": The weight :measure needs " *
                                "a EuclideanComplex"))
        end
        top = lc.dimensions .== lc.dim
        wr  = zeros(n)
        wr[top] .= cell_measures(lc, findall(top))
    elseif weight isa AbstractVector
        if length(weight) != n
            throw(ArgumentError(fname * ": The weight vector needs " *
                                "one entry per cell"))
        end
        if !all(x -> x isa Real, weight)
            throw(ArgumentError(fname * ": The weight vector has to " *
                                "contain real numbers"))
        end
        wr = Float64.(weight)
    elseif !(weight isa Symbol) && applicable(weight, 1)
        wr = Float64[weight(c) for c in 1:n]
    else
        throw(ArgumentError(fname * ": Unknown weight criterion $(repr(weight))"))
    end

    # Check the weights

    if !all(isfinite, wr)
        throw(ArgumentError(fname * ": The weights have to be finite"))
    end
    if !all(>=(0), wr)
        throw(ArgumentError(fname * ": The weights have to be nonnegative"))
    end
    if !any(>(0), wr)
        throw(ArgumentError(fname * ": All weights are zero"))
    end

    return wr
end

function isoblock_weights(wr::Vector{Float64}; resolution::Int=10^6)
    #
    # Convert nonnegative weights into nonnegative integer weights
    #
    # The function returns (w, w0, scale, K). The integer weight w0 of a
    # set divided by scale approximates its weight in the original units.
    # Integer-valued weights are used exactly, with scale = 1. All other
    # weights are scaled so that the largest weight is at most resolution,
    # and positive weights are not rounded down to zero. The optimization
    # is then exact for the rounded weights, and the weight of a set S in
    # the original units differs from the reported one by at most
    # |S| / scale.
    #
    # If some weights are zero, then w contains the lexicographic weights
    # K * w0 + 1 with K = n + 1, so that ties are broken in favor of sets
    # with more cells. Otherwise one has K = 1 and w = w0. If the
    # lexicographic weights would be too large for the minimum cut, the
    # resolution is lowered, and for large integer weights the tie-break
    # is switched off with a warning.
    #
    n = length(wr)
    K = any(==(0), wr) ? n + 1 : 1

    # Bound for the sum of the integer weights

    room = 2.0^59 / K

    if all(x -> x == round(x), wr) && (sum(wr) < 2.0^59)

        # Integer weights are used exactly

        if sum(wr) >= room
            @warn "Integer weights too large for the tie-break by the " *
                  "number of cells, the tie-break is switched off"
            K = 1
        end
        w0    = Int.(wr)
        scale = 1.0
    else

        # Other weights are scaled and rounded

        if all(x -> x == round(x), wr)
            @warn "The sum of the integer weights is at least 2^59, the " *
                  "weights are scaled and rounded, so the result is exact " *
                  "only for the rounded weights"
        end
        res   = min(Float64(resolution), room / (n * 1.0))
        scale = res / maximum(wr)
        w0    = [x > 0 ? max(1, round(Int, x * scale)) : 0 for x in wr]
        if sum(Float64, w0) >= room
            @warn "Weights too large for the tie-break by the number " *
                  "of cells, the tie-break is switched off"
            K = 1
        end
    end

    w = K > 1 ? w0 .* K .+ 1 : w0
    return w, w0, scale, K
end
