#
# Helper functions for the figures of chains and cochains in the
# manual pages on homology and cohomology. This file is included by
# generators.jl and cohomology.jl, and it expects that Plots and
# ConleyDynamics are loaded.
#

function gen_labels(lc, gen, j)
    #
    # Return the labels and coefficients of a generator column
    #
    col = sparse_get_column(gen, j)
    nz = sparse_get_nz_column(gen, j)
    return [(lc.labels[k], col[k]) for k in nz]
end

function gen_net_positions(netpos, simplex)
    #
    # Place a simplex of a surface net, i.e., choose one position for
    # each of its vertices such that the perimeter is minimal
    #
    choices = [netpos[v] for v in simplex]
    best = Vector{Vector{Float64}}()
    bestlen = Inf
    for combo in Iterators.product(choices...)
        pts = collect(combo)
        len = 0.0
        for m in 1:length(pts), j in m+1:length(pts)
            len += sqrt(sum((pts[m] .- pts[j]).^2))
        end
        if len < bestlen
            bestlen = len
            best = pts
        end
    end
    return best
end

function gen_plot_net(lc, netpos, cycles, colors, title;
                      widths=fill(4, length(cycles)))
    #
    # Plot a net of a closed surface with highlighted sets of edges,
    # such as the supports of 1-cycles or 1-cocycles
    #
    p = Plots.plot(aspect_ratio=:equal, framestyle=:none, legend=false,
                   title=title, titlefontsize=11)
    triangles = [k for k in 1:lc.ncells if lc.dimensions[k] == 2]

    # Draw the triangles and their edges

    placed = Dict{String,Vector{Vector{Float64}}}()
    for t in triangles
        verts = string.(collect(lc.labels[t]))
        pts = gen_net_positions(netpos, verts)
        for m in 1:3
            placed[verts[m]] = push!(get(placed, verts[m], Vector{Float64}[]),
                                     pts[m])
        end
        xs = [q[1] for q in pts[[1, 2, 3, 1]]]
        ys = [q[2] for q in pts[[1, 2, 3, 1]]]
        Plots.plot!(p, xs, ys, seriestype=:shape, fillcolor=:gray90,
                    linecolor=:gray55, linewidth=0.8)
    end

    # Draw every copy of the cycle edges, as they appear in the triangles

    for (cyc, col, wid) in zip(cycles, colors, widths)
        for t in triangles
            verts = string.(collect(lc.labels[t]))
            pts = gen_net_positions(netpos, verts)
            for m in 1:3, j in m+1:3
                elab = join(sort([verts[m], verts[j]]))
                elab in cyc || continue
                Plots.plot!(p, [pts[m][1], pts[j][1]], [pts[m][2], pts[j][2]],
                            linecolor=col, linewidth=wid)
            end
        end
    end

    # Add the vertex labels

    for (v, plist) in placed
        for q in unique(plist)
            Plots.annotate!(p, q[1], q[2], Plots.text(v, 9, :black,
                            :center))
        end
    end
    return p
end

function gen_plot_cells(ec, regions, rcolors, edgesets, ecolors;
                        ewidths=fill(3, length(edgesets)))
    #
    # Plot a planar Euclidean complex with filled triangle sets and
    # highlighted edge sets
    #
    p = Plots.plot(aspect_ratio=:equal, framestyle=:none, legend=false)

    # Draw the complex faintly

    xs, ys = Float64[], Float64[]
    for k in 1:ec.ncells
        ec.dimensions[k] == 1 || continue
        a, b = ec.coords[k]
        push!(xs, a[1], b[1], NaN)
        push!(ys, a[2], b[2], NaN)
    end
    Plots.plot!(p, xs, ys, linecolor=:gray70, linewidth=0.5)

    # Fill the triangle regions

    for (reg, col) in zip(regions, rcolors)
        xs, ys = Float64[], Float64[]
        for k in reg
            ec.dimensions[k] == 2 || continue
            pts = ec.coords[k]
            append!(xs, [q[1] for q in pts[[1, 2, 3, 1]]])
            append!(ys, [q[2] for q in pts[[1, 2, 3, 1]]])
            push!(xs, NaN)
            push!(ys, NaN)
        end
        Plots.plot!(p, xs, ys, seriestype=:shape, fillcolor=col,
                    fillalpha=0.6, linewidth=0)
    end

    # Draw the edge sets

    for (eset, col, wid) in zip(edgesets, ecolors, ewidths)
        xs, ys = Float64[], Float64[]
        for k in eset
            ec.dimensions[k] == 1 || continue
            a, b = ec.coords[k]
            push!(xs, a[1], b[1], NaN)
            push!(ys, a[2], b[2], NaN)
        end
        Plots.plot!(p, xs, ys, linecolor=col, linewidth=wid)
    end
    return p
end

function gen_plot_values(ec, cells, values, cmap; nbins=96, p=nothing)
    #
    # Plot a planar Euclidean complex with the triangles in cells filled
    # by a color which depends on a value in [0,1), for example a
    # circular coordinate, using the color gradient cmap
    #
    if p === nothing
        p = Plots.plot(aspect_ratio=:equal, framestyle=:none, legend=false)
    end

    # Collect the triangles in bins of equal color

    xs = [Float64[] for _ in 1:nbins]
    ys = [Float64[] for _ in 1:nbins]
    for k in cells
        ec.dimensions[k] == 2 || continue
        isnan(values[k]) && continue
        b = 1 + min(nbins - 1, floor(Int, nbins * values[k]))
        pts = ec.coords[k]
        append!(xs[b], [q[1] for q in pts[[1, 2, 3, 1]]])
        append!(ys[b], [q[2] for q in pts[[1, 2, 3, 1]]])
        push!(xs[b], NaN)
        push!(ys[b], NaN)
    end

    # Draw the bins

    for b in 1:nbins
        isempty(xs[b]) && continue
        col = cmap[(b - 0.5) / nbins]
        Plots.plot!(p, xs[b], ys[b], seriestype=:shape, fillcolor=col,
                    linecolor=col, linewidth=0.3)
    end
    return p
end
