#
# Creation of the figures for the section on homology generators in
# the manual page on homology
#
# Run with an environment which contains ConleyDynamics and Plots:
#
#    julia --project=<env> generators.jl
#
# The figures are written to ../src/man/img, and the numbers which
# are quoted in the manual are printed.
#

using Plots
using ConleyDynamics

ENV["GKSwstype"] = "100"
imgdir = joinpath(@__DIR__, "..", "src", "man", "img")

# ------------------------------------------------------------------
# Helper functions
# ------------------------------------------------------------------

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

function gen_plot_net(lc, netpos, cycles, colors, title)
    #
    # Plot a net of a closed surface with highlighted 1-cycles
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

    for (cyc, col) in zip(cycles, colors)
        for t in triangles
            verts = string.(collect(lc.labels[t]))
            pts = gen_net_positions(netpos, verts)
            for m in 1:3, j in m+1:3
                elab = join(sort([verts[m], verts[j]]))
                elab in cyc || continue
                Plots.plot!(p, [pts[m][1], pts[j][1]], [pts[m][2], pts[j][2]],
                            linecolor=col, linewidth=4)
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

function gen_plot_cells(ec, regions, rcolors, edgesets, ecolors)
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

    for (eset, col) in zip(edgesets, ecolors)
        xs, ys = Float64[], Float64[]
        for k in eset
            ec.dimensions[k] == 1 || continue
            a, b = ec.coords[k]
            push!(xs, a[1], b[1], NaN)
            push!(ys, a[2], b[2], NaN)
        end
        Plots.plot!(p, xs, ys, linecolor=col, linewidth=3)
    end
    return p
end

# ------------------------------------------------------------------
# Example 1: An annulus in a triangulated square
# ------------------------------------------------------------------

println("\n=== Example 1: annulus ===")

ec = create_simplicial_rectangle(12, 12, euclidean=true)
bary(k) = sum(ec.coords[k]) / length(ec.coords[k])
rad(k) = sqrt(sum((bary(k) .- [6.0, 6.0]).^2))
ann = [k for k in 1:ec.ncells if ec.dimensions[k] == 2 && 2.5 <= rad(k) <= 5.5]
annulus = lefschetz_closure(ec, ann)
println("cells of the square: ", ec.ncells, ", of the annulus: ", length(annulus))
println("homology: ", homology(ec, annulus))
gens = homology_generators(ec, annulus)
println("generators per dimension: ", [g.ncol for g in gens])
println("H_0 generator: ", gen_labels(ec, gens[1], 1))
cyc = sparse_get_nz_column(gens[2], 1)
println("H_1 generator: ", length(cyc), " edges")
println("cycle check: ", sparse_is_zero(ec.boundary * gens[2]))

p = gen_plot_cells(ec, [annulus], [:lightskyblue], [cyc], [:crimson])
Plots.plot!(p, size=(500, 500))
savefig(p, joinpath(imgdir, "gen_annulus.png"))

# ------------------------------------------------------------------
# Example 2: The torus
# ------------------------------------------------------------------

println("\n=== Example 2: torus ===")

torusnet = Dict("a" => [[0.0, 0.0], [3.0, 0.0], [0.0, 3.0], [3.0, 3.0]],
                "b" => [[1.0, 0.0], [1.0, 3.0]],
                "c" => [[2.0, 0.0], [2.0, 3.0]],
                "d" => [[0.0, 1.0], [3.0, 1.0]],
                "e" => [[0.0, 2.0], [3.0, 2.0]],
                "1" => [[1.0, 1.0]], "2" => [[2.0, 1.0]],
                "3" => [[2.0, 2.0]], "4" => [[1.0, 2.0]],
                "5" => [[1.5, 1.5]])

sc = simplicial_torus(2)
gens = homology_generators(sc)
println("generators per dimension: ", [g.ncol for g in gens])
for k in 1:3
    for j in 1:gens[k].ncol
        println("dim ", k-1, ", generator ", j, ": ",
                sc.labels[sparse_get_nz_column(gens[k], j)])
    end
end
println("2-generator: ", length(sparse_get_nz_column(gens[3], 1)),
        " of ", count(==(2), sc.dimensions), " triangles")

scq = simplicial_torus(0)
gensq = homology_generators(scq)
for j in 1:gensq[2].ncol
    println("over Q, generator ", j, ": ", gen_labels(scq, gensq[2], j))
end
println("cycle check over Q: ", sparse_is_zero(scq.boundary * gensq[2]))

cyc1 = sc.labels[sparse_get_nz_column(gens[2], 1)]
cyc2 = sc.labels[sparse_get_nz_column(gens[2], 2)]
p1 = gen_plot_net(sc, torusnet, [cyc1], [:crimson], "first 1-cycle")
p2 = gen_plot_net(sc, torusnet, [cyc2], [:royalblue], "second 1-cycle")
p = Plots.plot(p1, p2, layout=(1, 2), size=(900, 450))
savefig(p, joinpath(imgdir, "gen_torus.png"))

# ------------------------------------------------------------------
# Example 3: The projective plane over GF(2) and over Q
# ------------------------------------------------------------------

println("\n=== Example 3: projective plane ===")

rpnet = Dict("a" => [[0.0, 0.0], [3.0, 3.0]],
             "b" => [[1.0, 0.0], [2.0, 3.0]],
             "c" => [[2.0, 0.0], [1.0, 3.0]],
             "d" => [[3.0, 0.0], [0.0, 3.0]],
             "e" => [[3.0, 1.0], [0.0, 2.0]],
             "f" => [[0.0, 1.0], [3.0, 2.0]],
             "1" => [[1.0, 1.0]], "2" => [[2.0, 1.0]],
             "3" => [[2.0, 2.0]], "4" => [[1.0, 2.0]],
             "5" => [[1.5, 1.5]])

for p in (2, 0)
    rpp = simplicial_projective_plane(p)
    gensp = homology_generators(rpp)
    println("p = ", p, ": homology ", homology(rpp),
            ", generators ", [g.ncol for g in gensp])
    for k in 1:3
        for j in 1:gensp[k].ncol
            println("   dim ", k-1, ": ", rpp.labels[sparse_get_nz_column(gensp[k], j)])
        end
    end
end

rp = simplicial_projective_plane(2)
gens = homology_generators(rp)
cyc = rp.labels[sparse_get_nz_column(gens[2], 1)]
p = gen_plot_net(rp, rpnet, [cyc], [:crimson], "")
Plots.plot!(p, size=(450, 450))
savefig(p, joinpath(imgdir, "gen_projective.png"))

# Over Q, the boundary of the sum of all triangles is twice a cycle

rpq = simplicial_projective_plane(0)
tq = [k for k in 1:rpq.ncells if rpq.dimensions[k] == 2]
println("Z_2 over Q: ", homology(rpq), ", triangles: ", length(tq))

# ------------------------------------------------------------------
# Example 4: Relative generators of Morse sets
# ------------------------------------------------------------------

println("\n=== Example 4a: example_forman2d ===")

lc, mvf = example_forman2d()
ms = morse_sets(lc, mvf)
for M in ms
    ci = conley_index(lc, M)
    sum(ci) == 0 && continue
    gensm = homology_generators(lc, M)
    gl = [[lc.labels[sparse_get_nz_column(g, j)] for j in 1:g.ncol] for g in gensm]
    println(M, " ", ci, " ", gl)
end

println("\n=== Example 4b: planar periodic orbit ===")

function cyclevf(x::Vector{Float64})
    #
    # Planar vector field with an attracting periodic orbit
    #
    u, v = x .- 2.0
    r2 = u^2 + v^2
    return [-v - u * (r2 - 1.0), u - v * (r2 - 1.0)]
end

ec  = create_simplicial_rectangle(30, 30, euclidean=true)
ec  = rescale_coords(ec, [0.0, 0.0], [4.0, 4.0])
fwd = planar_transitions(ec, cyclevf)
bwd = planar_transitions(ec, x -> -cyclevf(x))
mvf, dual = create_strong_mvf(ec, fwd, bwd)
ms = morse_sets(ec, mvf)
println("Morse set sizes: ", length.(ms))
println("Conley indices: ", [conley_index(ec, M) for M in ms])
println("closed: ", [lefschetz_is_closed(ec, M) for M in ms])

genp = homology_generators(ec, ms[1])
genf = homology_generators(ec, ms[4])
println("periodic orbit: ", [g.ncol for g in genp], ", 1-cycle edges: ",
        length(sparse_get_nz_column(genp[2], 1)))
println("focus: ", [g.ncol for g in genf], ", 2-chain triangles: ",
        length(sparse_get_nz_column(genf[3], 1)), " of ",
        count(k -> ec.dimensions[k] == 2, ms[4]))
cmo, mmo = lefschetz_clomo_pair(ec, ms[4])
bnd = sparse_get_nz_column(ec.boundary * genf[3], 1)
println("boundary of the 2-chain: ", length(bnd), " edges, in the mouth: ",
        issubset(bnd, mmo), ", nonzero: ", !isempty(bnd))

pcyc = sparse_get_nz_column(genp[2], 1)
pfoc = sparse_get_nz_column(genf[3], 1)
p = gen_plot_cells(ec, [ms[1], pfoc], [:navajowhite, :lightskyblue],
                   [pcyc, bnd], [:crimson, :royalblue])
Plots.plot!(p, size=(550, 550))
savefig(p, joinpath(imgdir, "gen_periodic.png"))
