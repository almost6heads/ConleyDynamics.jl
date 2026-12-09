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

include("chainplots.jl")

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
