#
# Creation of the figures for the manual page on cohomology
#
# Run with an environment which contains ConleyDynamics and Plots:
#
#    julia --project=<env> cohomology.jl
#
# The figures are written to ../src/man/img, and the numbers which
# are quoted in the manual are printed.
#

using Plots
using ConleyDynamics

ENV["GKSwstype"] = "100"
imgdir = joinpath(@__DIR__, "..", "src", "man", "img")

include("chainplots.jl")

function coh_pairing(cgen, hgen)
    #
    # Compute the matrix of the Kronecker pairing of cocycles and cycles
    #
    return full_from_sparse(sparse_transpose(cgen) * hgen)
end

function coh_show(x)
    #
    # Print a value as in the Julia REPL
    #
    show(stdout, MIME"text/plain"(), x)
    println()
end

# ------------------------------------------------------------------
# Example 1: The annulus
# ------------------------------------------------------------------

println("\n=== Example 1: annulus ===")

ec = create_simplicial_rectangle(12, 12, euclidean=true)
bary(k) = sum(ec.coords[k]) / length(ec.coords[k])
rad(k) = sqrt(sum((bary(k) .- [6.0, 6.0]).^2))
ann = [k for k in 1:ec.ncells if ec.dimensions[k] == 2 && 2.5 <= rad(k) <= 5.5]
annulus = lefschetz_closure(ec, ann)

cgens = cohomology_generators(ec, annulus)
gens = homology_generators(ec, annulus)
coh_show([g.ncol for g in cgens])
nv = count(k -> ec.dimensions[k] == 0, annulus)
println("0-cocycle: ", length(sparse_get_nz_column(cgens[1], 1)), " of ", nv,
        " vertices, coefficients ", unique(gen_labels(ec, cgens[1], 1) .|> last))
cut = sparse_get_nz_column(cgens[2], 1)
cyc = sparse_get_nz_column(gens[2], 1)
coh_show(ec.labels[cut])
println("common edges of cut and cycle: ", ec.labels[intersect(cut, cyc)])
coh_show(coh_pairing(cgens[2], gens[2]))
println("cocycle check: ",
        sparse_is_zero(sparse_transpose(ec.boundary) * cgens[2]))
println("coboundary on the whole square (not a cocycle there): ",
        length(sparse_get_nz_column(sparse_transpose(ec.boundary) * cgens[2], 1)))

ecq = create_simplicial_rectangle(12, 12, euclidean=true, p=0)
cgensq = cohomology_generators(ecq, annulus)
gensq = homology_generators(ecq, annulus)
println("over Q: ", gen_labels(ecq, cgensq[2], 1))
println("pairing over Q: ", coh_pairing(cgensq[2], gensq[2]))

p = gen_plot_cells(ec, [annulus], [:lightskyblue], [cut, cyc],
                   [:royalblue, :crimson], ewidths=[6, 2.5])
Plots.plot!(p, size=(500, 500))
savefig(p, joinpath(imgdir, "coh_annulus.png"))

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
cgens = cohomology_generators(sc)
gens = homology_generators(sc)
coh_show([g.ncol for g in cgens])
for k in 1:3
    for j in 1:cgens[k].ncol
        println("dim ", k-1, ", cocycle ", j, ": ",
                sc.labels[sparse_get_nz_column(cgens[k], j)])
    end
end
coh_show(coh_pairing(cgens[2], gens[2]))
for i in 1:2, j in 1:2
    ci = sparse_get_nz_column(cgens[2], i)
    zj = sparse_get_nz_column(gens[2], j)
    println("cocycle ", i, " and cycle ", j, " share ",
            sc.labels[intersect(ci, zj)])
end
coh_show(coh_pairing(cgens[3], gens[3]))
coh_show(coh_pairing(cgens[1], gens[1]))

scq = simplicial_torus(0)
cgensq = cohomology_generators(scq)
gensq = homology_generators(scq)
for j in 1:2
    println("over Q, cocycle ", j, ": ", gen_labels(scq, cgensq[2], j))
end
coh_show(coh_pairing(cgensq[2], gensq[2]))

panels = []
for j in 1:2
    tcut = sc.labels[sparse_get_nz_column(cgens[2], j)]
    tcyc = sc.labels[sparse_get_nz_column(gens[2], j)]
    push!(panels, gen_plot_net(sc, torusnet, [tcut, tcyc], [:royalblue, :crimson],
                               "cocycle $j and cycle $j", widths=[7, 3]))
end
p = Plots.plot(panels..., layout=(1, 2), size=(900, 450))
savefig(p, joinpath(imgdir, "coh_torus.png"))

# ------------------------------------------------------------------
# Example 3: The three-dimensional torus
# ------------------------------------------------------------------

println("\n=== Example 3: three-dimensional torus ===")

n = 3
lab(v) = join(string.(mod.(v, n)))
labels = [lab([i, j, k]) for i in 0:n-1 for j in 0:n-1 for k in 0:n-1]
perms = [[1, 2, 3], [1, 3, 2], [2, 1, 3], [2, 3, 1], [3, 1, 2], [3, 2, 1]]
simplices = Vector{Vector{String}}()
for i in 0:n-1, j in 0:n-1, k in 0:n-1, perm in perms
    v = [i, j, k]
    s = [lab(v)]
    for d in perm
        v[d] += 1
        push!(s, lab(v))
    end
    push!(simplices, s)
end
t3 = create_simplicial_complex(labels, simplices)
println("cells: ", t3.ncells, ", per dimension: ",
        [count(==(d), t3.dimensions) for d in 0:3])
coh_show(homology(t3))
cgens = cohomology_generators(t3)
gens = homology_generators(t3)
println("cocycle sizes: ",
        [[length(sparse_get_nz_column(g, j)) for j in 1:g.ncol] for g in cgens])
println("cycle sizes: ",
        [[length(sparse_get_nz_column(g, j)) for j in 1:g.ncol] for g in gens])
for k in 1:4
    pk = coh_pairing(cgens[k], gens[k])
    println("pairing in dimension ", k-1, ": ", pk)
end
coh_show(coh_pairing(cgens[2], gens[2]))
coh_show(t3.labels[sparse_get_nz_column(cgens[4], 1)])
for p in (0, 3)
    t3p = create_simplicial_complex(labels, simplices, p=p)
    println("p = ", p, ": ", [g.ncol for g in cohomology_generators(t3p)])
end

# ------------------------------------------------------------------
# Example 4: The projective plane and the cup product
# ------------------------------------------------------------------

println("\n=== Example 4: projective plane ===")

rpnet = Dict("a" => [[0.0, 0.0], [3.0, 3.0]],
             "b" => [[1.0, 0.0], [2.0, 3.0]],
             "c" => [[2.0, 0.0], [1.0, 3.0]],
             "d" => [[3.0, 0.0], [0.0, 3.0]],
             "e" => [[3.0, 1.0], [0.0, 2.0]],
             "f" => [[0.0, 1.0], [3.0, 2.0]],
             "1" => [[1.0, 1.0]], "2" => [[2.0, 1.0]],
             "3" => [[2.0, 2.0]], "4" => [[1.0, 2.0]],
             "5" => [[1.5, 1.5]])

rp = simplicial_projective_plane(2)
cgens = cohomology_generators(rp)
gens = homology_generators(rp)
coh_show([g.ncol for g in cgens])
alpha = sparse_get_nz_column(cgens[2], 1)
coh_show(rp.labels[alpha])
coh_show(rp.labels[sparse_get_nz_column(cgens[3], 1)])
println("pairings: ", coh_pairing(cgens[2], gens[2]), " ",
        coh_pairing(cgens[3], gens[3]))
println("common edges: ",
        rp.labels[intersect(alpha, sparse_get_nz_column(gens[2], 1))])

# The cup product of alpha with itself, evaluated on the sum of all
# triangles, with the vertices of every simplex ordered as in its label

println("labels are sorted: ",
        all(k -> rp.labels[k] == join(sort(collect(rp.labels[k]))), 1:rp.ncells))
acol = sparse_get_column(cgens[2], 1)
cuptri = String[]
for t in 1:rp.ncells
    rp.dimensions[t] == 2 || continue
    v = collect(rp.labels[t])
    front = rp.indices[string(v[1], v[2])]
    back = rp.indices[string(v[2], v[3])]
    if acol[front] * acol[back] == 1
        push!(cuptri, rp.labels[t])
    end
end
println("triangles with nonzero cup square: ", cuptri, ", sum mod 2 = ",
        mod(length(cuptri), 2))

rpq = simplicial_projective_plane(0)
println("over Q: ", [g.ncol for g in cohomology_generators(rpq)])

cut = rp.labels[alpha]
cyc = rp.labels[sparse_get_nz_column(gens[2], 1)]
p = gen_plot_net(rp, rpnet, [cut, cyc], [:royalblue, :crimson], "",
                 widths=[7, 3])
Plots.plot!(p, size=(450, 450))
savefig(p, joinpath(imgdir, "coh_projective.png"))

# ------------------------------------------------------------------
# Example 5: Cocycles of Morse sets
# ------------------------------------------------------------------

println("\n=== Example 5a: example_forman2d ===")

lc, mvf = example_forman2d()
ms = morse_sets(lc, mvf)
for M in ms
    cgensm = cohomology_generators(lc, M)
    gl = [[lc.labels[sparse_get_nz_column(g, j)] for j in 1:g.ncol] for g in cgensm]
    println(M, " ", conley_index(lc, M), " ", gl)
end
M = ["F", "G", "I", "J", "FG", "FI", "GJ", "IJ"]
cgensm = cohomology_generators(lc, M)
coh_show(lc.labels[sparse_get_nz_column(cgensm[1], 1)])
coh_show(lc.labels[sparse_get_nz_column(cgensm[2], 1)])

println("\n=== Example 5b: planar periodic orbit ===")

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

cgenp = cohomology_generators(ec, ms[1])
genp = homology_generators(ec, ms[1])
cgenf = cohomology_generators(ec, ms[4])
nvp = count(k -> ec.dimensions[k] == 0, ms[1])
println("periodic orbit: ", [g.ncol for g in cgenp], ", 0-cocycle ",
        length(sparse_get_nz_column(cgenp[1], 1)), " of ", nvp, " vertices",
        ", 1-cocycle ", length(sparse_get_nz_column(cgenp[2], 1)), " edges")
println("pairing: ", coh_pairing(cgenp[2], genp[2]))
pcut = sparse_get_nz_column(cgenp[2], 1)
pcyc = sparse_get_nz_column(genp[2], 1)
println("common edges: ", length(intersect(pcut, pcyc)))
ftri = sparse_get_nz_column(cgenf[3], 1)
println("focus: ", [g.ncol for g in cgenf], ", 2-cocycle ", ec.labels[ftri])

p = gen_plot_cells(ec, [ms[1], ftri], [:navajowhite, :royalblue],
                   [pcut, pcyc], [:royalblue, :crimson], ewidths=[6, 2.5])
Plots.plot!(p, size=(550, 550))
savefig(p, joinpath(imgdir, "coh_periodic.png"))
