#
# Creation of the figures for the manual page on cohomology
#
# Run with an environment which contains ConleyDynamics, Plots, and
# TetGen:
#
#    julia --project=<env> cohomology.jl
#
# The figures are written to ../src/man/img, and the numbers which
# are quoted in the manual are printed.
#

using Plots
using TetGen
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

# ------------------------------------------------------------------
# Example 6: Circular coordinates on the annulus
# ------------------------------------------------------------------

println("\n=== Example 6: circular coordinates on the annulus ===")

function circ_spread(values, angles)
    #
    # Determine the spread of the differences of two circular
    # coordinates, i.e., the length of the smallest arc which contains
    # all differences relative to the first one
    #
    d = [mod(values[k] - angles[k] - values[1] + angles[1] + 0.5, 1.0) - 0.5
         for k in 1:length(values)]
    return maximum(d) - minimum(d)
end

function circ_annulus(n)
    #
    # Create the annulus of the homology chapter on an n by n grid over
    # GF(3), and compute its circular coordinates and polar angles
    #
    ecn = create_simplicial_rectangle(n, n, euclidean=true, p=3)
    ecn = rescale_coords(ecn, [0.0, 0.0], [12.0, 12.0])
    baryn(k) = sum(ecn.coords[k]) / length(ecn.coords[k])
    radn(k) = sqrt(sum((baryn(k) .- [6.0, 6.0]).^2))
    annn = [k for k in 1:ecn.ncells
            if ecn.dimensions[k] == 2 && 2.5 <= radn(k) <= 5.5]
    annulusn = lefschetz_closure(ecn, annn)
    cgensn = cohomology_generators(ecn, annulusn)
    thetan = circular_coordinates(ecn, annulusn, sparse_get_column(cgensn[2], 1))
    vertsn = [k for k in annulusn if ecn.dimensions[k] == 0]
    angn = [mod(atan(ecn.coords[v][1][2] - 6.0, ecn.coords[v][1][1] - 6.0) /
                (2pi), 1.0) for v in vertsn]
    return ecn, annulusn, cgensn, thetan, vertsn, angn
end

ec3, annulus3, cgens3, theta3, verts3, ang3 = circ_annulus(12)
cut3 = sparse_get_nz_column(cgens3[2], 1)
println("lifted cocycle values: ",
        [(ec3.labels[k], sparse_get_column(cgens3[2], 1)[k]) for k in cut3])
println("vertices: ", length(verts3), ", theta in [",
        minimum(theta3[verts3]), ", ", maximum(theta3[verts3]), ")")
for s in (1, -1)
    println("spread of theta - ", s, " * angle: ",
            circ_spread(theta3[verts3], s .* ang3))
end
ec12 = create_simplicial_rectangle(12, 12, euclidean=true)
println("same labels as the GF(2) complex: ", ec3.labels == ec12.labels)
incs = Float64[]
for k in annulus3
    ec3.dimensions[k] == 1 || continue
    bd = sparse_get_nz_column(ec3.boundary, k)
    push!(incs, abs(mod(theta3[bd[1]] - theta3[bd[2]] + 0.5, 1.0) - 0.5))
end
println("largest increment along an edge: ", maximum(incs), ", smallest: ",
        minimum(incs), ", 1/(2 pi 2.5 / sqrt 2): ", 1 / (2pi * 2.5))
println("NaN outside: ", count(isnan, theta3), " of ", ec3.ncells,
        " cells, annulus ", length(annulus3))

# The windings along the homology generator and along the outer ring
# of vertices

gens3 = homology_generators(ec3, annulus3)
z3 = sparse_get_column(gens3[2], 1)
wind = 0.0
for k in sparse_get_nz_column(gens3[2], 1)
    bd = sparse_get_nz_column(ec3.boundary, k)
    bcol = sparse_get_column(ec3.boundary, k)
    a, b = bd[bcol[bd] .== 1][1], bd[bcol[bd] .!= 1][1]
    inc = mod(theta3[a] - theta3[b] + 0.5, 1.0) - 0.5
    coef = z3[k] == 2 ? -1 : z3[k]
    global wind += coef * inc
end
println("winding along the homology generator: ", round(wind, digits=10),
        ", pairing over GF(3): ",
        full_from_sparse(sparse_transpose(cgens3[2]) * gens3[2]))

for n in (24, 48, 96)
    _, _, _, thetan, vertsn, angn = circ_annulus(n)
    println("n = ", n, ": spread ", circ_spread(thetan[vertsn], -1 .* angn),
            " / ", circ_spread(thetan[vertsn], angn))
end

# The figure: theta on the annulus with the wall, and theta against
# the polar angle

# The cyclic color scale runs once around the hue circle at constant
# lightness 75 and chroma 55 in the CIE LCh color space. All colors are
# equally light, so that black lines and labels stand out everywhere,
# and equal steps in theta give similar changes of color.

cmap = cgrad([Plots.LCHab(75, 55, h) for h in range(0, 360, length=37)])
p1 = gen_plot_values(ec3, annulus3, theta3, cmap)
xs, ys = Float64[], Float64[]
for k in cut3
    a, b = ec3.coords[k]
    push!(xs, a[1], b[1], NaN)
    push!(ys, a[2], b[2], NaN)
end
Plots.plot!(p1, xs, ys, linecolor=:black, linewidth=4)
_, _, _, theta48, verts48, ang48 = circ_annulus(48)
p2 = Plots.scatter(ang48, theta48[verts48], markersize=1.5, markerstrokewidth=0,
                   color=:gray60, label="48 x 48", xlabel="polar angle / 2pi",
                   ylabel="theta", legend=:topright, aspect_ratio=:equal,
                   xlims=(0, 1), ylims=(0, 1))
Plots.scatter!(p2, ang3, theta3[verts3], markersize=3, markerstrokewidth=0,
               color=:crimson, label="12 x 12")
p = Plots.plot(p1, p2, layout=(1, 2), size=(900, 450))
savefig(p, joinpath(imgdir, "coh_circular_annulus.png"))

# The relaxation picture: all vertices start at the angle zero, and in
# every step each vertex moves to the average of its neighbors, where a
# neighbor across the wall counts one turn ahead or behind (Jacobi
# iteration for the normal equations)

function circ_relax(ec, cells, alpha, nsteps)
    #
    # Run nsteps Jacobi steps from zero, and return the circular
    # coordinates on all cells of the closed set cells
    #
    verts = [k for k in cells if ec.dimensions[k] == 0]
    nbrs = Dict(v => Tuple{Int,Float64}[] for v in verts)
    for k in cells
        ec.dimensions[k] == 1 || continue
        bd = sparse_get_nz_column(ec.boundary, k)
        bcol = sparse_get_column(ec.boundary, k)
        w, v = bd[bcol[bd] .== 1][1], bd[bcol[bd] .!= 1][1]
        a = alpha[k] == 2 ? -1.0 : Float64(alpha[k])
        push!(nbrs[v], (w, a))
        push!(nbrs[w], (v, -a))
    end
    f = Dict(v => 0.0 for v in verts)
    for _ in 1:nsteps
        f = Dict(v => sum(f[u] + a for (u, a) in nbrs[v]) / length(nbrs[v])
                 for v in verts)
    end
    theta = fill(NaN, ec.ncells)
    for k in cells
        vs = ec.dimensions[k] == 0 ? [k] :
             unique(reduce(vcat, [sparse_get_nz_column(ec.boundary, e)
                                  for e in sparse_get_nz_column(ec.boundary, k)];
                           init=sparse_get_nz_column(ec.boundary, k)))
        vs = [u for u in vs if ec.dimensions[u] == 0]
        vals = [f[u] for u in vs]
        theta[k] = mod(atan(sum(sinpi.(2 .* vals)), sum(cospi.(2 .* vals))) /
                       (2pi), 1.0)
    end
    return theta
end

relaxsteps = (0, 10, 100, 2000)
panels = []
for ns in relaxsteps
    thetar = circ_relax(ec3, annulus3, sparse_get_column(cgens3[2], 1), ns)
    vr = [v for v in annulus3 if ec3.dimensions[v] == 0]
    println("relaxation after ", ns, " steps, spread against theta: ",
            circ_spread(thetar[vr], theta3[vr]))
    title = ns == 0 ? "start" : (ns == last(relaxsteps) ? "equilibrium" :
                                 "$ns steps")
    pr = Plots.plot(aspect_ratio=:equal, framestyle=:none, legend=false,
                    title=title, titlefontsize=11)
    gen_plot_values(ec3, annulus3, thetar, cmap, p=pr)
    Plots.plot!(pr, xs, ys, linecolor=:black, linewidth=3)
    push!(panels, pr)
end
p = Plots.plot(panels..., layout=(1, 4), size=(1200, 330))
savefig(p, joinpath(imgdir, "coh_circular_relax.png"))

# ------------------------------------------------------------------
# Example 7: Circular coordinates on the torus
# ------------------------------------------------------------------

println("\n=== Example 7: circular coordinates on the torus ===")

n = 12
tlab(v) = join(Char.(Int('A') .+ mod.(v, n)))
tlabels = [tlab([i, j]) for i in 0:n-1 for j in 0:n-1]
tsimplices = Vector{Vector{String}}()
tpos = Vector{Vector{Vector{Float64}}}()
for i in 0:n-1, j in 0:n-1
    push!(tsimplices, [tlab([i, j]), tlab([i+1, j]), tlab([i+1, j+1])])
    push!(tpos, [[i, j], [i+1, j], [i+1, j+1]] .* 1.0)
    push!(tsimplices, [tlab([i, j]), tlab([i, j+1]), tlab([i+1, j+1])])
    push!(tpos, [[i, j], [i, j+1], [i+1, j+1]] .* 1.0)
end
t2 = create_simplicial_complex(tlabels, tsimplices, p=0)
println("cells: ", t2.ncells, ", per dimension: ",
        [count(==(d), t2.dimensions) for d in 0:2])
cgenst = cohomology_generators(t2)
println("cohomology: ", [g.ncol for g in cgenst])
t2all = collect(1:t2.ncells)
thetat = [circular_coordinates(t2, sparse_get_column(cgenst[2], j))
          for j in 1:2]
println("same as with subc: ", thetat[1] == circular_coordinates(t2, t2all,
        sparse_get_column(cgenst[2], 1)))

# Windings along the horizontal and vertical loops of the grid

function circ_loop_winding(theta, vlabels)
    #
    # Compute the winding of circular coordinates along a closed loop
    # of vertices
    #
    w = 0.0
    m = length(vlabels)
    for k in 1:m
        a = t2.indices[vlabels[k]]
        b = t2.indices[vlabels[mod1(k + 1, m)]]
        w += mod(theta[b] - theta[a] + 0.5, 1.0) - 0.5
    end
    return round(Int, w)
end

hloop = [tlab([i, 0]) for i in 0:n-1]
vloop = [tlab([0, j]) for j in 0:n-1]
wmat = [circ_loop_winding(thetat[j], loop) for j in 1:2, loop in (hloop, vloop)]
println("windings (rows: coordinates, columns: horizontal, vertical loop):")
coh_show(wmat)
println("cocycle sizes: ",
        [length(sparse_get_nz_column(cgenst[2], j)) for j in 1:2])

# Values along the first row of vertices

for j in 1:2
    println("theta ", j, " along the bottom row: ",
            round.([thetat[j][t2.indices[l]] for l in hloop], digits=3))
    println("theta ", j, " along the left column: ",
            round.([thetat[j][t2.indices[l]] for l in vloop], digits=3))
end

# The figure: both coordinates, each with its cocycle in black. An edge
# on the periodic boundary of the square is drawn on both sides.

panels = []
for j in 1:2
    pt = Plots.plot(aspect_ratio=:equal, framestyle=:none, legend=false,
                    title="theta $j", titlefontsize=11)
    cedges = Set(sparse_get_nz_column(cgenst[2], j))
    xs, ys = Float64[], Float64[]
    for (s, pos) in zip(tsimplices, tpos)
        vals = [thetat[j][t2.indices[v]] for v in s]
        cm = mod(atan(sum(sinpi.(2 .* vals)), sum(cospi.(2 .* vals))) /
                 (2pi), 1.0)
        col = cmap[cm]
        Plots.plot!(pt, [q[1] for q in pos[[1, 2, 3, 1]]],
                    [q[2] for q in pos[[1, 2, 3, 1]]], seriestype=:shape,
                    fillcolor=col, linecolor=:gray40, linewidth=0.3)
        for (a, b) in ((1, 2), (2, 3), (1, 3))
            e = t2.indices[join(sort([s[a], s[b]]))]
            e in cedges || continue
            push!(xs, pos[a][1], pos[b][1], NaN)
            push!(ys, pos[a][2], pos[b][2], NaN)
        end
    end
    Plots.plot!(pt, xs, ys, linecolor=:black, linewidth=3)
    push!(panels, pt)
end
p = Plots.plot(panels..., layout=(1, 2), size=(900, 450))
savefig(p, joinpath(imgdir, "coh_circular_torus.png"))

# ------------------------------------------------------------------
# Example 8: A bent periodic orbit
# ------------------------------------------------------------------

println("\n=== Example 8: bent periodic orbit ===")

function bentvf(x::Vector{Float64})
    #
    # Planar vector field whose periodic orbit is the level set
    # H = 1 of H(u,v) = u^2 + (v - u^2)^2
    #
    u, v = x
    w = v - u^2
    hu = 2.0 * u - 4.0 * u * w
    hv = 2.0 * w
    h = u^2 + w^2 - 1.0
    return [-hv - h * hu, hu - h * hv]
end

ec = create_simplicial_rectangle(38, 55, euclidean=true, p=0)
ec = rescale_coords(ec, [-1.9, -1.5], [1.9, 4.0])
tb = @elapsed begin
    fwd = planar_transitions(ec, bentvf)
    bwd = planar_transitions(ec, x -> -bentvf(x))
    mvf, dual = create_strong_mvf(ec, fwd, bwd)
    ms = morse_sets(ec, mvf)
end
println("cells: ", ec.ncells, ", multivectors: ", length(mvf),
        ", time ", round(tb, digits=1), " s")
coh_show([conley_index(ec, M) for M in ms])
U = ms[1]
println("Morse set: ", length(U), " cells, closed: ", lefschetz_is_closed(ec, U))
full = mvf_with_singletons(ec, mvf)
out, cell2mv, mouths = mvf_digraph(ec, full)
C = sort(unique(cell2mv[U]))
println("C: ", length(C), " multivectors")
cgens = cohomology_generators(ec, U)
coh_show([g.ncol for g in cgens])
alpha = sparse_get_column(cgens[2], 1)
println("cocycle: ", length(sparse_get_nz_column(cgens[2], 1)), " edges")
theta = circular_coordinates(ec, U, alpha)
for pp in (3, 4, 6, 8)
    labs, prm = cyclic_partition_circular(ec, full, C, theta, pp; out=out)
    r = check_cyclic_conditions(ec, full, C, labs, pp; out=out, mouths=mouths)
    println("circular p = ", pp, ": ", r)
end
labels, param = cyclic_partition_circular(ec, full, C, theta, 3; out=out)
ninc = 0
nedge = 0
pos = Dict(C[k] => k for k in 1:length(C))
for k in 1:length(C), w in out[C[k]]
    haskey(pos, w) || continue
    global nedge += 1
    inc = mod(param[pos[w]] - param[k] + 0.5, 1.0) - 0.5
    if inc < 0
        global ninc += 1
    end
end
println("edges in C: ", nedge, ", negative increments: ", ninc)
coh_show(cyclic_nonwinding_cycles(out, C, param))
for c in ([0.0, 0.0], [0.0, 0.5], [0.0, 1.0])
    for pp in (3, 4)
        la = cyclic_partition_angular(ec, full, C, pp; center=c)
        ra = check_cyclic_conditions(ec, full, C, la, pp; out=out, mouths=mouths)
        println("angular around ", c, ", p = ", pp, ": ", ra)
    end
end
values, diameters = check_brick_lyapunov(ec, full, C, bentvf)
println("brick lyapunov: ", minimum(values), " ", maximum(diameters))

# The figure: theta on the Morse set and the three circular sectors,
# together with the periodic orbit

orbit = [[cos(t), cos(t)^2 + sin(t)] for t in range(0, 2pi, length=400)]
uverts = [ec.coords[k][1] for k in U if ec.dimensions[k] == 0]
xlim = (minimum(q[1] for q in uverts) - 0.1, maximum(q[1] for q in uverts) + 0.1)
ylim = (minimum(q[2] for q in uverts) - 0.1, maximum(q[2] for q in uverts) + 0.1)
println("Morse set range: ", xlim, " ", ylim)
p1 = gen_plot_cells(ec, Vector{Int}[], Symbol[], Vector{Int}[], Symbol[])
gen_plot_values(ec, U, theta, cmap; p=p1)
seccolors = [:royalblue, :darkorange, :seagreen]
regions = [reduce(vcat, full[C[labels .== j]]) for j in 1:3]
p2 = gen_plot_cells(ec, regions, seccolors, Vector{Int}[], Symbol[])
for pl in (p1, p2)
    Plots.plot!(pl, [q[1] for q in orbit], [q[2] for q in orbit],
                linecolor=:black, linewidth=1.5, xlims=xlim, ylims=ylim)
end
p = Plots.plot(p1, p2, layout=(1, 2), size=(900, 520))
savefig(p, joinpath(imgdir, "coh_circular_periodic.png"))

# ------------------------------------------------------------------
# Example 9: The periodic orbits of the chapter on strong isolation
# ------------------------------------------------------------------

println("\n=== Example 9a: cyclevf ===")

ec  = create_simplicial_rectangle(30, 30, euclidean=true, p=0)
ec  = rescale_coords(ec, [0.0, 0.0], [4.0, 4.0])
fwd = planar_transitions(ec, cyclevf)
bwd = planar_transitions(ec, x -> -cyclevf(x))
mvf, dual = create_strong_mvf(ec, fwd, bwd)
ms = morse_sets(ec, mvf)
full = mvf_with_singletons(ec, mvf)
out, cell2mv, mouths = mvf_digraph(ec, full)
C = sort(unique(cell2mv[ms[1]]))
println("C: ", length(C))
cgens = cohomology_generators(ec, ms[1])
theta = circular_coordinates(ec, ms[1], sparse_get_column(cgens[2], 1))
for pp in (3, 4, 6, 8)
    labs, prm = cyclic_partition_circular(ec, full, C, theta, pp; out=out)
    r = check_cyclic_conditions(ec, full, C, labs, pp; out=out, mouths=mouths)
    la = cyclic_partition_angular(ec, full, C, pp; center=[2.0, 2.0])
    ra = check_cyclic_conditions(ec, full, C, la, pp; out=out, mouths=mouths)
    println("p = ", pp, ": circular ", (r.C2, r.C3, r.C4), r.fails,
            ", angular ", (ra.C2, ra.C3, ra.C4), ra.fails)
end
labels, param = cyclic_partition_circular(ec, full, C, theta, 4; out=out)
println("nonwinding: ", cyclic_nonwinding_cycles(out, C, param))

println("\n=== Example 9b: cyclevf3d ===")

function cyclevf3d(x::Vector{Float64})
    #
    # Vector field with an attracting periodic orbit in the plane x3 = 0
    #
    x1, x2, x3 = x
    r2 = x1^2 + x2^2
    return [-x2 - 4.0 * x1 * (r2 - 1.0), x1 - 4.0 * x2 * (r2 - 1.0), -x3]
end

dom = tetgen_domain_box([-2.0, -2.0, -1.0], [2.0, 2.0, 1.0])
res = tetgen_mesh(dom; maxvolume=0.005)
ec  = tetgen_to_simplicial(res)
ecq = tetgen_to_simplicial(res; p=0)
println("same labels: ", ec.labels == ecq.labels)
coh_show(lefschetz_cell_count(ec))
t3d = @elapsed begin
    mvf, dual = create_spatial_strong_mvf(ec, cyclevf3d)
    ms = morse_sets(ec, mvf)
end
println("mvf and Morse sets: ", round(t3d, digits=1), " s")
coh_show([conley_index(ec, M) for M in ms])
full = mvf_with_singletons(ec, mvf)
out, cell2mv, mouths = mvf_digraph(ec, full)
C = sort(unique(cell2mv[ms[1]]))
clU = lefschetz_closure(ec, ms[1])
println("U: ", length(ms[1]), " cells, closed: ", length(clU) == length(ms[1]),
        ", C: ", length(C))
tc = @elapsed begin
    cgens = cohomology_generators(ecq, clU)
    theta = circular_coordinates(ecq, clU, sparse_get_column(cgens[2], 1))
end
println("cohomology of cl U: ", [g.ncol for g in cgens], ", theta: ",
        round(tc, digits=2), " s")
for pp in (3, 4, 6, 8)
    labs, prm = cyclic_partition_circular(ec, full, C, theta, pp; out=out)
    r = check_cyclic_conditions(ec, full, C, labs, pp; out=out, mouths=mouths)
    println("p = ", pp, ": ", r)
end
labels, param = cyclic_partition_circular(ec, full, C, theta, 6; out=out)
println("nonwinding: ", cyclic_nonwinding_cycles(out, C, param))
npass = 0
for off in 0.0:0.05:0.95
    labs, prm = cyclic_partition_circular(ec, full, C, theta, 3; out=out,
                                              offset=off)
    r = check_cyclic_conditions(ec, full, C, labs, 3; out=out, mouths=mouths)
    if r.C2 && r.C3 && r.C4
        global npass += 1
    end
end
println("p = 3 passes for ", npass, " of 20 offsets")
