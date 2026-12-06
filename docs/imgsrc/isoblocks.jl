#
# Creation of the figures for the manual page on isolating blocks
#
# Run with an environment which contains ConleyDynamics, Plots,
# DelaunayTriangulation, and GLMakie. GLMakie is used instead of
# CairoMakie, since its depth buffer hides the covered mesh edges in
# the three-dimensional figure:
#
#    julia --project=<env> isoblocks.jl
#
# The figures are written to ../src/man/img, and the numbers which
# are quoted in the manual are printed.
#

using DelaunayTriangulation
using GLMakie
using Plots
using Random
using ConleyDynamics

ENV["GKSwstype"] = "100"
GLMakie.activate!()
imgdir = joinpath(@__DIR__, "..", "src", "man", "img")

# ------------------------------------------------------------------
# Example 1: The planar Forman vector field of example_forman2d
# ------------------------------------------------------------------

println("\n=== Example 1: example_forman2d ===")

ec, mvf = example_forman2d(euclidean=true)
A = ["ADE","EF","HI","F","G","I","J","FG","FI","GJ","IJ"]
B = ["D","E","BF","FGJ"]
S0 = ["ADE","DEH","EFI","EHI","DE","EF","EH","EI","FG","FI","GJ","HI","IJ",
      "F","G","I","J"]

S, d = largest_isoblock(ec, mvf, A, B; details=true)
println(d)
println("S = ", ec.labels[S])
println("exit set = ", ec.labels[lefschetz_clomo_pair(ec, S)[2]])
println("Inv S = S0: ", invariant_part(ec, mvf, S) == sort(convert_cells(ec, S0)))
println("Conley index: ", conley_index(ec, S))

Sa, da = largest_isoblock(ec, mvf, A, B; weight=:measure, details=true)
println("measure: ", da, " cells: ", length(Sa))
println("Sa = ", ec.labels[Sa])

kw = (mvf=mvf, A=A, B=B, size=(600, 480), titlefontsize=12)
savefig(plot_isoblock(ec, S0; kw..., title="isolated invariant set S0"),
        joinpath(imgdir, "isoblock_f2d_s0.png"))
savefig(plot_isoblock(ec, S; kw..., title="largest isolating block"),
        joinpath(imgdir, "isoblock_f2d_cells.png"))
savefig(plot_isoblock(ec, Sa; kw..., title="largest isolating block, weight=:measure"),
        joinpath(imgdir, "isoblock_f2d_area.png"))

p = Plots.plot(layout=(1, 2), size=(1000, 450))
plot_isoblock!(p[1], ec, S; mvf=mvf, A=A, B=B, title="weight=:cells")
plot_isoblock!(p[2], ec, Sa; mvf=mvf, A=A, B=B, title="weight=:measure", legend=false)
savefig(p, joinpath(imgdir, "isoblock_f2d_compare.png"))

# ------------------------------------------------------------------
# Example 2: Weights on a graded Delaunay mesh, trivial field
# ------------------------------------------------------------------

println("\n=== Example 2: graded Delaunay mesh ===")

rng = MersenneTwister(4)
pts = [(4.0 * rand(rng)^2, 2.0 * rand(rng)) for _ in 1:300]
append!(pts, [(0.0, 0.0), (4.0, 0.0), (0.0, 2.0), (4.0, 2.0)])
for u in range(0, 1, length=19)[2:end-1]
    append!(pts, [(4.0 * u^2, 0.0), (4.0 * u^2, 2.0), (0.0, 2.0 * u), (4.0, 2.0 * u)])
end
ecd = delaunay_to_simplicial(triangulate(pts))
bedges = [e for e in 1:ecd.ncells if ecd.dimensions[e] == 1 &&
                                     length(ecd.boundary.rows[e]) == 1]
Bd = sort(bedges[randperm(rng, length(bedges))[1:20]])
println("cells: ", ecd.ncells, ", triangles: ", count(==(2), ecd.dimensions),
        ", boundary edges: ", length(bedges))

function plot_removed(ec, S, B, title)
    #
    # Draw the cells of a trivial field which are not in the block
    #
    col = Dict(k => parse(Colorant, v) for (k, v) in pairs(ISOBLOCK_COLORS))
    function segs(cells)
        xs, ys = Float64[], Float64[]
        for c in cells
            v1, v2 = ec.coords[c]
            push!(xs, v1[1], v2[1], NaN)
            push!(ys, v1[2], v2[2], NaN)
        end
        return xs, ys
    end
    out = setdiff(1:ec.ncells, S)
    p = Plots.plot(segs(findall(==(1), ec.dimensions))...; color=:gray60, lw=0.5,
                   label="", aspect_ratio=:equal, framestyle=:none, size=(900, 520),
                   title=title, titlefontsize=12, legend=:outerbottom, legend_column=-1)
    tx, ty = Float64[], Float64[]
    for c in out
        ec.dimensions[c] == 2 || continue
        P = ec.coords[c]
        append!(tx, [q[1] for q in P])
        push!(tx, P[1][1], NaN)
        append!(ty, [q[2] for q in P])
        push!(ty, P[1][2], NaN)
    end
    if !isempty(tx)
        Plots.plot!(p, tx, ty; seriestype=:shape, fillcolor=col[:exit], fillalpha=0.8,
                    lw=0, label="removed triangles")
    end
    es = [c for c in out if ec.dimensions[c] == 1 && !(c in B)]
    if !isempty(es)
        Plots.plot!(p, segs(es)...; color=col[:exit], lw=2.5, label="removed edges")
    end
    Plots.plot!(p, segs(B)...; color=col[:B], lw=4, label="B")
    vs = [c for c in out if ec.dimensions[c] == 0]
    if !isempty(vs)
        Plots.scatter!(p, [ec.coords[c][1][1] for c in vs], [ec.coords[c][1][2] for c in vs];
                       color=col[:exit], ms=4.5, msw=0, label="removed vertices")
    end
    return p
end

tris = findall(==(2), ecd.dimensions)
area = sum(cell_measures(ecd, tris))
for wt in (:cells, :measure)
    Sd, dd = largest_isoblock(ecd, [], [], Bd; weight=wt, details=true)
    kept = [c for c in Sd if ecd.dimensions[c] == 2]
    println(rpad(repr(wt), 9), dd, " cells: ", length(Sd), " triangles: ", length(kept),
            " area: ", round(sum(cell_measures(ecd, kept)), digits=3), " of ", round(area, digits=3))
    savefig(plot_removed(ecd, Sd, Bd, "weight = $(repr(wt)): $(ecd.ncells - length(Sd)) cells removed"),
            joinpath(imgdir, "isoblock_delaunay_$(wt).png"))
end

# ------------------------------------------------------------------
# Example 3: A planar flow with two periodic orbits
# ------------------------------------------------------------------

println("\n=== Example 3: planar flow ===")

function samplevf2(x::Vector{Float64})
    x1, x2 = x
    c0 = x1*x1 + x2*x2
    c1 = (c0 - 4.0) * (c0 - 1.0)
    return [-(-x2 + x1*c1), -(x1 + x2*c1)]
end

lc, coords = create_cubical_rectangle(51, 51)
coordsN = convert_planar_coordinates(coords, [-4.0, -4.0], [4.0, 4.0])
mvff = create_planar_mvf(lc, coordsN, samplevf2)
ecf = lefschetz_to_euclidean(lc, coordsN)
ms = morse_sets(ecf, mvff)
cen = [sum(P) / length(P) for P in ecf.coords]
radius(m) = sum(sqrt(sum(abs2, cen[c])) for c in m) / length(m)
order = sortperm([radius(m) for m in ms])
origin, inner, outer = ms[order[1]], ms[order[2]], ms[order[3]]
println("cells: ", ecf.ncells, ", Morse sets: ", length.(ms[order]),
        ", Conley indices: ", [conley_index(ecf, m) for m in ms[order]])

S1, d1 = largest_isoblock(ecf, mvff, inner, vcat(origin, outer); details=true)
C1 = isoblock_component(ecf, mvff, S1, inner)
println("part 1: ", d1, " cells: ", length(S1), " component: ", length(C1),
        " Inv C = A: ", invariant_part(ecf, mvff, C1) == sort(inner),
        " CI: ", conley_index(ecf, C1))

A2 = vcat(origin, outer)
B2 = [c for c in 1:ecf.ncells if sqrt(sum(abs2, cen[c] .- [1.0, 0.0])) < 0.35]
S2, d2 = largest_isoblock(ecf, mvff, A2, B2; details=true)
I2 = invariant_part(ecf, mvff, S2)
println("part 2: |B| = ", length(B2), " ", d2, " removed besides B: ",
        length(setdiff(1:ecf.ncells, S2, B2)), " Inv S = A: ", I2 == sort(A2),
        " CI: ", conley_index(ecf, S2))
S2r, d2r = largest_isoblock(ecf, mvff, A2, B2; restarts=8, details=true)
println("part 2 with restarts=8: ", d2r)

kw = (mvf=mvff, size=(620, 620), titlefontsize=12)
savefig(plot_isoblock(ecf, C1; kw..., B=vcat(origin, outer),
                      title="component of the block around the unstable orbit"),
        joinpath(imgdir, "isoblock_flow_annulus.png"))
savefig(plot_isoblock(ecf, S2; kw..., B=B2, title="block avoiding a disk B"),
        joinpath(imgdir, "isoblock_flow_disk.png"))
savefig(plot_isoblock(ecf, S2; kw..., A=A2, B=B2, xlims=(-0.6, 2.2), ylims=(-1.4, 1.4),
                      title="zoom near B, with A outlined"),
        joinpath(imgdir, "isoblock_flow_zoom.png"))

# ------------------------------------------------------------------
# Example 4: A flow in three dimensions
# ------------------------------------------------------------------

println("\n=== Example 4: spatial flow ===")

samplevf3(x::Vector{Float64}) = [x[1] * (1.0 - x[1]^2), -x[2], -x[3]]

Random.seed!(3)
lc3, coords3 = create_cubical_box(15, 7, 7; randomize=0.2)
coords3N = convert_spatial_coordinates(coords3, [-1.5, -1.0, -1.0], [1.5, 1.0, 1.0])
mvf3 = create_spatial_mvf(lc3, coords3N, samplevf3)
ec3 = lefschetz_to_euclidean(lc3, coords3N)
ms3 = morse_sets(ec3, mvf3)
cen3 = [sum(P) / length(P) for P in ec3.coords]
xmean(m) = sum(cen3[c][1] for c in m) / length(m)
order3 = sortperm([xmean(m) for m in ms3])
left, mid, right = ms3[order3[1]], ms3[order3[2]], ms3[order3[3]]
A3 = vcat(left, mid)
B3 = [c for c in 1:ec3.ncells if sqrt(sum(abs2, cen3[c] .- [1.0, 0.0, 0.0])) < 0.45]
println("cells: ", ec3.ncells, ", Morse sets: ", length.(ms3[order3]),
        ", |A| = ", length(A3), ", |B| = ", length(B3))
S3, d3 = largest_isoblock(ec3, mvf3, A3, B3; weight=:measure, details=true)
collar = setdiff(1:ec3.ncells, S3, B3)
println(d3, " cells: ", length(S3), " collar: ", length(collar),
        " Inv S = A: ", invariant_part(ec3, mvf3, S3) == sort(A3))

function surface_edges(ec, cells)
    #
    # Edges of the surfaces drawn by plot_cells3d!: the boundary faces of
    # the three-dimensional cells of the set, and the two-dimensional cells
    # of the set which are not faces of its three-dimensional cells
    #
    inset = falses(ec.ncells)
    inset[cells] .= true
    is3(k) = inset[k] && ec.dimensions[k] == 3
    edges = Int[]
    for f in 1:ec.ncells
        ec.dimensions[f] == 2 || continue
        n = count(is3, ec.boundary.rows[f])
        if n == 1 || (n == 0 && inset[f])
            append!(edges, ec.boundary.columns[f])
        end
    end
    return unique(edges)
end

fig = Figure(size=(1400, 560))
Label(fig[0, 1:2], "cells outside the block, with A (green)"; fontsize=18, font=:bold)
lims = (-1.5, 1.5, -1.0, 1.0, -1.0, 1.0)
panels = ((B3, ISOBLOCK_COLORS.B, "the set B"), (collar, "#CC79A7", "the collar around B"))
for (k, (cells, col, name)) in enumerate(panels)
    ax = Axis3(fig[1, k]; aspect=:data, limits=lims, title=name)
    set_ambient_light!(ax.scene, RGBf(0.55, 0.55, 0.55))
    set_directional_light!(ax.scene; direction=Vec3f(0, 0, -1), camera_relative=true,
                           color=RGBf(0.6, 0.6, 0.6))
    for (c, cl) in ((cells, col), (A3, ISOBLOCK_COLORS.A))
        plot_cells3d!(ax, ec3, c; color=parse(Colorant, cl), alpha=1.0,
                      pdim=[false,false,true,true])
        segs = [Point3f(p...) for e in surface_edges(ec3, c) for p in ec3.coords[e]]
        linesegments!(ax, segs; color=:black, linewidth=0.8, depth_shift=-1f-4)
    end
end
save(joinpath(imgdir, "isoblock_spatial.png"), fig; px_per_unit=2)

# ------------------------------------------------------------------
# Timings
# ------------------------------------------------------------------

println("\n=== Timings ===")

for N in (100, 200, 400)
    lcr, coordsr = create_cubical_rectangle(N, N)
    coordsrN = convert_planar_coordinates(coordsr, [-4.0, -4.0], [4.0, 4.0])
    mvfr = create_planar_mvf(lcr, coordsrN, samplevf2)
    ecr = lefschetz_to_euclidean(lcr, coordsrN)
    cenr = [sum(P) / length(P) for P in ecr.coords]
    Br = [c for c in 1:ecr.ncells if sqrt(sum(abs2, cenr[c] .- [1.0, 0.0])) < 0.35]
    largest_isoblock(lcr, mvfr, [], Br)
    t = minimum(@elapsed(largest_isoblock(lcr, mvfr, [], Br)) for _ in 1:3)
    _, dr = largest_isoblock(lcr, mvfr, [], Br; details=true)
    println("N = ", N, ": cells ", lcr.ncells, ", time ", round(t, digits=3), " s, ",
            dr)
end
