#
# Figure docs/src/man/img/strongmvf_cycle3d.png for the periodic orbit in
# three dimensions in docs/src/man/strongmvf.md. Left: the two Morse sets
# of the finest strongly accumulating multivector field, colored by their
# Conley indices and clipped at x2 = 0. Right, seen from above: the Morse
# set of the periodic orbit, split into the six subcollections used for
# the cyclic conditions.
#
using CairoMakie
using TetGen
using ConleyDynamics

function cyclevf3d(x::Vector{Float64})
    x1, x2, x3 = x
    r2 = x1^2 + x2^2
    return [-x2 - 4.0 * x1 * (r2 - 1.0), x1 - 4.0 * x2 * (r2 - 1.0), -x3]
end

dom = tetgen_domain_box([-2.0,-2.0,-1.0], [2.0,2.0,1.0])
res = tetgen_mesh(dom; maxvolume=0.005)
ec  = tetgen_to_simplicial(res)
println("cells: ", lefschetz_cell_count(ec))
mvf, dual = create_spatial_strong_mvf(ec, cyclevf3d)
ms = morse_sets(ec, mvf)
println("Conley indices: ", [conley_index(ec, M) for M in ms])

full = mvf_with_singletons(ec, mvf)
out, cell2mv, mouths = mvf_digraph(ec, full)
C = sort(unique(cell2mv[ms[1]]))
theta = zeros(length(C))
for (k, v) in enumerate(C)
    verts = lefschetz_skeleton(ec, full[v], 0)
    b = sum(ec.coords[w][1] for w in verts) / length(verts)
    theta[k] = mod(atan(b[2], b[1]) / (2pi), 1.0)
end
p = 6
labels = 1 .+ min.(p - 1, floor.(Int, p .* theta))
println(check_cyclic_conditions(ec, full, C, labels, p; out=out, mouths=mouths))

# The six subcollections as cell sets
groups = [reduce(vcat, full[C[labels .== j]]) for j in 1:p]
labcolors = [:royalblue, :orange, :forestgreen, :crimson, :purple, :gold]

fig = Figure(size=(1200, 550))
ax1 = Axis3(fig[1,1]; aspect=:data, azimuth=0.35pi,
            title="Morse sets, clipped at x₂ = 0")
plot_simplicial3d_morse!(ax1, ec, ms; ci=true, clip=([0,1,0], 0.0))
ax2 = Axis3(fig[1,2]; aspect=:data, elevation=1.2,
            title="Six subcollections, seen from above")
plot_simplicial3d_morse!(ax2, ec, groups; colors=labcolors)
for ax in (ax1, ax2)
    hidedecorations!(ax)
    hidespines!(ax)
end
save("strongmvf_cycle3d.png", fig; px_per_unit=1.5)
