#
# Figure docs/src/man/img/strongmvf_cycle2d.png for the planar periodic
# orbit example in docs/src/man/strongmvf.md. Left: the Morse sets of the
# finest strongly accumulating multivector field, colored by their Conley
# indices. Right: the multivectors of the Morse set of the periodic orbit,
# colored by the four subcollections of the angular partition.
#
using Plots
using ConleyDynamics

function cyclevf(x::Vector{Float64})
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
println("Conley indices: ", [conley_index(ec, M) for M in ms])

full = mvf_with_singletons(ec, mvf)
out, cell2mv, mouths = mvf_digraph(ec, full)
C = sort(unique(cell2mv[ms[1]]))
labels = cyclic_partition_angular(ec, full, C, 4; center=[2.0, 2.0])
println(check_cyclic_conditions(ec, full, C, labels, 4; out=out, mouths=mouths))

# The four subcollections as cell sets, drawn as four regions
groups = [reduce(vcat, full[C[labels .== j]]) for j in 1:4]
labcolors = ["royalblue", "orange", "forestgreen", "crimson"]

p1 = plot_simplicial_morse(ec, ms; ci=true, pdim=[false,true,true])
p2 = plot_simplicial_mvf(ec, groups; mvfcolor=labcolors, mvfalpha=0.6,
                         tubefac=0.07, addcritical=false,
                         pdim=[false,true,false])

pall = plot(p1, p2, layout=(1,2), size=(1100, 560), dpi=250)
savefig(pall, "strongmvf_cycle2d.png")
