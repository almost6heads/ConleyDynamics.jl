# [Isolating Blocks](@id isoblocks_chapter)

In the chapter on [Conley Theory](@ref) we saw that isolated invariant
sets are characterized as invariant sets which are locally closed and
``\mathcal{V}``-compatible. In applications one often faces a related
but different question. Given a part of the dynamics one is interested
in, and a part one would like to exclude, how can one find a large
region of the phase space which isolates the former and avoids the
latter? Such regions are called *isolating blocks*. Their invariant
part is always an isolated invariant set, and its Conley index can be
computed directly from the block. This chapter describes the notion
of an isolating block, the algorithm which
[ConleyDynamics.jl](https://almost6heads.github.io/ConleyDynamics.jl)
uses to find large isolating blocks, and the functions which are
provided for working with them. All of this is illustrated by a number
of examples.

## Isolating Blocks and Invariant Parts

Throughout this chapter let ``X`` denote a Lefschetz complex, and let
``\mathcal{V}`` be a multivector field on ``X``. Recall that a *path*
of ``\mathcal{V}`` is a sequence of cells in which every cell lies in
the closure of the previous cell, or in the same multivector as the
previous cell. The following notion was introduced in
[dey:etal:26b](@cite), see also [thorpe:wanner:p25a](@cite).

!!! tip "Definition: Isolating block"
    A set ``N \subset X`` is an *isolating block* for the multivector
    field ``\mathcal{V}``, if for every path ``x, y, z`` of
    ``\mathcal{V}`` with ``x, z \in N`` one also has ``y \in N``.

In other words, a path which leaves an isolating block cannot come
back to it in a single step. While this definition is formulated in
terms of the dynamics, isolating blocks can also be described in purely
combinatorial terms. The following result is
[dey:etal:26b; Proposition 4.3](@cite), and it can also be found in
[thorpe:wanner:p25a; Proposition 3.8](@cite).

!!! danger "Theorem: Characterization of isolating blocks"
    A set ``N \subset X`` is an isolating block for ``\mathcal{V}``
    if and only if the following two conditions hold:
    * ``N`` is ``\mathcal{V}``-compatible, i.e., it is a union of
      multivectors.
    * ``N`` is locally closed.

Comparing this result with the characterization of isolated invariant
sets in [Invariance and Conley Index](@ref), one can see that every
isolated invariant set is an isolating block. The converse is not true,
since an isolating block does not have to be invariant. In general, an
isolating block contains many cells which only pass through it, i.e.,
cells through which there is no essential solution which stays in the
block. The cells which do lie on such solutions form the invariant
part of the block, which was defined in [Invariance and Conley Index](@ref) as

```math
   \mathrm{Inv}_{\mathcal{V}}(N) =
   \left\{ x \in N \, : \,
      \text{there exists an essential solution }
      \rho : \mathbb{Z} \to N \text{ through } x
      \right\} \; .
```

The invariant part of an isolating block is locally closed and
``\mathcal{V}``-compatible, and it is therefore an isolated invariant
set. Moreover, the pair ``(\mathrm{cl}\, N, \mathrm{mo}\, N)`` is an
index pair for ``\mathrm{Inv}_{\mathcal{V}}(N)``, see
[dey:etal:26b; Proposition 4.17](@cite). This has an important
consequence: The Conley index of the invariant part can be computed
from the block itself, since one has

```math
   CH_*\left( \mathrm{Inv}_{\mathcal{V}}(N) \right) \cong
   H_*(\mathrm{cl}\, N, \mathrm{mo}\, N) \cong H_*(N) \; .
```

In particular, if an isolating block ``N`` contains a set of interest
``A``, and avoids an unwanted set ``B``, then its invariant part is an
isolated invariant set which captures all the dynamics in ``N``, and
its Conley index is given by `conley_index(lc, N)`. The *mouth*
``\mathrm{mo}\, N = \mathrm{cl}\, N \setminus N`` of the block is also
called its *exit set*, since every path which leaves ``N`` has to pass
through it.

## Finding a Large Isolating Block

The function [`largest_isoblock`](@ref) addresses the following
optimization problem. Given two sets of cells ``A`` and ``B``, and a
nonnegative weight ``w(x)`` for every cell ``x \in X``, find an
isolating block ``N`` with

```math
   A \subset N \; , \qquad
   N \cap B = \emptyset \; , \qquad
   w(N) = \sum_{x \in N} w(x) \; \to \; \max \; .
```

The set ``A`` may be empty. Since an isolating block is a union of
multivectors, it cannot contain any cell of a multivector which meets
``B``, i.e., one can replace ``B`` by the union ``B'`` of all
multivectors which meet ``B``. The function is called as

```julia
S = largest_isoblock(lc, mvf, A, B)
S, details = largest_isoblock(lc, mvf, A, B; details=true)
```

where `lc` is the Lefschetz complex, `mvf` the multivector field (as
usual, only the nontrivial multivectors are listed), and where the
cells in `A` and `B` can be given by indices or by labels. The function
returns the block as a sorted `Vector{Int}`. With the keyword
`details=true` it also returns an [`IsoblockDetails`](@ref) object with
three fields: The weight `value` of the block, an upper bound `upper`
for the weight of any feasible block, and the `status`, which is
`:optimal` if the two agree, `:bounded` if they do not, and `:infeasible`
if there is no isolating block which contains ``A`` and avoids ``B``.

For the *trivial multivector field*, in which every multivector is a
single cell, every locally closed set is an isolating block. A set is
locally closed if and only if it is the difference ``K \setminus D`` of
two closed sets ``D \subset K``. With indicator variables for ``K`` and
``D`` all constraints of the problem become implications, and the
problem is a maximum-weight closure problem. Such problems can be solved
exactly by computing one minimum cut in a network, and this is what
`largest_isoblock` does in this case.

For general multivector fields the additional requirement of
``\mathcal{V}``-compatibility makes the problem harder, and
`largest_isoblock` proceeds in four steps:

1. **Feasibility.** The smallest isolating block which contains ``A``
   is its *``\mathcal{V}``-hull* ``H``. It is obtained by repeatedly
   adding the multivectors of all cells, as well as all cells which
   lie between two cells of the set. The problem is feasible if and
   only if ``H`` does not meet ``B'``.
2. **Upper bound.** Ignoring the requirement of
   ``\mathcal{V}``-compatibility leads to the *relaxed problem*: Find
   the largest locally closed set which contains ``H`` and avoids
   ``B'``. This is again a maximum-weight closure problem, its optimal
   value is the upper bound `upper`, and if its solution happens to be
   ``\mathcal{V}``-compatible, then it is an optimal isolating block.
3. **Restricted problem.** The cells of a multivector, together with
   the face relation, generate a preorder on ``X``. Its strongly
   connected components can be collapsed, and every convex set of the
   resulting partial order is an isolating block. The largest such
   set is again found by one minimum cut.
4. **Greedy augmentation.** Both the solution of the restricted problem
   and the hull ``H`` are enlarged by adding whole multivectors, the
   heaviest first, as long as the set stays locally closed. The better
   of the two results is returned.

The returned block is always feasible, and its weight lies between the
optimal weight and the upper bound. With the keyword `restarts=k` the
greedy step is repeated `k` more times in random orders, and the best
block is kept. The restarts stop as soon as the block is optimal. The
random orders are drawn from the keyword `rng`, whose default is a
generator with a fixed seed, so that the results are reproducible.

The keyword `weight` selects the weight criterion:

* `weight=:cells` (default): Every cell has weight one, i.e., the number
  of cells is maximized.
* `weight=:measure`: Every cell of top dimension is weighted by its
  length, area, or volume, and all other cells have weight zero. This
  requires an `EuclideanComplex`, and the measures are computed by
  [`cell_measures`](@ref).
* `weight=w` with a vector `w` which contains one nonnegative weight
  for every cell.
* `weight=f` with a function `f` which assigns a nonnegative weight to
  every cell index.

Weights which are not integers are scaled to integers with a relative
resolution of about ``10^{-6}``, and the values in the details are
reported in the original units. If some cells have weight zero, then
ties are broken in favor of blocks with more cells.

## Example: A Planar Forman Vector Field

Our first example is the planar Forman vector field created by
[`example_forman2d`](@ref), which is discussed in detail in
[A Planar Forman Vector Field](@ref). Its Conley-Morse graph contains
a gray region with four Morse sets, namely the critical cells `ADE`,
`EF`, and `HI`, as well as a periodic orbit. We look for an isolating
block which contains these four Morse sets, and which avoids the
remaining four Morse sets `D`, `E`, `BF`, and `FGJ`:

```julia
julia> lc, mvf = example_forman2d();

julia> A = ["ADE","EF","HI","F","G","I","J","FG","FI","GJ","IJ"];

julia> B = ["D","E","BF","FGJ"];

julia> S, d = largest_isoblock(lc, mvf, A, B; details=true);

julia> d
IsoblockDetails
  status: bounded
  value:  25  (upper bound 33)

julia> lc.labels[S]
25-element Vector{String}:
 "B"
 "C"
 "F"
 "G"
 "H"
 "I"
 "J"
 "AB"
 "BC"
 "DE"
 "DH"
 "EF"
 "EH"
 "EI"
 "FG"
 "FI"
 "FJ"
 "GJ"
 "HI"
 "IJ"
 "ADE"
 "DEH"
 "EFI"
 "EHI"
 "FIJ"

julia> lc.labels[lefschetz_clomo_pair(lc, S)[2]]
5-element Vector{String}:
 "A"
 "D"
 "E"
 "AD"
 "AE"
```

The block consists of 25 of the 39 cells, and its exit set consists of
the three vertices `A`, `D`, and `E`, together with the two edges `AD`
and `AE`. The status `:bounded` indicates that the computed upper bound
of 33 cells is not attained. In this small example one can enumerate all
unions of the twelve multivectors which are neither contained in `A`
nor meet `B`. There are 120 feasible isolating blocks, and the largest
ones have 25 cells, so the returned block is in fact optimal. The
invariant part of the block turns out to be the isolated invariant set
``S_0`` which is shown in [A Planar Forman Vector Field](@ref):

```julia
julia> S0 = ["ADE","DEH","EFI","EHI","DE","EF","EH","EI","FG","FI","GJ",
             "HI","IJ","F","G","I","J"];

julia> invariant_part(lc, mvf, S) == sort(convert_cells(lc, S0))
true

julia> conley_index(lc, S)
3-element Vector{Int64}:
 0
 1
 0
```

Thus, the block isolates exactly the dynamics in the gray region of the
Conley-Morse graph, and its Conley index is the one of ``S_0``. The
following two figures show ``S_0`` and the block. They are created with
[`plot_isoblock`](@ref), which is described in more detail in
[Plotting Isolating Blocks](@ref). The multivectors of the invariant
part are shown in dark blue, the remaining multivectors of the block in
light blue, and the multivectors outside the block in gray. The exit set
is drawn in vermillion, the multivectors which meet `A` are outlined in
green, and the ones which meet `B` are hatched in orange.

![The isolated invariant set S0](img/isoblock_f2d_s0.png)

![The largest isolating block](img/isoblock_f2d_cells.png)

Notice that ``S_0`` is itself an isolating block, but it is not a
largest one. The largest block contains four additional multivectors
with a total of eight cells, through which solutions only pass. If one is interested in the area of
the block rather than in the number of its cells, then one can use the
keyword `weight=:measure`:

```julia
julia> lc, mvf = example_forman2d(euclidean=true);

julia> Sa, da = largest_isoblock(lc, mvf, A, B; weight=:measure, details=true);

julia> da
IsoblockDetails
  status: bounded
  value:  30000  (upper bound 35000)

julia> length(Sa)
25
```

Each of the triangles has area 5000 in the coordinates of this
example, and the resulting block contains six of them. An exhaustive
search again confirms that this is the largest possible area. The block
differs from the previous one, since it contains the triangle `ABE` and
the edge `AE` instead of the vertex `B` and the edge `AB`. Its
invariant part is again ``S_0``.

![The largest isolating block with respect to area](img/isoblock_f2d_area.png)

## Example: Choosing the Weight

The choice of the weight criterion can make a significant difference,
as the following example for the trivial multivector field shows. We
consider a Delaunay triangulation of the rectangle
``[0,4] \times [0,2]``, which is fine on the left and coarse on the
right, and we let ``B`` consist of 20 randomly chosen boundary edges.
The construction of the mesh uses the package
`DelaunayTriangulation.jl`, see also [Two-Dimensional Meshes](@ref):

```julia
using DelaunayTriangulation
using ConleyDynamics
using Random

rng = MersenneTwister(4)
pts = [(4.0 * rand(rng)^2, 2.0 * rand(rng)) for _ in 1:300]
append!(pts, [(0.0, 0.0), (4.0, 0.0), (0.0, 2.0), (4.0, 2.0)])
for u in range(0, 1, length=19)[2:end-1]
    append!(pts, [(4.0 * u^2, 0.0), (4.0 * u^2, 2.0), (0.0, 2.0 * u), (4.0, 2.0 * u)])
end
ec = delaunay_to_simplicial(triangulate(pts))

bedges = [e for e in 1:ec.ncells if ec.dimensions[e] == 1 &&
                                    length(ec.boundary.rows[e]) == 1]
B = sort(bedges[randperm(rng, length(bedges))[1:20]])

Sc, dc = largest_isoblock(ec, [], [], B; details=true)
Sm, dm = largest_isoblock(ec, [], [], B; weight=:measure, details=true)
```

The complex has 2083 cells, among them 670 triangles. Since the
multivector field is trivial, both blocks are optimal, i.e., both have
status `:optimal`. Every isolating block has to avoid the edges in
``B``. Removing only such an edge does not lead to a locally closed set,
since the edge lies between the triangle above it and its two vertices.
Since every edge in ``B`` lies on the boundary of exactly one triangle,
there are two ways to resolve this. Either one also removes the triangle
above the edge, or one also removes the two vertices of the edge. In
the first case the remaining set is closed, and in the second case its
mouth consists of the edge and its two vertices, which is closed. For
the criterion `:cells` the first option is better, since it removes one
additional cell per edge instead of two. The optimal block therefore
removes 20 triangles in addition to ``B``, which reduces the area from
8 to 7.857:

![Cells removed for the weight :cells](img/isoblock_delaunay_cells.png)

For the criterion `:measure`, however, the triangles carry the whole
weight, and the optimal block keeps all 670 triangles and thus the full
area 8. Instead, it removes the 39 vertices of the edges in ``B``, i.e.,
59 cells in total, including ``B``. This costs more cells, but no area:

![Cells removed for the weight :measure](img/isoblock_delaunay_measure.png)

Functions provide a flexible way to weigh cells. For example,
`weight = c -> ec.dimensions[c] == 2` counts the triangles in the block,
while `weight = c -> 1 + 9 * (ec.dimensions[c] == 2)` counts all cells,
but gives the triangles ten times the weight of the other cells.

## Example: A Planar Flow

Isolating blocks are particularly useful for multivector fields which
are created from a flow, as described in [Flow Examples](@ref). We
consider the planar vector field

```julia
function samplevf2(x::Vector{Float64})
    x1, x2 = x
    c0 = x1*x1 + x2*x2
    c1 = (c0 - 4.0) * (c0 - 1.0)
    return [-(-x2 + x1*c1), -(x1 + x2*c1)]
end
```

which has a stable equilibrium at the origin, an unstable periodic
orbit of radius one, and a stable periodic orbit of radius two. On a
cubical grid over ``[-4,4]^2`` one obtains the multivector field and
its Morse sets via

```julia
lc, coords = create_cubical_rectangle(51, 51)
coordsN = convert_planar_coordinates(coords, [-4.0, -4.0], [4.0, 4.0])
mvf = create_planar_mvf(lc, coordsN, samplevf2)
ec = lefschetz_to_euclidean(lc, coordsN)
ms = morse_sets(ec, mvf)
```

The complex has 10609 cells, and there are three Morse sets. Sorted by
their distance from the origin, they consist of 9, 384, and 1192 cells,
and their Conley indices are ``[1,0,0]`` for the equilibrium,
``[0,1,1]`` for the unstable periodic orbit, and ``[1,1,0]`` for the
stable periodic orbit. In the following, `origin`, `inner`, and `outer`
denote these three Morse sets.

We first look for an isolating block which contains the unstable
periodic orbit and avoids the other two Morse sets:

```julia
S1, d1 = largest_isoblock(ec, mvf, inner, vcat(origin, outer); details=true)
C1 = isoblock_component(ec, mvf, S1, inner)
```

The returned block is optimal, and it consists of all 9408 cells which
are not in `B`. This is not surprising, since the complement of a union
of Morse sets is always an isolating block. However, most of this block
is unrelated to the unstable periodic orbit. The function
[`isoblock_component`](@ref) extracts the connected components of a
block which meet a given set, and every union of components of an
isolating block is again an isolating block. In our case, the component
`C1` of the periodic orbit is an annulus with 1296 cells. Its invariant
part is exactly the periodic orbit, and its Conley index is ``[0,1,1]``:

![The annulus around the unstable periodic orbit](img/isoblock_flow_annulus.png)

The problem becomes more interesting if ``B`` is not a union of Morse
sets. As an example, let ``A`` consist of the two attractors, and let
``B`` be the 65 cells whose centers lie in the disk of radius 0.35
around the point ``(1,0)`` on the unstable periodic orbit:

```julia
cen = [sum(P) / length(P) for P in ec.coords]
A2 = vcat(origin, outer)
B2 = [c for c in 1:ec.ncells if sqrt(sum(abs2, cen[c] .- [1.0, 0.0])) < 0.35]
S2, d2 = largest_isoblock(ec, mvf, A2, B2; details=true)
```

The disk lies on the unstable periodic orbit, so the block has to give
up a collar of further cells around ``B``, whose shape is determined by
the flow. The returned block has 10243 cells, while the upper bound is
10518. Thus, besides the 65 cells of ``B``, a collar of 301 cells is
removed. The invariant part of the block consists of the two attractors,
and the Conley index of the block is ``[2,1,0]``, which is the sum of
their indices. In this case, the keyword `restarts=8` does not lead to
a larger block.

![An isolating block which avoids a disk](img/isoblock_flow_disk.png)

The following zoom shows the disk ``B``, the collar, and the exit set of
the block. Note that the exit set consists of cells which lie in the
closure of the block, but not in the block itself.

![Zoom near the disk B](img/isoblock_flow_zoom.png)

## Example: A Flow in Three Dimensions

The functions work in the same way for complexes in three dimensions.
We consider the vector field

```math
   \dot{x}_1 = x_1 (1 - x_1^2) \; , \qquad
   \dot{x}_2 = -x_2 \; , \qquad
   \dot{x}_3 = -x_3 \; ,
```

which has a saddle at the origin, and two stable equilibria at
``(\pm 1, 0, 0)``. On a randomly perturbed cubical grid over
``[-1.5,1.5] \times [-1,1] \times [-1,1]`` we let ``A`` consist of the
Morse sets of the left equilibrium and of the saddle, while ``B``
consists of all cells whose centers lie in the ball of radius 0.45
around the right equilibrium:

```julia
using Random
samplevf3(x::Vector{Float64}) = [x[1] * (1.0 - x[1]^2), -x[2], -x[3]]

Random.seed!(3)
lc, coords = create_cubical_box(15, 7, 7; randomize=0.2)
coordsN = convert_spatial_coordinates(coords, [-1.5, -1.0, -1.0], [1.5, 1.0, 1.0])
mvf = create_spatial_mvf(lc, coordsN, samplevf3)
ec = lefschetz_to_euclidean(lc, coordsN)
ms = morse_sets(ec, mvf)
```

The complex has 6975 cells, and its three Morse sets have 27, 9, and
27 cells. With the Morse sets `left` and `mid` of the left equilibrium
and the saddle, we compute the block with the largest volume:

```julia
cen = [sum(P) / length(P) for P in ec.coords]
A = vcat(left, mid)
B = [c for c in 1:ec.ncells if sqrt(sum(abs2, cen[c] .- [1.0, 0.0, 0.0])) < 0.45]
S, d = largest_isoblock(ec, mvf, A, B; weight=:measure, details=true)
```

The block has volume 9.814, while the upper bound is 9.967. For
comparison, the total volume of the complex is 10.545. It is smaller
than the volume 12 of the box, since the vertices on the boundary are
perturbed as well, and `convert_spatial_coordinates` rescales the
coordinates so that only their extreme values reach the boundary of
the box. Besides the 208 cells of ``B``, a collar
of 403 cells is removed. The invariant part of the block contains not
only the two Morse sets in ``A``, but also the connecting orbits from
the saddle to the left equilibrium. In fact, it coincides with the
isolated invariant set `morse_interval(ec, mvf, [left, mid])`, which
consists of 150 cells. Its Conley index is trivial, since the
connection cancels the indices of the two equilibria. The following
figure is created with [`plot_cells3d!`](@ref), see
[Three-Dimensional Plotting with Makie](@ref), and it shows ``A`` in
green, ``B`` in orange, and the collar in vermillion:

![An isolating block in three dimensions](img/isoblock_spatial.png)

## Invariant Parts and Components

The function [`invariant_part`](@ref) determines the invariant part
``\mathrm{Inv}_{\mathcal{V}}(S)`` of an arbitrary set of cells ``S``,
which does not have to be locally closed or a union of multivectors.
It returns all cells of ``S`` which lie on an essential solution in
``S``. Computationally, these are the cells which can be reached from a
recurrent strongly connected component of the flow inside ``S``, and
from which such a component can be reached. A component is recurrent if
it meets at least two multivectors, or if it is contained in a critical
multivector. Note that criticality is a property of the whole
multivector, and not of its part in ``S``. For example, for the single
edge `ab` with the Forman arrow from `a` to `ab` one obtains:

```julia
julia> lc = create_simplicial_complex(["a","b"], [["a","b"]]);

julia> mvf = [["a","ab"]];

julia> lc.labels[invariant_part(lc, mvf, ["a","b","ab"])]
1-element Vector{String}:
 "b"

julia> invariant_part(lc, mvf, ["a","ab"])
Int64[]
```

If ``S`` is the whole complex, then its invariant part is the union of
all Morse sets and their connecting orbits, i.e., the result of
[`morse_interval`](@ref) applied to all Morse sets. If ``S`` is a Morse
set, then its invariant part is ``S`` itself.

The function [`isoblock_component`](@ref) expects an isolating block
``S``, and it raises an error if ``S`` is not locally closed or not a
union of multivectors. Two cells of ``S`` are called connected if one
is a facet of the other, or if they lie in the same multivector. The
call `isoblock_component(lc, mvf, S, A)` returns the union of all
components of ``S`` which meet ``A``, and every such union is again an
isolating block. If ``A`` is empty, then the heaviest component for the
given `weight` is returned. In the following example, the block consists
of an edge and a triangle, which form two components:

```julia
julia> lc = create_simplicial_complex(["1","2","3","4","5"],
                                      [["1","2"],["3","4","5"]]);

julia> S = collect(1:lc.ncells);

julia> lc.labels[isoblock_component(lc, [], S, ["1"])]
3-element Vector{String}:
 "1"
 "2"
 "12"

julia> length(isoblock_component(lc, [], S))
7
```

Applied to the result of `largest_isoblock`, this function is a
heuristic for finding a large connected isolating block.

## Plotting Isolating Blocks

For planar Euclidean complexes the function [`plot_isoblock`](@ref)
shows an isolating block together with the multivector field. It
requires `using Plots` before `using ConleyDynamics`, as described in
[Plots-Based Plotting](@ref). All figures of the planar examples in this
chapter were created with commands of the form

```julia
p = plot_isoblock(ec, S; mvf=mvf, A=A, B=B, size=(600, 480),
                  title="largest isolating block")
savefig(p, "isoblock.png")
```

Every multivector is drawn as a region, in the same way as in
[`plot_simplicial_mvf`](@ref), and its color indicates its role:

* Multivectors in the invariant part of ``S`` are dark blue, and the
  remaining multivectors of ``S`` are light blue.
* Multivectors outside of ``S`` are gray.
* The exit set ``\mathrm{cl}\, S \setminus S`` is drawn as vermillion
  edges and vertices.
* Multivectors which meet ``A`` are outlined in green, and multivectors
  which meet ``B`` are outlined and hatched in orange.
* If ``S`` is not a union of multivectors, then multivectors which lie
  only partly in ``S`` are cross-hatched and labeled as "split".

The invariant part is computed automatically. It can also be passed as
a set of cells with the keyword `inv`, and `inv=nothing` draws all
multivectors of the block in light blue. The keyword `tubefac` controls
the width of the multivector regions, and all other keyword arguments,
such as `size`, `title`, `legend`, `xlims`, or `ylims`, are passed to
`Plots.plot`. The function [`plot_isoblock!`](@ref) adds the plot to an
existing plot or subplot, which is useful for side-by-side comparisons.
The colors are taken from the color-blind safe palette of Okabe and Ito,
and they are available as [`ISOBLOCK_COLORS`](@ref), so that they can be
reused in other figures, as in the three-dimensional example above.

## Accuracy and Performance

For the trivial multivector field the result of `largest_isoblock` is
always optimal. For general multivector fields the returned block can
be smaller than the optimal one, and the status `:bounded` only means
that optimality could not be certified. In tests on small multivector
fields which are derived from flows and Forman vector fields, with
randomly chosen sets ``B`` and 504 feasible problems, the returned block
was smaller than the optimal block in 27 cases. With `restarts=4` this
number decreased to 16, and with `restarts=16` to 2. The gap between
the returned value and the upper bound is often larger than the gap to
the optimal value, since the relaxed problem ignores the multivectors.
In the first example of this chapter, for instance, the upper bound is
33, while the optimal block has 25 cells.

All steps of the algorithm are based on minimum cuts and graph searches,
and the running time grows almost linearly with the number of cells.
For the planar flow of the above example on finer grids, with ``B`` the
disk of radius 0.35, one obtains the following times on an Apple M2 Max:

| grid      | cells   | time     | value / upper |
|-----------|---------|----------|---------------|
| 100 × 100 | 40401   | 0.024 s  | 0.981         |
| 200 × 200 | 160801  | 0.118 s  | 0.984         |
| 400 × 400 | 641601  | 0.526 s  | 0.988         |

Each restart costs about as much as one greedy step, which is about a
quarter of the total time for large complexes.

## [References](@id refisoblocks)

See the [full bibliography](@ref References) for a complete list
of references cited throughout this documentation. This section cites
the following references:

```@bibliography
Pages = ["isoblocks.md"]
Canonical = false
```
