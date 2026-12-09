# [Cohomology](@id cohomology_chapter)

Homology describes the holes of a Lefschetz complex by cycles, i.e.,
by chains which go around a hole. *Cohomology* describes the same holes
in a dual way, namely by functions on the cells of the complex which
measure them. For many students, cohomology appears more abstract than
homology, since its definition reverses all arrows. The goal of this
chapter is to make it more concrete. We will see that over a field
cohomology contains exactly the same information as homology, and that
its generators, the *cocycles*, have a natural geometric meaning: A
cocycle in dimension one is a barrier which counts how often a loop
crosses it. This point of view is the basis of circular coordinates,
which turn a cocycle into a map to the circle, see
[desilva:etal:11a](@cite).

In [ConleyDynamics.jl](https://almost6heads.github.io/ConleyDynamics.jl),
cohomology generators are computed by the function
[`cohomology_generators`](@ref). It has the same interface as the
function [`homology_generators`](@ref), which was discussed in the
section on [Homology Generators](@ref) in the chapter on homology. We
assume that the reader is familiar with that section, and we use the
notation of the chapter on homology throughout.

## Measuring Holes with Functions

Consider the annulus from the section on homology generators, which
is shown in the figure of the annulus cocycle. Its hole is detected by
the cycle drawn in red, which goes once around it. Now imagine a
barrier which runs from the inner boundary of the annulus to its outer
boundary, such as a wall. Every loop which goes once around the hole
has to cross this wall. A loop which does not go around the hole may
cross the wall as well, but then it has to cross it a second time to
get back, and if crossings are counted with a direction, then the two
crossings cancel. In other words, the number of crossings of a loop
with the wall, counted with directions, does not depend on the precise
form of the loop. It only depends on how often the loop winds around
the hole.

![The annulus with a cocycle (blue) and the cycle from the homology chapter (red)](img/coh_annulus.png)

In a Lefschetz complex, such a wall can be described by the edges which
it crosses. This is the set of blue edges in the figure of the annulus
cocycle. It forms a zigzag from the hole to the outer boundary, and
any loop around the hole has to use one of these edges. If we assign
the value one to these edges and the value zero to all other edges,
then we obtain a function on the edges of the complex. Evaluated on a
cycle over ``GF(2)``, i.e., summed over the edges of the cycle, it
counts the crossings modulo two. Over the rationals, the values are
``\pm 1``, depending on the direction in which the edge crosses the
wall. Such functions are called *cochains*, and the ones which describe
walls without ends inside the complex are called *cocycles*. The red
cycle uses exactly one of the blue edges, and therefore it crosses the
wall once.

The precise meaning of "without ends" is a local condition on the
triangles. Over ``GF(2)``, a wall which enters a triangle through one of
its edges has to leave it through another edge. Thus, every triangle
has to contain an even number of the selected edges, i.e., either none
of them or exactly two. It is this local condition which makes the
number of crossings independent of the precise form of the loop. Note
that a wall can end at the boundary of the annulus. In the triangulated
square which contains the annulus, the zigzag is not a cocycle, since it
ends at two triangles outside the annulus, which contain only one of
its edges each.

Not every cocycle detects a hole. For any set ``U`` of vertices, the
edges with exactly one vertex in ``U`` form a wall around ``U``, and
every closed loop crosses this wall an even number of times. Such
cocycles are called *coboundaries*, and they are the cohomological
counterparts of the boundaries in homology. The zigzag in the annulus
is not a coboundary, since it does not separate the annulus into two
parts. These observations will be made precise in the following.

## Cochains and Cohomology

Let ``X`` be a Lefschetz complex over the field ``F``, with chain groups
``C_k(X)`` and boundary maps ``\partial_k : C_k(X) \to C_{k-1}(X)``, as
in the chapter on homology. Cohomology is obtained by replacing every
chain group by its dual space, and every boundary map by its dual map.

!!! tip "Definition: Cochains and the coboundary"
    For ``k \in \mathbb{Z}``, the space of *``k``-cochains* is the dual
    space
    ```math
       C^k(X) = \mathrm{Hom}(C_k(X), F) ,
    ```
    i.e., a ``k``-cochain is a linear map ``\alpha : C_k(X) \to F``.
    Since the ``k``-cells form a basis of ``C_k(X)``, a ``k``-cochain is
    determined by its values on the ``k``-cells, and it can be viewed as
    a function ``\alpha : X_k \to F``. The *coboundary map*
    ``\delta^k : C^k(X) \to C^{k+1}(X)`` is defined by
    ```math
       (\delta^k \alpha)(c) = \alpha(\partial_{k+1} c)
       \quad\text{ for all }\quad
       c \in C_{k+1}(X) .
    ```
    On a ``(k+1)``-cell ``\tau`` one obtains
    ``(\delta^k \alpha)(\tau) = \sum_{\sigma} \kappa(\tau,\sigma)
    \alpha(\sigma)``, where the sum is over all ``k``-cells ``\sigma``.

In other words, the coboundary of a cochain adds up its values on the
faces of a cell, weighted by the incidence coefficients. If we identify
cochains with vectors of length ``|X_k|``, then the matrix of
``\delta^k`` is the transpose of the matrix of ``\partial_{k+1}``. In
[ConleyDynamics.jl](https://almost6heads.github.io/ConleyDynamics.jl),
the boundary matrix `lc.boundary` of a Lefschetz complex `lc` contains
all boundary maps at once, with rows and columns indexed by all cells.
Thus, if a cochain is stored as a vector or as a sparse column indexed
by all cells, then its coboundary is given by the product with
`sparse_transpose(lc.boundary)`. The cells on which the coboundary of a
single cell can be nonzero are returned by
[`lefschetz_coboundary`](@ref).

Since ``\partial_k \circ \partial_{k+1} = 0``, one immediately obtains
``\delta^{k+1} \circ \delta^k = 0``. This leads to the following
definition, which is completely analogous to the definition of
homology.

!!! tip "Definition: Cocycles, coboundaries, and cohomology"
    Let ``X`` be a Lefschetz complex over the field ``F``. Then
    the elements of ``Z^k(X) = \mathrm{ker}\; \delta^k`` are called
    the *``k``-cocycles* of ``X``, and the elements of
    ``B^k(X) = \mathrm{im}\; \delta^{k-1}`` are called the
    *``k``-coboundaries* of ``X``. Since ``B^k(X) \subset Z^k(X)``,
    one can define the quotient space
    ```math
       H^k(X) \; = \; Z^k(X) / B^k(X) ,
    ```
    which is called the *``k``-th cohomology group* of ``X``.

Note that the index has moved up, since the coboundary map increases
the dimension. In dimension zero, a cochain is a function on the
vertices, and its coboundary on an edge with vertices ``u`` and ``v`` is
``\pm(\alpha(v) - \alpha(u))``. Thus, a ``0``-cocycle is a function
which is constant on every connected component, and since there are no
``0``-coboundaries, these functions form the cohomology ``H^0(X)``. In
the top dimension of a complex, every cochain is a cocycle.

Homology and cohomology are connected by a pairing. If ``\alpha`` is a
``k``-cochain and ``c`` is a ``k``-chain, then one can simply evaluate
``\alpha`` on ``c``.

!!! tip "Definition: Kronecker pairing"
    For ``\alpha \in C^k(X)`` and ``c = \sum_i \gamma_i \sigma_i \in
    C_k(X)``, the *Kronecker pairing* is defined as
    ```math
       \langle \alpha, c \rangle = \alpha(c) =
       \sum_i \gamma_i \, \alpha(\sigma_i) \in F .
    ```
    If ``\alpha`` is a cocycle and ``z`` is a cycle, then
    ``\langle \alpha, z \rangle`` only depends on the classes
    ``[\alpha] \in H^k(X)`` and ``[z] \in H_k(X)``.

The last statement follows from the identities
``\langle \delta \beta, z \rangle = \langle \beta, \partial z \rangle = 0``
and ``\langle \alpha, \partial w \rangle = \langle \delta \alpha, w
\rangle = 0``. In the computations, if `cgens` and `gens` contain
cocycles and cycles as columns of sparse matrices, then all pairings
are the entries of the matrix `sparse_transpose(cgens) * gens`. In the
picture of the previous section, the pairing of the wall with a loop
is the number of crossings.

For the Conley index, we need cohomology for locally closed subsets,
and relative cohomology. As in the case of homology, both notions are
closely related.

!!! tip "Definition: Cohomology of locally closed sets and relative cohomology"
    Let ``A \subset X`` be a locally closed subset of a Lefschetz
    complex. Then ``A`` is again a Lefschetz complex, and its
    cohomology ``H^k(A)`` is defined as above, using only the cells
    in ``A``. For a closed subset ``Y \subset X``, the *relative
    cochains* are the cochains which vanish on ``Y``, i.e.,
    ```math
       C^k(X,Y) = \left\{ \alpha \in C^k(X) \; : \;
       \alpha(\sigma) = 0 \text{ for all } \sigma \in Y_k \right\} ,
    ```
    and the *relative cohomology* ``H^k(X,Y)`` is the cohomology of
    the cochain complex ``(C^k(X,Y), \delta)``.

The coboundary of a cochain which vanishes on ``Y`` vanishes on ``Y``
again, since the faces of a cell in the closed set ``Y`` lie in ``Y``.
Moreover, a cochain which vanishes on ``Y`` is just a cochain on the
open set ``X \setminus Y``, and its coboundary there only involves
cells of ``X \setminus Y``. Therefore, one has
``H^k(X,Y) = H^k(X \setminus Y)``, and in the same way, for a locally
closed set ``A`` one obtains ``H^k(A) = H^k(\mathrm{cl}\, A,
\mathrm{mo}\, A)``. This is the cohomological counterpart of the
corresponding statement for relative homology, but in cohomology it
holds on the level of cochains, without any quotient spaces.

## Homology and Cohomology over a Field

Over a field, the cohomology groups of a single complex, viewed as
vector spaces, contain no new information. This is a consequence of the universal coefficient
theorem, see [hatcher:02a; Section 3.1](@cite), but for the finite
dimensional spaces considered here, it is a simple fact of linear
algebra.

!!! danger "Theorem: Cohomology over a field"
    Let ``X`` be a Lefschetz complex over the field ``F``. Then the
    Kronecker pairing induces an isomorphism
    ```math
       H^k(X) \cong \mathrm{Hom}(H_k(X), F)
       \quad\text{ for all }\quad
       k \in \mathbb{Z} .
    ```
    In particular, the cohomology and the homology have the same
    Betti numbers, i.e., ``\dim H^k(X) = \beta_k(X)``. The same
    holds for locally closed subsets and for pairs.

The equality of the dimensions can be seen directly. Let ``n_k`` denote
the number of ``k``-cells, and let ``r_k`` denote the rank of the
matrix of ``\partial_k``. A matrix and its transpose have the same
rank, and therefore one has ``\dim Z^k(X) = n_k - r_{k+1}`` and
``\dim B^k(X) = r_k``. This gives ``\dim H^k(X) = n_k - r_{k+1} - r_k``,
which is the same as ``\dim H_k(X) = (n_k - r_k) - r_{k+1}``.

The isomorphism implies that the pairing between homology and
cohomology is nondegenerate. This gives a simple test for cohomology
generators, which is used throughout this chapter.

!!! danger "Theorem: Testing cohomology generators"
    Let ``z_1, \ldots, z_m`` be homology generators in dimension ``k``,
    where ``m = \beta_k(X)``, and let ``\alpha_1, \ldots, \alpha_m`` be
    ``k``-cocycles. Then the classes ``[\alpha_1], \ldots, [\alpha_m]``
    form a basis of ``H^k(X)``, if and only if the *pairing matrix*
    ```math
       P = \left( \langle \alpha_i, z_j \rangle \right)_{i,j=1}^m
    ```
    is nonsingular.

Note that the pairing matrix does not have to be the identity matrix.
If it is, then the two bases are called *dual bases*. Every basis of
cohomology can be turned into the dual basis of a given homology basis
by multiplying it with the inverse of ``P``, see also
[desilva:etal:11b](@cite) for the persistent version of these dualities.

Why should one compute cohomology at all, if it has the same Betti
numbers? There are two reasons. First, the cocycles are geometric
objects of their own, which are different from cycles, as we already
saw for the annulus. A cocycle in dimension one gives a wall, and from
an integral cocycle one can construct a map to the circle whose winding
along every loop is given by the pairing [desilva:etal:11a](@cite).
Second, cohomology carries additional algebraic structure, the *cup
product*, which can distinguish spaces with equal Betti numbers, see
[hatcher:02a; Section 3.2](@cite). We will see an example of this
below.

## Cohomology Generators

Cohomology generators are computed by the function
[`cohomology_generators`](@ref), which accepts the same arguments as
[`homology_generators`](@ref):

- The method `cohomology_generators(lc)` computes cocycles of the
  Lefschetz complex `lc`.
- The method `cohomology_generators(lc, subc)` computes cocycles of the
  locally closed subset `subc` of `lc`, i.e., by the above discussion,
  generators of the relative cohomology
  ``H^k(\mathrm{cl}\,\mathrm{subc}, \mathrm{mo}\,\mathrm{subc})``.
- The method `cohomology_generators(lc, subc, subc0)` computes
  generators of the relative cohomology of the pair
  ``(\mathrm{cl}\,\mathrm{subc}, \mathrm{cl}\,\mathrm{subc0})``.

The function returns a vector `cgens` of sparse matrices, where
`cgens[k+1]` contains the cocycles in dimension ``k`` as its columns,
and the rows are indexed by all cells of `lc`. The value of the
``j``-th cocycle on a cell is the corresponding entry in the ``j``-th
column. The optional argument `algorithm` selects either the Morse
reduction algorithm `"morse"`, which is the default, or the matrix
algorithm `"matrix"`. As for homology generators, the cocycles are not
unique, and the function does not try to find small ones.

**Example 1: The annulus.** The annulus from the beginning of this
chapter is created as in the section on homology generators:

```julia
ec = create_simplicial_rectangle(12, 12, euclidean=true)
bary(k) = sum(ec.coords[k]) / length(ec.coords[k])
rad(k) = sqrt(sum((bary(k) .- [6.0, 6.0]).^2))
ann = [k for k in 1:ec.ncells if ec.dimensions[k] == 2 && 2.5 <= rad(k) <= 5.5]
annulus = lefschetz_closure(ec, ann)
cgens = cohomology_generators(ec, annulus)
gens = homology_generators(ec, annulus)
```

The cocycle in dimension one is the zigzag shown in the figure of the
annulus cocycle. Over ``GF(2)``, it consists of the following ten edges:

```julia
julia> [g.ncol for g in cgens]
3-element Vector{Int64}:
 1
 1
 0

julia> ec.labels[sparse_get_nz_column(cgens[2], 1)]
10-element Vector{String}:
 "0508c0608b"
 "0508c0609b"
 "0509b0609b"
 "0509c0609b"
 "0509c0610b"
 "0510b0510c"
 "0510b0610b"
 "0510c0511b"
 "0511b0611b"
 "0511c0611b"

julia> full_from_sparse(sparse_transpose(cgens[2]) * gens[2])
1×1 Matrix{Int64}:
 1
```

All of these edges lie between the vertical lines ``x = 5`` and
``x = 6``, above the hole. The cycle from the homology chapter shares
exactly one edge with the cocycle, namely `"0509b0609b"`, and therefore
the pairing is one. The cocycle in dimension zero is the function which
is one on all ``196`` vertices of the annulus, i.e., the constant
function on its single connected component. Over the rationals, the
same ten edges are found, but now with coefficients ``\pm 1``, and the
pairing with the cycle is ``-1``. This is again nonzero, and the sign
only reflects the directions of the cycle and of the wall.

**Example 2: The torus.** For the torus from
[`simplicial_torus`](@ref), there are two independent walls, and they
are shown in the figure of the torus cocycles, together with the
cycles from the homology chapter. Over ``GF(2)`` one obtains:

```julia
julia> sc = simplicial_torus(2);

julia> cgens = cohomology_generators(sc);

julia> gens = homology_generators(sc);

julia> sc.labels[sparse_get_nz_column(cgens[2], 1)]
8-element Vector{String}:
 "23"
 "34"
 "35"
 "3d"
 "3e"
 "4a"
 "4b"
 "ae"

julia> sc.labels[sparse_get_nz_column(cgens[3], 1)]
1-element Vector{String}:
 "4ab"

julia> full_from_sparse(sparse_transpose(cgens[2]) * gens[2])
2×2 Matrix{Int64}:
 1  0
 0  1
```

![The two cocycles of the torus (blue), each with the cycle of the same index (red)](img/coh_torus.png)

In this case, the two bases are dual bases. The first cocycle shares
one edge with the first cycle, namely ``\mathrm{23}``, and two edges
with the second cycle, namely ``\mathrm{3e}`` and ``\mathrm{ae}``.
Since two crossings cancel over ``GF(2)``, the second pairing is zero.
The second cocycle shares no edge with the first cycle and three edges
with the second one. As the figure shows, the cocycles found by the
algorithm are not the smallest possible walls, but every triangle of
the torus contains either none or exactly two edges of each of them. The cocycle in dimension two is the function
which is one on the triangle ``\mathrm{4ab}``. Its pairing with the
fundamental cycle, the sum of all triangles, is one. Over the
rationals, one obtains the same supports with coefficients ``\pm 1``,
and the pairing matrix is again the identity matrix.

**Example 3: The three-dimensional torus.** The cohomology of the
three-dimensional torus ``T^3 = S^1 \times S^1 \times S^1`` is nonzero
in every dimension from zero to three, with Betti numbers ``1``, ``3``,
``3``, and ``1``. A small triangulation can be built from a periodic
grid of ``3 \times 3 \times 3`` vertices, by dividing every cube into
six tetrahedra along its main diagonal:

```julia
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
```

This complex has ``702`` cells, namely ``27`` vertices, ``189`` edges,
``324`` triangles, and ``162`` tetrahedra. Its homology over ``GF(2)``
is given by `[1, 3, 3, 1]`, and the same Betti numbers are obtained
over the rationals and over ``GF(3)``. The cohomology generators and
the pairing matrices in all dimensions are computed by

```julia
cgens = cohomology_generators(t3)
gens = homology_generators(t3)
[full_from_sparse(sparse_transpose(cgens[k]) * gens[k]) for k in 1:4]
```

In dimension one, the pairing matrix is

```julia
julia> full_from_sparse(sparse_transpose(cgens[2]) * gens[2])
3×3 Matrix{Int64}:
 0  1  1
 0  1  0
 1  0  1
```

This matrix is nonsingular over ``GF(2)``, and therefore the three
cocycles form a basis of ``H^1(T^3)``, even though the two bases are
not dual bases. The same is true in dimension two, where the pairing
matrix has rows ``(0,1,1)``, ``(1,0,0)``, and ``(1,0,1)``. In dimensions
zero and three, the pairing matrices are ``1 \times 1`` matrices with
entry one. The cocycles in dimension one consist of ``42``, ``42``, and
``52`` edges. In three dimensions, a wall is a surface, and a cocycle
in dimension one consists of the edges which cross it. In contrast,
the cycles in dimension one have only four or five edges each. In
dimension three, the situation is reversed: The fundamental cycle
consists of all ``162`` tetrahedra, while the cocycle is a single
tetrahedron, with the label `"120201220221"`. Similarly, the cocycle in
dimension zero is the constant function on all ``27`` vertices, while
the cycle in dimension zero is a single vertex.

**Example 4: The projective plane and the cup product.** For the
projective plane from [`simplicial_projective_plane`](@ref) over
``GF(2)``, the cohomology has the Betti numbers ``1``, ``1``, and ``1``,
and the cocycle in dimension one is shown in the figure of the
projective plane cocycle:

```julia
julia> rp = simplicial_projective_plane(2);

julia> cgens = cohomology_generators(rp);

julia> rp.labels[sparse_get_nz_column(cgens[2], 1)]
7-element Vector{String}:
 "23"
 "2d"
 "2e"
 "34"
 "35"
 "4c"
 "cd"
```

![The cocycle in dimension one of the projective plane (blue), and the cycle from the homology chapter (red)](img/coh_projective.png)

The cocycle consists of seven edges, and it shares the edge
``\mathrm{23}`` with the cycle, so that the pairing is one. By the
invariance of the pairing, every cycle which is homologous to the red
cycle, i.e., every loop which leaves the square on one side and comes
back on the opposite side, uses an odd number of edges of the
cocycle. Over the
rationals, there is no cocycle in dimensions one and two, as in the
case of homology.

The cohomology of the projective plane over ``GF(2)`` has the same
Betti numbers as the space obtained by gluing a circle and a sphere at
one point. Nevertheless, the two spaces are quite different, and
cohomology can tell them apart. For a simplicial complex with ordered
vertices, the *cup product* of two ``1``-cocycles ``\alpha`` and
``\beta`` is the ``2``-cocycle given by
``(\alpha \smile \beta)(v_0 v_1 v_2) = \alpha(v_0 v_1) \,
\beta(v_1 v_2)`` for every triangle with vertices
``v_0 < v_1 < v_2``, see [hatcher:02a; Section 3.2](@cite). In the
complex `rp`, the labels of all cells are sorted, so that we can use
the order of the characters in the labels. Then the cocycle ``\alpha``
from above is nonzero on both edges ``v_0 v_1`` and ``v_1 v_2`` for
exactly three triangles, namely ``\mathrm{235}``, ``\mathrm{34c}``, and
``\mathrm{4cd}``. Therefore, the pairing of ``\alpha \smile \alpha``
with the fundamental cycle, the sum of all triangles, is
``3 = 1`` in ``GF(2)``, i.e., the square of ``\alpha`` is nonzero in
``H^2``. For the circle glued to a sphere, on the other hand, the
square of every class in dimension one vanishes. Cup products are not
implemented in
[ConleyDynamics.jl](https://almost6heads.github.io/ConleyDynamics.jl),
but the computation above can be done in a few lines with the output
of [`cohomology_generators`](@ref). For discrete Morse theory and the
cup product see [forman:02a](@cite).

## Cohomology and the Conley Index

The Conley index of an isolated invariant set ``S`` of a multivector
field is the homology of the locally closed set ``S``, see the chapter
on [Conley Theory](@ref). By the results of this chapter, one can
equally well use cohomology, which over a field has the same Betti
numbers. The cocycles of an isolated invariant set are computed by
`cohomology_generators(lc, S)`. For the Forman vector field from
[`example_forman2d`](@ref), the Morse set of the periodic orbit gives

```julia
julia> lc, mvf = example_forman2d();

julia> M = ["F", "G", "I", "J", "FG", "FI", "GJ", "IJ"];

julia> cgens = cohomology_generators(lc, M);

julia> lc.labels[sparse_get_nz_column(cgens[1], 1)]
4-element Vector{String}:
 "F"
 "G"
 "I"
 "J"

julia> lc.labels[sparse_get_nz_column(cgens[2], 1)]
1-element Vector{String}:
 "FI"
```

The cocycle in dimension zero is the constant function on the four
vertices of the periodic orbit, while the cocycle in dimension one is
a single edge, which cuts the orbit open. Note the contrast to the
homology generator from the homology chapter, which consists of all
four edges. For the Morse sets with a single cell, such as
``\{\mathrm{ADE}\}`` and ``\{\mathrm{EF}\}``, the cocycle is the
function which is one on this cell.

![The Morse set of the periodic orbit (light orange) with its cocycle (blue) and cycle (red), and the cocycle of the focus (blue triangle)](img/coh_periodic.png)

For the planar vector field `cyclevf` from the section on
[Homology Generators](@ref), with the Morse sets `ms` computed there,
the cocycles are computed by

```julia
cgenp = cohomology_generators(ec, ms[1])
cgenf = cohomology_generators(ec, ms[4])
```

They are shown in the figure of the Morse set cocycles. The cocycle in
dimension one of the attracting periodic orbit consists of ``11``
edges, which form a wall across the annulus-shaped Morse set, to the
lower left of the focus. Its pairing with the cycle of the periodic
orbit is one. The cocycle in dimension zero is the constant function
on all ``396`` vertices of the Morse set. Finally, the cocycle in
dimension two of the unstable focus is the single triangle with the
label `"1616b1616c1617b"`, near the center ``(2,2)``.

The wall across the periodic orbit is the starting point for the
construction of an angular coordinate on the Morse set, which increases
by one whenever a solution crosses the wall. Such coordinates can be
used to divide the Morse set of a periodic orbit into sectors, without
any knowledge of the geometry of the orbit.

## How Cocycles Are Computed

The computation of cohomology generators can be reduced to the
computation of homology generators. If the cells of ``X`` are numbered
from ``1`` to ``n`` in an order which is compatible with the
dimensions, then the *dual complex* has the same cells in reversed
order, i.e., the cell ``k`` becomes the cell ``n+1-k``, and its boundary
matrix is the transpose of the boundary matrix of ``X``, with the rows
and columns reversed. This matrix is again strictly upper triangular,
and the dual complex is a Lefschetz complex in which the dimensions
are reversed. Its chains are the cochains of ``X``, and its boundary
map is the coboundary map of ``X``. Therefore, the homology generators
of the dual complex are the cohomology generators of ``X``.

For the algorithm `"matrix"`, this is all that is needed, since the
standard reduction algorithm can be applied to any strictly upper
triangular matrix. For the algorithm `"morse"`, the dual complex is
reduced by iterated Morse matchings, and the generators of the final
small complex are lifted back, exactly as described in the homology
chapter. That this gives correct cocycles follows from the duality of
discrete Morse theory, see [forman:02a; Section 3](@cite):

!!! danger "Theorem: Duality of Morse reductions"
    Let ``\mathcal{M}`` be an acyclic matching on a Lefschetz complex
    ``X``. Then ``\mathcal{M}`` is also an acyclic matching on the dual
    complex, with the same critical cells, and the Morse complex of the
    dual complex is the dual of the Morse complex of ``X``. The chain
    equivalences of the Morse reduction of ``X`` and of its dual
    complex are dual to each other.

The chain equivalences of a Morse reduction are described in
[harker:etal:14a; Theorem 3.10](@cite), and in an algebraic setting
for based complexes over arbitrary rings in [skoldberg:06a](@cite).
For filtrations, see [mischaikow:nanda:13a](@cite). Since the dual maps
are given by the transposed matrices, which have the same form as the
original ones, the lifts of cocycles can be computed by the same
algorithm and at the same cost as the lifts of cycles. For an
introduction to cohomology in persistence and its algorithms, see
[desilva:etal:11b](@cite).

The following table compares [`cohomology_generators`](@ref) with
[`homology_generators`](@ref) for the complexes from the section on
homology generators. All computations were performed over ``GF(2)``
with the algorithm `"morse"`, sequentially with Julia 1.13. The last
column contains the memory allocated by [`cohomology_generators`](@ref).

| complex                                        | cells     | `homology_generators` | `cohomology_generators` | memory  |
|:---------------------------------------------- | ---------:| ---------------------:| -----------------------:| -------:|
| closure of a planar periodic orbit Morse set   | 167,560   | 0.26 s                | 0.31 s                  | 0.2 GB  |
| closure of a periodic orbit Morse set in 3D    | 594,066   | 1.26 s                | 1.76 s                  | 1.0 GB  |
| three-dimensional torus, ``32^3`` cubes        | 851,968   | 2.31 s                | 2.16 s                  | 1.5 GB  |
| planar annulus, ``1200 \times 300`` squares    | 2,162,400 | 4.26 s                | 5.26 s                  | 3.3 GB  |

Thus, cohomology generators cost between ``0.9`` and ``1.4`` times as
much time as homology generators, and between ``10`` and ``23``
percent more memory. Note that the cocycles in dimension zero are
constant functions on whole connected components, and therefore they
contain all vertices of the complex. As for homology, the matrix algorithm is slower.
For the planar annulus with ``400 \times 100`` squares and ``240{,}800``
cells, it needs ``2.13`` s and ``1{,}105`` MB, compared to ``0.37`` s
and ``367`` MB for the Morse algorithm.

## Functions for Cohomology

The following functions are related to cohomology:

- [`cohomology_generators`](@ref) computes cocycles which represent a
  basis of the cohomology of a Lefschetz complex, of a locally closed
  subset, or of a pair.
- [`homology_generators`](@ref) computes the corresponding cycles in
  homology, and [`homology`](@ref) and [`relative_homology`](@ref)
  compute the Betti numbers, which are the same for homology and
  cohomology over a field.
- [`lefschetz_coboundary`](@ref) returns the cells on which the
  coboundary of a single cell can be nonzero.
- [`sparse_transpose`](@ref) transposes a sparse matrix. The product
  `sparse_transpose(lc.boundary) * cgens[k+1]` evaluates the coboundary
  of cocycles, and `sparse_transpose(cgens[k+1]) * gens[k+1]` computes
  the matrix of the Kronecker pairing.

## [References](@id refcohomology)

See the [full bibliography](@ref References) for a complete list
of references cited throughout this documentation. This section cites
the following references:

```@bibliography
Pages = ["cohomology.md"]
Canonical = false
```
