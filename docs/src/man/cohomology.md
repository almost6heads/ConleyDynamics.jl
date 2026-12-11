# [Cohomology](@id cohomology_chapter)

Homology describes the holes of a Lefschetz complex by cycles, i.e.,
by chains which go around a hole. *Cohomology* describes the same holes
in a dual way, namely by functions on the cells of the complex which
measure them. For many students, cohomology appears more abstract than
homology, since its definition reverses all arrows. The goal of this
chapter is to make it more concrete. We will see that over a field
cohomology groups are isomorphic to the homology groups as vector
spaces, and that their representatives, the *cocycles*, have a natural
geometric meaning. For example, a cocycle in dimension one is a barrier
which counts how often a loop crosses it. This point of view is the basis
of circular coordinates, which turn a cocycle into a map to the circle, see
[desilva:etal:11a](@cite). At the end of the chapter, such coordinates
are used to divide the Morse set of a periodic orbit into sectors, which
can be used to verify the existence of the periodic orbit.

In [ConleyDynamics.jl](https://almost6heads.github.io/ConleyDynamics.jl),
cohomology generators are computed by the functions
[`cohomology_generators`](@ref) and
[`relative_cohomology_generators`](@ref). They have the same
interface as the functions [`homology_generators`](@ref) and
[`relative_homology_generators`](@ref), which were discussed in the
section on [Homology Generators](@ref) in the homology chapter, and
they return their results in the same format. Circular coordinates are
computed from a generator of the first cohomology by the function
[`circular_coordinates`](@ref). We assume that the reader is familiar
with the section on homology generators, and we use the notation of
the chapter on homology throughout.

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
cycle over ``GF(2),`` i.e., summed over the edges of the cycle, it
counts the crossings modulo two. Over the rationals, the values are
``\pm 1,`` depending on the direction in which the edge crosses the
wall. Such functions are called *cochains*, and the ones which describe
walls without ends inside the complex are called *cocycles*. The red
cycle uses exactly one of the blue edges, and therefore it crosses the
wall once.

The precise meaning of "without ends" is a local condition on the
triangles. Over ``GF(2),`` a wall which enters a triangle through one of
its edges has to leave it through another edge. Thus, every triangle
has to contain an even number of the selected edges, i.e., either none
of them or exactly two. It is this local condition which makes the
number of crossings independent of the precise form of the loop. Note
that a wall can end at the boundary of the annulus. In the triangulated
square which contains the annulus, the zigzag is not a cocycle, since it
ends at two triangles outside the annulus, which contain only one of
its edges each.

Not every cocycle detects a hole. For any set ``U`` of vertices, the
edges with exactly one vertex in ``U`` form a wall around ``U,`` and
every closed loop crosses this wall an even number of times. Such
cocycles are called *coboundaries*, and they are the cohomological
counterparts of the boundaries in homology. The zigzag in the annulus
is not a coboundary, since it does not separate the annulus into two
parts. These observations will be made precise in the following.

## Cochains and Cohomology

Let ``X`` be a Lefschetz complex over the field ``F,`` with chain groups
``C_k(X)`` and boundary maps ``\partial_k : C_k(X) \to C_{k-1}(X),`` as
in the chapter on homology. Cohomology is obtained by replacing every
chain group by its dual space, and every boundary map by its dual map.

!!! tip "Definition: Cochains and the coboundary"
    For ``k \in \mathbb{Z},`` the space of *``k``-cochains* is the dual
    space
    ```math
       C^k(X) = \mathrm{Hom}(C_k(X), F) ,
    ```
    i.e., a ``k``-cochain is a linear map ``\alpha : C_k(X) \to F.``
    Since the ``k``-cells form a basis of ``C_k(X),`` a ``k``-cochain is
    determined by its values on the ``k``-cells, and it can be viewed as
    a function ``\alpha : X_k \to F.`` The *coboundary map*
    ``\delta^k : C^k(X) \to C^{k+1}(X)`` is defined by
    ```math
       (\delta^k \alpha)(c) = \alpha(\partial_{k+1} c)
       \quad\text{ for all }\quad
       c \in C_{k+1}(X) .
    ```
    On a ``(k+1)``-cell ``\tau`` one obtains
    ``(\delta^k \alpha)(\tau) = \sum_{\sigma} \kappa(\tau,\sigma)
    \alpha(\sigma),`` where the sum is over all ``k``-cells ``\sigma.``

In other words, the coboundary of a cochain adds up its values on the
faces of a cell, weighted by the incidence coefficients. If we identify
cochains with vectors of length ``|X_k|,`` then the matrix of
``\delta^k`` is the transpose of the matrix of ``\partial_{k+1}.`` In
[ConleyDynamics.jl](https://almost6heads.github.io/ConleyDynamics.jl),
the boundary matrix `lc.boundary` of a Lefschetz complex `lc` contains
all boundary maps at once, with rows and columns indexed by all cells.
Thus, if a cochain is stored as a vector or as a sparse column indexed
by all cells, then its coboundary is given by the product with
`sparse_transpose(lc.boundary)`. The cells on which the coboundary of a
single cell can be nonzero are returned by
[`lefschetz_coboundary`](@ref).

Since ``\partial_k \circ \partial_{k+1} = 0,`` one immediately obtains
``\delta^{k+1} \circ \delta^k = 0.`` This leads to the following
definition, which is completely analogous to the definition of
homology.

!!! tip "Definition: Cocycles, coboundaries, and cohomology"
    Let ``X`` be a Lefschetz complex over the field ``F.`` Then
    the elements of ``Z^k(X) = \mathrm{ker}\; \delta^k`` are called
    the *``k``-cocycles* of ``X,`` and the elements of
    ``B^k(X) = \mathrm{im}\; \delta^{k-1}`` are called the
    *``k``-coboundaries* of ``X.`` Since ``B^k(X) \subset Z^k(X),``
    one can define the quotient space
    ```math
       H^k(X) \; = \; Z^k(X) / B^k(X) ,
    ```
    which is called the *``k``-th cohomology group* of ``X.``

Note that the index has moved up, since the coboundary map increases
the dimension. In dimension zero, a cochain is a function on the
vertices. For a simplicial or cubical complex, its coboundary on an
edge with vertices ``u`` and ``v`` is ``\pm(\alpha(v) - \alpha(u)).``
Thus, a ``0``-cocycle is a function which is constant on every
connected component, and since there are no
``0``-coboundaries, these functions form the cohomology ``H^0(X).`` In
the top dimension of a complex, every cochain is a cocycle.

Homology and cohomology are connected by a pairing. If ``\alpha`` is a
``k``-cochain and ``c`` is a ``k``-chain, then one can simply evaluate
``\alpha`` on ``c.``

!!! tip "Definition: Kronecker pairing"
    For ``\alpha \in C^k(X)`` and ``c = \sum_i \gamma_i \sigma_i \in
    C_k(X),`` the *Kronecker pairing* is defined as
    ```math
       \langle \alpha, c \rangle = \alpha(c) =
       \sum_i \gamma_i \, \alpha(\sigma_i) \in F .
    ```
    If ``\alpha`` is a cocycle and ``z`` is a cycle, then
    ``\langle \alpha, z \rangle`` only depends on the classes
    ``[\alpha] \in H^k(X)`` and ``[z] \in H_k(X).``

The last statement follows from the identities
``\langle \delta \beta, z \rangle = \langle \beta, \partial z \rangle = 0``
and ``\langle \alpha, \partial w \rangle = \langle \delta \alpha, w
\rangle = 0.`` In the computations, if `cgens` and `gens` contain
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
    in ``A.`` For a closed subset ``Y \subset X,`` the *relative
    cochains* are the cochains which vanish on ``Y,`` i.e.,
    ```math
       C^k(X,Y) = \left\{ \alpha \in C^k(X) \; : \;
       \alpha(\sigma) = 0 \text{ for all } \sigma \in Y_k \right\} ,
    ```
    and the *relative cohomology* ``H^k(X,Y)`` is the cohomology of
    the cochain complex ``(C^k(X,Y), \delta).``

The coboundary of a cochain which vanishes on ``Y`` vanishes on ``Y``
again, since the faces of a cell in the closed set ``Y`` lie in ``Y.``
Moreover, a cochain which vanishes on ``Y`` is just a cochain on the
open set ``X \setminus Y,`` and its coboundary there only involves
cells of ``X \setminus Y.`` Therefore, one has
``H^k(X,Y) = H^k(X \setminus Y),`` and in the same way, for a locally
closed set ``A`` one obtains ``H^k(A) = H^k(\mathrm{cl}\, A,
\mathrm{mo}\, A).`` This is the cohomological counterpart of the
corresponding statement for relative homology, but in cohomology it
holds on the level of cochains, without any quotient spaces.

## Duality over a Field

Over a field, the cohomology groups of a single complex, viewed as
vector spaces, contain no new information. This is a consequence of
the universal coefficient theorem, see [hatcher:02a; Section 3.1](@cite),
but for the finite-dimensional spaces considered here, it is a simple
fact of linear algebra.

!!! danger "Theorem: Cohomology over a field"
    Let ``X`` be a Lefschetz complex over the field ``F,`` and let
    ``k \in \mathbb{Z}.`` Then the map
    ```math
       \Phi : H^k(X) \to \mathrm{Hom}(H_k(X), F) ,
       \qquad
       \Phi([\alpha])([z]) = \langle \alpha, z \rangle ,
    ```
    which is induced by the Kronecker pairing, is an isomorphism of
    vector spaces. In particular, the cohomology and the homology have
    the same Betti numbers, i.e., ``\dim H^k(X) = \beta_k(X).`` The
    same holds for locally closed subsets and for pairs.

In words, a cohomology class ``[\alpha]`` is identified with the
linear functional on homology which evaluates the cocycle ``\alpha``
on a representing cycle. This definition makes sense, since we saw
above that ``\langle \alpha, z \rangle`` only depends on the classes
``[\alpha]`` and ``[z].`` Moreover, the pairing is linear in both
arguments, and therefore ``\Phi([\alpha])`` is a linear map from
``H_k(X)`` to ``F,`` and ``\Phi`` itself is linear. Note that no
basis is needed to define ``\Phi.`` Only after bases of homology and
cohomology have been chosen is ``\Phi`` represented by a matrix, and
this matrix is the pairing matrix discussed below, up to
transposition.

To see that ``\Phi`` is an isomorphism, we first show that both spaces
have the same dimension. Since ``\mathrm{Hom}(H_k(X), F)`` is the dual
space of ``H_k(X),`` its dimension is ``\dim H_k(X),`` and it remains
to compare ``\dim H^k(X)`` with ``\dim H_k(X).`` Let ``n_k``
denote the number of ``k``-cells of ``X,`` and let ``r_k`` denote the
rank of the matrix of ``\partial_k.`` The ``k``-cells form a basis of
the chain group ``C_k(X),`` and the dual functions, which take the
value one on a single ``k``-cell and zero on all others, form a basis
of the cochain group ``C^k(X).`` Both groups therefore have dimension
``n_k.`` In these bases, the matrix of the coboundary map
``\delta^k : C^k(X) \to C^{k+1}(X)`` is the transpose of the matrix of
``\partial_{k+1}.`` Since a matrix and its transpose have the same
rank, the map ``\delta^k`` has rank ``r_{k+1}.`` The rank-nullity
theorem then shows that its kernel, the cocycle group ``Z^k(X),`` has
dimension ``n_k - r_{k+1}.`` In the same way, the coboundary group
``B^k(X)`` is the image of ``\delta^{k-1},`` whose matrix is the
transpose of the matrix of ``\partial_k,`` and its dimension is
therefore ``r_k.`` For the chains, the roles of the two ranks are
reversed. The cycle group ``Z_k(X)`` is the kernel of ``\partial_k,``
and the boundary group ``B_k(X)`` is the image of ``\partial_{k+1}.``
Altogether, one obtains
```math
   \begin{aligned}
   \dim C^k(X) &= n_k , &
   \dim Z^k(X) &= n_k - r_{k+1} , &
   \dim B^k(X) &= r_k , \\
   \dim C_k(X) &= n_k , &
   \dim Z_k(X) &= n_k - r_k , &
   \dim B_k(X) &= r_{k+1} .
   \end{aligned}
```
When taking the quotients, the two ranks are subtracted from ``n_k``
in a different order, but the result is the same, namely
```math
   \dim H^k(X) \; = \; \left( n_k - r_{k+1} \right) - r_k
   \; = \; \left( n_k - r_k \right) - r_{k+1}
   \; = \; \dim H_k(X) .
```

Since both spaces have the same finite dimension, it suffices to show
that ``\Phi`` is onto. Let ``\varphi : H_k(X) \to F`` be linear.
Composing it with the quotient map ``Z_k(X) \to H_k(X)`` gives a linear
functional on the cycles ``Z_k(X),`` which vanishes on the boundaries
``B_k(X).`` Over a field, every linear functional on a subspace can be
extended to the whole space, so there is a cochain
``\alpha \in C^k(X)`` with ``\alpha(z) = \varphi([z])`` for all
``z \in Z_k(X).`` This cochain is a cocycle, since for every
``(k+1)``-chain ``w`` one has
```math
   (\delta^k \alpha)(w) \; = \; \alpha(\partial_{k+1} w) \; = \; 0 ,
```
as ``\partial_{k+1} w`` is a boundary. By construction, one has
``\Phi([\alpha]) = \varphi.`` Consequently, ``\Phi`` is onto, and
therefore an isomorphism.

Injectivity can also be verified directly, without counting
dimensions. The map ``\Phi`` is one-to-one if and only if every
cocycle ``\alpha`` with ``\langle \alpha, z \rangle = 0`` for all
cycles ``z \in Z_k(X)`` is a coboundary. Since ``Z_k(X)`` is the
null space of the matrix of ``\partial_k,`` and ``B^k(X)`` is the
range of its transpose, this is the well-known fact from linear
algebra that the range of the transpose of a matrix consists of
exactly those vectors which annihilate its null space. Over the
rationals or the reals, this is the statement that the range of the
transpose is the orthogonal complement of the null space. It remains
true over every field, since the range of the transpose annihilates
the null space, and since both spaces have dimension ``r_k.`` The
surjectivity argument above uses the companion fact for the matrix of
``\partial_{k+1}.`` A cochain is a cocycle if and only if it vanishes
on all boundaries, i.e., the null space of the transpose of a matrix
consists of exactly those vectors which annihilate its range.

The isomorphism implies that the pairing between homology and
cohomology is nondegenerate. This gives a simple test for cohomology
generators, which is used throughout this chapter.

!!! danger "Theorem: Testing cohomology generators"
    Let ``z_1, \ldots, z_m`` be homology generators in dimension ``k,``
    where ``m = \beta_k(X),`` and let ``\alpha_1, \ldots, \alpha_m`` be
    ``k``-cocycles. Then the classes ``[\alpha_1], \ldots, [\alpha_m]``
    form a basis of ``H^k(X),`` if and only if the *pairing matrix*
    ```math
       P = \left( \langle \alpha_i, z_j \rangle \right)_{i,j=1}^m
    ```
    is nonsingular.

Note that the pairing matrix does not have to be the identity matrix.
If it is, i.e., if ``\langle \alpha_i, z_j \rangle = \delta_{ij},``
then the two bases are called *dual bases*. In this case, the
isomorphism ``\Phi`` maps ``[\alpha_i]`` to the linear functional on
``H_k(X)`` which is one on ``[z_i]`` and zero on all other basis
elements. Every basis of cohomology can be turned into the dual basis
of a given homology basis by means of the inverse of ``P.`` To see
this, it is convenient to collect the cocycles and cycles in matrices.
Let ``A`` be the matrix whose columns are the cocycles
``\alpha_1, \ldots, \alpha_m,`` and let ``Z`` be the matrix whose
columns are the cycles ``z_1, \ldots, z_m.`` In the computations,
these are the matrices `cgens[k+1]` and `gens[k+1]`, which have one
row for each cell of the Lefschetz complex. Then the pairing matrix is
given by ``P = A^T Z.`` Now define new cocycles
``\alpha_1', \ldots, \alpha_m'`` as the columns of the matrix
```math
   A' \; = \; A \left( P^{-1} \right)^T ,
   \qquad\text{i.e.,}\qquad
   \alpha_i' \; = \; \sum_{l=1}^m \left( P^{-1} \right)_{il} \alpha_l .
```
Since ``P^{-1}`` is invertible, their classes again form a basis of
``H^k(X),`` and one has
```math
   \left( A' \right)^T Z
   \; = \; P^{-1} A^T Z
   \; = \; P^{-1} P
   \; = \; I ,
```
i.e., ``\langle \alpha_i', z_j \rangle = \delta_{ij}.`` The transpose
in the definition of ``A'`` appears only because the cocycles are
stored as columns. If one instead stores them as the rows of the
matrix ``A^T,`` which is natural for linear functionals, then the new
cocycles are obtained by multiplication from the left, namely as the
rows of ``(A')^T = P^{-1} A^T.`` In both cases, the ``i``-th new cocycle
is the linear combination of the old ones whose coefficients are the
entries of the ``i``-th row of ``P^{-1}.`` See also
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

Cohomology generators are computed by the functions
[`cohomology_generators`](@ref) and
[`relative_cohomology_generators`](@ref), which accept the same
arguments as [`homology_generators`](@ref) and
[`relative_homology_generators`](@ref), respectively.

- The method `cohomology_generators(lc)` computes cocycles of the
  Lefschetz complex `lc`.
- The method `cohomology_generators(lc, subc)` computes cocycles of the
  locally closed subset `subc` of `lc`, i.e., by the above discussion,
  generators of the relative cohomology
  ``H^k(\mathrm{cl}\,\mathrm{subc}, \mathrm{mo}\,\mathrm{subc}).``
- The method `relative_cohomology_generators(lc, subc)` computes
  generators of the relative cohomology of the pair
  ``(\mathrm{lc}, \mathrm{cl}\,\mathrm{subc}).``
- The method `relative_cohomology_generators(lc, subc, subc0)` computes
  generators of the relative cohomology of the pair
  ``(\mathrm{cl}\,\mathrm{subc}, \mathrm{cl}\,\mathrm{subc0}).``

Both functions return a vector `cgens` of sparse matrices, where
`cgens[k+1]` contains the cocycles in dimension ``k`` as its columns,
and the rows are indexed by all cells of `lc`. The value of the
``j``-th cocycle on a cell is the corresponding entry in the ``j``-th
column. The optional argument `algorithm` selects either the Morse
reduction algorithm `"morse"`, which is the default, or the matrix
algorithm `"matrix"`. As for homology generators, the cocycles are not
unique, and the function does not try to find small ones.

**Example 1: The annulus.** The annulus from the beginning of this
chapter is created as in the section on homology generators.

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
annulus cocycle. Over ``GF(2),`` it consists of the following ten edges.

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
``x = 6,`` above the hole. The cycle from the homology chapter shares
exactly one edge with the cocycle, namely `"0509b0609b"`, and therefore
the pairing is one. The cocycle in dimension zero is the function which
is one on all ``196`` vertices of the annulus, i.e., the constant
function on its single connected component. Over the rationals, the
same ten edges are found, but now with coefficients ``\pm 1,`` and the
pairing with the cycle is ``-1.`` This is again nonzero, and the sign
only reflects the directions of the cycle and of the wall.

**Example 2: The torus.** For the torus from
[`simplicial_torus`](@ref), there are two independent walls, and they
are shown in the figure of the torus cocycles, together with the
cycles from the homology chapter. Over ``GF(2)`` one obtains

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
one edge with the first cycle, namely ``\mathrm{23},`` and two edges
with the second cycle, namely ``\mathrm{3e}`` and ``\mathrm{ae}.``
Since two crossings cancel over ``GF(2),`` the second pairing is zero.
The second cocycle shares no edge with the first cycle and three edges
with the second one. As the figure shows, the cocycles found by the
algorithm are not the smallest possible walls, but every triangle of
the torus contains either none or exactly two edges of each of them. The cocycle in dimension two is the function
which is one on the triangle ``\mathrm{4ab}.`` Its pairing with the
fundamental cycle, the sum of all triangles, is one. Over the
rationals, one obtains the same supports with coefficients ``\pm 1,``
and the pairing matrix is again the identity matrix.

**Example 3: The three-dimensional torus.** The cohomology of the
three-dimensional torus ``T^3 = S^1 \times S^1 \times S^1`` is nonzero
in every dimension from zero to three, with Betti numbers ``1,`` ``3,``
``3,`` and ``1.`` A small triangulation can be built from a periodic
grid of ``3 \times 3 \times 3`` vertices, by dividing every cube into
six tetrahedra along its main diagonal.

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
over the rationals and over ``GF(3).`` The cohomology generators and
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

This matrix is nonsingular over ``GF(2),`` and therefore the three
cocycles form a basis of ``H^1(T^3),`` even though the two bases are
not dual bases. The same is true in dimension two, where the pairing
matrix has rows ``(0,1,1),`` ``(1,0,0),`` and ``(1,0,1).`` In dimensions
zero and three, the pairing matrices are ``1 \times 1`` matrices with
entry one. The cocycles in dimension one consist of ``42,`` ``42,`` and
``52`` edges. In three dimensions, a wall is a surface, and a cocycle
in dimension one consists of the edges which cross it. In contrast,
the cycles in dimension one have only four or five edges each. In
dimension three, the situation is reversed. The fundamental cycle
consists of all ``162`` tetrahedra, while the cocycle is a single
tetrahedron, with the label `"120201220221"`. Similarly, the cocycle in
dimension zero is the constant function on all ``27`` vertices, while
the cycle in dimension zero is a single vertex.

**Example 4: The projective plane and the cup product.** For the
projective plane from [`simplicial_projective_plane`](@ref) over
``GF(2),`` the cohomology has the Betti numbers ``1,`` ``1,`` and ``1,``
and the cocycle in dimension one is shown in the figure of the
projective plane cocycle.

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
``v_0 < v_1 < v_2,`` see [hatcher:02a; Section 3.2](@cite). In the
complex `rp`, the labels of all cells are sorted, so that we can use
the order of the characters in the labels. Then the cocycle ``\alpha``
from above is nonzero on both edges ``v_0 v_1`` and ``v_1 v_2`` for
exactly three triangles, namely ``\mathrm{235},`` ``\mathrm{34c},`` and
``\mathrm{4cd}.`` Therefore, the pairing of ``\alpha \smile \alpha``
with the fundamental cycle, the sum of all triangles, is
``3 = 1`` in ``GF(2),`` i.e., the square of ``\alpha`` is nonzero in
``H^2.`` For the circle glued to a sphere, on the other hand, the
square of every class in dimension one vanishes. Cup products are not
implemented in
[ConleyDynamics.jl](https://almost6heads.github.io/ConleyDynamics.jl),
but the computation above can be done in a few lines with the output
of [`cohomology_generators`](@ref). For discrete Morse theory and the
cup product see [forman:02a](@cite).

## Cohomology and the Conley Index

The Conley index of an isolated invariant set ``S`` of a multivector
field is the homology of the locally closed set ``S,`` see the chapter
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
``\{\mathrm{ADE}\}`` and ``\{\mathrm{EF}\},`` the cocycle is the
function which is one on this cell.

For the planar vector field `cyclevf` from the section on
[Homology Generators](@ref), with the complex `ec` and the Morse sets
`ms` computed there,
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
label `"1616b1616c1617b"`, near the center ``(2,2).``

![The Morse set of the periodic orbit of cyclevf (light orange) with its cocycle (blue) and cycle (red), and the cocycle of the focus (blue triangle)](img/coh_periodic.png)

The wall across the periodic orbit is the starting point for the
construction of an angular coordinate on the Morse set, which increases
by one whenever a solution goes once around the orbit. Such coordinates
are discussed in the next section, and in the section after it they
are used to divide the Morse set of a periodic orbit into sectors,
without any knowledge of the geometry of the orbit.

## [Circular Coordinates](@id cohomology_circular)

On the annulus, the polar angle around the center of the hole is a
natural coordinate. If it is measured in full turns, i.e., divided by
``2\pi,`` then it increases by one along every loop which goes once
around the hole in the counterclockwise direction. At the end of such a
loop we are back at the starting point, but the angle has grown by one.
As a real number, the angle therefore cannot be continuous on the
whole annulus. If we restrict its values to the interval ``[0,1),``
for example, then it jumps from almost one back to zero once along
every such loop. This problem disappears if we identify real numbers
which differ by an integer. Then the values zero and one describe the
same point, and the angle becomes a continuous function with values in
the circle ``\mathbb{R}/\mathbb{Z}.`` In this section we construct
such circle-valued maps from cocycles, following
[desilva:etal:11a](@cite). For a Lefschetz complex with a hole of
complicated shape, such as the Morse set of a periodic orbit, there is
no natural center, and this construction then gives an angle-like
coordinate which only uses the combinatorial structure of the complex.

The connection with cohomology is the following. Suppose that ``\theta``
assigns to every vertex of a simplicial complex a value in
``\mathbb{R}/\mathbb{Z},`` which we think of as the position of a clock
hand. The values of ``\theta`` can be anywhere on the circle, but we
assume that they differ only slightly at the two endpoints of every
edge. Then the clock hand moves only by a small step along each edge,
and this step is a real number close to zero, which is positive if the
hand moves counterclockwise and negative if it moves clockwise. Now
follow a closed loop in the complex and add up all the steps. When we
return to the starting vertex, the clock hand is back in its initial
position, and therefore the sum of the steps is an integer. It is the
number of full turns that the hand made along the way. If ``\theta``
stays close to a single value along the loop, then the steps cancel
and the sum is zero. If, on the other hand, the vertices of a square
carry the values ``0.1,`` ``0.4,`` ``0.7,`` and ``0.9,`` in this
order, then the steps along its edges are ``0.3,`` ``0.3,`` ``0.2,``
and again ``0.2,`` since ``0.1`` and ``1.1`` describe the same point
of the circle. Their sum is one, since the hand makes one full
counterclockwise turn around the square.

!!! tip "Definition: Increments and winding numbers"
    Let ``X`` be a simplicial or cubical complex, and let ``\theta``
    assign to every vertex of ``X`` a value in
    ``\mathbb{R}/\mathbb{Z},`` which is represented by a number in
    ``[0,1).`` For an edge ``e`` with boundary ``\partial e = w - v,`` the
    *increment* ``\Delta\theta(e)`` is the representative of
    ``\theta(w) - \theta(v)`` modulo one in the interval
    ``(-1/2, 1/2].`` For an integral ``1``-cycle
    ``z = \sum_i \gamma_i e_i`` with ``\gamma_i \in \mathbb{Z},`` the
    *winding number* of ``\theta`` along ``z`` is
    ```math
       w(\theta, z) = \sum_i \gamma_i \, \Delta\theta(e_i) .
    ```
    It is an integer, since ``\Delta\theta(e) - \theta(w) + \theta(v)``
    is an integer for every edge, and since the sum of
    ``\gamma_i (\theta(w_i) - \theta(v_i))`` over a cycle vanishes.

The values of ``\theta`` on the vertices can be used to define a
continuous map from ``X`` to the circle. For this, every edge is mapped
to the shorter arc between the images of its vertices. Now consider a
triangle of ``X.`` Its three edges form a closed loop, and the map can
be extended across the triangle if and only if this loop does not wind
around the circle, i.e., if the three increments add up to zero. In
this case, one can choose real numbers at the three vertices whose
differences are the increments, interpolate them linearly across the
triangle, and reduce the result modulo one. This is where small
increments are needed. The sum of the three increments is always an
integer. If all increments are smaller than ``1/3`` in absolute value,
then this integer is smaller than one in absolute value, and it
therefore has to be zero. Without such a bound the extension may fail.
For example, if the vertices of a triangle carry the values ``0,``
``1/3,`` and ``2/3,`` then all three increments equal ``1/3,`` and the
boundary of the triangle winds once around the circle. For a cubical
complex, the boundary of a square consists of four edges, and the bound
``1/4`` serves the same purpose. In the language of cohomology, the
condition says that the increments form a real ``1``-cocycle, i.e.,
that their sum along the boundary of every two-dimensional cell
vanishes. Cells of dimension three or higher do not lead to further
conditions. Their boundaries are spheres of dimension at least two, on
which every loop can be contracted to a point. On such a sphere the
map can therefore be described by real numbers, and it can be extended
across the cell by interpolation as before.

The following classical result shows that the homotopy classes of such
maps are described completely by integral cohomology.

!!! danger "Theorem: Maps to the circle"
    Let ``X`` be a finite simplicial complex, and let ``S^1`` denote the
    circle. Then the homotopy classes of continuous maps from ``X`` to
    ``S^1`` are in one-to-one correspondence with the elements of the
    integral cohomology group ``H^1(X; \mathbb{Z}).`` The class of a map
    is the pullback of the generator of ``H^1(S^1; \mathbb{Z}),`` and the
    winding number of the map along a loop is the Kronecker pairing of
    this class with the homology class of the loop.

The *pullback* in this theorem is the general way of transporting
cocycles backwards along a map. If ``f`` is a map from ``X`` to ``Y``
and ``\beta`` is a cocycle on ``Y,`` then its pullback ``f^* \beta``
is the cocycle on ``X`` which evaluates a chain in ``X`` by mapping it
to ``Y`` via ``f`` and then applying ``\beta.`` Thus, chains are
pushed forward along ``f,`` while cocycles are pulled back. For maps to
the circle, this has a simple geometric meaning. The generator of
``H^1(S^1; \mathbb{Z})`` is represented by a barrier at a single point
of the circle, say at the angle zero, which counts how often a loop on
the circle passes through this point, counted with directions. Its
pullback is the wall in ``X`` which consists of all edges whose images
pass through the angle zero. In the combinatorial setting above, the
pullback assigns to an edge ``e`` with ``\partial e = w - v`` the
integer ``\Delta\theta(e) - (\theta(w) - \theta(v)),`` where the values
of ``\theta`` are represented in ``[0,1).`` This integer is one if the
short arc from ``\theta(v)`` to ``\theta(w)`` passes through zero in
the counterclockwise direction, minus one if it passes through zero in
the clockwise direction, and zero otherwise. For example, along the
edges of the square above only the last edge, from ``0.9`` to ``0.1,``
passes through zero, and the pullback assigns one to it. Adding these
integers along a loop gives the same result as adding the increments,
since the differences of the representatives add up to zero along a
closed loop.

This is a special case of [hatcher:02a; Theorem 4.57](@cite), since the
circle is an Eilenberg-MacLane space ``K(\mathbb{Z}, 1).`` Thus, an
integral ``1``-cocycle ``\alpha`` determines a map to the circle up to
homotopy, and the remaining task is to find a good representative of
this homotopy class, i.e., a map whose increments are as small and as
evenly distributed as possible.

Before describing the computation, it is helpful to see how such a map
arises from the cocycle in an intuitive way. An integral cocycle
``\alpha`` already describes a map to the circle, but a very poor one.
Think of ``\alpha`` as a wall, as in the section on
[Measuring Holes with Functions](@ref), and place all vertices of the
complex at the angle zero. Every edge away from the wall is mapped to
this single point, while every edge of the wall is wrapped once around
the circle, in the direction given by the sign of ``\alpha.`` Then a
loop around the hole still has to make one full turn around the circle,
but it makes this turn all at once, namely when it crosses the wall.
Away from the wall the loop does not move at all. In other words, the
change of the angle along an edge is the value of ``\alpha,`` which is
zero away from the wall and plus or minus one on its edges. This map
does not have small increments in the sense of the above definition,
since the edges of the wall go all the way around the circle.

Now imagine that the vertices are beads which can slide along a circular
wire, and that every edge is a rubber band which connects two beads.
At the beginning all beads sit at the angle zero. The rubber bands on
edges away from the wall are slack, while every rubber band on an edge
of the wall is wrapped once around the wire, and it is therefore
stretched by a full turn. When the beads are released, these stretched
rubber bands pull their endpoints apart, the endpoints pull on their
own neighbors, and so on, until the tension is distributed over the
whole complex. In the equilibrium, every bead sits at the average of
the positions of its neighbors, where a neighbor on the other side of
the wall counts as one full turn ahead or behind. The full turn which
was concentrated on the wall at the beginning is now spread out
around the whole hole. Along a loop of ``m`` edges around the hole, every
edge carries roughly ``1/m`` of the turn. The beads move continuously,
and therefore the number of turns along a closed loop cannot change
while they move. Thus, the equilibrium describes a map in the same
homotopy class, and the positions of the beads in the equilibrium are
the circular coordinates. Strictly speaking, this requires that no
rubber band remains stretched by half a turn or more, since otherwise
the short arc between its endpoints goes the other way around the
circle. This is the assumption of the theorem on the winding numbers of
circular coordinates below, and on fine meshes it is satisfied by a
wide margin.

![The relaxation of the beads on the annulus from the beginning of the chapter, with the cocycle (black). All vertices start at the angle zero, and in every step each vertex moves to the average of its neighbors (from left to right after 0, 10, 100, and 2000 steps)](img/coh_circular_relax.png)

The figure of the relaxation shows this process for the annulus from the
beginning of the chapter, with the same cyclic color scale as the
figure of the circular coordinates in Example 1 below. In every step,
all beads move simultaneously to the average of the positions of their
neighbors. At the start, all triangles have the same color, and the
full turn is hidden in the wall. After ``10`` steps, the turn has spread
to the triangles near the wall, while the rest of the annulus has not
moved yet. After ``100`` steps, the colors already go around the hole,
but not yet evenly. After ``2000`` steps, the positions of the beads
agree with the circular coordinates computed by
[`circular_coordinates`](@ref) up to a rotation of the circle, with
differences below ``10^{-9}.`` This simple averaging process converges
slowly, and the function therefore uses the much faster method of
conjugate gradients, which finds the same equilibrium.

The least squares problem below is the mathematical form of this
picture. The real-valued function ``f`` describes how far every bead
has moved, measured in full turns, and the rubber band on an edge ``e``
with ``\partial e = w - v`` is stretched by
``\alpha(e) + f(w) - f(v)`` turns. Its energy is proportional to the
square of this stretch, the weights ``\omega_e`` play the role of the
stiffness of the rubber bands, and the equilibrium minimizes the total
energy. The condition that every bead sits at the weighted average of
the positions of its neighbors, with the weights ``\omega_e,`` is the
normal equation of this minimization problem. There is
also an electrical version of the same picture. If every edge is a
resistor and a battery of voltage one is inserted along the wall, then
a current flows around the hole. The function ``f`` is, up to its sign,
the electric potential, the harmonic representative ``\alpha_h`` defined below gives
the voltage drops along the edges, and its vanishing weighted sums at
the vertices express Kirchhoff's current law. This electrical point of
view helps to predict where the coordinate changes quickly, as we will
see in the example of the bent periodic orbit below.

The function [`circular_coordinates`](@ref) carries out this
construction in three steps.

1. **Integral lift.** The cocycles of
   [`cohomology_generators`](@ref) have coefficients in the field of the
   boundary matrix. Over ``GF(p)`` with an odd prime ``p,`` every value
   is replaced by its representative in ``(-p/2, p/2],`` and over the
   rationals the cocycle is multiplied by the least common multiple of
   the denominators of its values and divided by the greatest common
   divisor of the resulting integers, so that all positive multiples of
   a cocycle give the same circular coordinates. The function then checks that the
   result is a cocycle over the integers on all ``2``-cells, and it
   raises an error otherwise. This can happen, since not every cohomology
   class over a finite field comes from an integral class. For example,
   the space obtained by attaching a disk to a circle along a loop which
   winds three times around it has a nonzero first cohomology over
   ``GF(3),`` but its first cohomology over the integers vanishes.
   Moreover, even if the class comes from an integral class, the lift
   of a particular representative need not be an integral cocycle.
   If the cocycle takes the value ``1`` on each of the three edges of a
   triangle, oriented along its boundary, then its coboundary on this
   triangle equals ``3,`` which vanishes over ``GF(3),`` but not over
   the integers. Over ``GF(2),`` the orientations of the edges are lost, and therefore the field ``GF(2)`` is not
   accepted.
2. **Harmonic smoothing.** The function determines a real-valued
   function ``f`` on the vertices which minimizes
   ```math
      \sum_{e} \omega_e \left( \alpha(e) + f(w) - f(v) \right)^2 ,
   ```
   where the sum is over all edges ``e`` with ``\partial e = w - v,`` and
   the ``\omega_e`` are positive weights, which are one by default. This
   is a linear least squares problem, whose normal equations are given
   by the weighted graph Laplacian of the ``1``-skeleton. They are solved
   by the method of conjugate gradients with a diagonal
   preconditioner. The minimizer ``f`` is unique up to a constant on
   every connected component, and the cocycle
   ``\alpha_h = \alpha + \delta f`` is called the *harmonic
   representative* of ``\alpha.`` It is real-valued, cohomologous to
   ``\alpha`` over the reals, and at every vertex the weighted sum of
   its values on the incident edges, counted with the orientations,
   vanishes.
3. **Circular coordinates.** The circular coordinate of a vertex ``v``
   is ``\theta(v) = f(v)`` modulo one. For every other cell of the
   subcomplex, the function returns the *circular mean* of the values on
   its vertices, i.e., the angle of the mean of the points
   ``e^{2\pi i \theta(v)}`` in the complex plane, again measured in
   full turns.

Since ``\alpha`` is integral, the change ``f(w) - f(v)`` of ``f`` along an
edge agrees with ``\alpha_h(e)`` modulo one. In other words, the
increments of ``\theta`` are the values of the harmonic representative,
as long as these values are less than ``1/2`` in absolute value. This
implies the following result.

!!! danger "Theorem: Winding numbers of circular coordinates"
    Let ``\alpha`` be an integral ``1``-cocycle on a closed subcomplex
    ``X,`` let ``\alpha_h`` be its harmonic representative, and let
    ``\theta`` denote the circular coordinates from above. If ``z`` is
    an integral ``1``-cycle in ``X`` such that ``|\alpha_h(e)| < 1/2``
    for all edges ``e`` of ``z,`` then the winding number of ``\theta``
    along ``z`` is given by
    ```math
       w(\theta, z) = \langle \alpha, z \rangle .
    ```

In fact, under this assumption one has ``\Delta\theta(e) = \alpha_h(e)``
for all edges of ``z,`` and therefore
```math
   w(\theta, z) = \langle \alpha_h, z \rangle
   = \langle \alpha, z \rangle + \langle f, \partial z \rangle
   = \langle \alpha, z \rangle .
```
The harmonic smoothing spreads the jump of size one of the cocycle
``\alpha`` over the whole loop, and for fine meshes the values of
``\alpha_h`` are therefore small. A loop of ``m`` edges around the hole
receives increments of roughly ``1/m.`` Thus, the assumption of the
theorem is usually satisfied by a wide margin, and the circular
coordinates detect the cohomology class exactly. Note that the
coordinates depend on the integral cocycle only through its cohomology
class, up to a rotation of the circle. In fact, if ``\alpha`` is
replaced by ``\alpha + \delta g`` for an integer-valued function ``g``
on the vertices, then the minimizer ``f`` is replaced by ``f - g,`` up to
a constant, so that ``\theta`` only changes by a rotation.

The function [`circular_coordinates`](@ref) has two methods. The method
`circular_coordinates(lc, alpha)` uses the whole complex `lc`, and the
method `circular_coordinates(lc, subc, alpha)` uses a closed subcomplex
`subc`, given by indices or labels. The cocycle `alpha` is a vector with
one entry for every cell of `lc`, such as the column
`sparse_get_column(cgens[2], j)` of the result of
[`cohomology_generators`](@ref). The function returns a vector `theta`
of length `lc.ncells` with values in ``[0,1),`` which contains the
value `NaN` for the cells outside the subcomplex. The optional argument
`weights` contains the weights of the edges, indexed by the cells of
`lc`, and `tol` is the relative residual at which the iteration of the
conjugate gradient method stops. The boundary of every edge has to be
of the form ``w - v,`` as in simplicial and cubical complexes.

**Example 1: The annulus.** Since ``GF(2)`` cannot be used, we create
the triangulated square from the beginning of this chapter over
``GF(3).`` It has the same cells in the same order as before, and
therefore the closed set `annulus` can be used without changes.

```julia
ec3 = create_simplicial_rectangle(12, 12, euclidean=true, p=3)
cgens3 = cohomology_generators(ec3, annulus)
alpha = sparse_get_column(cgens3[2], 1)
theta = circular_coordinates(ec3, annulus, alpha)
```

The cocycle `alpha` consists of the same ten edges as the wall over
``GF(2),`` with the values ``1`` and ``2 = -1`` in ``GF(3),`` i.e., it
counts crossings with directions. The vector `theta` contains values for
all ``1000`` cells of the annulus, and the value `NaN` for the remaining
cells of the square.

```julia
julia> count(isnan, theta)
777

julia> vertices = [k for k in annulus if ec3.dimensions[k] == 0];

julia> length(vertices), extrema(theta[vertices])
(196, (6.717584663973504e-5, 0.9985886643045616))
```

![Circular coordinates on the annulus with the cocycle (black), drawn with a cyclic color scale (left), and the circular coordinates of the vertices against their polar angles for two meshes (right)](img/coh_circular_annulus.png)

The left panel of the figure of the circular coordinates on the annulus
shows the values of `theta` on the triangles, with a cyclic color scale
in which the values ``0`` and ``1`` have the same color. The coordinate
changes smoothly around the hole, and in particular it does not jump at
the cocycle, which is drawn in black. The cocycle only determines the
direction of the coordinate and the number of turns. The right panel
compares the coordinate of every vertex with its polar angle around the
center ``(6,6),`` measured in full turns. On the mesh with
``12 \times 12`` squares, the coordinate decreases by one along every
counterclockwise loop. Along the homology generator from the homology
chapter the winding number is ``-1,`` which is the integral value of the
pairing ``2 = -1`` over ``GF(3).`` Up to a rotation of the circle, the
coordinate agrees with the negative polar angle, and the differences
between the two lie in an arc of length ``0.018.`` The largest increment
along an edge, i.e., the largest value of the harmonic representative,
is ``0.052,`` far below the bound ``1/2`` of the winding theorem. The
gray points in the right panel belong to the same annulus on a finer
triangulation of the square ``[0,12]^2`` with ``48 \times 48`` squares.
Here the differences to the negative polar angle lie in an arc of length
``0.005.`` Whether the coordinate increases or decreases with the polar
angle depends on the sign of the cocycle which is found by
[`cohomology_generators`](@ref). For ``24 \times 24`` and
``96 \times 96`` squares it increases, and the differences to the polar
angle lie in arcs of length ``0.015`` and ``0.003,`` respectively.

**Example 2: The torus.** For a complex with several independent
cocycles, every cocycle gives its own circular coordinate. For the
torus, it is instructive to use a triangulation of a periodic grid, in
which the coordinates can be compared with the grid directions. The
following commands triangulate a periodic grid of ``12 \times 12``
vertices over the rationals, by dividing every square along its
diagonal. The vertex in column ``i`` and row ``j`` is labeled by two
letters, the first one for ``i`` and the second one for ``j,`` from `A`
for ``0`` to `L` for ``11.`` For example, the vertex ``(2,5)`` has the
label `"CF"`, and the edges and triangles have labels such as `"CFDG"`
and `"CFDFDG"`.

```julia
n = 12
tlab(v) = join(Char.(Int('A') .+ mod.(v, n)))
labels = [tlab([i, j]) for i in 0:n-1 for j in 0:n-1]
simplices = Vector{Vector{String}}()
for i in 0:n-1, j in 0:n-1
    push!(simplices, [tlab([i, j]), tlab([i+1, j]), tlab([i+1, j+1])])
    push!(simplices, [tlab([i, j]), tlab([i, j+1]), tlab([i+1, j+1])])
end
t2 = create_simplicial_complex(labels, simplices, p=0)
cgens = cohomology_generators(t2)
theta1 = circular_coordinates(t2, sparse_get_column(cgens[2], 1))
theta2 = circular_coordinates(t2, sparse_get_column(cgens[2], 2))
```

The complex has ``144`` vertices, ``432`` edges, and ``288`` triangles,
and its cohomology has the Betti numbers ``1,`` ``2,`` and ``1.`` The two
cocycles in dimension one consist of ``24`` edges each. Along the bottom
row of vertices, from `"AA"` to `"LA"`, and along the left column,
from `"AA"` to `"AL"`, the two circular coordinates are given by

```julia
julia> row = [t2.indices[tlab([i, 0])] for i in 0:n-1];

julia> col = [t2.indices[tlab([0, j])] for j in 0:n-1];

julia> println(round.(theta1[row], digits=3))
[0.208, 0.292, 0.375, 0.458, 0.542, 0.625, 0.708, 0.792, 0.875, 0.958, 0.042, 0.125]

julia> println(round.(theta1[col], digits=3))
[0.208, 0.208, 0.208, 0.208, 0.208, 0.208, 0.208, 0.208, 0.208, 0.208, 0.208, 0.208]

julia> println(round.(theta2[row], digits=3))
[0.042, 0.125, 0.208, 0.292, 0.375, 0.458, 0.542, 0.625, 0.708, 0.792, 0.875, 0.958]

julia> println(round.(theta2[col], digits=3))
[0.042, 0.958, 0.875, 0.792, 0.708, 0.625, 0.542, 0.458, 0.375, 0.292, 0.208, 0.125]
```

![The two circular coordinates of the torus on the periodic grid, drawn with a cyclic color scale, together with their cocycles (black)](img/coh_circular_torus.png)

On this symmetric triangulation, the harmonic representatives are
constant on parallel edges, and the circular coordinates are linear
functions of the grid position, with steps of ``1/12.`` The
first coordinate only depends on the horizontal position ``i,`` and it
winds once around the circle along every horizontal loop and not at all
along the vertical loops. The second coordinate is given by
``(i - j)/12`` up to a constant, i.e., it winds once along the horizontal
loops and ``-1`` times along the vertical loops. Both coordinates are
shown in the figure of the torus coordinates, together with the two
cocycles in black. The edges of a cocycle on the left and right sides,
or on the top and bottom sides, of the square are the same edges of the
torus, and they are drawn on both sides. The first cocycle is a zigzag
of horizontal and diagonal edges. Every horizontal loop uses exactly one
of its edges, while the vertical loops use none of them. The second
cocycle is a staircase of horizontal and vertical edges, and every
horizontal loop and every vertical loop uses exactly one of its edges. In both panels,
the cocycle lies across the direction in which the coordinate changes,
and the coordinate makes one full turn between one side of the cocycle
and the other. As on the annulus, the coordinate does not jump at the
cocycle. Together, the two coordinates define a
map from the torus to the torus ``S^1 \times S^1,`` whose matrix of
winding numbers has determinant ``-1.`` However, the second coordinate
is not the vertical coordinate, which is given by the difference
``\theta_1 - \theta_2`` modulo one. This reflects the fact that the
cocycles are a basis of the cohomology, but not the basis which is dual
to the horizontal and vertical loops. Choosing a good basis among the
integral combinations of several circular coordinates is discussed in
[scoccola:etal:p23a](@cite), and a sparse variant of circular
coordinates for point clouds can be found in [perea:20a](@cite).

**Accuracy and performance.** The conjugate gradient method usually
needs a few hundred to a few thousand iterations, and every iteration
requires one pass over the edges of the complex. Thus, the cost is
moderate even for large complexes. The following table lists the
computation time of [`circular_coordinates`](@ref) for one cocycle over
``GF(3),`` for some of the complexes from the performance tables of
the homology and cohomology generators, without the computation of the cocycle itself, as well as
the number of iterations and the largest value of the harmonic
representative.

| complex                                        | cells     | vertices | iterations | ``\max \lvert\alpha_h\rvert`` | time    |
|:---------------------------------------------- | ---------:| --------:| ----------:| -------------------:| -------:|
| closure of a planar periodic orbit Morse set   | 167,560   | 29,032   | 2,145      | 0.0016              | 0.98 s  |
| closure of a periodic orbit Morse set in 3D    | 594,066   | 32,882   | 999        | 0.0067              | 1.73 s  |
| solid torus, ``96 \times 24 \times 24`` triangulated cubes | 1,465,536 | 60,000   | 211        | 0.0104              | 2.62 s  |
| planar annulus, ``1200 \times 300`` squares    | 2,162,400 | 361,200  | 1,894      | 0.0008              | 12.55 s |

In all cases, the winding numbers along the homology generators agree
with the integral pairings. Long and thin
domains, such as the planar annulus and the closure of the planar
periodic orbit Morse set, need the most iterations, since information
has to travel once around the hole.

## [Circular Sectors](@id cohomology_sectors)

In the chapter on [Strong Isolation and Periodicity](@ref), periodic orbits are found by splitting the
multivectors of a Morse set into ``p`` subcollections, which are
numbered cyclically along the flow, and by checking the hypotheses
(C1) to (C4) of the section on [Periodic Orbits](@ref). There, the
subcollections are obtained from the polar angle around a given center,
or from breadth-first searches in the multivector digraph. Circular
coordinates provide a third option, which needs neither a center nor a
choice of seeds, and which works in any dimension.

Let ``\mathcal{U}`` be a Morse set with the Conley index of a periodic
orbit, let ``\mathcal{C}`` be the collection of its multivectors, and
let ``\theta`` be a circular coordinate on the closure of
``\mathcal{U},`` which is computed from a generator of its first
cohomology. The function [`cyclic_partition_circular`](@ref) then
proceeds as follows.

* Every multivector ``V \in \mathcal{C}`` receives the *parameter*
  ``\vartheta(V),`` the circular mean of ``\theta`` over the vertices of
  the closure of ``V.``
* For every edge from ``V`` to ``W`` in the multivector digraph within
  ``\mathcal{C},`` the increment of the parameter is computed as in the
  definition of the winding number. If the sum of these increments is
  negative, then the parameter is replaced by ``-\vartheta`` modulo
  one. In this
  way, the parameter increases on average in the direction of the flow,
  and the user does not have to determine the direction of the orbit.
* The circle is divided into ``p`` sectors of length ``1/p,`` and the
  subcollection ``\mathcal{C}_j`` contains the multivectors with
  ``\vartheta(V) + \mathrm{offset} \in [(j-1)/p, j/p)`` modulo one. The
  optional argument `offset` rotates the sectors.

The function returns the labels, which can be passed directly to
[`check_cyclic_conditions`](@ref), together with the oriented
parameters. The parameters also describe how the cycles of the
multivector digraph wind around the orbit. For a directed cycle in the
digraph, the sum of the increments of ``\vartheta`` along its edges is
an integer, its winding number. The cycles which follow the periodic
orbit have a positive winding number. A cycle with winding number zero,
on the other hand, describes a local circulation of the combinatorial
flow, along which the flow does not advance around the orbit. Consider a path which starts at the multivector of such a cycle
with the largest lifted parameter, and which follows the cycle forever.
It never advances beyond its starting point. If the subcollections are
the sectors of ``\vartheta,`` and if all increments along the cycle are
smaller than ``1/p`` in absolute value, then the path can reach the
next subcollection, if at all, only by going backward around the orbit,
i.e., after passing through the subcollection after the next one.
Therefore, such a cycle violates hypothesis (C4), unless at least one
of its multivectors has its mouth in the mouth of ``\mathcal{U}.`` In
practice, the increments along the edges of the digraph are much
smaller than ``1/p.``

The function [`cyclic_nonwinding_cycles`](@ref) finds these cycles. It
lifts the digraph to a covering with `sheets` sheets, in which the
parameter becomes a real-valued height, which increases by the
increment along every edge. Cycles of the covering are exactly the
cycles of the digraph with winding number zero, at least if their
heights vary by less than `sheets - 1`, and they are found as the
strongly connected components of the covering. The default value
`sheets = 2` therefore finds every such cycle whose heights vary by
less than one. The function returns
the multivector sets of these cycles in the same format as
[`cyclic_local_cycles`](@ref), but without the need to choose a window
length. If such a cycle is an artifact of the mesh, then the union of
its multivectors can be passed as a merge set to
[`create_strong_mvf`](@ref), as described in the chapter on strong
isolation, and the checks can be repeated for the coarser multivector
field.

**Example: A bent periodic orbit.** For the planar periodic orbit of the
chapter on strong isolation, the orbit is a circle, and the angular
partition works perfectly. To see the advantage of circular coordinates,
we consider a bent orbit instead. Let
``H(u,v) = u^2 + (v - u^2)^2.`` Then the level set ``H = 1`` is a closed
curve which is bent upward, and it is an attracting periodic orbit of
the vector field ``J \nabla H - (H - 1) \nabla H,`` where ``J`` denotes
the counterclockwise rotation by ninety degrees. The origin, where ``H`` attains its
minimum, is an unstable focus. On the rectangle
``[-1.9, 1.9] \times [-1.5, 4],`` the flow enters through the whole
boundary, and the finest strongly accumulating multivector field on a
triangulation with ``38 \times 55`` squares over the rationals is
computed by

```julia
function bentvf(x::Vector{Float64})
    u, v = x
    w = v - u^2
    hu = 2.0 * u - 4.0 * u * w
    hv = 2.0 * w
    h = u^2 + w^2 - 1.0
    return [-hv - h * hu, hu - h * hv]
end

ec  = create_simplicial_rectangle(38, 55, euclidean=true, p=0)
ec  = rescale_coords(ec, [-1.9, -1.5], [1.9, 4.0])
fwd = planar_transitions(ec, bentvf)
bwd = planar_transitions(ec, x -> -bentvf(x))
mvf, dual = create_strong_mvf(ec, fwd, bwd);
ms = morse_sets(ec, mvf);
[conley_index(ec, M) for M in ms]
# 2-element Vector{Vector{Int64}}:
#  [1, 1, 0]
#  [0, 0, 1]
```

There are only two Morse sets, the periodic orbit and the focus, and
since the complex is over the rationals, hypothesis (L) can be read off
directly. The first Morse set is an attractor, and therefore it is
closed. Its circular coordinates and the partition into ``p = 3``
subcollections are computed by

```julia
U = ms[1];
full = mvf_with_singletons(ec, mvf);
out, cell2mv, mouths = mvf_digraph(ec, full);
C = sort(unique(cell2mv[U]));
length(C)
# 1364
cgens = cohomology_generators(ec, U);
theta = circular_coordinates(ec, U, sparse_get_column(cgens[2], 1));
labels, param = cyclic_partition_circular(ec, full, C, theta, 3; out=out);
check_cyclic_conditions(ec, full, C, labels, 3; out=out, mouths=mouths)
# (C2 = true, C3 = true, C4 = true, fails = [0, 0, 0],
#  sizes = [215, 288, 861])
cyclic_nonwinding_cycles(out, C, param)
# Vector{Int64}[]
```

Thus, the hypotheses (C1) to (C4) are satisfied already for three
subcollections, and the same is true for ``p = 4,`` ``6,`` and ``8.``
The multivector digraph contains no cycles with winding number zero,
but ``165`` of its ``3916`` edges within ``\mathcal{C}`` turn backward,
i.e., they have a negative increment. Moreover, the direction test for
hypothesis (D) gives the smallest value ``0.80`` in
[`check_brick_lyapunov`](@ref), and therefore the closure of the Morse
set contains a periodic orbit, up to sampling. In contrast, the angular
partition depends on the choice of the center. Around the origin and
around the point ``(0, 1/2),`` it satisfies (C2) to (C4) for ``p = 4,``
but not for ``p = 3,`` where (C4) fails for three and for one start
multivector, respectively. For centers closer to the bent upper part of
the orbit, the angular partition also violates (C3).

![The circular coordinate on the Morse set of the bent periodic orbit (left) and the three subcollections of the circular partition (right), together with the periodic orbit H = 1 (black)](img/coh_circular_periodic.png)

The figure of the bent periodic orbit shows the circular coordinate on
the Morse set, and the three subcollections, which follow each other
counterclockwise, i.e., in the direction of the flow. The subcollections
have rather different sizes, which reflects a property of harmonic
coordinates. Similar to the potential of an electric current through a
conductor of this shape, the coordinate changes quickly in the narrow
parts of the Morse set, and slowly in its wide upper part. This does not
affect the hypotheses, which only depend on the order in which the flow
visits the subcollections.

For the circular periodic orbit `cyclevf` from the chapter on strong
isolation, the circular partition and the angular partition around
``(2,2)`` both satisfy (C2) to (C4) for ``p = 3,`` ``4,`` ``6,`` and
``8.`` For the periodic orbit in three dimensions from that chapter, the
circular coordinates on the closure of the Morse set, computed with a
copy of the complex over the rationals from
`tetgen_to_simplicial(res; p=0)`, give subcollections which satisfy
(C2) to (C4) for ``p = 4,`` ``6,`` and ``8,`` without the computation of
any angle. For ``p = 3,`` hypothesis (C4) fails for a few start
multivectors, and this does not change for any of the offsets
``0, 0.05, \ldots, 0.95.`` The case ``p = 3`` is the most delicate one,
since a single edge of the digraph which turns backward across the
beginning of a subcollection already leads into the subcollection after
the next one.

The same tools were applied to the van der Pol equation and to a
periodic orbit in the form of a trefoil knot in three dimensions, which
are discussed in [thorpe:wanner:p25a](@cite). For the van der Pol
equation, the circular partition satisfies (C2) to (C4) for
``p = 4,`` ``6,`` and ``8,`` and only ``2.5`` percent of the edges of the
multivector digraph within the Morse set have a negative increment,
compared to ``6.6`` percent for the polar angle. For the trefoil knot,
[`cyclic_nonwinding_cycles`](@ref) finds exactly one cycle with winding
number zero, which consists of ``17`` multivectors with ``32``
tetrahedra. It coincides with the merge set which was found for this
example by other means in [thorpe:wanner:p25a](@cite), and after
merging it, the circular partition satisfies (C2) to (C4) for ``p = 4,``
``6,`` and ``8.``

The idea of describing the motion around a periodic orbit by a
cohomology class has a long history in the theory of flows. Schwartzman
introduced *asymptotic cycles*, which measure the average winding of
long trajectories with respect to the classes in the first cohomology,
see [schwartzman:57a](@cite). Fried characterized the cohomology
classes which are dual to global cross sections of a flow by a
positivity condition on such winding directions, see
[fried:82a](@cite). The orientation rule of
[`cyclic_partition_circular`](@ref), which requires the parameter to
increase on average along the multivector digraph, and the check for
cycles with winding number zero, can be viewed as combinatorial
counterparts of these ideas.

## How Cocycles Are Computed

The computation of cohomology generators can be reduced to the
computation of homology generators. If the cells of ``X`` are numbered
from ``1`` to ``n`` in an order which is compatible with the
dimensions, then the *dual complex* has the same cells in reversed
order, i.e., the cell ``k`` becomes the cell ``n+1-k,`` and its boundary
matrix is the transpose of the boundary matrix of ``X,`` with the rows
and columns reversed. This matrix is again strictly upper triangular,
and the dual complex is a Lefschetz complex in which the dimensions
are reversed. Its chains are the cochains of ``X,`` and its boundary
map is the coboundary map of ``X.`` Therefore, the homology generators
of the dual complex are the cohomology generators of ``X.``

For the algorithm `"matrix"`, this is all that is needed, since the
standard reduction algorithm can be applied to any strictly upper
triangular matrix. For the algorithm `"morse"`, the dual complex is
reduced by iterated Morse matchings, and the generators of the final
small complex are lifted back, exactly as described in the homology
chapter. That this gives correct cocycles follows from the duality of
discrete Morse theory, see [forman:02a; Section 3](@cite).

!!! danger "Theorem: Duality of Morse reductions"
    Let ``\mathcal{M}`` be an acyclic matching on a Lefschetz complex
    ``X.`` Then ``\mathcal{M}`` is also an acyclic matching on the dual
    complex, with the same critical cells, and the Morse complex of the
    dual complex is the dual of the Morse complex of ``X.`` The chain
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
homology generators, in the columns labeled "cocycles" and "cycles",
respectively. All computations were performed over ``GF(2)``
with the algorithm `"morse"`, sequentially with Julia 1.13. The last
column contains the memory allocated by [`cohomology_generators`](@ref).

| complex                                        | cells     | cycles | cocycles | memory  |
|:---------------------------------------------- | ---------:| ------:| --------:| -------:|
| closure of a planar periodic orbit Morse set   | 167,560   | 0.26 s | 0.31 s | 248 MB |
| closure of a periodic orbit Morse set in 3D    | 594,066   | 1.26 s | 1.76 s | 996 MB |
| three-dimensional torus, ``32^3`` triangulated cubes | 851,968 | 2.31 s | 2.16 s | 1,513 MB |
| planar annulus, ``1200 \times 300`` squares    | 2,162,400 | 4.26 s | 5.26 s | 3,349 MB |

Thus, cohomology generators cost between ``0.9`` and ``1.4`` times as
much time as homology generators, and between ``10`` and ``23``
percent more memory. Note that the cocycles in dimension zero are
constant functions on whole connected components, and therefore they
contain all vertices of the complex. As for homology, the matrix algorithm is slower.
For the planar annulus with ``400 \times 100`` squares and ``240{,}800``
cells, it needs ``2.13`` s and ``1{,}105`` MB, compared to ``0.37`` s
and ``367`` MB for the Morse algorithm.

## Functions for Cohomology

The following functions are related to cohomology.

- [`cohomology_generators`](@ref) computes cocycles which represent a
  basis of the cohomology of a Lefschetz complex or of a locally closed
  subset.
- [`relative_cohomology_generators`](@ref) computes cocycles which
  represent a basis of the relative cohomology of a pair.
- [`homology_generators`](@ref) computes the corresponding cycles in
  homology, and [`homology`](@ref) and [`relative_homology`](@ref)
  compute the Betti numbers, which are the same for homology and
  cohomology over a field.
- [`lefschetz_coboundary`](@ref) returns the cells on which the
  coboundary of a single cell can be nonzero.
- [`circular_coordinates`](@ref) turns a ``1``-cocycle over the
  rationals or over ``GF(p)`` with an odd prime ``p`` into circular
  coordinates with values in ``[0,1),`` by an integral lift and harmonic
  smoothing.
- [`cyclic_partition_circular`](@ref) divides the multivectors of a
  Morse set into sectors of a circular coordinate, numbered in the
  direction of the flow, for the hypotheses of
  [`check_cyclic_conditions`](@ref).
- [`cyclic_nonwinding_cycles`](@ref) finds the cycles of the multivector
  digraph along which a circular parameter does not wind around the
  orbit.
- [`sparse_transpose`](@ref) transposes a sparse matrix. The product
  `sparse_transpose(lc.boundary) * cgens[k+1]` evaluates the coboundary
  of cocycles, and `sparse_transpose(cgens[k+1]) * gens[k+1]` computes
  the matrix of the Kronecker pairing.

## [References](@id refcohomology)

See the [full bibliography](@ref References) for a complete list
of references cited throughout this documentation. This section cites
the following references.

```@bibliography
Pages = ["cohomology.md"]
Canonical = false
```
